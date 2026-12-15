using Dates
using DataFrames
using HydroPowerSimulations
using InfrastructureSystems
using JuMP
using PowerNetworkMatrices
using PowerSimulations
using PowerSystems
using StorageSystemsSimulations

const PNM = PowerNetworkMatrices
const PSI = PowerSimulations
const PSY = PowerSystems
const M_max = 100

const EI_UC_MODELS = Dict(
    Line => StaticBranch,
    MonitoredLine => StaticBranch,
    ThermalStandard => ThermalBasicUnitCommitment,
    StandardLoad => StaticPowerLoad,
    PowerLoad => StaticPowerLoad,
    RenewableDispatch => RenewableFullDispatch,
    RenewableNonDispatch => FixedOutput,
    HydroDispatch => DeviceModel(
        HydroDispatch, HydroDispatchRunOfRiverBudget;
        attributes = Dict{String, Any}("hydro_budget" => true),
        use_slacks = true,
    ),
    HydroReservoir => DeviceModel(
        HydroReservoir, HydroEnergyModelReservoir;
        attributes = Dict{String, Any}("energy_target" => false, "hydro_budget" => true),
        use_slacks = true,
    ),
    HydroTurbine => HydroTurbineEnergyCommitment,
    HydroPumpTurbine => HydroPumpEnergyCommitment,
    EnergyReservoirStorage => DeviceModel(
        EnergyReservoirStorage, StorageDispatchWithReserves;
        attributes = Dict{String, Any}(
            "reservation" => false,
            "energy_target" => false,
            "cycling_limits" => false,
            "regularization" => false,
        ),
    ),
    TwoTerminalGenericHVDCLine => HVDCTwoTerminalLossless
)

const EI_ED_MODELS = merge(
    EI_UC_MODELS,
    Dict(
        ThermalStandard => ThermalBasicDispatch,
        HydroTurbine => HydroTurbineEnergyDispatch,
        HydroPumpTurbine => HydroPumpEnergyDispatch,
    ),
)

"""
    build_ei_system(path; horizon = Hour(2), interval = Hour(2))

Load a serialized EI system and transform its single time series. The JSON's
metadata and time-series storage files must be alongside it.
"""
function build_ei_system(path::AbstractString; horizon = Hour(2), interval = Hour(2))
    sys = System(path; runchecks = false)
    transform_single_time_series!(sys, horizon, interval)
    return sys
end

"""
    make_ei_template(system; device_models = EI_ED_MODELS, voltage_threshold = 500.0,
                     ptdf = nothing, reduce_radial_branches = false, branch_slacks = true)

Create an EI PTDF template. Available lines are constrained when both endpoint
voltages meet the threshold, as in the EI reference; candidate lines are always
constrained. The PTDF still represents the full network. Configure the transport
HVDC network when multi-terminal HVDC components are present.
"""
function make_ei_template(
    system::PSY.System;
    device_models = EI_ED_MODELS,
    voltage_threshold::Real = 500.0,
    ptdf = nothing,
    reduce_radial_branches::Bool = false,
    branch_slacks::Bool = true,
)
    voltage_threshold >= 0 || throw(ArgumentError("voltage_threshold must be nonnegative"))
    network = NetworkModel(
        PTDFPowerModel;
        use_slacks = true,
        reduce_radial_branches = reduce_radial_branches,
        PTDF_matrix = ptdf,
    )
    template = ProblemTemplate(network)
    for (device_type, formulation) in device_models
        isempty(PSY.get_components(device_type, system)) && continue
        if device_type in (Line, MonitoredLine)
            filter_fn = line -> PSY.get_available(line) && (
                get(PSY.get_ext(line), "is_candidate", false) ||
                (PSY.get_base_voltage(PSY.get_from(PSY.get_arc(line))) >= voltage_threshold &&
                 PSY.get_base_voltage(PSY.get_to(PSY.get_arc(line))) >= voltage_threshold)
            )
            PSI.set_device_model!(
                template,
                DeviceModel(
                    device_type, formulation;
                    attributes = Dict("filter_function" => filter_fn),
                    use_slacks = branch_slacks,
                ),
            )
        elseif formulation isa PSI.DeviceModel
            PSI.set_device_model!(template, formulation)
        else
            PSI.set_device_model!(template, device_type, formulation)
        end
    end
    # if !isempty(PSY.get_components(InterconnectingConverter, system)) ||
    #    !isempty(PSY.get_components(TModelHVDCLine, system))
    #     PSI.set_hvdc_network_model!(template, TransportHVDCNetworkModel)
    # end
    return template
end

function _ei_ybus(system, reduce_radial_branches)
    irreducible_buses = Set{Int}()
    for T in (Line, MonitoredLine)
        for line in PSY.get_components(l -> get(PSY.get_ext(l), "is_candidate", false), T, system)
            arc = PSY.get_arc(line)
            push!(irreducible_buses, PSY.get_number(PSY.get_from(arc)))
            push!(irreducible_buses, PSY.get_number(PSY.get_to(arc)))
            intermediate = get(PSY.get_ext(line), "ei_intermediate_bus_number", nothing)
            if intermediate !== nothing
                intermediate isa Int ||
                    error("Invalid intermediate bus number for candidate $(PSY.get_name(line))")
                push!(irreducible_buses, intermediate)
            end
        end
    end
    while true
        ybus = PNM.Ybus(system; irreducible_buses)
        reduction_data = PNM.get_network_reduction_data(ybus)
        reverse_map = PNM.get_reverse_bus_search_map(reduction_data)
        missing = setdiff(irreducible_buses, PNM.get_bus_axis(ybus))
        if isempty(missing)
            return reduce_radial_branches ?
                PNM.build_reduced_ybus(ybus, system, PNM.RadialReduction()) : ybus
        end

        unmapped = setdiff(missing, keys(reverse_map))
        isempty(unmapped) ||
            error("Protected candidate buses not found in the admittance matrix: $(sort!(collect(unmapped)))")

        # A chain of low-impedance branches can merge two protected buses through
        # an unprotected bus. Protect the entire merged group and rebuild.
        roots = Set(reverse_map[bus] for bus in missing)
        expanded = union(
            irreducible_buses,
            roots,
            Set(bus for (bus, root) in reverse_map if root in roots),
        )
        length(expanded) > length(irreducible_buses) ||
            error("Unable to preserve protected candidate buses: $(sort!(collect(missing)))")
        @warn "Protecting additional buses to prevent low-impedance reduction from merging candidate buses" missing_buses=sort!(collect(missing)) additional_buses=sort!(collect(setdiff(expanded, irreducible_buses)))
        irreducible_buses = expanded
    end
end

"""
    find_ei_candidate_lines_and_gens(system, n_lines, n_gens; optimizer, ...)

Solve a slack-enabled EI dispatch and select existing `Line` arcs and thermal
or renewable generators using the candidate-selection helpers below. Set
`violation_only = false` to also select heavily loaded lines; this may derate
the selected non-violated lines, as in the CATS workflow.
"""
function find_ei_candidate_lines_and_gens(
    system::PSY.System,
    n_lines::Int,
    n_gens::Int;
    optimizer,
    voltage_threshold::Real = 500.0,
    reduce_radial_branches::Bool = false,
    violation_only::Bool = true,
)
    n_lines > 0 || throw(ArgumentError("n_lines must be positive"))
    n_gens >= 0 || throw(ArgumentError("n_gens must be nonnegative"))
    ptdf = PTDF(_ei_ybus(system, reduce_radial_branches))
    template = make_ei_template(
        system; ptdf, voltage_threshold, reduce_radial_branches, branch_slacks = true,
    )
    model = DecisionModel(
        template, system;
        optimizer = optimizer,
        name = "EI_candidate_selection",
        store_variable_names = true,
    )
    build!(model; output_dir = mktempdir(; cleanup = true))
    solve!(model)
    jump_model = PSI.get_jump_model(model.internal.container)
    JuMP.result_count(jump_model) > 0 ||
        error("EI candidate selection has no solution: $(JuMP.termination_status(jump_model))")
    results = OptimizationProblemResults(model)
    network = PSI.get_network_model(PSI.get_template(model))
    reduction_data = PSI.get_network_reduction(network)
    ptdf = PSI.get_PTDF_matrix(network)
    arcs, arc_buses = find_candidate_lines_for_upgrade(
        system, results, n_lines, reduction_data; violation_only,
    )
    length(arcs) == n_lines ||
        error("Found $(length(arcs)) candidate lines; requested $n_lines")
    gens = n_gens == 0 ? Any[] : find_candidate_generators(system, arcs, arc_buses, n_gens, ptdf)
    return arcs, arc_buses, gens
end

function check_if_radial_arc(arc::PSY.Arc, system::PSY.System)

    # get from and to buses of the arc
    from_bus = get_from(arc)
    to_bus = get_to(arc)

    # check if there are any other lines connected to from_bus or to_bus
    from_bus_lines = [x for x in get_components(Arc, system) if get_from(x) == from_bus || get_to(x) == from_bus]
    to_bus_lines = [x for x in get_components(Arc, system) if get_from(x) == to_bus || get_to(x) == to_bus]

    if length(from_bus_lines) == 1 || length(to_bus_lines) == 1
        printstyled("     Arc ", get_name(arc), " is a radial arc.\n", color =:red)
        radial = true
    else
        printstyled("     Arc ", get_name(arc), " is not a radial arc.\n", color=:green)
        radial = false
    end

    return radial

end

function find_line_from_reduced_network(reduced_to_original::Dict, system::System, line_name::String)
    keys_with_line_name = get(reduced_to_original, line_name, String[])

    if length(keys_with_line_name) == 0
        error("No branch found in the original network corresponding to reduced network line name: ", line_name)
    elseif length(keys_with_line_name) == 1
        line = get_component(PSY.ACBranch, system, keys_with_line_name[1])
    elseif length(keys_with_line_name) > 1
        printstyled("Warning: Multiple branches found in the original network corresponding to reduced network line name ", line_name, "\n", color=:yellow)
        rating = 0.0
        voltage = 0.0
        line = get_component(PSY.ACBranch, system, keys_with_line_name[1])
        for k in keys_with_line_name
            k_line = get_component(PSY.ACBranch, system, k)
            k_rating = get_rating(k_line)
            k_voltage = get_base_voltage(get_from(get_arc(k_line)))
            if k_rating >= rating && k_voltage >= voltage
                rating = k_rating
                voltage = k_voltage
                line = get_component(PSY.ACBranch, system, k)
            end
        end
        printstyled("     Selecting line with highest rating: ", get_name(line), "\n", color=:yellow)
    end

    return line

end

function find_candidate_lines_for_upgrade(
    system::PSY.System,
    results,
    num_lines_to_extract::Int,
    reduction_data::PNM.NetworkReductionData;
    violation_only::Bool = true
)
    map_branch_name = get(reduction_data.component_to_reduction_name_map, Line, Dict{String, String}())
    reduced_to_original = Dict{String, Vector{String}}()
    for (original, reduced) in map_branch_name
        push!(get!(reduced_to_original, reduced, String[]), original)
    end

    # # list the arcs that are removed by reduction
    # removed_arcs = PNM.get_removed_arcs(reduction_data)

    # Find the branches with slack variables
    variables = read_variables(results);
    variable_keys = keys(variables);

    # Find non-zero values in upper bound slack variables for lines
    line_upper_slack = variables["FlowActivePowerSlackUpperBound__Line"];
    line_lower_slack = variables["FlowActivePowerSlackLowerBound__Line"];

    # extract only non-zero slack variables for lines
    nonzero_line_upper_slack = filter(:value => f-> abs(f) > 0.0, line_upper_slack)
    nonzero_line_lower_slack = filter(:value => f-> abs(f) > 0.0, line_lower_slack)

    # combine lower and upper slack variables, sort by absolute value
    all_line_violations = vcat(nonzero_line_upper_slack, nonzero_line_lower_slack)
    all_line_violations_sorted = sort(all_line_violations, :value, by=abs, rev=true)
    candidate_names = collect(unique(all_line_violations_sorted.name))
    non_violated_max_flow = Dict{String, Float64}()

    if !violation_only
        # ratings and flows must both be in MW for the loading ratio and the rating reduction
        set_units_base_system!(system, "NATURAL_UNITS")
        # fill remaining slots with non-violated lines ranked by max loading (|flow| / rating)
        line_flow = read_expression(results, "PTDFBranchFlow__Line")
        max_abs_flow = combine(groupby(line_flow, :name), :value => (v -> maximum(abs, v)) => :max_flow)
        loading = Tuple{String, Float64}[]
        for row in eachrow(max_abs_flow)
            row.name in candidate_names && continue
            line = find_line_from_reduced_network(reduced_to_original, system, row.name)
            rating = get_rating(line)
            rating > 0 || continue
            push!(loading, (row.name, row.max_flow / rating))
            non_violated_max_flow[row.name] = row.max_flow
        end
        sort!(loading, by = last, rev = true)
        append!(candidate_names, first.(loading))
    end

    # Get top 10 unique line names with highest violations
    #upgraded_lines = unique(all_line_violations_sorted.name)[1:num_lines_to_extract]

    # find the arcs corresponding to upgraded lines
    upgraded_lines = []
    upgraded_arcs = []
    upgraded_arcs_buses = []
    i = 0

    while i < length(candidate_names)

        i += 1
        println("i = ", i)

        line_name = candidate_names[i]

        if ~(line_name in upgraded_lines)

            # find the line with name line_name
            line = find_line_from_reduced_network(reduced_to_original, system, line_name)

            # find the arc corresponding to the line
            arc = get_arc(line)

            # check if the arc is radial
            radial = check_if_radial_arc(arc, system)

            println("    Line: ", line_name, " - Arc: ", get_name(arc))
            println("         From bus voltage: ", get_base_voltage(get_from(arc)), " kV - To bus voltage: ", get_base_voltage(get_to(arc)), " kV")
            println("         Is radial arc: ", radial)

            if !radial && arc ∉ upgraded_arcs

                push!(upgraded_lines, line_name)
                push!(upgraded_arcs, arc)
                push!(upgraded_arcs_buses, (get_number(get_from(arc)), get_number(get_to(arc))))
                printstyled("    Number line: ", length(upgraded_lines)+1, "\n", color=:green)

                # make the selected non-violated line overloaded: total rating = max flow - 5 MW (floored at 1 MW)
                if haskey(non_violated_max_flow, line_name)
                    parallel_lines = [get_component(PSY.ACBranch, system, k) for k in reduced_to_original[line_name]]
                    old_total = sum(get_rating.(parallel_lines))
                    new_total = max(round(non_violated_max_flow[line_name] - 5.0), 1.0)
                    for l in parallel_lines
                        set_rating!(l, get_rating(l) * new_total / old_total)
                    end
                    printstyled("    Rating of ", line_name, " reduced from ", old_total, " to ", new_total, " MW\n", color=:yellow)
                end

            end

        end

        if length(upgraded_lines) == num_lines_to_extract
            break
        end

    end

    return upgraded_arcs, upgraded_arcs_buses

end

function _ei_candidate_ptdf_arc(ptdf, arc::PSY.Arc)
    reduced_arc = PNM.get_arc_tuple(arc, PNM.get_network_reduction_data(ptdf))
    arc_lookup = PNM.get_arc_lookup(ptdf)
    haskey(arc_lookup, reduced_arc) && return reduced_arc
    reversed_arc = reverse(reduced_arc)
    haskey(arc_lookup, reversed_arc) && return reversed_arc
    original_arc = (get_number(get_from(arc)), get_number(get_to(arc)))
    error("Candidate arc $original_arc (reduced to $reduced_arc) is not represented in the PTDF")
end

function find_candidate_generators(
    system::System,
    upgraded_arcs::AbstractVector,
    upgraded_arcs_buses::AbstractVector,
    num_buses_to_extract::Int,
    PTDF_matrix,
)

    if isempty(upgraded_arcs)
        @warn "No upgraded arcs provided. Returning empty list of generators to duplicate."
        return []
    end
    length(upgraded_arcs) == length(upgraded_arcs_buses) ||
        throw(ArgumentError("Candidate arcs and bus pairs must have the same length"))

    # Create a vector of length num_lines_to_extract with integer entries
    # The sum should equal num_buses_to_extract
    # Generate random distribution of buses across lines
    buses_per_line = zeros(Int, length(upgraded_arcs))

    # Start by assigning 1 bus to each line (ensuring all lines get at least 0)
    remaining_buses = num_buses_to_extract

    # Randomly distribute the buses
    for i in 1:remaining_buses
        # Choose a random line to assign this bus to
        line_idx = rand(1:length(upgraded_arcs))
        buses_per_line[line_idx] += 1
    end

    # branch bus numbers
    bus_nums = axes(PTDF_matrix)[1]

    # Get PTDF values for the first upgraded line
    bus_nums_top = []

    for i in eachindex(upgraded_arcs)

        buses_per_line[i] > 0 || continue

        println(i)
        println("Branch buses: ", upgraded_arcs_buses[i])

        # find the associated PTDF row for the line
        ptdf_arc = _ei_candidate_ptdf_arc(PTDF_matrix, upgraded_arcs[i])
        ptdf_row = PTDF_matrix[ptdf_arc, :]
        sorted_indices = sortperm(abs.(ptdf_row); rev=true)

        # find the first PQ bus with a generator connected to it among the top indices
        count = 0
        added_buses = 0
        for j in sorted_indices[3:end] # skip the top 2 buses since they are usually the from and to buses of the line

            count += 1

            bus = collect(get_components( x -> get_number(x) == bus_nums[j], ACBus, system))[1]

            # keep bus if
            # it is a PQ bus
            # has at least one generator
            # is not already in the list of buses to extract
            if get_bustype(bus) == ACBusTypes.PV && length(get_components(x -> get_bus(x) == bus && get_available(x), Union{PSY.ThermalStandard, PSY.RenewableDispatch}, system)) > 0 && !(bus in bus_nums_top)
                added_buses += 1
                push!(bus_nums_top, bus)
                printstyled("   FOUND, count = ", count, "\n", color=:red)
                printstyled("   j = ", j, "\n", color=:yellow)
                printstyled("   Found bus number: ", bus_nums[j], " - Type: ", get_bustype(bus), " - Connected generators: ", length(get_components(x -> get_bus(x) == bus, Generator, system)), "\n", color=:green)
                if added_buses == buses_per_line[i]
                    break
                end
            end

        end

    end

    # check we extracted the correct number of buses
    length(bus_nums_top) == num_buses_to_extract || error("Number of buses found does not equal number of buses to extract. Found ", length(bus_nums_top), " buses.")

    # inialize generators to duplicate
    gens_to_duplicate = []

    for (i, bus) in enumerate(bus_nums_top)

        all_gens = collect(get_components(x -> get_bus(x) == bus_nums_top[i] && get_available(x) == true, Union{PSY.ThermalStandard, PSY.RenewableDispatch}, system))

        # get a random integer between 1 and length(all_gens)
        # choose random generator to duplicate among the available generators at the bus
        random_index = rand(1:length(all_gens))

        printstyled("Selected generator: ", get_name(all_gens[random_index]), " at bus ", get_number(bus), "\n", color=:green)
        printstyled("     Generator type: ", typeof(all_gens[random_index]), "\n", color=:yellow)

        if all_gens[random_index] in gens_to_duplicate
            printstyled("     Generator already selected for duplication. Skipping.\n", color=:red)

            for j in setdiff(1:length(all_gens), random_index)
                
                if all_gens[j] in gens_to_duplicate
                    printstyled("Selected generator: ", get_name(all_gens[random_index]), " at bus ", get_number(bus), "\n", color=:green)
                    printstyled("     Generator type: ", typeof(all_gens[random_index]), "\n", color=:yellow)
                    printstyled("     Generator already selected for duplication. Skipping.\n", color=:red)
                    continue
                else
                    printstyled("Selected generator: ", get_name(all_gens[random_index]), " at bus ", get_number(bus), "\n", color=:green)
                    printstyled("     Generator type: ", typeof(all_gens[random_index]), "\n", color=:yellow)
                    push!(gens_to_duplicate, all_gens[j])
                    printstyled("     Generator added for duplication.\n", color=:green)
                    break
                end

            end

        else

            push!(gens_to_duplicate, all_gens[random_index])

        end

    end

    # pring the number of generators to duplicate 
    printstyled("Number of generators selected for duplication: ", length(gens_to_duplicate), "\n", color=:blue, bold=true)

    return gens_to_duplicate

end

function add_candidate_lines_without_parallel!(    
    system::System,
    upgraded_arcs::AbstractVector,
    cost_data::DataFrame,
    num_time_periods::Int
)
    for arc in upgraded_arcs
        name = get_name(get_from(arc)) * "-" * get_name(get_to(arc)) * "_candidate"
        existing_lines_on_arc = collect(get_components(x -> get_name(get_arc(x)) == get_name(arc), Line, system))
        num_lines = length(existing_lines_on_arc)
        if isempty(existing_lines_on_arc)
            printstyled("No existing lines found for arc ", name, ". Skipping candidate line creation.\n", color=:yellow)
            continue
        end
        reference_line = first(existing_lines_on_arc)
        new_line = Line(;
            name=name,
            available=true,
            active_power_flow=0.0,
            reactive_power_flow=0.0,
            arc=reference_line.arc,
            r=reference_line.r/num_lines,
            x=reference_line.x/num_lines,
            b=(from=reference_line.b.from*num_lines, to=reference_line.b.to*num_lines),
            rating=reference_line.rating * num_lines,
            angle_limits=(min=-1.571, max=1.571),
            g=(from=0.0, to=0.0),
            services=Device[],
            ext=Dict{String, Any}(),
        )

        add_component!(system, new_line)
        # Add external fields
        external_field = get_ext(new_line)
        external_field["candidate"] = true # for AIC code
        external_field["cost"] = cost_data[findfirst(cost_data.line_name .== get_name(reference_line)), :line_cost_millions]*10^6 # for AIC code
        external_field["amoritized_cost_per_hour"] = cost_data[findfirst(cost_data.line_name .== get_name(reference_line)), :amoritized_cost_per_hour] # for AIC code
        external_field["is_candidate"] = true  # for Rodrigo's code
        external_field["project_cost"] = cost_data[findfirst(cost_data.line_name .== get_name(reference_line)), :amoritized_cost_per_hour] * num_time_periods # for Rodrigo's code, total amoritized cost over the time horizon

        bus_from = get_from(arc)
        bus_to   = get_to(arc)

        intermediate_bus_area = get_area(bus_from)
        intermediate_bus_load_zone = get_load_zone(bus_from)
        line_name = bus_from.name * "_" * bus_to.name * "_existing_line"
        existing_bus_numbers = Set(get_number.(get_components(ACBus, system)))
        intermediate_bus_number = get_number(bus_from) + 100000
        while intermediate_bus_number in existing_bus_numbers
            intermediate_bus_number += 100000
        end
        intermediate_bus = ACBus(;
            number = intermediate_bus_number,
            name = "intermediate_bus_" * line_name,
            available = true,
            bustype = ACBusTypes.PQ,
            angle = 0.0,
            magnitude = 1.0,
            voltage_limits = get_voltage_limits(bus_from),
            base_voltage = get_base_voltage(bus_from),
            area = intermediate_bus_area,
            load_zone = intermediate_bus_load_zone,
        )
        add_component!(system, intermediate_bus)
        external_field["ei_intermediate_bus_number"] = intermediate_bus_number

    # Build two-segment replacement for the existing line
        seg1 = Line(
            name = line_name * "_segment_1",
            available = reference_line.available,
            active_power_flow = 0.0,
            reactive_power_flow = 0.0,
            arc = Arc(; from = bus_from, to = intermediate_bus),
            r = reference_line.r/num_lines * 0.5,
            x = reference_line.x/num_lines * 0.5,
            b = (from = reference_line.b.from*num_lines, to = 0.0),
            rating = reference_line.rating * num_lines,
            angle_limits = reference_line.angle_limits,
        )
        seg2 = Line(
            name = line_name * "_segment_2",
            available = reference_line.available,
            active_power_flow = 0.0,
            reactive_power_flow = 0.0,
            arc = Arc(; from = intermediate_bus, to = bus_to),
            r = reference_line.r/num_lines * 0.5,
            x = reference_line.x/num_lines * 0.5,
            b = (from = 0.0, to = reference_line.b.to*num_lines),
            rating = reference_line.rating * num_lines,
            angle_limits = reference_line.angle_limits,
        )

    # Remove the original line (its arc is still referenced by the candidate line)
        for existing_line in existing_lines_on_arc
            remove_component!(system, existing_line)
        end

    # Add the two-segment replacements
        add_component!(system, seg1)
        add_component!(system, seg2)
    end

end

function add_candidate_generators_to_network!(
    system::System,
    gens_to_duplicate::Vector{Any}
)

    # print the number of gens before adding new gens
    printstyled("Number of gens before adding: ", length(get_components(Generator, system)), "\n", color=:blue, bold=true)   

    #set_units_base_system!(system, "DEVICE_BASE")
    set_units_base_system!(system, "NATURAL_UNITS")

    # Loop through the gens to duplicate and create new gens with the same properties
    for gen in gens_to_duplicate

        name = get_name(gen) * "_candidate"
        println("Adding new generator: ", name, " with max active power: ", get_max_active_power(gen), " MW")
        println("get_rating(gen): ", get_rating(gen))
        gen_bus = get_component(ACBus, system, get_name(gen.bus))

        if typeof(gen) == RenewableDispatch

            new_gen = RenewableDispatch(;
                name=name,
                available=true,
                bus=gen_bus,
                active_power=0.0,
                reactive_power=0.0,
                rating= 0.0,
                prime_mover_type=PrimeMovers.OT,
                reactive_power_limits=nothing,
                power_factor= 0.0,
                operation_cost= RenewableGenerationCost(nothing),
                base_power= get_base_power(gen),
                services=Device[],
                dynamic_injector=nothing,
                ext=Dict{String, Any}(),
            )


        elseif typeof(gen) == ThermalStandard

            new_gen = ThermalStandard(;
                name=name,
                available=true,
                status=get_status(gen),
                bus=gen_bus,
                active_power=0.0,
                reactive_power=0.0,
                rating= 0.0,
                #active_power_limits=(min=get_active_power_limits(gen).min, max=get_active_power_limits(gen).max),
                active_power_limits=(min=0.0, max=0.0),
                reactive_power_limits=nothing,
                ramp_limits=nothing,
                #operation_cost= deepcopy(duplicate_gen_comp.operation_cost), #ThermalGenerationCost(; variable = CostCurve(; value_curve = LinearCurve(linear_operation_cost)), fixed = 0.0, start_up= 0.0, shut_down= 0.0),
                operation_cost= ThermalGenerationCost(nothing),
                base_power= get_base_power(gen),
                ext=Dict{String, Any}(),
            )


        else

            error("Generator type ", typeof(gen), " is not supported in this function. Please update the function to handle this generator type.")

        end
                
        # Add external fields
        external_field = get_ext(new_gen)
        external_field["is_candidate"] = true # for Rodrigo's code, since we are not treating new generators as candidates for this analysis, but this can be updated in the future if needed
        external_field["candidate"] = true # for AIC code
        external_field["project_cost"] = 5000.0

        # Add the new generator to the system
        #println("Number of gens before adding: ", length(get_components(Generator, system)))
        add_component!(system, new_gen)
        #println("Number of gens after adding: ", length(get_components(Generator, system)))

        if typeof(gen) == RenewableDispatch

            println("get_rating(gen): ", get_rating(gen))
            set_rating!(new_gen, get_rating(gen))
            println("get_rating(new_gen): ", get_rating(new_gen))
            set_power_factor!(new_gen, get_power_factor(gen))
            set_active_power!(new_gen, get_max_active_power(gen))
            set_operation_cost!(new_gen, get_operation_cost(gen))
            set_base_power!(new_gen, get_base_power(gen))

            println("gen name: ", get_name(gen))
            println("     rating: ", get_rating(new_gen))
            println("     power factor: ", get_power_factor(new_gen))
            println("     rating * power factor: ", get_rating(new_gen)*get_power_factor(new_gen))

        elseif typeof(gen) == ThermalStandard

            set_active_power!(new_gen, get_active_power(gen))
            set_rating!(new_gen, get_rating(gen))
            set_active_power_limits!(new_gen, (min=0.0, max=get_active_power_limits(gen).max))
            set_operation_cost!(new_gen, get_operation_cost(gen))
            set_base_power!(new_gen, get_base_power(gen))

        else

            error("Generator type ", typeof(gen), " is not supported in this function. Please update the function to handle this generator type.")

        end

        if has_time_series(gen, SingleTimeSeries, "max_active_power")
            # get the time series for the original generator
            gen_time_series = get_time_series_array(SingleTimeSeries, gen, "max_active_power"; ignore_scaling_factors = true)
            
            # Wrap TimeArray in SingleTimeSeries before adding to system
            time_series_data = SingleTimeSeries(
                name = "max_active_power",
                data = gen_time_series;
                scaling_factor_multiplier = get_max_active_power,
            )

            # Add time series to the new generator
            add_time_series!(system, new_gen, time_series_data)

            @assert any(isinf.(values(get_time_series_array(SingleTimeSeries, gen, "max_active_power"; ignore_scaling_factors = false)))) == false
            @assert any(isnan.(values(get_time_series_array(SingleTimeSeries, gen, "max_active_power"; ignore_scaling_factors = true)))) == false
        end

        @assert isinf(get_max_active_power(gen)) == false

    end

    # print the numnber of gens before adding new gens
    printstyled("Number of gens before adding: ", length(get_components(Generator, system)), "\n", color=:green, bold=true)   

end

struct GenerationInvestmentVariable <: PSI.VariableType end
struct BranchInvestmentVariable <: PSI.VariableType end
struct BranchCancellingFlowVariable <: PSI.VariableType end
struct BigMConstraint <: PSI.ConstraintType end


function remove_double_circuit_name(branch_name)
    # Remove "double_circuit" suffix if present, with or without a leading dash
    # (reduced branch names use both "name-double_circuit" and "namedouble_circuit").
    trimmed = replace(branch_name, "-double_circuit" => "")
    return replace(trimmed, "double_circuit" => "")
end

"""
    get_arc_axis_from_branch_name(sys, branch_name) -> Tuple{Int, Int}

Extract the (from_bus, to_bus) arc definition for a branch by name.

# Arguments
- `sys`: PowerSystems.jl System object
- `branch_name`: String name of the branch (may include "-double_circuit" suffix)

# Returns
- Tuple (from_bus_number, to_bus_number) representing the arc

# Details
This function:
1. Removes any "-double_circuit" suffix from the branch name
2. Searches for an ACBranch component whose name contains the trimmed name
3. Extracts and returns the bus numbers defining the branch's arc

Useful for mapping constraint keys (which use branch names) to PTDF matrix
indices (which use arc tuples). Handles naming inconsistencies between
different data sources or representations.

# Example
```julia
arc = get_arc_axis_from_branch_name(sys, "Line_A_B-double_circuit")
# Returns: (bus_A_number, bus_B_number)
```
"""
function get_arc_axis_from_branch_name(sys, branch_name)
    # TODO: use PNM.populate_branch_maps_by_type!(ptdf.network_reduction_data)
    # TODO: and use ptdf.network_reduction_data.name_to_arc_map to get the right name used in the constraint keys instead of searching by partial match
    # Remove any double circuit suffix for matching
    trim_branch_name = remove_double_circuit_name(branch_name)

    # Find the branch component by partial name match
    matching_branches = collect(PSY.get_components(x -> contains(x.name, trim_branch_name), ACBranch, sys))
    isempty(matching_branches) &&
        throw(ArgumentError("No ACBranch found matching trimmed name \"$trim_branch_name\" (from branch name \"$branch_name\")"))
    branch = first(matching_branches)

    # Return the arc as (from_bus_number, to_bus_number)
    return (branch.arc.from.number, branch.arc.to.number)
end

function _resolve_branch_arc(name_to_arc_map, sys, T, name::AbstractString)
    if haskey(name_to_arc_map, T) && haskey(name_to_arc_map[T], name)
        return first(name_to_arc_map[T][name])  # (arc, source) -> arc
    end
    @warn "Branch `$name` (type $T) not in name_to_arc_map; falling back to component lookup."
    return get_arc_axis_from_branch_name(sys, name)
end

"""
    _get_ptdf_shift_term(ptdf, monitored_arc, from_bus_num, to_bus_num) -> Float64

Return the shift factor for the branch whose arc is `monitored_arc` (a `(from,to)` bus-number
tuple, i.e. the PTDF row key) due to injecting at `from_bus_num` minus the factor due to
injecting at `to_bus_num` (eq. 3: Δ_{l,k} = H_{from_k,l} − H_{to_k,l}).
Returns 0.0 with a warning when the arc or a bus is not found in `ptdf`.

`monitored_arc` is resolved from a constraint-axis name via [`_resolve_branch_arc`], which
keeps the lookup correct for aggregated `-double_circuit` parallel branches.
"""
function _get_ptdf_shift_term(
    ptdf,
    monitored_arc::Tuple{Int,Int},
    from_bus_num::Int,
    to_bus_num::Int,
)
    bus_lookup = ptdf.lookup[1]   # bus number  -> col index
    br_lookup  = ptdf.lookup[2]   # branch arc  -> row index

    if !haskey(br_lookup, monitored_arc)
        @warn "Monitored branch arc $monitored_arc not found in PTDF; shift term set to 0."
        return 0.0
    end
    if !haskey(bus_lookup, from_bus_num) || !haskey(bus_lookup, to_bus_num)
        @warn "Bus $from_bus_num or $to_bus_num not found in PTDF; shift term set to 0."
        return 0.0
    end

    line_arc_ix = br_lookup[monitored_arc]
    from_bus_ix = bus_lookup[from_bus_num]
    to_bus_ix   = bus_lookup[to_bus_num]
    return ptdf.data[from_bus_ix, line_arc_ix] - ptdf.data[to_bus_ix, line_arc_ix]
end

"""
    add_branch_investment_variables!(decision_model, candidate_lines, T) -> variable container

Add one binary investment variable `z_k ∈ {0,1}` per entry in `candidate_lines` to the PSI
container and the underlying JuMP model, keyed by component type `T`.  Returns the variable
container indexed by candidate line name.
"""
function add_branch_investment_variables!(decision_model, candidate_lines, T)
    container  = decision_model.internal.container
    jump_model = PSI.get_jump_model(container)
    names      = get_name.(candidate_lines)

    variable = PSI.add_variable_container!(
        container,
        BranchInvestmentVariable(),
        T,
        names,
    )

    for name in names
        variable[name] = JuMP.@variable(
            jump_model,
            binary    = true,
            base_name = "BranchInvestment_$(T)_{$name}",
        )
    end
    return variable
end

"""
    add_branch_cancelling_flow_variables!(decision_model, candidate_lines, T) -> variable container

Add a continuous flow-cancelling variable `v_k[t]` per candidate line and time step to the
PSI container, keyed by component type `T`.  `v_k[t] ≈ z_k · FlowVar[k,t]` (enforced via
big-M constraints).  Returns the variable container indexed by `(candidate_line_name, t)`.
"""
function add_branch_cancelling_flow_variables!(decision_model, candidate_lines, T)
    container  = decision_model.internal.container
    jump_model = PSI.get_jump_model(container)
    names      = get_name.(candidate_lines)
    time_steps = PSI.get_time_steps(container)

    variable = PSI.add_variable_container!(
        container,
        BranchCancellingFlowVariable(),
        T,
        names,
        time_steps,
    )

    for name in names, t in time_steps
        variable[name, t] = JuMP.@variable(
            jump_model,
            base_name = "BranchCancellingFlow_$(T)_{$name, $t}",
        )
    end
    return variable
end

"""
    add_bigM_linking_constraints!(decision_model, candidate_lines, T, z_var, v_var)

Add big-M constraints linking the flow-cancelling variable `v_k[t]` to the binary investment
variable `z_k`, keyed by component type `T`:

    v_k[t] ≤  M · (1 − z_k)
    v_k[t] ≥ −M · (1 − z_k)

where M = `M_max` (global constant).  When `z_k = 1` (line built) `v_k` is forced to zero;
when `z_k = 0` (line not built) `v_k` is free within ±M.
"""
function add_bigM_linking_constraints!(decision_model, candidate_lines, T, z_var, v_var)
    container  = decision_model.internal.container
    jump_model = PSI.get_jump_model(container)
    time_steps = PSI.get_time_steps(container)

    constraint_ub =
        PSI.add_constraints_container!(
            container,
            BigMConstraint(),
            T,
            get_name.(candidate_lines),
            time_steps;
            meta = "ub"
        )
    constraint_lb =
        PSI.add_constraints_container!(
            container,
            BigMConstraint(),
            T,
            get_name.(candidate_lines),
            time_steps;
            meta = "lb"
        )

    for line in candidate_lines
        name = get_name(line)
        # v_k is bounded by the candidate's own rating (its flow when built), so a
        # rating-based big-M is the natural, non-binding choice. RTS flows exceed the old
        # fixed M_max = 10 p.u., which would have artificially constrained v_k.
        Big_M = max(get_rating(line), M_max)
        for t in time_steps
            constraint_ub[name, t] = JuMP.@constraint(jump_model, v_var[name, t] <= Big_M * (1 - z_var[name]))
            constraint_lb[name, t] = JuMP.@constraint(jump_model, v_var[name, t] >= -Big_M * (1 - z_var[name]))
        end
    end
    return
end

"""
    add_shift_terms_to_existing_line_constraints!(
        decision_model, T, candidate_lines, v_var, ptdf, sys, name_to_arc_map)

For each existing (non-candidate) branch of type `T` and each candidate line `k`, append
`Δ_{l,k} · v_k[t]` to the `FlowRateConstraint` upper and lower bounds (eq. 3).
`Δ_{l,k} = PTDF[from_k, l] − PTDF[to_k, l]`.

Iteration is over the **constraint axes** (the reduced branch names used by the model),
not over PSY components, so aggregated `-double_circuit` parallel branches are handled
correctly: each parallel pair has a single reduced constraint and is visited exactly once.
Candidate names are skipped here (their constraints are modified by
[`add_shift_terms_to_candidate_line_constraints!`]).  Returns immediately if `T` has no
`FlowRateConstraint` container in the model.
"""
function add_shift_terms_to_existing_line_constraints!(
    decision_model,
    T,
    candidate_lines,
    v_var,
    ptdf,
    sys,
    name_to_arc_map,
)
    container  = decision_model.internal.container
    time_steps = PSI.get_time_steps(container)

    ub_key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, T}("ub")
    lb_key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, T}("lb")
    (haskey(container.constraints, ub_key) && haskey(container.constraints, lb_key)) ||
        return nothing
    ub_con = container.constraints[ub_key]
    lb_con = container.constraints[lb_key]

    candidate_names = Set(get_name.(candidate_lines))
    cand_info = [
        (get_name(c), get_number(get_from(get_arc(c))), get_number(get_to(get_arc(c))))
        for c in candidate_lines
    ]

    for l_name in axes(ub_con, 1)
        l_name in candidate_names && continue
        monitored_arc = _resolve_branch_arc(name_to_arc_map, sys, T, l_name)
        for (k_name, from_num, to_num) in cand_info
            shift = _get_ptdf_shift_term(ptdf, monitored_arc, from_num, to_num)
            for t in time_steps
                set_normalized_coefficient(ub_con[l_name, t], v_var[k_name, t], shift)
                set_normalized_coefficient(lb_con[l_name, t], v_var[k_name, t], shift)
            end
        end
    end
    return nothing
end

"""
    add_shift_terms_to_candidate_line_constraints!(
        decision_model, sys, candidate_lines, T, z_var, v_var, ptdf)

Modify the `FlowRateConstraint` bounds for each candidate line to implement eq. (18):

    UB:  FlowVar[k,t] − rating_k · z_k + (Δ_{k,k} − 1) · v_k[t] + Σ_{j≠k} Δ_{k,j} · v_j[t] ≤ 0
    LB: −FlowVar[k,t] − rating_k · z_k − (Δ_{k,k} − 1) · v_k[t] − Σ_{j≠k} Δ_{k,j} · v_j[t] ≤ 0

The RHS is shifted from ±rating_k to 0.  `z_k = 0` forces `FlowVar[k,t] = 0`;
`z_k = 1` restores a ±rating_k feasible range via the `v_k` cancellation.
"""
function add_shift_terms_to_candidate_line_constraints!(
    decision_model,
    sys,
    candidate_lines,
    T,
    z_var,
    v_var,
    ptdf,
    name_to_arc_map,
)
    container  = decision_model.internal.container
    time_steps = PSI.get_time_steps(container)
    ub_key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, T}("ub")
    lb_key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, T}("lb")
    (haskey(container.constraints, ub_key) && haskey(container.constraints, lb_key)) ||
        return nothing
    ub_con = container.constraints[ub_key]
    lb_con = container.constraints[lb_key]

    for line in candidate_lines
        k_name   = get_name(line)
        arc_k    = get_arc(line)
        k_from   = get_number(get_from(arc_k))
        k_to     = get_number(get_to(arc_k))
        rating_k = get_rating(line)

        # Candidate lines are never parallel (intermediate-bus trick), so the monitored
        # arc is just the candidate's own arc.
        monitored_arc_k = _resolve_branch_arc(name_to_arc_map, sys, T, k_name)

        # Self shift: Δ_{k,k} = H_{k, from_k} - H_{k, to_k}
        self_shift = _get_ptdf_shift_term(ptdf, monitored_arc_k, k_from, k_to)

        for t in time_steps
            ub = ub_con[k_name, t]
            lb = lb_con[k_name, t]

            # --- modify RHS: from ±rating_k to 0 ---
            ub_rhs = normalized_rhs(ub)
            set_normalized_rhs(ub, ub_rhs - rating_k)
            lb_rhs = normalized_rhs(lb)
            set_normalized_rhs(lb, lb_rhs + rating_k)

            # --- binary variable with coefficient -rating_k ---
            set_normalized_coefficient(ub, z_var[k_name], -rating_k)
            set_normalized_coefficient(lb, z_var[k_name], rating_k)

            # --- self flow-cancelling variable: (Δ_{k,k} - 1) for UB, -(Δ_{k,k}-1) for LB ---
            set_normalized_coefficient(ub, v_var[k_name, t],  (self_shift - 1.0))
            set_normalized_coefficient(lb, v_var[k_name, t], (self_shift - 1.0))

            # --- cross-shift terms from other candidate lines ---
            for other in candidate_lines
                kk_name = get_name(other)
                kk_name == k_name && continue

                arc_kk    = get_arc(other)
                kk_from   = get_number(get_from(arc_kk))
                kk_to     = get_number(get_to(arc_kk))
                cross_shift = _get_ptdf_shift_term(ptdf, monitored_arc_k, kk_from, kk_to)

                set_normalized_coefficient(ub, v_var[kk_name, t], cross_shift)
                set_normalized_coefficient(lb, v_var[kk_name, t], cross_shift)
            end
        end
    end
end

# ---------------------------------------------------------------------------
# Investment cost and generation investment constraints
# ---------------------------------------------------------------------------

struct GenerationInvestmentConstraint <: PSI.ConstraintType end

"""
    add_candidate_line_investment_costs!(decision_model, z_var)

For every candidate line (those whose name contains `"candidate"`), add
`project_cost * z_k` to the objective function, where `project_cost` is
read from `get_ext(line)["project_cost"]` (defaults to 0 if absent).

`z_var` is the binary-variable container returned by
`add_flow_canceling_terms!`.
"""
function add_candidate_line_investment_costs!(decision_model, z_var)
    sys        = PSI.get_system(decision_model)
    container  = decision_model.internal.container
    jump_model = PSI.get_jump_model(container)

    lines_by_name = Dict(
        get_name(line) => line for line in get_components(PSY.ACBranch, sys)
    )

    obj = objective_function(jump_model)
    for name in axes(z_var, 1)
        line = lines_by_name[name]
        cost = get(get_ext(line), "project_cost", 0.0)
        JuMP.add_to_expression!(obj, cost, z_var[name])
    end
    set_objective_function(jump_model, obj)
    return
end

"""
    add_candidate_generation_investment_constraints!(decision_model, T) -> variable container

For every component of type `T` whose `ext` dict contains `"is_candidate" => true`:

1. Adds a binary investment variable `x_g ∈ {0,1}` (`GenerationInvestmentVariable`).
2. Adds `ActivePowerVariable[g,t] ≤ p_max_g · x_g` for all time steps
   (`GenerationInvestmentConstraint`).
3. Adds `project_cost · x_g` to the objective (`get_ext(gen)["project_cost"]`,
   defaults to 0 if absent).

Returns the variable container indexed by generator name, or `nothing` if no candidates.
"""
function add_candidate_generation_investment_constraints!(decision_model, T)
    container  = decision_model.internal.container
    jump_model = PSI.get_jump_model(container)
    time_steps = PSI.get_time_steps(container)
    sys        = PSI.get_system(decision_model)

    candidate_gens = filter(
        g -> get(get_ext(g), "is_candidate", false),
        collect(get_components(T, sys)),
    )
    isempty(candidate_gens) && return nothing

    names = get_name.(candidate_gens)

    # Binary investment variable x_g ∈ {0,1}
    x_var = PSI.add_variable_container!(
        container,
        GenerationInvestmentVariable(),
        T,
        names,
    )
    for name in names
        x_var[name] = JuMP.@variable(
            jump_model,
            binary    = true,
            base_name = "GenerationInvestment_$(T)_{$name}",
        )
    end

    # Constraint: p_g[t] ≤ p_max_g * x_g
    p_var = PSI.get_variable(container, ActivePowerVariable(), T)
    con = PSI.add_constraints_container!(
        container,
        GenerationInvestmentConstraint(),
        T,
        names,
        time_steps,
    )
    for gen in candidate_gens
        name  = get_name(gen)
        p_max = PSY.get_max_active_power(gen)
        for t in time_steps
            con[name, t] = JuMP.@constraint(
                jump_model,
                p_var[name, t] <= p_max * x_var[name],
                base_name = "GenerationInvestmentConstraint_$(T)_{$name, $t}",
            )
        end
    end

    # Add project_cost * x_g to the objective
    obj = objective_function(jump_model)
    for gen in candidate_gens
        name = get_name(gen)
        cost = get(get_ext(gen), "project_cost", 0.0)
        JuMP.add_to_expression!(obj, cost, x_var[name])
    end
    set_objective_function(jump_model, obj)

    return x_var
end


"""Variable type for total approximated line losses."""
struct LineLossTotalApproximation <: PSI.VariableType end

"""Constraint type linking bus injections to quadratic (or PWL) losses."""
struct LineLossConstraintApproximation <: PSI.ConstraintType end

"""Variable type for the per-branch linearized loss contribution (PWL loss model)."""
struct PWLBranchLossVariable <: PSI.VariableType end

"""Constraint type for a tangent-line cut lower-bounding a branch's quadratic loss curve."""
struct PWLBranchLossTangentConstraint <: PSI.ConstraintType end

"""Expression type for the PTDF branch flow augmented with flow-cancelling correction terms."""
struct PTDFBranchFlowWithFC <: PSI.ExpressionType end

PSI.should_write_resulting_value(::Type{PTDFBranchFlowWithFC}) = true
PSI.convert_result_to_natural_units(::Type{PTDFBranchFlowWithFC}) = true

function _add_existing_branch_fc_expressions!(
    container,
    T::Type,
    time_steps,
    ptdf,
    sys,
    cand_info,
    v_var,
    name_to_arc_map,
)
    key = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlow, T}("")
    if !haskey(container.expressions, key)
        return nothing
    end
    ptdf_branch = container.expressions[key]
    branch_names = axes(ptdf_branch, 1)
    expr = PSI.add_expression_container!(
        container,
        PTDFBranchFlowWithFC(),
        T,
        branch_names,
        time_steps,
    )
    for name in branch_names
        monitored_arc = _resolve_branch_arc(name_to_arc_map, sys, T, name)
        for t in time_steps
            fc_expr = copy(ptdf_branch[name, t])
            for (cand_name, from_num, to_num) in cand_info
                shift = _get_ptdf_shift_term(ptdf, monitored_arc, from_num, to_num)
                JuMP.add_to_expression!(fc_expr, shift, v_var[cand_name, t])
            end
            expr[name, t] = fc_expr
        end
    end
    return expr
end

"""
    _fc_add_ptdf_branch_flow_with_fc_expressions!(model, sys, ptdf, candidate_lines, v_var)

Build PTDFBranchFlowWithFC expression containers for PSY.Line, PSY.MonitoredLine, and
all existing transformer types (PSY.PhaseShiftingTransformer, PSY.TapTransformer,
PSY.Transformer2W) by augmenting PTDFBranchFlow with FC correction terms. Each entry
copies PTDFBranchFlow[name,t] and adds:
  existing arc:   + Σ_cand Δ_{name,cand} · v_cand[t]
  candidate arc:  + (Δ_{name,name}−1) · v_name[t] + Σ_{j≠name} Δ_{name,j} · v_j[t]
PSY.Line and PSY.MonitoredLine entries can be candidates; transformer types always use
the existing formula.
A PTDFBranchFlowWithFC container is created only for branch types whose PTDFBranchFlow
expression is present in the container.
"""
function _fc_add_ptdf_branch_flow_with_fc_expressions!(
    model::PSI.DecisionModel,
    sys::PSY.System,
    ptdf,
    candidate_lines,
    v_var,
    name_to_arc_map,
    quadratic_losses_voltage_limit::Float64 = 0.0,
)
    container = model.internal.container
    time_steps = PSI.get_time_steps(container)

    candidate_names = Set(get_name.(candidate_lines))
    cand_info = [
        (get_name(c), get_number(get_from(get_arc(c))), get_number(get_to(get_arc(c))))
        for c in candidate_lines
    ]

    # --- PSY.Line and PSY.MonitoredLine expressions ---
    line_expressions = Dict{DataType, Any}()
    for T in (PSY.Line, PSY.MonitoredLine)
        key = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlow, T}("")
        if !haskey(container.expressions, key)
            continue
        end

        ptdf_line = container.expressions[key]
        line_names = if T == PSY.MonitoredLine
            # MonitoredLine branches (candidates) must always be kept regardless of voltage limit.
            collect(axes(ptdf_line, 1))
        else
            filter(axes(ptdf_line, 1)) do name
                line = PSY.get_component(T, sys, name)
                if line === nothing
                    return true  # keep unknown / reduced names as-is; they are not easy to map back
                end
                arc = get_arc(line)
                max(get_base_voltage(get_from(arc)), get_base_voltage(get_to(arc))) >= quadratic_losses_voltage_limit
            end
        end

        expr_line = PSI.add_expression_container!(
            container,
            PTDFBranchFlowWithFC(),
            T,
            line_names,
            time_steps,
        )

        for name in line_names
            monitored_arc = _resolve_branch_arc(name_to_arc_map, sys, T, name)
            is_candidate = name in candidate_names
            for t in time_steps
                expr_line[name, t] = copy(ptdf_line[name, t])

                if is_candidate
                    # Candidate arc: self coefficient is (shift - 1), cross coefficient is shift
                    for (cand_name, from_num, to_num) in cand_info
                        shift = _get_ptdf_shift_term(ptdf, monitored_arc, from_num, to_num)
                        coeff = cand_name == name ? shift - 1.0 : shift
                        JuMP.add_to_expression!(expr_line[name, t], coeff, v_var[cand_name, t])
                    end
                else
                    # Existing arc: each candidate contributes shift · v_cand[t]
                    for (cand_name, from_num, to_num) in cand_info
                        shift = _get_ptdf_shift_term(ptdf, monitored_arc, from_num, to_num)
                        JuMP.add_to_expression!(expr_line[name, t], shift, v_var[cand_name, t])
                    end
                end
            end
        end
        line_expressions[T] = expr_line
    end

    # --- Existing (non-candidate) branch types ---
    for T in (PSY.PhaseShiftingTransformer, PSY.TapTransformer, PSY.Transformer2W)
        _add_existing_branch_fc_expressions!(
            container, T, time_steps, ptdf, sys, cand_info, v_var, name_to_arc_map,
        )
    end

    return line_expressions
end

"""
Add continuous loss variables to the model, one per reference bus per time step.
"""
function _fc_add_loss_variables!(model::PSI.DecisionModel)
    container = model.internal.container
    time_steps = PSI.get_time_steps(container)
    con_bal = PSI.get_constraint(container, CopperPlateBalanceConstraint(), PSY.System)
    ref_buses = axes(con_bal, 1)

    variable = PSI.add_variable_container!(
        container,
        LineLossTotalApproximation(),
        PSY.System,
        ref_buses,
        time_steps,
    )
    for ref_bus in ref_buses, t in time_steps
        variable[ref_bus, t] = JuMP.@variable(
            PSI.get_jump_model(container),
            base_name = "LineLossTotalApproximation_{$ref_bus}_{$t}"
        )
    end
    return variable
end

"""
Add the loss variable to the copper plate balance (quadratic variant: RHS stays zero).
"""
function _fc_add_loss_to_copperplate_balance!(model::PSI.DecisionModel, loss_variable)
    container = model.internal.container
    time_steps = PSI.get_time_steps(container)
    con_bal = PSI.get_constraint(container, CopperPlateBalanceConstraint(), PSY.System)
    for ref_bus in axes(con_bal, 1), t in time_steps
        JuMP.set_normalized_coefficient(con_bal[ref_bus, t], loss_variable[ref_bus, t], 1)
    end
end

function _ei_arc_reference_buses(ptdf, ref_buses)
    Set(ref_buses) == Set(keys(ptdf.subnetwork_axes)) ||
        error("Copperplate balance reference buses do not match PTDF subnetworks")
    bus_refs = Dict{Int, Int}()
    for (ref_bus, (buses, _)) in ptdf.subnetwork_axes, bus in buses
        haskey(bus_refs, bus) && error("PTDF bus $bus belongs to multiple subnetworks")
        bus_refs[bus] = ref_bus
    end
    # Subnetwork arc axes can be stale after zero-impedance bus merges.
    arc_refs = Dict{Tuple{Int, Int}, Int}()
    for arc in ptdf.axes[2]
        from_ref = get(bus_refs, arc[1], nothing)
        to_ref = get(bus_refs, arc[2], nothing)
        (isnothing(from_ref) || isnothing(to_ref) || from_ref != to_ref) &&
            error("PTDF arc $arc does not connect buses in the same subnetwork")
        arc_refs[arc] = from_ref
    end
    return arc_refs
end

function _ei_branch_names_by_reference(sys, ptdf, T, names, ref_buses, arc_refs)
    names_by_ref = Dict(ref_bus => String[] for ref_bus in ref_buses)
    name_to_arc_map = ptdf.network_reduction_data.name_to_arc_map
    for name in names
        arc = _resolve_branch_arc(name_to_arc_map, sys, T, name)
        haskey(arc_refs, arc) || error("Branch $name ($T) has no PTDF subnetwork for arc $arc")
        push!(names_by_ref[arc_refs[arc]], name)
    end
    return names_by_ref
end

"""
    _resistance_by_reduced_name(sys, T, reduced_names, ptdf) -> Dict{String, Float64}

Map each *reduced* branch name (as used on the model axes, possibly `-double_circuit`) of
type `T` to an equivalent resistance.  A direct branch keeps its own `r`; an aggregated
parallel group uses the parallel combination `R_eq = 1 / Σ_i (1/R_i)` over its constituent
PSY components, resolved via `component_to_reduction_name_map`.
"""
function _resistance_by_reduced_name(sys, T, reduced_names, ptdf)
    nrd = ptdf.network_reduction_data
    agg_to_inds = Dict{String, Vector{String}}()
    if haskey(nrd.component_to_reduction_name_map, T)
        for (ind, agg) in nrd.component_to_reduction_name_map[T]
            push!(get!(agg_to_inds, agg, String[]), ind)
        end
    end

    R = Dict{String, Float64}()
    for name in reduced_names
        comp = PSY.get_component(T, sys, name)
        if comp !== nothing
            R[name] = get_r(comp)
        elseif haskey(agg_to_inds, name)
            ginv = sum(1.0 / get_r(PSY.get_component(T, sys, i)) for i in agg_to_inds[name])
            R[name] = 1.0 / ginv
        else
            @warn "No resistance found for reduced branch `$name` ($T); using 0."
            R[name] = 0.0
        end
    end
    return R
end

"""
    _rating_by_reduced_name(sys, T, reduced_names, ptdf) -> Dict{String, Float64}

Map each *reduced* branch name of type `T` to a flow rating, used as the ± range for the
piecewise-linear loss breakpoints. A direct branch keeps its own rating; an aggregated
parallel group sums the constituent ratings (thermal ratings combine additively, unlike
resistance). Falls back to `M_max` when no rating can be resolved.
"""
function _rating_by_reduced_name(sys, T, reduced_names, ptdf)
    nrd = ptdf.network_reduction_data
    agg_to_inds = Dict{String, Vector{String}}()
    if haskey(nrd.component_to_reduction_name_map, T)
        for (ind, agg) in nrd.component_to_reduction_name_map[T]
            push!(get!(agg_to_inds, agg, String[]), ind)
        end
    end

    rating = Dict{String, Float64}()
    for name in reduced_names
        comp = PSY.get_component(T, sys, name)
        if comp !== nothing
            rating[name] = get_rating(comp)
        elseif haskey(agg_to_inds, name)
            rating[name] = sum(get_rating(PSY.get_component(T, sys, i)) for i in agg_to_inds[name])
        else
            @warn "No rating found for reduced branch `$name` ($T); using M_max as fallback."
            rating[name] = M_max
        end
    end
    return rating
end

"""
    _fc_add_pwl_loss_constraints!(model, sys, ptdf; line_names, candidate_line_names, num_segments)

Piecewise-linear replacement for [`_fc_add_quadratic_loss_constraints!`](@ref). Each
branch's quadratic loss `R * flow^2` (`R > 0`, hence convex) is represented by a
continuous, non-negative variable `loss_branch[name, t]` lower-bounded by
`num_segments + 1` tangent-line cuts taken at evenly spaced flow breakpoints in
`[-rating, rating]`:

    loss_branch[name, t] >= R * (2*b*flow[name, t] - b^2)   for each breakpoint b

Tangent lines to a convex function always lie below it, so this is a valid relaxation;
their pointwise maximum is a piecewise-linear *lower* envelope of `R * flow^2` that tightens
as `num_segments` grows. The model remains a linear MILP without extra binary/SOS
variables. When extra losses are costly, the optimizer pushes `loss_branch` down to
the envelope. Otherwise, for example with surplus generation or negative costs,
modeled losses can exceed even the true quadratic losses.
"""
function _fc_add_pwl_loss_constraints!(
    model::PSI.DecisionModel,
    sys::PSY.System,
    ptdf;
    line_names = nothing,
    candidate_line_names = nothing,
    num_segments::Int = 10,
)
    container = model.internal.container
    jump_model = PSI.get_jump_model(container)
    time_steps = PSI.get_time_steps(container)

    loss_variable = PSI.get_variable(container, LineLossTotalApproximation(), PSY.System)
    ref_buses = axes(loss_variable, 1)
    arc_refs = _ei_arc_reference_buses(ptdf, ref_buses)

    constraint = PSI.add_constraints_container!(
        container,
        LineLossConstraintApproximation(),
        PSY.System,
        ref_buses,
        time_steps,
    )

    keep_name = name -> isnothing(line_names) || name in line_names ||
        (!isnothing(candidate_line_names) && name in candidate_line_names)

    branch_loss_vars = []
    for T in (
        PSY.Line,
        PSY.MonitoredLine,
    #    PSY.PhaseShiftingTransformer,
    #    PSY.TapTransformer,
    #    PSY.Transformer2W,
    )
        key = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlowWithFC, T}("")
        if !haskey(container.expressions, key)
            continue
        end
        fc = container.expressions[key]
        names = filter(keep_name, axes(fc, 1))
        isempty(names) && continue
        R_dict = _resistance_by_reduced_name(sys, T, names, ptdf)
        rating_dict = _rating_by_reduced_name(sys, T, names, ptdf)

        loss_var = PSI.add_variable_container!(
            container,
            PWLBranchLossVariable(),
            T,
            names,
            time_steps,
        )
        tangent_con = PSI.add_constraints_container!(
            container,
            PWLBranchLossTangentConstraint(),
            T,
            names,
            time_steps,
            1:(num_segments + 1),
        )

        for name in names
            R = R_dict[name]
            breakpoints = range(-rating_dict[name], rating_dict[name]; length = num_segments + 1)
            for t in time_steps
                loss_var[name, t] = JuMP.@variable(
                    jump_model,
                    lower_bound = 0.0,
                    base_name = "PWLBranchLoss_$(T)_{$name, $t}",
                )
                for (i, b) in enumerate(breakpoints)
                    tangent_con[name, t, i] = JuMP.@constraint(
                        jump_model,
                        loss_var[name, t] >= R * (2 * b * fc[name, t] - b^2),
                    )
                end
            end
        end
        names_by_ref = _ei_branch_names_by_reference(sys, ptdf, T, names, ref_buses, arc_refs)
        push!(branch_loss_vars, (loss_var, names_by_ref))
    end

    for ref_bus in ref_buses, t in time_steps
        constraint[ref_bus, t] = JuMP.@constraint(
            jump_model,
            loss_variable[ref_bus, t] ==
            -sum(
                loss_var[name, t]
                for (loss_var, names_by_ref) in branch_loss_vars
                for name in names_by_ref[ref_bus];
                init = 0.0,
            )
        )
    end
end

"""
    validate_pwl_vs_quadratic_losses(pwl_model, sys, ptdf;
        line_names = nothing, candidate_line_names = nothing) -> NamedTuple

Check, on an already-`solve!`d PWL flow-cancelling model (see
[`_fc_add_pwl_loss_constraints!`](@ref)), how closely its linearized
`PWLBranchLossVariable` tracks the true quadratic loss `R * flow^2` evaluated at the
realized optimal flows. `line_names`/`candidate_line_names` should match the filters used
to build `pwl_model`.

Reports and returns, per branch/time-step and in aggregate:
- `true_loss`: `R * flow^2` reconstructed from the solved `PTDFBranchFlowWithFC` flow,
- `modeled_loss`: the solved `PWLBranchLossVariable` value,
- `abs_gap`/`rel_gap`: `modeled_loss - true_loss` and its relative counterpart,
- total system losses under both the true quadratic evaluation and the PWL model
  (`LineLossTotalApproximation`).

Near-zero gaps mean the tangent-cut envelope was tight at the solution found.
"""
function validate_pwl_vs_quadratic_losses(
    pwl_model::PSI.DecisionModel,
    sys::PSY.System,
    ptdf;
    line_names = nothing,
    candidate_line_names = nothing,
)
    pwl_container = pwl_model.internal.container

    jump_model = pwl_container.JuMPmodel
    JuMP.result_count(jump_model) > 0 || error(
        "No solution available (termination status: ",
        JuMP.termination_status(jump_model), "). Model was not solved or is infeasible.",
    )

    total_modeled_loss = begin
        loss_var = PSI.get_variable(pwl_container, LineLossTotalApproximation(), PSY.System)
        -sum(JuMP.value(loss_var[rb, t]) for rb in axes(loss_var, 1), t in axes(loss_var, 2))
    end

    keep_name = name -> isnothing(line_names) || name in line_names ||
        (!isnothing(candidate_line_names) && name in candidate_line_names)
    time_steps = PSI.get_time_steps(pwl_container)

    tightness = NamedTuple[]
    for T in (PSY.MonitoredLine,PSY.Line)
        key = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlowWithFC, T}("")
        haskey(pwl_container.expressions, key) || continue
        fc = pwl_container.expressions[key]
        names = filter(keep_name, axes(fc, 1))
        isempty(names) && continue
        R_dict = _resistance_by_reduced_name(sys, T, names, ptdf)
        loss_var = PSI.get_variable(pwl_container, PWLBranchLossVariable(), T)

        for name in names, t in time_steps
            flow_val = JuMP.value(fc[name, t])
            true_loss = R_dict[name] * flow_val^2
            modeled_loss = JuMP.value(loss_var[name, t])
            abs_gap = modeled_loss - true_loss
            rel_gap = true_loss > 1e-9 ? abs_gap / true_loss : 0.0
            push!(
                tightness,
                (branch = name, t = t, flow = flow_val, true_loss = true_loss,
                    modeled_loss = modeled_loss, abs_gap = abs_gap, rel_gap = rel_gap),
            )
        end
    end

    total_true_loss = sum(r.true_loss for r in tightness; init = 0.0)
    max_abs_gap = isempty(tightness) ? 0.0 : maximum(abs(r.abs_gap) for r in tightness)
    max_rel_gap = isempty(tightness) ? 0.0 : maximum(abs(r.rel_gap) for r in tightness)

    println("=== PWL vs. true quadratic loss validation ===")
    println("Total system losses (PWL model):        ", total_modeled_loss)
    println("Total true quadratic loss (reconstructed): ", total_true_loss)
    println("Max |PWL - true quadratic| branch/timestep loss gap: ", max_abs_gap)
    println("Max relative branch/timestep loss gap:               ", max_rel_gap)

    return (
        total_modeled_loss = total_modeled_loss,
        total_true_loss = total_true_loss,
        branch_loss_tightness = tightness,
        max_abs_gap = max_abs_gap,
        max_rel_gap = max_rel_gap,
    )
end

function _ei_add_quadratic_loss_constraints!(model, system, ptdf; line_names, candidate_names)
    container = model.internal.container
    loss = PSI.get_variable(container, LineLossTotalApproximation(), PSY.System)
    times = PSI.get_time_steps(container)
    ref_buses = axes(loss, 1)
    arc_refs = _ei_arc_reference_buses(ptdf, ref_buses)
    constraints = PSI.add_constraints_container!(
        container, LineLossConstraintApproximation(), PSY.System, ref_buses, times,
    )
    branch_data = []
    for T in (PSY.Line, PSY.MonitoredLine)
        key = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlowWithFC, T}("")
        haskey(container.expressions, key) || continue
        flows = container.expressions[key]
        names = filter(
            name -> isnothing(line_names) || name in line_names || name in candidate_names,
            axes(flows, 1),
        )
        resistance = _resistance_by_reduced_name(system, T, names, ptdf)
        names_by_ref = _ei_branch_names_by_reference(system, ptdf, T, names, ref_buses, arc_refs)
        push!(branch_data, (flows, names_by_ref, resistance))
    end
    for ref_bus in ref_buses, t in times
        constraints[ref_bus, t] = JuMP.@constraint(
            PSI.get_jump_model(container),
            loss[ref_bus, t] == -sum(
                resistance[name] * flows[name, t]^2
                for (flows, names_by_ref, resistance) in branch_data for name in names_by_ref[ref_bus];
                init = 0.0,
            ),
        )
    end
end

function _filter_ei_candidate_lines!(candidates, constraints)
    isempty(candidates) && return candidates
    bounds = map(("ub", "lb")) do bound
        key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, MonitoredLine}(bound)
        bound => (haskey(constraints, key) ? axes(constraints[key], 1) : nothing)
    end
    filter!(candidates) do line
        name = PSY.get_name(line)
        missing_bounds = [bound for (bound, names) in bounds if isnothing(names) || name ∉ names]
        if !isempty(missing_bounds)
            @warn "Excluding candidate line because its flow constraints are missing" candidate=name missing_bounds
            return false
        end
        return true
    end
    return candidates
end

"""
    build_ei_flow_canceling_model(system; optimizer, losses = :none, ...)

Build an EI ED investment model with flow-cancelling corrections. `losses` is
`:none`, `:quadratic`, or `:pwl`; the latter two include Line and MonitoredLine
losses. Candidate lines must have `is_candidate` and `project_cost` in `ext`.
This function converts candidate Lines to MonitoredLines in `system` and protects
their endpoints and recorded intermediate buses from network reduction. Additional
buses in low-impedance merge groups may also be protected. Candidates without
both flow-bound constraints are excluded from investment and a warning is emitted;
the built network itself is not changed.
"""
function build_ei_flow_canceling_model(
    system::PSY.System;
    optimizer,
    device_models = EI_ED_MODELS,
    voltage_threshold::Real = 500.0,
    reduce_radial_branches::Bool = false,
    branch_slacks::Bool = false,
    losses::Symbol = :none,
    quadratic_losses_voltage_limit::Float64 = 0.0,
    quadratic_loss_line_names = nothing,
    num_pwl_segments::Int = 10,
)
    losses in (:none, :quadratic, :pwl) ||
        throw(ArgumentError("losses must be :none, :quadratic, or :pwl"))
    num_pwl_segments > 0 || throw(ArgumentError("num_pwl_segments must be positive"))
    for T in (Line, MonitoredLine)
        get(device_models, T, nothing) === StaticBranch ||
            throw(ArgumentError("flow cancelling requires $T => StaticBranch"))
    end
    is_candidate = line -> get(PSY.get_ext(line), "is_candidate", false)
    for line in PSY.get_components(is_candidate, Line, system)
        haskey(PSY.get_ext(line), "project_cost") ||
            error("Candidate line $(PSY.get_name(line)) has no project_cost")
    end
    for line in collect(PSY.get_components(is_candidate, Line, system))
        PSY.convert_component!(system, line, MonitoredLine)
    end
    candidates = collect(PSY.get_components(is_candidate, MonitoredLine, system))
    for line in candidates
        PSY.get_available(line) || error("Candidate line $(PSY.get_name(line)) is unavailable")
        haskey(PSY.get_ext(line), "project_cost") ||
            error("Candidate line $(PSY.get_name(line)) has no project_cost")
    end
    for T in (ThermalStandard, RenewableDispatch)
        for gen in PSY.get_components(g -> get(PSY.get_ext(g), "is_candidate", false), T, system)
            haskey(PSY.get_ext(gen), "project_cost") ||
                error("Candidate generator $(PSY.get_name(gen)) has no project_cost")
        end
    end
    ybus = _ei_ybus(system, reduce_radial_branches)
    ptdf = PTDF(ybus)
    template = make_ei_template(
        system; device_models, ptdf, voltage_threshold, reduce_radial_branches, branch_slacks,
    )
    set_device_model!(
        template,
        DeviceModel(
            MonitoredLine,
            StaticBranch;
            use_slacks = false,
        ),
    )
    model = DecisionModel(
        template, system;
        name = "EI_SCED",
        optimizer = optimizer,
        check_numerical_bounds = false,
        store_variable_names = true,
        calculate_conflict = true
    )
    build!(model; output_dir = mktempdir(; cleanup = true))
    network = PSI.get_network_model(PSI.get_template(model))
    ptdf = PSI.get_PTDF_matrix(network)

    _filter_ei_candidate_lines!(candidates, model.internal.container.constraints)
    reduction_data = PSI.get_network_reduction(network)
    name_to_arc_map = reduction_data.name_to_arc_map
    z = add_branch_investment_variables!(model, candidates, MonitoredLine)
    v = add_branch_cancelling_flow_variables!(model, candidates, MonitoredLine)
    add_bigM_linking_constraints!(model, candidates, MonitoredLine, z, v)
    for T in (Line, MonitoredLine)
        add_shift_terms_to_existing_line_constraints!(model, T, candidates, v, ptdf, system, name_to_arc_map)
    end
    add_shift_terms_to_candidate_line_constraints!(
        model, system, candidates, MonitoredLine, z, v, ptdf, name_to_arc_map,
    )
    add_candidate_line_investment_costs!(model, z)
    for T in (ThermalStandard, RenewableDispatch)
        add_candidate_generation_investment_constraints!(model, T)
    end
    _fc_add_ptdf_branch_flow_with_fc_expressions!(
        model, system, ptdf, candidates, v, name_to_arc_map, quadratic_losses_voltage_limit,
    )
    if losses != :none
        loss = _fc_add_loss_variables!(model)
        _fc_add_loss_to_copperplate_balance!(model, loss)
        candidate_names = PSY.get_name.(candidates)
        if losses == :quadratic
            _ei_add_quadratic_loss_constraints!(
                model, system, ptdf; line_names = quadratic_loss_line_names, candidate_names,
            )
        else
            _fc_add_pwl_loss_constraints!(
                model, system, ptdf;
                line_names = quadratic_loss_line_names,
                candidate_line_names = candidate_names,
                num_segments = num_pwl_segments,
            )
        end
    end
    return model, ptdf
end
