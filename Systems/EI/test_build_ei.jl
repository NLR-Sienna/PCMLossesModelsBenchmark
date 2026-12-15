using Test
using PowerSystemCaseBuilder
using HiGHS

include(joinpath(@__DIR__, "..", "..", "jz_test_pwl_losses_ei.jl"))
include(joinpath(@__DIR__, "..", "RTS", "build_rts.jl"))

@testset "EI flow-cancelling builder" begin
    sys = build_system(PSITestSystems, "c_sys5_uc"; add_single_time_series = true, skip_serialization = true)
    transform_single_time_series!(sys, Hour(2), Hour(2))
    optimizer = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)
    selection_system = deepcopy(sys)
    arcs, arc_buses, gens = find_ei_candidate_lines_and_gens(
        selection_system, 1, 0; optimizer, voltage_threshold = 0, violation_only = false,
    )
    @test length(arcs) == length(arc_buses) == 1
    @test isempty(gens)
    lines = collect(get_components(Line, sys))
    convert_component!(sys, lines[1], MonitoredLine)
    _rts_replace_line_with_candidate!(
        sys, lines[2], "ei_candidate_line";
        candidate_ext = Dict{String, Any}("is_candidate" => true, "project_cost" => 1000.0),
    )
    @testset "Candidate flow-bound filtering" begin
        empty_model = (internal = (container = (constraints = Dict(),),),)
        @test_logs (:warn, r"constraint count is unavailable") _count_modeled_existing_line_thermal_limit_constraints(
            empty_model; allow_missing = true,
        ) === nothing
        candidates = collect(Iterators.take(get_components(Line, sys), 3))
        names = get_name.(candidates)
        ub_key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, MonitoredLine}("ub")
        lb_key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, MonitoredLine}("lb")
        bounds(axis) = JuMP.Containers.DenseAxisArray(zeros(length(axis), 1), axis, [1])
        constraints = Dict(
            ub_key => bounds(names[[1, 2]]),
            lb_key => bounds(names[[1, 3]]),
        )
        @test_logs (:warn, r"Excluding candidate line") (:warn, r"Excluding candidate line") begin
            _filter_ei_candidate_lines!(candidates, constraints)
        end
        @test get_name.(candidates) == names[[1]]

        missing = [get_component(Line, sys, names[2])]
        @test_logs (:warn, r"Excluding candidate line") _filter_ei_candidate_lines!(missing, constraints)
        @test isempty(missing)
        for missing_constraints in (Dict(ub_key => constraints[ub_key]), empty(constraints))
            missing = [get_component(Line, sys, names[1])]
            @test_logs (:warn, r"Excluding candidate line") _filter_ei_candidate_lines!(
                missing, missing_constraints,
            )
            @test isempty(missing)
        end
    end
    add_candidate_generators_to_network!(
        sys, Any[first(get_components(ThermalStandard, sys))],
    )
    @test EI_UC_MODELS[ThermalStandard] == ThermalBasicUnitCommitment
    @test EI_ED_MODELS[ThermalStandard] == ThermalBasicDispatch
    @test_throws ArgumentError make_ei_template(sys; voltage_threshold = -1)
    @test_throws ArgumentError build_ei_flow_canceling_model(sys; optimizer, losses = :invalid)

    template = make_ei_template(sys; device_models = EI_UC_MODELS, voltage_threshold = 500)
    filter_line = PSI.get_model(template, Line).attributes["filter_function"]
    line = first(get_components(l -> !get(get_ext(l), "is_candidate", false), Line, sys))
    from_bus, to_bus = get_from(get_arc(line)), get_to(get_arc(line))
    @test_logs (:warn, r"not in name_to_arc_map") _resolve_branch_arc(
        Dict(), sys, Line, get_name(line) * "-double_circuit",
    ) == (get_number(from_bus), get_number(to_bus))
    from_voltage, to_voltage = get_base_voltage(from_bus), get_base_voltage(to_bus)
    set_base_voltage!(from_bus, 500.0)
    set_base_voltage!(to_bus, 499.0)
    @test !filter_line(line)
    set_base_voltage!(to_bus, 500.0)
    @test filter_line(line)
    set_base_voltage!(from_bus, from_voltage)
    set_base_voltage!(to_bus, to_voltage)
    @test filter_line(get_component(Line, sys, "ei_candidate_line"))

    for losses in (:none, :pwl, :quadratic)
        case = deepcopy(sys)
        case_optimizer = losses == :quadratic ?
            optimizer_with_attributes(() -> JuMP.MOI.Utilities.MockOptimizer(
                JuMP.MOI.Utilities.UniversalFallback(JuMP.MOI.Utilities.Model{Float64}()),
            )) : optimizer
        model, ptdf = build_ei_flow_canceling_model(
            case; optimizer = case_optimizer, voltage_threshold = 0, losses, num_pwl_segments = 4,
        )
        @test ptdf === PSI.get_PTDF_matrix(PSI.get_network_model(PSI.get_template(model)))
        @test get_component(MonitoredLine, case, "ei_candidate_line") !== nothing
        container = model.internal.container
        investments = PSI.get_variable(container, BranchInvestmentVariable(), MonitoredLine)
        @test collect(axes(investments, 1)) == ["ei_candidate_line"]
        gen_investments = PSI.get_variable(container, GenerationInvestmentVariable(), ThermalStandard)
        @test length(axes(gen_investments, 1)) == 1
        flows = PSI.get_expression(container, PTDFBranchFlowWithFC(), MonitoredLine)
        @test length(axes(flows, 1)) >= 2
        if losses != :quadratic
            solve!(model)
            @test JuMP.termination_status(PSI.get_jump_model(container)) == JuMP.MOI.OPTIMAL
            if losses == :pwl
                validation = validate_pwl_vs_quadratic_losses(model, case, ptdf)
                @test !isempty(validation.branch_loss_tightness)
            end
        end
        if losses != :none
            loss_var = PSI.get_variable(container, LineLossTotalApproximation(), PSY.System)
            @test length(axes(loss_var, 2)) == 2
        end
    end

    case = deepcopy(sys)
    get_ext(get_component(Line, case, "ei_candidate_line"))["is_candidate"] = false
    model, _ = build_ei_flow_canceling_model(case; optimizer, voltage_threshold = 0)
    investments = PSI.get_variable(model.internal.container, BranchInvestmentVariable(), MonitoredLine)
    @test isempty(axes(investments, 1))
    solve!(model)
    @test JuMP.termination_status(PSI.get_jump_model(model.internal.container)) == JuMP.MOI.OPTIMAL
end

@testset "EI candidate selection uses the modeled reduction" begin
    sys = build_system(PSITestSystems, "c_sys5_uc"; add_single_time_series = true, skip_serialization = true)
    transform_single_time_series!(sys, Hour(2), Hour(2))
    line = get_component(Line, sys, "1")
    set_r!(line, 0.0)
    set_x!(line, 0.0001)
    optimizer = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)

    for radial in (false, true)
        case = deepcopy(sys)
        reductions = radial ? PNM.NetworkReduction[PNM.RadialReduction()] : PNM.NetworkReduction[]
        unprotected = PNM.Ybus(case; network_reductions = reductions)
        PNM.populate_branch_maps_by_type!(PNM.get_network_reduction_data(unprotected))
        @test !haskey(
            get(PNM.get_network_reduction_data(unprotected).component_to_reduction_name_map, Line, Dict()),
            "1",
        )
        protected = PTDF(PNM.Ybus(case; irreducible_buses = Set([1, 2]), network_reductions = reductions))
        template = make_ei_template(case; ptdf = protected, voltage_threshold = 0, reduce_radial_branches = radial)
        model = DecisionModel(template, case; optimizer, name = "EI_selection_reduction_test")
        build!(model; output_dir = mktempdir(; cleanup = true))
        solve!(model)
        @test JuMP.termination_status(PSI.get_jump_model(model.internal.container)) == JuMP.MOI.OPTIMAL
        network = PSI.get_network_model(PSI.get_template(model))
        reduction_data = PSI.get_network_reduction(network)
        @test reduction_data.component_to_reduction_name_map[Line]["1"] == "1"
        used_ptdf = PSI.get_PTDF_matrix(network)
        @test _ei_candidate_ptdf_arc(used_ptdf, get_arc(get_component(Line, case, "1"))) in
            PNM.get_arc_axis(used_ptdf)
        arcs, _ = find_candidate_lines_for_upgrade(
            case, OptimizationProblemResults(model), 1, reduction_data; violation_only = false,
        )
        @test length(arcs) == 1
    end
end

@testset "EI losses on multiple AC subnetworks" begin
    sys = build_system(PSITestSystems, "c_sys5_uc"; add_single_time_series = true, skip_serialization = true)
    transform_single_time_series!(sys, Hour(2), Hour(2))
    for name in ("1", "5")
        remove_component!(sys, get_component(Line, sys, name))
    end
    bus3 = only(get_components(bus -> get_number(bus) == 3, ACBus, sys))
    set_bustype!(bus3, ACBusTypes.REF)
    optimizer = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)

    for losses in (:pwl, :quadratic)
        case_optimizer = losses == :quadratic ?
            optimizer_with_attributes(() -> JuMP.MOI.Utilities.MockOptimizer(
                JuMP.MOI.Utilities.UniversalFallback(JuMP.MOI.Utilities.Model{Float64}()),
            )) : optimizer
        case = deepcopy(sys)
        model, ptdf = build_ei_flow_canceling_model(
            case; optimizer = case_optimizer, voltage_threshold = 0, losses, num_pwl_segments = 4,
        )
        container = model.internal.container
        loss_var = PSI.get_variable(container, LineLossTotalApproximation(), PSY.System)
        balances = PSI.get_constraint(container, CopperPlateBalanceConstraint(), PSY.System)
        constraints = PSI.get_constraint(container, LineLossConstraintApproximation(), PSY.System)
        refs = axes(loss_var, 1)
        @test length(refs) == 2
        arc_refs = _ei_arc_reference_buses(ptdf, refs)
        flows = PSI.get_expression(container, PTDFBranchFlowWithFC(), Line)
        names = axes(flows, 1)
        grouped = _ei_branch_names_by_reference(case, ptdf, Line, names, refs, arc_refs)
        @test Set(grouped[3]) == Set(["4"])
        @test Set(grouped[4]) == Set(["2", "3", "6"])
        resistance = _resistance_by_reduced_name(case, Line, names, ptdf)
        for ref in refs, t in axes(loss_var, 2)
            @test JuMP.normalized_coefficient(balances[ref, t], loss_var[ref, t]) == 1
            for other in refs
                ref == other && continue
                @test JuMP.normalized_coefficient(balances[ref, t], loss_var[other, t]) == 0
            end
            if losses == :pwl
                branch_loss = PSI.get_variable(container, PWLBranchLossVariable(), Line)
                for name in names
                    @test JuMP.normalized_coefficient(constraints[ref, t], branch_loss[name, t]) ==
                        (name in grouped[ref] ? 1 : 0)
                end
            else
                expected = loss_var[ref, t] +
                    sum(resistance[name] * flows[name, t]^2 for name in grouped[ref])
                actual = JuMP.constraint_object(constraints[ref, t]).func -
                    JuMP.normalized_rhs(constraints[ref, t])
                @test JuMP.isequal_canonical(actual, expected)
            end
        end
        if losses == :pwl
            solve!(model)
            @test JuMP.termination_status(PSI.get_jump_model(container)) == JuMP.MOI.OPTIMAL
            validation = validate_pwl_vs_quadratic_losses(model, case, ptdf)
            branch_total = sum(r.modeled_loss for r in validation.branch_loss_tightness)
            @test validation.total_modeled_loss ≈ branch_total atol = 1e-6
        end
    end
end

@testset "EI losses after merged bus reduction" begin
    sys = build_system(PSITestSystems, "c_sys5_uc"; add_single_time_series = true, skip_serialization = true)
    transform_single_time_series!(sys, Hour(2), Hour(2))
    for name in ("1", "5")
        remove_component!(sys, get_component(Line, sys, name))
    end
    bus3 = only(get_components(bus -> get_number(bus) == 3, ACBus, sys))
    set_bustype!(bus3, ACBusTypes.REF)
    buses = Dict(get_number(bus) => bus for bus in get_components(ACBus, sys))
    bus6 = ACBus(;
        number = 6, name = "test_bus_6", available = true, bustype = ACBusTypes.PQ,
        angle = 0.0, magnitude = 1.0, voltage_limits = get_voltage_limits(buses[4]),
        base_voltage = get_base_voltage(buses[4]), area = get_area(buses[4]),
        load_zone = get_load_zone(buses[4]),
    )
    add_component!(sys, bus6)
    for (name, other) in (("merge_test_5_6", buses[5]), ("merge_test_4_6", buses[4]))
        add_component!(
            sys,
            Line(;
                name, available = true, active_power_flow = 0.0, reactive_power_flow = 0.0,
                arc = Arc(; from = other, to = bus6), r = 0.01, x = 0.1,
                b = (from = 0.0, to = 0.0), rating = 5.0,
                angle_limits = (min = -1.0, max = 1.0),
            ),
        )
    end
    merged_line = get_component(Line, sys, "3")
    set_r!(merged_line, 0.0)
    set_x!(merged_line, 1e-8)
    ptdf = PTDF(_ei_ybus(sys, false))
    original_arc = get_arc(get_component(Line, sys, "merge_test_5_6"))
    @test _ei_candidate_ptdf_arc(ptdf, original_arc) == (1, 6)
    @test _ei_candidate_ptdf_arc(ptdf, Arc(; from = bus6, to = buses[5])) == (1, 6)
    @test ptdf[_ei_candidate_ptdf_arc(ptdf, original_arc), :] == ptdf[(1, 6), :]
    @test_throws ErrorException _ei_candidate_ptdf_arc(ptdf, get_arc(merged_line))
    optimizer = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)

    for reduce_radial_branches in (false, true), losses in (:pwl, :quadratic)
        case_optimizer = losses == :quadratic ?
            optimizer_with_attributes(() -> JuMP.MOI.Utilities.MockOptimizer(
                JuMP.MOI.Utilities.UniversalFallback(JuMP.MOI.Utilities.Model{Float64}()),
            )) : optimizer
        case = deepcopy(sys)
        model, ptdf = build_ei_flow_canceling_model(
            case; optimizer = case_optimizer, voltage_threshold = 0, losses,
            reduce_radial_branches, branch_slacks = true, num_pwl_segments = 4,
        )
        container = model.internal.container
        loss_var = PSI.get_variable(container, LineLossTotalApproximation(), PSY.System)
        refs = axes(loss_var, 1)
        arc = first(ptdf.network_reduction_data.name_to_arc_map[Line]["merge_test_5_6"])
        @test arc == (1, 6)
        @test all(arc ∉ axes[2] for axes in values(ptdf.subnetwork_axes))
        arc_refs = _ei_arc_reference_buses(ptdf, refs)
        @test arc_refs[arc] == 4
        constraints = PSI.get_constraint(container, LineLossConstraintApproximation(), PSY.System)
        flows = PSI.get_expression(container, PTDFBranchFlowWithFC(), Line)
        for ref in refs, t in axes(loss_var, 2)
            if losses == :pwl
                branch_loss = PSI.get_variable(container, PWLBranchLossVariable(), Line)
                @test JuMP.normalized_coefficient(
                    constraints[ref, t], branch_loss["merge_test_5_6", t],
                ) == (ref == 4 ? 1 : 0)
            else
                grouped = _ei_branch_names_by_reference(
                    case, ptdf, Line, axes(flows, 1), refs, arc_refs,
                )
                resistance = _resistance_by_reduced_name(case, Line, axes(flows, 1), ptdf)
                expected = loss_var[ref, t] +
                    sum(resistance[name] * flows[name, t]^2 for name in grouped[ref]; init = 0.0)
                actual = JuMP.constraint_object(constraints[ref, t]).func -
                    JuMP.normalized_rhs(constraints[ref, t])
                @test JuMP.isequal_canonical(actual, expected)
            end
        end
        if losses == :pwl
            solve!(model)
            @test JuMP.termination_status(PSI.get_jump_model(container)) == JuMP.MOI.OPTIMAL
        end
    end
end

@testset "EI candidate survives low-impedance reduction" begin
    sys = build_system(PSITestSystems, "c_sys5_uc"; add_single_time_series = true, skip_serialization = true)
    transform_single_time_series!(sys, Hour(2), Hour(2))
    line = get_component(Line, sys, "1")
    set_r!(line, 0.0)
    set_x!(line, 0.00015)
    arc = get_arc(line)
    candidate_name = get_name(get_from(arc)) * "-" * get_name(get_to(arc)) * "_candidate"
    costs = DataFrame(
        line_name = [get_name(line)], line_cost_millions = [1.0], amoritized_cost_per_hour = [10.0],
    )
    add_candidate_lines_without_parallel!(sys, [arc], costs, 2)
    segment_prefix = get_name(get_from(arc)) * "_" * get_name(get_to(arc)) * "_existing_line"
    for suffix in ("_segment_1", "_segment_2")
        name = segment_prefix * suffix
        segment = get_component(MonitoredLine, sys, name)
        @test segment !== nothing
        @test get_component(Line, sys, name) === nothing
        @test get_r(segment) == get_r(line) / 2
        @test get_x(segment) == get_x(line) / 2
        @test get_flow_limits(segment) == (from_to = get_rating(segment), to_from = get_rating(segment))
        @test !get(get_ext(segment), "is_candidate", false)
    end
    candidate = get_component(Line, sys, candidate_name)
    intermediate = get_ext(candidate)["ei_intermediate_bus_number"]
    unprotected = PNM.Ybus(sys)
    @test haskey(PNM.get_reverse_bus_search_map(PNM.get_network_reduction_data(unprotected)), intermediate)
    optimizer = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)

    for reduce_radial_branches in (false, true), losses in (:none, :pwl)
        case = deepcopy(sys)
        model, ptdf = build_ei_flow_canceling_model(
            case; optimizer, voltage_threshold = 0, reduce_radial_branches, losses,
            num_pwl_segments = 4,
        )
        @test intermediate in axes(ptdf)[1]
        container = model.internal.container
        for bound in ("ub", "lb")
            key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, MonitoredLine}(bound)
            @test candidate_name in axes(container.constraints[key], 1)
        end
        flows = PSI.get_expression(container, PTDFBranchFlowWithFC(), MonitoredLine)
        @test candidate_name in axes(flows, 1)
        solve!(model)
        @test JuMP.termination_status(PSI.get_jump_model(container)) == JuMP.MOI.OPTIMAL
    end
end

@testset "EI candidates survive low-impedance merge chains" begin
    sys = build_system(PSITestSystems, "c_sys5_uc"; add_single_time_series = true, skip_serialization = true)
    for name in ("1", "2")
        get_ext(get_component(Line, sys, name))["is_candidate"] = true
    end
    for name in ("4", "5")
        line = get_component(Line, sys, name)
        set_r!(line, 0.0)
        set_x!(line, 1e-8)
    end

    for radial in (false, true)
        ybus = _ei_ybus(sys, radial)
        @test all(bus -> bus in PNM.get_bus_axis(ybus), (1, 2, 4))
        ptdf = PTDF(ybus)
        for name in ("1", "2")
            arc = get_arc(get_component(Line, sys, name))
            @test _ei_candidate_ptdf_arc(ptdf, arc) in PNM.get_arc_axis(ptdf)
        end
    end
end

@testset "EI benchmark workflow" begin
    sys = build_system(PSITestSystems, "c_sys5_uc"; add_single_time_series = true, skip_serialization = true)
    transform_single_time_series!(sys, Hour(2), Hour(2))
    line_names = get_name.(collect(get_components(Line, sys)))
    costs = DataFrame(
        line_name = line_names,
        line_cost_millions = fill(1.0, length(line_names)),
        amoritized_cost_per_hour = fill(10.0, length(line_names)),
    )
    optimizer = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)
    mktempdir() do results_dir
        mktemp() do _, output
            redirect_stdout(output) do
                run_ei_flow_cancelling_benchmark(
                    sys, costs;
                    optimizer,
                    results_dir,
                    candidate_line_num = 1,
                    candidate_gen_num = 1,
                    candidate_line_limit = 0.0,
                    voltage_limit = 0.0,
                    quadratic_losses_voltage_limit = 0.0,
                    reduce_radial_branches = false,
                    num_pwl_segments = 4,
                )
            end
            seekstart(output)
            summaries = split(read(output, String), "================ INPUTS ================")
            @test length(summaries) == 3
            @test all(summary -> occursin("Built lines (inv_lines_fc = 1)", summary), summaries[2:3])
            @test !occursin("================ VALIDATION ================", summaries[2])
            @test occursin("================ VALIDATION ================", summaries[3])
            @test occursin("Total true quadratic loss:", summaries[3])
        end
        for label in ("lossless", "pwl")
            files = readdir(joinpath(results_dir, label))
            @test any(occursin("BranchInvestmentVariable", file) for file in files)
            @test any(occursin("GenerationInvestmentVariable", file) for file in files)
        end
        @test any(occursin("PWLBranchLossVariable", file) for file in readdir(joinpath(results_dir, "pwl")))
    end
end
