using Pkg
Pkg.activate(".")

using PowerSystems
using PowerSimulations
using PowerSystemCaseBuilder
using SimpleWeightedGraphs
using Graphs
using PowerFlows
using PowerNetworkMatrices
using HydroPowerSimulations
using InfrastructureSystems
using JuMP
using LinearAlgebra
using CSV
using HiGHS
using Ipopt
using Dates
#using Xpress
using Logging
using Gurobi
import PowerSystems as PSY
import PowerSimulations as PSI
import PowerSystemCaseBuilder as PSB
using DataFrames


this_path = @__DIR__
kestrel_path = joinpath(this_path, "SiennaScripts", "CircularFlows")
WORKFLOW_DIR = "/projects/wetoowiroc/jzhang2/CATS-CaliforniaTestSystem/Sienna/ak_create_CATS_network_with_candidates"
"/projects/wetoowiroc/jzhang2/CATS-CaliforniaTestSystem/Sienna/ak_create_CATS_network_with_candidates"
SIENNA_DIR = dirname(WORKFLOW_DIR)

const PNM = PowerNetworkMatrices

include("SiennaScripts/CircularFlows/mapped_indices.jl")
include("SiennaScripts/CircularFlows/circular_flows.jl")
include("SiennaScripts/add_hvdc.jl")
include("Systems/CATS/build_cats_datacenter.jl")
include("SiennaScripts/build_models.jl")
include("SiennaScripts/build_simulations.jl")
include("SiennaScripts/utils.jl")
include("Systems/5bus/ac_line_expansion_model_example.jl")
include("SiennaScripts/FlowCancelling/build_models_CATS.jl")    # flow-cancelling builders
include(joinpath(WORKFLOW_DIR, "utils.jl"))
include("Systems/CATS/utils_CATS.jl")
include("Systems/CATS/build_CATS.jl")
const PSY = PowerSystems
const PSI = PowerSimulations

function save_variables_to_csv(results, directory)
    mkpath(directory)
    for (name, values) in PSI.read_variables(results, PSI.list_variable_keys(results))
        CSV.write(joinpath(directory, "$(name).csv"), values)
    end
end

function save_powerload_time_series_to_csv(system, filepath)
    loads = collect(get_components(PowerLoad, system))
    loads_with_time_series = filter(
        load -> has_time_series(load, SingleTimeSeries, "max_active_power"),
        loads,
    )
    isempty(loads_with_time_series) && return

    first_time_series = get_time_series_array(
        SingleTimeSeries,
        first(loads_with_time_series),
        "max_active_power";
        ignore_scaling_factors = false,
    )
    load_data = DataFrame(timestamp = timestamp(first_time_series))
    for load in loads_with_time_series
        time_series = get_time_series_array(
            SingleTimeSeries,
            load,
            "max_active_power";
            ignore_scaling_factors = false,
        )
        load_data[!, Symbol(get_name(load))] = values(time_series)
    end
    CSV.write(filepath, load_data)
end

cats_json = joinpath(this_path, "Systems", "CATS", "CATS_saved_reduced_sys.json")

sys = build_cats_system(cats_json)
set_cats_renewable_costs!(sys, 1.0)
#scale_cats_loads!(sys, 2.1)
set_units_base_system!(sys, "NATURAL_UNITS")
transform_single_time_series!(sys, Hour(2), Hour(2))

cost_data = CSV.read(joinpath(WORKFLOW_DIR, "CATS_data", "CATS_line_costs_and_lengths.csv"), DataFrame);

output_dir = "./CATS_PTDF"
if !ispath(output_dir)
    mkpath(output_dir)
end

save_powerload_time_series_to_csv(
    sys,
    joinpath(output_dir, "powerload_time_series.csv"),
)


ptdf = PTDF(sys)
template = ProblemTemplate(NetworkModel(PTDFPowerModel; PTDF_matrix = ptdf, use_slacks = true))
device_models = CAT_FC_MODELS
for (device_type, formulation) in device_models
    set_device_model!(template, device_type, formulation)
end
set_device_model!(template, DeviceModel(Line, StaticBranch, use_slacks = true))

voltage_limit = 115
if voltage_limit != 0
    arcs_voltage_limit = get_components(x -> get_base_voltage(get_to(x))>= voltage_limit || get_base_voltage(get_from(x))>= voltage_limit, Arc, sys)
    branch_names_voltage_limit = get_name.(get_components(x -> get_arc(x) in arcs_voltage_limit, Branch, sys))
    set_device_model!(template, DeviceModel(Line, StaticBranch, use_slacks = true, attributes=Dict("filter_function" => x -> get_name(x) in branch_names_voltage_limit)))
end

optimizer =  optimizer_with_attributes(Gurobi.Optimizer)

model = DecisionModel(
           template,
           sys;
           optimizer = optimizer,
           name = "ED",
           store_variable_names = true,
           calculate_conflict = true,
           optimizer_solve_log_print = true,
       )

build!(model; output_dir = output_dir)
solve!(model)
results = OptimizationProblemResults(model)
save_variables_to_csv(results, output_dir)



affected_lines = find_nonzero_line_slacks(
    "/projects/wetoowiroc/jzhang2/PCMLossesModelsBenchmark/CATS_PTDF/FlowActivePowerSlackLowerBound__Line.csv",
    "/projects/wetoowiroc/jzhang2/PCMLossesModelsBenchmark/CATS_PTDF/FlowActivePowerSlackUpperBound__Line.csv",
)
println.(affected_lines.name)

function get_slack_line_arc(sys, line_name::AbstractString)
    lines = collect(get_components(Line, sys))
    lines_by_name = Dict(get_name(line) => line for line in lines)
    if haskey(lines_by_name, line_name)
        return get_arc(lines_by_name[line_name])
    end

    endpoints = match(r"bus-(\d+)-bus-(\d+)", line_name)
    endpoints === nothing &&
        throw(ArgumentError("Cannot determine endpoints for slack line $line_name"))
    endpoint_numbers = Set(parse.(Int, endpoints.captures))
    matching_lines = filter(lines) do line
        arc = get_arc(line)
        Set((get_number(get_from(arc)), get_number(get_to(arc)))) == endpoint_numbers
    end
    isempty(matching_lines) &&
        throw(ArgumentError("No system Line matches slack line $line_name"))
    return get_arc(first(matching_lines))
end


affected_arcs = [
    get_slack_line_arc(sys, line_name)
    for line_name in affected_lines.name
]

affected_arcs_buses = [
    (get_number(get_from(arc)), get_number(get_to(arc)))
    for arc in affected_arcs
]

num_buses_to_extract = parse(Int, get(ENV, "CATS_NUM_CANDIDATE_GENS", "130"))
gens_to_duplicate =  find_candidate_generators(sys, affected_arcs, affected_arcs_buses, num_buses_to_extract)

add_candidate_lines_to_network!(sys, affected_arcs, cost_data, 1)
add_candidate_generators_to_network!(sys, gens_to_duplicate)





model_fc_lossless = build_model_with_flow_canceling_terms(
    sys;
    optimizer = optimizer_with_attributes(Gurobi.Optimizer),
)

container_lossless = model_fc_lossless.internal.container

solve!(model_fc_lossless)

# This will fail since we are using Ipopt that does not support binary variables.
# However, Gurobi can be used to solve MINLP problems.

res_fc_lossless = OptimizationProblemResults(model_fc_lossless)
save_variables_to_csv(res_fc_lossless, joinpath(output_dir, "flow_canceling_lossless"))
println("=== Flow-cancelling model solved ===")
println("Objective: ", JuMP.objective_value(model_fc_lossless.internal.container.JuMPmodel))

inv_lines_lossless = read_variable(res_fc_lossless, PSI.VariableKey{BranchInvestmentVariable, Line}(""))
#inv_gens_lossless  = read_variable(res_fc_lossless, PSI.VariableKey{GenerationInvestmentVariable, ThermalStandard}(""))
println("Line investment decisions (with losses):\n", inv_lines_lossless)
#println("Generation investment decisions (with losses):\n", inv_gens_lossless)

# Read the optimal FC-corrected branch flows.
# Because should_write_resulting_value(PTDFBranchFlowWithFC) = true, the
# solved expression values are stored in the result alongside variables.
# PTDFBranchFlowWithFC[branch, t] incorporates the investment-dependent
# flow-cancelling correction, so the values reflect the as-built topology.
# fc_flows_quad = read_expression(res_fc_quad, "PTDFBranchFlowWithFC__Line")
# println("FC-corrected branch flows at optimality (Line):\n", fc_flows_quad)

#ychen
# println("Solved Losses,",
# value.(container_quad.variables[InfrastructureSystems.Optimization.VariableKey{LineLossTotalApproximation, System}("")]))

model_fc_quad = build_model_with_flow_canceling_and_quadratic_losses(
    sys;
    optimizer = optimizer_with_attributes(Gurobi.Optimizer),
)

container_quad = model_fc_quad.internal.container

ptdf_key_quad = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlow,       Line}("")
fc_key_quad   = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlowWithFC, Line}("")

println("Expression keys registered in the container:")
for k in keys(container_quad.expressions); println("  ", k); end

ptdf_exprs_quad = container_quad.expressions[ptdf_key_quad]
fc_exprs_quad   = container_quad.expressions[fc_key_quad]
first_line      = first(axes(fc_exprs_quad, 1))

println("PTDFBranchFlow[\"$first_line\", 1] (PTDF·injection, no FC correction):")
println("  ", ptdf_exprs_quad[first_line, 1])
println("PTDFBranchFlowWithFC[\"$first_line\", 1] (adds BranchCancellingFlow correction terms):")
println("  ", fc_exprs_quad[first_line, 1])

solve!(model_fc_quad)

# This will fail since we are using Ipopt that does not support binary variables.
# However, Gurobi can be used to solve MINLP problems.

res_fc_quad = OptimizationProblemResults(model_fc_quad)
save_variables_to_csv(res_fc_quad, joinpath(output_dir, "flow_canceling_quadratic_losses"))
println("=== Flow-cancelling + quadratic losses model solved ===")
println("Objective: ", JuMP.objective_value(model_fc_quad.internal.container.JuMPmodel))

inv_lines_quad = read_variable(res_fc_quad, PSI.VariableKey{BranchInvestmentVariable, Line}(""))
println("Line investment decisions (with losses):\n", inv_lines_quad)
println("Solved Losses,",
value.(container_quad.variables[InfrastructureSystems.Optimization.VariableKey{LineLossTotalApproximation, 



####
add_datacenter_data!(sys)
add_candidate_datacenter_line_data_kv!(sys, 345, 500)

candidate_gens = candidate_projects_data(sys)
for gen in candidate_gens
    add_component!(sys, gen)
end

model_fc_quad = build_model_with_flow_canceling_and_quadratic_losses(
    sys;
    optimizer = optimizer_with_attributes(Gurobi.Optimizer),
)

container_quad = model_fc_quad.internal.container

ptdf_key_quad = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlow,       Line}("")
fc_key_quad   = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlowWithFC, Line}("")

println("Expression keys registered in the container:")
for k in keys(container_quad.expressions); println("  ", k); end

ptdf_exprs_quad = container_quad.expressions[ptdf_key_quad]
fc_exprs_quad   = container_quad.expressions[fc_key_quad]
first_line      = first(axes(fc_exprs_quad, 1))

println("PTDFBranchFlow[\"$first_line\", 1] (PTDF·injection, no FC correction):")
println("  ", ptdf_exprs_quad[first_line, 1])
println("PTDFBranchFlowWithFC[\"$first_line\", 1] (adds BranchCancellingFlow correction terms):")
println("  ", fc_exprs_quad[first_line, 1])

solve!(model_fc_quad)

# This will fail since we are using Ipopt that does not support binary variables.
# However, Gurobi can be used to solve MINLP problems.

res_fc_quad = OptimizationProblemResults(model_fc_quad)
println("=== Flow-cancelling + quadratic losses model solved ===")
println("Objective: ", JuMP.objective_value(model_fc_quad.internal.container.JuMPmodel))

inv_lines_quad = read_variable(res_fc_quad, PSI.VariableKey{BranchInvestmentVariable, Line}(""))
#inv_gens_quad  = read_variable(res_fc_quad, PSI.VariableKey{GenerationInvestmentVariable, ThermalStandard}(""))
println("Line investment decisions (with losses):\n", inv_lines_quad)
#println("Generation investment decisions (with losses):\n", inv_gens_quad)

# Read the optimal FC-corrected branch flows.
# Because should_write_resulting_value(PTDFBranchFlowWithFC) = true, the
# solved expression values are stored in the result alongside variables.
# PTDFBranchFlowWithFC[branch, t] incorporates the investment-dependent
# flow-cancelling correction, so the values reflect the as-built topology.
# fc_flows_quad = read_expression(res_fc_quad, "PTDFBranchFlowWithFC__Line")
# println("FC-corrected branch flows at optimality (Line):\n", fc_flows_quad)

#ychen
println("Solved Losses,",
value.(container_quad.variables[InfrastructureSystems.Optimization.VariableKey{LineLossTotalApproximation, System}("")]))
#Losses are negatve: Gen+Loss=Load
#
#Calculate losses using r*I^2
fc_line = PSI.get_expression(container_quad, PTDFBranchFlowWithFC(), PSY.Line)
line_names = axes(fc_line, 1)
R_line = Dict(get_name(l) => get_r(l) for l in get_components(get_available, PSY.Line, sys))

other_branch_type_data = []
for T in (PSY.PhaseShiftingTransformer, PSY.TapTransformer, PSY.Transformer2W)
    key = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlowWithFC, T}("")
    if !haskey(container_quad.expressions, key)
        continue
    end
    fc = container_quad.expressions[key]
    R_dict = Dict(get_name(b) => get_r(b) for b in get_components(get_available, T, sys))
    push!(other_branch_type_data, (fc, R_dict))
end

cal_loss=Dict()
for t in axes(fc_line, 2)
    cal_loss[t] = 
        -sum(R_line[name] * value(fc_line[name, t])^2 for name in line_names) -
        sum(
            R_dict[name] * value(fc[name, t])^2
            for (fc, R_dict) in other_branch_type_data
            for name in axes(fc, 1);
            init = 0.0,
        )
end        
#julia> cal_loss 
#Dict{Any, Any} with 2 entries:
#  2 => -0.0585694
#  1 => -0.0494142

#=
uc1=model_fc_quad.internal.container
open("model_fc_quad.txt","w") do io
    redirect_stdout(io) do
        println(objective_function(uc1.JuMPmodel))
        for k in all_constraints(uc1.JuMPmodel,; include_variable_in_set_constraints = true)           
            println(name(k),",",k) 
        end    
    end
end
=#
#set candidate_line_2 investment to 1 and candidate_line_1 to 0 base on the relaxed solution
#value.(container_quad.variables[PSI.VariableKey{BranchInvestmentVariable, Line}("")])
#1-dimensional DenseAxisArray{Float64,1,...} with index sets:
#    Dimension 1, ["candidate_line_2", "candidate_line_1"]
#And data, a 2-element Vector{Float64}:
# 0.9872490778825471
# 1.9270021486612987e-8
#julia> value.(container_quad.variables[PSI.VariableKey{GenerationInvestmentVariable, ThermalStandard}("")])
#1-dimensional DenseAxisArray{Float64,1,...} with index sets:
#    Dimension 1, ["candidate_thermal_1", "candidate_thermal_2"]
#And data, a 2-element Vector{Float64}:
#  0.9999995441878543
# -6.641140368302735e-9
fix(container_quad.variables[PSI.VariableKey{BranchInvestmentVariable, Line}("")]["candidate_line_1"],0,force=true)
fix(container_quad.variables[PSI.VariableKey{BranchInvestmentVariable, Line}("")]["candidate_line_2"],1,force=true)
fix(container_quad.variables[PSI.VariableKey{BranchInvestmentVariable, Line}("")]["candidate_line_3"],0,force=true)
#fix(container_quad.variables[PSI.VariableKey{GenerationInvestmentVariable, ThermalStandard}("")]["candidate_thermal_1"],1,force=true)
#fix(container_quad.variables[PSI.VariableKey{GenerationInvestmentVariable, ThermalStandard}("")]["candidate_thermal_2"],1,force=true)

solve!(model_fc_quad)
value.(container_quad.variables[PSI.VariableKey{BranchInvestmentVariable, Line}("")])
#value.(container_quad.variables[PSI.VariableKey{GenerationInvestmentVariable, ThermalStandard}("")])

println("Solved Losses,",
value.(container_quad.variables[InfrastructureSystems.Optimization.VariableKey{LineLossTotalApproximation, System}("")]))

#julia> println("Solved Losses,",
#       value.(container_quad.variables[InfrastructureSystems.Optimization.VariableKey{LineLossTotalApproximation, System}("")]))
#Solved Losses,2-dimensional DenseAxisArray{Float64,2,...} with index sets:
#    Dimension 1, [4]
#    Dimension 2, 1:2
#And data, a 1×2 Matrix{Float64}:
# -0.047405713992274  -0.05802386784571255



#####################################################################
###Ychen validate through setting candidate_line_1 unavailable
sys1 = System("modified_RTS_GMLC_DA_sys_noForecast.json")
transform_single_time_series!(sys1, Hour(2), Hour(2))
# Comment an additional phase shifting transformer to avoid an issue with different parallel types in PSI


# Add candidate thermal generators (flagged with ext["is_candidate"] = true)
# ──► candidate_projects_data  [Systems/5bus/build_5bus.jl:44-99]
# candidate_gens = candidate_projects_data(sys1)
# for gen in candidate_gens
#     add_component!(sys1, gen)
# end

#add_candidate_line_data_without_parallel!(sys1)
# add_datacenter_data!(sys1)
# add_candidate_datacenter_line_data!(sys1)
add_candidate_line_data_without_parallel!(sys1)
unbuilt_line1=get_component(Line,sys1,"candidate_line_1")
unbuilt_line2=get_component(Line,sys1,"candidate_line_3")
#unbuilt_gen=get_component(Generator,sys1,"candidate_thermal_2")

set_available!(unbuilt_line1,false)
set_available!(unbuilt_line2,false)
#set_available!(unbuilt_gen,false)

#transform_single_time_series!(sys1, Hour(2), Hour(2))

ptdf = PTDF(sys1)

network_model = NetworkModel(PTDFPowerModel; PTDF_matrix = ptdf, use_slacks = true)

template = ProblemTemplate(network_model)
set_device_model!(template, ThermalStandard, ThermalDispatchNoMin)
set_device_model!(template, Line, StaticBranch)
set_device_model!(template, PhaseShiftingTransformer, StaticBranch)
set_device_model!(template, PowerLoad, StaticPowerLoad)

model_bench = DecisionModel(
    template,
    sys1;
    optimizer = Gurobi.Optimizer,
    name = "UC_QuadLoss",
    store_variable_names = true,
)

build!(model_bench; output_dir = mktempdir())
    # --- Quadratic loss approximation ---
loss_var = add_current_loss_variables!(model_bench)

    # Step 2: Modify nodal balance to account for losses (without fixed RHS)
add_quadratic_current_loss_to_copperplate_balance!(model_bench, loss_var)

    # Step 3: Add quadratic loss approximation constraints (P = I²R formulation)
add_current_loss_constraint_quadratic_approximation_no_voltage!(model_bench, sys1, ptdf)
solve!(model_bench)

container_quad = model_bench.internal.container

println("Solved Losses,",
value.(container_quad.variables[InfrastructureSystems.Optimization.VariableKey{LineLossTotalApproximation, System}("")]))

##  Lossless UC results ##
# device_models = DEFAULT_UC_MODELS
# ptdf = PTDF(sys)
# template = ProblemTemplate(NetworkModel(PTDFPowerModel; PTDF_matrix = ptdf, use_slacks = true))
# for (device_type, formulation) in device_models
#     set_device_model!(template, device_type, formulation)
# end

# optimizer =  optimizer_with_attributes(Gurobi.Optimizer)
# model = DecisionModel(
#            template,
#            sys;
#            optimizer = optimizer,
#            name = "UC",
#            store_variable_names = true,)
# build!(model; output_dir = output_dir)
# solve!(model)
# container = model.internal.container
# res = OptimizationProblemResults(model)
# obj_expr = JuMP.objective_function(model.internal.container.JuMPmodel)
# println("=== Lossless UC model solved ===")
# println("Objective: ", JuMP.objective_value(model.internal.container.JuMPmodel))
# variables = read_variables(res)

### Add Parallel Line with Flow Canceling + Quadratic Losses ###
# set_rating!(get_component(Line, sys, "bus-1951-bus-2835-i_980"), 200.0)
# set_rating!(get_component(Line, sys, "bus-2835-bus-7636-i_1912"), 200.0)

# add_candidate_line_data_without_parallel!(sys)