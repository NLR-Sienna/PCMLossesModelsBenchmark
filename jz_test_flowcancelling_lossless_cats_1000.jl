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

this_path = @__DIR__
kestrel_path = joinpath(this_path, "SiennaScripts", "CircularFlows")
WORKFLOW_DIR = "/projects/wetoowiroc/jzhang2/CATS-CaliforniaTestSystem/Sienna/ak_create_CATS_network_with_candidates"
const PNM = PowerNetworkMatrices

include("SiennaScripts/CircularFlows/mapped_indices.jl")
include("SiennaScripts/CircularFlows/circular_flows.jl")
include("SiennaScripts/add_hvdc.jl")
include("SiennaScripts/build_models.jl")
include("SiennaScripts/build_simulations.jl")
include("SiennaScripts/utils.jl")
include("Systems/5bus/ac_line_expansion_model_example.jl")
#include("SiennaScripts/FlowCancelling/build_models.jl")    # flow-cancelling builders
include("SiennaScripts/FlowCancelling/build_models_CATS.jl")    # flow-cancelling builders
include(joinpath(WORKFLOW_DIR, "utils.jl"))
include("Systems/CATS/utils_CATS.jl")
include("Systems/CATS/build_CATS.jl")
# Must come after WORKFLOW_DIR utils.jl, which defines an older find_candidate_lines_for_upgrade.
include("Systems/CATS/build_cats.jl")

const PSY = PowerSystems
const PSI = PowerSimulations

optimizer = optimizer_with_attributes(Gurobi.Optimizer)

cats_json = joinpath(this_path, "Systems", "CATS", "CATS_saved_reduced_sys.json")

sys = build_cats_system(cats_json)
set_cats_renewable_costs!(sys, 1.0)
scale_cats_loads!(sys, 2.5)
transform_single_time_series!(sys, Hour(2), Hour(2))

cost_data = CSV.read(joinpath(WORKFLOW_DIR, "CATS_data", "CATS_line_costs_and_lengths.csv"), DataFrame);

system = sys
voltage_limit = 230.0
reduce_radial_branches = true
line_slacks = true
quadratic_losses_voltage_limit = 230.0
max_b = 1 / minimum(get_x.(get_components(Line, system)))
M = 2*pi*max_b
candidate_line_num = 1000
candidate_gen_num = 5
candidate_line_limit = 230.0
add_slack = true

upgraded_arcs, upgraded_arcs_buses, gens_to_duplicate = find_candidate_lines_and_gens(system, candidate_line_num, candidate_gen_num, candidate_line_limit, reduce_radial_branches, false)

add_candidate_lines_without_parallel!(system, upgraded_arcs,cost_data,1)
add_candidate_generators_to_network!(
           system,
           gens_to_duplicate
       )

# quadratic_loss_line_names = downfilter_quadratic_loss_lines(
#     system;
#     voltage_limit = quadratic_losses_voltage_limit,
#     optimizer = optimizer,
#     top_per_case = 30,
#     number_to_select = 5,
# )

const GUROBI_ENV = Gurobi.Env()
optimizer = JuMP.optimizer_with_attributes(() -> Gurobi.Optimizer(GUROBI_ENV),
    "MIPGap" => 1e-3, "TimeLimit" => 331200, "Presolve" => 2, "Threads" => 50,
    "MIPFocus" => 1,       # prioritize finding good feasible solutions over proving optimality
    "Heuristics" => 0.3,   # spend more time in feasibility heuristics (default 0.05)
    "Cuts" => 2,           # aggressive cut generation to tighten the relaxation
    "NumericFocus" => 2,   # Big-M + tangent-cut coefficients can be numerically fragile
    "ImproveStartTime" => 300,  # after 5 min, switch effort to improving the incumbent
)   
# optimizer = JuMP.optimizer_with_attributes(() -> Gurobi.Optimizer(GUROBI_ENV),
#     "MIPGap" => 5e-3, "TimeLimit" => 25000, "Presolve" => 2, "Threads" => 50,
#     "NonConvex" => 2,      # required: quadratic loss = -R*flow^2 is a nonconvex equality
#     "MIPFocus" => 1,       # prioritize finding good feasible solutions over proving optimality
#     "Heuristics" => 0.3,   # spend more time in feasibility heuristics (default 0.05)
#     "Cuts" => 2,           # aggressive cut generation to tighten the relaxation
#     "NumericFocus" => 2,   # Big-M + quadratic terms can be numerically fragile
#     "ImproveStartTime" => 300,  # after 5 min, switch effort to improving the incumbent
# )   
build_time = @elapsed model = build_model_with_flow_canceling_CATS(system;
    optimizer = optimizer,
    device_models = CAT_FC_MODELS,
    voltage_limit,
    reduce_radial_branches,
    quadratic_losses_voltage_limit,
    add_slack,
)
println("Build time: ", round(build_time; digits = 2), " s")
solve_time = @elapsed solve!(model)
println("Solve time: ", round(solve_time; digits = 2), " s")

res_fc_lossless = OptimizationProblemResults(model)
#save_variables_to_csv(res_fc_lossless, joinpath(output_dir, "flow_canceling_lossless"))
println("=== Flow-cancelling model solved ===")
println("Objective: ", JuMP.objective_value(model.internal.container.JuMPmodel))

inv_lines_fc = read_variable(res_fc_lossless, PSI.VariableKey{BranchInvestmentVariable, MonitoredLine}(""))
#inv_gens_fc  = read_variable(res_fc_lossless, PSI.VariableKey{GenerationInvestmentVariable, ThermalStandard}(""))
println("Line investment decisions (with losses):\n", inv_lines_fc)
#println("Generation investment decisions (with losses):\n", inv_gens_fc)


# as_built_flow_validation = validate_as_built_candidate_flows(
#     model,
#     system,
#     inv_lines_fc;
#     optimizer = optimizer,
#     voltage_limit = voltage_limit,
#     reduce_radial_branches = reduce_radial_branches,
#     quadratic_losses_voltage_limit = quadratic_losses_voltage_limit,
# )

print_results_summary(
    model, system, 2.5, voltage_limit, quadratic_losses_voltage_limit, M,
    candidate_line_num, candidate_gen_num, candidate_line_limit, false,
    JuMP.objective_value(model.internal.container.JuMPmodel),
    inv_lines_fc, build_time, solve_time;
    print_all_inv_lines = false,
)

results_dir = joinpath(this_path, "CATS_results", "230kV_Candidate_1000")
mkpath(results_dir)
# Use the stored key objects directly. Post-build flow-cancelling variables are
# present in the result dictionary but are not registered in the serialized metadata.
result_variables = PSI.read_variables(res_fc_lossless, PSI.list_variable_keys(res_fc_lossless))
for (name, values) in result_variables
    CSV.write(joinpath(results_dir, "$(name).csv"), values)
end

slack_tolerance = 1e-6
line_slack_variables = filter(
    variable -> occursin(r"Slack.*__(Line|MonitoredLine)(?:_|$)", string(first(variable))),
    result_variables,
)
if isempty(line_slack_variables)
    println("No Line or MonitoredLine slack variables were found.")
else
    for (name, values) in line_slack_variables
        nonzero_slacks = filter(
            :value => value -> !ismissing(value) && abs(value) > slack_tolerance,
            values,
        )
        isempty(nonzero_slacks) && continue

        println("\nNon-zero $(name) values:")
        println(nonzero_slacks)
        println("Affected Line/MonitoredLine names:")
        println.(unique(nonzero_slacks.name))
    end
end


# #--------------Test ---------------------
# built     = unique(filter(:value => v -> v > 0.5, inv_lines_fc).name)
# not_built = setdiff(unique(inv_lines_fc.name), built)

# for name in not_built
#     set_available!(get_component(MonitoredLine, system, name), false)
# end
# println("Set ", length(not_built), " candidate lines unavailable")

