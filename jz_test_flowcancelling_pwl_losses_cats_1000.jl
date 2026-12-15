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
using DataFrames
using HiGHS
using Dates
using Logging
#using Gurobi
using Xpress
import PowerSystems as PSY
import PowerSimulations as PSI
import PowerSystemCaseBuilder as PSB

this_path = @__DIR__
WORKFLOW_DIR = "/projects/wetoowiroc/jzhang2/CATS-CaliforniaTestSystem/Sienna/ak_create_CATS_network_with_candidates"
const PNM = PowerNetworkMatrices

include("SiennaScripts/CircularFlows/mapped_indices.jl")
include("SiennaScripts/CircularFlows/circular_flows.jl")
include("SiennaScripts/add_hvdc.jl")
include("SiennaScripts/build_models.jl")
include("SiennaScripts/build_simulations.jl")
include("SiennaScripts/utils.jl")
include("Systems/5bus/ac_line_expansion_model_example.jl")
include("SiennaScripts/FlowCancelling/build_models_CATS.jl")    # flow-cancelling builders + PWL loss helpers
include(joinpath(WORKFLOW_DIR, "utils.jl"))
include("Systems/CATS/utils_CATS.jl")
include("Systems/CATS/build_CATS.jl")
# Must come after WORKFLOW_DIR utils.jl, which defines an older find_candidate_lines_for_upgrade.
include("Systems/CATS/build_cats.jl")        # defines build_model_with_flow_canceling_and_PWL_quadratic_losses_CATS

const PSY = PowerSystems
const PSI = PowerSimulations

# =============================================================================
# Inputs
# =============================================================================
load_scale = 2.5
voltage_limit = 230.0                    # existing branches with an endpoint >= this kV are modeled
quadratic_losses_voltage_limit = 230.0   # branches with an endpoint >= this kV get loss terms
reduce_radial_branches = true
candidate_line_num = 1000
candidate_gen_num = 5
candidate_line_limit = 230.0
num_pwl_segments = 10                    # tangent cuts per branch = num_pwl_segments + 1
add_slack = true                        # true adds penalized branch-flow slacks

cats_json = joinpath(this_path, "Systems", "CATS", "CATS_saved_reduced_sys.json")

sys = build_cats_system(cats_json)
set_cats_renewable_costs!(sys, 1.0)
scale_cats_loads!(sys, load_scale)
transform_single_time_series!(sys, Hour(2), Hour(2))

cost_data = CSV.read(joinpath(WORKFLOW_DIR, "CATS_data", "CATS_line_costs_and_lengths.csv"), DataFrame);

system = sys
max_b = 1 / minimum(get_x.(get_components(Line, system)))
M = 2 * pi * max_b

optimizer = optimizer_with_attributes(Xpress.Optimizer)
upgraded_arcs, upgraded_arcs_buses, gens_to_duplicate = find_candidate_lines_and_gens(
    system, candidate_line_num, candidate_gen_num, candidate_line_limit, reduce_radial_branches, false, 
    optimizer = optimizer
)

add_candidate_lines_without_parallel!(system, upgraded_arcs, cost_data, 1)
add_candidate_generators_to_network!(system, gens_to_duplicate)

# Optional: restrict the loss terms to a few lines. Candidate lines are always kept.
# quadratic_loss_line_names = downfilter_quadratic_loss_lines(
#     system;
#     voltage_limit = quadratic_losses_voltage_limit,
#     optimizer = optimizer_with_attributes(Gurobi.Optimizer),
#     top_per_case = 30,
#     number_to_select = 5,
# )
quadratic_loss_line_names = nothing

# The PWL loss model is a plain MILP (tangent cuts only), so no "NonConvex" setting is needed.
# const GUROBI_ENV = Gurobi.Env()
# optimizer = JuMP.optimizer_with_attributes(() -> Gurobi.Optimizer(GUROBI_ENV),
#     "MIPGap" => 5e-3, "TimeLimit" => 244800, "Presolve" => 2, "Threads" => 50,
#     "MIPFocus" => 1,
#     "Heuristics" => 0.3,
#     "Cuts" => 2,
#     "NumericFocus" => 2,
#     "ImproveStartTime" => 300,
# )
optimizer = JuMP.optimizer_with_attributes(
    Xpress.Optimizer,
    "MIPRELSTOP" => 5e-3,
    "MAXTIME" => 244800,
)

# =============================================================================
# Build and solve the flow-cancelling model with PWL quadratic losses
# =============================================================================
build_time = @elapsed model = build_model_with_flow_canceling_and_PWL_quadratic_losses_CATS(system;
    optimizer = optimizer,
    device_models = CAT_FC_MODELS,
    voltage_limit,
    reduce_radial_branches,
    quadratic_losses_voltage_limit,
    quadratic_loss_line_names,
    num_pwl_segments,
    add_slack,
)
println("Build time: ", round(build_time; digits = 2), " s")
solve_time = @elapsed solve!(model)
println("Solve time: ", round(solve_time; digits = 2), " s")

jump_model = model.internal.container.JuMPmodel
termination = JuMP.termination_status(jump_model)
println("JuMP termination status: ", termination)
JuMP.result_count(jump_model) > 0 ||
    error("No solution available (termination status: $termination).")

res_fc_pwl = OptimizationProblemResults(model)
println("=== Flow-cancelling + PWL quadratic losses model solved ===")
objective = JuMP.objective_value(jump_model)
println("Objective: ", objective)

inv_lines_fc = read_variable(res_fc_pwl, PSI.VariableKey{BranchInvestmentVariable, MonitoredLine}(""))
println("Line investment decisions (with PWL losses):\n", inv_lines_fc)

# Total system losses are negative in the copper-plate balance (Gen + Loss = Load).
container = model.internal.container
losses_fc = value.(container.variables[
    InfrastructureSystems.Optimization.VariableKey{LineLossTotalApproximation, System}("")
])
println("Solved losses (negative = loss):\n", losses_fc)

# Compare the PWL loss with the true R * flow^2 evaluated at the optimal flows.
# The PTDF is rebuilt after the candidate lines were converted to MonitoredLine by the
# builder, using the same network reduction as the model.
ybus = reduce_radial_branches ?
    PNM.Ybus(system; network_reductions = PNM.NetworkReduction[PNM.RadialReduction()]) :
    PNM.Ybus(system)
ptdf = PTDF(ybus)
validation = validate_pwl_vs_quadratic_losses(
    model,
    system,
    ptdf;
    line_names = quadratic_loss_line_names,
    candidate_line_names = get_name.(get_components(
        x -> occursin("candidate", get_name(x)), MonitoredLine, system,
    )),
)

print_results_summary(
    model, system, load_scale, voltage_limit, quadratic_losses_voltage_limit, M,
    candidate_line_num, candidate_gen_num, candidate_line_limit, false,
    objective, inv_lines_fc, build_time, solve_time;
    losses_fc = losses_fc,
    validation = validation,
    print_all_inv_lines = false,
)

results_dir = joinpath(this_path, "CATS_results", "230kV_Candidate_500_PWL_losses")
mkpath(results_dir)
# Use the stored key objects directly. Post-build flow-cancelling variables are
# present in the result dictionary but are not registered in the serialized metadata.
result_variables = PSI.read_variables(res_fc_pwl, PSI.list_variable_keys(res_fc_pwl))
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
