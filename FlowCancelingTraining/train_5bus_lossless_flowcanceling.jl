# =============================================================================
# Training: 5-bus LOSSLESS flow-canceling transmission-investment model
#
# Run from anywhere:
#   julia FlowCancelingTraining/train_5bus_lossless_flowcanceling.jl
#
# Optimizer: HiGHS (open source, no license). Set  USE_GUROBI = true  below to
# use Gurobi instead (needs a license).  Read README.md in this folder first.
# =============================================================================

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const USE_GUROBI = false

using Pkg
Pkg.activate(REPO_ROOT)

using PowerSystems
using PowerSimulations
using PowerSystemCaseBuilder
using PowerFlows
using HydroPowerSimulations
using InfrastructureSystems
using PowerNetworkMatrices
using JuMP
using HiGHS
using Dates
using DataFrames
using Logging
using Gurobi  # build_models.jl references Gurobi for its default optimizer

const PSY = PowerSystems
const PSI = PowerSimulations

# -----------------------------------------------------------------------------
# Step 0: load the project helper code
#   build_5bus.jl   : 5-bus system + candidate line / generator data
#   build_models.jl : flow-canceling model builders and custom PSI types
# -----------------------------------------------------------------------------
include(joinpath(REPO_ROOT, "Systems", "5bus", "build_5bus.jl"))
include(joinpath(REPO_ROOT, "SiennaScripts", "FlowCancelling", "build_models.jl"))

optimizer = if USE_GUROBI
    optimizer_with_attributes(Gurobi.Optimizer)
else
    optimizer_with_attributes(HiGHS.Optimizer, "mip_rel_gap" => 1e-4)
end

# Small helper so each step prints a clear header.
section(title) = println("\n", "="^78, "\n", title, "\n", "="^78)

# -----------------------------------------------------------------------------
# Step 1: build the 5-bus system
# -----------------------------------------------------------------------------
section("Step 1: build the 5-bus system")

sys = build_matpower_5bus_with_updated_lines()
transform_single_time_series!(sys, Hour(2), Hour(2))  # 2-hour horizon, 1 window

# Disable the phase-shifting transformer so the network is plain lines only.
set_available!(get_component(PhaseShiftingTransformer, sys, "bus-3-bus-4-i_5"), false)

println("Buses:   ", sort(get_name.(get_components(ACBus, sys))))
println("Lines:   ", sort(get_name.(get_components(Line, sys))))
println("Thermal: ", sort(get_name.(get_components(ThermalStandard, sys))))

# -----------------------------------------------------------------------------
# Step 2: add candidate generators
#   A candidate has ext["is_candidate"] = true and ext["project_cost"].
#   The model adds a binary x_g and  p_g[t] <= p_max * x_g.
# -----------------------------------------------------------------------------
section("Step 2: add candidate generators")

for gen in candidate_projects_data(sys)
    add_component!(sys, gen)
    println("Added ", get_name(gen), "  project_cost = ", get_ext(gen)["project_cost"])
end

# -----------------------------------------------------------------------------
# Step 3: add candidate lines
#   For each chosen existing line, a parallel line named "candidate_line_*" is
#   created on the same arc, and the existing line is split into two segments
#   through an intermediate bus (this keeps the PTDF well defined with a
#   parallel pair).  The candidate must have "candidate" in its name.
# -----------------------------------------------------------------------------
section("Step 3: add candidate lines")

add_candidate_line_data_without_parallel!(sys)

for line in sort(collect(get_components(Line, sys)); by = get_name)
    tag = get(get_ext(line), "is_candidate", false) ? "  <-- CANDIDATE" : ""
    println(rpad(get_name(line), 34),
        get_name(get_from(get_arc(line))), " -> ", get_name(get_to(get_arc(line))),
        "  rating = ", get_rating(line), tag)
end

# -----------------------------------------------------------------------------
# Step 4: build the lossless flow-canceling model
#   Internally:
#     1. base PTDF dispatch model
#     2. binary z_l for each candidate line   (BranchInvestmentVariable)
#     3. continuous v_l for each candidate    (BranchCancellingFlowVariable)
#     4. big-M:  |v_l| <= M*(1 - z_l)         (built => v_l = 0; not built => v_l
#                                              is free and cancels the line's flow)
#     5. PTDF shift terms added to line-rating bounds of existing + candidate lines
#     6. investment costs added to the objective
# -----------------------------------------------------------------------------
section("Step 4: build the model")

model = build_model_with_flow_canceling_terms(
    sys;
    optimizer = optimizer,
    device_models = DEFAULT_FC_DEVICE_MODELS,
)
container = model.internal.container
jump_model = PSI.get_jump_model(container)

println("Variables:   ", JuMP.num_variables(jump_model))
println("Binaries:    ", JuMP.num_constraints(jump_model, JuMP.VariableRef, JuMP.MOI.ZeroOne))

# -----------------------------------------------------------------------------
# Step 5: solve
# -----------------------------------------------------------------------------
section("Step 5: solve")

status = solve!(model)
println("Solve status: ", status)
res = OptimizationProblemResults(model)
println("Objective value: ", JuMP.objective_value(jump_model))

# -----------------------------------------------------------------------------
# Step 6: read investment decisions
# -----------------------------------------------------------------------------
section("Step 6: investment decisions")

inv_lines = read_variable(res, PSI.VariableKey{BranchInvestmentVariable, Line}(""))
inv_gens = read_variable(res, PSI.VariableKey{GenerationInvestmentVariable, ThermalStandard}(""))
println("Candidate line decisions (1 = build):\n", inv_lines)
println("Candidate generator decisions (1 = build):\n", inv_gens)

# -----------------------------------------------------------------------------
# Step 7: inspect flows and the flow-canceling terms
#   PTDFBranchFlowWithFC = ordinary PTDF flow + PTDF * (cancelling flows),
#   i.e. the flow on each line for the as-built topology.  An unbuilt candidate
#   is in the PTDF network, but its v cancels its own flow (flow = 0) and the
#   shift terms undo its effect on all other lines.
# -----------------------------------------------------------------------------
section("Step 7: flows")

# The expression is added after the model is built, so it is not written to
# `res`; evaluate the JuMP expression from the container instead (system p.u.).
fc_key = InfrastructureSystems.Optimization.ExpressionKey{PTDFBranchFlowWithFC, Line}("")
fc_exprs = container.expressions[fc_key]
println("Flow incl. flow-canceling correction (p.u.), line x hour:")
for name in fc_exprs.axes[1], t in fc_exprs.axes[2]
    println("  ", rpad(name, 28), "t=", t, "  ", round(value(fc_exprs[name, t]); digits = 4))
end

cancel_vars = read_variable(res, PSI.VariableKey{BranchCancellingFlowVariable, Line}(""))
println("Cancelling flow variables v (zero for BUILT candidates; for unbuilt ones v = minus the flow the line would carry):\n", cancel_vars)

# -----------------------------------------------------------------------------
# Step 8: sanity checks you should always do
# -----------------------------------------------------------------------------
section("Step 8: sanity checks")

z = container.variables[PSI.VariableKey{BranchInvestmentVariable, Line}("")]
v = container.variables[PSI.VariableKey{BranchCancellingFlowVariable, Line}("")]
for name in z.axes[1]
    built = round(Int, value(z[name]))
    max_v = maximum(abs(value(v[name, t])) for t in v.axes[2])
    println(rpad(name, 22), "built = ", built, "   max |v| = ", round(max_v; digits = 4))
    # Built line => cancelling flow is forced to zero by the big-M constraint.
    built == 1 && @assert max_v < 1e-6 "Built line has non-zero cancelling flow!"
    # Unbuilt line => the flow-canceled expression must be zero.
    if built == 0
        fc_max = maximum(abs(value(fc_exprs[name, t])) for t in fc_exprs.axes[2])
        @assert fc_max < 1e-6 "Unbuilt line still carries flow!"
    end
end

# -----------------------------------------------------------------------------
# Step 9 (exercise): force a candidate to be built and see the cost impact
# -----------------------------------------------------------------------------
section("Step 9: exercise - force candidate_line_1 to be built")

base_obj = JuMP.objective_value(jump_model)
fix(z["candidate_line_1"], 1; force = true)
solve!(model)
forced_obj = JuMP.objective_value(jump_model)
println("Optimal objective:         ", base_obj)
println("Objective, line 1 forced:  ", forced_obj)
println("Cost of forcing the build: ", forced_obj - base_obj, "  (>= 0 by optimality)")
unfix(z["candidate_line_1"])
