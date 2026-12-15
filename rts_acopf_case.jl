using Pkg
Pkg.activate(".")

using PowerSystems
using PowerSimulations
using PowerSystemCaseBuilder
using HydroPowerSimulations
using InfrastructureSystems
using JuMP
using Dates
#using Gurobi
using Ipopt
using CSV
import PowerSystems as PSY
import PowerSimulations as PSI
import PowerSystemCaseBuilder as PSB

# Case index (1-based) comes from the first argument or SLURM_ARRAY_TASK_ID.
const CASE = parse(Int, length(ARGS) >= 1 ? ARGS[1] : get(ENV, "SLURM_ARRAY_TASK_ID", "1"))
const DAYS_PER_CASE = 4
const HOURS_PER_CASE = 24 * DAYS_PER_CASE

sys = build_system(PSISystems, "modified_RTS_GMLC_DA_sys_noForecast"; force_build = true)
#sys = System("modified_RTS_GMLC_DA_sys_noForecast.json")
transform_single_time_series!(sys, Hour(1), Hour(1))

const POWER_FACTOR = 0.95
const Q_TO_P_RATIO = tan(acos(POWER_FACTOR))   # ≈ 0.3287 (lagging/inductive)

for l in get_components(PowerLoad, sys)
    set_max_reactive_power!(l, Q_TO_P_RATIO * get_max_active_power(l))
    set_reactive_power!(l, Q_TO_P_RATIO * get_active_power(l))
end

# Each case covers HOURS_PER_CASE hourly steps; the last case is truncated to the data end.
initial_times = PSY.get_forecast_initial_times(sys)
first_hour = (CASE - 1) * HOURS_PER_CASE
n_total = length(initial_times)
first_hour < n_total || error("Case $CASE is beyond the data ($n_total hours)")
steps = min(HOURS_PER_CASE, n_total - first_hour)
start_time = initial_times[first_hour + 1]
@info "Case $CASE: start=$start_time steps=$steps"

output_dir = "./RTS_ACOPF_noSlack/case_$(lpad(CASE, 3, '0'))"
mkpath(output_dir)

optimizer = JuMP.optimizer_with_attributes(Ipopt.Optimizer,
    "max_cpu_time" => 25000.0, "tol" => 1e-6, "print_level" => 5,
)

template = ProblemTemplate(NetworkModel(ACPPowerModel; use_slacks = true))
set_device_model!(template, DeviceModel(ThermalStandard, ThermalDispatchNoMin))
set_device_model!(template, PowerLoad, StaticPowerLoad)
set_device_model!(template, DeviceModel(RenewableDispatch, RenewableFullDispatch))
set_device_model!(template, HydroDispatch, HydroDispatchRunOfRiver)
set_device_model!(template, DeviceModel(TwoTerminalGenericHVDCLine, HVDCTwoTerminalLossless))
set_device_model!(template, RenewableNonDispatch, FixedOutput)
set_device_model!(template, DeviceModel(Line, StaticBranch, use_slacks = false))
set_device_model!(template, DeviceModel(TapTransformer, StaticBranch, use_slacks = false))

model = DecisionModel(
    template,
    sys;
    optimizer = optimizer,
    name = "ED",
    store_variable_names = true,
    check_numerical_bounds = false,
    optimizer_solve_log_print = true,
    calculate_conflict = true,
)

models = SimulationModels(decision_models = [model])
sequence = SimulationSequence(models = models, ini_cond_chronology = InterProblemChronology())
sim = Simulation(
    name = "RTS_PCM_AC",
    steps = steps,
    models = models,
    sequence = sequence,
    initial_time = start_time,
    simulation_folder = output_dir,
)
build!(sim) == PSI.SimulationBuildStatus.BUILT || error("Build failed for case $CASE")
execute!(sim)

function save_to_csv(cont, model_name, save_dir = ".")
    mkpath(save_dir)
    for (name, df) in cont
        CSV.write(joinpath(save_dir, "$(name)_$(model_name).csv"), df)
    end
end

results = SimulationResults(sim; ignore_status = true)
results_ed = get_decision_problem_results(results, "ED")
set_system!(results_ed, sys)
path = joinpath(results.path, "results")
save_to_csv(PSI.read_realized_variables(results_ed), "ED_case_$(lpad(CASE, 3, '0'))", path)
save_to_csv(PSI.read_realized_parameters(results_ed), "ED_case_$(lpad(CASE, 3, '0'))", path)
save_to_csv(PSI.read_realized_duals(results_ed), "ED_case_$(lpad(CASE, 3, '0'))", path)
save_to_csv(PSI.read_realized_aux_variables(results_ed), "ED_case_$(lpad(CASE, 3, '0'))", path)
save_to_csv(PSI.read_realized_expressions(results_ed), "ED_case_$(lpad(CASE, 3, '0'))", path)
