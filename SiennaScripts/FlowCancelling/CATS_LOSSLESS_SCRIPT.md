# CATS lossless flow-cancelling example

This guide walks through
[`jz_test_flowcancelling_lossless_cats.jl`](../../jz_test_flowcancelling_lossless_cats.jl):
loading and preparing the CATS system, selecting candidate lines and generator
locations, adding those candidates to the system, building and solving the
flow-cancelling model, and reviewing the results.

The script name calls the run *lossless*. That is the correct description of the
optimization formulation used here: the script builds
`build_model_with_flow_canceling_CATS`, which adds PTDF flow-cancelling
expressions but does not add quadratic-loss variables or loss constraints. The
`quadratic_losses_voltage_limit` option passed to this builder does not turn
losses on. See [the builder guide](./CATS_MODEL.md) for details.

## 1. Load and prepare CATS

### Load the serialized system

The script resolves `CATS_saved_reduced_sys.json` relative to the repository and
loads it with `build_cats_system`. This is the reduced saved CATS network, not
the full CATS data set. The builder also transforms time series to a 1-hour
horizon and adds two synthetic, lossless internal HVDC links; see
[`build_cats_system`](../../Systems/CATS/build_cats.jl).

The script then makes two study-specific adjustments:

```julia
set_cats_renewable_costs!(sys, 1.0)
scale_cats_loads!(sys, 2.5)
```

### Renewable generation costs

`set_cats_renewable_costs!(sys, 1.0)` replaces the variable operation-cost curve
for each `RenewableDispatch` generator. In system iteration order, generator
number `row` receives a linear cost coefficient:

```text
cost_sign × 0.01 × row
```

With `cost_sign = 1.0`, the renewable costs are small and positive, with a
slightly different coefficient per renewable. The function's documented
motivation is to retain an incentive for the synthetic HVDC links to carry
power, supporting the circular-flow scenario. It is a change to generator
operation costs, not a change to renewable availability or capacity.

### Load scaling

`scale_cats_loads!(sys, 2.5)` multiplies each `PowerLoad` component's current
active power and maximum active power by 2.5:

```text
active_power_new     = 2.5 × active_power_old
max_active_power_new = 2.5 × max_active_power_old
```

Thus the model represents a heavier-load scenario. This helper directly scales
those two load properties; it does not iterate over or separately rewrite load
time-series data.

### Time-series resolution and line-cost data

Next, `transform_single_time_series!(sys, Hour(2), Hour(2))` applies a 2-hour
horizon and 2-hour interval to the single time series. This makes the dispatch
model a short, one-period study rather than a full chronological planning run.

The script reads `CATS_line_costs_and_lengths.csv` from `WORKFLOW_DIR` into
`cost_data`. Candidate-line creation later uses this table to look up the
reference line's line cost and amortized hourly cost. `WORKFLOW_DIR` is an
external, machine-specific path defined near the top of the script, so it must
exist and contain the expected data file for the script to run.

## 2. Select candidate lines and generator locations

The script sets the selection parameters and calls:

```julia
upgraded_arcs, upgraded_arcs_buses, gens_to_duplicate =
    find_candidate_lines_and_gens(
        system,
        500,
        5,
        230.0,
        true,
        false,
    )
```

For the arguments in this run, the requested maximum is 500 candidate arcs, the
requested generator-bus count is 5, the dispatch used for screening applies
flow-limit constraints to branches touching buses at or above 230 kV, radial
reduction is enabled, and non-violated lines may be included to fill candidate
slots.

The function first solves a PTDF-based dispatch with line-flow slack variables.
It ranks lines with nonzero upper- or lower-flow-limit slacks by slack magnitude,
maps reduced branch names back to system arcs, and skips radial arcs. Because
the final argument is `false` for `violation_only`, it may fill remaining slots
with non-violated lines, ranked by their maximum observed flow divided by their
total rating. A selected non-violated line has its rating reduced in place to
approximately its maximum dispatch flow minus 5 MW (rounded, with a 1 MW
minimum). This makes it slightly overloaded for the subsequent candidate
workflow.

For generator locations, the function distributes the requested five buses
randomly across the selected arcs. It uses PTDF sensitivities to rank buses for
each arc and selects distinct PV buses that have thermal or renewable
generators. It then randomly picks an available generator at each selected bus.
As a result, generator picks and allocations can vary between runs unless the
random-number seed is fixed. The function may error if it cannot find the
requested number of eligible buses.

The three returned values are the arcs selected for upgrades, their endpoint
bus-number pairs, and the existing generator components selected for duplication.
This call requests up to 500 lines; it should not be read as a guarantee that
exactly 500 eligible, non-radial arcs will be returned.

For the full selection algorithm, ranking details, and derating explanation,
see [CATS candidate line and generator selection](../../Systems/CATS/CANDIDATE_SELECTION.md).

## 3. Add candidate lines and generators

### Candidate transmission lines

The script calls:

```julia
add_candidate_lines_without_parallel!(system, upgraded_arcs, cost_data, 1)
```

For each selected arc, this helper in
[`build_cats.jl`](../../Systems/CATS/build_cats.jl):

1. Finds all existing `Line` components on the arc. If none exist, it prints a
   message and skips that arc.
2. Creates a candidate `Line` named from the endpoint bus names with the suffix
   `_candidate`. Its electrical parameters are based on the first existing line
   on the arc. The candidate is modeled as a new circuit whose rating is the
   sum of the existing parallel-line ratings; its resistance and reactance are
   divided by the number of existing parallel circuits.
3. Adds candidate metadata to `ext`: `"candidate"`, `"is_candidate"`,
   `"cost"`, `"amoritized_cost_per_hour"`, and `"project_cost"`. Costs are
   looked up using the reference line name in `cost_data`. Here
   `project_cost` is the amortized hourly cost multiplied by the `1` time period
   passed by the script.
4. Creates a new intermediate PQ bus and replaces each existing line on the
   selected arc with two series line segments, one on each side of the
   intermediate bus. The original lines are removed; their electrical
   characteristics and total rating are carried over to the replacement
   segments.

The intermediate-bus topology is the helper's “without parallel” treatment: the
candidate circuit remains on the original endpoint-to-endpoint arc, while the
existing circuit is represented through the inserted intermediate bus. This
avoids representing the candidate as an ordinary parallel `Line` component on
the same arc.

The helper modifies `system` in place. The candidate line name and `ext` fields
are important downstream: the CATS model builder recognizes candidate lines by
the `"candidate"` substring in their names, while the objective reads
`ext["project_cost"]`.

### Candidate generators

The script then calls:

```julia
add_candidate_generators_to_network!(system, gens_to_duplicate)
```

For each selected source generator, this helper creates a new generator at the
same bus, named by appending `_candidate` to the original name. It supports
`ThermalStandard` and `RenewableDispatch`; other types raise an error.

- For a thermal unit, it copies the status, rating, base power, active-power
  output, maximum active-power limit, and operation cost. The candidate's
  active-power limits are set to `[0, original maximum]`.
- For a renewable unit, it copies rating, power factor, maximum active power,
  base power, and operation cost.
- When the original generator has a `"max_active_power"` single time series, the
  helper copies that series to the candidate.

Each duplicate is marked available and receives external fields
`"candidate" => true`, `"is_candidate" => true`, and `"project_cost" => 5000.0`.
The model builder adds binary investment constraints only for
`ThermalStandard` candidates. Consequently, a duplicated renewable is marked
as a candidate in its metadata but is not gated by a renewable investment
binary in this builder; it is modeled as an available renewable dispatch unit.
The generator helper also changes the system base units to `NATURAL_UNITS`; the
line builder and the model builder likewise operate on and mutate the same
system.

These helpers add the candidates to the network; they do not decide whether the
candidates are built. That decision is made by binary variables in the
optimization model.

## 4. Build the CATS flow-cancelling model

The script configures Gurobi and builds the model with:

```julia
model = build_model_with_flow_canceling_CATS(
    system;
    optimizer = optimizer,
    device_models = CAT_FC_MODELS,
    voltage_limit = 230.0,
    reduce_radial_branches = true,
    quadratic_losses_voltage_limit = 230.0,
    add_slack = true,
)
```

The active Gurobi options are `MIPGap = 1e-3`, `TimeLimit = 25000` seconds,
`Presolve = 2`, `Threads = 50`, `MIPFocus = 1`, `Heuristics = 0.3`, `Cuts = 2`,
`NumericFocus = 2`, and `ImproveStartTime = 300` seconds. These configure the
solver; they do not change the model formulation. The commented-out alternative
adds a `NonConvex` option for an older quadratic-loss experiment; it is not
active in this lossless script.

The `line_slacks = true` variable set immediately before candidate selection is
not passed to this call and does not control this model. The `add_slack = true`
keyword is the setting that enables line-flow limit slacks in the investment
model.

The builder converts lines whose names contain `"candidate"` to
`MonitoredLine`, constructs a PTDF network (with radial reduction enabled), and
creates a SCED `DecisionModel`. Existing `Line` flow constraints are filtered
to branches with at least one endpoint at or above 230 kV. Candidate
`MonitoredLine` components receive their own flow constraints without this
voltage filter. The builder then adds a binary investment variable for every
candidate line and continuous flow-cancelling variables for each candidate and
time step.

Big-M constraints force a candidate's cancelling term to zero when it is built,
and allow the PTDF flow correction when it is not built. PTDF shift terms are
added to existing- and candidate-line flow constraints. Candidate line
investment costs are read from each candidate's `project_cost`. The builder
also adds investment constraints for candidate `ThermalStandard` generators
marked with `"is_candidate" => true`; their output is bounded by maximum
capacity times a binary investment decision, and their `project_cost` is added
to the objective.

With `add_slack = true`, line thermal-limit slack variables are created for
existing and candidate lines and penalized at `1.0e5`. The PTDF network model
also has its own `use_slacks = true` setting. This can allow penalized violations;
it does not make the line limits strictly inviolable.

Two settings need special interpretation:

- `device_models = CAT_FC_MODELS` is accepted by the function signature but is
  currently unused. The builder installs its device models directly.
- `quadratic_losses_voltage_limit = 230.0` filters which existing-line corrected
  PTDF flow expressions are created, but this builder does not add loss
  variables or loss constraints. This run is therefore lossless despite that
  keyword's name and despite the script's output label saying “with losses.”

The builder returns a built model but does not solve it. The script measures
build time, calls `solve!(model)`, then retrieves
`BranchInvestmentVariable` results keyed by `MonitoredLine`. Values above 0.5
are treated as built lines in the printed summary.

The script also computes `M = 2π × (1 / minimum line reactance)` and passes it
to `print_results_summary`. This value is printed as run metadata; it is not
passed to `build_model_with_flow_canceling_CATS` and does not set that builder's
big-M bounds.

For a more complete explanation of the builder's arguments, equations,
candidate-line constraints, and caveats, see
[CATS flow-cancelling model builder](./CATS_MODEL.md).

## 5. Results, summary, and output files

The script prints the objective and uses `print_results_summary` to report the
input settings, the number and names of built lines, solver gap information,
and build/solve times. It passes `2.5` as the load scale and `false` as
`violation_only`; the summary therefore reports the non-violated candidate-line
rating adjustment as “Basecase Power Flow - 5 MW.”

It then writes every variable table returned by `PSI.read_variables` to CSV
files under `CATS_results/230kV_Candidate_500`. Finally, it scans result
variable tables for upper/lower slack variables belonging to `Line` or
`MonitoredLine` and prints entries whose absolute value exceeds `1e-6`. This is
a post-solve diagnostic to help identify which line thermal limits were relaxed.
