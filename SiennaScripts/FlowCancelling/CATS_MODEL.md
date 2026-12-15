# CATS flow-cancelling model builder

This document describes `build_model_with_flow_canceling_CATS`, implemented in
[`Systems/CATS/build_cats.jl`](../../Systems/CATS/build_cats.jl). The builder creates
a PTDF-based security-constrained economic-dispatch (SCED) `DecisionModel` with
binary candidate-line investment decisions and flow-cancelling terms. It builds
the model but does **not** solve it.

## Function signature

```julia
build_model_with_flow_canceling_CATS(
    system;
    optimizer = optimizer_with_attributes(Gurobi.Optimizer),
    device_models = CAT_FC_MODELS,
    voltage_limit = 0.0,
    reduce_radial_branches = false,
    quadratic_losses_voltage_limit = 0.0,
    add_slack = false,
)
```

| Keyword | Purpose and behavior |
| --- | --- |
| `system` | CATS `PSY.System` containing existing devices and candidate lines. Candidate lines are recognized by names containing `"candidate"`. The builder converts those components from `Line` to `MonitoredLine` in place, and changes the system base units to `NATURAL_UNITS`. Pass a fresh or copied system if the original component types and units need to be preserved. |
| `optimizer` | Optimizer factory/attributes passed to `DecisionModel`. Defaults to Gurobi. The caller must have a compatible solver available. |
| `device_models` | Present in the signature, but currently **not used** by this function. The builder directly installs the device models listed below; supplying a different dictionary does not change them. |
| `voltage_limit` | Selects existing `Line` components for branch-flow constraints: a line is included if either endpoint's base voltage is greater than or equal to the limit. `0.0` includes all such lines. Candidate `MonitoredLine` components are installed without this filter. |
| `reduce_radial_branches` | If true, constructs the PTDF using `RadialReduction`; otherwise it uses the unreduced network. |
| `quadratic_losses_voltage_limit` | Passed to the helper that creates flow expressions with flow-cancelling corrections. For ordinary `Line` expression entries, it filters by endpoint voltage; `MonitoredLine` candidate entries are kept. **This builder does not add quadratic-loss variables or loss constraints**, so this keyword alone does not model losses. Use `build_model_with_flow_canceling_and_quadratic_losses_CATS` when quadratic losses are required. |
| `add_slack` | Enables line-flow limit slack variables for `Line` and `MonitoredLine` device models. When true, the builder sets their objective penalty coefficient to `1.0e5`. The PTDF network model itself is configured with `use_slacks = true` regardless of this option. |

## What the builder returns

The return value is a built `DecisionModel`. The function calls `build!` before
returning; the caller typically then runs:

```julia
model = build_model_with_flow_canceling_CATS(system; ...)
solve!(model)
results = OptimizationProblemResults(model)
```

It does not return investment decisions directly. After solving, retrieve the
line decisions from the `BranchInvestmentVariable` container keyed by
`MonitoredLine`. For example, the repository's CATS examples read
`PSI.VariableKey{BranchInvestmentVariable, MonitoredLine}("")` from the results.

## Construction sequence

### 1. Convert candidate lines

The builder collects every `Line` whose name contains the case-sensitive substring
`"candidate"` and converts it to `MonitoredLine`. It then refreshes the collection
because conversion replaces the original components. Those monitored lines are
the investment candidates in the rest of the function.

Consequently, ensure candidate names are unique and follow this naming convention.
The name test is not based on an external-field flag such as `"is_candidate"`.

### 2. Build the PTDF network and template

The builder creates a `Ybus` and PTDF matrix, optionally applying radial reduction.
It then creates a `PTDFPowerModel` template with network slacks enabled and installs
these device models directly:

| Device | Formulation installed |
| --- | --- |
| `ThermalStandard` | `ThermalBasicDispatch` |
| `PowerLoad` | `StaticPowerLoad` |
| `RenewableDispatch` | `RenewableFullDispatch` |
| `HydroDispatch` | `HydroDispatchRunOfRiver` |
| `HydroReservoir` | `HydroEnergyModelReservoir` |
| `TwoTerminalGenericHVDCLine` | `HVDCTwoTerminalLossless` |
| `RenewableNonDispatch` | `FixedOutput` |
| `Line` | `StaticBranch`, with optional flow slacks and the `voltage_limit` filter |
| `MonitoredLine` | `StaticBranch`, with optional flow slacks; candidate lines are not voltage-filtered here |

The decision model is named `"SCED"`. It stores variable names, requests conflict
calculation, disables numerical-bound checking, and enables solver log output.
The model is built in a temporary output directory.

### 3. Add candidate-line investment and flow-cancelling variables

For each candidate `MonitoredLine` \(k\), the builder adds:

- a binary investment variable \(z_k\), where 1 means built and 0 means not built;
- a continuous flow-cancelling variable \(v_{k,t}\) for every model time step \(t\).

The builder links them with big-M bounds:

```text
-M_k (1 - z_k) <= v_k,t <= M_k (1 - z_k)
M_k = max(candidate line rating, M_max)
```

Here `M_max` is the shared constant defined in
[`build_models_CATS.jl`](./build_models_CATS.jl). Thus, when \(z_k = 1\), the
cancelling variable is forced to zero. When \(z_k = 0\), it can take values within
the big-M bounds so the PTDF flow effects of an unbuilt candidate can be cancelled.

### 4. Modify line-flow limits with PTDF shifts

For each candidate arc and monitored branch, a PTDF shift coefficient is
calculated from the candidate's endpoint buses and the monitored branch. The
builder inserts these coefficients into the existing-branch flow constraints and
into the candidate-line constraints.

For existing branches, the correction terms account for the change in flows
caused by candidate-line investment. For a candidate branch, the modified upper
and lower flow constraints couple its flow limit to both its investment binary
and its own and other candidates' cancelling variables. This makes its flow
capacity available only when built, while preserving a consistent PTDF
representation of the network.

Branch-name-to-arc maps from the network-reduction data are used when resolving
the PTDF branch axes. This matters when parallel branches have been aggregated
into reduced branches; corrections are applied to the model's reduced constraint
axes rather than assuming each axis corresponds one-to-one with a system
component.

### 5. Add investment costs and candidate-generator limits

For each candidate line, the objective receives:

```text
line project cost × z_k
```

The cost is read from the line's `"project_cost"` external field and defaults to
zero when absent.

The builder also calls `add_candidate_generation_investment_constraints!` for
`ThermalStandard` only. Each thermal generator marked with
`ext["is_candidate"] == true` gets a binary investment variable \(x_g\), the
constraints

```text
active_power_g,t <= maximum_active_power_g × x_g
```

for every time step, and an objective term `project_cost × x_g` (defaulting to
zero if that field is absent). Renewable candidate generators are not passed
through this investment-constraint helper by this builder.

### 6. Create corrected PTDF flow expressions

The builder creates `PTDFBranchFlowWithFC` expressions from the original PTDF
branch-flow expressions plus the flow-cancelling corrections. These expressions
are created only for branch types whose original `PTDFBranchFlow` expression is
present in the model. They are used to expose corrected branch flows and can be
consumed by loss-model helpers; creating them by itself does not impose any
quadratic-loss constraints.

## Slack behavior

The PTDF network model is created with `use_slacks = true`. Separately,
`add_slack` controls whether the `StaticBranch` device models create upper and
lower flow-limit slack variables for `Line` and `MonitoredLine`. If enabled, all
such variables receive an objective coefficient of `1.0e5`. This is a penalty
coefficient in the model's objective units, not a hard prohibition on violating
the flow limits.

## Example

```julia
model = build_model_with_flow_canceling_CATS(
    system;
    optimizer = optimizer,
    device_models = CAT_FC_MODELS, # currently ignored by this builder
    voltage_limit = 230.0,
    reduce_radial_branches = true,
    add_slack = true,
)

solve!(model)
results = OptimizationProblemResults(model)
line_investments = read_variable(
    results,
    PSI.VariableKey{BranchInvestmentVariable, MonitoredLine}(""),
)
```

The example builds and solves the flow-cancelling investment model without
quadratic losses. To include the repository's quadratic-loss formulation, use
`build_model_with_flow_canceling_and_quadratic_losses_CATS` instead and configure
its loss-related options.
