# Systems

This folder holds the **system builders** — the functions that construct the
PowerSystems.jl (`PSY.System`) objects that every model, simulation, and example
script in this repository consumes. Each subfolder targets one test system and
returns a `System` that is ready to feed into a UC / ED problem template.

Four systems are provided, in increasing order of size and complexity:

| System | Folder | Buses (approx.) | Use it for |
| ------ | ------ | --------------- | ---------- |
| 5-bus  | `5bus/` | 5   | Fast iteration, transmission-expansion / flow-cancelling experiments |
| RTS    | `RTS/`  | 73  | Realistic-but-small benchmark; circular-flow and loss studies |
| CATS   | `CATS/` | ~8500 | Large California system; production-scale stress tests |
| EI     | `EI/` | Large | Eastern Interconnection UC, ED, and investment studies |

The builders integrate with the script libraries in
[`../SiennaScripts`](../SiennaScripts/README.md).

---

## `5bus/build_5bus.jl`

Matpower 5-bus base system plus tooling for transmission-expansion / candidate-line
studies (used by the flow-cancelling work).

Key entry points:

| Function | Purpose |
| -------- | ------- |
| `build_matpower_5bus_with_updated_lines()` | Build the 5-bus system, attach single-time-series load, linearize generation costs, and adjust line ratings. The standard starting point. |
| `update_generation_costs!(sys)` | Replace thermal cost curves with linear (no fixed / no-load) costs. |
| `update_line_ratings!(sys, thermal_multiplier)` | Scale line ratings and pin a couple of specific lines. |
| `add_candidate_line_data!(sys)` / `add_candidate_line_data_without_parallel!(sys)` | Add candidate (investment) lines, with or without modeling them as parallel circuits. |
| `add_new_line_without_parallel!`, `update_line_to_parallel!`, `candidate_projects_data`, `reconductoring_candidate_data` | Lower-level helpers for building candidate-line and reconductoring scenarios. |

## `RTS/build_rts.jl`

Modified RTS-GMLC day-ahead system. This is the main system used by the
**CircularFlows** examples.

Key entry points:

| Function | Purpose |
| -------- | ------- |
| `build_rts_system()` | Build the RTS system, transform to hourly single time series, and configure the HVDC line (lossless, ±limits). |
| `set_renewable_costs!(sys, cost_sign)` | Set renewable cost curves with a chosen sign. A **positive** sign makes the HVDC loop profitable (circular flow appears); a **negative** sign removes the incentive. This sign trick drives the Scenario A / B contrast in the examples. |
| `make_uc_template()` | PTDF-based UC `ProblemTemplate` with an AC power flow evaluation (loss + voltage-stability factors). |
| `build_rts_model_with_quadratic_losses(sys)` | RTS model with the quadratic `I²R` loss term added to the copper-plate balance. |
| `build_rts_uc_models_hv(...)` / `build_rts_ed_models_hv(...)` | Device models with a `filter_function` that removes low-voltage branches from the thermal-limit constraints (PTDF still full-size for losses). |
| `build_rts_ed_models_acopf()` | ED device models for the `ACPPowerModel` (ACOPF) formulation. |

## `CATS/build_cats.jl`

Large California Test System (CATS). The system itself is stored as serialized
artifacts in this folder and loaded from disk rather than rebuilt.

Serialized data (large binaries):

- `CATS_saved_sys.json` / `CATS_saved_sys_metadata.json` / `CATS_saved_sys_time_series_storage.h5` — full system.
- `CATS_saved_reduced_sys.*` — reduced variant.

Key entry points:

| Function | Purpose |
| -------- | ------- |
| `build_cats_system(cats_json_path)` | Deserialize a CATS `System` from the JSON path. |
| `set_cats_renewable_costs!(sys, cost_sign)` | Same renewable-cost sign trick as RTS, for inducing/suppressing circular flows. |
| `scale_cats_loads!(sys, scale_factor)` | Uniformly scale loads. |
| `build_cats_uc_models_hv(...)` / `build_cats_ed_models_hv(...)` | CATS device models with the low-voltage branch `filter_function`. Note CATS uses `Transformer2W` (not `TapTransformer`) and has `SynchronousCondenser`. |
| `build_cats_ed_models_acopf(...)` | CATS ED device models for the ACOPF formulation. |
| `CATS_UC_MODELS` / `CATS_ED_MODELS` | Default device-model dictionaries for CATS. |
| `find_candidate_lines_and_gens(...)` | Select candidate transmission arcs and generator locations from a slack-enabled PTDF dispatch. See [candidate selection details](CATS/CANDIDATE_SELECTION.md), including the optional derating of non-violated lines. |

> The HV `filter_function` removes the per-branch flow-limit constraints for
> low-voltage branches but keeps their contribution to the quadratic loss term:
> the full system PTDF must still be passed to the PSI `NetworkModel`.

## `EI/build_ei.jl`

Include this file to load the EI builder and its flow-cancelling helpers.
`build_ei_system(path)` loads an EI JSON and its
adjacent metadata and time-series files, using the reference's two-hour horizon
and interval by default. `EI_UC_MODELS` and `EI_ED_MODELS` include the EI hydro,
storage, load, and HVDC formulations. Use `make_ei_template` to apply them:
it configures the transport network for multi-terminal HVDC and defaults to
constraining available lines with **both** endpoints at least 500 kV. Candidate
lines are always constrained. The full PTDF still includes other AC branches.

`find_ei_candidate_lines_and_gens` selects existing `Line` arcs and thermal or
renewable generators from a slack-enabled dispatch. The
`add_candidate_lines_without_parallel!` and `add_candidate_generators_to_network!`
helpers add these candidates; the former needs a line-cost DataFrame as in the
CATS workflow. `build_ei_flow_canceling_model` converts candidate lines to
`MonitoredLine` in place and returns `(model, ptdf)`. Select `losses = :none`,
`:quadratic`, or `:pwl`; quadratic and PWL losses cover `Line` and
`MonitoredLine` flows, not transformer flows. The shared flow-expression helper
always keeps monitored lines for losses, even below the loss-voltage threshold.
Each AC subnetwork's balance includes only the losses of its own branches.
PWL losses use tangent lower bounds, so modeled losses can be inflated when
additional losses are not costly; check the reported PWL validation.
An optimizer must be supplied; quadratic losses require a compatible solver.

### EI line cost data

[`EI_line_costs_and_lengths.csv`](EI/EI_line_costs_and_lengths.csv) contains
one row per `Line` or `MonitoredLine` in the aggregated EI system, plus the
additional lines in the offshore-HVDC PTDF variant. Shared line types and
parallel counts come from the aggregated system. The `line_name`,
`line_cost_millions`, and `amoritized_cost_per_hour` columns are compatible
with `add_candidate_lines_without_parallel!`.

Distances and costs are **synthetic**, not engineering estimates. Each bus
pair deterministically samples a distance from the CATS line-distance
distribution using a SHA-256 hash of its sorted bus numbers; parallel lines
therefore have the same distance. Costs use $2 million/mile below 200 kV,
$3 million/mile from 200 to below 345 kV, and $5 million/mile at 345 kV or
above, based on the from-bus voltage. As in the CATS data, hourly costs use
straight-line amortization over 20 years (8,760 hours/year), with no financing.
The spelling `amoritized_cost_per_hour` is retained for compatibility.

Run `julia --project=. jz_test_pwl_losses_ei.jl` from the repository root to
select EI line and generator candidates, then solve both lossless and PWL
flow-cancelling models on that same candidate scenario. It uses Xpress, the
aggregated EI system, and the synthetic EI cost CSV. Results are written to
separate `lossless/` and `pwl/` folders under `EI_results/500kV_Candidate_500/`.
The script defaults to 500 candidate lines, five candidate generators, and a
two-hour investment-cost horizon; adjust the function arguments for a smaller
study. Candidate selection may derate non-violated lines, as in the CATS example.
