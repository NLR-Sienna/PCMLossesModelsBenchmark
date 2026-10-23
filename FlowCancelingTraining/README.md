# Flow-Canceling Training: 5-Bus Lossless Model

A hands-on introduction to the **lossless flow-canceling transmission-investment
model** on the 5-bus system. You will build the system, add candidate lines and
generators, build and solve the mixed-integer model, and check the results.

- Script: [`train_5bus_lossless_flowcanceling.jl`](./train_5bus_lossless_flowcanceling.jl)
- Model code: [`../SiennaScripts/FlowCancelling/build_models.jl`](../SiennaScripts/FlowCancelling/build_models.jl)
- 5-bus data builders: [`../Systems/5bus/build_5bus.jl`](../Systems/5bus/build_5bus.jl)
- Reference (full) 5-bus script: [`../script_5bus_flowcancelling.jl`](../script_5bus_flowcancelling.jl)

---

## 1. Learning goals

After this training you should be able to:

1. Explain why a PTDF network model needs special treatment for candidate lines.
2. Explain the roles of the binary `z`, the cancelling flow `v`, and the big-M constraint.
3. Add candidate lines and generators to a 5-bus system.
4. Build, solve, and read the results of the lossless model.
5. Run the sanity checks that confirm the formulation behaves correctly.

## 2. Prerequisites

- Julia 1.10+ (tested with 1.12) and this repository checked out.
- Basic Julia and JuMP knowledge; a rough idea of DC power flow and PTDFs.
- Optimizer: **HiGHS** is used by default (open source, no license).
  Gurobi works too; set `USE_GUROBI = true` at the top of the script.
- First run downloads/precompiles packages (several minutes).

```bash
cd PCMLossesModelsBenchmark
julia FlowCancelingTraining/train_5bus_lossless_flowcanceling.jl
```

The script activates the repository `Project.toml` itself. You can also run it
line by line in the VS Code Julia REPL.

---

## 3. Background

### 3.1 The problem

In a PTDF-based unit-commitment/dispatch model the flow on branch `l` is

```
f_l[t] = sum_i PTDF[l, i] * P_i[t]
```

and is limited by the rating: `-R_l <= f_l[t] <= R_l`.

The PTDF matrix is computed from a **fixed topology**. If a *candidate* line is
included in the PTDF, it always carries flow. If it is left out, we cannot let
the model "turn it on" without recomputing the PTDF, which is impossible inside
a MILP.

### 3.2 The flow-canceling idea

Keep the candidate line **in** the PTDF network and let the optimizer *cancel*
its effect when it is not built:

| Symbol | Meaning | Code |
| ------ | ------- | ---- |
| `z_k` ∈ {0,1} | 1 if candidate line `k` is built | `BranchInvestmentVariable` |
| `v_k[t]` | continuous cancelling flow for candidate `k` | `BranchCancellingFlowVariable` |
| `Δ_{l,k}` | `PTDF[from_k, l] − PTDF[to_k, l]` | `_get_ptdf_shift_term` |
| `M` | big-M, `max(rating_k, M_max)` | `add_bigM_linking_constraints!` |

1. **Big-M linking.** `|v_k[t]| <= M (1 − z_k)`.
   - Built (`z=1`): `v = 0`, so the line behaves as an ordinary PTDF line.
   - Not built (`z=0`): `v` is free.
2. **Shift terms on existing lines.** For every existing line `l`, the rating
   bounds become
   `-R_l <= f_l[t] + sum_k Δ_{l,k} v_k[t] <= R_l`.
   When `k` is not built, `v_k` is chosen so that this correction removes the
   effect of the unbuilt line on `l`.
3. **Candidate line constraint.** On the candidate itself the corrected flow is
   `f_k + (Δ_{k,k} − 1) v_k + sum_{j≠k} Δ_{k,j} v_j`. An unbuilt candidate
   therefore carries zero flow.
4. **Costs.** `project_cost * z` (lines) and `project_cost * x` (generators) are
   added to the objective.

"Lossless" means no I²R loss terms are included. The lossy variant lives in
`build_model_with_flow_canceling_and_quadratic_losses`; do this lossless
training first.

### 3.3 Candidate generators

A candidate generator has `ext["is_candidate"] = true` and `ext["project_cost"]`.
The model adds a binary `x_g` and `p_g[t] <= p_max_g * x_g`.

### 3.4 Where things live

| Task | Function (file) |
| ---- | --------------- |
| Build 5-bus system | `build_matpower_5bus_with_updated_lines` (`build_5bus.jl`) |
| Candidate generators | `candidate_projects_data` (`build_5bus.jl`) |
| Candidate lines | `add_candidate_line_data_without_parallel!` (`build_5bus.jl`) |
| Build full model | `build_model_with_flow_canceling_terms` (`build_models.jl`) |
| Variables / big-M / shift terms | `add_branch_investment_variables!`, `add_branch_cancelling_flow_variables!`, `add_bigM_linking_constraints!`, `add_shift_terms_to_*_constraints!` |

---

## 4. Walkthrough of the script

| Step | What happens |
| ---- | ------------ |
| 0 | Load helper files; choose the optimizer. |
| 1 | Build the 5-bus system, convert time series to a 2-hour, 1-window horizon, disable the phase-shifting transformer `bus-3-bus-4-i_5`. |
| 2 | Add `candidate_thermal_1` (cost 100) and `candidate_thermal_2` (cost 50000). |
| 3 | Add `candidate_line_1` (parallel to `bus-4-bus-10-i_7`, cost 10000) and `candidate_line_2` (parallel to `bus-1-bus-4-i_2`, cost 3000). The existing lines are split in two segments through an intermediate bus so the PTDF is well defined. |
| 4 | Build the flow-canceling model. |
| 5 | Solve. |
| 6 | Read `BranchInvestmentVariable` and `GenerationInvestmentVariable`. |
| 7 | Inspect corrected flows and the cancelling variables. |
| 8 | Run sanity checks. |
| 9 | Exercise: force a candidate line to be built and compare the objective. |

> **Naming rule:** the model identifies candidate lines by the substring
> `"candidate"` in the line name. Do not use that word in names of existing lines.

---

## 5. Expected output

Numbers below come from a reference run with HiGHS; small numeric differences are
fine, but the decisions should match.

```
Candidate line decisions (1 = build):
   candidate_line_2      1.0
   candidate_line_1      0.0
Candidate generator decisions (1 = build):
   candidate_thermal_1   1.0
   candidate_thermal_2   0.0

Objective value: ~27063.86

candidate_line_2      built = 1   max |v| = 0.0
candidate_line_1      built = 0   max |v| = 2.0

Objective, line 1 forced:  ~31571.73   (cost of forcing ≈ 4507.87)
```

How to read it:

- `candidate_line_2` is built, so its `v` is `0` (big-M).
- `candidate_line_1` is not built, so `v = −2.0 p.u.` cancels the flow it would
  otherwise carry; its corrected flow `PTDFBranchFlowWithFC` is `0`.
- Forcing an unneeded build can only increase the objective (here by ~4508).

---

## 6. Sanity checks (always do these)

1. Built line ⇒ `v = 0` (Step 8 asserts this).
2. Unbuilt line ⇒ corrected flow `= 0` (Step 8 asserts this).
3. Corrected flows on all lines are within ratings.
4. Forcing a build never lowers the objective (Step 9).
5. Compare with the base model (no candidates): investment should only appear
   when it relieves congestion or enables cheaper generation.

## 7. Exercises

1. Change `project_cost` of `candidate_line_1` to `100.0` (edit
   `add_candidate_line_data_without_parallel!` or override `get_ext(line)["project_cost"]`
   before building). Does it get built now? Why?
2. Raise the load (e.g. multiply `max_active_power`) and observe how the
   investment decisions change.
3. Lower the rating of `bus-1-bus-2-i_1` to create congestion; which candidates
   appear?
4. Fix `candidate_line_2` to `0` with `fix(z["candidate_line_2"], 0; force = true)`
   and re-solve. How does the objective change?
5. Read `build_model_with_flow_canceling_terms` line by line and map each call to
   Section 3.2.
6. Advanced: run `build_model_with_flow_canceling_and_quadratic_losses(sys; ...)`
   on the same system and compare objectives with the lossless one.

## 8. Troubleshooting

| Symptom | Cause / fix |
| ------- | ----------- |
| `Gurobi ... license` error | Use HiGHS (`USE_GUROBI = false`) or configure your license. The script always loads the Gurobi package because `build_models.jl` references it. |
| `PTDFBranchFlowWithFC__Line is not stored` | That expression is added after the model is built and is not written to the results; read it from `model.internal.container.expressions` as in Step 7. |
| Candidate not recognized | Its name must contain `"candidate"`; generators also need `ext["is_candidate"] = true`. |
| `PTDF ... shift term set to 0` warning | A candidate bus is not in the PTDF; check the buses of the candidate arc. |
| Everything is slow the first time | Julia precompilation; later runs are faster. |
| Different decisions with another solver | Ties/MIP gap; tighten `mip_rel_gap` (HiGHS) or `MIPGap` (Gurobi). |

## 9. Next steps

- [`../SiennaScripts/FlowCancelling/README.md`](../SiennaScripts/FlowCancelling/README.md): full API and loss model.
- [`../script_5bus_flowcancelling.jl`](../script_5bus_flowcancelling.jl): lossless plus quadratic-loss comparison.
- [`../SiennaScripts/FlowCancelling/CATS_LOSSLESS_SCRIPT.md`](../SiennaScripts/FlowCancelling/CATS_LOSSLESS_SCRIPT.md): the same workflow on the CATS system.
