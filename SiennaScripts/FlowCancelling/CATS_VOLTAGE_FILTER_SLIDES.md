---
marp: true
title: CATS Line Voltage Filter
paginate: true
---

# CATS Line Voltage Filter

### Why the current scenarios use a 230 kV cutoff

The CATS candidate-line scenarios use a voltage threshold to choose which
**existing line thermal limits** are explicitly enforced in the dispatch
models.

**Current threshold:** 230 kV  
**Planned comparison:** 500 kV

The purpose of the comparison is to understand how the modeled thermal-limit
scope changes the candidate set, investment decisions, and solver performance.

---

## What the voltage filter means

A branch is included in the filtered set if **either endpoint** meets the
threshold:

```text
max(from-bus voltage, to-bus voltage) >= voltage threshold
```

- At **230 kV**, lines connected to a bus at 230 kV or above pass the filter.
- At **500 kV**, only lines connected to a bus at 500 kV or above pass it.
- A line is selected by its endpoint bus voltage; this is not a filter on line
  loading or a separate line-voltage measurement.

**Important:** filtering thermal-limit constraints is not the same as removing
branches from the network.

---

## Where the 230 kV filter is applied

The current example uses **230.0** in two separate stages:

1. **Candidate screening** — `candidate_line_limit = 230.0` is passed to
   `find_candidate_lines_and_gens`. It filters which existing `Line` components
   receive flow-limit constraints and slacks in the screening dispatch used to
   identify overloaded/high-loading arcs.
2. **Investment model** — `voltage_limit = 230.0` is passed to
   `build_model_with_flow_canceling_CATS`. It filters the existing `Line`
   thermal-limit constraints in the final investment model.

The PTDF network is still constructed from the system network. The voltage
threshold controls the set of explicit line-flow limits—not whether a branch
exists in the network representation.

---

## What the filter does not apply to

- **Candidate lines:** the investment builder converts candidate lines to
  `MonitoredLine`; these candidate constraints are installed separately and are
  not removed by the existing-`Line` voltage filter.
- **Candidate generation:** the voltage cutoff does not filter generator
  candidates.
- **Quadratic losses:** `quadratic_losses_voltage_limit` is a separate keyword.
  In the current lossless builder it only filters corrected flow expressions;
  it does not activate quadratic-loss variables or constraints.

This distinction matters when comparing voltage thresholds: document the
screening cutoff and final-model cutoff separately, and do not describe the
230/500 kV choice as deleting low-voltage network branches.

---

## Current 230 kV scenario definition

| Stage | Current setting | Effect |
| --- | ---: | --- |
| Candidate-screening dispatch | 230 kV | Applies screening flow limits to existing lines with at least one endpoint ≥ 230 kV |
| Final flow-cancelling model | 230 kV | Applies model thermal limits to existing lines with at least one endpoint ≥ 230 kV |
| Candidate-line constraints | No voltage filter | Candidate `MonitoredLine` limits remain modeled |
| Network/PTDF | Full supplied network, with configured radial reduction | Voltage filter does not remove branches from the PTDF network |

For the existing 100-, 500-, and 1,000-candidate runs, this 230 kV filter is
part of the common study setup.

---

## Planned 230 kV vs. 500 kV comparison

At 500 kV, the existing-line thermal constraints are restricted to lines with
at least one endpoint at or above 500 kV. This provides a more selective
high-voltage-only constraint scope than the current 230 kV setup.

**Expected comparison questions**

- How many existing line-flow constraints remain?
- Which overloads and candidate arcs are found during screening?
- How many candidate lines are built in the investment solution?
- How do objective, solve time, incumbent, bound, and final MIP gap change?
- Are any newly unconstrained lower-voltage corridors important to feasibility
  or dispatch?

These are measurements to collect from the future runs, not assumed outcomes.

---

## Design the threshold comparison deliberately

There are two useful experiment designs:

**A. Isolate the final-model filter**

- Keep the candidate line and generator sets fixed.
- Change only the investment model's `voltage_limit`: 230 → 500 kV.
- This isolates how final-model thermal-constraint scope affects the solution.

**B. Compare the full end-to-end workflow**

- Change both `candidate_line_limit` and `voltage_limit`: 230 → 500 kV.
- Re-run screening and candidate selection at each cutoff.
- This measures the combined effect of different candidate discovery and final
  model constraint scope.

Report which design is used. The end-to-end design changes both the constraints
and likely the candidate set, so its outcomes cannot be attributed to the final
model filter alone.

---

## Recommended run protocol and reporting

For a meaningful 230/500 kV comparison:

- Keep load scaling, time horizon, candidate count, candidate generator count,
  radial reduction, slack penalty, solver settings, and stopping limits fixed.
- Record both voltage keywords for every run:
  `candidate_line_limit` and `voltage_limit`.
- Fix and record the random seed, or reuse identical candidate sets when
  isolating only the final-model filter.
- Record the number of existing line thermal-limit constraints, candidate
  lines built, objective, best bound, final gap, build time, and solve time.
- Clearly distinguish proven optimal solutions from time-limited incumbents.

This makes the 500 kV results an interpretable comparison to the existing 230 kV
scenarios rather than a comparison confounded by changed candidate selection or
random draws.

---

## Related documentation

- [CATS candidate selection and system preparation slides](./CATS_CANDIDATE_WORKFLOW_SLIDES.md)
- [CATS 100/500/1,000 candidate scenario comparison](./CATS_SCENARIO_COMPARISON_SLIDES.md)
- [CATS candidate selection details](../../Systems/CATS/CANDIDATE_SELECTION.md)
- [CATS flow-cancelling model builder](./CATS_MODEL.md)
