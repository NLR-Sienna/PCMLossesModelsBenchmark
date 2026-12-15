---
marp: true
title: CATS Candidate Selection and System Preparation
paginate: true
---

# CATS Candidate Selection & System Preparation

### Candidate lines · candidate generators · network preparation

**Workflow**

`Prepare CATS → screen lines → select generator locations → add candidates`

This deck summarizes the workflow in
[`jz_test_flowcancelling_lossless_cats.jl`](../../jz_test_flowcancelling_lossless_cats.jl).

---

## Candidate lines 1/2 — Screen by dispatch violations

**1. Solve a PTDF economic dispatch**

- Use line-flow slack variables to expose thermal-limit violations.
- For this run, screen branches touching buses **≥ 230 kV**.
- Apply radial network reduction; reduced branch names are mapped back to system arcs.

**2. Rank and filter**

- Combine upper- and lower-bound flow slacks.
- Sort by descending absolute slack: largest overloads first.
- Skip radial arcs and duplicate arcs; select up to **500** eligible arcs.

**Output:** selected arcs and their endpoint bus-number pairs.

<small>Source: [`CANDIDATE_SELECTION.md`](../../Systems/CATS/CANDIDATE_SELECTION.md)</small>

---

## Candidate lines 2/2 — Fill slots and derate

This run sets `violation_only = false`. If violations do not fill the requested
candidate count:

1. Rank non-violated lines by maximum loading ratio:

   `maximum absolute flow / total line rating`

2. For a selected non-violated line, lower its total rating to:

   **maximum absolute dispatch flow − 5 MW**, rounded to the nearest MW,
   with a **1 MW minimum**.

3. For parallel circuits, distribute the target rating proportionally across
   the original lines.

**Why:** create a small overload on heavily loaded lines so they can be tested as
upgrade candidates. This is a rating reduction—not an upgrade—and it changes
the system in place.

<small>Source: [`CANDIDATE_SELECTION.md`](../../Systems/CATS/CANDIDATE_SELECTION.md)</small>

---

## Candidate generator selection — PTDF-guided locations

**Goal:** select **5 distinct generator buses** associated with candidate arcs.

- Randomly allocate the requested buses across selected arcs.
- For each arc, rank buses by the absolute PTDF sensitivity of that arc.
- Skip the two largest entries (assumed to be the arc endpoints).
- Keep distinct **PV buses** with at least one thermal or renewable generator.
- Randomly choose one available `ThermalStandard` or `RenewableDispatch`
  generator at each selected bus.

**Result:** generator components to duplicate; selection can vary across runs
unless the random seed is controlled. The requested bus count must be feasible.

<small>Source: [`CANDIDATE_SELECTION.md`](../../Systems/CATS/CANDIDATE_SELECTION.md)</small>

---

## Add candidate lines 1/2 — Build a new circuit

For each selected arc, `add_candidate_lines_without_parallel!` finds its
existing lines and creates a candidate line on the endpoint-to-endpoint arc.

For **N** existing circuits (using the first as the reference):

| Candidate property | Value |
| --- | --- |
| Resistance, reactance | Reference value divided by **N** |
| Shunt susceptance | Reference value multiplied by **N** |
| Rating | Reference rating multiplied by **N** |
| Name | Endpoint bus names plus `_candidate` |

This represents a new circuit sized to the aggregate rating of the existing
parallel circuits. Candidate cost fields are looked up using the reference
line's name in `CATS_line_costs_and_lengths.csv`. The helper records candidate
metadata and sets `project_cost` to the amortized hourly cost times the requested
number of periods (**1** in this script).

<small>Source: `add_candidate_lines_without_parallel!` in [`build_cats.jl`](../../Systems/CATS/build_cats.jl)</small>

---

## Add candidate lines 2/2 — Preserve the existing path

The helper also **rewires the existing circuit representation**:

1. Add a new intermediate **PQ bus** on the selected connection.
2. Replace each existing line on the arc with two series segments:
   `from bus → intermediate bus → to bus`.
3. Remove the original line components; add the two replacement segments.

Each segment carries half the equivalent series impedance, while the two
segments together preserve the existing path's impedance. The candidate remains
on the original endpoint-to-endpoint arc, avoiding a direct parallel `Line`
component in the system representation.

**Important:** line creation mutates the supplied system. If the arc has no
existing line, the helper reports it and skips candidate creation.

<small>Source: `add_candidate_lines_without_parallel!` in [`build_cats.jl`](../../Systems/CATS/build_cats.jl)</small>

---

## Add candidate generators — Duplicate selected units

`add_candidate_generators_to_network!` creates an available generator at the
same bus, named `<original>_candidate`.

- **ThermalStandard:** copies status, rating, base power, active output, maximum
  active-power limit, and operation cost; sets candidate limits to
  `[0, original maximum]`.
- **RenewableDispatch:** copies rating, power factor, maximum active power,
  base power, and operation cost.
- Copies the `"max_active_power"` single time series when the original has one.
- Sets candidate metadata and `project_cost = 5000.0`.

The helper supports these two generator types and mutates the system in place.
The model builder in this workflow gates **thermal** candidates with investment
decisions; duplicated renewable units are not gated by a renewable investment
binary in that builder.

<small>Source: `add_candidate_generators_to_network!` in [`build_cats.jl`](../../Systems/CATS/build_cats.jl), [`CATS_MODEL.md`](./CATS_MODEL.md)</small>

---

## CATS preparation 1/2 — Network and time basis

- Load the repository's **reduced CATS** system from
  `Systems/CATS/CATS_saved_reduced_sys.json`.
- `build_cats_system` sets a 1-hour series horizon/interval and adds two
  synthetic, lossless internal HVDC links, each with ±1000 MW limits.
- The script then sets `Hour(2)` horizon and interval: a short, single-period
  dispatch study rather than a full chronological planning horizon.
- Candidate-line costs are read from the external
  `CATS_line_costs_and_lengths.csv` under `WORKFLOW_DIR`.

The selected CATS artifact, added HVDC links, and external line-cost table are
part of the study setup; results depend on these inputs.

<small>Source: [`CATS_LOSSLESS_SCRIPT.md`](./CATS_LOSSLESS_SCRIPT.md), [`build_cats.jl`](../../Systems/CATS/build_cats.jl)</small>

---

## CATS preparation 2/2 — Operating scenario

**Renewable costs**

- `set_cats_renewable_costs!(sys, 1.0)` sets each renewable's linear variable
  cost to `0.01 × generator index`.
- Small positive costs preserve an incentive for the synthetic HVDC links to
  carry power in the intended circular-flow scenario.

**Load and candidate-screening assumptions**

- `scale_cats_loads!(sys, 2.5)` multiplies each load's active power and maximum
  active power by **2.5**.
- Screen up to **500** lines and select **5** generator buses.
- Use a **230 kV** screening threshold, radial reduction, and
  `violation_only = false` (allow high-loading non-violated lines to fill slots).

The load helper scales the load component values directly; it does not separately
rewrite load time-series data.

<small>Source: [`CATS_LOSSLESS_SCRIPT.md`](./CATS_LOSSLESS_SCRIPT.md), [`CANDIDATE_SELECTION.md`](../../Systems/CATS/CANDIDATE_SELECTION.md)</small>
