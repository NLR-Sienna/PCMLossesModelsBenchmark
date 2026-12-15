---
marp: true
title: CATS Candidate-Line Scenario Comparison
paginate: true
---

# CATS Candidate-Line Scenarios

### Comparing 100, 500, and 1,000 candidate-line runs

Three runs of the CATS flow-cancelling investment workflow:

| Scenario | Candidate lines requested | Result log |
| --- | ---: | --- |
| Small | 100 | [`19256405-submit_script_100.sh.out`](../../logs/19256405-submit_script_100.sh.out) |
| Medium | 500 | [`19256352-submit_script.sh.out`](../../logs/19256352-submit_script.sh.out) |
| Large | 1,000 | [`19256363-submit_script_1000.sh.out`](../../logs/19256363-submit_script_1000.sh.out) |

**Question:** how does increasing the candidate-line set affect the solution,
model size, and solve effort?

---

## Experimental setup

The three logs report the same headline study settings:

- Load scaling: **2.5×**
- Candidate-screening voltage threshold: **230 kV**
- Model voltage threshold: **230 kV**
- Candidate generators requested: **5**
- Radial reduction: **enabled**
- `violation_only`: **false** — fill remaining candidate slots with
  high-loading lines and derate them
- Line-flow slacks: **enabled**, with a penalty coefficient of `1.0e5`
- Gurobi target MIP gap: **0.1%**; time limit: **25,000 s**

The candidate-line count is the scenario variable. The network grows with the
candidate set because candidate-line construction adds intermediate buses and
replaces existing line components on selected arcs.

---

## Headline results

| Requested candidates | Built in incumbent | Share built | Objective (model units) | Build time | Solve time | Final MIP gap |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 82 | 82.0% | 65.654 million | 18.45 s | 103.95 s | **0.0941%** |
| 500 | 251 | 50.2% | 63.054 million | 24.69 s | 25,022.33 s | **1.0522%** |
| 1,000 | 984 | 98.4% | 66.610 million | 43.59 s | 25,036.75 s | **2.6343%** |

**Optimization status matters:** the 100-line run reached the requested gap
tolerance. The 500- and 1,000-line runs stopped at the time limit with incumbent
solutions; their best-known solutions are not proven optimal.

---

## Solver effort grows sharply

| Requested candidates | Buses / lines reported | Existing line thermal-limit constraints | Explored branch-and-bound nodes |
| ---: | ---: | ---: | ---: |
| 100 | 8,970 / 10,234 | 4,560 | 3,157 |
| 500 | 9,370 / 10,582 | 6,160 | 19,076 |
| 1,000 | 9,870 / 11,037 | 8,160 | 6,857 |

- Build time rises from **18.45 s** to **43.59 s** across the range.
- Solve time rises from about **104 s** to the **25,000 s** cap.
- Both larger cases used essentially the full time budget; they did not reach
  the requested 0.1% gap.

The node count is not monotonic: it depends on the solver's search behavior and
does not by itself measure which model was hardest. The time-to-limit and final
gap show the more relevant difference in these runs.

---

## Investment decisions differ across runs

**Number of built lines from the incumbent**

```text
100 candidates     82 / 100       82.0%
500 candidates    251 / 500       50.2%
1,000 candidates  984 / 1,000     98.4%
```

- The model does **not** build every candidate automatically; it chooses based
  on the modeled objective, network constraints, and investment costs.
- The 500-line incumbent builds about half of its candidates.
- The 1,000-line incumbent builds nearly all candidates, but that run ended
  with a **2.6343% gap** at the time limit.
- A time-limited incumbent is a feasible solution found so far, not a guarantee
  of the final investment pattern or objective.

---

## Objective values: compare with care

The reported objectives are:

| 100 lines | 500 lines | 1,000 lines |
| ---: | ---: | ---: |
| 65.654 million | 63.054 million | 66.610 million |

These values are the best incumbents recorded in the logs. They do **not** form
a monotonic trend with candidate count:

- 500 lines has the lowest incumbent objective, but a 1.0522% gap at the time
  limit.
- 1,000 lines has the highest incumbent objective and a 2.6343% gap.
- Only the 100-line run meets the requested 0.1% tolerance.

Do not conclude that the 500-line design is intrinsically best from this table.
The larger runs are not solved to the same optimality tolerance, and each run
uses its own candidate set and unseeded random generator selection.

---

## What the comparison suggests

1. **100 candidates:** the smallest model solved quickly and reached the target
   MIP gap. It is the strongest completed optimization result in this set.
2. **500 candidates:** build time remained modest, but solving consumed nearly
   seven hours and stopped at a 1.0522% gap.
3. **1,000 candidates:** this run had the largest network and candidate set;
   it also used nearly seven hours and ended with the widest gap, 2.6343%.
4. More candidate options do not necessarily mean more proven value: solver
   time and optimality gap must be considered along with the incumbent
   investment plan.

The 500- and 1,000-line cases need either more solve time, a looser accepted
gap, or additional model/solver tuning before comparing their objectives as
near-optimal outcomes.

---

## Caveats and next comparison steps

- The generator-bus allocation and available generator selection use random
  choices; the script does not set a seed. Candidate generator locations can
  differ across runs.
- The candidate-line count changes the modeled network as well as the number
  of investment binaries. Treat the objective values as outcomes of three
  distinct instances, not a controlled single-variable sensitivity unless the
  candidate sets and all other random choices are held fixed.
- All three logs use a nominal `MIPGap = 0.001` target, but only the 100-line
  run reaches it.
- Candidate lines selected from non-violated lines are derated to approximately
  maximum base-case flow minus 5 MW, and that rating adjustment changes the
  system used by each run.

For a stricter scaling study, fix and record the random seed, reuse nested
candidate sets, and compare runs at a common optimality gap (or report the
incumbent and bound separately).

---

## Source logs

- [100 candidate lines — `19256405-submit_script_100.sh.out`](../../logs/19256405-submit_script_100.sh.out)
- [500 candidate lines — `19256352-submit_script.sh.out`](../../logs/19256352-submit_script.sh.out)
- [1,000 candidate lines — `19256363-submit_script_1000.sh.out`](../../logs/19256363-submit_script_1000.sh.out)

Related workflow documentation:

- [CATS candidate selection and system preparation slides](./CATS_CANDIDATE_WORKFLOW_SLIDES.md)
- [CATS lossless script walkthrough](./CATS_LOSSLESS_SCRIPT.md)
- [CATS flow-cancelling model builder](./CATS_MODEL.md)
