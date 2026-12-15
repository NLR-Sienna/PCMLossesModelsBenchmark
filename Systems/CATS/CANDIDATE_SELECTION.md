# CATS candidate line and generator selection

`find_candidate_lines_and_gens` in `build_cats.jl` selects transmission arcs to
upgrade and existing generators to duplicate. It returns:

1. `upgraded_arcs`: the selected `Arc` objects;
2. `upgraded_arcs_buses`: each selected arc's `(from_bus_number, to_bus_number)`
   pair, in the same order; and
3. `gens_to_duplicate`: selected, available thermal or renewable generators.

The function first solves an economic-dispatch problem with a PTDF network model
and line-flow slack variables. It uses that dispatch to identify candidate lines,
then uses PTDF sensitivities to identify generator locations associated with
those lines.

## Function arguments

```julia
find_candidate_lines_and_gens(
    system,
    num_lines_to_extract,
    num_buses_to_extract,
    voltage_limit = 0.0,
    reduce_radial_branches = false,
    violation_only = true,
)
```

| Argument | Meaning |
| --- | --- |
| `system` | The CATS `PSY.System`. The function solves against it and, when non-violated lines are selected, changes their ratings in place (see [Derating non-violated lines](#derating-non-violated-lines)). |
| `num_lines_to_extract` | Maximum number of non-radial candidate arcs to return. The function can return fewer if there are not enough eligible lines. |
| `num_buses_to_extract` | Number of distinct generator buses to find for generator duplication. |
| `voltage_limit` | `0.0` disables voltage filtering. Otherwise, only branches with at least one endpoint whose base voltage is greater than or equal to this value (in kV) receive line-flow constraints in the dispatch used for selection. |
| `reduce_radial_branches` | If true, the PTDF model and branch-name mapping use `RadialReduction`. Radial arcs are excluded from the returned candidate set either way. |
| `violation_only` | If true (the default), only lines with nonzero flow-limit slack are considered. If false, lines without slack violations can fill remaining candidate slots, ranked by loading. |

## Candidate line selection

### 1. Solve a slack-enabled dispatch

The function constructs a PTDF network model, applies the configured CATS device
models, and adds line flow-limit constraints with slacks. If `reduce_radial_branches`
is enabled, it builds the PTDF matrix with radial reduction. The optional
`voltage_limit` filters which branches receive those line constraints.

### 2. Rank flow-limit violations

After solving, the function reads the upper- and lower-bound line-flow slack
variables. Any line with a nonzero slack is treated as violated. The two sets of
slacks are combined and sorted by descending absolute slack magnitude, so the
largest limit violations are considered first.

When radial reduction is enabled, reduced branch names are mapped back to original
system branches. If a reduced branch represents multiple original branches, the
mapping helper selects the original branch with the highest rating and voltage
when resolving the arc.

### 3. Exclude radial arcs and limit the selection

Each ranked line is mapped to its arc. Radial arcs are skipped, and an arc is only
added once. Selection stops after `num_lines_to_extract` eligible arcs have been
found or the candidate list is exhausted.

With the default `violation_only = true`, the candidate list contains only
violated lines; it may therefore produce fewer candidates than requested. With
`violation_only = false`, the function appends non-violated lines, ranked by
descending maximum loading ratio:

```text
loading ratio = maximum absolute flow over the dispatch / total line rating
```

This prioritizes heavily loaded lines even when their flow limits were not
violated.

### Derating non-violated lines

In `violation_only = false` mode, if a non-violated line is selected to fill a
candidate slot, the function lowers its rating so the line becomes slightly
overloaded relative to the maximum power flow observed in the dispatch. In
words, the target total rating is the line's maximum absolute power flow minus
5 MW, rounded to the nearest MW, but it is never set below 1 MW. Equivalently:

```text
max(round(maximum absolute flow in MW - 5 MW), 1 MW)
```

For parallel branches representing the same reduced line, this target is divided
proportionally across the original branches: each original rating is multiplied
by `target total rating / old total rating`. The change is made directly to
`system`; it is not restored when the function returns. Violated lines are not
derated by this logic.

This derating is a deliberate way to make high-loading, previously non-violated
lines act as candidate upgrade locations in workflows that select more lines
than the dispatch identified as overloaded. It does not describe a physical
rating upgrade; it tightens the existing rating to create an overload for the
subsequent modeling workflow.

## Candidate generator selection

Generator selection uses a PTDF matrix for the system. The requested number of
buses is randomly distributed among the selected arcs. For each arc assigned at
least one bus:

1. The function finds the PTDF row for that arc's endpoint-bus pair.
2. It sorts buses by descending absolute PTDF value for that row and skips the
   first two entries, which are assumed to be the arc's endpoints.
3. It takes distinct buses in that order that are `PV` buses and have at least
   one connected `ThermalStandard` or `RenewableDispatch` generator.

Although an adjacent source comment refers to PQ buses, the implementation
checks for `ACBusTypes.PV`.

After the buses are selected, one available (`get_available == true`) thermal
or renewable generator is chosen at random from each bus. The returned objects
are the existing generators to duplicate; this function does not add generators
to the system.

The bus allocation and generator picks use Julia's random-number generator, so
results can differ between runs unless the random seed is controlled. The bus
selection also requires enough eligible, distinct PV generator buses to satisfy
`num_buses_to_extract`; otherwise the function errors instead of returning the
requested count.

## Example

```julia
candidate_arcs, candidate_arc_buses, generators_to_duplicate =
    find_candidate_lines_and_gens(
        system,
        500,     # maximum candidate arcs
        5,       # generator buses to select
        230.0,   # include line constraints touching buses >= 230 kV
        true,    # reduce radial branches in the PTDF model
        false,   # allow non-violated, high-loading lines to fill slots
    )
```

This example enables the non-violated-line loading fallback and its derating
side effect. Subsequent helpers such as `add_candidate_lines_without_parallel!`
and `add_candidate_generators_to_network!` consume the returned arcs and
generators to construct candidate devices.
