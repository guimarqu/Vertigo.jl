```@meta
CurrentModule = Vertigo
```

# Branch-cut-and-price

Column generation gives the bound of the master LP; its solution is usually
fractional. Branch-cut-and-price turns that bound into a proven integer
optimum: it splits the problem into nodes, runs column generation (and cut
rounds) at each, and closes a node when its bound cannot beat the best
integer solution found. It is what [`Vertigo.Optimizer`](@ref) runs with a
[`BranchCutPriceConfig`](@ref).

With the notation of the [home page](@ref "The problem it solves"): each
node has its own ``z_{DB}``, the search keeps the incumbent ``z_{IP}``, and
it is over when every open node's bound reaches ``z_{IP}``.

```@setup bcp
using JuMP, HiGHS, Vertigo
include(joinpath(@__DIR__, "..", "VertigoDoc.jl"))
include(joinpath(@__DIR__, "..", "views.jl"))
```

## Overview

```@example bcp
flowchart([ # hide
    node("root", "Root node", 300, 30; kind = "start", href = "#Select-a-node"), # hide
    node("sel", "Select a node", 300, 110; href = "#Select-a-node"), # hide
    node("ev", "Evaluate: columns and cuts", 300, 190; href = "#Evaluate-the-node"), # hide
    node("pr", "Close the node?", 300, 280; kind = "decision", width = 150, href = "#Close-or-keep-the-node"), # hide
    node("he", "Primal heuristics", 300, 370; href = "#Primal-heuristics-at-the-node"), # hide
    node("br", "Branch: two children", 300, 450; href = "#Branch"), # hide
    node("end", "Result and status", 640, 110; kind = "end", href = "#Result-and-status"), # hide
], [ # hide
    edge("root", "sel"), edge("sel", "ev"), edge("ev", "pr"), # hide
    edge("pr", "he", "no"), edge("he", "br"), # hide
    edge("pr", "sel", "yes"; back = true, bend = -200), # hide
    edge("br", "sel", "open nodes left"; back = true, bend = -420), # hide
    edge("sel", "end", "no open node, or a limit"), # hide
], height = 520) # hide
```

## Select a node

The search keeps the open nodes and picks the next one with a **search
strategy**, the `strategy` setting of [`BranchCutPriceConfig`](@ref).
Best bound first, the default, raises the global bound fastest; depth first
keeps few nodes open, but can stay for a long time in a part of the tree that
holds no good solution. The strategies are not exported, so they are written
with their module:

| Strategy | Picks |
|:---|:---|
| `Vertigo.TreeSearch.DepthFirstStrategy()` | the first child of the last branched node |
| `Vertigo.TreeSearch.BreadthFirstStrategy()` | the oldest open node |
| `Vertigo.TreeSearch.DualBoundBestFirstStrategy()` | the open node with the best bound (default) |
| `Vertigo.TreeSearch.BeamSearchStrategy(inner, width)` | the best `width` children per level, by a best-first `inner` strategy |
| `Vertigo.TreeSearch.LimitedDiscrepancyStrategy(inner, max)` | nodes reached with at most `max` departures from the preferred child |

**Stops the search** when no node is open, or when `node_limit` nodes have
been evaluated, or at `time_limit`.

## Evaluate the node

A node is the master with the branching constraints of its ancestors. Up to
`max_relaxed_branching_rows` branching constraints of other nodes stay in the
master too, without their bound, so that going back to them is cheap. The
evaluation of a node runs [column generation](@ref "Column generation"), starting
from all the columns of the previous nodes, then, if a separator is set,
alternates cut rounds and column generation until the cuts stop helping:

```@example bcp
flowchart([ # hide
    node("cg", "Column generation", 300, 30; href = "#Evaluate-the-node"), # hide
    node("sep", "Separate cuts on the master solution", 300, 115; href = "#Evaluate-the-node"), # hide
    node("t", "Keep going?", 300, 205; kind = "decision", width = 140, href = "#Evaluate-the-node"), # hide
    node("out", "Node bound z_DB", 300, 290; kind = "end"), # hide
], [ # hide
    edge("cg", "sep"), edge("sep", "t"), edge("t", "out", "otherwise"), # hide
    edge("t", "cg", "one more round"; back = true, bend = -260), # hide
], height = 350) # hide
```

The separators can be split into levels, from the quick ones to the expensive
ones: a round that hardly helps moves to the next level, and the loop stops after
the last one, or after `max_cut_rounds` rounds. The levels and how to
write a separator are on [Cut separation](@ref).

**Hands on**: the column generation result of the last round: its status,
bound and master solution. The node's bound is never weaker than its
parent's.

## Close or keep the node

A node is closed, and no child is created, when:

- its master is infeasible, or a subproblem is, or its column generation
  stopped because the bound reached the incumbent
- its bound reaches the incumbent: ``z_{DB} \ge z_{IP} - 10^{-6}
  \max(1, |z_{IP}|)`` in minimisation, with the tolerance `tol`; with an
  [integer objective](@ref "Integer objective"), the bound is rounded first
  and the tolerance is absolute
- column generation met an integer solution that improves the incumbent and
  closes the gap of the node

When the `time_limit` of the search is reached during column generation, the
node stays open, with its bound, and the search stops. The limits of one column
generation run, set in [`ColGenConfig`](@ref), do not close a node either: see
[When nothing can be branched on](@ref).

## Primal heuristics at the node

A node that stays open is a chance to find integer solutions before
branching: your `primal_heuristic` function, if any, then the restricted
master heuristic, which solves the master with integer columns. See
[Primal heuristics](@ref).

## Branch

The node is split on an original variable whose value, recovered from the
columns, is fractional: one child gets ``x \le \lfloor \bar x \rfloor``, the
other ``x \ge \lceil \bar x \rceil``. The constraint is written on the
original variable, so the pricing problems are unchanged and new columns
stay compatible with it. The choice of the variable is on
[Branching](@ref).

## Result and status

Read the result from the JuMP model: `termination_status`, `objective_value`
and `value` for the incumbent, `objective_bound` for the best dual bound,
`node_count` for the number of nodes evaluated.

| `termination_status` | Meaning |
|:---|:---|
| `OPTIMAL` | the incumbent's value matches the best dual bound |
| `INFEASIBLE` | the tree is explored, and no integer solution exists |
| `NODE_LIMIT` | `node_limit` nodes evaluated first |
| `TIME_LIMIT` | `time_limit` reached first |
| `OTHER_LIMIT` | `raw_status` is `BRANCHING_INCOMPLETE`: nodes were left that could not be branched on (their columns are fractional although the original variables are integral) |
| `OTHER_LIMIT` | `raw_status` is `WEAK_DUAL_BOUND`: nodes were left that nothing more can be done for, but that their dual bound does not close; check the bound that your pricing function returns |
| `OTHER_LIMIT` | `raw_status` is `SEARCH_INCOMPLETE`: a beam search dropped nodes that could hold a better solution |

The `output` field of the `Vertigo.Optimizer` holds the rest, in a
[`Vertigo.BPOutput`](@ref): the master LP value at the root after the cut rounds, and the
[statistics of the cut families](@ref "Statistics of the families"). Without JuMP,
`run_branch_and_price` returns the same object. Its status values are not exported: write
`Vertigo.OPTIMAL`.

## Example: the search tree

The `dot_file` setting writes the tree in Graphviz format. Below, the tree
of GAP instance a10100 (10 machines, 100 tasks) without the restricted
master heuristic, drawn from the file this build wrote. The shapes and
colours are those of the file; hover a node to see the branching decisions
that lead to it. The number of nodes changes from one run to the next.

```@example bcp
data = VertigoDoc.a10100()
model = VertigoDoc.gap_model(data)
decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    assign[_] => master()
    knapsack[k] => subproblem(k)
end
tree_file = tempname() * ".dot"
config = BranchCutPriceConfig(rmp_heuristic = false, dot_file = tree_file)
set_optimizer(model, Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config))
optimize!(model)
@assert termination_status(model) == MOI.OPTIMAL # hide
@assert objective_value(model) ≈ 1360 # hide
solution_summary(model)
```

```@example bcp
view("tree", dot_tree(tree_file); root = "../..", height = 460) # hide
```

!!! details "The model (`VertigoDoc.gap_model`)"
    ```@example
    using Markdown; Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "..", "models", "gap_model.jl"), String))) # hide
    ```

## Solving through JuMP

```@docs
Optimizer
```

## The search log

`log_level = 1` prints one line per node: its number, depth, status, the
best dual bound, the incumbent, the gap, the cuts and the time.
`log_level = 2` adds the branching decisions. `cg_log_level` prints the
column generation log of every node, see
[the column generation log](column_generation.md#The-log).

## Settings

All in [`BranchCutPriceConfig`](@ref); see [Options](@ref).

| Setting | Step |
|:---|:---|
| `strategy`, `node_limit`, `time_limit` | [Select a node](@ref) |
| `colgen`, `max_relaxed_branching_rows`, `separator`, `cut_families`, `max_cut_rounds`, `min_cuts`, `min_gap_improvement` | [Evaluate the node](@ref) |
| `tol` | [Close or keep the node](@ref) |
| `primal_heuristic`, `rmp_heuristic`, `rmp_frequency`, `rmp_min_interval`, `rmp_time_ratio`, `rmp_min_time_limit`, `rmp_time_limit`, `rmp_node_limit`, `initial_solution` | [Primal heuristics at the node](@ref) |
| `branching_strategy` | [Branch](@ref) |
| `log_level`, `cg_log_level`, `dot_file` | [The search log](@ref) and [the tree file](@ref "Example: the search tree") |

## Limits

- The node count, and the tree, change between runs of the same model: the
  order in which equal-looking columns and variables are met is not fixed.
- Build a new decomposition and a new optimizer for each run.
