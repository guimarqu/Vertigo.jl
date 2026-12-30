```@meta
CurrentModule = Vertigo
```

# Primal heuristics

A node of the [search tree](@ref "Branch-cut-and-price") can only be closed
by its bound once an integer solution, the incumbent, is known. The sooner a
good one is found, the fewer nodes are explored. Vertigo has four sources of
integer solutions: a solution you know before the search, your own
heuristic called at each node, a heuristic that solves the master with
integer columns, and the master LP solutions that happen to be integral.

With the notation of the [home page](@ref "The problem it solves"): each
source proposes a value, and ``z_{IP}`` keeps the best.

```@setup heuristics
using JuMP, HiGHS, Vertigo
include(joinpath(@__DIR__, "..", "VertigoDoc.jl"))
include(joinpath(@__DIR__, "..", "views.jl"))
```

## Overview

```@example heuristics
flowchart([ # hide
    node("init", "Known solution: first incumbent", 300, 30; kind = "start", href = "#Known-solution"), # hide
    node("ev", "Evaluate a node", 300, 115; href = "#Integral-master-solutions"), # hide
    node("op", "Node stays open?", 300, 205; kind = "decision", width = 140), # hide
    node("cb", "Your heuristic", 300, 295; href = "#Your-heuristic"), # hide
    node("rm", "Restricted master IP heuristic", 300, 380; href = "#Restricted-master-IP-heuristic"), # hide
    node("br", "Branch", 300, 460; kind = "end"), # hide
], [ # hide
    edge("init", "ev"), edge("ev", "op"), edge("op", "cb", "yes"), edge("cb", "rm"), edge("rm", "br"), # hide
    edge("op", "ev", "no: next node"; back = true, bend = -260), # hide
    edge("br", "ev", "next node"; back = true, bend = 230), # hide
], height = 530) # hide
```

Every solution found is kept if it improves ``z_{IP}`` by more than the
tolerance `tol`.

## Known solution

`initial_solution` in [`BranchCutPriceConfig`](@ref) gives a solution known
before the search: a dictionary from your variables to their values,
missing variables at 0. It becomes the first incumbent, so the search can
prune nodes from the start. Vertigo computes its cost itself, and throws an
`ArgumentError` if it violates a constraint of the master or of a
subproblem. With [identical](../generated/03_identical_machines.md) blocks,
give a vector of dictionaries, one per copy used (for instance one per
machine copy); they add up to the solution.

On the [Quickstart](@ref) model, a solution of cost 69, and a time limit of
zero so that the search stops before doing anything:

```@example heuristics
data = VertigoDoc.small_gap()
model = VertigoDoc.gap_model(data)
decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    assign[_] => master()
    knapsack[k] => subproblem(k)
end
x = model[:x]
known = Dict(x[1, t] => 1.0 for t in (1, 2, 3, 6))
merge!(known, Dict(x[2, t] => 1.0 for t in (4, 5, 7)))
config = BranchCutPriceConfig(initial_solution = known, time_limit = 0.0)
set_optimizer(model, Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config))
optimize!(model)
@assert objective_value(model) ≈ 69 # hide
solution_summary(model)
```

!!! details "The model (`VertigoDoc.gap_model`)"
    ```@example
    using Markdown; Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "..", "models", "gap_model.jl"), String))) # hide
    ```

A solution that assigns task 1 twice is refused:

```@example heuristics
model = VertigoDoc.gap_model(data)
decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    assign[_] => master()
    knapsack[k] => subproblem(k)
end
x = model[:x]
wrong = Dict(x[1, t] => 1.0 for t in (1, 2, 3, 6))
merge!(wrong, Dict(x[2, t] => 1.0 for t in (1, 4, 5, 7)))
config = BranchCutPriceConfig(initial_solution = wrong)
message = try
    set_optimizer(model, Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config))
    optimize!(model)
catch err
    sprint(showerror, err)
end
@assert occursin("assign", message) # hide
message
```

## Integral master solutions

When the master LP solution of a column generation iteration is integral,
it is an integer solution, and it is proposed as incumbent at once. Nothing
to set.

## Your heuristic

`primal_heuristic` is a function, or any callable object, called at each node
that stays open, just before branching. It receives two arguments, like a cut
separator: the master LP solution, as a dictionary from your variables to their
values, and the [node](@ref Vertigo.NodeInfo), with its depth, its number and its
branching constraints. To run it at the root only, return `nothing` when
`node.depth > 0`.

It returns a solution in the same form as `initial_solution`, or `nothing`. The solution is checked and costed like a
known one. A typical heuristic rounds the master solution, or fixes the
nearly integral variables and solves the rest. The tutorial
[Starting from known solutions](../generated/07_external_solutions.md)
writes one.

## Restricted master IP heuristic

On by default (`rmp_heuristic`). After your heuristic, the master is solved as
an integer program over the columns generated so far, with the solver of the
master. Why it works: the columns already hold good machine loads, and
picking a combination of them is a small set-partitioning problem. It
finds no solution when the right columns have not been generated, and its
cost grows with the number of columns.

Two neighbouring nodes have almost the same columns, so it does not run at every
node: it runs at the root, then at the first open node at least `rmp_frequency`
nodes later (10 by default). It also waits at least `rmp_min_interval` seconds
between two runs (5 by default), so that it does not take most of the time when
the nodes are fast. Set the first one to 1 and the second one to 0 to run it at
every open node.

It also runs, whatever these two settings, at a node that cannot be branched:
the original variables are integer there but the columns are not, so only a better
solution can close the node.

The time limit of a run is `rmp_time_ratio` times the time the search has spent
since the previous run, or since its start for the first run. The default, 0.15,
allows 15 seconds after 100 seconds of search, so the heuristic follows the cost
of the nodes. This limit is at least `rmp_min_time_limit` seconds, 1 by default, as
a share of a few milliseconds would find nothing, and at most `rmp_time_limit` seconds, 60 by default.

`rmp_time_ratio = Inf` always allows `rmp_time_limit` seconds.

Limits in seconds make two identical runs differ: the heuristic can find another
incumbent, and the search then explores another tree. To compare settings, use
`rmp_node_limit`, a number of branch-and-bound nodes per run. It replaces every
limit in seconds above, `rmp_min_interval` included, and only the `time_limit` of
the search still depends on the clock.

The artificial variables are
fixed to 0 during the run, so every solution found is made of columns.

## Settings

| Setting | Step |
|:---|:---|
| `initial_solution` | [Known solution](@ref) |
| `primal_heuristic` | [Your heuristic](@ref) |
| `rmp_heuristic`, `rmp_frequency`, `rmp_min_interval`, `rmp_time_ratio`, `rmp_min_time_limit`, `rmp_time_limit`, `rmp_node_limit` | [Restricted master IP heuristic](@ref) |
| `tol` | improvement needed to replace the incumbent |

All in [`BranchCutPriceConfig`](@ref); see [Options](@ref).

## Limits

- The heuristics run only in branch-and-price, not in a column generation
  run.

!!! warning "Not with a pricer set by `set_pricer!`"
    When a subproblem is priced by your function or by `KnapsackPricer`, a
    known solution, or one returned by your heuristic, makes the search throw
    a `MethodError`: the check of the solution reads the subproblem model,
    which the pricer replaced
    ([issue #182](https://github.com/guimarqu/Vertigo.jl/issues/182)).
    Use one or the other.

- The incumbent gives its value, not the values of your variables.
