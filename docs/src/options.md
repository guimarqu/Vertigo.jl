```@meta
CurrentModule = Vertigo
```

# Options

Every setting a user can change lives in one of two objects, both built with
keyword arguments; a setting you do not pass keeps its default. A column
generation run takes a [`ColGenConfig`](@ref); a branch-cut-and-price run
takes a [`BranchCutPriceConfig`](@ref), which holds a `ColGenConfig` for
the column generation of every node in its `colgen` field. There are no
presets.

On the two-machine instance of the [Quickstart](@ref):

```@example options
using JuMP, HiGHS, Vertigo
include(joinpath(@__DIR__, "VertigoDoc.jl")) # hide
function decompose()
    model = VertigoDoc.gap_model(VertigoDoc.small_gap())
    decomposition, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        assign[_] => master()
        knapsack[k] => subproblem(k)
    end
    return model, decomposition
end

colgen = ColGenConfig(smoothing_alpha = 0.5, silent = true)
model, decomposition = decompose()
set_optimizer(model, Vertigo.Optimizer(decomposition, HiGHS.Optimizer, colgen))
optimize!(model)
bound = objective_bound(model)

config = BranchCutPriceConfig(colgen = colgen, node_limit = 100, log_level = 0)
model, decomposition = decompose()
set_optimizer(model, Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config))
optimize!(model)
@assert objective_value(model) ≈ 63 # hide
(bound, objective_value(model))
```

Each run gets its own model and decomposition.

!!! details "The model (`VertigoDoc.gap_model`)"
    ```@example
    using Markdown; Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "models", "gap_model.jl"), String))) # hide
    ```

[`Vertigo.Optimizer`](@ref) takes either configuration, and solves through the
JuMP model: by column generation alone with a `ColGenConfig`, by
branch-cut-and-price with a `BranchCutPriceConfig`.

## Column generation settings

| Settings | Algorithm step they control |
|:---|:---|
| `max_cg_iterations`, `time_limit` | stop conditions of the [phases](algorithms/column_generation.md#Phase-0) |
| `smoothing_alpha`, `max_misprice_iterations` | [Dual smoothing](@ref) |
| `subgradient_iterations` | [Subgradient warm start](@ref) |
| `integer_objective` | [Integer objective](@ref) |
| `silent` | [the iteration log](algorithms/column_generation.md#The-log) |

```@docs
ColGenConfig
```

## Branch-cut-and-price settings

| Settings | Algorithm step they control |
|:---|:---|
| `colgen`, `cg_log_level` | [the column generation of each node](algorithms/branch_cut_price.md#Evaluate-the-node) |
| `strategy`, `node_limit`, `time_limit` | [Select a node](@ref) |
| `max_relaxed_branching_rows` | [Evaluate the node](@ref) |
| `tol` | [Close or keep the node](@ref) |
| `separator`, `cut_families`, `max_cut_rounds`, `min_cuts`, `min_gap_improvement` | [Cut separation](@ref) |
| `branching_strategy` | [Branching](@ref) |
| `initial_solution`, `primal_heuristic`, `rmp_heuristic`, `rmp_frequency`, `rmp_min_interval`, `rmp_time_ratio`, `rmp_min_time_limit`, `rmp_time_limit`, `rmp_node_limit` | [Primal heuristics](@ref) |
| `log_level`, `dot_file` | [The search log](@ref), [the tree file](algorithms/branch_cut_price.md#Example:-the-search-tree) |

The two time limits combine: the one of `colgen` bounds each column
generation run (each node, each cut round), the one of the search bounds the
whole search, and a column generation run stops at whichever comes first.

```@docs
BranchCutPriceConfig
```

A cut family gives a separator its settings. A separator and a primal heuristic
receive the node; a separator returns cuts:

```@docs
CutFamily
NodeInfo
SeparatedCut
NonRobustCut
```

A [ready-made separator](@ref "Ready-made separators") for vehicle routing:

```@docs
CVRPSEPSeparator
Vertigo.CVRPSEPInequality
```

## The output of a search

JuMP reads the solution, the bound and the status. The rest, such as the
[statistics of the cut families](@ref "Statistics of the families"), is in the `output`
field of the [`Vertigo.Optimizer`](@ref) that solved the model:

```@docs
BPOutput
BPStatus
CutStatistics
```
