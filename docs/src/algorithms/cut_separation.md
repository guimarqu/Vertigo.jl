```@meta
CurrentModule = Vertigo
```

# Cut separation

The master LP bound can be weak when the decomposition loses a relation
between blocks: each machine is priced on its own, so nothing tells the
master that the open machines must, together, hold every task. A cut states
such a relation as an inequality on your original variables. Vertigo asks
your separator for cuts that the current master solution violates, adds
them to the master, and runs column generation again, which raises the
bound. This is the cut part of
[branch-cut-and-price](@ref "Branch-cut-and-price").

With the notation of the [home page](@ref "The problem it solves"): a cut is
an inequality on the original variables ``x`` and ``y``, never on the
columns ``\lambda``.

```@setup cuts
using JuMP, HiGHS, Vertigo
include(joinpath(@__DIR__, "..", "VertigoDoc.jl"))
opening_data = VertigoDoc.opening_costs_data()
include(joinpath(@__DIR__, "..", "views.jl"))
```

## Overview

```@example cuts
flowchart([ # hide
    node("cg", "Column generation at the node", 300, 30; kind = "start", href = "#Robust-cuts"), # hide
    node("pj", "Master solution in your variables", 300, 115; href = "#What-the-separator-receives"), # hide
    node("sp", "Separators of the current level", 300, 200; href = "#Families-and-levels"), # hide
    node("ad", "Add the violated cuts to the master", 300, 285; href = "#Violated-cuts"), # hide
    node("t", "Next level?", 300, 375; kind = "decision", width = 140, href = "#The-next-level"), # hide
    node("out", "Node bound", 300, 460; kind = "end"), # hide
], [ # hide
    edge("cg", "pj"), edge("pj", "sp"), edge("sp", "ad"), edge("ad", "t"), # hide
    edge("t", "out", "none left"), # hide
    edge("t", "cg", "one more round"; back = true, bend = -260), # hide
], height = 520) # hide
```

## Robust cuts

A cut ``\alpha^\top x \ge \beta`` on the original variables becomes, in the
master, a row on the columns: column ``q`` of block ``k`` gets the
coefficient ``\alpha^\top x^k_q``. Its dual ``\mu \ge 0`` then enters the
reduced cost of every subproblem variable like the dual of any linking
constraint:

```math
\bar c^k(x) = (c^k - \pi^\top A^k - \mu\, \alpha^k)\, x - \nu^k
```

where ``\alpha^k`` is the part of ``\alpha`` on the variables of block
``k``. Why this matters: the pricing problems only see new costs, never new
constraints, so they keep their structure and a custom pricer still works.
Such cuts are called *robust*.

## What the separator receives

Two arguments, `separator(values, node)`:

- `values`: a dictionary from each original variable to its value in the
  current master solution. With `@dantzig_wolfe`, the keys are the
  `VariableRef`s of your JuMP model, so `values[y[k]]` reads the value of
  `y[k]`. A variable at zero may be absent: read it with `get(values, v, 0.0)`.
- `node`: the [`Vertigo.NodeInfo`](@ref) being separated, with its depth,
  its number and its branching constraints.

## What the separator returns

A vector of cuts, each a `SeparatedCut`: a dictionary from your
variables to coefficients, and an `MOI.GreaterThan`, `MOI.LessThan` or
`MOI.EqualTo` set. An empty vector says that no cut is violated. Pass the
function as `separator` in [`BranchCutPriceConfig`](@ref), or several of them as
[families](@ref "Families and levels").

The cuts of a `separator` must be valid for the whole problem, not only below
`node`: they stay in the master until the end of the search. A family can also
return cuts that hold in one branch only: see [Where a cut is valid](@ref).

A cut can contain any variable of your model: those of the subproblems, setup
variables included, and the pure master variables. A cut that contains another
variable throws an `ArgumentError`.

### Violated cuts

Vertigo adds only the cuts that the master solution violates, by more than
``10^{-6}``. The violation is the distance from the solution to the cut: the
amount by which the constraint is broken, divided by the Euclidean norm of the
coefficients. It does not depend on how the cut is scaled. A cut without
coefficients has no norm, and the amount is not divided: ``0 \ge 1`` is violated
by 1, is added, and makes the node infeasible.

So a separator does not have to test the violation, nor to remember the cuts it
has returned: the master solution satisfies the cuts of the master.

## With or without a state

A separator is anything that can be called with the two arguments. Vertigo
treats all of them the same way; what changes is what you keep between two
calls.

**Without a state**, a function is enough: the cuts depend only on the
arguments and on the data of the problem. Choose it when the cuts are quick to
compute from scratch. This one looks for machines that are too small to hold
all the tasks, the most open ones first; one of the other machines must then be
open:

```@example cuts
function cover_separator(y, capacity, total_weight)
    return function (values, _node)
        ȳ = [get(values, y[k], 0.0) for k in eachindex(capacity)]
        held = 0.0
        others = Int[]
        for k in sortperm(ȳ; rev = true)
            if held + capacity[k] < total_weight
                held += capacity[k]
            else
                push!(others, k)
            end
        end
        if sum(ȳ[others]) >= 1 - 1e-6
            return SeparatedCut{VariableRef}[]
        end
        return [SeparatedCut{VariableRef}(Dict(y[k] => 1.0 for k in others), MOI.GreaterThan(1.0))]
    end
end

@variable(Model(), y[1:3])
separator = cover_separator(y, [5, 4, 3], 8)
root = Vertigo.NodeInfo{VariableRef}(0, 1, [])
cut = only(separator(Dict(y[1] => 1.0, y[2] => 0.5), root))
@assert cut.coefficients == Dict(y[2] => 1.0, y[3] => 1.0) # hide
cut.coefficients
```

The first machine holds 5 of the 8 units of weight, so machine 2 or 3 must be
open: the cut is ``y_2 + y_3 \ge 1``, and the point has only 0.5.

**With a state**, the separator keeps something from one call to the next, such
as a separation problem that is built once, or a pool of cuts. A callable struct
shows this state in its fields: see [A separator with a state](@ref). A function
can also hold a state, when it captures an object that it changes, like the
separation LP of the [example](@ref "Example: machines that must hold every task")
below. Two rules then apply:

- The state lives for the whole search: the same object is called at every
  node, and the search jumps between branches
- The state belongs to one model, because it holds its variables. Build a new
  separator for each model: a cut on the variables of another one throws an
  `ArgumentError`

## Families and levels

Some cuts are quick to separate, others are expensive. Give each separator its
own [`CutFamily`](@ref), and a *level*: the families of level 1 are called first,
and the next ones only when the first ones no longer help.

```@example cuts
no_cut(_values, _node) = SeparatedCut{VariableRef}[]
config = BranchCutPriceConfig(cut_families = [
    CutFamily(:easy, no_cut; validity = :global),
    CutFamily(:expensive, no_cut; validity = :global, level = 2, max_rounds = 5),
])
nothing # hide
```

- `validity` states [where the cuts are valid](@ref "Where a cut is valid"). It has
  no default, because a wrong value would remove solutions
- `level` is 1 by default. Families of the same level are called in the same round
- `max_rounds` limits the calls to the separator per node
- `max_cuts_per_round` limits the cuts added per call. The most violated ones are
  kept, so that a separator that finds many cuts does not slow down the master

`separator = f` is a shorthand for one `:global` family of level 1.

A level can also be a function of the node, which returns `nothing` to leave the
family out. To separate at the root only:

```@example cuts
at_root(node) = node.depth == 0 ? 1 : nothing
CutFamily(:root_only, no_cut; validity = :global, level = at_root)
nothing # hide
```

## Where a cut is valid

- `validity = :global`: the cuts are valid for the whole problem. They stay in the
  master until the end of the search
- `validity = :subtree`: the cuts are valid at the node being separated and below it.
  Vertigo removes them when the search moves to another branch, and puts them back
  when it returns

A separator that reads `node.branching` to derive its cuts needs `:subtree`. Declared
`:global`, such a cut can remove the optimum, which may be in another branch. Vertigo
does not check it, and would report a worse solution as optimal.

Here, a machine must be open when the others, without those that branching has closed,
are too small to hold all the tasks:

```@example cuts
function needed_machines_separator(y, capacity, total_weight)
    return function (_values, node)
        available = filter(eachindex(capacity)) do k
            !((y[k] => MOI.LessThan(0.0)) in node.branching)
        end
        needed = filter(available) do k
            sum(capacity[available]) - capacity[k] < total_weight
        end
        return [SeparatedCut{VariableRef}(Dict(y[k] => 1.0), MOI.GreaterThan(1.0)) for k in needed]
    end
end

separator = needed_machines_separator(y, [5, 4, 4], 8)
below = Vertigo.NodeInfo{VariableRef}(1, 2, [y[1] => MOI.LessThan(0.0)])
@assert isempty(separator(Dict{VariableRef,Float64}(), root)) # hide
@assert length(separator(Dict{VariableRef,Float64}(), below)) == 2 # hide
length(separator(Dict{VariableRef,Float64}(), root)), length(separator(Dict{VariableRef,Float64}(), below))
```

At the root, any two machines hold the 8 units, so no machine is needed. Once
machine 1 is closed, machines 2 and 3 both are: these two cuts are wrong in the
branch where machine 1 is open.

A separator [with a state](@ref "With or without a state") that keeps `:subtree` cuts
must check, before it returns one again, that it is valid at the current node: the
search may have left the branch where it was found.

## The next level

A round calls the families of one level. If they find violated cuts, the cuts are
added and column generation runs again. The round is *useful* when it added at least
`min_cuts` cuts (1 by default) and moved the master LP value by at least
`min_gap_improvement`, relatively (``10^{-4}`` by default).

- After a useful round, Vertigo goes back to the first level: the master solution
  has changed, so the easy families may find cuts again, and they cost less
- After another round, it goes up to the next level

**Stops** when:

- a round of the last level was not useful
- `max_cut_rounds` rounds have run (30 by default; 0 turns separation off)
- no family has calls left
- column generation did not end with an optimal master solution

## Statistics of the families

Whether a family is worth its time is a question for a benchmark. `run_branch_and_price`
returns a `BPOutput`, whose `cut_statistics` holds the [`Vertigo.CutStatistics`](@ref)
of each family, by name: its calls, its cuts, its time, and how much the bound moved at
the root when it added cuts.

Two readings to avoid:

- The bound gain depends on the order of the families: the first level takes the easy
  gain. To compare families, run all of them, then all but one, for each one
- Families that add cuts in the same round are each given the whole gain of the round.
  Give a family its own level to measure it alone

Many `discarded_cuts` mean that a separator often returns cuts that the solution
already satisfies: its own tolerance may be looser, or it has a mistake.

## Example: machines that must hold every task

Five machines must be opened, at a cost, before they take tasks; each task
weighs the same on every machine. The decomposition puts a machine, its
opening variable ``y_k`` and its tasks in one block:

```@example cuts
model = VertigoDoc.opening_costs_model(opening_data)
decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    y[k] => subproblem(k)
    assign[_] => master()
    knapsack[k] => subproblem(k)
end
nothing # hide
```

!!! details "The model (`VertigoDoc.opening_costs_model`)"
    ```@example
    using Markdown; Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "..", "models", "opening_costs.jl"), String))) # hide
    ```

Any integer solution opens a set ``h`` of machines whose capacities add up
to the total weight ``W``. Let ``H`` be all such sets. For ``\psi \ge 0``
with ``\psi^\top h \ge 1`` for every ``h \in H``, the inequality
``\psi^\top y \ge 1`` is valid. Given the master's values ``\bar y``, the
most violated one solves

```math
\min_{\psi \ge 0} \ \psi^\top \bar y
\quad \text{s.t.} \quad \psi^\top h \ge 1, \quad h \in H
```

and is violated when the optimum is below 1. The separator enumerates ``H``
once and solves this LP at each call. It is built from the variables
``y`` of the model it separates for:

```@example cuts
machines = eachindex(opening_data.capacity)
total_weight = sum(opening_data.weight)
H = [h for h in Iterators.product(fill(0:1, length(machines))...)
     if sum(h .* opening_data.capacity) >= total_weight]

function capacity_separator(y)
    separation = Model(HiGHS.Optimizer)
    set_silent(separation)
    @variable(separation, ψ[machines] >= 0)
    @constraint(separation, [h in H], sum(ψ[k] * h[k] for k in machines) >= 1)
    return function (values, _node)
        ȳ = [get(values, y[k], 0.0) for k in machines]
        @objective(separation, Min, sum(ȳ[k] * ψ[k] for k in machines))
        optimize!(separation)
        if objective_value(separation) >= 1 - 1e-6
            return SeparatedCut{VariableRef}[]
        end
        cut = Dict(y[k] => value(ψ[k]) for k in machines)
        return [SeparatedCut{VariableRef}(cut, MOI.GreaterThan(1.0))]
    end
end
nothing # hide
```

The root node alone (`node_limit = 1`), without and then with the separator:

```@example cuts
function root_bound(model, decomposition; kwargs...)
    config = BranchCutPriceConfig(; node_limit = 1, rmp_heuristic = false, kwargs...)
    set_optimizer(model, Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config))
    optimize!(model)
    return objective_bound(model)
end
without = root_bound(model, decomposition)

model = VertigoDoc.opening_costs_model(opening_data)  # a fresh decomposition for the second run
decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    y[k] => subproblem(k)
    assign[_] => master()
    knapsack[k] => subproblem(k)
end
separator = capacity_separator(model[:y])
with = root_bound(model, decomposition; separator, max_cut_rounds = 20, min_gap_improvement = 0.0)
@assert isapprox(without, 396.2954; atol = 1e-3) # hide
@assert isapprox(with, 440.395; atol = 1e-3) # hide
(without, with)
```

The cuts raise the root bound from about 396.3 to 440.4; the optimum is
440.55. The tutorial [Cuts on the original variables](../generated/06_cuts.md)
goes on to solve it, and shows what the tree costs without them.

## Settings

| Setting | Step |
|:---|:---|
| `separator` | [What the separator receives](@ref), [What the separator returns](@ref) |
| `cut_families` | [Families and levels](@ref) |
| `max_cut_rounds`, `min_cuts`, `min_gap_improvement` | [The next level](@ref) |

All in [`BranchCutPriceConfig`](@ref); see [Options](@ref).

## Limits

- Only robust cuts: a cut is linear in the original variables. Cuts on the
  columns themselves (such as subset-row cuts) are not supported.
- The separator sees the master solution in your variables only: it cannot
  read the columns.
