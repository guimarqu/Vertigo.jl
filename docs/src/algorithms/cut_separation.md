```@meta
CurrentModule = Vertigo
```

# Cut separation

The master LP bound can be weak when the decomposition loses a relation
between blocks: each machine is priced on its own, so nothing tells the
master that the open machines must, together, hold every task. A cut states
such a relation, most often as an inequality on your original variables. Vertigo asks
your separator for cuts that the current master solution violates, adds
them to the master, and runs column generation again, which raises the
bound. This is the cut part of
[branch-cut-and-price](@ref "Branch-cut-and-price").

With the notation of the [home page](@ref "The problem it solves"): a cut is
an inequality on the original variables ``x`` and ``y``. The
[non-robust cuts](@ref "Non-robust cuts") are the exception: they are on the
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
    edge("t", "cg", "one more round"; back = true, bend = -420), # hide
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
`MOI.EqualTo` set, or a [`NonRobustCut`](@ref "Non-robust cuts"). An empty vector says that no cut is violated. Pass the
function as `separator` in [`BranchCutPriceConfig`](@ref), or several of them as
[families](@ref "Families and levels").

The cuts must be valid for the whole problem, not only below `node`: a cut
stays in the master until the end of the search. So do not use the branching
constraints of the node to derive a cut: it could remove the optimum, which may
be in another branch. Vertigo does not check it, and would report a worse
solution as optimal.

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
has returned: the master solution satisfies the cuts of the master. Such cuts are
counted as discarded in the [statistics](@ref "Statistics of the families"), which is
normal.

## With or without a state

A separator is anything that can be called with the two arguments. Vertigo
treats all of them the same way; what changes is what you keep between two
calls.

**Without a state**, a function is enough: the cuts depend only on the
arguments and on the data of the problem. Choose it when the cuts are quick to
compute from scratch. This one looks for machines that are too small to hold
all the tasks, the most open ones first; one of the other machines must then be
open. With ``y_k = 1`` when machine ``k`` is open:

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
        cut = Dict(y[k] => 1.0 for k in others)
        return [SeparatedCut{VariableRef}(cut, MOI.GreaterThan(1.0))]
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

## Non-robust cuts

Some strong cuts are not linear in your variables. Take three customers, at most two
per route, and a cost of 1 per route. The master LP uses each of the three pairs
at 1/2, for a cost of 1.5. But two routes cannot both serve two of the three
customers, each of which is visited once. So the sum over the routes is at most 1,
when each one counts for

```math
\left\lfloor \tfrac{1}{2}\, (\text{number of customers of } S \text{ it visits}) \right\rfloor,
\qquad S = \{1, 2, 3\}
```

This is a *subset-row* cut. Its coefficient depends on the whole route, so no cost of a
variable can hold its dual: the pricing function has to know the cut. Such cuts are
called *non-robust*.

!!! warning "The pricing gets harder"
    Each cut adds work to your pricing function, and a mistake in it can give a wrong
    bound. Use robust cuts first.

### The cut

It is an object of a type of yours, with one method for its coefficient:

```@example cuts
struct SubsetRow
    customers::NTuple{3,Int}        # the set S
end

function Vertigo.non_robust_cut_coefficient(cut::SubsetRow, visits)
    return sum(Int(visits[c]) for c in cut.customers) ÷ 2
end
```

Here, `visits` is a *view* of the route, that holds what the coefficients are read from.
You choose what it is. It is shared by all the cuts of the type, so it cannot depend on
``S``.

### The solution of the pricer

The pricing function can return solutions in a format of its own. Vertigo reads them
through these methods, at most once each per solution:

| Method | Returns | Called for |
|:---|:---|:---|
| `pricer_reduced_cost` | the value found by the pricer; optional | every solution |
| `sparse_solution` | the pairs `i => value` | a new column |
| `column_repr_for_non_robust_cut` | the view for a type of cut | a new column |

```@example cuts
struct Route
    customers::Vector{Int}
    reduced_cost::Float64
end

Vertigo.pricer_reduced_cost(route::Route) = route.reduced_cost

# Positions in the costs: the three customers, then y.
Vertigo.sparse_solution(route::Route) = [[c => 1.0 for c in route.customers]; 4 => 1.0]

function Vertigo.column_repr_for_non_robust_cut(::Type{SubsetRow}, route::Route)
    visits = zeros(UInt8, 3)
    for c in route.customers
        visits[c] += 1
    end
    return visits
end
```

Vertigo keeps the views with the column. When a cut is added later, it reads the
coefficients of the existing columns from them. Without `pricer_reduced_cost`,
Vertigo computes the value itself, and reads every solution returned. With
[smoothing](@ref "Dual smoothing") or the
[subgradient](@ref "Subgradient warm start"), it also reads the best solution of each
subproblem, even if it does not improve.

### The pricing function

`Vertigo.active_cuts(query, SubsetRow)` gives the cuts that count now, each with its dual
``\sigma``. A route pays ``-\sigma`` times its coefficient, on top of the costs of its
variables. The bound must include it too. This function enumerates the six routes; a
labeling algorithm would keep the parity of the visits to each ``S`` in its labels:

```@example cuts
function price_routes(query)
    cuts = Vertigo.active_cuts(query, SubsetRow)
    routes = map([[1], [2], [3], [1, 2], [1, 3], [2, 3]]) do customers
        cost = query.costs[4] + sum(query.costs[customers])
        for (cut, σ) in cuts
            cost -= σ * (count(in(cut.customers), customers) ÷ 2)
        end
        return Route(customers, cost)
    end
    best = argmin(route -> route.reduced_cost, routes)
    # The bound counts the unused vehicle, of cost 0.
    return OracleAnswer([best], min(0.0, best.reduced_cost))
end
nothing # hide
```

### The search

The separator returns [`NonRobustCut`](@ref)s, and the family declares their type as
`cut_type`:

```@example cuts
function solve_routes(cut_families)
    K = identical(:vehicles, 3)
    model = Model()
    @variable(model, x[k in K, c in 1:3], Bin)
    @variable(model, y[k in K], Bin)
    @constraint(model, cover[c in 1:3], sum(x[k, c] for k in K) == 1)
    @objective(model, Min, sum(y[k] for k in K))
    decomposition, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        y[k] => setup(k)
        cover[_] => master()
    end
    set_pricer!(price_routes, decomposition, [[x[K, c] for c in 1:3]; y[K]])
    config = BranchCutPriceConfig(; cut_families)
    optimizer = Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config)
    set_optimizer(model, optimizer)
    optimize!(model)
    return optimizer.output
end

subset_rows(_values, _node) = [NonRobustCut(SubsetRow((1, 2, 3)), MOI.LessThan(1.0))]
family = CutFamily(:subset_row, subset_rows; cut_type = SubsetRow)
output = solve_routes([family])
@assert output.root_lp_value ≈ 2 && output.incumbent.obj_value ≈ 2 # hide
@assert output.cut_statistics[:subset_row].cuts == 1 # hide
(root = output.root_lp_value, cuts = output.cut_statistics[:subset_row].cuts)
```

The cut brings the root from 1.5 to 2, which is the optimum. Levels, limits and
statistics work as for robust cuts. The violation is divided by the norm of the
coefficients of the columns used by the master solution.

### What you must guarantee

- The cut is valid for the whole problem, as a robust cut
- The coefficient of an empty column is 0
- The pricing function charges exactly the coefficient of the cut
- The cut and the views never change, and a solution does not change before the next
  iteration

Vertigo computes the value of each improving solution from its views, and throws an
`ArgumentError` if `pricer_reduced_cost` gave another one. It also throws one if the
bound is beaten by a solution returned. It cannot see a mistake on a solution wrongly
given as not improving: the column is missed, and the bound can be wrong.

```@docs
Vertigo.non_robust_cut_coefficient
Vertigo.column_repr_for_non_robust_cut
Vertigo.sparse_solution
Vertigo.pricer_reduced_cost
Vertigo.active_cuts
```

## Ready-made separators

For vehicle routing, [`CVRPSEPSeparator`](@ref) calls the
[CVRPSEP](https://econ.au.dk/research/researcher-websites/jens-lysgaard/cvrpsep/)
library of Jens Lysgaard, so you have no separation to write. The tutorial
[Vehicle routing with ready-made cuts](../generated/09_vehicle_routing.md) solves a whole
problem with it.

The main inequality says that a set ``S`` of customers needs enough vehicles for its demand
``d(S)``. Each one enters and leaves ``S``, so with ``Q`` the capacity and ``\delta(S)`` the edges
with one end in ``S``:

```math
x(\delta(S)) \ge 2 \left\lceil \frac{d(S)}{Q} \right\rceil
```

It is the first of the four that the separator offers:

| Inequality | Value |
|:---|:---|
| rounded capacity | `Vertigo.ROUNDED_CAPACITY` |
| framed capacity | `Vertigo.FRAMED_CAPACITY` |
| strengthened comb | `Vertigo.STRENGTHENED_COMB` |
| homogeneous multistar | `Vertigo.MULTISTAR` |

The library is not installed with Vertigo: add the package `CVRPSEP_jll`, and load it.
It has its own license, the Common Public License 1.0.

The model does not say which variable is which edge, so you give it, with the
demands and the capacity. Here the depot is vertex 1, and one vehicle of capacity 10
visits three customers of demand 6:

```@example cuts
using CVRPSEP_jll

arcs = [(i, j) for i in 1:4 for j in 1:4 if i != j]
@variable(Model(), x[arcs])
edge_of = Dict(x[a] => a for a in arcs)
capacity_cuts = CVRPSEPSeparator(Vertigo.ROUNDED_CAPACITY, edge_of, [0, 6, 6, 6], 10)

overloaded_route = Dict(x[a] => 1.0 for a in [(1, 2), (2, 3), (3, 4), (4, 1)])
cuts = capacity_cuts(overloaded_route, root)
@assert any(cut -> length(cut.coefficients) == 6 && cut.set.lower == 4, cuts) # hide
[(length(cut.coefficients), cut.set) for cut in cuts]
```

The customers need two vehicles, so four arcs at least must link them to the depot: six
variables, and a right-hand side of 4. The route has only two of these arcs.

Each inequality is a family like any other, with a level and statistics of its own:

```julia
separator(inequality) = CVRPSEPSeparator(inequality, edge_of, demand, Q)
cut_families = [
    CutFamily(:capacity, separator(Vertigo.ROUNDED_CAPACITY)),
    CutFamily(:framed, separator(Vertigo.FRAMED_CAPACITY); level = 2),
    CutFamily(:comb, separator(Vertigo.STRENGTHENED_COMB); level = 2),
    CutFamily(:multistar, separator(Vertigo.MULTISTAR); level = 2),
]
```

Start with the rounded capacity cuts alone. On three instances of 53 to 62 customers, they
gave nearly all the root bound; the three others raised it by at most 0.1% more, and the
search took longer. Add them if your instances need them, after a
[comparison](@ref "Statistics of the families").

## Families and levels

Some cuts are quick to separate, others are expensive. Give each separator its
own [`CutFamily`](@ref), and a *level*: the families of level 1 are called first,
and the next ones only when the first ones no longer help.

```@example cuts
no_cut(_values, _node) = SeparatedCut{VariableRef}[]
config = BranchCutPriceConfig(cut_families = [
    CutFamily(:easy, no_cut),
    CutFamily(:expensive, no_cut; level = 2, max_rounds = 5),
])
nothing # hide
```

Here, `no_cut` stands for your separators; the
[example](@ref "Example: machines that must hold every task") at the end of the page
compares two real ones. The settings of a family:

- `level` is 1 by default. Families of the same level are called in the same round
- `max_rounds` limits the calls to the separator per node
- `max_cuts_per_round` limits the cuts added per call. The most
  [violated](@ref "Violated cuts") ones are kept

`separator = f` is a shorthand for one family with the default settings.

A level can also be a function of the node, which returns `nothing` to leave the
family out. To separate at the root only:

```@example cuts
at_root(node) = node.depth == 0 ? 1 : nothing
CutFamily(:root_only, no_cut; level = at_root)
nothing # hide
```

### Limit the cuts of a call

A separator can find many similar cuts in one call. Each one makes the master larger,
and often one of them is enough. Take machines that hold two units each, and at most one
unit of overtime, to cover three units of work. With ``x_k = 1`` when machine ``k`` is
open, and ``w`` the overtime:

```math
\begin{aligned}
\min\ & 3 x_1 + 4 x_2 + 4.5 x_3 + 5 w \\
\text{s.t.}\ & 2 (x_1 + x_2 + x_3) + w \ge 3 \\
& x \text{ binary}, \quad 0 \le w \le 1
\end{aligned}
```

!!! details "The model (VertigoDoc.small_cover_model)"
    ```@example
    using Markdown; Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "..", "models", "small_cover.jl"), String))) # hide
    ```

One machine and the overtime, or two machines, are needed: the sum of all the variables
is at least 2, and so at least 1.6, 1.7 or 1.9. This separator returns the three cuts:

```@example cuts
function solve_small_cover(separator; settings...)
    model = VertigoDoc.small_cover_model()
    decomposition, _ = @dantzig_wolfe model begin
        x[k] => subproblem(k)
        overtime => master()
        cover => master()
    end
    family = CutFamily(:sum, separator(model); settings...)
    config = BranchCutPriceConfig(cut_families = [family], rmp_heuristic = false)
    optimizer = Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config)
    set_optimizer(model, optimizer)
    optimize!(model)
    return optimizer.output
end

sum_cut(model, rhs) = SeparatedCut{VariableRef}(
    Dict(v => 1.0 for v in all_variables(model)), MOI.GreaterThan(rhs))

three_cuts(model) = (_values, _node) -> [sum_cut(model, rhs) for rhs in (1.6, 1.7, 1.9)]

all_cuts = solve_small_cover(three_cuts)
one_cut = solve_small_cover(three_cuts; max_cuts_per_round = 1)
@assert all_cuts.root_lp_value ≈ one_cut.root_lp_value ≈ 6.6 # hide
@assert (all_cuts.cut_statistics[:sum].cuts, one_cut.cut_statistics[:sum].cuts) == (3, 1) # hide
(cuts = all_cuts.cut_statistics[:sum].cuts, root = all_cuts.root_lp_value),
(cuts = one_cut.cut_statistics[:sum].cuts, root = one_cut.root_lp_value)
```

The bound is the same with one cut: the most violated one implies the two others.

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
- column generation stopped early, for instance at its time limit, or found
  the node infeasible. The status `weak_dual_bound` does not stop the separation

## Statistics of the families

Is a family worth its time? The output of a search counts, for each family:

| Statistic | Meaning |
|:---|:---|
| `calls` | calls to the separator |
| `successful_calls` | calls that gave at least one violated cut |
| `nodes` | nodes where the separator was called |
| `cuts` | cuts added to the master |
| `discarded_cuts` | cuts returned although the master solution satisfies them; the violated cuts left out by `max_cuts_per_round` are not counted |
| `separation_time` | seconds spent in the separator, its compilation included |
| `root_bound_gain` | how much the master LP value moved at the root, over the rounds where the family added cuts |

Read them in `optimizer.output.cut_statistics[:name]`, where `optimizer` is the
`Vertigo.Optimizer` given to the model.

The gain of a family alone does not say what it is worth. It depends on the families
called before it, and those that add cuts in the same round are each given the whole gain
of the round. **To compare families, solve the same instances with all of them, then
without each one in turn**, and compare the bounds, the nodes and the times. The next
section does it at the root.

## Example: machines that must hold every task

Five machines must be opened, at a cost, before they take tasks; each task
weighs the same on every machine. The decomposition puts a machine, its
opening variable ``y_k`` and its tasks in one block.

!!! details "The model (`VertigoDoc.opening_costs_model`)"
    ```@example
    using Markdown; Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "..", "models", "opening_costs.jl"), String))) # hide
    ```

Any integer solution opens a set ``h`` of machines whose capacities add up to at
least the total weight ``W``. Let ``H`` be all such sets. For ``\psi \ge 0``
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
        assert_is_solved_and_feasible(separation)
        cut = Dict(y[k] => value(ψ[k]) for k in machines)
        return [SeparatedCut{VariableRef}(cut, MOI.GreaterThan(1.0))]
    end
end
nothing # hide
```

A cheaper family for the same relation is the `cover_separator` of
[With or without a state](@ref): it only sorts the machines.

Now the comparison, at the root node alone (`node_limit = 1`): without cuts, with each
family, and with both, the LP at level 2. Each run needs a fresh model and decomposition:

```@example cuts
function root_bound(families)
    model = VertigoDoc.opening_costs_model(opening_data)
    decomposition, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        y[k] => subproblem(k)
        assign[_] => master()
        knapsack[k] => subproblem(k)
    end
    config = BranchCutPriceConfig(
        cut_families = families(model[:y]), node_limit = 1, rmp_heuristic = false)
    optimizer = Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config)
    set_optimizer(model, optimizer)
    optimize!(model)
    calls = ["$(s.calls) calls of $name" for (name, s) in optimizer.output.cut_statistics]
    return (bound = round(objective_bound(model); digits = 1), calls = join(calls, ", "))
end

cover(y) = CutFamily(
    :cover, cover_separator(y, opening_data.capacity, total_weight))
capacity(y; level = 1) = CutFamily(:capacity, capacity_separator(y); level)

runs = [
    "no cut" => root_bound(y -> []),
    "cover" => root_bound(y -> [cover(y)]),
    "capacity" => root_bound(y -> [capacity(y)]),
    "both" => root_bound(y -> [cover(y), capacity(y; level = 2)]),
]
@assert isapprox([last(r).bound for r in runs[[1, 3, 4]]], [396.295, 440.395, 440.395]; atol = 0.2) # hide
@assert last(runs[2]).bound < 410 # hide
for (name, run) in runs
    println(rpad(name, 10), run.bound, "  ", run.calls)
end
```

The optimum is 440.55. The capacity cuts close almost all the gap, and the cover cuts
alone close little of it. With both, the bound is the one of the capacity cuts, and the LP
is solved fewer times: this is what a cheap family at level 1 is for. The number of calls
can change with the solver. The tutorial
[Cuts on the original variables](../generated/06_cuts.md) solves the whole problem.

## Settings

| Setting | Step |
|:---|:---|
| `separator` | [What the separator receives](@ref), [What the separator returns](@ref) |
| `cut_families` | [Families and levels](@ref) |
| `max_cut_rounds`, `min_cuts`, `min_gap_improvement` | [The next level](@ref) |

All in [`BranchCutPriceConfig`](@ref); see [Options](@ref).

## Limits

- A cut must be valid for the whole problem, and it is active at every node:
  there are no cuts for one part of the tree.
- A [non-robust cut](@ref "Non-robust cuts") cannot contain a pure master
  variable, and needs a pricing function for every subproblem.
- The separator sees the master solution in your variables only: it cannot
  read the columns.
