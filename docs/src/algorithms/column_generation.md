```@meta
CurrentModule = Vertigo
```

# Column generation

Column generation computes the bound of a decomposition: the value of the
master LP over all the columns, without ever writing them all. It is what
[`Vertigo.Optimizer`](@ref) runs with a [`ColGenConfig`](@ref), and what every node of the
[branch-cut-and-price](@ref "Branch-cut-and-price") tree runs again. Read
this page to understand why a run stopped, what its bound means, and which
setting changes each step.

With the notation of the [home page](@ref "The problem it solves"): the
master LP is solved over the columns found so far, its duals ``\pi`` and
``\nu^k`` price the subproblems, and each solution with a negative reduced
cost ``\bar c^k(x)`` enters as a new column, until none is left.

```@setup cg
using JuMP, HiGHS, Vertigo
include(joinpath(@__DIR__, "..", "VertigoDoc.jl"))
include(joinpath(@__DIR__, "..", "views.jl"))
```

## Overview

A run goes through phases. Each phase repeats the same iteration (solve the
master LP, price, add columns) and differs only in the objective of the
master. Click a box to go to its section.

```@example cg
flowchart([ # hide
    node("m", "Restricted master", 300, 30; href = "#Restricted-master", kind = "start"), # hide
    node("s", "Subgradient warm start\n(optional)", 300, 115; href = "#Subgradient-warm-start-(optional)"), # hide
    node("p0", "Phase 0\ncosts + penalised artificials", 300, 200; href = "#Phase-0"), # hide
    node("p1", "Phase 1\nfeasibility only", 90, 300; href = "#Phase-1"), # hide
    node("p2", "Phase 2\noriginal costs", 510, 320; href = "#Phase-2"), # hide
    node("r", "Result and status", 300, 520; href = "#Result-and-status", kind = "end"), # hide
], [ # hide
    edge("m", "s"), edge("s", "p0"), # hide
    edge("p0", "p1", "A"), edge("p0", "p2", "limit, !A"), edge("p0", "r", "C & !A"), # hide
    edge("p1", "p2", "!A"), edge("p1", "r", "C & A: infeasible"), # hide
    edge("p2", "r", "C or limit"), # hide
], height = 560) # hide
```

Two conditions decide where a phase goes next:

- (A): an artificial variable is positive in the master LP solution
- (C): the phase converged: no column with a negative reduced cost, or
  ``z_{MLP} = z_{DB}``

Inside each phase, every box above runs the iteration described in
[One iteration](@ref), until one of its stop conditions holds.

## Restricted master

The restricted master is the master problem over the columns generated so
far. At the start of a first run it has none: only the pure master variables
``y`` and the rows of the linking and convexity constraints. It is what you
see as `master_model(decomposition)`: a model with one variable per column,
solved by the solver given to [`Vertigo.Optimizer`](@ref).

Why start empty: any column could be wrong for the duals of the next
iteration, and the phases below make even an empty master feasible.

**Returns**: the columns that later runs start from. A second run on the
same workspace, as in each node of the tree, starts from all of them.

## Subgradient warm start (optional)

Off by default. When `subgradient_iterations` in [`ColGenConfig`](@ref) is
positive, the first run of a workspace starts by moving the duals ``\pi``
along subgradients of the dual bound instead of solving the master LP. The
columns priced on the way enter the master. The method, its stop conditions
and when it pays are on [Subgradient warm start](@ref).

**Hands to Phase 0**: the columns it generated. It stops the run instead
when a subproblem is infeasible or the bound reaches the incumbent.

## Phase 0

Phase 0 solves the master with the original costs plus an **artificial
variable** on each linking and convexity constraint, priced at a large cost
(10 000 per unit). The artificial variables make the restricted master
feasible from the first iteration, with no column at all; their cost pushes
them out as soon as real columns can do the job.

**Stops** when, after an iteration:

- no column has a negative reduced cost
- ``z_{MLP}`` and the iteration's dual bound ``z_{DB}`` are within
  ``10^{-6}``, or round to the same integer with an
  [integer objective](@ref "Integer objective")
- the iteration count exceeds `max_cg_iterations`
- the dual bound reaches the incumbent value: the node can be pruned (only
  inside branch-and-price)
- the time limit of the run is reached, `time_limit` in
  [`ColGenConfig`](@ref)

**Hands on**: if an artificial variable is still positive (A), the master may
be infeasible, and Phase 1 decides. If none is and the phase converged (C),
the run is over. Otherwise (a limit hit), Phase 2.

## Phase 1

Phase 1 answers one question: can the columns satisfy the master
constraints without artificial variables? It sets the cost of every column
and pure master variable to zero and the cost of every artificial variable
to one, so the master LP minimises the total infeasibility.

**Stops** when no column has a negative reduced cost, when
``z_{MLP} = z_{DB}``, or at the time limit. It has no iteration limit: a
verdict on feasibility must be a proof.

**Hands on**: no artificial variable left, Phase 2; artificial variables
left after convergence and a positive dual bound, the master is infeasible and
the run ends with status `master_infeasible`. If the dual bound does not prove it,
because of a badly scaled row or of a pricing bound that is too weak, Phase 2 tries
without the artificial variables.

```@example cg
data = VertigoDoc.small_gap()
tight = (; data.cost, data.weight, capacity = [3, 3])   # far too small
model = VertigoDoc.gap_model(tight)
decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    assign[_] => master()
    knapsack[k] => subproblem(k)
end
set_optimizer(model, Vertigo.Optimizer(decomposition, HiGHS.Optimizer, ColGenConfig(silent = true)))
optimize!(model)
@assert termination_status(model) == MOI.INFEASIBLE # hide
@assert raw_status(model) == "master_infeasible" # hide
(termination_status(model), raw_status(model))
```

## Phase 2

Phase 2 removes the artificial variables and optimises the original costs.
It is reached after Phase 1 proved the master feasible, or after Phase 0 hit
a limit. Its stop conditions are those of Phase 0.

## Integer objective

When every integer solution has an integer objective value, a bound of 22.5
already proves 23. Branch-and-price deduces it when the costs prove it: they are
all integers, the constant too, and only integer variables have one. Vertigo then
rounds its bounds. In minimisation (a maximisation rounds down):

- Phases 0 and 2 stop as soon as
  ``\lceil z_{DB} \rceil = \lceil z_{MLP} \rceil``, if no artificial variable is
  left in the master solution. The status is `optimal`, although the master LP
  is only solved up to the rounding.
- [branch-cut-and-price](branch_cut_price.md#Close-or-keep-the-node) prunes a
  node when ``\lceil z_{DB} \rceil \ge z_{IP}``, and reports a rounded global
  bound.

A bound less than ``10^{-4}`` above an integer rounds to that integer, as it may
be numerical noise; for an objective above ``10^4``, this distance is ``10^{-8}``
times the bound. Rounding does not help when the master LP value is just above an
integer: the bound has to pass it.

`integer_objective` in [`ColGenConfig`](@ref) replaces the deduction:

| Value | Effect |
|---|---|
| `nothing` (default) | deduced by branch-and-price; no rounding in column generation alone, which then gives the value of the master LP |
| `true` | always round: for an objective that is integer for a reason the costs do not show |
| `false` | never round: for instance to read the exact root LP value of branch-and-price |

If `true` is wrong, or if a continuous variable is declared integer, the result
can be wrong too. Vertigo throws an `ArgumentError` if it meets an integer
solution that disproves it, but it may not meet any.

With column generation alone, the termination status does not use the rounding:
it stays `OTHER_LIMIT` when the integer solution is above the raw bound.

## One iteration

Every phase repeats the same iteration. It solves the master LP, prices
every subproblem at the master's duals, and adds the columns that improve
the master.

```@example cg
flowchart([ # hide
    node("lp", "Solve the master LP", 300, 30; href = "#Solve-the-master-LP"), # hide
    node("rc", "Reduced costs", 300, 110; href = "#Reduced-costs"), # hide
    node("sm", "Smooth the duals\n(if smoothing)", 300, 190; href = "#Smooth-the-duals"), # hide
    node("pr", "Price every subproblem", 300, 270; href = "#Price-every-subproblem"), # hide
    node("mp", "Misprice?", 300, 360; kind = "decision", width = 120, href = "#Smooth-the-duals"), # hide
    node("in", "Insert the columns", 300, 450; href = "#Insert-the-columns"), # hide
    node("db", "Dual bound and stop test", 300, 530; href = "#Dual-bound-and-stop-test"), # hide
], [ # hide
    edge("lp", "rc"), edge("rc", "sm"), edge("sm", "pr"), edge("pr", "mp"), # hide
    edge("mp", "in", "no"), edge("in", "db"), # hide
    edge("mp", "sm", "yes: less smoothing"; back = true, bend = -260), # hide
    edge("db", "lp", "no stop condition"; back = true, bend = 230), # hide
], height = 600) # hide
```

### Solve the master LP

The restricted master is solved as an LP. Its value is ``z_{MLP}``, an upper
bound on the master LP over all columns (in minimisation), and its duals are
``\pi`` and ``\nu^k``. An infeasible master LP ends the iteration; if the LP
solution happens to be integral, it becomes the incumbent of the run.

### Reduced costs

Each subproblem variable gets its reduced cost ``c^k - \pi^\top A^k``, the
cost the pricing problem optimises. Why the duals: a column improves the
master exactly when its cost is below what the master pays for the
constraints it covers.

### Smooth the duals

Off by default. With `smoothing_alpha` in [`ColGenConfig`](@ref) positive,
the subproblems are priced at a point between the best duals found so far
and the new ones, which stops the duals from swinging and saves iterations.
When that point yields no improving column at the true duals — a
**misprice** — the smoothing is reduced and the pricing runs again, at most
`max_misprice_iterations` times. See [Dual smoothing](@ref).

### Price every subproblem

Each subproblem solves ``\min_{x \in X^k} (c^k - \pi^\top A^k)\, x``, by
default with the solver given to [`Vertigo.Optimizer`](@ref). Each returns its best solution,
which becomes a candidate column, and its optimal value, which feeds the
dual bound. HiGHS stops within a relative gap of ``10^{-4}`` by default: unless you
set `mip_rel_gap` or `mip_abs_gap`, Vertigo sets them to 0 so that this bound is
exact. With another solver, set its gap to 0 yourself.
A subproblem can be priced by your own algorithm instead of a
solver, with `set_pricer!`: see the tutorial
[Pricing with your own algorithm](../generated/05_custom_pricer.md).

An infeasible subproblem ends the run with status `subproblem_infeasible`:
no column of that block exists, whatever the duals.

### Insert the columns

A candidate enters the master when its reduced cost ``\bar c^k(x)`` is below
``-10^{-6}`` (above in maximisation), and only if the master does not
already hold the same column. Why the threshold: a column whose reduced cost
is numerically zero would not move the LP and could cycle.

### Dual bound and stop test

The subproblem values give the bound ``z_{DB}(\pi)`` of the
[home page](@ref "The problem it solves"). It holds for every iteration,
not only the last one, so the run keeps the best one found. The phase then
checks its stop conditions.

## Result and status

Read the result from the JuMP model: `objective_bound` is the best dual bound,
and `objective_value` and `value` read the integer solution met on the way, if
any (`has_values`). `raw_status` says how column generation ended:

| `raw_status` | Meaning |
|:---|:---|
| `optimal` | the master LP is solved over all columns: ``z_{MLP} = z_{DB}``, up to the rounding with an [integer objective](@ref "Integer objective") |
| `master_infeasible` | no combination of columns satisfies the master constraints, proved by the dual bound of Phase 1 |
| `subproblem_infeasible` | a subproblem has no solution |
| `master_unbounded` | the master LP is unbounded in Phase 2: the model is unbounded or infeasible |
| `iteration_limit` | `max_cg_iterations` reached; the bound is valid but not tight |
| `time_limit` | the time limit reached; same |
| `ip_pruned` | the bound reached the incumbent of the search tree |
| `weak_dual_bound` | pricing found no more columns, but the dual bound proves neither the master LP value nor that the master is infeasible; check the bound that your pricing function returns |

`termination_status` speaks of the model, not of the master LP: it is `OPTIMAL`
only if the integer solution reaches the bound, and `OTHER_LIMIT` if column
generation converged without one. See [`Vertigo.Optimizer`](@ref).

Without JuMP, `run_col_gen` returns a `ColGenOutput`, which also holds
``z_{MLP}``.

A limit leaves a valid but weak bound. Here, five iterations are far from
enough, and the bound is still negative:

```@example cg
model = VertigoDoc.gap_model(data)
decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    assign[_] => master()
    knapsack[k] => subproblem(k)
end
config = ColGenConfig(silent = true, max_cg_iterations = 5)
set_optimizer(model, Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config))
optimize!(model)
@assert termination_status(model) == MOI.ITERATION_LIMIT # hide
(termination_status(model), objective_bound(model))
```

Without the limit, the same model converges with ``z_{MLP} = z_{DB} = 63``:

```@example cg
model = VertigoDoc.gap_model(data)
decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    assign[_] => master()
    knapsack[k] => subproblem(k)
end
set_optimizer(model, Vertigo.Optimizer(decomposition, HiGHS.Optimizer, ColGenConfig(silent = true)))
optimize!(model)
@assert raw_status(model) == "optimal" # hide
@assert objective_bound(model) ≈ 63 # hide
(raw_status(model), objective_bound(model))
```

!!! details "The model (`VertigoDoc.gap_model`)"
    ```@example
    using Markdown; Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "..", "models", "gap_model.jl"), String))) # hide
    ```

## The log

Unless `silent = true`, column generation prints one line per iteration:

| Column | Meaning |
|:---|:---|
| `it` | iteration |
| `et` | elapsed time, in seconds |
| `cols` | columns added in the iteration |
| `al` | current smoothing coefficient ``\alpha`` (0 without smoothing) |
| `DB*` | best dual bound ``z_{DB}`` so far |
| `mlp` | master LP value ``z_{MLP}`` |
| `PB` | best integer solution met, if any |

In the first iterations ``z_{MLP}`` is large because the artificial
variables are still in the solution.

## Settings

All in [`ColGenConfig`](@ref); see [Options](@ref).

| Setting | Step it controls |
|:---|:---|
| `max_cg_iterations` | stop condition of Phases 0 and 2 |
| `time_limit` | stop condition of every phase |
| `smoothing_alpha` | [Smooth the duals](@ref) |
| `max_misprice_iterations` | [Smooth the duals](@ref) |
| `subgradient_iterations` | [Subgradient warm start (optional)](@ref) |
| `integer_objective` | [Integer objective](@ref) |
| `silent` | [The log](@ref) |

## Limits

- The artificial variables cost 10 000 per unit in Phase 0, and this cannot
  be changed. On a model whose costs are of that order, Phase 0 may end with
  artificial variables that Phase 1 then removes; the result is still
  correct, at the price of more iterations.
