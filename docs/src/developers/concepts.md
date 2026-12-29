```@meta
CurrentModule = Vertigo
```

# Concepts

This part is for contributors and integrators: what the package promises,
how its parts divide the work, and the rules each part keeps. The
[recipes](@ref "Recipes") then show where a change goes. With the
notation of the [home page](@ref "The problem it solves").

## The contract

- The public interface of `Vertigo` is the names it exports, those the
  tutorials use, and the names it declares `public`, which you write with the
  module: `Vertigo.run_column_generation`.
- Some names are documented on this site but reached through a submodule,
  such as `Vertigo.TreeSearch.DualBoundBestFirstStrategy` or
  `Vertigo.OPTIMAL`. They are usable, but not exported: they may move
  without notice.
- Names that begin with an underscore are private, everywhere.

## The parts and their roles

The package is a stack of parts, each knowing only the ones below it. The
source has one directory per part, under `src/`.

| Part | Role |
|:---|:---|
| decomposition (`Reformulation`) | the data of a Dantzig–Wolfe decomposition and the models of the master and the subproblems |
| modeling language (`DML`) | turns the annotations of a JuMP model into a decomposition |
| column generation (`ColGen`) | the phases and iterations that solve the master LP |
| pricers (`Pricers`) | objects that stand in for a subproblem model |
| model state (`MathOptState`) | records changes to the master and replays or undoes them |
| tree search (`TreeSearch`) | a generic search loop: strategies, nodes, an evaluator |
| branching (`Branching`) | the choice of the variable to branch on |
| branch-cut-and-price (`BranchCutPrice`) | the search space and node evaluator built from all of the above |
| MOI optimizer (`MoiOptimizer`) | runs the search on a decomposition behind the interface of a JuMP solver |

### The decomposition

The decomposition holds what the algorithms need to know about your model
and nothing else: for each subproblem its variables, their original costs
``c^k``, their coefficients ``A^k`` in the master constraints, its
multiplicities ``L^k`` and ``U^k`` and its setup variable if any; the pure
master variables; and the mapping between your variables and the
subproblem variables. It also holds the solver models of the master and
the subproblems.

**Invariant:** the original costs live in the decomposition, not in the
subproblem models. Column generation overwrites a subproblem's objective
with reduced costs at every iteration; anything that reads the costs reads
them from the decomposition.

### The modeling language

`@dantzig_wolfe` reads the annotations, builds the master and subproblem
models from your JuMP model, and fills a decomposition through the same
builder you can call yourself (see the
[recipe](@ref "Build a decomposition by hand")). The keys of the mapping
are then your JuMP variables; with the builder, they are whatever you
choose.

### The column generation workspace

A column generation workspace owns the column pool, the artificial
variables of the master, the smoothing and subgradient state. It loops over
[phases and iterations](../algorithms/column_generation.md) and stops on the
conditions listed there: master infeasible, a subproblem infeasible, no
improving column, bounds converged, a limit.

**Invariants:** a column, once in the master, is never removed; a new run on
the same workspace starts from all of them. A column is never inserted
twice. The workspace changes the master model in place.

### Pricers

A pricer is anything that takes the place of a subproblem model: column
generation writes the reduced costs into it as an objective, then asks it
for solutions and a bound. The public way to provide one is a function,
through `set_pricer!` (see the
[tutorial](../generated/05_custom_pricer.md)). The bundled knapsack pricer
is an object that implements the internal contract directly; its source, in
`src/Pricers/knapsack.jl`, is the model for writing another.

### The tree search

The tree search knows nothing about columns. It asks a *strategy* which open
node comes next, a *space* to move the model to that node and to branch,
and an *evaluator* to evaluate the node and say whether to close it, record
it as feasible, or branch. It stops when no node is open or the space says
so (a node or time limit).

### The branch-cut-and-price workspace

The branch-cut-and-price workspace is the space and the evaluator of that
search. All nodes share **one** master model. Moving from one node to
another undoes the branching constraints of the nodes left and applies those of
the nodes entered, from their common ancestor, through the model state part.
A cut stays in the master for every node, so it must be valid everywhere.

**Invariants:** a column generated at one node stays in the master for every
node, and gets its coefficient in a node's branching constraints when that
node is entered. A node's bound is never weaker than its parent's. The
workspace serves a single search, whose last branching constraints stay in
the master. The
evaluator runs the [cut-and-column loop](../algorithms/cut_separation.md),
then the [heuristics](../algorithms/primal_heuristics.md), and branches with
the [branching strategy](../algorithms/branching.md).

#### Columns in the branching rows

The pricing assumes that each branching constraint of the node has the
coefficient of every column in the pool. Columns are generated while a
constraint is in the master and while it is not, so its row is completed when a
node is entered:

- **In the master**, the row gets the coefficient of each new column when the
  column is inserted.
- **When the row leaves the master**, it is deleted, and new columns no longer
  get a coefficient in it.
- **When it comes back**, it is re-created from the terms saved when the
  constraint was created. Every column generated since the *creation* is looked
  at, not only those generated since the row left.

The model state part keeps, for each row in the master, the number of columns it
covers: the row has the coefficients of at least the first ``n`` columns of the
pool, in their order of arrival. Entering a node looks at the columns after the
first ``n``, then sets ``n`` to the size of the pool. For one constraint:

| Moment | Pool | ``n`` | Columns looked at |
|:---|---:|---:|:---|
| the constraint is created, when a node is branched | 100 | – | – |
| its node is entered | 100 | 100 | none |
| column generation adds 20 columns | 120 | 100 | – |
| a child is entered, the row stays | 120 | 120 | 101 to 120, already set |
| the row leaves, 30 columns are generated elsewhere | 150 | – | – |
| the row comes back | 150 | 150 | 101 to 150 |

**Invariant:** ``n`` is never too high. Inserting a column does not change it, so
some coefficients are set twice, which is harmless. If ``n`` were too high, a
coefficient would be missing without any error.

### The MOI optimizer

`Vertigo.Optimizer` owns the workspace of a branch-cut-and-price or of a column
generation, and translates its result to your variables. JuMP hands it the
original model at `optimize!`; it copies nothing, since the decomposition
already holds the data.

It reads the output of both algorithms through the same functions of
`Vertigo.ColGen`, so it does not depend on the fields of either. They are not
exported:

| Function | Result |
|:---|:---|
| `best_integer_solution(output)` | the best integer solution, or `nothing` |
| `best_dual_bound(output)` | the best dual bound, infinite if there is none |
| `explored_node_count(output)` | the number of nodes, 0 for column generation alone |
| `moi_termination_status(output)` | the status of the model, as MOI defines it |

**Invariant:** the decomposition and the original model describe the same
problem. `@dantzig_wolfe` records a fingerprint of the model, and `optimize!`
throws if the model no longer matches it.

## Extension points

| To change | Extend | Public? | Recipe |
|:---|:---|:---|:---|
| how a subproblem is priced | a function given to `set_pricer!` | yes | [tutorial](../generated/05_custom_pricer.md) |
| which cuts are added | a function or a callable struct given as `separator` | yes | [A separator with a state](@ref) |
| which node is explored next | a subtype of `Vertigo.TreeSearch.AbstractSearchStrategy` | no | [A search strategy](@ref) |
| how the decomposition is built | the builder | yes | [Build a decomposition by hand](@ref) |
| which variable is branched on | a subtype of `Vertigo.Branching.AbstractBranchingStrategy` | no | none: its method receives the internal workspace, and projecting the master solution on your variables needs internal functions |
