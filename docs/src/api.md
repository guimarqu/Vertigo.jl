```@meta
CurrentModule = Vertigo
```

# API reference

`using Vertigo` brings in the names the tutorials use. The rest of the public
API is not exported: write it with the module, `Vertigo.run_col_gen`, or import
it by name, `using Vertigo: run_col_gen`.

The settings are on [Options](@ref): [`ColGenConfig`](@ref) and
[`BranchCutPriceConfig`](@ref). The optimizer to give JuMP,
[`Vertigo.Optimizer`](@ref), is on
[Branch-cut-and-price](@ref "Solving through JuMP").

## Decomposition of a JuMP model

```@docs
@dantzig_wolfe
identical
dantzig_wolfe_decomposition
dantzig_wolfe_subproblem
dantzig_wolfe_master
dantzig_wolfe_setup
```

## Pricing

```@docs
set_pricer!
KnapsackPricer
OracleQuery
OracleAnswer
```

## Cuts

```@docs
AbstractCutSeparator
separate
SeparatedCut
CustomCutSeparator
```

## Column generation

```@docs
run_col_gen
ColGenWorkspace
ColGenLoggerWorkspace
run_column_generation
ColGenOutput
ColGenStatus
optimal
master_infeasible
subproblem_infeasible
master_unbounded
weak_dual_bound
ip_pruned
iteration_limit
time_limit
WentgesSmoothing
NoStabilization
```

## Branch-and-price

```@docs
BranchCutPriceWorkspace
run_branch_and_price
BPOutput
BPStatus
BPEvaluator
TreeSearchLoggerContext
```

## Columns

```@docs
ColumnPool
columns
columns_for_subproblem
has_column
record_column!
column_sp_id
column_nonzero_entries
column_original_cost
pricing_objective_value
```

## Decomposition built by hand

See [Build a decomposition by hand](@ref) for these functions used together.

```@docs
PricingSubproblemId
DWReformulationBuilder
add_subproblem!
add_sp_variable!
add_setup_variable!
add_coupling_coefficient!
add_coupling_constraint!
add_mapping!
add_pure_master_variable!
add_pure_master_coupling!
add_pure_master_mapping!
build
DWReformulation
set_models!
TaggedCI
with_typed_ci
```

## Queries on a decomposition

```@docs
subproblem_ids
subproblem_variables
subproblem_variable_is_integer
subproblem_fixed_cost
convexity_bounds
has_setup_variable
coupling_constraints
coupling_coefficients
original_cost
is_minimization
pure_master_variables
pure_master_cost
pure_master_bounds
subproblem_id
solution_value
nonzero_entries
```

## Models of a decomposition

```@docs
master_model
sp_model
sp_models
convexity_ub_ci
convexity_lb_ci
has_convexity_ub
has_convexity_lb
convexity_ub_pairs
convexity_lb_pairs
```
