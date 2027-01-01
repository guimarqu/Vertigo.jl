# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    OracleQuery

What a pricing function set with [`set_pricer!`](@ref) receives.

Fields:
- `costs`: the reduced cost of each variable, in the order given to
  `set_pricer!`
- `sense`: `MOI.MIN_SENSE` or `MOI.MAX_SENSE`

With non-robust cuts, `Vertigo.active_cuts` gives those to charge.
"""
struct OracleQuery
    costs::Vector{Float64}
    sense::MOI.OptimizationSense
    # Each declared type C => Vector{Tuple{C,Float64}}, read with `active_cuts`.
    cuts::Dict{DataType,Any}
end

OracleQuery(costs, sense) = OracleQuery(costs, sense, Dict{DataType,Any}())

"""
    active_cuts(query, CutType) -> Vector{Tuple{CutType,Float64}}

Return the non-robust cuts of type `CutType` with a nonzero dual, each with its
dual. A solution pays, on top of the costs of its variables, minus the dual of
each cut times its coefficient in the cut.

The subproblems share the vector: do not modify it. Throws an `ArgumentError` if
no family of cuts has declared `CutType`.
"""
function active_cuts(query::OracleQuery, ::Type{C}) where {C}
    if !haskey(query.cuts, C)
        throw(ArgumentError("No family of cuts has declared the type $C."))
    end
    return query.cuts[C]::Vector{Tuple{C,Float64}}
end

"""
    OracleAnswer(solutions, bound)

What a pricing function set with [`set_pricer!`](@ref) returns.

Fields:
- `solutions`: the solutions found, each a vector of pairs `i => value`, where
  `i` is the position of the variable in `query.costs`; a variable not listed is
  at zero, and none is listed twice. They can also have a type of yours with a
  method of `Vertigo.sparse_solution`; they must then not change before
  the next iteration
- `bound`: a bound on `sum(query.costs .* x)` valid for every solution `x` of
  the subproblem: a lower bound in minimization, an upper bound in
  maximization. With non-robust cuts, `x` also pays minus their duals times its
  coefficients, and the bound must include it

In minimization (swap the infinities in maximization):

| `solutions` | `bound` | Meaning |
|---|---|---|
| some | finite | the bound is proved |
| some | `-Inf` | no bound is known, for instance after a heuristic |
| none | finite | nothing worth returning, and the bound proves it |
| none | `Inf` | the subproblem is infeasible |
| none | `-Inf` | `ArgumentError`: column generation would stop without a proof |

The pricing must end exact: when no solution improves, only a bound equal to the
value of the best one proves that no column is missing. With a weaker bound, the
result stays valid but branch-and-price can end with `WEAK_DUAL_BOUND`. A bound
that one of `solutions` beats is wrong, and throws an `ArgumentError`.
"""
struct OracleAnswer{S}
    solutions::Vector{S}
    bound::Float64
end

function OracleAnswer(solutions::AbstractVector{S}, bound) where {S}
    return OracleAnswer{S}(solutions, bound)
end

"""
    pricer_reduced_cost(solution) -> Union{Nothing,Float64}

Return the value the pricer found for `solution`: the costs of its variables,
minus the dual of each non-robust cut times its coefficient. It holds neither the
fixed cost nor the convexity duals.

`nothing`, the default, lets Vertigo compute it. With a value, Vertigo reads
nothing else from a solution that does not improve.
"""
pricer_reduced_cost(_solution) = nothing

"""
    sparse_solution(solution) -> Vector{Pair{Int,Float64}}

Return the pairs `i => value` of `solution`, where `i` is the position of the
variable in `query.costs`. A variable not listed is at zero, and none is listed
twice.

Define a method for each type of solution that is not already a vector of pairs.
"""
sparse_solution(pairs::AbstractVector) = convert(Vector{Pair{Int,Float64}}, pairs)

"""
    column_repr_for_non_robust_cut(CutType, solution)

Return what [`non_robust_cut_coefficient`](@ref) reads the coefficients of
`solution` from, for every cut of type `CutType`. It can be of any type.

Define a method for each pair of a type of cut and a type of solution. Vertigo
calls it at most once per solution and keeps the result, which must not change
afterwards.
"""
function column_repr_for_non_robust_cut end

# Stands in for the model of a subproblem: column generation writes the reduced
# costs into it, and `solve` answers for the solver.
struct OraclePricer{F}
    solve::F
    variables::Vector{MOI.VariableIndex}
    position::Dict{MOI.VariableIndex,Int}    # of each variable in `variables`
    costs::Vector{Float64}                   # current reduced costs
end

"""
    set_pricer!(solve, decomp, variables)

Price the subproblem that owns `variables` with the function `solve` instead of
its model.

Inputs:
- `solve`: takes an [`OracleQuery`](@ref) and returns an [`OracleAnswer`](@ref)
- `decomp`: the decomposition, modified in place
- `variables`: every original variable of one subproblem, each once; their
  order is the one of the costs `solve` receives, and gives the positions used in
  the solutions it returns

Throws an `ArgumentError` if `variables` are not exactly the variables of one
subproblem.

`solve` replaces the whole subproblem: it enforces every constraint, including
those written in the model, which nothing checks afterwards. It may return
solutions of a relaxation only if no integer solution of the master can use one
that is infeasible. Return the best solution found even if it does not look
improving: smoothing and the subgradient phase read it.

The costs hold no fixed cost and no convexity dual, which Vertigo adds itself.
To see the whole reduced cost of a column, declare a setup variable with
`setup(k)`: its cost then includes the convexity duals.

```julia
decomp, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    cover[_] => master()
end

for k in machines
    set_pricer!(decomp, [x[k, j] for j in jobs]) do query
        taken, value = solve_machine(k, query.costs)
        return OracleAnswer([[j => 1.0 for j in taken]], value)
    end
end
```
"""
function set_pricer!(solve, decomp::AbstractDecomposition, variables)
    sp_id, sp_variables = _locate_subproblem(decomp, variables)
    position = Dict(var => i for (i, var) in enumerate(sp_variables))
    pricer = OraclePricer(solve, sp_variables, position, zeros(length(sp_variables)))
    return set_pricer!(decomp, sp_id, pricer)
end

# The subproblem that owns `variables`, and its variables in the same order.
function _locate_subproblem(decomp, variables)
    sp_ids = Set{PricingSubproblemId}()
    sp_variables = MOI.VariableIndex[]
    for var in variables
        location = mapped_subproblem_var(decomp, var)
        if isnothing(location)
            throw(ArgumentError("set_pricer!: $var is not a subproblem variable."))
        end
        sp_id, sp_variable = location
        push!(sp_ids, sp_id)
        push!(sp_variables, sp_variable)
    end
    if length(sp_ids) != 1
        throw(ArgumentError(
            "set_pricer!: the variables must belong to one subproblem, " *
            "they belong to $(length(sp_ids))."
        ))
    end
    sp_id = only(sp_ids)
    if !allunique(sp_variables)
        throw(ArgumentError("set_pricer!: a variable is listed twice."))
    end
    missing_variables = setdiff(subproblem_variables(decomp, sp_id), sp_variables)
    if !isempty(missing_variables)
        names = [mapped_original_var(decomp, sp_id, var) for var in missing_variables]
        throw(ArgumentError(
            "set_pricer!: variables of the subproblem are missing: $(join(names, ", "))."
        ))
    end
    return sp_id, sp_variables
end

function MOI.set(
    pricer::OraclePricer, ::MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}},
    objective::MOI.ScalarAffineFunction{Float64}
)
    return _write_costs!(pricer, objective)
end

# Only such a pricer receives the non-robust cuts.
is_priced_by_function(decomp, sp_id) = sp_model(decomp, sp_id) isa OraclePricer

function get_pricing_subprob_optimizer(::ExactStage, sp::PricingSubproblem{<:OraclePricer})
    return moi_pricing_sp(sp)
end

function optimize_pricing_problem!(
    ws::ColGenWorkspace, sp_id, ::PricingSubproblem{<:OraclePricer},
    pricer::OraclePricer, _mast_dual_sol, _stab_changes_mast_dual_sol
)
    minimize = is_minimization(ws)
    sense = minimize ? MOI.MIN_SENSE : MOI.MAX_SENSE
    # A copy: `solve` may work in place on the costs it receives.
    answer = pricer.solve(OracleQuery(copy(pricer.costs), sense, ws.priced_cuts))

    if isempty(answer.solutions)
        return _pricing_without_solution(sp_id, answer.bound, minimize)
    end
    columns = [
        _oracle_column(sp_id, pricer, ws.priced_cuts, solution)
        for solution in answer.solutions
    ]
    best = minimize ? minimum : maximum
    value = best(column.value for column in columns)
    _check_bound(sp_id, answer.bound, value, minimize)
    return PricingSolution(false, false, value, answer.bound, columns)
end

# Distance from which two values of the pricer disagree, relative to the size of
# the terms they sum.
const PRICER_VALUE_RTOL = 1e-6

function _check_bound(sp_id, bound, value, minimize)
    excess = minimize ? bound - value : value - bound
    if excess > PRICER_VALUE_RTOL * max(1.0, abs(value))
        throw(ArgumentError(
            "The pricer of subproblem $sp_id returned the bound $bound and a " *
            "solution of value $value: the bound is not valid."
        ))
    end
    return nothing
end

function _pricing_without_solution(sp_id, bound, minimize)
    if bound == (minimize ? -Inf : Inf)
        throw(ArgumentError(
            "The pricer of subproblem $sp_id returned neither a solution nor a " *
            "bound: column generation cannot tell whether it has converged."
        ))
    end
    # The optimum over no solution: the subproblem is infeasible.
    is_infeasible = bound == (minimize ? Inf : -Inf)
    return PricingSolution(is_infeasible, false, bound, bound, PricingPrimalSolution[])
end

# The object a pricer returned, with what gives its value. `pricer` and `cuts`
# describe the pricing that returned it only until the next one.
struct OracleSolution{S,P<:OraclePricer}
    pricer::P
    cuts::Dict{DataType,Any}
    solution::S
end

function _oracle_column(sp_id, pricer, cuts, solution)
    source = OracleSolution(pricer, cuts, solution)
    reduced_cost = pricer_reduced_cost(solution)
    if !isnothing(reduced_cost)
        return PricingPrimalSolution(sp_id, reduced_cost, nothing, source)
    end
    pairs = _solution_pairs(sp_id, solution)
    # The value needs no other view: `load_solution!` adds them to a column that
    # enters the master.
    cut_views = _cut_views(solution, (C for (C, priced) in cuts if !isempty(priced)))
    value, _ = _value_and_scale(source, pairs, cut_views)
    return PricingPrimalSolution(
        sp_id, value, _sp_solution(sp_id, value, pricer, pairs, cut_views), source
    )
end

function load_solution!(column::PricingPrimalSolution, source::OracleSolution)
    if isnothing(column.solution)
        sp_id = column.sp_id
        pairs = _solution_pairs(sp_id, source.solution)
        cut_views = _cut_views(source.solution, keys(source.cuts))
        value, scale = _value_and_scale(source, pairs, cut_views)
        if abs(value - column.value) > PRICER_VALUE_RTOL * max(1.0, scale)
            throw(ArgumentError(
                "The pricer of subproblem $sp_id gave the reduced cost " *
                "$(column.value) to a solution worth $value with its costs and " *
                "the duals of the non-robust cuts."
            ))
        end
        column.solution = _sp_solution(
            sp_id, column.value, source.pricer, pairs, cut_views
        )
    else
        for cut_type in keys(source.cuts)
            get!(column.solution.cut_views, cut_type) do
                column_repr_for_non_robust_cut(cut_type, source.solution)
            end
        end
    end
    return column.solution
end

function _solution_pairs(sp_id, solution)
    pairs = sparse_solution(solution)
    if !allunique(first.(pairs))
        throw(ArgumentError(
            "The pricer of subproblem $sp_id returned a solution that lists a " *
            "variable twice."
        ))
    end
    return pairs
end

function _cut_views(solution, cut_types)
    return Dict{DataType,Any}(
        cut_type => column_repr_for_non_robust_cut(cut_type, solution)
        for cut_type in cut_types
    )
end

function _sp_solution(sp_id, value, pricer, pairs, cut_views)
    entries = [(pricer.variables[i], v) for (i, v) in pairs]
    return _SpSolution(sp_id, value, entries, cut_views)
end

# The value of a solution, and the sum of the absolute values of its terms.
function _value_and_scale(source::OracleSolution, pairs, cut_views)
    costs = source.pricer.costs
    value = sum(costs[i] * v for (i, v) in pairs; init = 0.0)
    scale = sum(abs(costs[i] * v) for (i, v) in pairs; init = 0.0)
    for (cut_type, priced) in source.cuts
        if !isempty(priced)
            cuts_value, cuts_scale = _cuts_value_and_scale(priced, cut_views[cut_type])
            value -= cuts_value
            scale += cuts_scale
        end
    end
    return value, scale
end

# Called once per type of cut: inside, the types of the cut and the view are known.
function _cuts_value_and_scale(priced, view)
    value = 0.0
    scale = 0.0
    for (cut, σ) in priced
        term = σ * non_robust_cut_coefficient(cut, view)
        value += term
        scale += abs(term)
    end
    return value, scale
end
