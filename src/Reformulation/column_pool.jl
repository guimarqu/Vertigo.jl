# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    ColumnRecord

A column stored in the pool. `original_cost` is the column's cost in the
master's original objective.
"""
struct ColumnRecord
    sp_id::PricingSubproblemId
    solution::_SpSolution
    original_cost::Float64
end

"""
    column_sp_id(column) -> PricingSubproblemId

Return the id of the subproblem that generated `column`.
"""
column_sp_id(rec::ColumnRecord) = rec.sp_id

"""
    column_original_cost(column) -> Float64

Return the cost of `column` in the original objective: the fixed cost of its
subproblem plus the original costs of its variables times their values.
"""
column_original_cost(rec::ColumnRecord) = rec.original_cost

"""
    pricing_objective_value(column) -> Float64

Return the objective value the pricing subproblem reported for the solution of
`column`, under the reduced costs of the iteration that generated it. A column
made from a solution given by the user, which no pricing produced, has `0.0`.
"""
pricing_objective_value(rec::ColumnRecord) = rec.solution.obj_value

"""
    column_nonzero_entries(column) -> Vector{Tuple{MOI.VariableIndex,Float64}}

Return the `(subproblem variable, value)` pairs of `column`, with the zero values
left out, sorted by variable index.
"""
column_nonzero_entries(rec::ColumnRecord) = rec.solution.entries

"""
    ColumnPool

Triple-indexed column pool: by column variable, by subproblem, and by
fingerprint for O(1) dedup.

`cut_views` maps a type of non-robust cut and a type of view to the views of the
columns, a `Dict{MOI.VariableIndex,View}`: computing the coefficients of a cut in
all the columns then needs no dynamic call per column.
"""
mutable struct ColumnPool <: AbstractColumnPool
    by_column_var::Dict{_VI,ColumnRecord}
    by_subproblem::Dict{PricingSubproblemId,Vector{_VI}}
    fingerprints::Dict{PricingSubproblemId,Set{UInt64}}
    cut_views::Dict{Tuple{DataType,DataType},Any}
end

function ColumnPool()
    return ColumnPool(
        Dict{_VI,ColumnRecord}(),
        Dict{PricingSubproblemId,Vector{_VI}}(),
        Dict{PricingSubproblemId,Set{UInt64}}(),
        Dict{Tuple{DataType,DataType},Any}()
    )
end

"""
    record_column!(pool, col_var, sp_id, sol, original_cost)

Register a column in the pool, indexing it by column variable, subproblem,
and fingerprint, and its views by type of non-robust cut.
"""
function record_column!(
    pool::ColumnPool, col_var::_VI, sp_id::PricingSubproblemId,
    sol::_SpSolution, original_cost::Float64
)
    pool.by_column_var[col_var] = ColumnRecord(sp_id, sol, original_cost)
    sp_cols = get!(Vector{_VI}, pool.by_subproblem, sp_id)
    push!(sp_cols, col_var)
    fp_set = get!(Set{UInt64}, pool.fingerprints, sp_id)
    push!(fp_set, sol.fingerprint)
    for (cut_type, view) in sol.cut_views
        _record_cut_view!(pool, col_var, cut_type, view)
    end
    return nothing
end

function _record_cut_view!(pool, col_var, cut_type, view::V) where {V}
    views = get!(() -> Dict{_VI,V}(), pool.cut_views, (cut_type, V))::Dict{_VI,V}
    views[col_var] = view
    return nothing
end

"""
    cut_views_of_type(pool, CutType)

Iterate over the dictionaries from a column to its view for the non-robust cuts
of type `CutType`: one dictionary per type of view.
"""
function cut_views_of_type(pool::ColumnPool, cut_type)
    return (views for ((C, _), views) in pool.cut_views if C === cut_type)
end

"""
    get_column_solution(pool, col_var) -> _SpSolution or nothing

Return the subproblem solution associated with `col_var`, or `nothing`.
"""
function get_column_solution(pool::ColumnPool, col_var)
    record = get(pool.by_column_var, col_var, nothing)
    return isnothing(record) ? nothing : record.solution
end

"Return the subproblem id of the column associated with `col_var`."
get_column_sp_id(pool::ColumnPool, col_var) = column_sp_id(pool.by_column_var[col_var])

"Return the original cost of the column associated with `col_var`."
get_column_cost(pool::ColumnPool, col_var) = column_original_cost(pool.by_column_var[col_var])

"""
    columns(pool) -> iterator of (col_var, ColumnRecord)

Iterate over all columns in the pool.
"""
function columns(pool::ColumnPool)
    return pool.by_column_var
end

"""
    columns_for_subproblem(pool, sp_id) -> iterator of (col_var, ColumnRecord)

Iterate over columns belonging to subproblem `sp_id`.
"""
function columns_for_subproblem(pool::ColumnPool, sp_id::PricingSubproblemId)
    col_vars = get(pool.by_subproblem, sp_id, _VI[])
    return (
        (cv, pool.by_column_var[cv])
        for cv in col_vars
    )
end

"""
    has_column(pool, sp_id, sol) -> Bool

Check if a column with the same fingerprint already exists for `sp_id`.
"""
function has_column(pool::ColumnPool, sp_id, sol::_SpSolution)
    fp_set = get(pool.fingerprints, sp_id, nothing)
    isnothing(fp_set) && return false
    return sol.fingerprint in fp_set
end
