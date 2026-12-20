# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# MOI has no way to set a basis through a `CachingOptimizer` (#69), so these
# functions go down to the solver and call its C API.

"""
    LPBasis

Basis of the master LP: the HiGHS status of each column and row, by index of
the solver. Deleting a column or a row shifts positions, not indices.
"""
struct LPBasis
    column_status::Dict{MOI.VariableIndex,Cint}
    row_status::Dict{MOI.ConstraintIndex,Cint}
end

"""
    capture_basis(optimizer) -> Union{Nothing,LPBasis}

Return the current basis of the solver, or `nothing` if it has none or if the
solver is not HiGHS.
"""
capture_basis(_optimizer) = nothing

function capture_basis(optimizer::MOI.Utilities.CachingOptimizer)
    return capture_basis(optimizer.optimizer)
end

function capture_basis(optimizer::MOI.Bridges.LazyBridgeOptimizer)
    return capture_basis(optimizer.model)
end

function capture_basis(optimizer::HiGHS.Optimizer)
    columns = zeros(Cint, HiGHS.Highs_getNumCol(optimizer))
    rows = zeros(Cint, HiGHS.Highs_getNumRow(optimizer))
    status = HiGHS.Highs_getBasis(optimizer, columns, rows)
    # Before HiGHS.jl 1.29, the status is also OK for a basis that a deletion
    # made invalid.
    if status != HiGHS.kHighsStatusOk || !_is_complete_basis(columns, rows)
        return nothing
    end
    return LPBasis(
        Dict(
            x => columns[HiGHS.column(optimizer, x)+1]
            for x in MOI.get(optimizer, MOI.ListOfVariableIndices())
        ),
        Dict(
            c => rows[HiGHS.row(optimizer, c)+1]
            for c in _affine_constraints(optimizer)
        )
    )
end

"""
    restore_basis!(optimizer, basis) -> Bool

Make the next LP solve start from `basis`. Columns added since the capture are
nonbasic, added rows are basic.

Return `false` and leave the solver as it is when there is nothing to restore,
or when deletions left `basis` with the wrong number of basic variables.
"""
restore_basis!(_optimizer, _basis) = false

function restore_basis!(optimizer::MOI.Utilities.CachingOptimizer, basis::LPBasis)
    return restore_basis!(optimizer.optimizer, basis)
end

function restore_basis!(optimizer::MOI.Bridges.LazyBridgeOptimizer, basis::LPBasis)
    return restore_basis!(optimizer.model, basis)
end

function restore_basis!(optimizer::HiGHS.Optimizer, basis::LPBasis)
    nonbasic = Cint(HiGHS.kHighsBasisStatusLower)
    basic = Cint(HiGHS.kHighsBasisStatusBasic)
    columns = fill(nonbasic, HiGHS.Highs_getNumCol(optimizer))
    rows = fill(basic, HiGHS.Highs_getNumRow(optimizer))
    for x in MOI.get(optimizer, MOI.ListOfVariableIndices())
        columns[HiGHS.column(optimizer, x)+1] = get(basis.column_status, x, nonbasic)
    end
    for c in _affine_constraints(optimizer)
        rows[HiGHS.row(optimizer, c)+1] = get(basis.row_status, c, basic)
    end
    if !_is_complete_basis(columns, rows)
        return false
    end
    status = HiGHS.Highs_setBasis(optimizer, columns, rows)
    return status == HiGHS.kHighsStatusOk
end

# A basis has as many basic variables, structural or slack, as the LP has rows.
function _is_complete_basis(columns, rows)
    is_basic = ==(HiGHS.kHighsBasisStatusBasic)
    return count(is_basic, columns) + count(is_basic, rows) == length(rows)
end

function _affine_constraints(optimizer::HiGHS.Optimizer)
    constraints = MOI.ConstraintIndex[]
    for (F, S) in MOI.get(optimizer, MOI.ListOfConstraintTypesPresent())
        if F == MOI.ScalarAffineFunction{Float64}
            append!(constraints, MOI.get(optimizer, MOI.ListOfConstraintIndices{F,S}()))
        end
    end
    return constraints
end
