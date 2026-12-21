# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

module VertigoHiGHSExt

import HiGHS
using MathOptInterface
const MOI = MathOptInterface

using Vertigo: Branching, ColGen, DML

# ── Decomposition ─────────────────────────────────────────────────────────────

function DML._solver_parameters(optimizer::HiGHS.Optimizer)
    return Pair{MOI.AbstractOptimizerAttribute,Any}[
        MOI.RawOptimizerAttribute(name) => value
        for (name, value) in optimizer.options
    ]
end

# ── Column generation ─────────────────────────────────────────────────────────

function ColGen._choose_simplex_from_basis!(optimizer::HiGHS.Optimizer)
    if !haskey(optimizer.options, "simplex_strategy")
        MOI.set(optimizer, MOI.RawOptimizerAttribute("simplex_strategy"), 0)
    end
    return nothing
end

function ColGen._choose_exact_pricing!(optimizer::HiGHS.Optimizer)
    for gap in ("mip_rel_gap", "mip_abs_gap")
        if !haskey(optimizer.options, gap)
            MOI.set(optimizer, MOI.RawOptimizerAttribute(gap), 0.0)
        end
    end
    return nothing
end

# ── Basis of the master LP ────────────────────────────────────────────────────

function Branching.capture_basis(optimizer::HiGHS.Optimizer)
    columns = zeros(Cint, HiGHS.Highs_getNumCol(optimizer))
    rows = zeros(Cint, HiGHS.Highs_getNumRow(optimizer))
    status = HiGHS.Highs_getBasis(optimizer, columns, rows)
    # Before HiGHS.jl 1.29, the status is also OK for a basis that a deletion
    # made invalid.
    if status != HiGHS.kHighsStatusOk || !_is_complete_basis(columns, rows)
        return nothing
    end
    return Branching.LPBasis(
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

function Branching.restore_basis!(optimizer::HiGHS.Optimizer, basis::Branching.LPBasis)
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

end # module VertigoHiGHSExt
