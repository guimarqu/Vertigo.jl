# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# MOI has no way to set a basis through a `CachingOptimizer` (#69), so these
# functions go down to the solver. The methods for HiGHS, which call its C API,
# are in ext/VertigoHiGHSExt.jl.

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
