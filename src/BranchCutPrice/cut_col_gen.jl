# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    CutColGenContext

Parameters for the cut-and-column-generation loop at each node.
`max_rounds = 0` means column generation only (no cut separation).
"""
struct CutColGenContext
    max_rounds::Int
    min_cuts::Int
    min_gap_improvement::Float64
end

_has_no_more_columns(status::ColGen.ColGenStatus) =
    status == ColGen.optimal || status == ColGen.weak_dual_bound

# Relative move of the master LP value. Any move from 0 is infinite.
function _relative_improvement(previous_lp, lp)
    if iszero(previous_lp)
        return iszero(lp) ? 0.0 : Inf
    end
    return abs(lp - previous_lp) / abs(previous_lp)
end

function _is_useful_round(ctx::CutColGenContext, nb_cuts, previous_lp, lp)
    return nb_cuts >= ctx.min_cuts &&
        _relative_improvement(previous_lp, lp) >= ctx.min_gap_improvement
end

"""
    _master_lp_obj(output) -> Float64

Extract master LP objective from CG output, or `Inf` if
unavailable.
"""
function _master_lp_obj(
    output::ColGen.ColGenOutput
)::Float64
    isnothing(output.master_lp_obj) && return Inf
    return output.master_lp_obj
end
