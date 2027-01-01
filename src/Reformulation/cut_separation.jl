# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    SeparatedCut{X}

A robust cut expressed as a linear function of original variables.
`X` is the original variable key type (matching `DWReformulation{X}`).

# Fields
- `coefficients`: mapping from original variable to coefficient.
- `set`: constraint set (`LessThan`, `GreaterThan`, or `EqualTo`).
"""
struct SeparatedCut{X}
    coefficients::Dict{X,Float64}
    set::Union{
        MOI.LessThan{Float64},
        MOI.GreaterThan{Float64},
        MOI.EqualTo{Float64}
    }
end

"""
    non_robust_cut_coefficient(cut, view) -> Real

Return the coefficient of a column in `cut`, a non-robust cut of a type of yours.

Inputs:
- `cut`: an object of your type
- `view`: what `column_repr_for_non_robust_cut` returned for the column and the
  type of `cut`

Define one method for each type of cut. The coefficient of an empty column must
be 0.
"""
function non_robust_cut_coefficient end
