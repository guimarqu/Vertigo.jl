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
    NonRobustCut(cut, set)

A cut whose coefficient depends on a whole solution of a subproblem, and not on
its variables one by one. A separator returns it like a [`SeparatedCut`](@ref).

Fields:
- `cut`: an object of a type of yours, which the pricer receives as it is. It
  must not change afterwards
- `set`: an `MOI.LessThan`, `MOI.GreaterThan` or `MOI.EqualTo`

[`non_robust_cut_coefficient`](@ref) gives the coefficients. The
`CutFamily` declares the type of `cut` as its `cut_type`.
"""
struct NonRobustCut{C}
    cut::C
    set::Union{
        MOI.LessThan{Float64},
        MOI.GreaterThan{Float64},
        MOI.EqualTo{Float64}
    }
end

"""
    non_robust_cut_coefficient(cut, view) -> Real

Return the coefficient of a column in `cut`, the object of a
[`NonRobustCut`](@ref).

Inputs:
- `cut`: an object of your type
- `view`: what `Vertigo.column_repr_for_non_robust_cut` returned for the
  column and the type of `cut`

Define one method for each type of cut. The coefficient of an empty column must
be 0.
"""
function non_robust_cut_coefficient end
