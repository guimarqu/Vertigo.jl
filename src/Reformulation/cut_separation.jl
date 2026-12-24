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
    SeparationNode{X}

The node of the search tree where a separator is called: the second argument
that a separator receives.

# Fields
- `depth`: depth in the tree, 0 at the root.
- `number`: position in the order of exploration, 1 at the root.
- `branching`: the branching constraints of the node and of its ancestors, the
  oldest first, as `original variable => set` pairs. The set is a `LessThan` or
  a `GreaterThan`.
"""
struct SeparationNode{X}
    depth::Int
    number::Int
    branching::Vector{Pair{X,Union{MOI.LessThan{Float64},MOI.GreaterThan{Float64}}}}
end
