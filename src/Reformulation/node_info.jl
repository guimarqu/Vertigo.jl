# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    NodeInfo{X}

The node of the search tree where a cut separator or a primal heuristic is
called: the second argument that both receive.

# Fields
- `depth`: depth in the tree, 0 at the root.
- `number`: position in the order of exploration, 1 at the root.
- `branching`: the branching constraints of the node and of its ancestors, the
  oldest first, as `original variable => set` pairs. The set is a `LessThan` or
  a `GreaterThan`.
"""
struct NodeInfo{X}
    depth::Int
    number::Int
    branching::Vector{Pair{X,Union{MOI.LessThan{Float64},MOI.GreaterThan{Float64}}}}
end
