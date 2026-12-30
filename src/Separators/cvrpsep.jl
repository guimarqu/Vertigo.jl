# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    CVRPSEPInequality

The inequalities that a [`CVRPSEPSeparator`](@ref) can separate, from Lysgaard,
Letchford and Eglese (2004), *Mathematical Programming* 100.

- `ROUNDED_CAPACITY`: the vehicles needed to carry the demand of a set of
  customers must enter and leave it.
- `FRAMED_CAPACITY`: the same on a set and on the parts of a partition of it,
  together.
- `STRENGTHENED_COMB`: a set, the handle, and others that overlap it, the teeth.
- `MULTISTAR`: a capacity cut that also counts the edges to customers near the
  set. The homogeneous kind.
"""
@enum CVRPSEPInequality ROUNDED_CAPACITY FRAMED_CAPACITY STRENGTHENED_COMB MULTISTAR

"""
    CVRPSEPSeparator(
        inequality, edge_of, demand, capacity; depot = 1, max_routes = nothing
    )

A cut separator for vehicle routing, to give to a `CutFamily`. The cuts
are found by the [CVRPSEP](https://econ.au.dk/research/researcher-websites/jens-lysgaard/cvrpsep/)
library, which is loaded with `using CVRPSEP_jll`. The separation is heuristic.

The cuts are valid when every customer is visited exactly once, by a route that
starts and ends at the depot and carries at most `capacity`. Nothing checks it.

Inputs:
- `inequality`: a [`CVRPSEPInequality`](@ref)
- `edge_of`: maps each variable that counts the uses of an edge or of an arc to
  its two ends `(i, j)`. Variables with the same ends are added up: both
  directions, several vehicles.
- `demand`: demand of each vertex, an integer from 1 to `capacity`. The vertices
  are the indices of this vector, and the entry of the depot is not read.
- `capacity`: capacity of a vehicle, an integer
- `depot`: index of the depot
- `max_routes`: upper bound on the number of routes, if there is one. Only
  `STRENGTHENED_COMB` uses it, to find more cuts.

Invalid data, or a missing `using CVRPSEP_jll`, throw an `ArgumentError`.

# Examples

A route that carries 12 with a capacity of 10: the two customers need two
vehicles, so four edges.

```jldoctest
julia> using CVRPSEP_jll

julia> edge_of = Dict(:out => (1, 2), :between => (2, 3), :back => (3, 1));

julia> separator = CVRPSEPSeparator(Vertigo.ROUNDED_CAPACITY, edge_of, [0, 6, 6], 10);

julia> route = Dict(:out => 1.0, :between => 1.0, :back => 1.0);

julia> cut = only(separator(route, Vertigo.NodeInfo{Symbol}(0, 1, [])));

julia> sort(collect(cut.coefficients))
2-element Vector{Pair{Symbol, Float64}}:
 :back => 1.0
  :out => 1.0

julia> cut.set
MathOptInterface.GreaterThan{Float64}(4.0)
```
"""
struct CVRPSEPSeparator{X}
    inequality::CVRPSEPInequality
    edge_of::Dict{X,Tuple{Int,Int}}    # the smaller end first
    demand::Vector{Int}
    capacity::Int
    depot::Int
    min_load::Int                      # that every route carries
end

function CVRPSEPSeparator(
    inequality::CVRPSEPInequality, edge_of, demand, capacity;
    depot = 1, max_routes = nothing
)
    if isnothing(Base.get_extension(parentmodule(Separators), :VertigoCVRPSEPExt))
        throw(ArgumentError("CVRPSEPSeparator needs the CVRPSEP library: run `using CVRPSEP_jll`."))
    end
    if !(depot in eachindex(demand))
        throw(ArgumentError("CVRPSEPSeparator: the depot $depot has no entry in the demands."))
    end
    for i in eachindex(demand)
        if i != depot && !(isinteger(demand[i]) && 1 <= demand[i] <= capacity)
            throw(ArgumentError(
                "CVRPSEPSeparator: the demand of customer $i must be an integer from 1 to " *
                "the capacity $capacity, got $(demand[i])."
            ))
        end
    end
    for (var, (i, j)) in edge_of
        if i == j || !(i in eachindex(demand) && j in eachindex(demand))
            throw(ArgumentError("CVRPSEPSeparator: $var has the ends ($i, $j), which are not an edge."))
        end
    end
    integer_demand = [i == depot ? 0 : Int(demand[i]) for i in eachindex(demand)]
    # The other routes carry at most `capacity` each.
    min_load = isnothing(max_routes) ? 0 :
        max(0, sum(integer_demand) - (max_routes - 1) * Int(capacity))
    return CVRPSEPSeparator(
        inequality, Dict(var => minmax(ends...) for (var, ends) in edge_of),
        integer_demand, Int(capacity), depot, min_load
    )
end

# A cut on the edge flows x, where δ(S) is the edges with one end in S and (C : T)
# those between C and T:
#     b Σ_S x(δ(S)) - a x(C : T) >= rhs
struct EdgeCut
    sets::Vector{BitSet}     # the sets S
    b::Float64
    a::Float64               # 0 except for the multistars
    connectors::BitSet       # C
    satellites::BitSet       # T
    rhs::Float64
end

EdgeCut(sets, rhs) = EdgeCut(sets, 1.0, 0.0, BitSet(), BitSet(), rhs)

function _edge_coefficient(cut::EdgeCut, (u, v))
    crossed = count(S -> (u in S) != (v in S), cut.sets)
    is_connection = (u in cut.connectors && v in cut.satellites) ||
        (v in cut.connectors && u in cut.satellites)
    return cut.b * crossed - (is_connection ? cut.a : 0.0)
end

function _separated_cut(cut::EdgeCut, edge_of::Dict{X}) where {X}
    coefficients = Dict{X,Float64}()
    for (var, edge) in edge_of
        coefficient = _edge_coefficient(cut, edge)
        if !iszero(coefficient)
            coefficients[var] = coefficient
        end
    end
    return SeparatedCut{X}(coefficients, MOI.GreaterThan(cut.rhs))
end

function _edge_flows(edge_of, values)
    flows = Dict{Tuple{Int,Int},Float64}()
    for (var, edge) in edge_of
        flows[edge] = get(flows, edge, 0.0) + get(values, var, 0.0)
    end
    return flows
end

# Below this distance to an integer, a flow is integral: the value CVRPSEP is
# called with.
const FLOW_INTEGRALITY_TOL = 1e-4

_is_integral(flows) =
    all(flow -> abs(flow - round(flow)) <= FLOW_INTEGRALITY_TOL, values(flows))

# The `EdgeCut`s that CVRPSEP finds. The method is in the extension.
function find_edge_cuts end

function (separator::CVRPSEPSeparator{X})(values, _node) where {X}
    flows = _edge_flows(separator.edge_of, values)
    # Integral flows are routes, or break a capacity cut. The other separations
    # of CVRPSEP are not made for them.
    if separator.inequality != ROUNDED_CAPACITY && _is_integral(flows)
        return SeparatedCut{X}[]
    end
    return [_separated_cut(cut, separator.edge_of) for cut in find_edge_cuts(separator, flows)]
end
