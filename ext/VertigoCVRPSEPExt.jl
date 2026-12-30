# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

module VertigoCVRPSEPExt

using CVRPSEP_jll: libcvrpsep

using Vertigo.Separators: Separators, CVRPSEPSeparator, EdgeCut, FLOW_INTEGRALITY_TOL,
    ROUNDED_CAPACITY, FRAMED_CAPACITY, STRENGTHENED_COMB

# ── Lists of constraints ──────────────────────────────────────────────────────

# CnstrRecord and CnstrMgrRecord of cnstrmgr.h.
struct CConstraint
    type::Cint
    key::Cint
    int_size::Cint
    int_list::Ptr{Cint}
    ext_size::Cint
    ext_list::Ptr{Cint}
    c_size::Cint
    c_list::Ptr{Cint}
    coefficients::Ptr{Cdouble}
    a::Cint
    b::Cint
    l::Cint
    rhs::Cdouble
    branch_level::Cint
    global_number::Cint
end

struct CConstraintList
    constraints::Ptr{Ptr{CConstraint}}
    dim::Cint
    size::Cint
end

# Call `f` with two empty lists: the cuts already known, which stays empty, and
# the new ones.
function _with_constraint_lists(f)
    known, new = Ref{Ptr{CConstraintList}}(C_NULL), Ref{Ptr{CConstraintList}}(C_NULL)
    try
        for list in (known, new)
            @ccall libcvrpsep.CMGR_CreateCMgr(list::Ptr{Ptr{CConstraintList}}, 100::Cint)::Cvoid
        end
        return f(known[], new[])
    finally
        for list in (known, new)
            @ccall libcvrpsep.CMGR_FreeMemCMgr(list::Ptr{Ptr{CConstraintList}})::Cvoid
        end
    end
end

# The lists of CVRPSEP start at index 1 in C.
_copy_list(list, size) = [Int(unsafe_load(list, k + 1)) for k in 1:size]

# ── Vertices ──────────────────────────────────────────────────────────────────

# CVRPSEP numbers the n customers from 1 and the depot n + 1.
function _to_cvrpsep(v, depot, n)
    if v == depot
        return n + 1
    end
    return v < depot ? v : v - 1
end

function _from_cvrpsep(j, depot, n)
    if j == n + 1
        return depot
    end
    return j < depot ? j : j + 1
end

# ── Separation ────────────────────────────────────────────────────────────────

const MIN_FLOW = 1e-6
const MAX_CUTS = 50          # per call
const FCI_TREE_NODES = 10    # search tree of the framed capacity separation

function Separators.find_edge_cuts(separator::CVRPSEPSeparator, flows)
    depot, Q = separator.depot, separator.capacity
    n = length(separator.demand) - 1
    # Sorted, so that the cuts do not depend on the order of a dictionary.
    edges = sort!([edge for (edge, flow) in flows if flow > MIN_FLOW])
    m = length(edges)
    # The first entry of each vector is not read.
    d = Cint[0; [separator.demand[_from_cvrpsep(j, depot, n)] for j in 1:n]]
    tail = Cint[0; [_to_cvrpsep(u, depot, n) for (u, _) in edges]]
    head = Cint[0; [_to_cvrpsep(v, depot, n) for (_, v) in edges]]
    x = Cdouble[0; [flows[edge] for edge in edges]]
    violation = Ref{Cdouble}(0)

    return _with_constraint_lists() do known, new
        if separator.inequality == ROUNDED_CAPACITY
            is_solution = Ref{Cchar}(0)
            @ccall libcvrpsep.CAPSEP_SeparateCapCuts(
                n::Cint, d::Ptr{Cint}, Q::Cint, m::Cint, tail::Ptr{Cint}, head::Ptr{Cint},
                x::Ptr{Cdouble}, known::Ptr{CConstraintList}, MAX_CUTS::Cint,
                FLOW_INTEGRALITY_TOL::Cdouble, is_solution::Ptr{Cchar},
                violation::Ptr{Cdouble}, new::Ptr{CConstraintList}
            )::Cvoid
        elseif separator.inequality == FRAMED_CAPACITY
            @ccall libcvrpsep.FCISEP_SeparateFCIs(
                n::Cint, d::Ptr{Cint}, Q::Cint, m::Cint, tail::Ptr{Cint}, head::Ptr{Cint},
                x::Ptr{Cdouble}, known::Ptr{CConstraintList}, FCI_TREE_NODES::Cint,
                MAX_CUTS::Cint, violation::Ptr{Cdouble}, new::Ptr{CConstraintList}
            )::Cvoid
        elseif separator.inequality == STRENGTHENED_COMB
            @ccall libcvrpsep.COMBSEP_SeparateCombs(
                n::Cint, d::Ptr{Cint}, Q::Cint, separator.min_load::Cint, m::Cint,
                tail::Ptr{Cint}, head::Ptr{Cint}, x::Ptr{Cdouble}, MAX_CUTS::Cint,
                violation::Ptr{Cdouble}, new::Ptr{CConstraintList}
            )::Cvoid
        else
            @ccall libcvrpsep.MSTARSEP_SeparateMultiStarCuts(
                n::Cint, d::Ptr{Cint}, Q::Cint, m::Cint, tail::Ptr{Cint}, head::Ptr{Cint},
                x::Ptr{Cdouble}, known::Ptr{CConstraintList}, MAX_CUTS::Cint,
                violation::Ptr{Cdouble}, new::Ptr{CConstraintList}
            )::Cvoid
        end
        return _read_cuts(unsafe_load(new), separator.inequality, j -> _from_cvrpsep(j, depot, n))
    end
end

function _read_cuts(list::CConstraintList, inequality, to_vertex)
    cuts = EdgeCut[]
    for k in 1:list.size
        constraint = unsafe_load(unsafe_load(list.constraints, k))
        # CVRPSEP can return the capacity cut of an empty set, x(S : S) <= -1.
        # Nothing satisfies it.
        if constraint.int_size > 0
            push!(cuts, _read_cut(constraint, inequality, to_vertex))
        end
    end
    return cuts
end

function _read_cut(c::CConstraint, inequality, to_vertex)
    vertices(list) = BitSet(to_vertex(j) for j in list)
    int_list, ext_list = _copy_list(c.int_list, c.int_size), _copy_list(c.ext_list, c.ext_size)
    S = vertices(int_list)
    if inequality == ROUNDED_CAPACITY
        # Stored as x(S : S) <= |S| - k. The degrees are 2: x(δ(S)) = 2|S| - 2x(S : S).
        return EdgeCut([S], 2 * (length(S) - c.rhs))
    elseif inequality == FRAMED_CAPACITY
        # S is the union of the parts, one after the other; `ext_list` has their sizes.
        stops = cumsum(ext_list)
        parts = [vertices(int_list[(stop-size+1):stop]) for (stop, size) in zip(stops, ext_list)]
        return EdgeCut([[S]; parts], c.rhs)
    elseif inequality == STRENGTHENED_COMB
        # S is the handle. `ext_list` starts with the position of each tooth in it.
        starts = ext_list[1:c.key]
        stops = [starts[2:end] .- 1; length(ext_list)]
        teeth = [vertices(ext_list[i:j]) for (i, j) in zip(starts, stops)]
        return EdgeCut([[S]; teeth], c.rhs)
    end
    connectors = vertices(_copy_list(c.c_list, c.c_size))
    return EdgeCut([S], c.b, c.a, connectors, vertices(ext_list), c.l)
end

end # module VertigoCVRPSEPExt
