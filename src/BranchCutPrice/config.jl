# Copyright (c) 2026 Nablarise. All rights reserved.
# Originally created by: Guillaume Marques <guillaume@nablarise.com>
# Project: Vertigo.jl
# Date: 2026-04
# Generated with: Claude Opus 4.6
# SPDX-License-Identifier: MIT

"""
    BranchCutPriceConfig

Plain data holder for user-defined branch-cut-and-price parameters.
Cheap to construct, copy, and compare.

# Fields
- `colgen::ColGenConfig`: Column generation configuration applied to the
  internal `ColGenWorkspace` built from the decomposition (default:
  `ColGenConfig()`).
- `cg_log_level::Int`: CG-iteration logger verbosity. `0` uses a bare
  `ColGenWorkspace`; values `> 0` wrap it in a `ColGenLoggerWorkspace`
  with that level (default: `0`).
- `strategy`: Tree search strategy (default:
  `DualBoundBestFirstStrategy()`, the open node with the best bound first).
- `node_limit::Int`: Maximum nodes to explore (default: 10000).
- `max_relaxed_branching_rows::Int`: Number of branching constraints of other
  nodes that may stay in the master, without their bound (default: 100). A node
  that needs one again gets it back at once, with a better LP basis, but each of
  them makes the master LP larger. Above this number, those unused for the
  longest time are deleted, and built again if a node needs them. With 0, none
  is kept. A negative value throws an `ArgumentError`.
- `tol::Float64`: Numerical tolerance (default: 1e-6). A node is closed when
  its bound is within `tol` of the incumbent, relative to the value of the
  incumbent when that value is above 1. With an integer objective, the bounds
  are rounded and the tolerance is absolute.
- `rmp_time_limit::Float64`: Time limit in seconds for restricted master
  IP heuristic, each time it runs (default: 60.0).
- `rmp_time_ratio::Float64`: Time limit of each run of that heuristic, as a
  share of the time branch-cut-and-price has spent since the previous run, or
  since the start of the search for the first one (default: 0.15). This limit is
  at least `rmp_min_time_limit` and at most `rmp_time_limit`. `Inf` leaves
  `rmp_time_limit` alone. A value that is not positive throws an
  `ArgumentError`.
- `rmp_min_time_limit::Float64`: Seconds that `rmp_time_ratio` always leaves to
  a run of that heuristic (default: 1.0). `rmp_time_limit` wins if it is
  smaller. A negative value throws an `ArgumentError`.
- `rmp_heuristic::Bool`: Run the restricted master IP heuristic to find
  feasible solutions (default: true).
- `rmp_frequency::Int`: Run that heuristic at the root, then every
  `rmp_frequency` nodes (default: 10). Two neighbouring nodes have almost the
  same columns, so running it at each of them, with 1, mostly repeats the same
  work. It also runs at a node that cannot be branched, where only a better
  solution can close the node. A value below 1 throws an `ArgumentError`.
- `rmp_min_interval::Float64`: Minimum number of seconds between the end of a
  run of that heuristic and the next one, on top of `rmp_frequency` (default:
  5.0). It keeps the heuristic from taking most of the time when the nodes are
  fast. A negative value throws an `ArgumentError`.
- `rmp_node_limit::Union{Nothing,Int}`: Number of branch-and-bound nodes the
  solver may explore in each run of that heuristic (default: `nothing`). When
  it is set, `rmp_time_limit`, `rmp_time_ratio`, `rmp_min_time_limit` and
  `rmp_min_interval` are ignored: no decision depends on the clock, so two
  identical runs explore the same tree, unless `time_limit` stops them. The
  solver must support `MOI.NodeLimit`. A value below 1 throws an
  `ArgumentError`.
- `separator`: Function, or any callable object, that separates robust cuts
  (default: `nothing`). It is called with the master LP solution, an
  `OrderedDict` from original variables to values, and the
  [`NodeInfo`](@ref). It returns a vector of [`SeparatedCut`](@ref). It is a
  shorthand for one [`CutFamily`](@ref) with the default settings.
- `cut_families`: Collection of [`CutFamily`](@ref), each with its own separator
  and settings (default: none). Passing it with `separator` throws an
  `ArgumentError`.
- `max_cut_rounds::Int`: Maximum cut separation rounds per node, all families
  together (default: 30). With 0, no separator is called.
- `min_cuts::Int`: A round that adds fewer cuts is not useful, and the families
  of the next level are called (default: 1). A value below 1 throws an
  `ArgumentError`.
- `min_gap_improvement::Float64`: A round that moves the master LP value less,
  relatively, is not useful either (default: 1e-4).
- `time_limit::Float64`: Wall-clock limit in seconds of the whole search
  (default: `Inf`). It is checked between nodes and, through the column
  generation workspace, between column generation iterations; the
  restricted master heuristic gets at most the time left.
- `branching_strategy`: Branching strategy
  (default: `MostFractionalBranching()`).
- `log_level::Int`: BCP tree / branching logger verbosity (0 = off,
  1 = table, 2 = BaPCod-style verbose). Default: 0.
- `dot_file::Union{Nothing,String}`: Path for Graphviz `.dot` tree output
  (default: `nothing` — no dot file written).
- `initial_solution`: Solution known before the search, used as the first
  incumbent (default: `nothing`); see below. Its columns are added to the
  master; it is not a way to pass a pool of columns.
- `primal_heuristic`: Function, or any callable object, called at each node
  that is about to be branched, with the master LP solution as an
  `OrderedDict` from original variables to values, and the [`NodeInfo`](@ref).
  It returns a solution, or `nothing` (default: `nothing`, no heuristic).

# External solutions
A solution, initial or returned by `primal_heuristic`, is either:
- a `Dict` from original variables to values, those of the master included; a
  missing variable is 0;
- a vector of such `Dict`s that add up to the solution, where each one holds
  at most one copy of every subproblem. This is the form to use with
  `identical` copies, e.g. one `Dict` per route.

Vertigo computes the objective itself, and throws an `ArgumentError` if the
solution violates a constraint of the master or of a subproblem.
"""
struct BranchCutPriceConfig{F,H}
    colgen::ColGen.ColGenConfig
    cg_log_level::Int
    strategy::Any
    node_limit::Int
    max_relaxed_branching_rows::Int
    tol::Float64
    rmp_time_limit::Float64
    rmp_time_ratio::Float64
    rmp_min_time_limit::Float64
    rmp_heuristic::Bool
    rmp_frequency::Int
    rmp_min_interval::Float64
    rmp_node_limit::Union{Nothing,Int}
    time_limit::Float64
    cut_families::F
    max_cut_rounds::Int
    min_cuts::Int
    min_gap_improvement::Float64
    branching_strategy::AbstractBranchingStrategy
    log_level::Int
    dot_file::Union{Nothing,String}
    initial_solution::Any
    primal_heuristic::H
    function BranchCutPriceConfig(;
        colgen::ColGen.ColGenConfig = ColGen.ColGenConfig(),
        cg_log_level::Int = 0,
        strategy = TreeSearch.DualBoundBestFirstStrategy(),
        node_limit::Int = 10_000,
        max_relaxed_branching_rows::Int = 100,
        tol::Float64 = 1e-6,
        rmp_time_limit::Float64 = 60.0,
        rmp_time_ratio::Float64 = 0.15,
        rmp_min_time_limit::Float64 = 1.0,
        rmp_heuristic::Bool = true,
        rmp_frequency::Int = 10,
        rmp_min_interval::Float64 = 5.0,
        rmp_node_limit::Union{Nothing,Int} = nothing,
        time_limit::Float64 = Inf,
        separator = nothing,
        cut_families = (),
        max_cut_rounds::Int = 30,
        min_cuts::Int = 1,
        min_gap_improvement::Float64 = 1e-4,
        branching_strategy::AbstractBranchingStrategy =
            MostFractionalBranching(),
        log_level::Int = 0,
        dot_file::Union{Nothing,String} = nothing,
        initial_solution = nothing,
        primal_heuristic = nothing
    )
        if max_relaxed_branching_rows < 0
            throw(ArgumentError(
                "max_relaxed_branching_rows must not be negative, got $max_relaxed_branching_rows"
            ))
        end
        if rmp_frequency < 1
            throw(ArgumentError("rmp_frequency must be at least 1, got $rmp_frequency"))
        end
        if !(rmp_time_ratio > 0)
            throw(ArgumentError("rmp_time_ratio must be positive, got $rmp_time_ratio"))
        end
        if !(rmp_min_time_limit >= 0)
            throw(ArgumentError("rmp_min_time_limit must not be negative, got $rmp_min_time_limit"))
        end
        if !(rmp_min_interval >= 0)
            throw(ArgumentError("rmp_min_interval must not be negative, got $rmp_min_interval"))
        end
        if !isnothing(rmp_node_limit) && rmp_node_limit < 1
            throw(ArgumentError("rmp_node_limit must be at least 1, got $rmp_node_limit"))
        end
        if min_cuts < 1
            throw(ArgumentError("min_cuts must be at least 1, got $min_cuts"))
        end
        families = _cut_families(separator, cut_families)
        new{typeof(families),typeof(primal_heuristic)}(
            colgen, cg_log_level, strategy, node_limit,
            max_relaxed_branching_rows, tol,
            rmp_time_limit, rmp_time_ratio, rmp_min_time_limit,
            rmp_heuristic, rmp_frequency, rmp_min_interval, rmp_node_limit, time_limit,
            families, max_cut_rounds, min_cuts, min_gap_improvement,
            branching_strategy, log_level, dot_file, initial_solution, primal_heuristic)
    end
end
