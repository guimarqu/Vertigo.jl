# Copyright (c) 2026 Nablarise. All rights reserved.
# Originally created by: Guillaume Marques <guillaume@nablarise.com>
# Project: Vertigo.jl
# Date: 2026-04
# Generated with: Claude Opus 4.6
# SPDX-License-Identifier: MIT

"""
    ColGenConfig

Plain data holder for user-defined column generation parameters.
Cheap to construct, copy, and compare.

# Fields
- `smoothing_alpha`: Wentges smoothing coefficient (0.0 = no smoothing).
- `max_cg_iterations`: hard limit on CG iterations per phase.
- `max_misprice_iterations`: hard cap on misprice iterations per CG
  iteration (default: 10).
- `subgradient_iterations`: maximum number of iterations whose dual values
  come from a subgradient method instead of the master LP (default: 0). They
  open the first run of a workspace and stop once the dual bound stalls. The
  master LP then takes over with the columns generated so far, and converges
  to the same value. It saves master LP solves but prices more: use it when
  pricing is fast compared to the master LP.
  It needs finite bounds on the pure master variables and finite upper
  multiplicities.
- `integer_objective`: whether every integer solution has an integer objective
  value. A dual bound is then as good as the next integer, so column generation
  stops as soon as the dual bound and the master LP value round to the same one,
  with the status `optimal`, and branch-and-price prunes a node whose rounded
  bound reaches the incumbent. With `nothing` (default), branch-and-price deduces
  it from the costs, and column generation alone converges without rounding. Set
  it to `true` when Vertigo cannot see it, or to `false` to never round. A wrong
  `true` can make the result wrong: Vertigo only throws an `ArgumentError` if it
  meets an integer solution that disproves it.
- `silent`: if `true`, skip logging (default: `false`).
- `time_limit`: wall-clock limit in seconds of one column generation run
  (default: `Inf`). It is checked between iterations, so a running
  pricing or master solve is not interrupted.
"""
struct ColGenConfig
    smoothing_alpha::Float64
    max_cg_iterations::Int
    max_misprice_iterations::Int
    subgradient_iterations::Int
    integer_objective::Union{Nothing,Bool}
    silent::Bool
    time_limit::Float64
    function ColGenConfig(;
        smoothing_alpha::Float64 = 0.0,
        max_cg_iterations::Int = 1000,
        max_misprice_iterations::Int = 10,
        subgradient_iterations::Int = 0,
        integer_objective::Union{Nothing,Bool} = nothing,
        silent::Bool = false,
        time_limit::Float64 = Inf
    )
        new(smoothing_alpha, max_cg_iterations,
            max_misprice_iterations, subgradient_iterations,
            integer_objective, silent, time_limit)
    end
end
