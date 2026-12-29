# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    CutStatistics

What the separation of a [`CutFamily`](@ref) cost and brought during a search.

# Fields
- `calls`: calls to the separator.
- `successful_calls`: calls that gave at least one violated cut.
- `nodes`: nodes where the separator was called at least once.
- `cuts`: cuts added to the master.
- `discarded_cuts`: cuts returned but not violated. The violated cuts left out by
  `max_cuts_per_round` are not counted.
- `separation_time`: seconds spent in the separator, its compilation included.
- `root_bound_gain`: how much the master LP value moved at the root, over the
  rounds where the family added cuts. Families that add cuts in the same round
  are each given its whole gain.
"""
@kwdef mutable struct CutStatistics
    calls::Int = 0
    successful_calls::Int = 0
    nodes::Int = 0
    cuts::Int = 0
    discarded_cuts::Int = 0
    separation_time::Float64 = 0.0
    root_bound_gain::Float64 = 0.0
end
