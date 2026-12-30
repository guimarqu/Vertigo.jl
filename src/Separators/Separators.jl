# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    Separators

Ready-made cut separators, to give to a `CutFamily`.
"""
module Separators

using MathOptInterface
const MOI = MathOptInterface

using ..Reformulation: SeparatedCut

include("cvrpsep.jl")

export CVRPSEPInequality, CVRPSEPSeparator
export ROUNDED_CAPACITY, FRAMED_CAPACITY, STRENGTHENED_COMB, MULTISTAR

end # module Separators
