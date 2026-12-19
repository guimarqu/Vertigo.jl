# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

const DUAL_CONSISTENCY_TOL = 1e-4
const INTEGRALITY_TOL = 1e-5
const RC_IMPROVING_TOL = 1e-6
const LP_GAP_TOL = 1e-6

"""
    UnboundedProblemError(message)

Thrown when the master or a subproblem is unbounded.
"""
struct UnboundedProblemError <: Exception
    message::String
end

Base.showerror(io::IO, e::UnboundedProblemError) =
    print(io, "UnboundedProblemError: ", e.message)
