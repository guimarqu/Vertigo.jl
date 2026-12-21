# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

function test_exact_pricing()
    gaps(options...) = begin
        optimizer = MOI.instantiate(
            MOI.OptimizerWithAttributes(HiGHS.Optimizer, options...);
            with_bridge_type = Float64, with_cache_type = Float64
        )
        Vertigo.ColGen._choose_exact_pricing!(optimizer)
        return [
            MOI.get(optimizer, MOI.RawOptimizerAttribute(name))
            for name in ("mip_rel_gap", "mip_abs_gap")
        ]
    end
    @testset "[solver_parameters] the gaps of a subproblem are closed" begin
        @test gaps() == [0.0, 0.0]
    end
    @testset "[solver_parameters] a gap set by the user is kept" begin
        @test gaps("mip_rel_gap" => 0.01) == [0.01, 0.0]
    end
end
