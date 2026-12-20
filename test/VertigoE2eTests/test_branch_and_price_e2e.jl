# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# ── Branch-and-price e2e tests on GAP class A ────────────────────────────

# (class, agents, jobs, optimal_value)
const GAP_A_BP_INSTANCES = [
    #('A', 5,  100, 1698),
    #('A', 5,  200, 3235),
    ('A', 10, 100, 1360),
    #('A', 10, 200, 2623),
    ('A', 20, 100, 1158),
    #('A', 20, 200, 2339)
]

function test_bp_gap_a_instances()
    for (class, agents, jobs, optimal) in GAP_A_BP_INSTANCES
        label = "$(uppercase(class)) $(agents)×$(jobs)"
        @testset "[bp][$(label)] optimal = $(optimal)" begin
            filepath = get_gap_instance_path(class, agents, jobs)
            inst = parse_gap_file(filepath)
            decomp = build_gap_decomp(inst)
            dot_path = "$class-$agents-$jobs.dot"
            bcp_ws = BranchCutPriceWorkspace(
                decomp,
                BranchCutPriceConfig(
                    colgen=ColGenConfig(smoothing_alpha=0.5),
                    node_limit=5_000,
                    dot_file=dot_path
                )
            )
            output = run_branch_and_price(bcp_ws)

            @test output.status in (Vertigo.OPTIMAL, Vertigo.NODE_LIMIT)

            # Dual bound must be valid (≤ optimal for min)
            @test output.best_dual_bound <= optimal + 1e-4

            if !isnothing(output.incumbent)
                # Incumbent is a valid upper bound
                @test output.incumbent.obj_value >=
                    optimal - 1e-4

                # Dual bound ≤ incumbent (valid relaxation)
                @test output.best_dual_bound <=
                    output.incumbent.obj_value + 1e-4
            end

            if output.status == Vertigo.OPTIMAL
                @test !isnothing(output.incumbent)
                @test abs(output.incumbent.obj_value - optimal) <=
                    1e-4
            end

            # Dot file structural validity
            @test isfile(dot_path)
            dot_content = read(dot_path, String)
            @test startswith(dot_content, "digraph BCP_Tree {")
            @test endswith(strip(dot_content), "}")
            @test occursin(r"n\d+ \[label=", dot_content)
        end
    end
end

# On both instances a beam of width 1 evaluates the root and one child, and
# drops the other child. Both optima are 24, from enumerating the 2^4
# assignments.
function test_bp_beam_search_incomplete()
    for (name, inst, root_bound, has_incumbent) in [
        (
            "with an incumbent",
            GAPInstance(
                2, 4, [7.0 1 3 9; 3 9 1 5], [2.0 6 2 1; 6 4 5 4], [6.0, 10.0]
            ),
            19.0, true
        ),
        (
            "without an incumbent",
            GAPInstance(
                2, 4, [3.0 6 5 9; 7 8 2 3], [6.0 2 4 3; 1 2 1 6], [8.0, 6.0]
            ),
            21.5, false
        ),
    ]
        @testset "[bp] beam search that drops a node, $name" begin
            strategy = Vertigo.TreeSearch.BeamSearchStrategy(
                Vertigo.TreeSearch.DualBoundBestFirstStrategy(), 1
            )
            config = BranchCutPriceConfig(; strategy, rmp_heuristic = false)
            output = run_branch_and_price(
                BranchCutPriceWorkspace(build_gap_decomp(inst), config)
            )
            @test output.status == Vertigo.SEARCH_INCOMPLETE
            @test Vertigo.ColGen.moi_termination_status(output) == MOI.OTHER_LIMIT
            @test !isnothing(output.incumbent) == has_incumbent
            @test output.root_lp_value ≈ root_bound atol = 1e-4
            @test output.best_dual_bound <= 24.0 + 1e-6
        end
    end
end
