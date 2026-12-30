# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# Run a search, and return the nodes that stay open after column generation and
# the ones among them where the restricted master heuristic runs.
function _rmp_heuristic_nodes(inst; rmp_frequency, node_limit)
    space = Ref{Any}()
    # (node, next run of the heuristic), just before it may run.
    records = Tuple{Int,Int}[]
    # Vertigo calls this function at each open node, before its own heuristic.
    function record_node(_x, _node)
        push!(records, (space[].nodes_explored, space[].next_rmp_node))
        return nothing
    end
    decomp = build_gap_decomp(inst)
    for id in subproblem_ids(decomp)
        set_pricer!(decomp, id, KnapsackPricer(decomp, id))
    end
    space[] = BranchCutPriceWorkspace(decomp, BranchCutPriceConfig(;
        rmp_frequency, node_limit, primal_heuristic = record_node,
        # The test is about when it runs, not about what it finds.
        rmp_time_limit = 0.01, rmp_min_interval = 0.0
    ))
    run_branch_and_price(space[])
    # A run moves the next one.
    next_runs = [last.(records); space[].next_rmp_node]
    open_nodes = first.(records)
    return open_nodes, open_nodes[diff(next_runs) .!= 0]
end

function test_rmp_heuristic_e2e()
    inst = parse_gap_file(get_gap_instance_path('D', 5, 100))
    for rmp_frequency in (1, 3)
        @testset "[rmp_heuristic] runs at the root, then every $rmp_frequency nodes" begin
            open_nodes, runs = _rmp_heuristic_nodes(inst; rmp_frequency, node_limit = 8)
            @test length(open_nodes) > 4
            expected = Int[]
            for node in open_nodes
                if isempty(expected) || node >= last(expected) + rmp_frequency
                    push!(expected, node)
                end
            end
            @test first(runs) == 1
            @test runs == expected
        end
    end
end
