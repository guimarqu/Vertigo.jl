# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.BranchCutPrice: _add_subtree_cut!, _rebuild_branching_constraints!,
    _update_subtree_cuts!, create_branching_children

# Two units of x and w are needed. The optimum is x = (1, 1, 0), of cost 7. With
# x[2] = 0, it is x = (1, 0, 1), of cost 7.5. The root LP takes x = (1, 1/2, 0),
# so the search branches on x[2].
function _three_covers()
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, x[k in 1:3], Bin)
    @variable(model, 0 <= w <= 1)
    @constraint(model, cover, 2 * sum(x) + w >= 3)
    @objective(model, Min, 3 * x[1] + 4 * x[2] + 4.5 * x[3] + 5 * w)
    decomp, _ = @dantzig_wolfe model begin
        x[k] => subproblem(k)
        w => master()
        cover => master()
    end
    return x, w, decomp
end

# Valid when x[2] = 0 only: the optimum has x[1] + x[3] + w = 1.
_without_x2_cut(x, w) =
    SeparatedCut{VariableRef}(Dict(x[1] => 1.0, x[3] => 1.0, w => 1.0), MOI.GreaterThan(2.0))

function _without_x2_family(x, w, validity)
    function separator(_values, node)
        if (x[2] => MOI.LessThan(0.0)) in node.branching
            return [_without_x2_cut(x, w)]
        end
        return SeparatedCut{VariableRef}[]
    end
    return CutFamily(:without_x2, separator; validity)
end

# Depth-first search enters the branch x[2] <= 0 first.
function test_subtree_cuts_keep_the_optimum()
    for (validity, strategy, expected) in [
        (:subtree, DepthFirstStrategy(), 7.0),
        (:subtree, DualBoundBestFirstStrategy(), 7.0),
        (:global, DepthFirstStrategy(), 7.5),  # declared valid where it is not
    ]
        @testset "[subtree_cuts] a cut of one branch, $validity, $(typeof(strategy))" begin
            x, w, decomp = _three_covers()
            config = BranchCutPriceConfig(;
                strategy, rmp_heuristic = false,
                cut_families = [_without_x2_family(x, w, validity)]
            )

            output = run_branch_and_price(BranchCutPriceWorkspace(decomp, config))

            @test output.status == Vertigo.OPTIMAL
            @test output.incumbent.obj_value ≈ expected atol=1e-6
            @test output.cut_statistics[:without_x2].cuts == 1
        end
    end

    @testset "[subtree_cuts] global and subtree cuts in the same search" begin
        x, w, decomp = _three_covers()
        # Every integer solution has x[1] + x[2] + x[3] + w >= 2.
        global_cut = SeparatedCut{VariableRef}(
            Dict(x[1] => 1.0, x[2] => 1.0, x[3] => 1.0, w => 1.0), MOI.GreaterThan(1.6)
        )
        config = BranchCutPriceConfig(rmp_heuristic = false, cut_families = [
            CutFamily(:everywhere, (_values, _node) -> [global_cut]; validity = :global),
            _without_x2_family(x, w, :subtree),
        ])

        output = run_branch_and_price(BranchCutPriceWorkspace(decomp, config))

        @test output.status == Vertigo.OPTIMAL
        @test output.incumbent.obj_value ≈ 7.0 atol=1e-6
        @test output.root_lp_value ≈ 5.4 atol=1e-6  # 3 + 4 (1.6 - 1)
        @test output.cut_statistics[:everywhere].cuts == 1
        @test output.cut_statistics[:without_x2].cuts == 1
    end
end

function _row_coefficients(space, row)
    f = with_typed_ci(ci -> MOI.get(space.backend, MOI.ConstraintFunction(), ci), row)
    return Dict(term.variable => term.coefficient for term in f.terms)
end

function _enter_node!(space, current, next)
    Vertigo.TreeSearch.transition!(space, current, next)
    _rebuild_branching_constraints!(space)
    _update_subtree_cuts!(space)
    return next
end

function test_subtree_cut_leaves_and_returns()
    @testset "[subtree_cuts] a cut leaves with its branch and returns with it" begin
        x, w, decomp = _three_covers()
        space = BranchCutPriceWorkspace(decomp, BranchCutPriceConfig())
        ws = space.ws
        root = Vertigo.TreeSearch.new_root(space)
        (down, up), cut_info = create_branching_children(
            space.id_counter, root, x[2], 0.5, ws, root.dual_bound, space.cut_tracker
        )
        merge!(space.branching_cut_info, Dict(cut_info))
        global_row = _add_robust_cut!(
            space, SeparatedCut{VariableRef}(Dict(x[1] => 1.0), MOI.LessThan(1.0))
        )

        _enter_node!(space, root, down)
        _add_subtree_cut!(space, down, _without_x2_cut(x, w))

        @test length(ws.robust_cuts) == 2
        @test length(ws.branching_constraints) == 1
        @test _node_info(space, 1).branching == [x[2] => MOI.LessThan(0.0)]
        @test Vertigo.TreeSearch.ts_branching_description(space, down) == "x[2] <= 0"

        _enter_node!(space, down, up)

        @test only(ws.robust_cuts).constraint_index == global_row
        @test _node_info(space, 1).branching == [x[2] => MOI.GreaterThan(1.0)]

        # The column x[3] = 1, generated while the cut is out of the master.
        sp_id, sp_var = Vertigo.Reformulation.mapped_subproblem_var(decomp, x[3])
        sol = Vertigo.Reformulation._SpSolution(sp_id, -1.0, [(sp_var, 1.0)])
        column = Vertigo.ColGen._insert_column!(
            ws, Vertigo.ColGen.Phase2(), Vertigo.ColGen.PricingPrimalSolution(sp_id, sol)
        )
        _enter_node!(space, up, down)

        @test length(ws.robust_cuts) == 2
        returned = only(cut for cut in ws.robust_cuts if cut.constraint_index != global_row)
        @test returned.coefficients == Dict(x[1] => 1.0, x[3] => 1.0, w => 1.0)
        @test _row_coefficients(space, returned.constraint_index)[column] ≈ 1.0 atol=1e-10
        @test length(ws.branching_constraints) == 1

        # Entering the same node again adds nothing.
        _update_subtree_cuts!(space)
        @test length(ws.robust_cuts) == 2
    end
end

function test_subtree_cuts()
    test_subtree_cuts_keep_the_optimum()
    test_subtree_cut_leaves_and_returns()
end
