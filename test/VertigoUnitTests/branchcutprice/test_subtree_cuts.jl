# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.BranchCutPrice: _add_subtree_cut!, _rebuild_local_rows!,
    create_branching_children

# The optimum is x = (1, 1, 0), of cost 7. The root LP takes x = (1, 1/2, 0),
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

# Every integer solution has x[1] + x[2] + x[3] + w >= 2.
_total_cut(x, w, rhs) = SeparatedCut{VariableRef}(
    Dict(x[1] => 1.0, x[2] => 1.0, x[3] => 1.0, w => 1.0), MOI.GreaterThan(rhs)
)

# The LP of each child of the root has x[1] + x[2] + x[3] + w = 3/2: both violate
# the cut, unless it is already in the master.
function test_scope_of_cuts()
    not_at_root(node) = node.depth == 0 ? nothing : 1
    for (scope, nb_cuts) in [(GLOBAL_SCOPE, 1), (SUBTREE_SCOPE, 2)],
        strategy in (DepthFirstStrategy(), DualBoundBestFirstStrategy())

        @testset "[subtree_cuts] $scope, $(typeof(strategy))" begin
            x, w, decomp = _three_covers()
            family = CutFamily(
                :sum, (_values, _node) -> [_total_cut(x, w, 1.6)]; scope, level = not_at_root
            )
            config = BranchCutPriceConfig(; strategy, rmp_heuristic = false, cut_families = [family])

            output = run_branch_and_price(BranchCutPriceWorkspace(decomp, config))

            @test output.status == Vertigo.OPTIMAL
            @test output.incumbent.obj_value ≈ 7.0 atol=1e-6
            @test output.cut_statistics[:sum].cuts == nb_cuts
        end
    end

    @testset "[subtree_cuts] global and subtree cuts in the same search" begin
        x, w, decomp = _three_covers()
        config = BranchCutPriceConfig(rmp_heuristic = false, cut_families = [
            CutFamily(:everywhere, (_values, _node) -> [_total_cut(x, w, 1.6)]),
            CutFamily(
                :below, (_values, _node) -> [_total_cut(x, w, 1.8)];
                scope = SUBTREE_SCOPE, level = not_at_root
            ),
        ])

        output = run_branch_and_price(BranchCutPriceWorkspace(decomp, config))

        @test output.status == Vertigo.OPTIMAL
        @test output.incumbent.obj_value ≈ 7.0 atol=1e-6
        @test output.root_lp_value ≈ 5.4 atol=1e-6  # 3 + 4 (1.6 - 1)
        @test output.cut_statistics[:everywhere].cuts == 1
        @test output.cut_statistics[:below].cuts == 2
    end
end

function _row_coefficients(space, row)
    f = with_typed_ci(ci -> MOI.get(space.backend, MOI.ConstraintFunction(), ci), row)
    return Dict(term.variable => term.coefficient for term in f.terms)
end

# The column of the subproblem of `orig_var` that takes it once.
function _add_unit_column!(space, orig_var)
    ws = space.ws
    sp_id, sp_var = Vertigo.Reformulation.mapped_subproblem_var(ws.decomp, orig_var)
    sol = Vertigo.Reformulation._SpSolution(sp_id, -1.0, [(sp_var, 1.0)])
    return Vertigo.ColGen._insert_column!(
        ws, Vertigo.ColGen.Phase2(), Vertigo.ColGen.PricingPrimalSolution(sp_id, sol)
    )
end

function _enter_node!(space, current, next)
    Vertigo.TreeSearch.transition!(space, current, next)
    _rebuild_local_rows!(space)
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
        before_cut = _add_unit_column!(space, x[1])
        _add_subtree_cut!(space, down, _total_cut(x, w, 1.6))
        with_cut = _add_unit_column!(space, x[2])

        @test length(ws.robust_cuts) == 2
        @test length(ws.branching_constraints) == 1
        @test _node_info(space, 1).branching == [x[2] => MOI.LessThan(0.0)]
        @test Vertigo.TreeSearch.ts_branching_description(space, down) == "x[2] <= 0"

        _enter_node!(space, down, up)

        @test only(ws.robust_cuts).constraint_index == global_row
        @test _node_info(space, 1).branching == [x[2] => MOI.GreaterThan(1.0)]

        without_cut = _add_unit_column!(space, x[3])
        _enter_node!(space, up, down)

        @test length(ws.robust_cuts) == 2
        returned = only(cut for cut in ws.robust_cuts if cut.constraint_index != global_row)
        @test returned.coefficients == _total_cut(x, w, 1.6).coefficients
        coefficients = _row_coefficients(space, returned.constraint_index)
        @test coefficients[before_cut] ≈ 1.0 atol=1e-10
        @test coefficients[with_cut] ≈ 1.0 atol=1e-10
        @test coefficients[without_cut] ≈ 1.0 atol=1e-10
        @test length(ws.branching_constraints) == 1

        # Entering the same node again adds nothing.
        _rebuild_local_rows!(space)
        @test length(ws.robust_cuts) == 2
        @test _row_coefficients(space, returned.constraint_index) == coefficients
    end
end

function test_subtree_cuts()
    test_scope_of_cuts()
    test_subtree_cut_leaves_and_returns()
end
