# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.BranchCutPrice: CutColGenContext, _available_levels, _cut_violation,
    _is_useful_round, _level_at_node, _next_level, _relative_improvement

_no_cut(_values, _node) = SeparatedCut{VariableRef}[]

function test_cut_family_settings()
    @testset "[cut_family] invalid settings are rejected" begin
        @test_throws UndefKeywordError CutFamily(:a, _no_cut)
        @test_throws "not supported yet" CutFamily(:a, _no_cut; validity = :subtree)
        @test_throws "must be :global" CutFamily(:a, _no_cut; validity = :local)
        @test_throws "at least 1, got 0" CutFamily(:a, _no_cut; validity = :global, level = 0)
        @test_throws "at least 1, got 1.5" CutFamily(:a, _no_cut; validity = :global, level = 1.5)
        @test_throws "max_rounds" CutFamily(:a, _no_cut; validity = :global, max_rounds = 0)
        @test_throws "max_cuts_per_round" CutFamily(
            :a, _no_cut; validity = :global, max_cuts_per_round = 0
        )
        a = CutFamily(:a, _no_cut; validity = :global)
        @test_throws "same name" BranchCutPriceConfig(cut_families = [a, a])
        @test_throws "not both" BranchCutPriceConfig(separator = _no_cut, cut_families = [a])
        @test_throws "min_cuts" BranchCutPriceConfig(min_cuts = 0)
    end

    @testset "[cut_family] the configuration keeps the type of each separator" begin
        a = CutFamily(:a, _no_cut; validity = :global)
        b = CutFamily(:b, (_values, _node) -> []; validity = :global)
        config = BranchCutPriceConfig(cut_families = [a, b])
        @test isconcretetype(fieldtype(typeof(config), :cut_families))
        @test [family.name for family in config.cut_families] == [:a, :b]
        @test only(BranchCutPriceConfig(separator = _no_cut).cut_families).level == 1
    end
end

function test_cut_family_level()
    @testset "[cut_family] level at a node" begin
        root = Vertigo.NodeInfo{VariableRef}(0, 1, [])
        child = Vertigo.NodeInfo{VariableRef}(1, 2, [])
        fixed = CutFamily(:a, _no_cut; validity = :global, level = 12)
        at_root = CutFamily(
            :b, _no_cut; validity = :global, level = node -> node.depth == 0 ? 2 : nothing
        )
        wrong = CutFamily(:c, _no_cut; validity = :global, level = node -> 0)
        @test _level_at_node(fixed, child) == 12
        @test _level_at_node(at_root, root) == 2
        @test isnothing(_level_at_node(at_root, child))
        @test_throws "at least 1, got 0" _level_at_node(wrong, root)
        not_integer = CutFamily(:d, _no_cut; validity = :global, level = node -> 1.5)
        @test_throws "at least 1, got 1.5" _level_at_node(not_integer, root)
    end

    @testset "[cut_family] levels with calls left" begin
        @test _available_levels([4, 1, 4, nothing], [1, 1, 1, 1]) == [1, 4]
        @test _available_levels([4, 1], [1, 0]) == [4]
        @test isempty(_available_levels([1], [0]))
    end

    for (name, level, levels, is_useful, expected) in [
        ("useful: back to the first", 4, [1, 4, 6], true, 1),
        ("useful, first level out of calls", 4, [4, 6], true, 4),
        ("useful, no call left", 4, Int[], true, nothing),
        ("not useful: up", 1, [1, 4, 6], false, 4),
        ("not useful, own level out of calls", 1, [4, 6], false, 4),
        ("not useful, last level", 6, [1, 4, 6], false, nothing),
        ("not useful, no call left", 1, Int[], false, nothing),
    ]
        @testset "[cut_family] next level, $name" begin
            @test _next_level(level, levels, is_useful) === expected
        end
    end
end

function test_useful_round()
    @testset "[cut_family] improvement of a round" begin
        @test _relative_improvement(-200.0, -198.0) ≈ 0.01 atol=1e-12
        @test _relative_improvement(0.0, 0.5) == Inf
        @test _relative_improvement(0.0, 0.0) == 0.0
    end

    @testset "[cut_family] a useful round has enough cuts and moves the bound" begin
        ctx = CutColGenContext(30, 2, 0.01)
        @test _is_useful_round(ctx, 2, 100.0, 102.0)
        @test !_is_useful_round(ctx, 1, 100.0, 102.0)
        @test !_is_useful_round(ctx, 2, 100.0, 100.5)
    end
end

function test_cut_violation()
    # The point (1, 1/2) and the row 3 a + 4 b, of norm 5: the activity is 5.
    a, b = @variable(Model(), [1:2])
    values = Dict(a => 1.0, b => 0.5)
    row = Dict(a => 3.0, b => 4.0)
    for (name, coefficients, set, expected) in [
        (">= 7", row, MOI.GreaterThan(7.0), 0.4),
        ("<= 3", row, MOI.LessThan(3.0), 0.4),
        ("== 4", row, MOI.EqualTo(4.0), 0.2),
        ("satisfied", row, MOI.GreaterThan(5.0), 0.0),
        (">= 7, scaled by 100", Dict(a => 300.0, b => 400.0), MOI.GreaterThan(700.0), 0.4),
        ("0 >= 1", Dict{VariableRef,Float64}(), MOI.GreaterThan(1.0), 1.0),
        ("0 >= -1", Dict{VariableRef,Float64}(), MOI.GreaterThan(-1.0), 0.0),
    ]
        @testset "[cut_family] violation, $name" begin
            cut = SeparatedCut{VariableRef}(coefficients, set)
            @test _cut_violation(cut, values) ≈ expected atol=1e-12
        end
    end

    @testset "[cut_family] a missing variable is at zero" begin
        cut = SeparatedCut{VariableRef}(Dict(a => 1.0), MOI.GreaterThan(1.0))
        @test _cut_violation(cut, Dict{VariableRef,Float64}()) ≈ 1.0 atol=1e-12
    end
end

# The root LP takes x = (1, 1/2), of cost 5. Both variables are 1 in the only
# integer solution, of cost 7, so x[1] + x[2] >= r is valid for r <= 2, and
# brings the LP to 3 + 4 (r - 1).
function _two_covers()
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, x[k in 1:2], Bin)
    @constraint(model, cover, 2 * x[1] + 2 * x[2] >= 3)
    @objective(model, Min, 3 * x[1] + 4 * x[2])
    decomp, _ = @dantzig_wolfe model begin
        x[k] => subproblem(k)
        cover => master()
    end
    return x, decomp
end

_sum_cut(x, rhs) =
    SeparatedCut{VariableRef}(Dict(x[1] => 1.0, x[2] => 1.0), MOI.GreaterThan(rhs))

function _run_root(decomp; kwargs...)
    config = BranchCutPriceConfig(; node_limit = 1, rmp_heuristic = false, kwargs...)
    return run_branch_and_price(BranchCutPriceWorkspace(decomp, config))
end

function test_cut_rounds()
    @testset "[cut_rounds] a useful round goes back to the first level" begin
        x, decomp = _two_covers()
        calls = Symbol[]
        easy(_values, _node) = (push!(calls, :easy); SeparatedCut{VariableRef}[])
        # The same cut at each call: the second time, it is satisfied.
        hard(_values, _node) = (push!(calls, :hard); [_sum_cut(x, 1.6)])

        output = _run_root(decomp; cut_families = [
            CutFamily(:hard, hard; validity = :global, level = 3),
            CutFamily(:easy, easy; validity = :global, level = 1),
        ])

        @test output.root_lp_value ≈ 5.4 atol=1e-6
        @test calls == [:easy, :hard, :easy, :hard]
        @test collect(keys(output.cut_statistics)) == [:hard, :easy]
        hard_cuts = output.cut_statistics[:hard]
        easy_cuts = output.cut_statistics[:easy]
        @test (hard_cuts.calls, hard_cuts.successful_calls, hard_cuts.nodes) == (2, 1, 1)
        @test (hard_cuts.cuts, hard_cuts.discarded_cuts) == (1, 1)
        @test hard_cuts.root_bound_gain ≈ 0.4 atol=1e-6
        @test hard_cuts.separation_time > 0
        @test (easy_cuts.calls, easy_cuts.successful_calls, easy_cuts.nodes) == (2, 0, 1)
        @test (easy_cuts.cuts, easy_cuts.discarded_cuts) == (0, 0)
        @test easy_cuts.root_bound_gain == 0.0
    end

    @testset "[cut_rounds] the families of a level are called in the same round" begin
        x, decomp = _two_covers()
        points = []
        first_family(values, _node) = (push!(points, values[x[2]]); [_sum_cut(x, 1.6)])
        second_family(values, _node) = (push!(points, values[x[2]]); [_sum_cut(x, 1.7)])

        output = _run_root(decomp; max_cut_rounds = 1, cut_families = [
            CutFamily(:first, first_family; validity = :global),
            CutFamily(:second, second_family; validity = :global),
        ])

        @test output.root_lp_value ≈ 5.8 atol=1e-6
        @test points ≈ [0.5, 0.5] atol=1e-6
        for statistics in values(output.cut_statistics)
            @test statistics.cuts == 1
            # Each family is given the whole gain of the round.
            @test statistics.root_bound_gain ≈ 0.8 atol=1e-6
        end
    end

    @testset "[cut_rounds] a cut that is not violated is discarded" begin
        x, decomp = _two_covers()
        calls = Ref(0)
        separator(_values, _node) = (calls[] += 1; [_sum_cut(x, 1.0)])

        output = _run_root(decomp; separator)

        @test output.root_lp_value ≈ 5.0 atol=1e-6
        @test calls[] == 1
        @test output.cut_statistics[:separator].cuts == 0
        @test output.cut_statistics[:separator].discarded_cuts == 1
    end

    @testset "[cut_rounds] max_cuts_per_round keeps the most violated cuts" begin
        x, decomp = _two_covers()
        # At x = (1, 1/2), of sum 1.5, the violations are 0.1, 0.4 and 0.2 over
        # sqrt(2), and the last cut is satisfied. The first one is scaled by 100:
        # its row is the most broken.
        weakest = SeparatedCut{VariableRef}(
            Dict(x[1] => 100.0, x[2] => 100.0), MOI.GreaterThan(160.0)
        )
        separator(_values, _node) =
            [weakest, _sum_cut(x, 1.9), _sum_cut(x, 1.7), _sum_cut(x, 1.0)]
        family = CutFamily(:sum, separator; validity = :global, max_cuts_per_round = 1)

        output = _run_root(decomp; cut_families = [family], max_cut_rounds = 1)

        # 3 + 4 (1.9 - 1): only the second cut brings the bound there.
        @test output.root_lp_value ≈ 6.6 atol=1e-6
        @test output.cut_statistics[:sum].cuts == 1
        @test output.cut_statistics[:sum].discarded_cuts == 1
    end

    # The right-hand side grows at each call, so a violated cut is always found.
    for (name, settings, family_settings, nb_calls) in [
        ("max_cut_rounds", (max_cut_rounds = 3,), (;), 3),
        ("max_rounds of the family", (;), (max_rounds = 2,), 2),
        ("min_gap_improvement", (min_gap_improvement = 0.5,), (;), 1),
        ("min_cuts", (min_cuts = 2,), (;), 1),
    ]
        @testset "[cut_rounds] rounds ended by $name" begin
            x, decomp = _two_covers()
            calls = Ref(0)
            separator(_values, _node) = (calls[] += 1; [_sum_cut(x, 1.5 + 0.1 * calls[])])
            family = CutFamily(:sum, separator; validity = :global, family_settings...)

            output = _run_root(decomp; cut_families = [family], settings...)

            # Column generation runs after the last cut.
            @test output.root_lp_value ≈ 5.0 + 0.4 * nb_calls atol=1e-6
            @test calls[] == nb_calls
            @test output.cut_statistics[:sum].cuts == nb_calls
        end
    end

    @testset "[cut_rounds] an unknown variable throws, violated or not" begin
        _, decomp = _two_covers()
        @variable(Model(), other)
        cut = SeparatedCut{VariableRef}(Dict(other => 1.0), MOI.LessThan(1.0))
        @test_throws "not a variable of the decomposition" _run_root(
            decomp; separator = (_values, _node) -> [cut]
        )
    end

    for (name, coefficients, rhs) in [
        ("x[1] + x[2] >= 3", x -> Dict(x[1] => 1.0, x[2] => 1.0), 3.0),
        ("0 >= 1", x -> Dict{VariableRef,Float64}(), 1.0),
    ]
        @testset "[cut_rounds] $name makes the master infeasible" begin
            x, decomp = _two_covers()
            calls = Ref(0)
            function separator(_values, _node)
                calls[] += 1
                return [SeparatedCut{VariableRef}(coefficients(x), MOI.GreaterThan(rhs))]
            end

            output = _run_root(decomp; separator)

            @test isnothing(output.root_lp_value)
            @test calls[] == 1
            @test output.cut_statistics[:separator].root_bound_gain == 0.0
        end
    end
end

function test_cut_family_level_at_depth()
    @testset "[cut_rounds] a family separated at the root only" begin
        # As in `test_node_info`, nodes 1 and 3 reach the separation.
        model = Model(HiGHS.Optimizer)
        set_silent(model)
        @variable(model, x[k in 1:2], Bin)
        @variable(model, 0 <= w <= 1)
        @constraint(model, cover, 2 * x[1] + 2 * x[2] + w >= 3)
        @objective(model, Min, 3 * x[1] + 4 * x[2] + 5 * w)
        decomp, _ = @dantzig_wolfe model begin
            x[k] => subproblem(k)
            w => master()
            cover => master()
        end
        everywhere = Int[]
        at_root = Int[]
        config = BranchCutPriceConfig(rmp_heuristic = false, cut_families = [
            CutFamily(:everywhere, validity = :global,
                (_values, node) -> (push!(everywhere, node.number); SeparatedCut{VariableRef}[])),
            CutFamily(:at_root, validity = :global, level = node -> node.depth == 0 ? 2 : nothing,
                (_values, node) -> (push!(at_root, node.number); SeparatedCut{VariableRef}[])),
        ])

        output = run_branch_and_price(BranchCutPriceWorkspace(decomp, config))

        @test output.status == Vertigo.OPTIMAL
        @test everywhere == [1, 3]
        @test at_root == [1]
        @test output.cut_statistics[:everywhere].nodes == 2
        @test output.cut_statistics[:at_root].nodes == 1
    end
end

function test_cut_family()
    test_cut_family_settings()
    test_cut_family_level()
    test_useful_round()
    test_cut_violation()
    test_cut_rounds()
    test_cut_family_level_at_depth()
end
