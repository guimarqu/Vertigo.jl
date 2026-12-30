# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.BranchCutPrice: _separate_and_add_cuts!, _add_robust_cut!,
    _check_cut_variables, _node_info
using Vertigo.ColGen: DualMoiSolution, MasterDualSolution, TaggedCI,
    _compute_sp_reduced_costs

struct CountingSeparator
    calls::Base.RefValue{Int}
    cut::SeparatedCut{VariableRef}
end

function (separator::CountingSeparator)(_values, _node)
    separator.calls[] += 1
    return [separator.cut]
end

function test_cut_separation_after_column_insertion()
    @testset "[cut_separation] separates after a column is added to the master" begin
        # Column generation can stop on the iteration that adds columns, so
        # the last master solution does not cover them.
        inst = random_gap_instance(2, 5; seed=42)
        separated = Any[]
        function separator(x, _node)
            push!(separated, x)
            return SeparatedCut{Tuple{Int,Int}}[]
        end
        space = BranchCutPriceWorkspace(
            build_gap_decomp(inst),
            BranchCutPriceConfig(separator=separator, max_cut_rounds=1)
        )
        cg_output = run_column_generation(space.ws)
        @test cg_output.status == Vertigo.ColGen.optimal
        column = MOI.add_variable(space.backend)
        MOI.add_constraint(space.backend, column, MOI.GreaterThan(0.0))

        @test _separate_and_add_cuts!(space, space.cut_families, _node_info(space, 0)) == [0]

        # The point to separate assigns every task exactly once.
        x = only(separated)
        for t in 1:inst.n_tasks
            @test sum(get(x, (k, t), 0.0) for k in 1:inst.n_machines) ≈ 1.0 atol=1e-6
        end
    end
end

function test_cut_separation_max_cut_rounds()
    for (max_cut_rounds, separates) in [(0, false), (1, true)]
        @testset "[cut_separation] max_cut_rounds = $max_cut_rounds" begin
            model = Model(HiGHS.Optimizer)
            set_silent(model)
            @variable(model, x[k in 1:2], Bin)
            @constraint(model, cover, 2 * x[1] + 2 * x[2] >= 3)
            @objective(model, Min, 3 * x[1] + 4 * x[2])
            decomp, _ = @dantzig_wolfe model begin
                x[k] => subproblem(k)
                cover => master()
            end
            calls = Ref(0)
            # Both variables are 1 in every integer solution.
            separator = CountingSeparator(calls, SeparatedCut{VariableRef}(
                Dict(x[1] => 1.0, x[2] => 1.0), MOI.GreaterThan(2.0)
            ))
            space = BranchCutPriceWorkspace(
                decomp, BranchCutPriceConfig(; separator, max_cut_rounds)
            )

            output = run_branch_and_price(space)

            @test output.status == Vertigo.OPTIMAL
            @test output.incumbent.obj_value ≈ 7.0 atol=1e-6
            @test (calls[] > 0) == separates
            @test (output.cut_statistics[:separator].cuts > 0) == separates
        end
    end
end

function test_cut_separation_pure_master_variable()
    @testset "[cut_separation] a cut on a pure master variable" begin
        model = Model(HiGHS.Optimizer)
        set_silent(model)
        @variable(model, x[k in 1:1], Bin)
        @variable(model, w, Bin)
        @constraint(model, cover, 3 * x[1] + 2 * w >= 2)
        @objective(model, Min, 3 * x[1] + 2.5 * w)
        decomp, _ = @dantzig_wolfe model begin
            x[k] => subproblem(k)
            w => master()
            cover => master()
        end
        space = BranchCutPriceWorkspace(decomp, BranchCutPriceConfig())
        cut = SeparatedCut{VariableRef}(
            Dict(x[1] => 1.0, w => 1.0), MOI.GreaterThan(1.0)
        )
        cut_row = _add_robust_cut!(space, cut)

        # No column yet: `w` is the only term.
        row = with_typed_ci(
            ci -> MOI.get(space.backend, MOI.ConstraintFunction(), ci), cut_row
        )
        _, y = only(Vertigo.Reformulation.mapped_pure_master_variables(decomp))
        @test only(row.terms) == MOI.ScalarAffineTerm(1.0, y.id)
        # The dual bound reads the coefficient of `w` here.
        @test only(space.ws.robust_cuts).pure_master_coefficients == [y.id => 1.0]

        @variable(Model(), other)
        unknown = SeparatedCut{VariableRef}(Dict(other => 1.0), MOI.GreaterThan(1.0))
        @test_throws "not a variable of the decomposition" _check_cut_variables(decomp, unknown)
    end
end

function test_original_values_pure_master_variable()
    @testset "[cut_separation] separator and heuristic receive the pure master variables" begin
        # `w` costs 1 per unit of `cover` and `x[1]` 1.5: the root LP sets `w`
        # to its upper bound 3, and `x[1]` to (4.5 - 3) / 2 = 0.75.
        model = Model(HiGHS.Optimizer)
        set_silent(model)
        @variable(model, x[k in 1:2], Bin)
        @variable(model, 0 <= w <= 3)
        @constraint(model, cover, 2 * x[1] + 2 * x[2] + w >= 4.5)
        @objective(model, Min, 3 * x[1] + 4 * x[2] + w)
        decomp, _ = @dantzig_wolfe model begin
            x[k] => subproblem(k)
            w => master()
            cover => master()
        end
        separated = []
        function separator(values, _node)
            push!(separated, values)
            return SeparatedCut{VariableRef}[]
        end
        received = []
        primal_heuristic = function (values, _node)
            push!(received, values)
            return nothing
        end
        config = BranchCutPriceConfig(;
            separator, primal_heuristic, max_cut_rounds = 1, node_limit = 1
        )

        run_branch_and_price(BranchCutPriceWorkspace(decomp, config))

        for values in (only(separated), only(received))
            @test values[w] ≈ 3.0 atol=1e-6
            @test values[x[1]] ≈ 0.75 atol=1e-6
        end
    end
end

function test_node_info()
    @testset "[cut_separation] the separator and the heuristic receive the node" begin
        # The root LP takes x[1] = 1 and x[2] = 1/2, so x[2] is branched on. Node
        # 2, x[2] <= 0, costs 3 + 5 = 8: the incumbent x = (1, 1), of cost 7,
        # closes it before the separation. Node 3, x[2] >= 1, is separated, then
        # branched on x[1]: the heuristic runs at the same two nodes.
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
        nodes = []
        function separator(_values, node)
            push!(nodes, node)
            return SeparatedCut{VariableRef}[]
        end
        heuristic_nodes = []
        function primal_heuristic(_values, node)
            push!(heuristic_nodes, node)
            return nothing
        end
        config = BranchCutPriceConfig(;
            separator, primal_heuristic, max_cut_rounds = 1, rmp_heuristic = false
        )

        output = run_branch_and_price(BranchCutPriceWorkspace(decomp, config))

        @test output.status == Vertigo.OPTIMAL
        @test length(nodes) == 2
        @test nodes[1].depth == 0
        @test nodes[1].number == 1
        @test isempty(nodes[1].branching)
        @test nodes[2].depth == 1
        @test nodes[2].number == 3
        @test only(nodes[2].branching) == (x[2] => MOI.GreaterThan(1.0))
        @test [node.number for node in heuristic_nodes] == [1, 3]
        @test [node.depth for node in heuristic_nodes] == [0, 1]
        @test isempty(heuristic_nodes[1].branching)
        @test only(heuristic_nodes[2].branching) == (x[2] => MOI.GreaterThan(1.0))
    end
end

function test_cut_separation_setup_variable()
    @testset "[cut_separation] a cut on a setup variable" begin
        # Three items, two per bin: the master LP uses 3/2 bins, and rounding
        # up gives the valid cut y >= 2.
        K = identical(:bins, 3)
        model = Model(HiGHS.Optimizer)
        set_silent(model)
        @variable(model, x[k in K, i in 1:3], Bin)
        @variable(model, y[k in K], Bin)
        @constraint(model, cover[i in 1:3], sum(x[k, i] for k in K) >= 1)
        @constraint(model, capacity[k in K], sum(x[k, i] for i in 1:3) <= 2 * y[k])
        @objective(model, Min, sum(y[k] for k in K))
        decomp, sp_ids = @dantzig_wolfe model begin
            x[k, _] => subproblem(k)
            y[k] => setup(k)
            cover[_] => master()
            capacity[k] => subproblem(k)
        end
        space = BranchCutPriceWorkspace(decomp, BranchCutPriceConfig())
        cg_output = run_column_generation(space.ws)
        @test cg_output.status == Vertigo.ColGen.optimal
        @test cg_output.master_lp_obj ≈ 1.5 atol=1e-6

        cut = SeparatedCut{VariableRef}(Dict(y[K] => 1.0), MOI.GreaterThan(2.0))
        cut_row = _add_robust_cut!(space, cut)

        MOI.optimize!(space.backend)
        @test MOI.get(space.backend, MOI.TerminationStatus()) == MOI.OPTIMAL
        @test MOI.get(space.backend, MOI.ObjectiveValue()) ≈ 2.0 atol=1e-6

        # The cost of y is 1 and the dual of the cut 0.25: 1 - 0.25 = 0.75.
        dual_sol = MasterDualSolution(
            DualMoiSolution(0.5, Dict(cut_row => 0.25)), TaggedCI[]
        )
        sp_id = sp_ids[K]
        reduced_costs = _compute_sp_reduced_costs(space.ws, Phase2(), dual_sol, sp_id)
        _, sp_y = Vertigo.mapped_subproblem_var(decomp, y[K])
        @test reduced_costs[sp_y] ≈ 0.75 atol=1e-10
    end
end

function test_cut_separation()
    test_cut_separation_after_column_insertion()
    test_cut_separation_max_cut_rounds()
    test_cut_separation_pure_master_variable()
    test_original_values_pure_master_variable()
    test_node_info()
    test_cut_separation_setup_variable()
end
