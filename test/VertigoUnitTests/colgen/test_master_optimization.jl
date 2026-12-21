# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: solve_master_lp!, optimize_master_lp_problem!, get_master,
    get_dual_sol, get_primal_sol, is_unbounded, compute_dual_bound,
    MasterDualSolution, DualMoiSolution

# min 5λ, λ >= 0, one coupling row 1 * λ <= 20000. `solves` holds one function per
# call to the solver, which writes what that call returns.
function _mock_master_workspace(solves...)
    mock = MOI.Utilities.MockOptimizer(
        MOI.Utilities.UniversalFallback(MOI.Utilities.Model{Float64}())
    )
    MOI.set(mock, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    λ = MOI.add_variable(mock)
    row = MOI.add_constraint(mock, 1.0 * λ, MOI.LessThan(20_000.0))
    MOI.set(mock, MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}(), 5.0 * λ)
    nb_solves = Ref(0)
    MOI.Utilities.set_mock_optimize!(mock, [
        function (mock)
            nb_solves[] += 1
            solve(mock, λ, row)
        end for solve in solves
    ]...)

    builder = DWReformulationBuilder{Nothing}(minimize = true)
    add_coupling_constraint!(builder, row, 20_000.0)
    decomp = build(builder)
    set_models!(decomp, mock, Dict{PricingSubproblemId,Any}(),
        Dict{PricingSubproblemId,TaggedCI}(), Dict{PricingSubproblemId,TaggedCI}()
    )
    return ColGenWorkspace(decomp, ColGenConfig()), row, nb_solves
end

function _no_solution(status)
    return (mock, _, _) -> begin
        MOI.set(mock, MOI.TerminationStatus(), status)
        MOI.set(mock, MOI.RawStatusString(), "raw reason")
        MOI.set(mock, MOI.ResultCount(), 0)
    end
end

# λ = 0 is optimal; `dual` is the dual of the row.
_solution(dual) = (mock, _, row) -> MOI.Utilities.mock_optimize!(
    mock, MOI.OPTIMAL, (MOI.FEASIBLE_POINT, [0.0]), MOI.FEASIBLE_POINT,
    (MOI.ScalarAffineFunction{Float64}, MOI.LessThan{Float64}) => [dual]
)

function test_master_optimization_status()
    @testset "[master_optimization] an error names the statuses of the solver" begin
        ws, _, nb_solves = _mock_master_workspace(
            _no_solution(MOI.OTHER_ERROR), _no_solution(MOI.OTHER_ERROR)
        )
        @test_throws ["OTHER_ERROR", "raw reason"] solve_master_lp!(master_model(ws.decomp))
        @test nb_solves[] == 2
    end

    @testset "[master_optimization] a second solve after OTHER_ERROR" begin
        ws, _, nb_solves = _mock_master_workspace(
            _no_solution(MOI.OTHER_ERROR), _solution(0.0)
        )
        @test solve_master_lp!(master_model(ws.decomp)) == MOI.OPTIMAL
        @test nb_solves[] == 2
    end

    @testset "[master_optimization] another status is not solved twice" begin
        ws, _, nb_solves = _mock_master_workspace(_no_solution(MOI.TIME_LIMIT))
        @test_throws "TIME_LIMIT" solve_master_lp!(master_model(ws.decomp))
        @test nb_solves[] == 1
    end

    # Issue #237: GLPK gives no dual solution of an unbounded LP.
    @testset "[master_optimization] an unbounded master without a solution" begin
        ws, _, _ = _mock_master_workspace(_no_solution(MOI.DUAL_INFEASIBLE))
        result = optimize_master_lp_problem!(get_master(ws), ws)
        @test is_unbounded(result)
        @test isnothing(get_primal_sol(result))
        @test isnothing(get_dual_sol(result))
    end
end

function test_master_optimization_duals()
    # A "≤" row has a dual ≤ 0 in minimization. The solver accepts 3e-8, which
    # the right-hand side of 20000 makes worth 6e-4.
    for (name, dual, expected_dual, expected_value) in [
        ("a dual of the wrong sign is 0", 3e-8, 0.0, 0.0),
        ("a small dual of the right sign is kept", -5e-9, -5e-9, -1e-4),
    ]
        @testset "[master_optimization] $name" begin
            ws, row, _ = _mock_master_workspace(_solution(dual))
            dual_sol = get_dual_sol(optimize_master_lp_problem!(get_master(ws), ws)).sol
            @test get(dual_sol.constraint_duals, TaggedCI(row), 0.0) ≈ expected_dual atol=1e-15
            @test dual_sol.obj_value ≈ expected_value atol=1e-12
        end
    end
end

function test_master_optimization_large_objective()
    # Issue #188: the values of the issue, which differ by 4e-16 in relative terms.
    @testset "[master_optimization] rounding of a large dual objective" begin
        decomp = build_pure_master_y_decomp(y -> fix(y, 0))
        y_var = only(pure_master_variables(decomp))
        row = first(pure_master_coupling_coefficients(decomp, y_var)).constraint_id
        duals = Dict{TaggedCI,Float64}(row => 3.7842938018679395e11)
        dual_sol = MasterDualSolution(
            DualMoiSolution(3.784293801867938e11, duals), TaggedCI[]
        )
        ws = ColGenWorkspace(decomp, ColGenConfig())
        sps_db = Dict(sp_id => 0.0 for sp_id in subproblem_ids(decomp))

        @test compute_dual_bound(ws, Phase2(), sps_db, dual_sol) ≈
            3.784293801867938e11 rtol=1e-12
    end
end

function test_master_optimization()
    test_master_optimization_status()
    test_master_optimization_duals()
    test_master_optimization_large_objective()
end
