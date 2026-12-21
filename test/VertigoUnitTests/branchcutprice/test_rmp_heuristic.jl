# One machine, one task: the pool and the pure master variables are filled
# by hand in each test, and the master objective constant is 0.
_one_task_gap_context() = build_gap_context(
    GAPInstance(1, 1, fill(1.0, 1, 1), fill(1.0, 1, 1), [1.0])
)

function test_rmp_heuristic()
    @testset "[rmp_heuristic] columns are costed" begin
        ws = _one_task_gap_context()
        mv1 = _add_test_column!(ws, 800, 1, 7.0)
        mv2 = _add_test_column!(ws, 801, 1, 3.0)
        var_values = Dict{MOI.VariableIndex,Float64}(mv1 => 1.0, mv2 => 2.0)

        # 7.0*1 + 3.0*2 = 13.0
        @test _master_objective(ws.decomp, ws.pool, var_values) ≈ 13.0 atol=1e-10
    end

    @testset "[rmp_heuristic] pure master variables are costed" begin
        ws = _one_task_gap_context()
        mv = _add_test_column!(ws, 830, 1, 5.0)
        pmv_int = _add_test_pure_master_var!(ws, 831, 3.0, true)
        pmv_cont = _add_test_pure_master_var!(ws, 832, 4.0, false)
        var_values = Dict{MOI.VariableIndex,Float64}(
            mv => 1.0, pmv_int => 2.0, pmv_cont => 0.75
        )

        # 5.0*1 + 3.0*2 + 4.0*0.75 = 14.0
        @test _master_objective(ws.decomp, ws.pool, var_values) ≈ 14.0 atol=1e-10
    end

    @testset "[rmp_heuristic] master objective constant is counted" begin
        ws = _one_task_gap_context()
        MOI.modify(
            master_model(ws.decomp),
            MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}(),
            MOI.ScalarConstantChange(100.0)
        )
        mv = _add_test_column!(ws, 840, 1, 7.0)
        var_values = Dict{MOI.VariableIndex,Float64}(mv => 1.0)

        # 100 + 7.0*1 = 107.0
        @test _master_objective(ws.decomp, ws.pool, var_values) ≈ 107.0 atol=1e-10
    end
end

# A workspace whose master holds the columns `(machine, tasks)` and the
# artificial variables of Phase 0.
function _rmp_heuristic_space(cost, columns_tasks)
    nb_machines, nb_tasks = size(cost)
    inst = GAPInstance(
        nb_machines, nb_tasks, cost, ones(nb_machines, nb_tasks),
        fill(Float64(nb_tasks), nb_machines)
    )
    space = BranchCutPriceWorkspace(build_gap_decomp(inst), BranchCutPriceConfig())
    decomp = space.ws.decomp
    Vertigo.ColGen.setup_reformulation!(space.ws, Phase0())
    sols = map(columns_tasks) do (k, tasks)
        sp_id = PricingSubproblemId(k)
        entries = [(subproblem_variables(decomp, sp_id)[t], 1.0) for t in tasks]
        Vertigo.ColGen.PricingPrimalSolution(
            sp_id, Vertigo.Reformulation._SpSolution(sp_id, 0.0, entries)
        )
    end
    Vertigo.ColGen.insert_columns!(
        space.ws, Phase0(), Vertigo.ColGen.GeneratedColumns(sols)
    )
    return space
end

# The heuristic only reads the status of the output.
_optimal_colgen_output() = run_column_generation(_one_task_gap_context())

_count_bounds(model, set) = MOI.get(model, MOI.NumberOfConstraints{MOI.VariableIndex,set}())

function test_rmp_heuristic_artificial_variables()
    @testset "[rmp_heuristic] columns without an integer solution" begin
        # Each task is in two of the three columns: 1/2 of each is feasible,
        # and no integer choice covers every task exactly once.
        space = _rmp_heuristic_space(
            ones(3, 3), [(1, [1, 2]), (2, [2, 3]), (3, [1, 3])]
        )
        master = space.backend
        MOI.optimize!(master)
        # By hand: 1/2 of three columns of cost 2.
        @test MOI.get(master, MOI.ObjectiveValue()) ≈ 3.0 atol=1e-6
        nb_upper_bounds = _count_bounds(master, MOI.LessThan{Float64})

        @test isnothing(solve_restricted_master_ip!(space, _optimal_colgen_output(), 60.0))

        @test _count_bounds(master, MOI.LessThan{Float64}) == nb_upper_bounds
        @test _count_bounds(master, MOI.Integer) == 0
        for art_var in Vertigo.ColGen.artificial_variables(space.ws)
            lower = MOI.ConstraintIndex{MOI.VariableIndex,MOI.GreaterThan{Float64}}(art_var.value)
            @test MOI.get(master, MOI.ConstraintSet(), lower) == MOI.GreaterThan(0.0)
        end
        MOI.optimize!(master)
        @test MOI.get(master, MOI.ObjectiveValue()) ≈ 3.0 atol=1e-6
    end

    @testset "[rmp_heuristic] a solution dearer than the artificial variables" begin
        # The only column costs 50000, an artificial variable 10000: left free,
        # it would be the optimum of the integer problem, then refused.
        space = _rmp_heuristic_space(fill(50_000.0, 1, 1), [(1, [1])])
        sol = solve_restricted_master_ip!(space, _optimal_colgen_output(), 60.0)
        @test !isnothing(sol)
        @test sol.obj_value ≈ 50_000.0 atol=1e-6
    end
end

# A master with one column λ of cost 5 that covers the only row, λ = 1, and the
# artificial variables of Phase 0. Its solver is a mock: `solution(λ, art_vars)`
# gives the value of each variable in the solution it returns.
function _mock_rmp_heuristic_space(solution; config...)
    mock = MOI.Utilities.MockOptimizer(
        MOI.Utilities.UniversalFallback(MOI.Utilities.Model{Float64}())
    )
    MOI.set(mock, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    λ = MOI.add_variable(mock)
    MOI.add_constraint(mock, λ, MOI.GreaterThan(0.0))
    row = MOI.add_constraint(mock, 1.0 * λ, MOI.EqualTo(1.0))
    conv_ub = MOI.add_constraint(mock, 1.0 * λ, MOI.LessThan(1.0))
    conv_lb = MOI.add_constraint(mock, 1.0 * λ, MOI.GreaterThan(0.0))
    MOI.set(mock, MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}(), 5.0 * λ)

    builder = DWReformulationBuilder{Nothing}(minimize=true)
    sp_id = PricingSubproblemId(1)
    add_subproblem!(builder, sp_id, 0.0, 0.0, 1.0)
    add_coupling_constraint!(builder, row, 1.0)
    decomp = build(builder)
    set_models!(decomp, mock, Dict{PricingSubproblemId,Any}(),
        Dict(sp_id => TaggedCI(conv_ub)), Dict(sp_id => TaggedCI(conv_lb))
    )
    sp_sol = Vertigo.Reformulation._SpSolution(sp_id, 5.0, [(MOI.VariableIndex(1), 1.0)])

    space = BranchCutPriceWorkspace(decomp, BranchCutPriceConfig(; config...))
    record_column!(space.ws.pool, λ, sp_id, sp_sol, 5.0)
    Vertigo.ColGen.setup_reformulation!(space.ws, Phase0())
    art_vars = Vertigo.ColGen.artificial_variables(space.ws)
    MOI.Utilities.set_mock_optimize!(mock, function (mock)
        MOI.set(mock, MOI.TerminationStatus(), MOI.OPTIMAL)
        MOI.set(mock, MOI.ResultCount(), 1)
        MOI.set(mock, MOI.PrimalStatus(), MOI.FEASIBLE_POINT)
        for (variable, value) in solution(λ, art_vars)
            MOI.set(mock, MOI.VariablePrimal(), variable, value)
        end
    end)
    return space
end

function test_rmp_heuristic_artificial_variable_noise()
    @testset "[rmp_heuristic] an artificial variable at 1e-8 is not counted" begin
        # The solver keeps an artificial variable at 0 up to its tolerance:
        # at 1e-8, its cost of 10000 adds 1e-4 to the objective value.
        space = _mock_rmp_heuristic_space() do λ, art_vars
            [λ => 1.0; first(art_vars) => 1e-8; [a => 0.0 for a in art_vars[2:end]]]
        end
        sol = solve_restricted_master_ip!(space, _optimal_colgen_output(), 60.0)
        @test !isnothing(sol)
        @test sol.obj_value ≈ 5.0 atol=1e-10
    end

    @testset "[rmp_heuristic] the value is the cost of the rounded solution" begin
        # λ is integral up to the tolerance of the solver: the solution kept is
        # λ = 1, of cost 5, not 5 * (1 - 1e-7).
        space = _mock_rmp_heuristic_space() do λ, art_vars
            [λ => 1.0 - 1e-7; [a => 0.0 for a in art_vars]]
        end
        sol = solve_restricted_master_ip!(space, _optimal_colgen_output(), 60.0)
        @test !isnothing(sol)
        @test sol.obj_value ≈ 5.0 atol=1e-10
    end
end

function test_rmp_heuristic_settings()
    @testset "[rmp_heuristic] invalid settings are refused" begin
        @test_throws ArgumentError BranchCutPriceConfig(rmp_frequency = 0)
        @test_throws ArgumentError BranchCutPriceConfig(rmp_time_ratio = 0.0)
        @test_throws ArgumentError BranchCutPriceConfig(rmp_time_ratio = NaN)
        @test_throws ArgumentError BranchCutPriceConfig(rmp_min_time_limit = -1.0)
        @test_throws ArgumentError BranchCutPriceConfig(rmp_min_interval = -1.0)
        @test_throws ArgumentError BranchCutPriceConfig(rmp_node_limit = 0)
    end
    # The last run ended at node 1 and at second 1000.
    for (name, nodes, now, last_run, expected) in [
        ("the first run ignores the interval", 1, 1000.0, false, true),
        ("enough nodes and seconds", 11, 1005.0, true, true),
        ("not enough nodes", 10, 1005.0, true, false),
        ("not enough seconds", 11, 1004.0, true, false),
    ]
        @testset "[rmp_heuristic] due: $name" begin
            space = BranchCutPriceWorkspace(
                build_gap_decomp(GAPInstance(1, 1, ones(1, 1), ones(1, 1), [1.0])),
                BranchCutPriceConfig(rmp_frequency = 10, rmp_min_interval = 5.0)
            )
            space.last_rmp_end = 1000.0
            space.nodes_explored = nodes
            if last_run
                space.next_rmp_node = 11
            end
            @test _is_rmp_heuristic_due(space, now) == expected
        end
    end
    # 200 seconds since the last run: 15% of them are 30 seconds, and the minimum
    # is 2 seconds.
    for (name, ratio, limit, time_left, expected) in [
        ("the ratio", 0.15, 60.0, Inf, 30.0),
        ("the minimum", 0.001, 60.0, Inf, 2.0),
        ("the absolute limit", 0.15, 10.0, Inf, 10.0),
        ("an absolute limit below the minimum", 0.15, 0.5, Inf, 0.5),
        ("the end of the search", 0.15, 60.0, 5.0, 5.0),
        ("no ratio", Inf, 60.0, Inf, 60.0),
        ("a search out of time", 0.15, 60.0, -1.0, 0.0),
    ]
        @testset "[rmp_heuristic] time limit set by $name" begin
            space = BranchCutPriceWorkspace(
                build_gap_decomp(GAPInstance(1, 1, ones(1, 1), ones(1, 1), [1.0])),
                BranchCutPriceConfig(
                    rmp_time_ratio = ratio, rmp_time_limit = limit,
                    rmp_min_time_limit = 2.0
                )
            )
            space.last_rmp_end = 1000.0
            space.deadline = 1200.0 + time_left
            @test _rmp_time_limit(space, 1200.0) ≈ expected atol=1e-10
        end
    end
end

# Issue #258: with a limit in nodes, only the deadline of the search is in seconds.
function test_rmp_heuristic_node_limit()
    @testset "[rmp_heuristic] a node limit replaces the limits in seconds" begin
        space = BranchCutPriceWorkspace(
            build_gap_decomp(GAPInstance(1, 1, ones(1, 1), ones(1, 1), [1.0])),
            BranchCutPriceConfig(
                rmp_node_limit = 7, rmp_time_limit = 0.5, rmp_min_interval = 5.0
            )
        )
        space.last_rmp_end = 1000.0
        space.next_rmp_node = 11
        space.nodes_explored = 11
        @test _is_rmp_heuristic_due(space, 1000.0)
        @test _rmp_time_limit(space, 1000.0) == Inf
        space.deadline = 1003.0
        @test _rmp_time_limit(space, 1000.0) ≈ 3.0 atol=1e-10
    end

    @testset "[rmp_heuristic] the node limit is given to the solver, then removed" begin
        limits = Any[]
        space = _mock_rmp_heuristic_space(; rmp_node_limit = 7) do λ, art_vars
            [λ => 1.0; [a => 0.0 for a in art_vars]]
        end
        mock = space.backend
        solve! = mock.optimize!
        MOI.Utilities.set_mock_optimize!(mock, function (mock)
            push!(limits, MOI.get(mock, MOI.NodeLimit()))
            solve!(mock)
        end)
        @test !isnothing(solve_restricted_master_ip!(space, _optimal_colgen_output(), Inf))
        @test limits == [7]
        @test isnothing(MOI.get(mock, MOI.NodeLimit()))
    end
end

# Branch at node 5, where the columns {task 1}, {tasks 1, 2} and {task 2} of
# machine 1 are all at 0.5: x is integral, the columns are not. The only integer
# solution they make is {tasks 1, 2}, of cost 3, which is the bound of the node.
function _branch_at_unbranchable_node(next_rmp_node)
    space = _rmp_heuristic_space([1.0 2.0], [(1, [1]), (1, [1, 2]), (1, [2])])
    # The output of another run, with the master values of this one.
    cg_output = _optimal_colgen_output()
    values = Vertigo.ColGen.master_lp_primal_values(cg_output)
    empty!(values)
    for (col_var, _) in columns(space.ws.pool)
        values[col_var] = 0.5
    end
    node = Vertigo.TreeSearch.new_root(space)
    node.dual_bound = 3.0
    node.user_data = Vertigo.BranchCutPrice.BPNodeData()
    node.user_data.cg_output = cg_output
    space.nodes_explored = 5
    space.next_rmp_node = next_rmp_node
    Vertigo.TreeSearch.branch!(space, node)
    return space
end

function test_rmp_heuristic_at_unbranchable_node()
    @testset "[rmp_heuristic] runs at an unbranchable node before it is due" begin
        space = _branch_at_unbranchable_node(11)
        @test space.incumbent.obj_value ≈ 3.0 atol=1e-6
        @test isempty(space.unbranchable_node_bounds)
        @test space.next_rmp_node == 15
    end

    @testset "[rmp_heuristic] does not run twice at an unbranchable node" begin
        # The default frequency is 10: a run at node 5 sets the next one to 15.
        space = _branch_at_unbranchable_node(15)
        @test isnothing(space.incumbent)
        @test length(space.unbranchable_node_bounds) == 1
    end
end
