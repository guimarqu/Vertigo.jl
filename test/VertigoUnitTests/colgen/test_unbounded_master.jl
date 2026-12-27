# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: ExactStage, ColGenOutput, ColGenPhaseIterator,
    ColGenPhaseOutput, MasterIpPrimalSol, master_unbounded,
    moi_termination_status, new_output, new_phase_output, next_phase,
    run_colgen_iteration!, setup_stabilization!, stop_colgen_phase
using Vertigo.BranchCutPrice: BPOutput, UNBOUNDED

# An iteration of Phase 0 on the master of `build_phase_test_context`, where λ₁
# earns 30000. One more unit of λ₁ needs an artificial variable on c1 and one
# on the convexity row c2, 10000 each: it earns 10000, so the master LP is
# unbounded although the problem is not.
function _unbounded_phase0_iteration()
    ws, vars = build_phase_test_context()
    Vertigo.ColGen.setup_reformulation!(ws, Phase0())
    MOI.modify(
        master_model(ws.decomp),
        MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}(),
        MOI.ScalarCoefficientChange(vars.λ1, -30_000.0)
    )
    stab = setup_stabilization!(ws, nothing)
    output = run_colgen_iteration!(ws, Phase0(), ExactStage(), nothing, stab)
    return ws, output
end

_phase_output(ws, phase, output) = new_phase_output(
    ColGenPhaseOutput, ws, true, phase, ExactStage(), output, 2, nothing
)

function test_unbounded_master()
    @testset "[unbounded_master] Phase 0 stops on an unbounded master" begin
        ws, output = _unbounded_phase0_iteration()
        @test output.master_unbounded
        @test stop_colgen_phase(ws, Phase0(), output, nothing, nothing, 2)
    end
    @testset "[unbounded_master] Phase 1 follows an unbounded Phase 0" begin
        ws, output = _unbounded_phase0_iteration()
        phase_output = _phase_output(ws, Phase0(), output)
        @test phase_output.has_artificial_vars
        @test !phase_output.colgen_converged
        @test next_phase(ColGenPhaseIterator(0), Phase0(), phase_output) isa Phase1
    end
    @testset "[unbounded_master] an unbounded master in Phase 0 proves nothing" begin
        ws, output = _unbounded_phase0_iteration()
        phase_output = _phase_output(ws, Phase0(), output)
        @test !phase_output.master_unbounded
    end
    @testset "[unbounded_master] an unbounded master in Phase 2 ends column generation" begin
        ws, output = _unbounded_phase0_iteration()
        phase_output = _phase_output(ws, Phase2(), output)
        @test phase_output.master_unbounded
        @test !phase_output.has_artificial_vars
        @test isnothing(next_phase(ColGenPhaseIterator(0), Phase2(), phase_output))
        colgen_output = new_output(ColGenOutput, ws, phase_output)
        @test colgen_output.status == master_unbounded
        @test isnothing(colgen_output.master_lp_obj)
    end
    test_unbounded_termination_status()
end

# A feasible integer solution of value 5, as both algorithms report it.
_integer_solution() = MasterIpPrimalSol(5.0, Tuple{MOI.VariableIndex,Int}[])

function test_unbounded_termination_status()
    for (name, solution, expected) in [
        ("without", nothing, MOI.INFEASIBLE_OR_UNBOUNDED),
        ("with", _integer_solution(), MOI.DUAL_INFEASIBLE),
    ]
        @testset "[unbounded_master] column generation, $name an integer solution" begin
            output = ColGenOutput(master_unbounded, nothing, nothing, solution, nothing, true)
            @test moi_termination_status(output) == expected
        end
        @testset "[unbounded_master] branch-and-price, $name an integer solution" begin
            output = BPOutput(
                UNBOUNDED, solution, -Inf, 1, nothing, Vertigo.BranchCutPrice.OrderedDict{Symbol,Vertigo.CutStatistics}()
            )
            @test moi_termination_status(output) == expected
        end
    end
end
