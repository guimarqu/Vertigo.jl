# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: ExactStage, ColGenPhaseIterator, ColGenPhaseOutput,
    UnboundedProblemError, new_phase_output, next_phase, run_colgen_iteration!,
    setup_stabilization!, stop_colgen_phase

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
        @test output.master_lp_obj == -Inf
        @test stop_colgen_phase(ws, Phase0(), output, nothing, nothing, 2)
    end
    @testset "[unbounded_master] Phase 1 follows an unbounded Phase 0" begin
        ws, output = _unbounded_phase0_iteration()
        phase_output = _phase_output(ws, Phase0(), output)
        @test phase_output.has_artificial_vars
        @test !phase_output.colgen_converged
        @test next_phase(ColGenPhaseIterator(0), Phase0(), phase_output) isa Phase1
    end
    @testset "[unbounded_master] an unbounded master in $phase throws" for
            phase in (Phase1(), Phase2())
        ws, output = _unbounded_phase0_iteration()
        @test_throws UnboundedProblemError _phase_output(ws, phase, output)
    end
end
