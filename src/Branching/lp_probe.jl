# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# ────────────────────────────────────────────────────────────────────────────────────────
# LP-ONLY PROBING (cheap first phase)
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    _run_one_lp_direction(space, candidate, set) -> SBProbeResult

Add a branching constraint for `candidate` with `set`, solve the master LP only,
remove the constraint, and return an `SBProbeResult`.
"""
function _run_one_lp_direction(space, candidate, set)
    ws = space.ws
    backend = space.backend
    decomp = bp_decomp(ws)
    pool = bp_pool(ws)

    terms = build_branching_terms(decomp, pool, candidate.orig_var)
    ci = add_branching_constraint!(
        backend, ws, terms, set, candidate.orig_var
    )

    status = ColGen.solve_master_lp!(backend)
    is_inf = status == MOI.INFEASIBLE || status == MOI.INFEASIBLE_OR_UNBOUNDED
    # Read before removing the constraint, which can invalidate the solution.
    obj = is_inf ? nothing : MOI.get(backend, MOI.ObjectiveValue())
    remove_branching_constraint!(backend, ws, ci)
    return SBProbeResult(obj, obj, is_inf)
end

"""
    probe_candidate(bctx, ::LPProbePhase, space, candidate, parent_lp)

LP probe: solve master LP only (no CG) in both directions.
Uses same state capture/restore as CG probes.
"""
function probe_candidate(
    bctx::BranchingContext, phase::LPProbePhase, space,
    candidate::BranchingCandidate, parent_lp::Float64
)
    snapshot = _capture_probe_state(space.ws)
    basis = capture_basis(space.backend)
    try
        before_probe(bctx, phase, candidate, :left)
        left = _run_one_lp_direction(
            space, candidate,
            MOI.LessThan(candidate.floor_val)
        )
        after_probe(bctx, phase, candidate, :left, left)
        # Restore state so the right probe starts clean.
        _restore_probe_state!(space.ws, snapshot)
        restore_basis!(space.backend, basis)
        before_probe(bctx, phase, candidate, :right)
        right = _run_one_lp_direction(
            space, candidate,
            MOI.GreaterThan(candidate.ceil_val)
        )
        after_probe(bctx, phase, candidate, :right, right)
        return SBCandidateResult(
            candidate, parent_lp, left, right
        )
    finally
        _restore_probe_state!(space.ws, snapshot)
    end
end
