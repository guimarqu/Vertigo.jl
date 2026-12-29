# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    create_branching_children(id_counter, parent, orig_var, x_val,
                              ws, dual_bound, cut_tracker)

Create left and right child nodes by branching on original variable
`orig_var`. Each child adds a robust branching constraint as a
`LocalCut` via tuple diffs `(DomainChangeDiff, LocalCutChangeDiff)`.

Left child:  Σ_j λ_j · a_{i,j} ≤ ⌊x_val⌋
Right child: Σ_j λ_j · a_{i,j} ≥ ⌈x_val⌉
"""
function create_branching_children(
    id_counter, parent, orig_var, x_val,
    ws, dual_bound, cut_tracker
)
    decomp = bp_decomp(ws)
    pool = bp_pool(ws)
    floor_val = floor(x_val)
    ceil_val = ceil(x_val)

    terms = build_branching_terms(decomp, pool, orig_var)

    # Left child: ≤ floor(x_val)
    id_left = MathOptState.next_id!(cut_tracker)
    left_cut = MathOptState.LocalCut(
        id_left, terms, MOI.LessThan(floor_val), nb_columns(pool)
    )
    left_fwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalCutChangeDiff(
            [MathOptState.AddLocalCutChange(left_cut)],
            MathOptState.RemoveLocalCutChange[]
        )
    )
    left_bwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalCutChangeDiff(
            MathOptState.AddLocalCutChange[],
            [MathOptState.RemoveLocalCutChange(left_cut)]
        )
    )

    # Right child: ≥ ceil(x_val)
    id_right = MathOptState.next_id!(cut_tracker)
    right_cut = MathOptState.LocalCut(
        id_right, terms, MOI.GreaterThan(ceil_val), nb_columns(pool)
    )
    right_fwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalCutChangeDiff(
            [MathOptState.AddLocalCutChange(right_cut)],
            MathOptState.RemoveLocalCutChange[]
        )
    )
    right_bwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalCutChangeDiff(
            MathOptState.AddLocalCutChange[],
            [MathOptState.RemoveLocalCutChange(right_cut)]
        )
    )

    left = TreeSearch.child_node(
        id_counter, parent, left_fwd, left_bwd;
        dual_bound = dual_bound,
        user_data = BPNodeData()
    )
    right = TreeSearch.child_node(
        id_counter, parent, right_fwd, right_bwd;
        dual_bound = dual_bound,
        user_data = BPNodeData()
    )
    return [left, right], [(id_left, orig_var), (id_right, orig_var)]
end
