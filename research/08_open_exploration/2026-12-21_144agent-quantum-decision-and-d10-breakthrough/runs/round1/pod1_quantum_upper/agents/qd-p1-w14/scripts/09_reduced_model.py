#!/usr/bin/env python3
"""Equality-eliminated (Schur/nullspace substitution) reduced m=11 K-lift model.

Substitutes x = T_aug u (u in R^4211) into the exported SDP:
   A_red = A @ T,   q_red = T^T q = -T[0,:]  (objective max p, p = T[0,:] u)
   b unchanged.
Also records the facial-reduction block dimension table (771 -> 718 real dims,
19,496 -> 17,449 svec rows).  Writes outputs/reduced_model_nullspace.npz and
outputs/reduced_model_info.json.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from scipy import sparse as sp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
ROOT = HERE.parents[8]
EXP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
A = sp.load_npz(EXP / "A.npz").tocsr()
q = np.load(EXP / "q.npy"); b = np.load(EXP / "b.npy")
T = sp.load_npz(OUT / "augmented_nullspace_T_float.npz").tocsr()
with open(EXP / "block_metadata.json") as f:
    meta = json.load(f)
A_red = (A @ T).tocsr()
q_red = np.asarray(T.T @ q).ravel()
# eliminate explicit zeros
A_red.eliminate_zeros()
psd_end = int(meta["psd_end_row"]); neq = int(meta["n_zero_rows"]); nineq = int(meta["n_nonneg_rows"])
eq_res = A_red[psd_end:psd_end + neq, :]
info = {
    "n_free": int(T.shape[1]), "rank_equalities_removed": 746,
    "A_red_shape": list(A_red.shape), "A_red_nnz": int(A_red.nnz),
    "psd_rows": psd_end, "eq_rows": neq, "ineq_rows": nineq,
    "max_abs_old_equalities_after_substitution": float(np.max(np.abs(eq_res.data))) if eq_res.nnz else 0.0,
    "q_red_nnz": int(np.count_nonzero(q_red)), "q_red_first5": [float(x) for x in q_red[:5]],
    "p_expression_nnz": int(np.count_nonzero(T.getrow(0).data)),
    "facial_reduction": {
        "block_real_dims_before": 771, "block_real_dims_after": 718,
        "svec_rows_before": 19496, "svec_rows_after_expected": 17449,
        "note": "kernel bases in outputs/common_kernel_aug.npz (keys label|aug; augc for affine M2_triv only)."
    },
    "reduced_q_file": "q_red.npy",
    "reduced_A_file": "A_red_nullspace.npz",
    "b_file": "b_original.npy"
}
sp.save_npz(OUT / "A_red_nullspace.npz", A_red)
np.save(OUT / "q_red.npy", q_red)
np.save(OUT / "b_original.npy", b)
with open(OUT / "reduced_model_info.json", "w") as f:
    json.dump(info, f, indent=1)
print(json.dumps(info, indent=1))
