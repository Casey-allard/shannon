#!/usr/bin/env python3
"""Evaluate the old (prior) degree-4 K-lift PSD/inequality/equality constraints
at the round-1 SCS candidate x_full, and check whether that point is old-feasible
to numerical tolerance while violating K_V by -0.0426."""
from __future__ import annotations
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vq_full as V  # noqa: E402

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = (ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
P1_OUT = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
R2_MODEL = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
OUT = HERE.parent / "outputs"
ARR = OUT / "arrays"
x = np.load(ARR / "x_full_scs.npy").astype(np.float64)

with np.load(P1_OUT / "Aord_clean.npz", allow_pickle=True) as z:
    shape = tuple(int(t) for t in z["shape"])
    A = sp.csc_matrix((z["data"], z["indices"], z["indptr"]), shape=shape)
with np.load(P1_OUT / "row_split.npz", allow_pickle=True) as z:
    psd_end = int(z["psd_end"])
print("Aord_clean", A.shape, "psd_end", psd_end, "nnz", A.nnz, flush=True)

# Aord_clean row order (clean_build.py): [53 equality rows, 44 nonneg rows,
# 19496 PSD rows].  b = bord.npy.  Sign convention: PSD rows store A=-R with
# slack b-Ax = svec(B(x)); nonneg rows slack b-Ax >= 0; equality rows Ax=b.
bord = np.load(P1_OUT / "bord.npy").astype(np.float64)
neq, nineq = 53, 44
n_psd_rows = psd_end  # 19496
psd_start = neq + nineq
assert A.shape[0] == psd_start + n_psd_rows
print("bord nonzero rows", np.where(np.abs(bord) > 0)[0][:10], "vals", bord[np.abs(bord) > 0][:5])
# old PSD rows are A[97:], convention A=-R
rhs = (bord[psd_start:] - A[psd_start:] @ x).ravel()  # = svec(B(x))
old_dims = [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
assert sum(d * (d + 1) // 2 for d in old_dims) == psd_end
labels_old = ["old:A1_triv", "old:A1_std", "old:A2_triv", "old:A2_std",
              "old:B1_triv", "old:B1_std", "old:B2_triv", "old:B2_std",
              "old:E_triv", "old:E_std", "old:M2_triv", "old:M2_std",
              "clique_K:A1_triv", "clique_K:A1_std", "clique_K:A2_triv", "clique_K:A2_std",
              "clique_K:B1_triv", "clique_K:B1_std", "clique_K:B2_triv", "clique_K:B2_std",
              "clique_K:E_triv", "clique_K:E_std"]


def svec_to_sym(v, n):
    M = np.zeros((n, n))
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


old_blocks = []
r = 0
for lab, d in zip(labels_old, old_dims):
    nr = d * (d + 1) // 2
    Mat = svec_to_sym(rhs[r:r + nr], d)
    ev = np.linalg.eigvalsh(Mat)
    old_blocks.append({"label": lab, "dim_realified": d, "row_start": r, "row_count": nr,
                       "min_eig": float(ev[0]), "max_eig": float(ev[-1])})
    r += nr
print("old PSD blocks at SCS candidate:")
for b in old_blocks:
    print(f"  {b['label']:22s} dim={b['dim_realified']:2d} min_eig={b['min_eig']:+.6e} max={b['max_eig']:.4f}")
print("old PSD min over blocks:", min(b["min_eig"] for b in old_blocks))

# equality rows 0:53 and inequality rows 53:97
eq_rows = A[:neq]
ineq_rows = A[neq:psd_start]
eq_res = eq_rows @ x - bord[:neq]
slack = bord[neq:psd_start] - ineq_rows @ x
print("equality max|Ax-b|", float(np.max(np.abs(eq_res))), "norm", float(np.linalg.norm(eq_res)))
print("ineq slack min", float(np.min(slack)), "max neg viol", float(max(0.0, -np.min(slack))))
# cross-check round2 exported Aineq44 (same old constraint rows)
Aineq_r2 = sp.load_npz(R2_MODEL / "VQ_full_Aineq44.npz").toarray()
b_ineq_r2 = np.load(R2_MODEL / "VQ_full_bineq.npy").astype(np.float64)
print("Aineq44 shape", Aineq_r2.shape, "max|Aord_ineq-Aineq44|", float(np.max(np.abs(ineq_rows.toarray() - Aineq_r2))))
print("ineq slack r2 min", float(np.min(b_ineq_r2 - Aineq_r2 @ x)))
# also Ared @ xr vs A @ x consistency
with np.load(P1_OUT / "scs_probe_x.npz") as z:
    xr = z["x"]
with np.load(P1_OUT / "Ared.npz", allow_pickle=True) as z:
    shape2 = tuple(int(t) for t in z["shape"])
    Ared = sp.csc_matrix((z["data"], z["indices"], z["indptr"]), shape=shape2)
print("consistency max|A@x - Ared@xr|", float(np.max(np.abs(A @ x - Ared @ xr))))

res = {
    "old_PSD_blocks": old_blocks,
    "old_PSD_min_eig": float(min(b["min_eig"] for b in old_blocks)),
    "n_old_PSD_blocks_negative": int(sum(1 for b in old_blocks if b["min_eig"] < -1e-9)),
    "old_ineq_min_slack": float(np.min(slack)),
    "old_ineq_max_violation": float(max(0.0, -np.min(slack))),
    "old_eq_max_abs_residual": float(np.max(np.abs(eq_res))),
    "old_eq_norm_residual": float(np.linalg.norm(eq_res)),
}
with open(OUT / "old_constraints_audit.json", "w") as fh:
    json.dump(res, fh, indent=2)
print("saved old_constraints_audit.json")
