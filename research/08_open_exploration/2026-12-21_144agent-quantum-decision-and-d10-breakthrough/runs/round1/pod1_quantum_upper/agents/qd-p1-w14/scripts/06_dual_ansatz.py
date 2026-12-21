#!/usr/bin/env python3
"""Test small invariant / diagonal dual certificate ansatze for the m=11 K lift.

Dual of max p (min -p): find z = (S_k>=0, y free, lam>=0) with
   A_psd^T z_psd + A_eq^T y + A_ineq^T lam = -q,   b^T z <= 0.
Ansatz 1 (block-scalar): S_k = s_k I (22 + equality + ineq unknowns).
Ansatz 2 (diagonal): S_k diagonal in the realified block basis
                    (sum nreal = 771 + equality + ineq unknowns).
We test whether the stationarity equation A^T z = -q is solvable at all
(unconstrained least squares); if the minimal residual is nonzero the
ansatz cannot produce any dual certificate. Both the as-built 53-row equality
system and the tightened 746-row augmented system are tested.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import lsqr

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
ROOT = HERE.parents[8]
EXP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
A = sp.load_npz(EXP / "A.npz").tocsr()
with open(EXP / "block_metadata.json") as f:
    meta = json.load(f)
psd_end = int(meta["psd_end_row"])
neq = int(meta["n_zero_rows"]); nineq = int(meta["n_nonneg_rows"])
q = np.load(EXP / "q.npy")
bvec = np.load(EXP / "b.npy")
assert A.shape == (19593, 4957)
A_psd = A[:psd_end, :]
A_eq = A[psd_end:psd_end + neq, :]
A_ineq = A[psd_end + neq:psd_end + neq + nineq, :]
print("A", A.shape, "psd rows", psd_end, "eq", neq, "ineq", nineq)

# diagonal row indices per block
diag_rows = []
block_diag_rows = []
for pm in meta["psd_meta"]:
    d = int(pm["nreal"]); r0 = int(pm["row_start"]); rc = int(pm["row_count"])
    assert rc == d * (d + 1) // 2, (pm["label"], d, rc)
    cur = []
    r = 0
    for i in range(d):
        for j in range(i, d):
            if i == j:
                cur.append(r0 + r)
            r += 1
    diag_rows += cur
    block_diag_rows.append(cur)
print("diag rows", len(diag_rows), "block diag rows", [len(x) for x in block_diag_rows])

A_aug = sp.load_npz(OUT / "augmented_rows_basis.npz").tocsr()  # 746 x 4957
results = {"n_vars": int(A.shape[1]), "n_psd_rows": int(psd_end),
           "diag_unknowns": len(diag_rows), "block_scalar_unknowns": len(block_diag_rows),
           "n_eq_asbuilt": neq, "n_eq_tightened": int(A_aug.shape[0]), "n_ineq": nineq}

def solve_ansatz(name, cols_psd, eq_mat, ineq_mat):
    t0 = time.time()
    M = sp.hstack([cols_psd.T, eq_mat.T, ineq_mat.T], format="csc")
    rhs = -q.astype(np.float64)
    res = lsqr(M, rhs, atol=1e-13, btol=1e-13, iter_lim=5000, show=False)
    rnorm = float(np.linalg.norm(M @ res[0] - rhs))
    out = {"shape": [int(M.shape[0]), int(M.shape[1])], "nnz": int(M.nnz),
           "lsqr_istop": int(res[1]), "lsqr_itn": int(res[2]),
           "stationarity_residual_l2": rnorm, "rhs_norm": float(np.linalg.norm(rhs)),
           "time_s": round(time.time() - t0, 1)}
    return out

# ansatz 1: block-scalar identity duals
Bscalar = []
for cur in block_diag_rows:
    v = A_psd[cur, :].sum(axis=0)
    Bscalar.append(np.asarray(v).ravel())
Bscalar = sp.csr_matrix(np.vstack(Bscalar))
results["block_scalar"] = {}
for tag, eqm in (("asbuilt53", A_eq), ("tightened746", A_aug)):
    results["block_scalar"][tag] = solve_ansatz("block_scalar", Bscalar, eqm, A_ineq)
    print("block_scalar", tag, results["block_scalar"][tag], flush=True)

# ansatz 2: diagonal dual blocks
Adiag = A_psd[diag_rows, :]
results["diagonal"] = {}
for tag, eqm in (("asbuilt53", A_eq), ("tightened746", A_aug)):
    results["diagonal"][tag] = solve_ansatz("diagonal", Adiag, eqm, A_ineq)
    print("diagonal", tag, results["diagonal"][tag], flush=True)

# full dual sanity on as-built (all psd rows)
results["full_sanity"] = solve_ansatz("full", A_psd, A_eq, A_ineq)
print("full_sanity", results["full_sanity"], flush=True)

with open(OUT / "dual_ansatz.json", "w") as f:
    json.dump(results, f, indent=1)
