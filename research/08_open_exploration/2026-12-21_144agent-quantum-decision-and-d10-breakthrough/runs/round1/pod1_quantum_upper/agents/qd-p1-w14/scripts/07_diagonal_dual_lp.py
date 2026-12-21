#!/usr/bin/env python3
"""Solve the exact LP for the optimal DIAGONAL dual of the m=11 K-lift.

Dual: min b^T z  s.t.  A^T z = -q,  z_psd(diagonal) >= 0,  z_ineq >= 0.
If a diagonal PSD dual is optimal this LP returns the true SDP dual optimum
(let alone the best diagonal bound).  Both the as-built 53-row and the
tightened 746-row equality systems are solved.
"""
from __future__ import annotations
import json, time
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
ROOT = HERE.parents[8]
EXP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
A = sp.load_npz(EXP / "A.npz").tocsr()
with open(EXP / "block_metadata.json") as f:
    meta = json.load(f)
psd_end = int(meta["psd_end_row"]); neq = int(meta["n_zero_rows"]); nineq = int(meta["n_nonneg_rows"])
q = np.load(EXP / "q.npy"); bvec = np.load(EXP / "b.npy")
A_psd = A[:psd_end, :]; A_eq = A[psd_end:psd_end + neq, :]; A_ineq = A[psd_end + neq:psd_end + neq + nineq, :]
nz = np.nonzero(bvec)[0]
print("b nonzero rows", nz, bvec[nz])
diag_rows = []
for pm in meta["psd_meta"]:
    d = int(pm["nreal"]); r0 = int(pm["row_start"])
    r = 0
    for i in range(d):
        for j in range(i, d):
            if i == j:
                diag_rows.append(r0 + r)
            r += 1
diag_rows = np.array(diag_rows)
row_pos = {int(r): k for k, r in enumerate(diag_rows)}
Adiag = A_psd[diag_rows, :]
A_aug = sp.load_npz(OUT / "augmented_rows_basis.npz").tocsr()

def solve(eqname, eqmat):
    t0 = time.time()
    M = sp.hstack([Adiag.T, eqmat.T, A_ineq.T], format="csc")
    n = M.shape[1]
    c = np.zeros(n)
    for r in nz:
        r = int(r)
        if r in row_pos:
            c[row_pos[r]] += 1.0
        elif r >= psd_end + neq:
            c[771 + eqmat.shape[0] + (r - (psd_end + neq))] += 1.0
        else:
            raise RuntimeError(f"b nonzero in unexpected row {r}")
    bounds = [(0, None)] * len(diag_rows) + [(None, None)] * eqmat.shape[0] + [(0, None)] * nineq
    res = linprog(c, A_eq=M, b_eq=(-q).astype(float), bounds=bounds, method="highs",
                  options={"presolve": True, "dual_feasibility_tolerance": 1e-9, "primal_feasibility_tolerance": 1e-9})
    out = {"status": int(res.status), "message": str(res.message), "fun": (float(res.fun) if res.fun is not None else None),
           "shape": [int(M.shape[0]), int(M.shape[1])], "time_s": round(time.time() - t0, 1)}
    if res.x is not None:
        z = res.x
        stat = M @ z + q
        out["stationarity_inf"] = float(np.max(np.abs(stat)))
        out["min_diag_dual"] = float(np.min(z[:len(diag_rows)]))
        out["min_lambda"] = float(np.min(z[771 + eqmat.shape[0]:]))
        out["diag_nonneg_count"] = int(np.sum(z[:len(diag_rows)] > 1e-12))
        out["lambda_positive_count"] = int(np.sum(z[771 + eqmat.shape[0]:] > 1e-12))
        out["D_from_c"] = float(c @ z)
        out["b_dot_z"] = float(c @ z)
        np.save(OUT / f"diagonal_dual_lp_{eqname}_x.npy", z)
    print(eqname, out, flush=True)
    return out

results = {"diag_unknowns": len(diag_rows),
           "asbuilt53": solve("asbuilt53", A_eq),
           "tightened746": solve("tightened746", A_aug)}
with open(OUT / "diagonal_dual_lp.json", "w") as f:
    json.dump(results, f, indent=1)
