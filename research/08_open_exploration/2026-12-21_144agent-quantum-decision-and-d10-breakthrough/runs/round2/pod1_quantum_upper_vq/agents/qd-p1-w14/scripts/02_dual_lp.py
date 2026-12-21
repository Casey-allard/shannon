#!/usr/bin/env python3
"""Round-2 qd-p1-w14: diagonal / block-invariant dual LP for the VQ-strengthened model.

Dual (max p, min -p):  A^T z = -q, z_psd in PSD cone, lam>=0, y free;
objective D = b_psd^T z_psd + b_ineq^T lam.  Diagonal ansatz: only diagonal
svec entries of each PSD block (sum nreal = 1219) plus eq/ineq multipliers.
Also block-scalar identity ansatz (32 block scalars).  Writes outputs/dual_lp.json.
"""
from __future__ import annotations
import json, time
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
AG = HERE.parent
MODEL = AG.parent.parent / "model"
OUT = AG / "outputs"
with open(MODEL / "VQ_psd_labels.json") as f:
    labels = json.load(f)["labels"]
dims = [int(x) for x in np.load(MODEL / "VQ_psd_dims.npy")]
Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
q = np.load(MODEL / "VQ_full_q.npy"); bpsd = np.load(MODEL / "VQ_full_bpsd.npy"); bineq = np.load(MODEL / "VQ_full_bineq.npy")
r0 = 0; diag_rows = []; block_diag = []
for lab, d in zip(labels, dims):
    rc = d * (d + 1) // 2
    cur = []
    r = 0
    for i in range(d):
        for j in range(i, d):
            if i == j: cur.append(r0 + r)
            r += 1
    assert r == rc
    diag_rows += cur; block_diag.append(cur); r0 += rc
assert r0 == Apsd.shape[0] == 33048
print("blocks", len(dims), "diag entries", len(diag_rows), "psd rows", r0)

def solve(name, cols, zmap, c):
    t0 = time.time()
    M = sp.hstack([cols.T, Aeq.T, Aineq.T], format="csc")
    n = M.shape[1]
    nz = len(dims) if name == "block_scalar" else len(diag_rows)
    bounds = [(0, None)] * nz + [(None, None)] * Aeq.shape[0] + [(0, None)] * Aineq.shape[0]
    res = linprog(c, A_eq=M, b_eq=(-q).astype(float), bounds=bounds, method="highs",
                  options={"presolve": True, "dual_feasibility_tolerance": 1e-9, "primal_feasibility_tolerance": 1e-9})
    out = {"status": int(res.status), "message": str(res.message), "fun": (float(res.fun) if res.fun is not None else None),
           "shape": [int(M.shape[0]), int(M.shape[1])], "time_s": round(time.time() - t0, 1)}
    if res.x is not None:
        z = res.x
        out["stationarity_inf"] = float(np.max(np.abs(M @ z + q)))
        out["min_dual_nonneg"] = float(np.min(z[:nz]))
        out["n_positive_psd_entries"] = int(np.sum(z[:nz] > 1e-12))
        out["n_positive_lambda"] = int(np.sum(z[nz + Aeq.shape[0]:] > 1e-12))
        out["n_nonzero_eq_mult"] = int(np.sum(np.abs(z[nz:nz + Aeq.shape[0]]) > 1e-12))
        # nonzero structure summary
        out["psd_positive"] = [(str(labels[k]) if name == "block_scalar" else "diag", float(v)) for k, v in enumerate(z[:nz]) if v > 1e-12][:40]
        out["lambda_positive"] = [(int(k), float(v)) for k, v in enumerate(z[nz + Aeq.shape[0]:]) if v > 1e-12][:40]
        np.save(OUT / f"dual_lp_{name}_x.npy", z)
    print(name, json.dumps({k: v for k, v in out.items() if k not in ("message",)}), flush=True)
    return out

# diagonal ansatz
c_diag = np.zeros(len(diag_rows) + Aeq.shape[0] + Aineq.shape[0])
dpos = {int(r): k for k, r in enumerate(diag_rows)}
for rr in np.nonzero(bpsd)[0]:
    c_diag[dpos[int(rr)]] += float(bpsd[rr])
for kk in np.nonzero(bineq)[0]:
    c_diag[len(diag_rows) + Aeq.shape[0] + int(kk)] += float(bineq[kk])
Adiag = Apsd[diag_rows, :]
diag_res = solve("diagonal", Adiag, None, c_diag)

# block scalar identity ansatz: dual block = s_k * I (svec diagonal entries = s_k)
rows_b = []
for cur in block_diag:
    v = np.asarray(Apsd[cur, :].sum(axis=0)).ravel()
    rows_b.append(v)
Bscalar = sp.csr_matrix(np.vstack(rows_b))
c_bs = np.zeros(len(dims) + Aeq.shape[0] + Aineq.shape[0])
for kk, rr in enumerate(np.nonzero(bpsd)[0]):
    # find block index containing rr
    pass
# sum of bpsd over each block's diagonal rows
for bi, cur in enumerate(block_diag):
    c_bs[bi] = float(bpsd[cur].sum())
for kk in np.nonzero(bineq)[0]:
    c_bs[len(dims) + Aeq.shape[0] + int(kk)] += float(bineq[kk])
bs_res = solve("block_scalar", Bscalar, None, c_bs)

res = {"n_blocks": len(dims), "psd_rows": r0, "n_diag_dual_entries": len(diag_rows),
       "n_eq": int(Aeq.shape[0]), "n_ineq": int(Aineq.shape[0]),
       "diagonal": diag_res, "block_scalar": bs_res}
with open(OUT / "dual_lp.json", "w") as f:
    json.dump(res, f, indent=1)
