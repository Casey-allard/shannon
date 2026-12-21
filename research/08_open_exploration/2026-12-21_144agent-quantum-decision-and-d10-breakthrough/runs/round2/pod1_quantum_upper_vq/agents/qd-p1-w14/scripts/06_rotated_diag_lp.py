#!/usr/bin/env python3
"""Round-2 qd-p1-w14: small-ansatz dual search in a rotated (S_m-split) diagonal basis.

For the 5 VQ triv blocks the dual PSD block is restricted to be diagonal in the
S_m-invariant/standard orthonormal basis Q=diag(U,U), U=blockdiag(T,T) (with T the
S_m split of the word-space triv sector), while all other 27 blocks keep their
original-basis diagonal duals.  Diagonal PSD matrices are automatically PSD, so the
dual reduces to an LP.  The trivial dual lambda_{Np<=1}=1/49 is feasible, so the
optimum is <= 1/49; we check whether it drops below 1/49.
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
n = Apsd.shape[1]
Cs = {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}
m = 11; K = m - 1

def split_T(irrep):
    c = Cs[irrep]; delta = 1 if irrep == "A1" else 0
    b = delta + 2 * c
    T = np.zeros((b, b))
    if delta: T[0, 0] = 1.0
    for mu in range(c):
        e0 = delta + mu; e1 = delta + c + mu
        T[e0, delta + mu] = 1.0 / np.sqrt(m); T[e1, delta + mu] = np.sqrt(K) / np.sqrt(m)
        T[e0, delta + c + mu] = np.sqrt(K) / np.sqrt(m); T[e1, delta + c + mu] = -1.0 / np.sqrt(m)
    return T

# offsets
offs = {}
r0 = 0
for lab, d in zip(labels, dims):
    offs[lab] = (r0, d, d * (d + 1) // 2); r0 += d * (d + 1) // 2
assert r0 == 33048
SQ2 = np.sqrt(2.0)
cols_list = []   # each: (mcols, n) dense array C (rows = dual directions, columns = variable functionals)
cvec = []
# rotated VQ triv blocks
for ir in ("A1", "A2", "B1", "B2", "E"):
    lab = "VQ:" + ir + "_triv"
    r0, d, rc = offs[lab]
    b = d // 4; s = 2 * b
    T = split_T(ir)
    U = np.zeros((s, s)); U[:b, :b] = T; U[b:, b:] = T
    Q = np.zeros((d, d)); Q[:s, :s] = U; Q[s:, s:] = U
    I, J = np.triu_indices(d)
    A_block = Apsd[r0:r0 + rc]
    S = np.zeros((rc, d))
    for i in range(d):
        v = Q[:, i]
        W = np.outer(v, v)
        vals = np.where(I == J, W[I, J], SQ2 * W[I, J])
        S[:, i] = vals
    C = -(S.T @ A_block)  # (d, n)
    cols_list.append(C)
    # objective coefficients from bpsd at these dual directions: bpsd contribution = <W_i, C0>; C0 only at row 3444 block M2, so 0 for VQ
    cvec.append(np.zeros(d))
    print("rotated", lab, "d", d, "cols", C.shape, "nnz>1e-12", int(np.count_nonzero(np.abs(C) > 1e-12)), flush=True)

# original diagonal duals for all other blocks
for lab, d in zip(labels, dims):
    if lab.startswith("VQ:") and lab.endswith("_triv"):
        continue
    r0, dd, rc = offs[lab]
    cur = []
    r = 0
    for i in range(d):
        for j in range(i, d):
            if i == j: cur.append(r0 + r)
            r += 1
    A_d = Apsd[cur, :]
    cols_list.append(A_d.toarray())  # (d, n)
    cvec.append(np.asarray(bpsd[cur], dtype=float))
    print("origdiag", lab, "d", d, flush=True)

Cols = np.vstack(cols_list)  # (ncols, n)
ncols = Cols.shape[0]
M = sp.hstack([sp.csr_matrix(Cols.T), Aeq.T, Aineq.T], format="csc")
c = np.concatenate(cvec + [np.zeros(Aeq.shape[0]), np.asarray(bineq, dtype=float)])
bounds = [(0, None)] * ncols + [(None, None)] * Aeq.shape[0] + [(0, None)] * Aineq.shape[0]
t0 = time.time()
res = linprog(c, A_eq=M, b_eq=(-q).astype(float), bounds=bounds, method="highs",
              options={"presolve": True, "dual_feasibility_tolerance": 1e-9, "primal_feasibility_tolerance": 1e-9})
out = {"status": int(res.status), "message": str(res.message), "fun": float(res.fun) if res.fun is not None else None,
       "shape": [int(M.shape[0]), int(M.shape[1])], "ncols": int(ncols), "time_s": round(time.time() - t0, 1),
       "interpretation": "rotated-diagonal dual over 5 VQ triv blocks + original-diagonal duals elsewhere"}
if res.x is not None:
    z = res.x
    out["stationarity_inf"] = float(np.max(np.abs(M @ z + q)))
    out["n_positive_psd_entries"] = int(np.sum(z[:ncols] > 1e-12))
    out["n_positive_lambda"] = int(np.sum(z[ncols + Aeq.shape[0]:] > 1e-12))
    out["n_nonzero_eq"] = int(np.sum(np.abs(z[ncols:ncols + Aeq.shape[0]]) > 1e-12))
    out["lambda_positive"] = [(int(k), float(v)) for k, v in enumerate(z[ncols + Aeq.shape[0]:]) if v > 1e-12][:20]
print(json.dumps(out, indent=1))
with open(OUT / "rotated_diag_lp.json", "w") as f:
    json.dump(out, f, indent=1)
