#!/usr/bin/env python3
"""Barrier/homotopy purification of the SCS m=11 K-lift iterate.

Maximizes sum_k log det(M_k(z) + delta I) over the reduced variable z using L-BFGS,
with delta -> 0, plus log barriers on strictly-positive inequality slacks.
All data from raw prior w06 export + T (qd-pod1 reduction_map).
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
AGENTS = AGENT.parent
POD = AGENTS.parent
CAMPAIGN = POD.parents[2]
REPO = CAMPAIGN.parents[2]
PRIOR_CAMPAIGN = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
W06 = PRIOR_CAMPAIGN / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
LEAD_OUT = AGENTS / "qd-pod1/outputs"
OUT = AGENT / "outputs"

A_raw = sp.load_npz(W06 / "A.npz").tocsc()
b_raw = np.load(W06 / "b.npy")
meta = json.loads((W06 / "block_metadata.json").read_text())
psd_meta = meta["psd_meta"]
psd_end = sum(p["row_count"] for p in psd_meta)
neq, nineq = meta["n_zero_rows"], meta["n_nonneg_rows"]
rm = np.load(LEAD_OUT / "reduction_map.npz")
T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
sx = np.load(LEAD_OUT / "scs_probe_x.npz")
z0 = np.asarray(sx["x"], dtype=float)

B = (A_raw @ T).tocsc()
Beq = B[psd_end:psd_end + neq, :]
Biq = B[psd_end + neq:, :]
biq = b_raw[psd_end + neq:]
Bps = B[:psd_end, :]
bps = b_raw[:psd_end]
dims = [p["nreal"] for p in psd_meta]
tri_cache = []
for d in dims:
    ii, jj = [], []
    for i in range(d):
        for j in range(i, d):
            ii.append(i); jj.append(j)
    tri_cache.append((np.array(ii), np.array(jj)))
Bblk = []
off = 0
for d in dims:
    cnt = d * (d + 1) // 2
    Bblk.append(Bps[off:off + cnt, :].tocsr()); off += cnt

s0 = biq - Biq @ z0
print("ineq slacks at z0: min", s0.min(), "max", s0.max(), "num<=1e-9", int(np.sum(s0 <= 1e-9)), flush=True)
print("smallest slacks:", np.sort(s0)[:8], flush=True)

# block eig helper
def block_mats(z):
    v = bps - Bps @ z
    mats = []
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        vv = v[off:off + cnt]; off += cnt
        ii, jj = tri_cache[k]
        vals = vv.copy(); vals[ii != jj] *= (1.0 / np.sqrt(2.0))
        M = np.zeros((d, d)); M[ii, jj] = vals; M[jj, ii] = vals
        mats.append(M)
    return mats

def negbar(z, delta, ineq_mask):
    f = 0.0; gv = np.zeros(psd_end)
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        M = block_mats(z)[k] if False else None
        off += cnt
    # do it directly for efficiency
    v = bps - Bps @ z
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        vv = v[off:off + cnt]
        ii, jj = tri_cache[k]
        vals = vv.copy(); vals[ii != jj] *= (1.0 / np.sqrt(2.0))
        M = np.zeros((d, d)); M[ii, jj] = vals; M[jj, ii] = vals
        Md = M + delta * np.eye(d)
        w = np.linalg.eigvalsh(Md)
        if w[0] <= 0:
            return 1e30 + float(np.sum(np.minimum(w, 0.0) ** 2)), np.zeros_like(z)
        sign, ld = np.linalg.slogdet(Md)
        f -= ld
        G = np.linalg.inv(Md)
        gvv = np.zeros(cnt); r = 0
        for i in range(d):
            for j in range(i, d):
                gvv[r] = G[i, i] if i == j else G[i, j] * np.sqrt(2.0)
                r += 1
        gv[off:off + cnt] = gvv
        off += cnt
    g = Bps.T @ gv
    if ineq_mask.any():
        s = biq - Biq @ z
        if np.any(s[ineq_mask] <= 0):
            return 1e30 + float(np.sum(np.minimum(s[ineq_mask], 0.0) ** 2)), np.zeros_like(z)
        f -= float(np.sum(np.log(s[ineq_mask])))
        g = g + np.asarray(Biq[ineq_mask, :].T @ (1.0 / s[ineq_mask])).ravel()
    return float(f), np.asarray(g).ravel()

z = z0.copy()
hist = []
t0 = time.time()
for delta in [1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7, 3e-8, 1e-8, 1e-9, 1e-10]:
    ineq_mask = s0 > 1e-8
    r = minimize(lambda zz: negbar(zz, delta, ineq_mask), z, jac=True, method="L-BFGS-B",
                 options={"maxiter": 400, "maxfun": 800, "ftol": 1e-20, "gtol": 1e-14, "maxls": 80})
    z = r.x
    mats = block_mats(z)
    mins = [float(np.linalg.eigvalsh(M)[0]) for M in mats]
    s = biq - Biq @ z
    hist.append({"delta": delta, "f": float(r.fun), "success": bool(r.success), "nit": int(r.nit),
                 "min_eig": float(min(mins)), "min_ineq_slack": float(s.min()), "elapsed_s": float(time.time() - t0)})
    print(json.dumps(hist[-1]), flush=True)
    if float(min(mins)) >= -1e-14 and s.min() >= -1e-14:
        break

np.save(OUT / "barrier_purified_x_reduced.npy", z)
x_full = np.asarray(T @ z).ravel()
eq_res = np.asarray(A_raw[psd_end:psd_end + neq, :] @ x_full).ravel()
ineq_v = np.asarray(A_raw[psd_end + neq:, :] @ x_full).ravel() - biq
mats = block_mats(z)
mins = [float(np.linalg.eigvalsh(M)[0]) for M in mats]
maxs = [float(np.linalg.eigvalsh(M)[-1]) for M in mats]
rec = {
    "method": "log-det barrier homotopy on 22 PSD blocks + active inequality log barriers (L-BFGS-B)",
    "delta_history": hist,
    "p": float(x_full[0]), "p_minus_1_over_49": float(x_full[0] - 1.0 / 49.0),
    "raw_eq_max_abs_residual": float(np.max(np.abs(eq_res))),
    "raw_ineq_max_violation": float(np.max(np.maximum(ineq_v, 0.0))),
    "psd_min_eigenvalue_all_blocks": float(min(mins)),
    "psd_max_eigenvalue_all_blocks": float(max(maxs)),
    "blocks_with_negative_min_eig_below_-1e-10": int(sum(1 for m in mins if m < -1e-10)),
    "psd_block_min_eigs": [{"label": pm["label"], "nreal": d, "min_eig": m, "max_eig": mx} for pm, d, m, mx in zip(psd_meta, dims, mins, maxs)],
    "x_full_finite": bool(np.all(np.isfinite(x_full))),
    "genuine_feasible_at_1e-12": bool(np.max(np.abs(eq_res)) <= 1e-12 and np.max(np.maximum(ineq_v, 0.0)) <= 1e-12 and min(mins) >= -1e-12),
    "genuine_feasible_at_1e-9": bool(np.max(np.abs(eq_res)) <= 1e-9 and np.max(np.maximum(ineq_v, 0.0)) <= 1e-9 and min(mins) >= -1e-9),
}
(OUT / "barrier_purified_check.json").write_text(json.dumps(rec, indent=1))
print(json.dumps({k: v for k, v in rec.items() if k not in ("delta_history", "psd_block_min_eigs")}, indent=1))
