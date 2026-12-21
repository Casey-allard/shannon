#!/usr/bin/env python3
"""Attempt to purify the SCS m=11 K-lift iterate into a numerically feasible point.

Uses only the raw prior w06 export + the reduced-to-full map T (qd-pod1).
Minimizes squared negative-eigenvalue violation over the 22 PSD blocks with L-BFGS,
while equalities are exact by parameterization and inequalities are penalized.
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
starts = [p["row_start"] for p in psd_meta]
tri_d = [d * (d + 1) // 2 for d in dims]
tri_cache = []
for d in dims:
    ii, jj = [], []
    for i in range(d):
        for j in range(i, d):
            ii.append(i); jj.append(j)
    tri_cache.append((np.array(ii), np.array(jj)))
print("shapes Beq", Beq.shape, "Biq", Biq.shape, "Bps", Bps.shape, "z0", z0.shape, flush=True)

# Pre-split Bps by block for speed
Bblk = []
off = 0
for pm, d in zip(psd_meta, dims):
    cnt = d * (d + 1) // 2
    Bblk.append(Bps[off:off + cnt, :].tocsr())
    off += cnt

def blocks_from_z(z):
    v = bps - Bps @ z
    out = []
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        vv = v[off:off + cnt]; off += cnt
        ii, jj = tri_cache[k]
        M = np.zeros((d, d))
        vals = vv.copy()
        vals[ii != jj] *= (1.0 / np.sqrt(2.0))
        M[ii, jj] = vals
        M[jj, ii] = vals
        out.append(M)
    return out

def phi_and_grad(z):
    phi = 0.0
    grad = np.zeros_like(z)
    v = bps - Bps @ z
    # svec -> M map is linear; gradient of phi wrt v: for block k, G_M = U diag(-2 max(0,-lam)) U^T
    # d(phi)/dv_r: diag r -> G_ii ; offdiag r -> G_ij*sqrt2
    gv = np.zeros_like(v)
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        vv = v[off:off + cnt]
        ii, jj = tri_cache[k]
        vals = vv.copy()
        vals[ii != jj] *= (1.0 / np.sqrt(2.0))
        M = np.zeros((d, d))
        M[ii, jj] = vals; M[jj, ii] = vals
        w, U = np.linalg.eigh(M)
        neg = w < 0.0
        if np.any(neg):
            phi += float(np.sum(w[neg] ** 2))
            G = (U * (-2.0 * np.where(neg, w, 0.0))) @ U.T
            gvv = np.zeros(cnt)
            r = 0
            for i in range(d):
                for j in range(i, d):
                    gvv[r] = G[i, j] if i == j else G[i, j] * np.sqrt(2.0)
                    r += 1
            gv[off:off + cnt] = gvv
        off += cnt
    # ineq penalty
    r_iq = Biq @ z - biq
    viol = np.maximum(r_iq, 0.0)
    if np.any(viol > 0):
        phi += float(np.sum(viol ** 2))
        gv_iq = 2.0 * viol
    else:
        gv_iq = 0.0
    # dphi/dz = -Bps^T gv + Biq^T gv_iq
    grad = -(Bps.T @ gv)
    if np.any(viol > 0):
        grad = grad + Biq.T @ gv_iq
    return phi, grad

t0 = time.time()
phi0, g0 = phi_and_grad(z0)
print("initial phi", phi0, "time", time.time() - t0, flush=True)
# L-BFGS-B: scale variables? z entries up to ~0.2; fine.
res = minimize(phi_and_grad, z0, jac=True, method="L-BFGS-B",
               options={"maxiter": 2000, "maxfun": 4000, "ftol": 1e-24, "gtol": 1e-18, "maxls": 50})
print("opt success", res.success, "msg", res.message, "nit", res.nit, "nfev", res.nfev, "phi", res.fun, "elapsed", time.time() - t0, flush=True)
z1 = res.x
np.save(OUT / "purified_x_reduced.npy", z1)
# independent verification on raw export
x_full = np.asarray(T @ z1).ravel()
eq_res = np.asarray(A_raw[psd_end:psd_end + neq, :] @ x_full).ravel()
ineq_v = np.asarray(A_raw[psd_end + neq:, :] @ x_full).ravel() - biq
blocks = blocks_from_z(z1)
mins = [float(np.linalg.eigvalsh(M)[0]) for M in blocks]
maxs = [float(np.linalg.eigvalsh(M)[-1]) for M in blocks]
rec = {
    "method": "L-BFGS-B minimization of squared negative-eigenvalue violation + ineq penalty; starting point SCS reduced iterate",
    "initial_phi": float(phi0), "final_phi": float(res.fun),
    "success": bool(res.success), "message": str(res.message), "nit": int(res.nit), "nfev": int(res.nfev),
    "elapsed_s": float(time.time() - t0),
    "p": float(x_full[0]), "p_minus_1_over_49": float(x_full[0] - 1.0 / 49.0),
    "raw_eq_max_abs_residual": float(np.max(np.abs(eq_res))),
    "raw_ineq_max_violation": float(np.max(np.maximum(ineq_v, 0.0))),
    "raw_ineq_min_slack_on_nonzero_rhs": float(np.min(biq[biq != 0] - (Biq @ z1)[biq != 0])) if np.any(biq != 0) else None,
    "psd_min_eigenvalue_all_blocks": float(min(mins)),
    "psd_max_eigenvalue_all_blocks": float(max(maxs)),
    "psd_block_min_eigs": [{"label": pm["label"], "nreal": d, "min_eig": m, "max_eig": mx} for pm, d, m, mx in zip(psd_meta, dims, mins, maxs)],
    "blocks_with_negative_min_eig": int(sum(1 for m in mins if m < 0)),
    "blocks_below_minus_1e-9": int(sum(1 for m in mins if m < -1e-9)),
    "x_full_finite": bool(np.all(np.isfinite(x_full))),
    "raw_ineq_all_satisfied": bool(rec_ok := (np.max(np.maximum(ineq_v, 0.0)) <= 1e-12)),
}
(OUT / "purified_point_check.json").write_text(json.dumps(rec, indent=1))
print(json.dumps({k: v for k, v in rec.items() if k != "psd_block_min_eigs"}, indent=1))
for pm, m in zip(psd_meta, mins):
    if m < -1e-12:
        print("  still negative:", pm["label"], m)
