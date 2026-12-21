#!/usr/bin/env python3
"""Semismooth Gauss-Newton purification of the SCS m=11 K-lift iterate.

Residuals: negative eigenvalues of the 22 PSD blocks M_k(z) and violated
inequalities.  Levenberg-Marquardt with Woodbury minimum-norm steps.
Optionally target p = 1/49 (--ptarget) to test feasibility of the normalized slice.
"""
from __future__ import annotations
import argparse, json, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument("--ptarget", action="store_true")
ap.add_argument("--tag", default="gn")
args = ap.parse_args()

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
z = np.asarray(sx["x"], dtype=float).copy()
n = z.size

B = (A_raw @ T).tocsc()
Biq = B[psd_end + neq:, :]
biq = b_raw[psd_end + neq:]
Bps = B[:psd_end, :]
bps = b_raw[:psd_end]
dims = [p["nreal"] for p in psd_meta]
Bblk = []
tri_cache = []
off = 0
for pm in psd_meta:
    d = pm["nreal"]; cnt = d * (d + 1) // 2
    Bblk.append(Bps[off:off + cnt, :].tocsr()); off += cnt
    ii, jj = [], []
    for i in range(d):
        for j in range(i, d):
            ii.append(i); jj.append(j)
    tri_cache.append((np.array(ii), np.array(jj)))
assert off == psd_end

def evaluate(z):
    v = bps - Bps @ z
    mats = []; offi = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        vv = v[offi:offi + cnt]; offi += cnt
        ii, jj = tri_cache[k]
        vals = vv.copy(); vals[ii != jj] *= (1.0 / np.sqrt(2.0))
        M = np.zeros((d, d)); M[ii, jj] = vals; M[jj, ii] = vals
        mats.append(M)
    return mats

def residuals_and_jac(z, p_target=None):
    v = bps - Bps @ z
    rows = []; res = []
    offi = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        vv = v[offi:offi + cnt]
        ii, jj = tri_cache[k]
        vals = vv.copy(); vals[ii != jj] *= (1.0 / np.sqrt(2.0))
        M = np.zeros((d, d)); M[ii, jj] = vals; M[jj, ii] = vals
        w, U = np.linalg.eigh(M)
        Bb = Bblk[k]
        for i in np.nonzero(w < 0.0)[0]:
            u = U[:, i]
            lam = float(w[i])
            # gv over svec rows of block: diag u_a^2, offdiag sqrt2 u_a u_b
            gv = np.empty(cnt)
            r = 0
            for a in range(d):
                for b in range(a, d):
                    gv[r] = u[a] * u[a] if a == b else np.sqrt(2.0) * u[a] * u[b]
                    r += 1
            # dlam/dz = -(gv @ Bb)
            row = -(gv @ Bb)
            res.append(lam); rows.append(row)
        offi += cnt
    # ineq violations
    iq = np.asarray(Biq @ z).ravel() - biq
    for i in np.nonzero(iq > 0.0)[0]:
        res.append(float(iq[i])); rows.append(Biq.getrow(int(i)).toarray().ravel())
    if p_target is not None:
        p = float(z[0])
        res.append(p - p_target)
        row = np.zeros(n); row[0] = 1.0
        rows.append(row)
    if rows:
        J = np.vstack(rows); r = np.array(res)
    else:
        J = np.zeros((0, n)); r = np.zeros(0)
    return J, r

def report(z, label, extra):
    mats = evaluate(z)
    mins = [float(np.linalg.eigvalsh(M)[0]) for M in mats]
    maxs = [float(np.linalg.eigvalsh(M)[-1]) for M in mats]
    x_full = np.asarray(T @ z).ravel()
    eq_res = np.asarray(A_raw[psd_end:psd_end + neq, :] @ x_full).ravel()
    ineq_v = np.asarray(A_raw[psd_end + neq:, :] @ x_full).ravel() - biq
    d = {
        "label": label, "extra": extra,
        "p": float(x_full[0]), "p_minus_1_over_49": float(x_full[0] - 1.0 / 49.0),
        "raw_eq_max_abs_residual": float(np.max(np.abs(eq_res))),
        "raw_ineq_max_violation": float(np.max(np.maximum(ineq_v, 0.0))),
        "psd_min_eigenvalue_all_blocks": float(min(mins)),
        "psd_max_eigenvalue_all_blocks": float(max(maxs)),
        "blocks_with_min_eig_below_-1e-9": int(sum(1 for m in mins if m < -1e-9)),
        "block_min_eigs": [{"label": pm["label"], "min_eig": m, "max_eig": mx} for pm, m, mx in zip(psd_meta, mins, maxs)],
        "x_full_finite": bool(np.all(np.isfinite(x_full))),
    }
    d["feasible_eq_1e-12_ineq_1e-12_psd_-1e-10"] = bool(
        d["raw_eq_max_abs_residual"] <= 1e-12 and d["raw_ineq_max_violation"] <= 1e-12
        and d["psd_min_eigenvalue_all_blocks"] >= -1e-10)
    return d

p_target = (1.0 / 49.0) if args.ptarget else None
mu = 1e-6
t0 = time.time()
J, r = residuals_and_jac(z, p_target)
phi = float(r @ r)
print(f"start phi={phi:.6e} m={len(r)}", flush=True)
best = (phi, z.copy())
hist = []
for it in range(400):
    if len(r) == 0 or phi < 1e-28:
        break
    JJt = J @ J.T
    A = JJt + mu * np.eye(JJt.shape[0])
    try:
        y = np.linalg.solve(A, r)
    except np.linalg.LinAlgError:
        mu *= 10; continue
    dz = -(J.T @ y)
    zt = z + dz
    Jt, rt = residuals_and_jac(zt, p_target)
    phit = float(rt @ rt)
    if phit < phi:
        z = zt; J, r, phi = Jt, rt, phit
        mu = max(mu / 3.0, 1e-16)
        if phi < best[0]:
            best = (phi, z.copy())
        if it % 10 == 0:
            print(f"it {it} phi={phi:.3e} m={len(r)} |dz|={np.linalg.norm(dz):.3e} mu={mu:.2e} t={time.time()-t0:.1f}", flush=True)
    else:
        mu *= 10.0
        if mu > 1e14:
            break
    hist.append({"it": it, "phi": phi, "m": len(r), "mu": mu, "accepted": bool(phit < phi)} if False else None)
z = best[1]
J, r = residuals_and_jac(z, p_target)
phi = float(r @ r)
d = report(z, args.tag + ("_ptarget" if args.ptarget else ""), {"final_phi": phi, "m_residuals": int(len(r)), "elapsed_s": time.time() - t0, "iterations": it})
np.save(OUT / f"purified_{args.tag}{'_ptarget' if args.ptarget else ''}_z.npy", z)
(OUT / f"purified_{args.tag}{'_ptarget' if args.ptarget else ''}_check.json").write_text(json.dumps(d, indent=1))
print(json.dumps({k: v for k, v in d.items() if k not in ("block_min_eigs",)}, indent=1))
