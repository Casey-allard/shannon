#!/usr/bin/env python3
"""Stationarity / projected-gradient smoke test of the canonical corrected GNS
Gc ensembles (d=4,5,6) and of the collapsed Gu control (d=4).

Objective (same convention as W06 polish_ops.py):
  F0(A) = sum_{i<j} sum_{(u,v): M[u,v]=1} ||A_i^u A_j^v||_F^2
        = sum_{i<j} sum_{(u,v)} M_uv Tr((A_i^u)^2 (A_j^v)^2),  A Hermitian.
Hermitian gradient:
  S_j^u = sum_v M_uv (A_j^v)^2
  Q_i^u = sum_{j!=i} S_j^u
  G_i^u = A_i^u Q_i^u + Q_i^u A_i^u.

Diagnostics:
  - analytic gradient vs finite difference self-test
  - fixed-rho tangent projection ratio ||G - mean_u G|| / ||G|| (W09 convention)
  - free-rho full KKT tangent projection ratio (accounts for the shared-vector
    variation delta rho too)
  - PSD tangent-cone kernel clip (W09 convention, rel_tol=1e-9)
  - one and two free-rho projected-gradient steps with line search + alternating
    projection proj_free (W06 convention), reporting verify_ensemble metrics.

Writes outputs/pgd_stationarity.json and outputs/pgd_smoke/*.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
CANON = OUT / "canonical"
SMOKE = OUT / "pgd_smoke"
SMOKE.mkdir(parents=True, exist_ok=True)
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2"
sys.path.insert(0, str((PRIOR / "common").resolve()))
import c7sq  # noqa: E402

M = c7sq.M
NV = c7sq.NV
CONF_U, CONF_V = np.where(M > 0)
assert len(CONF_U) == 441
M_MSG = 11


def herm(x):
    return 0.5 * (x + np.conj(np.swapaxes(x, -1, -2)))


def objective_and_grad(betas, want_grad=True):
    betas = np.asarray(betas, dtype=np.complex128)
    m = betas.shape[0]
    sq = betas @ betas  # (m,NV,r,r), Hermitian
    F = 0.0
    maxT = 0.0
    for i in range(m):
        sq_i = sq[i][CONF_U]
        for j in range(i + 1, m):
            T = np.einsum("kab,kab->k", np.conj(sq_i), sq[j][CONF_V]).real
            F += float(T.sum())
            t = float(T.max())
            if t > maxT:
                maxT = t
    cross = float(np.sqrt(max(maxT, 0.0)))
    if not want_grad:
        return F, cross
    Ss = [np.tensordot(M, sq[j], axes=([1], [0])) for j in range(m)]
    Stot = sum(Ss)
    G = np.empty_like(betas)
    for i in range(m):
        Q = Stot - Ss[i]
        gi = betas[i] @ Q + Q @ betas[i]
        G[i] = herm(gi)
    return F, cross, G


def grad_selftest(seed=3):
    rng = np.random.default_rng(seed)
    m, nv, r = 2, NV, 2
    X = np.zeros((m, nv, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(nv):
            Z = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
            X[i, u] = Z @ Z.conj().T
    F0, _, G = objective_and_grad(X)
    D = np.zeros((r, r), dtype=np.complex128)
    Z = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
    D = 0.5 * (Z + Z.conj().T)
    eps = 1e-6
    Xp = X.copy()
    Xp[0, 0] += eps * D
    Fp, _ = objective_and_grad(Xp, want_grad=False)
    fd = (Fp - F0) / eps
    an = float(np.real(np.trace(G[0, 0] @ D)))
    return {"analytic": an, "finite_diff": float(fd),
            "rel_err": float(abs(an - fd) / max(1.0, abs(fd))),
            "F0": float(F0)}


def psd_proj(A):
    H = herm(A)
    w, V = np.linalg.eigh(H)
    wp = np.maximum(w, 0.0)
    return (V * wp[..., None, :]) @ V.conj().swapaxes(-1, -2)


def psd_single(A):
    H = herm(A)
    w, V = np.linalg.eigh(H)
    return (V * np.maximum(w, 0.0)) @ V.conj().T


def shift_sum(X, rho):
    D = rho[None, :, :] - X.sum(axis=1)
    return X + D[:, None, :, :] / NV


def proj_free(X, iters=5):
    """Alternating projections onto PSD betas and equal message sums with a
    common PSD trace-1 rho (W06 convention)."""
    rho = None
    for _ in range(iters):
        X = psd_proj(X)
        sums = X.sum(axis=1)
        rho_raw = sums.mean(axis=0)
        rho_c = psd_single(0.5 * (rho_raw + rho_raw.conj().T))
        tr = float(np.trace(rho_c).real)
        if tr <= 0:
            raise ValueError("proj_free nonpositive trace")
        rho = rho_c / tr
        X = X / tr
        D = rho[None, :, :] - X.sum(axis=1)
        X = X + D[:, None, :, :] / NV
    return X, rho


def psd_tangent_projection(Gp, X, rel_tol=1e-9):
    """W09 kernel-kernel clip of the gradient at PSD boundary blocks."""
    m, nv, r, _ = X.shape
    Out = Gp.copy()
    removed_sq = 0.0
    nrem = 0
    for i in range(m):
        for u in range(nv):
            w, V = np.linalg.eigh(herm(X[i, u]))
            mx = max(float(w.max()), 1e-300)
            ker = w <= rel_tol * mx
            if not np.any(ker):
                continue
            P0 = V[:, ker]
            B = Gp[i, u]
            K = P0.conj().T @ B @ P0
            K = 0.5 * (K + K.conj().T)
            kw, KV = np.linalg.eigh(K)
            neg = kw < 0
            if np.any(neg):
                Kplus = (KV * np.maximum(kw, 0.0)[None, :]) @ KV.conj().T
                Out[i, u] = B - P0 @ K @ P0.conj().T + P0 @ Kplus @ P0.conj().T
                nrm = float(np.linalg.norm(P0 @ (K - Kplus) @ P0.conj().T))
                removed_sq += nrm ** 2
                nrem += 1
    return Out, float(np.sqrt(removed_sq)), nrem


def tangent_projections(G, beta, rel_tol=1e-9):
    r = beta.shape[-1]
    Gnorm = float(np.linalg.norm(G))
    # fixed-rho convention of W09: subtract per-message mean over sites
    Gs_fix = G - G.mean(axis=1, keepdims=True)
    Gt_fix, removed_fix, nrem_fix = psd_tangent_projection(Gs_fix, beta, rel_tol)
    # free-rho full KKT tangent: normal space {N_i^u=C_i const in u, sum_i C_i = cI}
    B = G.mean(axis=1)  # (m,r,r)
    Bbar = B.mean(axis=0)
    N = B - Bbar[None, :, :] + (np.trace(Bbar) / r) * np.eye(r, dtype=np.complex128)[None, :, :]
    Gs_free = G - N[:, None, :, :]
    Gt_free, removed_free, nrem_free = psd_tangent_projection(Gs_free, beta, rel_tol)
    out = {
        "grad_norm": Gnorm,
        "fixed_rho_projected_norm": float(np.linalg.norm(Gt_fix)),
        "fixed_rho_ratio": float(np.linalg.norm(Gt_fix) / max(Gnorm, 1e-300)),
        "fixed_rho_psd_tangent_removed_norm": removed_fix,
        "fixed_rho_psd_tangent_removed_blocks": int(nrem_fix),
        "free_rho_projected_norm": float(np.linalg.norm(Gt_free)),
        "free_rho_ratio": float(np.linalg.norm(Gt_free) / max(Gnorm, 1e-300)),
        "free_rho_psd_tangent_removed_norm": removed_free,
        "free_rho_psd_tangent_removed_blocks": int(nrem_free),
    }
    return Gt_free, out


def metric(rho, beta):
    v = c7sq.verify_ensemble(rho, beta)
    return {
        "residual_metric": v["residual_metric"],
        "cross_product_fro_max": v["cross_product_fro_max"],
        "cross_product_fro_rel": v["cross_product_fro_rel"],
        "sum_residual": v["sum_residual"],
        "min_eig_rho": v["min_eig_rho"],
        "min_eig_beta": v["min_eig_beta"],
        "hermiticity_rho": v["hermiticity_rho"],
        "hermiticity_beta_max": v["hermiticity_beta_max"],
        "feasible_numeric_1e-12": bool(v["feasible_numeric_1e-12"]),
    }


def pgd_steps(rho0, beta0, max_steps=2, proj_iters=3, seed=0):
    beta = np.array(beta0, dtype=np.complex128, copy=True)
    rho = np.array(rho0, dtype=np.complex128, copy=True)
    F_before, cross_before = objective_and_grad(beta, want_grad=False)
    hist = [{"step": 0, "F0": float(F_before), "objective_cross": float(cross_before),
             **metric(rho, beta)}]
    bnorm = float(np.linalg.norm(beta))
    for step in range(1, max_steps + 1):
        F, cross, G = objective_and_grad(beta)
        Gt, pinfo = tangent_projections(G, beta)
        gn = float(np.linalg.norm(Gt))
        if gn <= 1e-300:
            hist.append({"step": step, "stop": "zero_tangent"})
            break
        d = -Gt / gn
        best = None
        # geometric candidate step lengths (absolute Frobenius move)
        scales = [10.0 ** k for k in range(-9, 1)]  # 1e-9 .. 1
        for sc in scales:
            s = bnorm * sc
            trial_raw = beta + s * d
            trial, rho_t = proj_free(trial_raw, iters=proj_iters)
            Ft, ct = objective_and_grad(trial, want_grad=False)
            if Ft < F and (best is None or Ft < best[0]):
                best = (Ft, ct, s, trial, rho_t, sc)
        if best is None:
            hist.append({"step": step, "stop": "line_search_failed", "F0": float(F),
                         "tangent_info": pinfo})
            break
        Ft, ct, s, trial, rho_t, sc = best
        beta, rho = trial, rho_t
        mrec = metric(rho, beta)
        hist.append({"step": step, "F0": float(Ft), "objective_cross": float(ct),
                     "step_length": float(s), "scale": float(sc),
                     "tangent_info": pinfo, **mrec})
        print("    step %d: F0 %.6e -> %.6e  cross %.6e -> %.6e  sum %.2e  scale %.0e"
              % (step, F, Ft, cross, mrec["cross_product_fro_max"],
                 mrec["sum_residual"], sc), flush=True)
    return rho, beta, hist


def main():
    t0 = time.time()
    report = {
        "agent": "qd-p2-w01",
        "objective": "F0 = sum_{i<j} sum_{(u,v):M=1} ||beta_i^u beta_j^v||_F^2",
        "gradient_selftest": grad_selftest(),
        "stationarity": {},
        "pgd_smoke": {},
        "gu_control": {},
    }
    assert report["gradient_selftest"]["rel_err"] < 1e-5

    canonical = {}
    for d in (4, 5, 6):
        r = d * d
        p = CANON / f"gns_gc_d{d}_r{r}.npz"
        with np.load(p) as z:
            rho = np.asarray(z["rho"], dtype=np.complex128)
            betas = np.asarray(z["betas"], dtype=np.complex128)
        canonical[d] = (rho, betas)
        F, cross, G = objective_and_grad(betas)
        Gt, pinfo = tangent_projections(G, betas)
        rec = {
            "r": r,
            "F0": float(F),
            "objective_cross": float(cross),
            "verify": metric(rho, betas),
            **pinfo,
        }
        report["stationarity"][str(d)] = rec
        print("stationarity d=%d: F0=%.6e cross=%.6e fixed_ratio=%.6e free_ratio=%.6e removed_fix=%d"
              % (d, F, cross, pinfo["fixed_rho_ratio"], pinfo["free_rho_ratio"],
                 pinfo["fixed_rho_psd_tangent_removed_blocks"]), flush=True)

        print("  PGD d=%d" % d, flush=True)
        t1 = time.time()
        rho2, beta2, hist = pgd_steps(rho, betas, max_steps=2, proj_iters=3)
        out_d = {
            "r": r,
            "history": hist,
            "improved": bool(hist[-1].get("F0", np.inf) < rec["F0"]),
            "seconds": round(time.time() - t1, 3),
        }
        # save best (last) PGD-smoke iterate as a labelled non-certificate seed
        pref = f"gns_gc_d{d}_pgd2"
        man = c7sq.save_candidate(
            SMOKE, rho2, beta2,
            meta={
                "agent": "qd-p2-w01",
                "source": "2 free-rho PGD steps from canonical Gc",
                "d": d, "r": r, "m": 11,
                "label": "numerical_non_certificate_pgd_smoke",
                "residual_metric": hist[-1].get("residual_metric"),
            },
            prefix=pref,
        )
        out_d["saved_manifest"] = man
        report["pgd_smoke"][str(d)] = out_d

    # collapsed Gu control at d=4, reconstructed from raw npz
    with np.load(OUT / "raw" / "Gc_d4_r16_raw.npz") as z:
        Gu_const = np.asarray(z["Gu_const"], dtype=np.complex128)
    r4 = 16
    H0u = herm(49.0 * Gu_const)
    trH0u = float(np.trace(H0u).real)
    rhou = H0u / trH0u
    betasu = np.broadcast_to(Gu_const / trH0u, (11, 49, r4, r4)).copy()
    Fu, crossu, Gu_grad = objective_and_grad(betasu)
    Gtu, pinfou = tangent_projections(Gu_grad, betasu)
    report["gu_control"] = {
        "d": 4, "r": r4, "F0": float(Fu), "objective_cross": float(crossu),
        "verify": metric(rhou, betasu), **pinfou,
    }
    print("Gu control d=4: fixed_ratio=%.6e free_ratio=%.6e"
          % (pinfou["fixed_rho_ratio"], pinfou["free_rho_ratio"]), flush=True)

    report["runtime_sec"] = round(time.time() - t0, 3)
    out = OUT / "pgd_stationarity.json"
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, allow_nan=False)
    print("wrote", out, "runtime_sec", report["runtime_sec"], flush=True)


if __name__ == "__main__":
    main()
