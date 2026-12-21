#!/usr/bin/env python3
"""R2-6 / lq-p4l-w07: reconstruct the rank-16 GNS multiplication operators.

Also audits the round-1 Upper-W08 extraction formula:
    W08 used  E[newidx].T @ (L0 @ E)[newidx]
which applies the same permutation P to both factors: (PE)^* (P L0 E) = E^* L0 E,
hence is invariant under P (= independent of the site/message target).
We compute the site-dependent conjugations explicitly:
    G_direct(a) = diag(1/sqrt(lam)) E[newidx].T L0 E[newidx] diag(...)
    G_inv(a)    = diag(1/sqrt(lam)) E[pinv].T    L0 E[pinv]    diag(...)
They differ by relabeling of a; we evaluate both ensembles.

Run:
 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
   scripts/gns_r16.py
"""
from __future__ import annotations

import importlib.util
import json
import math
import os
import sys
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CAMPAIGN = HERE.parents[5]
OLD_CHECKS = (CAMPAIGN.parent / "2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py").resolve()
BASE_JSON = CAMPAIGN / "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json"
assert OLD_CHECKS.exists() and BASE_JSON.exists()

N = 49
VERTICES = [(a, b) for a in range(7) for b in range(7)]
VIDX = {v: i for i, v in enumerate(VERTICES)}
OFFSETS = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1)]
SHIFT = {}
for dx, dy in OFFSETS:
    SHIFT[(dx, dy)] = np.array([VIDX[((a + dx) % 7, (b + dy) % 7)] for (a, b) in VERTICES], dtype=int)


def load_old_module():
    spec = importlib.util.spec_from_file_location("old_npa2_sdp", str(OLD_CHECKS))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_newidx(itarget, utarget):
    newidx = np.zeros(1 + 11 * N, dtype=int)
    newidx[0] = 0
    pi = list(range(11))
    if itarget != 0:
        pi[0], pi[itarget] = itarget, 0
    ux, uy = VERTICES[utarget]
    for i2 in range(11):
        for u2, (a, b) in enumerate(VERTICES):
            vv = ((a + ux) % 7, (b + uy) % 7)
            newidx[1 + i2 * N + u2] = 1 + pi[i2] * N + VIDX[vv]
    return newidx


def ensemble_stats(Gs, r):
    """Gs shape (11,49,r,r) scaled to Tr rho=1, sums equal."""
    m = 11
    # Hermiticity / PSD diagnostics before any projection
    herm = float(np.max(np.abs(Gs - np.conj(np.transpose(Gs, (0, 1, 3, 2))))))
    evals = np.linalg.eigvalsh(0.5 * (Gs + np.conj(np.transpose(Gs, (0, 1, 3, 2)))))
    mineig = float(np.min(evals))
    Hs = Gs.sum(axis=1)
    H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
    trH0 = float(np.real(np.trace(H0)))
    Hdiff = float(np.max([np.max(np.abs(Hs[i] - Hs[0])) for i in range(11)]))
    rho = H0 / trH0
    betas = Gs / trH0
    # vectorised cross residual over all ordered conf pairs and message pairs
    conf_u = []
    conf_v = []
    for dx, dy in OFFSETS:
        for u in range(N):
            conf_u.append(u)
            conf_v.append(int(SHIFT[(dx, dy)][u]))
    cu = np.array(conf_u)
    cv = np.array(conf_v)
    worst = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            P = betas[i][cu] @ betas[j][cv]
            worst = max(worst, float(np.max(np.linalg.norm(P, axis=(1, 2)))))
            P2 = betas[j][cu] @ betas[i][cv]
            worst = max(worst, float(np.max(np.linalg.norm(P2, axis=(1, 2)))))
    sum_res = max(float(np.max(np.abs(betas[i].sum(axis=0) - rho))) for i in range(m))
    return {
        "rho_trace": trH0,
        "hermiticity_err": herm,
        "min_eig_all_G": mineig,
        "H0_min_eig_before_norm": float(np.min(np.linalg.eigvalsh(H0))),
        "H0_max_eig_before_norm": float(np.max(np.linalg.eigvalsh(H0))),
        "H0_trace": trH0,
        "max_i_diff_Hi_H0": Hdiff,
        "max_cross_product_fro_scaled": float(worst),
        "sum_residual_scaled": float(sum_res),
        "residual_metric_scaled": float(max(worst, sum_res)),
    }


def main():
    t0 = time.time()
    with open(BASE_JSON, "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    mod = load_old_module()
    par = mod.build_parameterization(11)
    M = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    evM, evecs = np.linalg.eigh(M)
    order = np.argsort(evM)[::-1]
    Efull = evecs[:, order]
    ev_desc = evM[order]
    d = 4
    r = d * d
    lam = np.clip(ev_desc[:r], 1e-300, None)
    E = Efull[:, :r]
    inv_sqrt = 1.0 / np.sqrt(lam)
    # precompute pieces for scaled Gram: P = diag(inv_sqrt) E^T (r x 540)
    P = inv_sqrt[:, None] * E.conj().T  # (r,540)
    # site-independent (W08 formula) check: E[newidx].T @ (L0 E)[newidx] * invsqrt
    new0 = build_newidx(0, 0)
    Bmat = L0 @ E
    G_w08_00 = (E[new0].T @ Bmat[new0]) * inv_sqrt[:, None] * inv_sqrt[None, :]
    # check invariance numerically on a few sites
    w08_variation = 0.0
    for (it, ut) in [(1, 0), (0, 1), (5, 17), (10, 48)]:
        ni = build_newidx(it, ut)
        Gt = (E[ni].T @ Bmat[ni]) * inv_sqrt[:, None] * inv_sqrt[None, :]
        w08_variation = max(w08_variation, float(np.max(np.abs(Gt - G_w08_00))))

    results = {"baseline": {"p": float(X[par["idx_p"]]), "r": r, "seconds_so_far": time.time() - t0}}
    Gs_out = {}
    for name, use_inv in (("G_direct", False), ("G_inv", True)):
        Gs = np.zeros((11, N, r, r), dtype=np.complex128)
        t1 = time.time()
        for it in range(11):
            for ut in range(N):
                ni = build_newidx(it, ut)
                if use_inv:
                    pinv = np.empty_like(ni)
                    pinv[ni] = np.arange(ni.size)
                    idx = pinv
                else:
                    idx = ni
                # E[idx].T @ L0 @ E[idx] scaled
                Gs[it, ut] = (E[idx].T @ L0 @ E[idx]) * inv_sqrt[:, None] * inv_sqrt[None, :]
        stats = ensemble_stats(Gs, r)
        stats["extraction_seconds"] = float(time.time() - t1)
        results[name] = stats
        Gs_out[name] = Gs
        print(name, json.dumps({k: stats[k] for k in
              ["min_eig_all_G", "H0_trace", "max_i_diff_Hi_H0",
               "max_cross_product_fro_scaled", "sum_residual_scaled"]}), flush=True)
    results["w08_formula"] = {
        "G_w08_site_variation_max": float(w08_variation),
        "explanation": "E[newidx].T @ (L0 E)[newidx] = (P E)^* (P L0 E) = E^* L0 E, invariant under the permutation P; therefore round-1 W08 'GNS operators' are identical for every site/message (a constant multiple of one r x r matrix), not a genuine site-dependent GNS multiplication-operator tuple.",
    }
    print("W08 formula site variation:", w08_variation, flush=True)
    # choose the extraction with smaller residual as GNS seed; save both arrays maybe only best
    best_name = "G_direct" if results["G_direct"]["residual_metric_scaled"] <= results["G_inv"]["residual_metric_scaled"] else "G_inv"
    # save both if compact: 2*11*49*16*16*16 bytes ~4.4 MB each; save best + w08 base
    np.savez_compressed(OUT / "gns_r16.npz", G=Gs_out[best_name].astype(np.complex128),
                        G_direct=Gs_out["G_direct"].astype(np.complex128),
                        G_inv=Gs_out["G_inv"].astype(np.complex128),
                        G_w08_base=G_w08_00.astype(np.complex128))
    results["saved_best_extraction"] = best_name
    results["runtime_sec"] = float(time.time() - t0)
    with open(OUT / "gns_r16.json", "w") as fh:
        json.dump(results, fh, indent=2)
    print(json.dumps({"best": best_name,
                      "direct_residual": results["G_direct"]["residual_metric_scaled"],
                      "inv_residual": results["G_inv"]["residual_metric_scaled"],
                      "w08_variation": w08_variation,
                      "runtime_sec": results["runtime_sec"]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
