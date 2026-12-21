#!/usr/bin/env python3
"""Sample the d=2 rank<=7 representation manifold of C7 via alternating projections.

Projection P_aff: keep edge blocks (cyclic distance 1), set diagonal blocks I2,
set nonedge blocks 0.  Projection P_r: top-r SVD truncation.
Alternate P_aff and P_r (plus optional Douglas-Rachford) from random complex
starts; record rank residual, singular values, eigenvalues, G_p scores.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)


def allowed_edge_mask():
    mask = np.zeros((14, 14), dtype=bool)
    for i in range(7):
        for a in range(2):
            for j in range(7):
                d = min(abs(i - j), 7 - abs(i - j))
                if d == 1:
                    for b in range(2):
                        mask[2*i+a, 2*j+b] = True
    return mask


def proj_aff(M):
    X = np.zeros_like(M)
    X[edge_mask] = M[edge_mask]
    for i in range(7):
        X[2*i:2*i+2, 2*i:2*i+2] = np.eye(2)
    return X


def trunc_rank(M, r=7):
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    return (U[:, :r] * s[:r][None, :]) @ Vh[:r, :]


def score_sv(s, p):
    s = np.where(s > 1e-10, s, 0.0)
    return float(np.sum(s ** p) / 2.0)


edge_mask = allowed_edge_mask()


def main():
    rng = np.random.default_rng(20261221)
    t0 = time.time()
    results = []
    ps = [0.005, 0.02, 0.05, 0.1, 0.2, 0.5]
    for trial in range(120):
        scale = 10.0 ** rng.uniform(-1.0, 1.0)
        M = proj_aff(scale * (rng.standard_normal((14, 14)) + 1j * rng.standard_normal((14, 14))))
        X = M.copy()
        beta = rng.uniform(0.3, 1.0)
        rec = None
        for it in range(1500):
            Y = proj_aff(X) if it == 0 else proj_aff(X)
            Z = trunc_rank(Y, 7)
            if it % 100 == 0:
                res = np.linalg.norm(proj_aff(Z) - Z)
                if res < 1e-9:
                    rec = Z
                    break
            X = X + beta * (Z - Y) if trial % 2 else Z
        if rec is None:
            rec = Z
        rec = proj_aff(rec) if np.linalg.norm(proj_aff(rec) - rec) < 1e-6 else rec
        # use closest feasible rank7: try final SVD truncation of projected
        rec2 = trunc_rank(proj_aff(rec), 7)
        res = np.linalg.norm(proj_aff(rec2) - rec2)
        s = np.linalg.svd(rec2, compute_uv=False)
        ev = np.linalg.eigvals(rec2)
        scores = {str(p): score_sv(s, p) for p in ps}
        results.append({
            "trial": trial, "residual": float(res), "rank": int(np.sum(s > 1e-7)),
            "singular_values": [float(x) for x in s],
            "eigenvalues_real": [float(x.real) for x in ev],
            "eigenvalues_imag": [float(x.imag) for x in ev],
            "scores": scores,
        })
        if trial % 20 == 0:
            print("trial", trial, "res", res, "rank", np.sum(s > 1e-7),
                  "eig_re", np.round(np.sort(ev.real), 3),
                  "scores", {k: round(v, 3) for k, v in scores.items()}, flush=True)
    good = [r for r in results if r["residual"] < 1e-7 and r["rank"] <= 7]
    print("good", len(good), "/", len(results), flush=True)
    best = None
    for r in good:
        for p in ps:
            val = r["scores"][str(p)]
            if val < 3.4:
                print("LOW", r["trial"], "p", p, val, flush=True)
        v = min(r["scores"].values())
        if best is None or v < best[0]:
            best = (v, r["trial"], r["scores"], r["singular_values"])
    print("best min-over-p", best, flush=True)
    # summarize eigenvalue patterns of good solutions
    if good:
        max_im = max(max(abs(x) for x in r["eigenvalues_imag"]) for r in good)
        print("max imag eig among good", max_im, flush=True)
        allreal = sum(1 for r in good if max(abs(x) for x in r["eigenvalues_imag"]) < 1e-5)
        print("good with real eig", allreal, "/", len(good), flush=True)
    (OUT / "01_rank7_manifold.json").write_text(json.dumps({
        "n_trials": len(results), "n_good": len(good),
        "best_min_over_p": None if best is None else {
            "value": best[0], "trial": best[1], "scores": best[2],
            "singular_values": best[3]},
        "results": results,
        "runtime_sec": time.time() - t0,
    }, indent=2))
    print("wrote", OUT / "01_rank7_manifold.json", flush=True)


if __name__ == "__main__":
    main()
