#!/usr/bin/env python3
"""Alternating-projection search for low-rank d-representations of Q_H.

For d=2,3,4: project onto affine constraints (diag blocks I_d, zero on ordered
nonedges, edge blocks free) and onto rank <= r via SVD, from random complex
starts.  A convergent point gives rank(M)/d <= r/d.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from qh_common import adjacency_Q  # noqa: E402

verts, A = adjacency_Q((1, 2, 3))
N = 49


def build_masks(d):
    allowed = np.kron(A.astype(bool), np.ones((d, d), dtype=bool))
    # Actually block (i,j) allowed iff A[i,j]
    allowed = np.zeros((N * d, N * d), dtype=bool)
    for i in range(N):
        for j in range(N):
            if A[i, j]:
                allowed[d*i:d*i+d, d*j:d*j+d] = True
    diag = np.zeros_like(allowed)
    for i in range(N):
        diag[d*i:d*i+d, d*i:d*i+d] = True
    return allowed, diag


def proj_aff(M, d, allowed, diag):
    X = np.zeros_like(M)
    X[allowed] = M[allowed]
    X[diag] = 0.0
    for i in range(N):
        X[d*i:d*i+d, d*i:d*i+d] = np.eye(d)
    return X


def trunc(M, r):
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    return (U[:, :r] * s[:r][None, :]) @ Vh[:r, :]


def main():
    rng = np.random.default_rng(20261222)
    out = {}
    configs = [(2, 10, 24, 300), (2, 11, 16, 250), (2, 12, 12, 220),
               (3, 15, 12, 200), (3, 16, 8, 180), (4, 20, 5, 150)]
    for d, r, trials, iters in configs:
        allowed, diag = build_masks(d)
        best = None
        good = None
        for t in range(trials):
            sc = 10.0 ** rng.uniform(-1.0, 1.0)
            M = sc * (rng.standard_normal((N*d, N*d)) + 1j * rng.standard_normal((N*d, N*d)))
            X = M.copy()
            Z = X
            beta = 0.5
            for it in range(iters):
                Y = proj_aff(X, d, allowed, diag)
                Z = trunc(Y, r)
                X = X + beta * (Z - Y) if t % 2 else Z
            Z = trunc(proj_aff(Z, d, allowed, diag), r)
            res = float(np.linalg.norm(proj_aff(Z, d, allowed, diag) - Z))
            if best is None or res < best[0]:
                best = (res, Z.copy())
            print(f"d={d} r={r} trial={t} res={res:.3e}", flush=True)
            if res < 1e-7:
                good = Z.copy()
                break
        rec = {"d": d, "r": r, "trials": trials, "iters": iters,
               "best_residual": None if best is None else best[0],
               "good": good is not None,
               "rank_over_d": r / d}
        if good is not None:
            np.save(OUT / f"qh_d{d}_r{r}_witness.npy", good)
        elif best is not None and best[0] < 0.05:
            np.save(OUT / f"qh_d{d}_r{r}_bestapprox.npy", best[1])
        out[f"d{d}_r{r}"] = rec
        print("RESULT", rec, flush=True)
    (OUT / "05_fractional_rank_probe.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "05_fractional_rank_probe.json", flush=True)


if __name__ == "__main__":
    main()
