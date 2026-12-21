#!/usr/bin/env python3
"""Search for partial-isometry d-representations of paths P3..P6.

If M has diag blocks I_d, zeros on nonedges and all nonzero singular values
equal 1, then ||M||_p^p/d = rank(M)/d.  With rank=alpha(P_k)*d this would attain
the universal lower bound alpha, hence G_p(P_k)=alpha(P_k) for all p>0.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def path_adj(k):
    A = np.zeros((k, k), dtype=bool)
    for i in range(k - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def solve_path(k, d, trials=20, iters=800, seed=0):
    rng = np.random.default_rng(seed)
    A = path_adj(k)
    n = k * d
    allowed = np.zeros((n, n), dtype=bool)
    for i in range(k):
        for j in range(k):
            if A[i, j]:
                allowed[d*i:d*i+d, d*j:d*j+d] = True
    diag_idx = np.zeros((n, n), dtype=bool)
    for i in range(k):
        diag_idx[d*i:d*i+d, d*i:d*i+d] = True
    alpha = (k + 1) // 2
    r = alpha * d

    def proj_aff(M):
        X = np.zeros_like(M)
        X[allowed] = M[allowed]
        for i in range(k):
            X[d*i:d*i+d, d*i:d*i+d] = np.eye(d)
        return X

    def proj_pi(M):
        U, s, Vh = np.linalg.svd(M, full_matrices=False)
        sp = np.zeros_like(s)
        sp[:r] = 1.0
        return (U * sp[None, :]) @ Vh

    best = None
    for t in range(trials):
        M = proj_aff(0.5 * (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))))
        X = M.copy()
        for it in range(iters):
            Y = proj_aff(X)
            Z = proj_pi(Y)
            X = Z if t % 2 == 0 else 0.5 * (X + Z)
        Z = proj_pi(proj_aff(Z))
        res = float(np.linalg.norm(proj_aff(Z) - Z))
        sv = np.linalg.svd(Z, compute_uv=False)
        if best is None or res < best[0]:
            best = (res, Z.copy(), sv)
        if res < 1e-8:
            break
    return {"k": k, "d": d, "rank_target": r, "alpha": alpha,
            "best_residual": None if best is None else best[0],
            "singular_values": None if best is None else [float(x) for x in best[2]]}


def main():
    out = {}
    for k in (3, 4, 5, 6):
        for d in (1, 2):
            rec = solve_path(k, d, trials=8 if d == 1 else 20, iters=500 if d == 1 else 800,
                              seed=100 * k + d)
            out[f"P{k}_d{d}"] = rec
            print(k, d, rec["best_residual"],
                  rec["singular_values"][:rec["rank_target"] + 2], flush=True)
    (OUT / "01_paths_partial_isometry.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "01_paths_partial_isometry.json")


if __name__ == "__main__":
    main()
