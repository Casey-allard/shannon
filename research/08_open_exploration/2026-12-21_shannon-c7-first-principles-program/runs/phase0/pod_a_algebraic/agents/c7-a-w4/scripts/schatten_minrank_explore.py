#!/usr/bin/env python3
"""Exploratory probe of the Schatten-p fitting-rank family

    F_p(G) = inf { ||M||_p^p : M over C, M_ii = 1, M_ij = 0 for non-edges i!=j },

where ||M||_p^p = sum_i sigma_i(M)^p.

Laws (proved in README):
  * alpha(G) <= F_p(G) for all p > 0   (compression / weak majorization + diag 1)
  * F_p(G box H) <= F_p(G) F_p(H)       (tensor product + Schatten multiplicativity)
  * F_p(G) -> minrank_C(G) as p -> 0+

This script only *searches* for low values.  Deterministic seeds.
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
import json
import math
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None


def cycle_adj(q):
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def oriented_edges(A):
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(n) if A[i, j] == 1]


def build_M(x, n, edges, cplx=True):
    M = np.eye(n, dtype=complex if cplx else float)
    if cplx:
        for k, (i, j) in enumerate(edges):
            M[i, j] = x[2 * k] + 1j * x[2 * k + 1]
    else:
        for k, (i, j) in enumerate(edges):
            M[i, j] = x[k]
    return M


def schatten_p(M, p, eps=1e-15):
    s = np.linalg.svd(M, compute_uv=False)
    if p <= 0:
        return float(np.sum(s > 1e-9))
    # smooth regularisation of zero singular values
    return float(np.sum((s * s + eps) ** (p / 2.0)))


def optimize(A, p, n_starts=40, seed=12345, cplx=True, maxiter=400, eps=1e-15):
    n = A.shape[0]
    edges = oriented_edges(A)
    dim = len(edges) * (2 if cplx else 1)
    rng = np.random.default_rng(seed)
    best = (np.inf, None)

    def fun(x):
        return schatten_p(build_M(x, n, edges, cplx), p, eps)

    starts = [np.zeros(dim)]
    # structured: real symmetric circulant-ish +-1 random
    for _ in range(n_starts):
        starts.append(rng.normal(0.0, 1.0, size=dim) * rng.choice([0.1, 0.3, 1.0]))

    for x0 in starts:
        res = minimize(fun, x0, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-14, gtol=1e-10))
        if res.fun < best[0]:
            best = (float(res.fun), res.x.copy())
    val, x = best
    M = build_M(x, n, edges, cplx)
    s = np.linalg.svd(M, compute_uv=False)
    return dict(p=p, value=val, singular_values=[float(t) for t in s],
                rel_singular=" ".join(f"{t:.3e}" for t in s),
                n_edges=len(edges))


def main():
    results = {}
    for name, q in [("C5", 5), ("C7", 7)]:
        A = cycle_adj(q)
        results[name] = {}
        # p -> 0 : estimate minrank via rank of best fit (p very small)
        for p in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]:
            r = optimize(A, p, n_starts=10, seed=1000 + int(p * 100), maxiter=160)
            # true unregularised value with SVD of the found matrix
            results[name][str(p)] = r
            print(f"{name} p={p:.2f} value={r['value']:.6f} s={r['rel_singular']}", flush=True)
        # analytic reference values
        if q == 5:
            results[name]["reference"] = dict(theta=math.sqrt(5.0), alpha=2, minrank=3)
        else:
            results[name]["reference"] = dict(
                theta=7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)),
                alpha=3, minrank=4)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(results, f, indent=1, default=float)
    print("DONE")


if __name__ == "__main__":
    main()
