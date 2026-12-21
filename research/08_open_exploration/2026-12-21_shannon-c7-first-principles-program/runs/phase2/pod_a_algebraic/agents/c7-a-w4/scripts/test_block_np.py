#!/usr/bin/env python3
"""Test the candidate inequality: for M in C^{nd x nd} with all d x d diagonal
blocks equal to I_d (no other constraints), is sum sigma_i(M)^p >= d n^p ?
Also test a few constrained small cases.

Uses analytic gradient wrt complex entries.
"""
import numpy as np
from scipy.optimize import minimize


def obj_grad(x, n, d, p, eps=0.0):
    N = n * d
    M = np.zeros((N, N), dtype=complex)
    for v in range(n):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    # variables: all off-block-diagonal entries (blocks u != v), general complex
    k = 0
    for u in range(n):
        for v in range(n):
            if u == v:
                continue
            blk = (x[k:k + d * d] + 1j * x[k + d * d:k + 2 * d * d]).reshape(d, d)
            M[u * d:(u + 1) * d, v * d:(v + 1) * d] = blk
            k += 2 * d * d
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    if eps > 0:
        se = np.sqrt(s * s + eps * eps)
        val = float(np.sum(se ** p))
        w = p * s * (se ** (p - 2.0))
    else:
        mask = s > 1e-11
        val = float(np.sum(s[mask] ** p))
        w = np.zeros_like(s)
        w[mask] = p * (s[mask] ** (p - 1.0))
    G = (U * w) @ Vh
    g = np.zeros_like(x)
    k = 0
    for u in range(n):
        for v in range(n):
            if u == v:
                continue
            blk = G[u * d:(u + 1) * d, v * d:(v + 1) * d]
            g[k:k + d * d] = blk.real.ravel()
            g[k + d * d:k + 2 * d * d] = blk.imag.ravel()
            k += 2 * d * d
    return val, g


res = []
for n, d in [(2, 2), (3, 2), (2, 3), (3, 3), (4, 2)]:
    N = n * d
    nv = 2 * d * d * n * (n - 1)
    rng = np.random.default_rng(5)
    for p in [0.1, 0.5, 0.9]:
        best = np.inf
        for trial in range(15):
            x0 = rng.normal(size=nv) * rng.choice([0.05, 0.3, 1.0, 3.0])
            r = minimize(lambda x: obj_grad(x, n, d, p), x0, jac=True, method="L-BFGS-B",
                         options=dict(maxiter=500, ftol=1e-15, gtol=1e-11))
            best = min(best, r.fun)
        target = d * n ** p
        print(f"n={n} d={d} p={p}: best sum sigma^p = {best:.6f}, d*n^p={target:.6f}, "
              f"violation={best < target - 1e-6}")
