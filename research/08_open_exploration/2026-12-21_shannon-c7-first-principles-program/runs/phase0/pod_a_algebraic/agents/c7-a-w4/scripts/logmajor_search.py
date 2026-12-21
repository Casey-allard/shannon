#!/usr/bin/env python3
"""Adversarial search: can a submatrix B of A have sum sigma_i(B)^p > sum sigma_i(A)^p?"""
import numpy as np
from scipy.optimize import minimize


def ratio(x, n, r, p, mode):
    A = (x[:n * n] + 1j * x[n * n:]).reshape(n, n)
    idx = np.arange(r)
    if mode == 0:
        B = A[:r, :r]
    elif mode == 1:
        B = A[:, :r]  # r x n strip (not square)
        idx2 = np.arange(n)
        # submatrix can be rectangular; treat B via SVD anyway
    else:
        B = A[:r, :r] + 0.0
    sa = np.linalg.svd(A, compute_uv=False)
    sb = np.linalg.svd(B, compute_uv=False)
    return float(np.sum(sb ** p) / np.sum(sa ** p))


rng = np.random.default_rng(7)
for p in [0.05, 0.2, 0.5, 0.8, 1.0]:
    best = 0.0
    for trial in range(25):
        n, r, mode = 3, 2, 0
        x0 = rng.normal(size=2 * n * n)
        res = minimize(lambda x: -ratio(x, n, r, p, mode), x0, method="Nelder-Mead",
                       options=dict(maxiter=250, xatol=1e-8, fatol=1e-10))
        best = max(best, -res.fun)
    print(f"p={p}: adversarial max ratio (3x3, top-left 2x2) = {best:.8f}")
