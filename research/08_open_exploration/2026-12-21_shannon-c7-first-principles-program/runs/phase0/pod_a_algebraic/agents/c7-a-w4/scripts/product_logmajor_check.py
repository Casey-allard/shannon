#!/usr/bin/env python3
"""Numerical check of multiplicative log-majorization s(AB) <=_log s(A)s(B),
which (with s(PAQ) <=_log s(P)s(A)s(Q)) yields submatrix monotonicity of
sum_i sigma_i^p for every p>0."""
import numpy as np

rng = np.random.default_rng(123)
viol = 0
maxr = 0.0
for _ in range(20000):
    n = 3 + rng.integers(0, 2)
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    B = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    sa = np.sort(np.linalg.svd(A, compute_uv=False))[::-1]
    sb = np.sort(np.linalg.svd(B, compute_uv=False))[::-1]
    sab = np.sort(np.linalg.svd(A @ B, compute_uv=False))[::-1]
    lhs = np.cumprod(sab)
    rhs = np.cumprod(sa * sb)
    r = float(np.max(lhs / np.maximum(rhs, 1e-300)))
    maxr = max(maxr, r)
    if np.any(lhs > rhs * (1 + 1e-9)):
        viol += 1
print("product log-majorization violations:", viol, "max ratio:", maxr)
