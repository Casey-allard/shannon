#!/usr/bin/env python3
"""Check log-majorization (product of top-k singular values) for submatrices."""
import numpy as np

rng = np.random.default_rng(11)
viol = 0
violp = 0
worstp = {p: 0.0 for p in [0.05, 0.2, 0.5, 0.8, 1.0]}
max_ratio = 0.0
for trial in range(20000):
    n = 3 + (trial % 2)
    A = rng.normal(size=(n, n))
    r = n - 1
    if trial % 2 == 0:
        idx = rng.choice(n, size=r, replace=False)
        B = A[np.ix_(idx, idx)]
    else:
        rows = rng.choice(n, size=r, replace=False)
        cols = rng.choice(n, size=r, replace=False)
        B = A[np.ix_(rows, cols)]
    sa = np.sort(np.linalg.svd(A, compute_uv=False))[::-1]
    sb = np.sort(np.linalg.svd(B, compute_uv=False))[::-1]
    pa = np.cumprod(sa[:r])
    pb = np.cumprod(sb[:r])
    ratio = np.max(pb / np.maximum(pa, 1e-300))
    max_ratio = max(max_ratio, float(ratio))
    if np.any(pb > pa * (1 + 1e-10)):
        viol += 1
    for p in worstp:
        val = np.sum(sb ** p) / np.sum(sa ** p)
        worstp[p] = max(worstp[p], float(val))
print("log-majorization violations:", viol, "max product ratio:", max_ratio)
print("max sum sigma^p(B)/sum sigma^p(A):", worstp)
