#!/usr/bin/env python3
"""Test whether a submatrix B can have larger Schatten-p quasinorm than A.

If yes for some p<1, compression monotonicity / independent-set normalization
of the Schatten-p fitting bound fails for that p.
"""
import numpy as np

rng = np.random.default_rng(1)
ps = [0.1, 0.3, 0.5, 0.7, 0.9, 1.0, 1.5]
worst = {p: (0.0, None) for p in ps}
for trial in range(20000):
    n = 3 if trial % 2 == 0 else 4
    A = rng.normal(size=(n, n))
    # diagonal submatrix (as used for independent set) OR arbitrary submatrix
    if trial % 3 == 0:
        idx = rng.choice(n, size=max(1, n - 1), replace=False)
        B = A[np.ix_(idx, idx)]
    else:
        r = max(1, n - 1)
        rows = rng.choice(n, size=r, replace=False)
        cols = rng.choice(n, size=r, replace=False)
        B = A[np.ix_(rows, cols)]
    sa = np.linalg.svd(A, compute_uv=False)
    sb = np.linalg.svd(B, compute_uv=False)
    for p in ps:
        ra = np.sum(sa ** p)
        rb = np.sum(sb ** p)
        ratio = rb / ra
        if ratio > worst[p][0]:
            worst[p] = (ratio, (A.copy(), B.copy()))
for p in ps:
    print(f"p={p}: max ||B||_p^p / ||A||_p^p = {worst[p][0]:.6f}")
print()
# Also test the specific needed inequality: M fitting C7-ish diag=1, B=I_m for m=3
# random matrix with diag 1, compute sum sigma^p vs alpha=?
for m in [2, 3]:
    best = {p: 1e9 for p in ps}
    for trial in range(5000):
        # matrix with m diagonal ones (embed in n=4)
        n = 4
        A = rng.normal(size=(n, n)) * 0.5
        for i in range(m):
            A[i, i] = 1.0
        sa = np.linalg.svd(A, compute_uv=False)
        for p in ps:
            val = np.sum(sa ** p)
            if val < best[p]:
                best[p] = val
    print(f"min sum sigma^p over random matrices with {m} diag ones:", {p: round(best[p], 4) for p in ps})
