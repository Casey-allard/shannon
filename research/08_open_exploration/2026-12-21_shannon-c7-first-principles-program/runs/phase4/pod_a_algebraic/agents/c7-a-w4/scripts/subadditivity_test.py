#!/usr/bin/env python3
"""Numerically test: for 0<p<=1 and general complex matrices A,B,
    sum sigma_i(A+B)^p <= sum sigma_i(A)^p + sum sigma_i(B)^p ?
Also test whether max ratio approaches/exceeds 1."""
import numpy as np

rng = np.random.default_rng(1234)
for p in [0.1, 0.3, 0.5, 0.7, 0.9, 1.0]:
    max_ratio = 0.0
    viol = 0
    for t in range(30000):
        n = 2 + (t % 3)
        kind = t % 6
        A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        if kind == 0:
            B = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        elif kind == 1:
            B = A * (0.5 + rng.random())
        elif kind == 2:
            B = np.ones((n, n))
            A = np.ones((n, n)) + 0.01 * A
        elif kind == 3:
            A = np.diag(rng.normal(size=n)); B = np.diag(rng.normal(size=n))
        elif kind == 4:
            # rank one aligned/anti-aligned
            u = rng.normal(size=(n, 1)); v = rng.normal(size=(1, n))
            w = rng.normal(size=(n, 1)); z = rng.normal(size=(1, n))
            A = u @ v; B = -w @ z
            if t % 2 == 0:
                B = w @ z
        else:
            A = rng.choice([-1, 0, 1], size=(n, n)).astype(float)
            B = rng.choice([-1, 0, 1], size=(n, n)).astype(float)
        sa = np.linalg.svd(A, compute_uv=False)
        sb = np.linalg.svd(B, compute_uv=False)
        sab = np.linalg.svd(A + B, compute_uv=False)
        ra = float(np.sum(sa ** p)); rb = float(np.sum(sb ** p)); rab = float(np.sum(sab ** p))
        if ra + rb > 0:
            ratio = rab / (ra + rb)
            max_ratio = max(max_ratio, ratio)
            if ratio > 1 + 1e-9:
                viol += 1
    print(f"p={p}: violations={viol}, max ratio sum(A+B)^p/(sumA+sumB)={max_ratio:.6f}")
