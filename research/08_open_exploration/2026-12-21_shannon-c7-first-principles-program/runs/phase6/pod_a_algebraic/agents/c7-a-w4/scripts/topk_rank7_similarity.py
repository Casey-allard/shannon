#!/usr/bin/env python3
"""Top-7 product on the rank-7 d=2 stratum M = D N_7 D^{-1}.

Exact result: M has the same eigenvalues as N_7 (2 with multiplicity 7, 0 with
multiplicity 7), so by Weyl's multiplicative majorization
prod_{i=1}^7 sigma_i(M) >= prod_{j=1}^7 |lambda_j(M)| = 2^7 = 128 >= 1.
This script only sanity-samples random block-diagonal similarities D and
records the minimum observed product (should be >=128).
"""
import json
import os
import sys
import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else None


def N7():
    N = np.zeros((14, 14), dtype=complex)
    for v in range(7):
        N[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
    for i in range(7):
        u = i; w = (i + 1) % 7
        N[2 * u + 0, 2 * w + 1] = 1
        N[2 * w + 1, 2 * u + 0] = 1
    return N


def main():
    N = N7()
    rng = np.random.default_rng(77)
    best = np.inf
    best_eig = None
    for t in range(5000):
        D = np.zeros((14, 14), dtype=complex)
        for v in range(7):
            E = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            E = E + (0.1 + rng.random() * 2) * np.eye(2)
            if abs(np.linalg.det(E)) < 1e-6:
                E = E + 2 * np.eye(2)
            D[2 * v:2 * v + 2, 2 * v:2 * v + 2] = E
        M = D @ N @ np.linalg.inv(D)
        s = np.linalg.svd(M, compute_uv=False)
        pr = float(np.prod(s[:7]))
        if pr < best:
            best = pr
            w = np.linalg.eigvals(M)
            best_eig = sorted(abs(w), reverse=True)[:8]
    print("min sampled top7 product on rank-7 similarity stratum:", best)
    print("expected exact lower bound 2^7=128; best eigenvalues magnitudes:",
          np.round(best_eig, 6))
    out = dict(min_sampled_top7_product=best, weyl_lower_bound=128.0,
               note="product >= product top7 eigenvalue magnitudes = 2^7 by Weyl")
    if OUT:
        with open(OUT, "w") as f:
            json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
