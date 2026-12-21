#!/usr/bin/env python3
"""Phase 2: rank-deficient targets for d=2,3 d-representations by alternating
projection onto (fitting affine space) intersect (rank <= r).

For each d and rank r, record the best (smallest) tail sqrt(sum_{i>r} sigma_i^2)
and the Schatten-p profile of the closest-to-rank-r representation.
"""
import json
import sys
import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PS = [0.02, 0.1, 0.2, 0.5]


def fit_project(M, d):
    P = M.copy()
    for v in range(7):
        P[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
        for w in range(7):
            if v == w:
                continue
            if (v - w) % 7 not in (1, 6):
                P[v * d:(v + 1) * d, w * d:(w + 1) * d] = 0.0
    return P


def ap(d, r, trials=12, steps=1200, seed=1):
    rng = np.random.default_rng(seed)
    N = 7 * d
    best = (np.inf, None, None)
    for t in range(trials):
        X = rng.normal(size=(N, r)) + 1j * rng.normal(size=(N, r))
        Y = rng.normal(size=(N, r)) + 1j * rng.normal(size=(N, r))
        M = X @ Y.conj().T
        for _ in range(steps):
            M = fit_project(M, d)
            U, s, Vh = np.linalg.svd(M, full_matrices=False)
            Mlow = (U[:, :r] * s[:r]) @ Vh[:r, :]
            diff = np.linalg.norm(M - Mlow)
            M = Mlow
            if diff < 1e-12:
                break
        M = fit_project(M, d)
        s = np.linalg.svd(M, compute_uv=False)
        tail = float(np.sqrt(np.sum(s[r:] ** 2)))
        if tail < best[0]:
            best = (tail, M.copy(), s.copy())
    return best


def main():
    res = {}
    for d, ranks in [(2, [7, 8, 9, 10, 11, 12, 13, 14]),
                     (3, [11, 12, 14, 16, 18, 21])]:
        res[str(d)] = {}
        for r in ranks:
            tail, M, s = ap(d, r, trials=10 if d == 2 else 5,
                            steps=1500 if d == 2 else 800, seed=100 * d + r)
            prof = {}
            for p in PS:
                st = s[s > 1e-9]
                prof[str(p)] = float(np.sum(st ** p) / d)
            res[str(d)][str(r)] = dict(tail=tail, profile=prof,
                                       sigma=[float(t) for t in s[:min(len(s), 16)]])
            print(f"d={d} r={r}: tail={tail:.3e}, profile={ {k: round(v,4) for k,v in prof.items()} }", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
