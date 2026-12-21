#!/usr/bin/env python3
"""
Exploration: char-7 rank of the Croot-Lev-Pach-Tao translate matrix on C7^d.

For f : F_7^d -> F_7 supported on S^d = {0,1,6}^d with f(0) != 0, let
    M_f[a,b] = f(a-b)   (343 x 343 for d=3).
Then for every independent set A of C7^d, M_f|_A is diagonal with nonzero
diagonal, so |A| <= rank_{F_7}(M_f).  This script explores the minimum of
rank_{F_7}(M_f) over such f (exact modular Gaussian elimination).

d=1: exhaustive over all 7^3 coefficient vectors.
d=2: symmetric subspace exhaustive + random search.
d=3: symmetric subspace exhaustive + random search + factorized baseline.
"""
import itertools
import json
import os
import sys
import time

import numpy as np

P = 7
HERE = os.path.dirname(os.path.abspath(__file__))


def rank_mod(A, p=7):
    """Exact rank over F_p via float-free int64 Gaussian elimination."""
    A = np.array(A, dtype=np.int64) % p
    m, n = A.shape
    r = 0
    for c in range(n):
        if r >= m:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        if r + 1 < m:
            col = A[r + 1:, c].copy()
            idx = np.nonzero(col)[0]
            if idx.size:
                A[r + 1 + idx, :] = (A[r + 1 + idx, :] - col[idx, None] * A[r][None, :]) % p
        r += 1
    return r


def cube_points(d):
    return list(itertools.product([0, 1, 6], repeat=d))


def build_matrix(fvals, pts, d):
    """fvals aligned with pts (cube); M[a,b] = f(a-b) where a,b in F_7^d."""
    N = P ** d
    # decode index -> tuple
    idx_to_t = []
    for x in range(N):
        t = []
        y = x
        for _ in range(d):
            t.append(y % P)
            y //= P
        idx_to_t.append(tuple(t))
    lookup = {t: i for i, t in enumerate(idx_to_t)}
    M = np.zeros((N, N), dtype=np.int64)
    for t, v in zip(pts, fvals):
        if v % P == 0:
            continue
        for a, ta in enumerate(idx_to_t):
            b = tuple((ta[i] - t[i]) % P for i in range(d))
            M[a, lookup[b]] = v % P
    return M


def main():
    out = {}
    d1_pts = cube_points(1)
    # d=1 exhaustive: all f(0)!=0; rank invariant under scaling
    ranks = {}
    t0 = time.time()
    for f0 in range(1, P):
        for f1 in range(P):
            for f2 in range(P):
                M = build_matrix([f0, f1, f2], d1_pts, 1)
                r = rank_mod(M)
                ranks[r] = ranks.get(r, 0) + 1
    out["d1_exhaustive_rank_histogram"] = {str(k): v for k, v in sorted(ranks.items())}
    out["d1_min_rank"] = min(ranks)
    out["d1_time_s"] = time.time() - t0

    # d=2 symmetric under signed coordinate permutations:
    # orbit values by number of nonzero coordinates: support size 0,1,2
    d2_pts = cube_points(2)
    supp = [sum(1 for c in t if c != 0) for t in d2_pts]
    ranks2 = {}
    t0 = time.time()
    for a0 in range(1, P):
        for a1 in range(P):
            for a2 in range(P):
                vals = [a0, a1, a2]
                f = [vals[s] for s in supp]
                M = build_matrix(f, d2_pts, 2)
                r = rank_mod(M)
                ranks2[r] = ranks2.get(r, 0) + 1
    out["d2_symmetric_rank_histogram"] = {str(k): v for k, v in sorted(ranks2.items())}
    out["d2_symmetric_min_rank"] = min(ranks2)
    out["d2_symmetric_time_s"] = time.time() - t0

    # d=2 random search in the full 7^9 space (f(0) fixed to 1, scale)
    rng = np.random.default_rng(20261221)
    best2 = 10 ** 9
    best2_f = None
    hist2 = {}
    t0 = time.time()
    for _ in range(200):
        f = rng.integers(0, P, size=9)
        f[0] = 1
        M = build_matrix(list(f), d2_pts, 2)
        r = rank_mod(M)
        hist2[r] = hist2.get(r, 0) + 1
        if r < best2:
            best2 = r
            best2_f = [int(x) for x in f]
    out["d2_random_n"] = 200
    out["d2_random_min_rank"] = int(best2)
    out["d2_random_histogram"] = {str(k): v for k, v in sorted(hist2.items())}
    out["d2_random_time_s"] = time.time() - t0
    out["d2_random_best_f"] = best2_f

    # d=2 full exhaustive modulo scaling is 7^8 = 5.76M too big for pure python here;
    # do a structured algebraic scan instead: fix f(0)=1, enumerate supports by
    # number of nonzero points k (C(8,k)*6^k), computing rank for all.
    t0 = time.time()
    full_hist2 = {}
    min2 = 10 ** 9
    argmin2 = None
    n_checked = 0
    FULL = os.environ.get("FULL", "0") == "1"
    for k in (range(0, 9) if FULL else []):
        for S in itertools.combinations(range(1, 9), k):
            for vals in itertools.product(range(1, P), repeat=k):
                f = [0] * 9
                f[0] = 1
                for s, v in zip(S, vals):
                    f[s] = v
                M = build_matrix(f, d2_pts, 2)
                r = rank_mod(M)
                full_hist2[r] = full_hist2.get(r, 0) + 1
                n_checked += 1
                if r < min2:
                    min2 = r
                    argmin2 = f
    out["d2_full_n"] = n_checked
    out["d2_full_rank_histogram"] = {str(k): v for k, v in sorted(full_hist2.items())}
    out["d2_full_min_rank"] = int(min2)
    out["d2_full_argmin_f"] = argmin2
    out["d2_full_time_s"] = time.time() - t0

    # d=3 symmetric under signed permutations: orbit values by support size 0..3
    d3_pts = cube_points(3)
    supp3 = [sum(1 for c in t if c != 0) for t in d3_pts]
    ranks3 = {}
    t0 = time.time()
    for a0 in range(1, P):
        for a1 in range(P):
            for a2 in range(P):
                for a3 in range(P):
                    vals = [a0, a1, a2, a3]
                    f = [vals[s] for s in supp3]
                    M = build_matrix(f, d3_pts, 3)
                    r = rank_mod(M)
                    ranks3[r] = ranks3.get(r, 0) + 1
    out["d3_symmetric_rank_histogram"] = {str(k): v for k, v in sorted(ranks3.items())}
    out["d3_symmetric_min_rank"] = min(ranks3)
    out["d3_symmetric_time_s"] = time.time() - t0

    # d=3 random full-space search
    best3 = 10 ** 9
    hist3 = {}
    t0 = time.time()
    for _ in range(100):
        f = rng.integers(0, P, size=27)
        f[0] = 1
        M = build_matrix(list(f), d3_pts, 3)
        r = rank_mod(M)
        hist3[r] = hist3.get(r, 0) + 1
        if r < best3:
            best3 = r
    out["d3_random_n"] = 100
    out["d3_random_min_rank"] = int(best3)
    out["d3_random_histogram"] = {str(k): v for k, v in sorted(hist3.items())}
    out["d3_random_time_s"] = time.time() - t0

    # factorized f: values h(t)=prod(t-a) on S per coordinate
    h = {0: 1, 1: 3, 6: 3}
    f3 = [h[t[0]] * h[t[1]] * h[t[2]] % P for t in d3_pts]
    M = build_matrix(f3, d3_pts, 3)
    out["d3_factorized_h_values"] = h
    out["d3_factorized_rank"] = int(rank_mod(M))

    with open(os.path.join(HERE, "..", "outputs", "explore_char7_rank.json"), "w") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
