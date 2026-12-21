#!/usr/bin/env python3
"""Small-d exact / randomised determination of D(m) and k(d).

D(m) = max size of A subset F7^m with no nontrivial {-1,0,1} relation
     = max d such that there is an m x d parity-check matrix with kernel
       avoiding B\\{0}.   k(d) = max{k : D(d-k) >= d} = d - min{m : D(m) >= d}.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
import numpy as np

import gf7lib as g

P = 7


def directions(m):
    """Canonical representatives of nonzero vectors mod +-1."""
    out = []
    for v in itertools.product(range(P), repeat=m):
        if not any(v):
            continue
        # canonical: first nonzero coordinate in {1,2,3}
        first = next(x for x in v if x != 0)
        if first in (1, 2, 3):
            out.append(v)
    return out


def avoids_dirs(A_list, m):
    """A_list: list of m-tuples. Test exact no-ternary-relation."""
    if not A_list:
        return True
    M = np.array(A_list, dtype=np.int64).T  # m x len
    return g.mitm_zero_count(M) == 1


def set_avoids(vecs, m):
    M = np.array(vecs, dtype=np.int64).T
    return g.mitm_zero_count(M) == 1


def brute_D_small(m, rng=None):
    """Exhaustive: greedy lower bound + check all (best+1)-subsets (hereditary)."""
    dirs = directions(m)
    n = len(dirs)
    best = []
    for _ in range(300):
        order = list(range(n))
        if rng is not None:
            rng.shuffle(order)
        cur = []
        for idx in order:
            cand = cur + [dirs[idx]]
            if avoids_dirs(cand, m):
                cur = cand
        if len(cur) > len(best):
            best = cur
    target = len(best) + 1
    cnt = 0
    found = None
    for comb in itertools.combinations(range(n), target):
        cnt += 1
        if avoids_dirs([dirs[i] for i in comb], m):
            found = [dirs[i] for i in comb]
            break
    if found is not None:
        best = found
    return len(best), best, cnt


def greedy_D(m, trials=200, rng=None):
    """Randomised greedy construction of a large ternary-zero-sum-free set."""
    dirs = directions(m)
    n = len(dirs)
    best = []
    for _ in range(trials):
        order = np.arange(n)
        if rng is not None:
            rng.shuffle(order)
        cur = []
        for idx in order:
            cand = cur + [dirs[int(idx)]]
            if avoids_dirs(cand, m):
                cur = cand
        if len(cur) > len(best):
            best = cur
    return len(best), best


if __name__ == "__main__":
    rng = np.random.default_rng(12345)
    out = {}
    t0 = time.time()
    # m=1 exact
    for m in [1]:
        s, b, _ = brute_D_small(m, rng)
        out[m] = {"D": s, "witness": [list(map(int, v)) for v in b], "exact": True}
        print("m", m, "D", s, "witness", b, "t", round(time.time() - t0, 2))
    # m=2 exhaustive
    s, b, _ = brute_D_small(2, rng)
    out[2] = {"D": s, "witness": [list(map(int, v)) for v in b], "exact": True}
    print("m", 2, "D", s, "witness", b, "t", round(time.time() - t0, 2))
    for m in [3, 4, 5, 6]:
        s, b = greedy_D(m, trials=300, rng=rng)
        out[m] = {"D_lower": s, "witness": [list(map(int, v)) for v in b], "exact": False}
        print("m", m, "D>=", s, "t", round(time.time() - t0, 2))
    print(json.dumps(out, indent=1))
