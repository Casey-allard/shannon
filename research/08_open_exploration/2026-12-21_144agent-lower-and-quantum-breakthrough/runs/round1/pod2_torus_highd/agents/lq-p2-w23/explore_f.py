#!/usr/bin/env python3
"""Exploration: weakly dissociated sets in F_7^m.

d_max(m) = max d such that there exist a_1..a_d in F_7^m with all 2^d subset
sums distinct (equivalently a linear map F_7^d -> F_7^m injective on {0,1}^d,
equivalently a subspace H <= F_7^d of dimension d-m avoiding B={0,+-1}^d\\{0}).

Counting bound: 2^d <= 7^m  =>  d <= floor(m log_2 7) = floor(2.80735 m).
We try to find constructions at the counting bound by DFS/backtracking with
the first m columns normalised to e_1..e_m (valid whenever the columns span
F_7^m, which is necessary when d is maximal since 2^d > 7^{m-1}).
"""
from __future__ import annotations

import itertools
import random
import sys
import time

import numpy as np


def vecs(m):
    return list(itertools.product(range(7), repeat=m))


def add(a, b):
    return tuple((x + y) % 7 for x, y in zip(a, b))


def sub(a, b):
    return tuple((x - y) % 7 for x, y in zip(a, b))


def neg(a):
    return tuple((-x) % 7 for x in a)


def subset_sums(cols):
    S = {tuple([0] * len(cols[0])) if cols else ()}
    for a in cols:
        S = S | {add(s, a) for s in S}
    return S


def check(cols, m):
    S = subset_sums(cols)
    return len(S) == 2 ** len(cols), len(S)


def normalize_search(m, d, time_limit=60.0, seed=0, verbose=True):
    """DFS with first m columns = identity basis."""
    rng = random.Random(seed)
    G = vecs(m)
    e = [tuple(1 if i == j else 0 for j in range(m)) for i in range(m)]
    if d < m:
        cols = [e[i] for i in range(d)]
        return cols
    S0 = subset_sums(e)
    # candidate pool: all vectors excluding S-S maybe recomputed
    t0 = time.time()
    nodes = [0]
    best = [m]

    def dfs(S, cols, depth):
        nodes[0] += 1
        if depth == d:
            return cols
        if time.time() - t0 > time_limit:
            return None
        # candidate vectors a with (S+a) disjoint S, i.e. a notin S-S
        # compute S-S explicitly
        # (do this incrementally-ish; fine for small S)
        Slist = list(S)
        SS = set()
        for x in Slist:
            for y in Slist:
                SS.add(sub(x, y))
        cands = [a for a in G if a not in SS]
        # symmetry: a and -a give the same new S up to translation? new S
        # S u (S+a); replacing a by -a gives S u (S-a) = (S u (S+a)) - a,
        # which is a translate of the new subset-sum set containing 0? it
        # contains 0 too; and extendability is translation invariant.  So
        # restrict to a canonical representative of {a,-a}.
        reps = {}
        for a in cands:
            na = neg(a)
            reps.setdefault(min(a, na), a)
        cands = list(reps.values())
        rng.shuffle(cands)
        # heuristic: prefer candidates giving smaller S'-S'? unknown; random
        for a in cands:
            Sa = {add(s, a) for s in S}
            if Sa & S:
                continue
            Snew = S | Sa
            if len(Snew) * (2 ** (d - depth - 1)) > 7 ** m:
                continue
            r = dfs(Snew, cols + [a], depth + 1)
            if r is not None:
                return r
        return None

    res = dfs(S0, e, m)
    if verbose:
        print(f"m={m} d={d} search: {'FOUND' if res else 'not found'}"
              f" nodes={nodes[0]} time={time.time()-t0:.1f}s", flush=True)
    return res


def main():
    # --- m=1
    print("m=1: d_max >= 2 via columns (1,), (3,) :",
          check([(1,), (3,)], 1))
    # --- m=2, d=5 : enumerate a3,a4,a5 with a1=e1,a2=e2
    m = 2
    e = [(1, 0), (0, 1)]
    S0 = subset_sums(e)
    G = vecs(m)
    found = None
    t0 = time.time()
    # incremental enumeration with pruning
    def rec(S, cols, depth):
        global found
        if depth == 5:
            return cols
        Slist = list(S)
        SS = {sub(x, y) for x in Slist for y in Slist}
        for a in G:
            if a in SS:
                continue
            Sa = {add(s, a) for s in S}
            if Sa & S:
                continue
            Snew = S | Sa
            if len(Snew) * (2 ** (5 - depth - 1)) > 49:
                continue
            r = rec(Snew, cols + [a], depth + 1)
            if r:
                return r
        return None
    res = rec(S0, e, 2)
    print("m=2 d=5 exhaustive-normalised:", res, "time", round(time.time() - t0, 2))
    if res:
        # verify actual injectivity
        print("  check:", check(res, 2))
        # convert to H basis (kernel of 2x5 matrix with those columns)
        A = np.array([[c[j] for c in res] for j in range(2)], dtype=np.int64)
        print("  A=", A.tolist())

    # --- m=3, d=8 : randomised DFS with node budget
    for seed in range(int(sys.argv[1]) if len(sys.argv) > 1 else 3):
        r = normalize_search(3, 8, time_limit=25.0, seed=seed)
        if r:
            print("  check:", check(r, 3))
            A = np.array([[c[j] for c in r] for j in range(3)], dtype=np.int64)
            print("  A=", A.tolist())
            break


if __name__ == "__main__":
    main()
