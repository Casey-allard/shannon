#!/usr/bin/env python3
"""Explore independent sets and their Aut-orbits in C7 x Cbar7."""
from __future__ import annotations
import collections, json, sys, time
import numpy as np
from explore_orbits import cycle, complement, strong_product, automorphisms, independent_sets


def max_indep_size(A, verbose=False):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = [0]

    def rec(cand, size):
        if size + cand.bit_count() <= best[0]:
            return
        if not cand:
            best[0] = max(best[0], size); return
        # pick vertex with max degree in cand
        u = -1; bestc = -1
        x = cand
        while x:
            b = x & -x; v = b.bit_length() - 1
            c = (nbr[v] & cand).bit_count()
            if c > bestc:
                bestc = c; u = v
            x &= ~b
        bu = 1 << u
        rec(cand & ~nbr[u] & ~bu, size + 1)
        rec(cand & ~bu, size)

    rec((1 << n) - 1, 0)
    return best[0]


if __name__ == "__main__":
    C7 = cycle(7); C7b = complement(C7)
    A = strong_product(C7, C7b)
    n = 49
    print("alpha search...", flush=True)
    t0 = time.time()
    a = max_indep_size(A)
    print("alpha(C7 x Cbar7) =", a, f"({time.time()-t0:.2f}s)", flush=True)
    for k in range(1, a + 1):
        t0 = time.time()
        ss = independent_sets(A, target=k)
        print(f"k={k}: {len(ss)} independent sets ({time.time()-t0:.2f}s)", flush=True)
    print("automorphisms...", flush=True)
    t0 = time.time()
    autos = automorphisms(A)
    print("|Aut|=", len(autos), f"({time.time()-t0:.2f}s)", flush=True)
    # orbits on size-7 independent sets
    ss = independent_sets(A, target=7)
    seen = set(); orbits = []
    for S in ss:
        key = frozenset(S)
        if key in seen:
            continue
        orb = {frozenset(g[i] for i in S) for g in autos}
        seen |= orb
        orbits.append((sorted(S), len(orb)))
    print("#orbits of size-7 independent sets:", len(orbits), flush=True)
    for S, osz in orbits:
        pts = [(v // 7, v % 7) for v in S]
        print("  orbit size", osz, "rep", pts)
    # all-orbits count of all independent sets
    totalsets = 0; totalorbs = 0
    for k in range(1, a + 1):
        ss = independent_sets(A, target=k)
        seen = set(); os = []
        for S in ss:
            key = frozenset(S)
            if key in seen: continue
            orb = {frozenset(g[i] for i in S) for g in autos}
            seen |= orb; os.append(S)
        print(f"k={k}: orbits={len(os)}, sizes={sorted(collections.Counter(len({frozenset(g[i] for i in S) for g in autos}) for S in os).items())}", flush=True)
        totalsets += len(ss); totalorbs += len(os)
    print("total independent sets:", totalsets, "total orbits:", totalorbs)
    # Also: full Aut orbits on V, orbitals and check orbit of diagonal lines Delta_k
    seen = set(); vorb = []
    for x in range(n):
        if x in seen: continue
        o = {g[x] for g in autos}; seen |= o; vorb.append(sorted(o))
    print("vertex orbits:", [len(o) for o in vorb])
    # Check which vertices lie on a maximum independent set of size 7 etc.
    # Orbits of maximum indep sets under diagonal D14? not needed here
