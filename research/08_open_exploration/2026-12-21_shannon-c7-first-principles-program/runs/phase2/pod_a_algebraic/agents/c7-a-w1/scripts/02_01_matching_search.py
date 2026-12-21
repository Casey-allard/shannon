#!/usr/bin/env python3
"""Exhaustive 0/1 permutation-block / matching matrices M=I+P for C7 d=2.

Allowed P maps each coordinate (i,a) to a coordinate (j,b) with j=i±1 mod 7.
There are exactly 16640 perfect matchings (DP count and enumeration).
For each P, I+P has singular values determined by the cycle lengths of P:
  for a cycle of length L, singular values are 2|cos(pi k/L)|, k=0..L-1.
We compute the distribution and the best G_p = (1/2) sum sigma^p over all P.
Also enumerate symmetric clique-partition matrices (pair cliques + singletons).
"""
from __future__ import annotations

import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def allowed_matrix():
    A = [[False] * 14 for _ in range(14)]
    for i in range(7):
        for a in range(2):
            for j in (i - 1, i + 1):
                j %= 7
                for b in range(2):
                    A[2*i+a][2*j+b] = True
    return A


def enumerate_matchings():
    A = allowed_matrix()
    # order rows by increasing index, adjacency bitmasks
    adjmask = [sum(1 << j for j in range(14) if A[i][j]) for i in range(14)]
    from functools import lru_cache

    @lru_cache(None)
    def count(row, used):
        if row == 14:
            return 1 if used == (1 << 14) - 1 else 0
        total = 0
        avail = adjmask[row] & ~used
        while avail:
            bit = avail & -avail
            avail -= bit
            total += count(row + 1, used | bit)
        return total

    n = count(0, 0)
    perms = []

    def rec(row, used, p):
        if row == 14:
            perms.append(tuple(p))
            return
        avail = adjmask[row] & ~used
        while avail:
            bit = avail & -avail
            avail -= bit
            j = bit.bit_length() - 1
            p[row] = j
            rec(row + 1, used | bit, p)

    rec(0, 0, [-1] * 14)
    assert len(perms) == n
    return n, perms


def cycle_lengths(p):
    seen = [False] * 14
    lens = []
    for i in range(14):
        if not seen[i]:
            L = 0
            j = i
            while not seen[j]:
                seen[j] = True
                j = p[j]
                L += 1
            lens.append(L)
    return tuple(sorted(lens))


def cycle_score(lens, p):
    tot = 0.0
    for L in lens:
        for k in range(L):
            v = 2.0 * abs(math.cos(math.pi * k / L))
            if v > 1e-12:
                tot += v ** p
    return tot / 2.0


def enumerate_symmetric_partitions():
    """All matchings (partial) on 14 coords with edges only between adjacent base vertices."""
    edges = []
    for i in range(7):
        for a in range(2):
            for j in (i - 1, i + 1):
                j %= 7
                for b in range(2):
                    u, v = 2*i+a, 2*j+b
                    if u < v:
                        edges.append((u, v))
    # deduplicate
    edges = sorted(set(edges))
    adj = [[] for _ in range(14)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    counts = Counter()

    def rec(available, k):
        if available == 0:
            counts[k] += 1
            return
        # choose lowest vertex u
        u = (available & -available).bit_length() - 1
        # leave u unmatched
        rec(available & ~(1 << u), k)
        for v in adj[u]:
            if (available >> v) & 1:
                rec(available & ~(1 << u) & ~(1 << v), k + 1)

    rec((1 << 14) - 1, 0)
    return counts


def main():
    n, perms = enumerate_matchings()
    print("perfect matchings:", n, flush=True)
    cycles = Counter(cycle_lengths(p) for p in perms)
    print("number of cycle types:", len(cycles), flush=True)
    for ct, c in sorted(cycles.items()):
        print(" ", ct, c, flush=True)
    ps = [0.001, 0.005, 0.02, 0.05, 0.1, 0.2, 0.5, 0.8, 0.99]
    best = {str(p): (1e9, None) for p in ps}
    best_min = (1e9, None, None)
    for ct, c in cycles.items():
        vals = {str(p): cycle_score(ct, p) for p in ps}
        for p in ps:
            if vals[str(p)] < best[str(p)][0]:
                best[str(p)] = (vals[str(p)], ct)
        # find min over p numerically on fine grid and record
        pv = min(vals.items(), key=lambda kv: kv[1])
        if pv[1] < best_min[0]:
            best_min = (pv[1], pv[0], ct)
    print("best per p:", {k: (round(v[0], 8), v[1]) for k, v in best.items()}, flush=True)
    print("best min-over-grid:", best_min, flush=True)
    # N7 / involution type (2,2,2,2,2,2,2)
    print("N7 cycle type score:", cycle_score((2,)*7, 0.02), flush=True)

    counts = enumerate_symmetric_partitions()
    print("symmetric clique partitions by #pairs:", dict(counts), flush=True)
    # value for k pairs: 7 - k + k*2^(p-1)
    sym_rows = []
    for k in range(8):
        if counts[k] == 0:
            continue
        sym_rows.append({
            "k_pairs": k, "count": counts[k],
            "values": {str(p): 7.0 - k + k * (2.0 ** (p - 1)) for p in ps},
        })
    out = {
        "n_perfect_matchings": n,
        "cycle_type_counts": {"".join(map(str, k)): v for k, v in cycles.items()},
        "cycle_types": [{"cycle_lengths": list(k), "count": v,
                         "scores": {str(p): cycle_score(k, p) for p in ps}}
                        for k, v in sorted(cycles.items())],
        "best_per_p": {k: {"value": v[0], "cycle_type": list(v[1])} for k, v in best.items()},
        "best_min_over_grid": {"value": best_min[0], "p_key": best_min[1], "cycle_type": list(best_min[2])},
        "symmetric_clique_partition_counts": {str(k): v for k, v in counts.items()},
        "symmetric_clique_partition_values": sym_rows,
    }
    (OUT / "02_matching_search.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "02_matching_search.json", flush=True)


if __name__ == "__main__":
    main()
