#!/usr/bin/env python3
"""Exact small-exchange engine for Z7^5 independent sets (cyclic L_inf >= 2).

Given a current independent set S (indices into Z7^5, 0..16806), we classify
outside vertices by their conflict set C(v) = {s in S : dist_inf(v,s) <= 1}.
For a removal set R subset of S, the exchange pool is P_R = {v outside S :
C(v) subset R}.  Any independent subset I of P_R gives a new independent set
(S \\ R) union I.  It improves the size iff |I| > |R|; it preserves size iff
|I| = |R|.

This module implements exact pool enumeration (r <= 3) and exact maximum
independent set on the tiny pools (branch and bound with bitmasks).
"""
from __future__ import annotations

from itertools import combinations

import numpy as np

POW7 = np.array([7 ** k for k in range(5)], dtype=np.int64)
NVERT = 7 ** 5
OFFS = np.array([[(i, j, k, l, m) for i in (-1, 0, 1) for j in (-1, 0, 1)
                  for k in (-1, 0, 1) for l in (-1, 0, 1) for m in (-1, 0, 1)
                  if (i, j, k, l, m) != (0, 0, 0, 0, 0)]], dtype=np.int64)[0]
assert OFFS.shape == (242, 5)

ALL_COORDS = np.array([[(v // POW7[k]) % 7 for k in range(5)] for v in range(NVERT)],
                      dtype=np.int64)


def encode(coords):
    return int((np.asarray(coords, dtype=np.int64) * POW7).sum())


def conflict_matrix_from_coords(coords):
    A = np.asarray(coords, dtype=np.int64)
    D = np.abs(A[:, None, :] - A[None, :, :])
    D = np.minimum(D, 7 - D)
    M = D.max(axis=2) <= 1
    np.fill_diagonal(M, False)
    return M


def conflict_matrix_from_vertices(verts):
    return conflict_matrix_from_coords(ALL_COORDS[np.asarray(verts, dtype=np.int64)])


def mis_enumerate(adj, m, cap=64):
    """Exact maximum independent sets of a graph with m<=~20 given bitmask adj.

    Returns (best_size, list_of_solution_masks) with at most cap solutions.
    """
    best = [0]
    sols = []

    def popcount(x):
        return x.bit_count()

    def rec(cand, chosen):
        pc = popcount(cand)
        if pc == 0:
            sz = popcount(chosen)
            if sz > best[0]:
                best[0] = sz
                sols.clear()
                sols.append(chosen)
            elif sz == best[0] and len(sols) < cap:
                sols.append(chosen)
            return
        if popcount(chosen) + pc < best[0]:
            return
        # pick vertex with max degree inside cand for branching
        v = -1
        dv = -1
        cc = cand
        while cc:
            b = cc & -cc
            i = b.bit_length() - 1
            d = popcount(adj[i] & cand)
            if d > dv:
                dv = d
                v = i
            cc ^= b
        bit = 1 << v
        # exclude v
        rec(cand & ~bit, chosen)
        # include v
        rec(cand & ~adj[v] & ~bit, chosen | bit)

    rec((1 << m) - 1, 0)
    return best[0], sols


def analyze(S, small_limit=3):
    """Compute conflict counts C(v) for all outside vertices.

    Returns dict with:
      cnt[v] (for outside v), groups: dict C-tuple -> list of vertex ids
      only for |C|<=small_limit (plus maybe larger counts separately)
    """
    S = np.asarray(S, dtype=np.int64)
    n = len(S)
    inS = np.zeros(NVERT, dtype=bool)
    idxS = (S * POW7).sum(axis=1)
    inS[idxS] = True
    # all conflict incidences from S
    allnb = (((S[:, None, :] + OFFS[None, :, :]) % 7) * POW7).sum(axis=2)  # (n,242)
    flat = allnb.ravel()
    sid = np.repeat(np.arange(n), 242)
    order = np.argsort(flat, kind="stable")
    flat_s = flat[order]
    sid_s = sid[order]
    starts = np.searchsorted(flat_s, np.arange(NVERT))
    ends = np.searchsorted(flat_s, np.arange(NVERT), side="right")
    cnt = (ends - starts).astype(np.int32)
    # for outside vertices with small cnt build groups
    outside = ~inS
    small_vs = np.nonzero(outside & (cnt <= small_limit))[0]
    groups = {}
    for v in small_vs:
        C = tuple(sorted(int(x) for x in sid_s[starts[v]:ends[v]]))
        groups.setdefault(C, []).append(int(v))
    return {"S": S, "inS": inS, "idxS": idxS, "cnt": cnt, "groups": groups,
            "outside_small_counts": np.bincount(cnt[outside], minlength=small_limit + 2)}


class PoolEngine:
    """Index groups by conflict-set C for fast pool lookup (general sizes)."""

    def __init__(self, groups):
        self.groups = groups
        self.by_size = {1: {}, 2: {}, 3: {}}
        for C, vs in groups.items():
            if len(C) in self.by_size:
                self.by_size[len(C)][C] = list(vs)
        self.singles = self.by_size[1]
        self.pairgroups = self.by_size[2]
        self.triples = self.by_size[3]

    def pool(self, R):
        R = tuple(sorted(R))
        out = []
        for t in range(1, len(R) + 1):
            for T in combinations(R, t):
                out.extend(self.groups.get(T, []))
        return out

    def candidates_r1(self):
        return [(C[0],) for C in self.singles]

    def candidates_r2_n(self, n):
        cand = set(C for C in self.pairgroups if max(C) < n)
        for C in self.singles:
            s = C[0]
            if s >= n:
                continue
            for t in range(n):
                if t != s:
                    cand.add((s, t) if s < t else (t, s))
        return cand

    def candidates_r3_n(self, n):
        cand = set(C for C in self.triples if max(C) < n)
        # pair key + arbitrary third seed
        for (t, u) in self.pairgroups:
            if t >= n or u >= n:
                continue
            for r in range(n):
                if r != t and r != u:
                    cand.add(tuple(sorted((t, u, r))))
        # triples of singleton keys
        sk = [C[0] for C in self.singles if C[0] < n]
        for a, b, c in combinations(sk, 3):
            cand.add((a, b, c))
        return cand

    def mis_for_pool(self, pool, cap=64):
        m = len(pool)
        if m == 0:
            return 0, []
        M = conflict_matrix_from_vertices(pool)
        adj = []
        for i in range(m):
            mask = 0
            for j in np.nonzero(M[i])[0]:
                mask |= 1 << int(j)
            adj.append(mask)
        return mis_enumerate(adj, m, cap=cap)
