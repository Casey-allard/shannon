#!/usr/bin/env python3
"""Quotient Cayley graph tools for H = ker A (A: m x d parity check).

F = pi(B\\{0}) = T(A)\\{0},  T(A) = support of signed sums sum x_i a_i,
x_i in {-1,0,1}.  Quotient graph Cay(F7^m, F): independent S has
(S-S) cap F = empty.  Coset code size M = 7^{d-m} * alpha.
"""
from __future__ import annotations

import itertools
import json
import time
import numpy as np

P = 7


def support(cols, m):
    """Boolean array shape (7,)*m: indicator of ternary signed-sum support."""
    T = np.zeros((P,) * m, dtype=bool)
    T[(0,) * m] = True
    axes = tuple(range(m))
    for a in cols:
        a = tuple(int(x) % P for x in a)
        n = tuple((-x) % P for x in a)
        T = T | np.roll(T, a, axis=axes) | np.roll(T, n, axis=axes)
    return T


def flat_to_coord(idx, m):
    return tuple((idx // (P ** (m - 1 - k))) % P for k in range(m))


def build_adj(T, m):
    """Return list of Python-int bitmasks of neighbours for Cayley graph with connection T\\{0}."""
    n = P ** m
    flat = T.reshape(-1)
    Fidx = np.nonzero(flat)[0]
    Fidx = Fidx[Fidx != 0]
    # coord of each vertex
    coords = np.array([flat_to_coord(i, m) for i in range(n)], dtype=np.int8)
    shapes = (P,) * m
    adj = [0] * n
    for i in range(n):
        # neighbours j with coords[j]-coords[i] in Fidx
        # build via adding each f: j = (coords[i] + f) mod 7
        pass
    return None


def alpha_small(T, m):
    """Exact alpha for small m (n<=~400) via bitset branch and bound."""
    n = P ** m
    flat = T.reshape(-1)
    # coordinate arrays
    coords = np.zeros((n, m), dtype=np.int32)
    for i in range(n):
        t = i
        for k in range(m - 1, -1, -1):
            coords[i, k] = t % P
            t //= P
    Fcoords = [c for c in itertools.product(range(P), repeat=m)
               if flat[sum(c[k] * P ** (m - 1 - k) for k in range(m))] and any(c)]
    adjmask = [0] * n
    for i in range(n):
        base = coords[i]
        mask = 0
        for f in Fcoords:
            j = tuple((base[k] + f[k]) % P for k in range(m))
            jj = int(sum(int(j[k]) * P ** (m - 1 - k) for k in range(m)))
            mask |= (1 << jj)
        adjmask[i] = int(mask)
    # maximum independent set: recursive with greedy-coloring bound
    best = [0]
    bestset = [None]
    # simple branch: choose vertex in P with max degree inside P? use Tomita colour bound
    def colour_sort(Pmask):
        # greedy colouring of complement? We do MIS directly on graph adjmask.
        # Bound: greedy clique cover of P in the graph (partition P into cliques of G <=> independent in complement)
        # simpler: greedy colouring of induced graph G[P] gives upper bound on clique? For MIS need clique cover.
        # We'll use a simple bound: max independent <= |P| (weak) with vertex ordering.
        return None

    order = list(range(n))

    def expand(Pmask, size, chosen):
        if Pmask == 0:
            if size > best[0]:
                best[0] = size
                bestset[0] = list(chosen)
            return
        if size + Pmask.bit_count() <= best[0]:
            return
        # pick vertex with minimum degree inside Pmask (for MIS branch-include first)
        # iterate vertices of Pmask; choose one with max degree to exclude quickly? use first
        # find vertex in Pmask with max degree -> branch include it
        vbest = -1
        dbest = -1
        tmp = Pmask
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            tmp ^= lsb
            d = (adjmask[v] & Pmask).bit_count()
            if d > dbest:
                dbest = d
                vbest = v
        v = vbest
        # include v
        expand(Pmask & ~adjmask[v] & ~(1 << v), size + 1, chosen + [v])
        # exclude v
        expand(Pmask & ~(1 << v), size, chosen)

    expand((1 << n) - 1, 0, [])
    return best[0], bestset[0]


if __name__ == "__main__":
    A5 = [(2, 1), (1, 1), (2, 0), (1, 5), (3, 4)]
    T5 = support(A5, 2)
    print("T5 size", int(T5.sum()))
    res = {}
    for drop in range(5):
        sub = [A5[i] for i in range(5) if i != drop]
        T = support(sub, 2)
        t0 = time.time()
        a, s = alpha_small(T, 2)
        print("drop", drop, "T4 size", int(T.sum()), "alpha", a, "set", s, "t", round(time.time() - t0, 2))
