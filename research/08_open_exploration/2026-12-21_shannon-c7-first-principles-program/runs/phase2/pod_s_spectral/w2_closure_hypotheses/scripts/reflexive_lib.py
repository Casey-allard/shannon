#!/usr/bin/env python3
"""Utilities for reflexive homomorphism densities t(F,G^refl).

M_G = I + A_G.  t(F,G^refl) = hom(F, G^refl) / |V(G)|^{|V(F)|}.
Since M_{G boxtimes H} = M_G tensor M_H, t is exactly multiplicative under boxtimes.

Hom counts for arbitrary small loopless F (<=5 vertices, excluding K5 which is handled
by clique counts) are computed by exact variable elimination on dense numpy factors.
"""
from __future__ import annotations

import itertools
import math
import time

import numpy as np


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------
def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def path(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def complete(n):
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int)


def edgeless(n):
    return np.zeros((n, n), dtype=int)


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = (np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int)) > 0).astype(int)
    return M - np.eye(n * m, dtype=int)


def complete_bipartite(a, b):
    A = np.zeros((a + b, a + b), dtype=int)
    A[:a, a:] = 1
    A[a:, :a] = 1
    return A


def petersen():
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def g27():
    """Verified SRG(27,10,1,5) = complement of Schlafli from the 27 lines."""
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def inter(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tv in ("a", "b") and tu == "c":
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    n = 27
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if inter(verts[i], verts[j]):
                A[i, j] = A[j, i] = 1
    # verify SRG(27,10,1,5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A @ A
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    nonadj = (A == 0) & (~np.eye(n, dtype=bool))
    assert np.all(A2[nonadj] == 5)
    return A


def canon(A):
    n = A.shape[0]
    best = None
    for p in itertools.permutations(range(n)):
        B = A[np.ix_(p, p)]
        key = tuple(B[np.triu_indices(n, 1)].tolist())
        if best is None or key < best:
            best = key
    return best


def connected_up_to5():
    """All connected unlabeled loopless graphs on 1..5 vertices."""
    reps = {}
    for n in range(1, 6):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for mask in range(1 << len(pairs)):
            A = np.zeros((n, n), dtype=int)
            for k, (i, j) in enumerate(pairs):
                if mask >> k & 1:
                    A[i, j] = A[j, i] = 1
            # connectivity
            seen = {0}
            stack = [0]
            while stack:
                u = stack.pop()
                for v in range(n):
                    if A[u, v] and v not in seen:
                        seen.add(v)
                        stack.append(v)
            if len(seen) != n:
                continue
            key = canon(A)
            if key not in reps:
                reps[key] = A.copy()
    return list(reps.values())


def named_graphs():
    out = {}
    # connected graphs <=5 vertices
    for idx, A in enumerate(connected_up_to5()):
        out[f"conn5_{idx}_n{A.shape[0]}_m{int(A.sum()//2)}"] = A
    # named larger
    for n in [3, 4, 5, 6, 7, 8]:
        out[f"P{n}"] = path(n)
    for n in [4, 5, 6, 7, 8, 9, 10]:
        out[f"C{n}"] = cycle(n)
    out["Petersen"] = petersen()
    out["G27"] = g27()
    out["C5^2"] = strong(cycle(5), cycle(5))
    out["C7^2"] = strong(cycle(7), cycle(7))
    out["C5xC7"] = strong(cycle(5), cycle(7))
    for m in [2, 3, 4, 5]:
        out[f"K2,{m}"] = complete_bipartite(2, m)
    out["K3,3"] = complete_bipartite(3, 3)
    out["K4,4"] = complete_bipartite(4, 4)
    return out


# ---------------------------------------------------------------------------
# exact alpha
# ---------------------------------------------------------------------------
def alpha_exact(A, limit=60):
    n = A.shape[0]
    assert n <= limit
    adj = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                adj[i] |= 1 << j
    best = [0]

    def rec(P, cur):
        if P == 0:
            best[0] = max(best[0], cur)
            return
        if cur + P.bit_count() <= best[0]:
            return
        # simple coloring bound
        # choose vertex with max degree inside P
        q = P
        v = -1
        bestd = -1
        while q:
            lsb = q & -q
            i = lsb.bit_length() - 1
            q ^= lsb
            d = (adj[i] & P).bit_count()
            if d > bestd:
                bestd = d
                v = i
        rec(P & ~(1 << v) & ~adj[v], cur + 1)
        rec(P & ~(1 << v), cur)

    rec((1 << n) - 1, 0)
    return best[0]


# ---------------------------------------------------------------------------
# homomorphism counts into reflexive graph M = I + A
# ---------------------------------------------------------------------------
def _elim_order(A):
    k = A.shape[0]
    if k <= 6:
        best = None
        best_key = None
        for perm in itertools.permutations(range(k)):
            rem = set(range(k))
            maxw = 0
            cost = 0
            for v in perm:
                nb = [u for u in rem if u != v and A[v, u]]
                w = len(nb)
                maxw = max(maxw, w)
                cost += w
                rem.remove(v)
            key = (maxw, cost)
            if best_key is None or key < best_key:
                best_key = key
                best = perm
        return list(best)
    # greedy min-degree elimination order
    rem = set(range(k))
    order = []
    while rem:
        v = min(rem, key=lambda u: sum(1 for w in rem if w != u and A[u, w]))
        order.append(v)
        rem.remove(v)
    return order


def hom_reflexive(F, M):
    """Exact hom(F, M) where M is the symmetric 0/1 matrix of a reflexive graph.

    F is a loopless graph adjacency matrix.  Uses variable elimination.  For F=K5
    the caller should use hom_K5_reflexive instead (public wrapper handles it).
    """
    k = F.shape[0]
    n = M.shape[0]
    if k == 0:
        return 1.0
    edges = [(i, j) for i in range(k) for j in range(i + 1, k) if F[i, j]]
    if not edges:
        return float(n ** k)
    # special K5
    if k == 5 and all(F[i, j] == 1 for i in range(5) for j in range(i + 1, 5)):
        return hom_K5_reflexive(M)
    order = _elim_order(F)
    factors = [(tuple(e), M.astype(float)) for e in edges]
    for v in order:
        involved = [f for f in factors if v in f[0]]
        if not involved:
            continue
        U = sorted(set().union(*[set(s) for s, _ in involved]))
        arr = np.ones([n] * len(U), dtype=float)
        for scope, fac in involved:
            # align fac axes to U
            fac2 = np.transpose(fac, [scope.index(x) for x in U if x in scope])
            shape = [n if x in scope else 1 for x in U]
            arr = arr * fac2.reshape(shape)
        # sum over v
        ax = U.index(v)
        arr = arr.sum(axis=ax)
        newscope = tuple(x for x in U if x != v)
        factors = [f for f in factors if v not in f[0]]
        if len(newscope) == 0:
            factors.append(((), np.array(arr)))
        else:
            factors.append((newscope, arr))
    val = 1.0
    for scope, arr in factors:
        val *= float(arr) if len(scope) == 0 else float(arr.sum())
    return val


def clique_counts(A, kmax=5):
    """counts c_s = number of s-cliques of simple loopless graph A, s=1..kmax."""
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                adj[i] |= 1 << j
    counts = [0] * (kmax + 1)
    counts[1] = n

    def extend(cands, size, start_exclusive_mask=0):
        # cands: bitmask of vertices that can extend current clique; all > last
        while cands:
            lsb = cands & -cands
            v = lsb.bit_length() - 1
            cands ^= lsb
            counts[size] += 1
            if size < kmax:
                nxt = cands & adj[v]
                extend(nxt, size + 1)

    # enumerate by smallest vertex to avoid overcount: process each v as minimum
    for v in range(n):
        higher = ((1 << n) - 1) & ~((1 << (v + 1)) - 1)
        cand = higher & adj[v]
        counts[1] = counts[1]  # already n
        # start clique with v; count extensions of size>=2
        def rec(cands, size):
            while cands:
                lsb = cands & -cands
                u = lsb.bit_length() - 1
                cands ^= lsb
                counts[size + 1] += 1
                if size + 1 < kmax:
                    rec(cands & adj[u], size + 1)

        rec(cand, 1)
    return counts


def hom_K5_reflexive(M):
    """Hom(K5, G^refl) = sum_s c_s * onto(5,s), c_s = s-cliques of G."""
    A = (np.asarray(M) - np.eye(M.shape[0])).astype(int)
    c = clique_counts(A, 5)
    onto = {1: 1, 2: 30, 3: 150, 4: 240, 5: 120}
    return float(sum(c[s] * onto[s] for s in range(1, 6)))


def reflexive_density(F, G):
    M = np.eye(G.shape[0], dtype=int) + G
    k = F.shape[0]
    return hom_reflexive(F, M) / (G.shape[0] ** k)


if __name__ == "__main__":
    # quick self-test: variable elimination vs brute force on small graphs
    import random

    rng = random.Random(0)
    for trial in range(5):
        n = 6
        M = np.eye(n, dtype=int)
        for i in range(n):
            for j in range(i + 1, n):
                if rng.random() < 0.5:
                    M[i, j] = M[j, i] = 1
        G = M - np.eye(n, dtype=int)
        for F in connected_up_to5():
            if F.shape[0] > 4:
                continue
            # brute force maps
            k = F.shape[0]
            edges = [(i, j) for i in range(k) for j in range(i + 1, k) if F[i, j]]
            cnt = 0
            for mp in itertools.product(range(n), repeat=k):
                if all(M[mp[i], mp[j]] for i, j in edges):
                    cnt += 1
            ve = int(round(hom_reflexive(F, M)))
            assert ve == cnt, (trial, F, ve, cnt)
    print("reflexive_lib self-test OK")
