#!/usr/bin/env python3
"""Monomer-dimer / matching-polynomial partition functions on the 14 v6 gate graphs.

M_G(z) = sum_{matchings M of G} z^{|M|}.
- small graphs (<=10 vertices): exact recursion on vertex subsets
- C_n boxtimes H: exact transfer matrix over subsets of V(H) (blocked vertices at the cut)
"""
from __future__ import annotations

import itertools
import math
from functools import lru_cache
import numpy as np

KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")


def graph_adj(name):
    if name.startswith("Kbar_"):
        m = int(name.split("_")[1])
        return np.zeros((m, m), dtype=int)
    cyc = lambda n: np.array([[1 if (i - j) % n in (1, n - 1) else 0 for j in range(n)] for i in range(n)], dtype=int)
    path = lambda n: np.array([[1 if abs(i - j) == 1 else 0 for j in range(n)] for i in range(n)], dtype=int)
    if name == "P3":
        return path(3)
    if name == "P6":
        return path(6)
    if name == "C4":
        return cyc(4)
    if name == "C5":
        return cyc(5)
    if name == "C7":
        return cyc(7)
    if name == "C9":
        return cyc(9)
    if name == "Cbar7":
        return 1 - np.eye(7, dtype=int) - cyc(7)
    if name == "Pet":
        A = np.zeros((10, 10), dtype=int)
        for i in range(5):
            A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1
            A[i, i + 5] = A[i + 5, i] = 1
            a, b = 5 + i, 5 + ((i + 2) % 5)
            A[a, b] = A[b, a] = 1
        return A
    raise ValueError(name)


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int)) - np.eye(n * m, dtype=int)


def build_adj(name):
    if name == "C5_sq":
        return strong(graph_adj("C5"), graph_adj("C5"))
    if name == "C7_sq":
        return strong(graph_adj("C7"), graph_adj("C7"))
    if name == "C7_x_Cbar7":
        return strong(graph_adj("C7"), graph_adj("Cbar7"))
    return graph_adj(name)


# ------------------------- direct recursion on small graphs -------------------------
def md_direct(Adj, z):
    n = Adj.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if Adj[i, j]:
                nbr[i] |= 1 << j
    memo = {}

    def rec(mask):
        if mask == 0:
            return 1.0
        if mask in memo:
            return memo[mask]
        v = (mask & -mask).bit_length() - 1
        rest = mask & ~(1 << v)
        val = rec(rest)  # v unmatched
        cand = nbr[v] & rest
        while cand:
            u = (cand & -cand).bit_length() - 1
            cand &= cand - 1
            val += z * rec(rest & ~(1 << u))
        memo[mask] = val
        return val

    return rec((1 << n) - 1)


# ------------------------- transfer matrix for C_n boxtimes H -------------------------
def all_matchings(Hadj):
    """All matchings of H as list of (vertex_mask, size)."""
    n = Hadj.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if Hadj[i, j]:
                nbr[i] |= 1 << j
    out = []

    def rec(avail, mask, k):
        out.append((mask, k))
        while avail:
            v = (avail & -avail).bit_length() - 1
            avail &= ~(1 << v)
            cand = nbr[v] & avail
            while cand:
                u = (cand & -cand).bit_length() - 1
                cand &= cand - 1
                rec(avail & ~(1 << u), mask | (1 << v) | (1 << u), k + 1)

    rec((1 << n) - 1, 0, 0)
    return out


def cover_counts(Hadj, U_mask, T_mask, n):
    """# matchings of the bipartite relation R (y=y' or y~_H y') that cover exactly T from sources in U."""
    # DP over targets in T: dp[used_subset_of_U]
    targets = [t for t in range(n) if T_mask >> t & 1]
    if len(targets) > bin(U_mask).count("1"):
        return 0
    # allowed sources for each target t: U & ({t} | nbr_H(t))
    allowed = []
    for t in targets:
        mask = 1 << t
        for u in range(n):
            if Hadj[u, t]:
                mask |= 1 << u
        allowed.append(mask & U_mask)
    if any(a == 0 for a in allowed):
        return 0
    # DP dict usedmask -> count over U bits compressed? just use full bitmask keys
    dp = {0: 1}
    for a in allowed:
        ndp = {}
        for used, cnt in dp.items():
            cand = a & ~used
            while cand:
                b = cand & -cand
                cand &= cand - 1
                nu = used | b
                ndp[nu] = ndp.get(nu, 0) + cnt
        dp = ndp
    return sum(dp.values())


_CC_CACHE = {}
_MATCH_CACHE = {}


def _precompute(Hadj, key):
    if key in _CC_CACHE:
        return _CC_CACHE[key]
    nH = Hadj.shape[0]
    matchings = all_matchings(Hadj)
    cc = [[0] * (1 << nH) for _ in range(1 << nH)]
    for U in range(1 << nH):
        pu = bin(U).count("1")
        for T in range(1 << nH):
            k = bin(T).count("1")
            if k == 0:
                cc[U][T] = 1
            elif k <= pu:
                cc[U][T] = cover_counts(Hadj, U, T, nH)
    _CC_CACHE[key] = (matchings, cc)
    _MATCH_CACHE[key] = matchings
    return matchings, cc


def md_transfer(CycleN, Hadj, z, key=None):
    """M_{C_n boxtimes H}(z) via trace(M^n); cover counts cached under key."""
    if key is None:
        key = (CycleN, Hadj.tobytes())
    nH = Hadj.shape[0]
    full = (1 << nH) - 1
    matchings, cc = _precompute(Hadj, key)
    zpow = [z ** k for k in range(nH + 1)]
    # w[U][T] = z^{|T|} cc[U][T]
    w = [[zpow[bin(T).count("1")] * cc[U][T] for T in range(1 << nH)] for U in range(1 << nH)]
    M = np.zeros((1 << nH, 1 << nH), dtype=float)
    for B in range(1 << nH):
        U = full ^ B
        row = np.zeros(1 << nH, dtype=float)
        for (mask, k) in matchings:
            if mask & B:
                continue
            Urem = U & ~mask
            row += (z ** k) * np.array(w[Urem], dtype=float)
        M[B] = row
    P = np.linalg.matrix_power(M, CycleN)
    return float(np.trace(P))


def md_product(name, z):
    if name == "C5_sq":
        return md_transfer(5, graph_adj("C5"), z, key="C5")
    if name == "C7_sq":
        return md_transfer(7, graph_adj("C7"), z, key="C7")
    if name == "C7_x_Cbar7":
        return md_transfer(7, graph_adj("Cbar7"), z, key="Cbar7")
    raise ValueError(name)


if __name__ == "__main__":
    # validation: C3 x C3 transfer vs direct
    H3 = graph_adj("C5")  # placeholder
    # build C3 adjacency
    C3 = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=int)
    for z in (0.3, -0.7, 1.0):
        tr = md_transfer(3, C3, z)
        G = strong(C3, C3)
        dr = md_direct(G, z)
        print("validate C3xC3 z=%.2f transfer=%.10f direct=%.10f diff=%.2e" % (z, tr, dr, abs(tr - dr)))
    # C4xC4
    C4 = graph_adj("C4")
    for z in (0.3, -0.7):
        tr = md_transfer(4, C4, z)
        G = strong(C4, C4)
        dr = md_direct(G, z)
        print("validate C4xC4 z=%.2f transfer=%.10f direct=%.10f diff=%.2e" % (z, tr, dr, abs(tr - dr)))
    # sample gate graph values at a few z
    for z in (0.1, -0.1, 0.5, -0.5):
        print("z=", z)
        for k in KEYS:
            if k in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
                val = md_product(k, z)
            else:
                val = md_direct(build_adj(k), z)
            print("   %-12s %.10f" % (k, val))
