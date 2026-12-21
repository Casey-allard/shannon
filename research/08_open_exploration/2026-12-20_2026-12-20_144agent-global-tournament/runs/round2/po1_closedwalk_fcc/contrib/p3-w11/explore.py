#!/usr/bin/env python3
"""Exploration for p3-w11 PO-1 Vrana axiom / symmetry audit of P2-W04-CLOSEDWALK-FCC."""
from __future__ import annotations

import itertools
import json
import math
import os

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
import numpy as np
from scipy.optimize import linprog

EXP = 2.23


def matpow_int(A, k):
    n = len(A)
    R = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    B = [row[:] for row in A]
    while k:
        if k & 1:
            R = [[sum(R[i][t] * B[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        B = [[sum(B[i][t] * B[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        k >>= 1
    return R


def walk_counts(A):
    n = len(A)
    N = [[(1 if i == j else 0) + int(A[i][j]) for j in range(n)] for i in range(n)]
    c4 = [matpow_int(N, 4)[i][i] for i in range(n)]
    c5 = [matpow_int(N, 5)[i][i] for i in range(n)]
    return c4, c5


def weights(A):
    c4, c5 = walk_counts(A)
    w = [float(c4[i]) ** 3 / float(c5[i]) ** EXP for i in range(len(A))]
    return w, c4, c5


def cycle(n):
    return [[1 if (i - j) % n in (1, n - 1) else 0 for j in range(n)] for i in range(n)]


def path(n):
    return [[1 if abs(i - j) == 1 else 0 for j in range(n)] for i in range(n)]


def complete(n):
    return [[1 if i != j else 0 for j in range(n)] for i in range(n)]


def empty(n):
    return [[0] * n for _ in range(n)]


def complement(A):
    n = len(A)
    return [[0 if i == j or A[i][j] else 1 for j in range(n)] for i in range(n)]


def strong_product(A, B):
    n, m = len(A), len(B)
    C = [[0] * (n * m) for _ in range(n * m)]
    for i in range(n):
        for j in range(m):
            for k in range(n):
                for l in range(m):
                    if (i, j) != (k, l) and (A[i][k] or i == k) and (B[j][l] or j == l):
                        if A[i][k] or B[j][l]:
                            C[i * m + j][k * m + l] = 1
    return C


def disjoint_union(A, B):
    n, m = len(A), len(B)
    C = [[0] * (n + m) for _ in range(n + m)]
    for i in range(n):
        for j in range(n):
            C[i][j] = A[i][j]
    for i in range(m):
        for j in range(m):
            C[n + i][n + j] = B[i][j]
    return C


def maximal_cliques(A):
    n = len(A)
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i][j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def mis(A):
    return maximal_cliques(complement(A))


def qstab_value(q, A):
    """h_{QSTAB(G)}(q) = max q.x over x>=0, clique sums <=1."""
    n = len(A)
    cliques = [c for c in maximal_cliques(A) if c]
    A_ub = []
    b_ub = []
    for C in cliques:
        row = [0.0] * n
        for v in C:
            row[v] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
    res = linprog([-float(x) for x in q], A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * n, method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(-res.fun)


def stab_value(b, A):
    n = len(A)
    return max(sum(b[v] for v in I) for I in mis(A))


def corner_lp(A, w):
    n = len(A)
    cliques = [c for c in maximal_cliques(A) if c]
    inds = [c for c in mis(A) if c]
    m = len(cliques)
    # variables b_0..b_{n-1}, lam_0..lam_{m-1}
    Nv = n + m
    A_ub = []
    b_ub = []
    # sum lam <= 1
    row = [0.0] * Nv
    for j in range(m):
        row[n + j] = 1.0
    A_ub.append(row)
    b_ub.append(1.0)
    # b_v - w_v sum_{C ni v} lam_C <= 0
    for v in range(n):
        row = [0.0] * Nv
        row[v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[n + j] = -float(w[v])
        A_ub.append(row)
        b_ub.append(0.0)
    # STAB constraints
    for I in inds:
        row = [0.0] * Nv
        for v in I:
            row[v] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
    return {
        "n": n, "m": m, "cliques": cliques, "mis": inds,
        "A_ub": np.array(A_ub), "b_ub": np.array(b_ub),
        "Nv": Nv, "w": [float(x) for x in w],
    }


def membership(b, A, w):
    """Check b in C(A) numerically: STAB + LP for lambda."""
    n = len(A)
    if any(x < -1e-12 for x in b):
        return False, {"nonneg": min(b)}
    s = stab_value(b, A)
    cliques = [c for c in maximal_cliques(A) if c]
    m = len(cliques)
    A_ub = []
    b_ub = []
    row = [1.0] * m
    A_ub.append(row)
    b_ub.append(1.0)
    for v in range(n):
        row = [0.0] * m
        for j, C in enumerate(cliques):
            if v in C:
                row[j] = -1.0
        A_ub.append(row)
        b_ub.append(-float(b[v]) / float(w[v]))
    res = linprog([0.0] * m, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * m, method="highs")
    return bool(res.success and s <= 1 + 1e-9), {"stab": s, "feasible": bool(res.success)}


def opt_linear_C(A, w, c):
    """Maximize c.b over C(A); returns (value, b)."""
    lp = corner_lp(A, w)
    n, m = lp["n"], lp["m"]
    res = linprog([-float(x) for x in c] + [0.0] * m, A_ub=lp["A_ub"], b_ub=lp["b_ub"],
                  bounds=[(0, None)] * (n + m), method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(-res.fun), np.asarray(res.x[:n])


def phi(A, w):
    n = len(A)
    lp = corner_lp(A, w)
    m = lp["m"]
    Nv = lp["Nv"] + 1  # add t at end
    A_ub = np.hstack([lp["A_ub"], np.zeros((lp["A_ub"].shape[0], 1))])
    b_ub = lp["b_ub"]
    # -b_v + t <= 0
    rows = []
    for v in range(n):
        row = np.zeros(Nv)
        row[v] = -1.0
        row[-1] = 1.0
        rows.append(row)
    A_ub = np.vstack([A_ub, np.array(rows)])
    b_ub = np.concatenate([b_ub, np.zeros(n)])
    c = np.zeros(Nv)
    c[-1] = -1.0
    bounds = [(0, None)] * (lp["Nv"]) + [(None, None)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(1.0 / res.x[-1]), res.x[:n]


if __name__ == "__main__":
    Gs = {
        "K1": complete(1), "K2": complete(2), "K3": complete(3), "K4": complete(4),
        "E2": empty(2), "E3": empty(3),
        "P3": path(3), "P4": path(4), "C4": cycle(4), "C5": cycle(5), "C6": cycle(6),
        "C7": cycle(7), "Cbar7": complement(cycle(7)),
    }
    for name, A in Gs.items():
        w, c4, c5 = weights(A)
        val, b = phi(A, w)
        print(f"{name}: n={len(A)} c4={c4} c5={c5} w={['%.9f' % x for x in w]} phi={val:.10f} b={['%.6f' % x for x in b]}")
