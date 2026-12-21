#!/usr/bin/env python3
"""Probe 1: reproduce P2-W04 weights/corners on small graphs; basic closure tests."""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

A4, A5 = 3, Fraction(-223, 100)


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def complete_graph(m):
    A = ~np.eye(m, dtype=bool)
    return A


def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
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
    out.sort(key=lambda c: (len(c), c))
    return out


def closed_walk_integers(A):
    n = A.shape[0]
    N = A.astype(object) + np.eye(n, dtype=object)
    N4 = np.linalg.matrix_power(N, 4)
    N5 = np.linalg.matrix_power(N, 5)
    c4 = [int(N4[i, i]) for i in range(n)]
    c5 = [int(N5[i, i]) for i in range(n)]
    return c4, c5


def weights(A):
    c4, c5 = closed_walk_integers(A)
    return [float(Fraction(c4[i]) ** 3) / (float(c5[i]) ** 2.23) for i in range(A.shape[0])], c4, c5


def r_corner(A, w):
    """max uniform radius r with r*1 in C(G); returns (r, y)."""
    n = A.shape[0]
    cliques = [c for c in maximal_cliques(A) if c]
    mis = [c for c in maximal_cliques(complement(A)) if c]
    m = len(cliques)
    # variables y (m), r ; constraints:
    #   sum_C y_C <= 1
    #   r <= b_v = w_v sum_{C ni v} y_C   for all v   (i.e. -w_v cov_v + r <= 0)
    #   sum_{v in I} b_v <= 1                            (sum_{v in I} w_v cov_v <= 1)
    c = np.zeros(m + 1)
    c[-1] = -1.0
    A_ub = []
    b_ub = []
    row = np.zeros(m + 1)
    row[:m] = 1.0
    A_ub.append(row)
    b_ub.append(1.0)
    for v in range(n):
        row = np.zeros(m + 1)
        for j, C in enumerate(cliques):
            if v in C:
                row[j] = -w[v]
        row[m] = 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    for I in mis:
        row = np.zeros(m + 1)
        for j, C in enumerate(cliques):
            s = sum(w[v] for v in I if v in C)
            row[j] = s
        A_ub.append(row)
        b_ub.append(1.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * m + [(None, None)], method="highs")
    assert res.success, res.message
    return float(res.x[-1]), res.x[:m]


def alpha_exact(A):
    """Exact alpha via ILP (scipy milp) on <=49 vertices."""
    n = A.shape[0]
    c = -np.ones(n)
    cons = []
    lb, ub = [], []
    rows, cols = np.where(np.triu(A, 1))
    from scipy.sparse import lil_matrix
    M = lil_matrix((len(rows), n))
    for k, (i, j) in enumerate(zip(rows, cols)):
        M[k, i] = 1
        M[k, j] = 1
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(), -np.inf, np.ones(len(rows))))
    assert res.success, res.message
    return int(round(-res.fun))


def main():
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    graphs = {
        "K2": complete_graph(2), "K3": complete_graph(3), "P4": path(4), "P6": path(6),
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "K2_sq": strong_product(complete_graph(2), complete_graph(2)),
        "P4_sq": strong_product(path(4), path(4)),
        "P6_sq": strong_product(path(6), path(6)),
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
        "Cbar7_sq": strong_product(C7b, C7b),
    }
    print("name n edges alpha r_corner w")
    for name, A in graphs.items():
        n = A.shape[0]
        w, c4, c5 = weights(A)
        wu = np.array(w)
        if np.allclose(wu, wu[0]):
            r, y = r_corner(A, w)
            print(f"{name:12s} n={n:2d} e={int(A.sum()//2):3d} alpha={alpha_exact(A):2d} r={r:.12f} w={wu[0]:.12f} r*alpha={r*alpha_exact(A):.9f}")
        else:
            print(f"{name:12s} n={n:2d} e={int(A.sum()//2):3d} alpha={alpha_exact(A):2d} nonuniform w min={wu.min():.6f} max={wu.max():.6f}")


if __name__ == "__main__":
    main()
