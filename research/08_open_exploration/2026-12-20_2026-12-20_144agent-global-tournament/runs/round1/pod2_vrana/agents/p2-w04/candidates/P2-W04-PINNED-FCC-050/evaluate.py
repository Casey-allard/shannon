#!/usr/bin/env python3
"""P2-W04-PINNED-FCC-050 evaluator (self-contained, gate v5 / 14 keys, KILL).

Root-pinned weighted fractional clique cover:
    w_0 = lambda = 1/2,  w_v = 1 (v != 0),
    phi(G) = chi_bar_f(G, w) = min sum_C y_C  s.t. sum_{C ni v} y_C >= w_v.
Killed by Gate 1: phi(Kbar_2) = 1.5 < 2 (and phi(P3)=1.5 < 2).
"""
from __future__ import annotations

import os

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import json
import sys

sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import linprog

LAMBDA = 0.5
KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")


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


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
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
    return out


def fcc_weighted(A, w):
    n = A.shape[0]
    cliques = [c for c in maximal_cliques(A) if c]
    M = np.zeros((n, len(cliques)))
    for j, C in enumerate(cliques):
        for v in C:
            M[v, j] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-M, b_ub=-np.asarray(w, dtype=float),
                  bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(res.fun)


def compute_values():
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    graphs = {
        "Kbar_2": empty_graph(2), "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4), "P3": path(3), "C4": cycle(4),
        "P6": path(6), "C9": cycle(9), "Pet": petersen(),
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }
    values = {}
    for k in KEYS:
        A = graphs[k]
        n = A.shape[0]
        w = np.ones(n)
        w[0] = LAMBDA
        values[k] = fcc_weighted(A, w)
    return values


def main():
    print(json.dumps({
        "species": "species2",
        "candidate_id": "P2-W04-PINNED-FCC-050",
        "values": compute_values(),
        "note": "kill: phi(Kbar_2)=1.5<2 and phi(P3)=1.5<2; submultiplicativity also fails",
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
