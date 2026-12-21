#!/usr/bin/env python3
"""Self-contained Species-2 evaluator (p2-w08). Deterministic, no randomness."""
from __future__ import annotations

import json
import math

import numpy as np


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


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def gate_graphs():
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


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
    return [c for c in out if c]


def alpha_exact(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            rec(cand & ~nbr[v] & ~b, size + 1)
            cand &= ~b
            c &= ~b
            if size + cand.bit_count() <= best:
                return

    rec((1 << n) - 1, 0)
    return best


def clique_incidence(A):
    cls = maximal_cliques(A)
    n = A.shape[0]
    R = np.zeros((n, len(cls)))
    for j, c in enumerate(cls):
        for v in c:
            R[v, j] = 1.0
    return cls, R


CID = "P2-W08-TSALLIS-PCC-108"

def compute_values(G):
    """phi_p(G)=min sum_C w_C^p over fractional clique covers, p=1.08.

    Vertex/edge-transitive gate graphs: uniform optimal cover gives K/r^p.
    P3: endpoint constraints force w=(1,1), value 2.
    P6: endpoint constraints force w1=w5=1; the inner convex minimisation
        2x^p+(1-x)^p is minimised at x*=1/(1+2^{1/(p-1)}), value
        2 + 2 x*^p + (1-x*)^p.
    """
    p = 1.08
    out = {}
    for k, A in G.items():
        if k == "P3":
            out[k] = 2.0
        elif k == "P6":
            x = 1.0 / (1.0 + 2.0 ** (1.0 / (p - 1.0)))
            out[k] = float(2.0 + 2.0 * x ** p + (1.0 - x) ** p)
        else:
            cls, R = clique_incidence(A)
            r = R.sum(axis=1)
            assert np.allclose(r, r[0])
            out[k] = float(len(cls) * (1.0 / float(r[0])) ** p)
    return out


def main():
    values = compute_values(gate_graphs())
    print(json.dumps({"species": "species2", "candidate_id": CID, "values": values}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
