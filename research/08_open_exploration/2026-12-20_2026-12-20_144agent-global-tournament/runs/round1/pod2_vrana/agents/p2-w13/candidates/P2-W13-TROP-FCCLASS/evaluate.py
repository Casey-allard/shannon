#!/usr/bin/env python3
"""Self-contained Species-2 evaluator for P2-W13-TROP-FCCLASS (agent p2-w13)."""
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


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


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


def gate_graphs():
    C5 = cycle(5)
    C7 = cycle(7)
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


def num_components(A):
    n = A.shape[0]
    seen = [False] * n
    Adj = A | np.eye(n, dtype=bool)
    comps = 0
    for s in range(n):
        if not seen[s]:
            comps += 1
            stack = [s]
            seen[s] = True
            while stack:
                v = stack.pop()
                for w in np.where(Adj[v])[0]:
                    if not seen[w]:
                        seen[w] = True
                        stack.append(int(w))
    return comps

from scipy.optimize import milp, LinearConstraint, Bounds


def phi(A):
    n = A.shape[0]
    cliques = maximal_cliques(A)
    M = np.zeros((n, len(cliques)))
    for k, C in enumerate(cliques):
        for v in C:
            M[v, k] = 1.0
    res = milp(
        c=np.ones(len(cliques)),
        integrality=np.ones(len(cliques)),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M, lb=np.ones(n), ub=np.full(n, np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return float(round(res.fun))


def main():
    vals = {k: phi(A) for k, A in gate_graphs().items()}
    print(json.dumps({"species": "species2", "candidate_id": "P2-W13-TROP-FCCLASS", "values": vals}, sort_keys=True))


if __name__ == "__main__":
    main()
