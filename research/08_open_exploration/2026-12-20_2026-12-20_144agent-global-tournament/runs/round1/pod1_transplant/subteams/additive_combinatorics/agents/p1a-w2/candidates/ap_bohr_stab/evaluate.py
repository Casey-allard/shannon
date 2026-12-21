#!/usr/bin/env python3
"""Evaluator for P1A-W2-AP-BOHR-02 (species 2), a killed additive candidate.

C_AP(G) = {b>=0 : sum_{v in I} b_v <= 1 for every independent set I that is an
arithmetic progression in the Cayley labelling}.  On C5, C7, Cbar7 all maximal
independent sets are APs, so C_AP(G)=STAB(G)^o and phi(G)=1/c(G)=alpha(G).
The additive/progression relaxation therefore returns the independence number,
which is supermultiplicative and not a Vrana spectral point.
"""
from __future__ import annotations

import warnings

warnings.filterwarnings("ignore")

import json

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A


def comp(A):
    n = A.shape[0]
    return np.array([[0 if i == j else 1 - int(A[i, j]) for j in range(n)] for i in range(n)], dtype=int)


def strong(A, B):
    na, nb = A.shape[0], B.shape[0]
    C = np.zeros((na * nb, na * nb), dtype=int)
    for i in range(na):
        for j in range(nb):
            u = i * nb + j
            for k in range(na):
                for l in range(nb):
                    if i == k and j == l:
                        continue
                    if (i == k or A[i, k]) and (j == l or B[j, l]):
                        C[u, k * nb + l] = 1
    return C


def alpha(A):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        return n
    M = np.zeros((len(edges), n))
    for r, (i, j) in enumerate(edges):
        M[r, i] = 1
        M[r, j] = 1
    cons = LinearConstraint(M, -np.inf * np.ones(len(edges)), np.ones(len(edges)))
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1), constraints=cons)
    if not res.success:
        raise RuntimeError(res.message)
    return int(np.rint(res.x).sum())


def path_graph(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def pet_graph():
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=int)
    for a in range(10):
        for b in range(a + 1, 10):
            if len(set(verts[a]) & set(verts[b])) == 0:
                A[a, b] = A[b, a] = 1
    return A


def main() -> int:
    C5 = cycle(5)
    C7 = cycle(7)
    CB7 = comp(C7)
    values = {"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0}
    for key, A in {
        "P3": path_graph(3),
        "C4": cycle(4),
        "P6": path_graph(6),
        "C9": cycle(9),
        "Pet": pet_graph(),
        "C5": C5,
        "C7": C7,
        "Cbar7": CB7,
        "C5_sq": strong(C5, C5),
        "C7_sq": strong(C7, C7),
        "C7_x_Cbar7": strong(C7, CB7),
    }.items():
        values[key] = float(alpha(A))
    print(json.dumps({"species": "species2", "candidate_id": "P1A-W2-AP-BOHR-02", "values": values}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
