#!/usr/bin/env python3
"""Shared small-graph utilities for Pod 2 (Species-2 Vrana dual-corner search).

Self-contained dependency set: numpy, scipy, cvxpy (CLARABEL).  Run with
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error ...
"""
from __future__ import annotations

import itertools
import math
from typing import Iterable, Sequence

import numpy as np


# ----------------------------------------------------------------------------
# Graph representation: symmetric boolean numpy adjacency matrix, no loops.
# ----------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=bool)


def clique_graph(m: int) -> np.ndarray:
    A = np.ones((m, m), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Adjacency of G boxtimes H: (i,j) ~ (i',j') iff i~i' or i=i' AND j~j' or j=j',
    with (i,j) != (i',j').  Equivalently i~i' or i=i', and j~j' or j=j', not both equal.
    """
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.zeros((n + m, n + m), dtype=bool)
    M[:n, :n] = A
    M[n:, n:] = B
    return M


def join(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.ones((n + m, n + m), dtype=bool)
    np.fill_diagonal(M, False)
    M[:n, :n] = A
    M[n:, n:] = B
    return M


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen() -> np.ndarray:
    """Petersen graph: outer 5-cycle a_i, inner star b_i, spokes a_i~b_i."""
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def edge_list(A: np.ndarray) -> list[tuple[int, int]]:
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]


def gate_graphs() -> dict[str, np.ndarray]:
    """The nine Species-2 gate graphs, keyed exactly as verify_candidate.py."""
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    C5sq = strong_product(C5, C5)
    C7sq = strong_product(C7, C7)
    C7xCb7 = strong_product(C7, C7b)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": C5sq,
        "C7_sq": C7sq,
        "C7_x_Cbar7": C7xCb7,
    }


# ----------------------------------------------------------------------------
# Exact / brute-force invariants
# ----------------------------------------------------------------------------
def alpha_exact(A: np.ndarray) -> int:
    """Maximum independent set by branch-and-bound on a bitmask (n <= ~64)."""
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = 0

    def rec(cand: int, size: int) -> None:
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        # branch on the vertex with fewest candidates in its non-neighbourhood
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            # include v; remove its neighbours
            rec(cand & ~nbr[v] & ~b, size + 1)
            # exclude v
            cand &= ~b
            c &= ~b
            if size + cand.bit_count() <= best:
                return

    rec((1 << n) - 1, 0)
    return best


def omega_exact(A: np.ndarray) -> int:
    return alpha_exact(complement(A))


def maximal_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    """Bron-Kerbosch with pivoting on bitmasks."""
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out: list[tuple[int, ...]] = []

    def bk(R: int, P: int, X: int) -> None:
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        # pivot from P|X maximizing |P & N(u)|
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


def fractional_clique_cover(A: np.ndarray) -> float:
    """chi_bar_f(G): min sum w_C over cliques C covering every vertex >= 1."""
    n = A.shape[0]
    cliques = maximal_cliques(A)
    # keep only maximal cliques (single vertices are maximal only for empty graphs)
    cliques = [c for c in cliques if c]
    M = np.zeros((n, len(cliques)))
    for k, C in enumerate(cliques):
        for v in C:
            M[v, k] = 1.0
    from scipy.optimize import linprog

    res = linprog(np.ones(len(cliques)), A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"clique cover LP failed: {res.message}")
    return float(res.fun)


def fractional_chromatic(A: np.ndarray) -> float:
    """chi_f(G): min sum w_I over independent sets I covering every vertex >= 1."""
    return fractional_clique_cover(complement(A))


# ----------------------------------------------------------------------------
# Lovasz theta via CLARABEL (primal: max <J,X>, Tr X=1, X_ij=0 on edges, X>=0)
# ----------------------------------------------------------------------------
def theta_sdp(A: np.ndarray) -> float:
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = edge_list(A)
    if edges:
        rows = np.array([i for i, _ in edges])
        cols = np.array([j for _, j in edges])
        cons.append(X[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"theta SDP status {prob.status}")
    return float(prob.value)


def theta_eigen(A: np.ndarray) -> float:
    """Lovasz theta for vertex-transitive graphs via the adjacency eigenvalue formula,
    valid when A has constant row sum and exactly two distinct restricted eigenvalues.
    For general graphs this is the Hoffman-type ratio bound only."""
    ev = np.linalg.eigvalsh(A.astype(float))
    lam_min = float(ev[0])
    lam_max = float(ev[-1])
    n = A.shape[0]
    return float(n * (-lam_min) / (lam_max - lam_min))


# ----------------------------------------------------------------------------
# Misc helpers
# ----------------------------------------------------------------------------
def spectral_radius(A: np.ndarray) -> float:
    ev = np.linalg.eigvalsh(A.astype(float))
    return float(ev[-1])


def eigenvalues(A: np.ndarray) -> np.ndarray:
    return np.linalg.eigvalsh(A.astype(float))


def info(A: np.ndarray) -> dict:
    n = A.shape[0]
    deg = A.sum(axis=1)
    return {
        "n": int(n),
        "edges": int(A.sum() // 2),
        "regular": bool(np.all(deg == deg[0])) if n else True,
        "degree": int(deg[0]) if n else 0,
        "alpha": alpha_exact(A) if n <= 30 else None,
        "omega": omega_exact(A) if n <= 30 else None,
    }


if __name__ == "__main__":
    G = gate_graphs()
    for k, A in G.items():
        print(k, A.shape[0], int(A.sum() // 2), "alpha=", alpha_exact(A) if A.shape[0] <= 25 else "?")
    print("theta C5", theta_sdp(G["C5"]), "theta C7", theta_sdp(G["C7"]), "theta Cbar7", theta_sdp(G["Cbar7"]))
    print("chi_bar_f C5", fractional_clique_cover(G["C5"]), "C7", fractional_clique_cover(G["C7"]), "Cbar7", fractional_clique_cover(G["Cbar7"]))
