#!/usr/bin/env python3
"""Exploratory computation for p2-w13 (tropical / max-plus Species-2 candidates).

Writes nothing by default; prints a JSON summary of the nine gate graphs.
"""
from __future__ import annotations

import json
import math
from itertools import combinations

import numpy as np
from scipy.optimize import linear_sum_assignment, linprog, milp, LinearConstraint, Bounds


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


def gate_graphs():
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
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


def clique_cover_integer(A):
    """chi_bar(G): minimum number of cliques covering all vertices (MILP)."""
    n = A.shape[0]
    cliques = maximal_cliques(A)
    # incidence matrix vertices x cliques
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
        raise RuntimeError(f"clique cover MILP failed: {res.message}")
    return int(round(res.fun)), len(cliques)


def fractional_clique_cover(A):
    n = A.shape[0]
    cliques = maximal_cliques(A)
    M = np.zeros((n, len(cliques)))
    for k, C in enumerate(cliques):
        for v in C:
            M[v, k] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"fractional clique cover LP failed: {res.message}")
    return float(res.fun)


def tropical_permanent(A):
    """per_trop(M_G) with M_ii=0, M_ij=1 on edges, -inf otherwise.

    Equals maximum number of vertices covered by a disjoint union of cycles of
    length >= 2 (a maximum 'moved-vertex' set in a cycle cover).
    """
    n = A.shape[0]
    BIG = 1e6
    cost = np.full((n, n), BIG, dtype=float)
    np.fill_diagonal(cost, 0.0)
    cost[A] = -1.0
    r, c = linear_sum_assignment(cost)
    total = float(cost[r, c].sum())
    if total < -0.5 * BIG or any(cost[i, j] >= BIG / 2 for i, j in zip(r, c)):
        raise RuntimeError("no valid cycle cover")
    return int(round(-total))


def dd_theta_from_degrees(A):
    n = A.shape[0]
    deg = A.sum(axis=1)
    return int(n - int(deg.min()))


def karp_max_cycle_mean(W):
    """Karp's formula on a max-plus matrix W (float, -inf = absent)."""
    n = W.shape[0]
    # per weakly connected component handling: do Karp on whole graph if strongly
    # connected; otherwise compute per diagonal block after SCC (simple Tarjan omitted:
    # for our symmetric support graphs, components are cliques or connected).
    NEG = -1e300
    F = np.full((n + 1, n), NEG, dtype=float)
    F[0, :] = 0.0
    for k in range(n):
        for v in range(n):
            if np.isfinite(W[:, v]).any():
                vals = F[k, :] + W[:, v]
                vals[~np.isfinite(W[:, v])] = NEG
                m = vals.max()
                if m > NEG / 2:
                    F[k + 1, v] = m
    best = -np.inf
    for v in range(n):
        if F[n, v] <= NEG / 2:
            continue
        mins = []
        for k in range(n):
            if F[k, v] <= NEG / 2:
                continue
            mins.append((F[n, v] - F[k, v]) / (n - k))
        if mins:
            best = max(best, min(mins))
    return float(best)


def maxplus_degree_spectral(A):
    n = A.shape[0]
    deg = A.sum(axis=1).astype(float)
    u = np.log(deg + 1.0)
    W = np.full((n, n), -np.inf)
    supp = A.copy()
    np.fill_diagonal(supp, True)
    for i in range(n):
        for j in range(n):
            if supp[i, j]:
                W[i, j] = u[i] + u[j]
    rho = karp_max_cycle_mean(W)
    # component count
    seen = np.zeros(n, dtype=bool)
    comps = 0
    Adj = A | np.eye(n, dtype=bool)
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
    return int(round(math.exp(rho / 2.0))), float(rho), comps, deg.max() if n else 0


def main():
    G = gate_graphs()
    out = {}
    for k, A in G.items():
        cc, ncl = clique_cover_integer(A)
        perm = tropical_permanent(A)
        mps, rho, comps, dmax = maxplus_degree_spectral(A)
        out[k] = {
            "n": int(A.shape[0]),
            "deg": sorted(set(int(x) for x in A.sum(axis=1))),
            "clique_cover_chi_bar": cc,
            "n_maximal_cliques": ncl,
            "chi_bar_f": fractional_clique_cover(A),
            "tropical_permanent_mu": perm,
            "tropical_determinant_def": int(A.shape[0] - perm),
            "dd_theta": dd_theta_from_degrees(A),
            "maxplus_degree_rho": rho,
            "maxplus_degree_phi_c1": max(mps, comps),
            "components": comps,
        }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
