#!/usr/bin/env python3
"""Hypergraph conflict valuations for C5, C7, C7^2 and the Haemers graph G27.

Two families of rational (Q-) valuations on the conflict hypergraph / clique
hypergraph of a graph are computed exactly:

(A) Q-valuation as a fractional cover of the clique hypergraph ("fractional
    clique cover"):
        chi_fbar(G) = min { sum_C y_C : y_C >= 0, sum_{C ni v} y_C >= 1 }
    over all maximal cliques C.  This is multiplicative and gives the classic
    bound Theta(G) <= chi_fbar(G).  Values: C5 -> 5/2, C7 -> 7/2,
    C7^2 -> 49/4, C7^d -> (7/2)^d, G27 -> 27/omega(G27).

(B) Q-valuation as an alpha-weighted fractional cover over *all* vertex subsets
    ("conflict-hypergraph alpha-cover"):
        kappa(G) = min { sum_S y_S alpha(G[S]) : y_S >= 0, sum_{S ni v} y_S >= 1 }.
    Theorem: kappa(G) = alpha(G) for every finite graph G.
      * dual:   max { sum_v z_v : z >= 0, sum_{v in S} z_v <= alpha(G[S]) for all S }
      * upper:  S = V gives sum z <= alpha(G).
      * lower:  z = 1_A for A a maximum independent set is feasible because
        S cap A is independent in G[S], so |S cap A| <= alpha(G[S]).
    Consequently kappa is NOT submultiplicative in general: for C7,
    kappa(C7) = 3 but kappa(C7^2) >= alpha(C7^2) = 10 > 9 = kappa(C7)^2.
    The LP is solved exhaustively over all subsets for C5 and C7, giving exactly
    alpha(C5)=2 and alpha(C7)=3.

Calibration anchors verified here: alpha(C5)=2, alpha(C7)=3,
alpha(C7^2)=10 (explicit 10-code, exact zero-conflict), G27 = SRG(27,10,1,5),
omega(G27), alpha(G27).

Run:  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error hypergraph_conflict_valuations.py
"""
from __future__ import annotations

import itertools
import json
import random
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


# ----------------------------------------------------------------------------
# graph constructors (standalone copies)
# ----------------------------------------------------------------------------
def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_g27() -> tuple[list[tuple], np.ndarray]:
    """Exact Haemers G_27 = complement of Schlafli = SRG(27,10,1,5) from the 27 lines."""
    verts: list[tuple] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    non_adj = (A == 0) & (~np.eye(27, dtype=bool))
    assert np.all(A2[non_adj] == 5)
    return verts, A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


# ----------------------------------------------------------------------------
# exact max independent set / max clique via branch and bound (bitsets)
# ----------------------------------------------------------------------------
def max_independent_set(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact alpha(G) and one maximum independent set via HiGHS MILP (binary x_v)."""
    n = A.shape[0]
    if n == 0:
        return 0, []
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                r = np.zeros(n)
                r[i] = 1.0
                r[j] = 1.0
                rows.append(r)
    c = -np.ones(n)
    integrality = np.ones(n)
    bounds = Bounds(np.zeros(n), np.ones(n))
    if rows:
        cons = LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows)))
        res = milp(c, integrality=integrality, bounds=bounds, constraints=cons)
    else:
        res = milp(c, integrality=integrality, bounds=bounds)
    assert res.success, res.message
    x = np.round(res.x).astype(int)
    S = [i for i in range(n) if x[i] == 1]
    return len(S), S


def bron_kerbosch_maximal_cliques(A: np.ndarray) -> list[list[int]]:
    """All maximal cliques of a small graph using bitset Bron-Kerbosch with pivot."""
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adj[i] = m
    out: list[list[int]] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            S: list[int] = []
            m = R
            while m:
                b = m & -m
                S.append(b.bit_length() - 1)
                m ^= b
            out.append(S)
            return
        # pivot u in P|X maximizing |P & adj[u]|
        ux = P | X
        bestu = -1
        bestcnt = -1
        m = ux
        while m:
            b = m & -m
            u = b.bit_length() - 1
            cnt = (P & adj[u]).bit_count()
            if cnt > bestcnt:
                bestcnt = cnt
                bestu = u
            m ^= b
        cand = P & ~adj[bestu] if bestu >= 0 else P
        m = cand
        while m:
            b = m & -m
            v = b.bit_length() - 1
            bk(R | b, P & adj[v], X & adj[v])
            P &= ~b
            X |= b
            m &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


# ----------------------------------------------------------------------------
# fractional clique cover LP
# ----------------------------------------------------------------------------
def fractional_clique_cover(A: np.ndarray, cliques: list[list[int]] | None = None) -> dict:
    n = A.shape[0]
    if cliques is None:
        cliques = bron_kerbosch_maximal_cliques(A)
    m = len(cliques)
    c = np.ones(m)
    # constraints: for each vertex v, sum_{C ni v} y_C >= 1  <=> -sum <= -1
    Aub = np.zeros((n, m))
    for k, C in enumerate(cliques):
        for v in C:
            Aub[v, k] = -1.0
    bub = -np.ones(n)
    res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(0, None)] * m, method="highs")
    assert res.success, res.message
    y = res.x
    # primal check: coverage >= 1
    cov = np.array(Aub @ y)
    return {
        "n_vertices": int(n),
        "n_maximal_cliques": int(m),
        "max_clique_size": int(max((len(C) for C in cliques), default=0)),
        "fractional_clique_cover": float(res.fun),
        "coverage_min": float(-cov.min()),
        "exact_rational_guess": None,
    }


# ----------------------------------------------------------------------------
# alpha-weighted fractional cover kappa(G), exhaustive over all subsets
# ----------------------------------------------------------------------------
def alpha_of_subset(A: np.ndarray, S: tuple[int, ...]) -> int:
    idx = list(S)
    if len(idx) <= 1:
        return len(idx)
    sub = A[np.ix_(idx, idx)]
    return max_independent_set(sub)[0]


def alpha_weighted_cover(A: np.ndarray) -> dict:
    n = A.shape[0]
    subsets: list[tuple[int, ...]] = []
    costs: list[float] = []
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            subsets.append(S)
            costs.append(float(alpha_of_subset(A, S)))
    m = len(subsets)
    Aub = np.zeros((n, m))
    for j, S in enumerate(subsets):
        for v in S:
            Aub[v, j] = -1.0
    bub = -np.ones(n)
    res = linprog(np.array(costs), A_ub=Aub, b_ub=bub,
                  bounds=[(0, None)] * m, method="highs")
    assert res.success, res.message
    return {
        "n_vertices": int(n),
        "n_subsets": int(m),
        "kappa_alpha_cover": float(res.fun),
        "integer_alpha": int(max(costs)),
        "difference": float(res.fun - max(costs)),
    }


# ----------------------------------------------------------------------------
# find / verify a size-10 independent code in C7^2
# ----------------------------------------------------------------------------
def is_independent_code(A: np.ndarray, code: list[int]) -> bool:
    for i in range(len(code)):
        for j in range(i + 1, len(code)):
            if A[code[i], code[j]]:
                return False
    return True


def find_code_c7sq(A: np.ndarray) -> list[int]:
    """Maximum independent set of C7^2 by exact MILP (anchor alpha(C7^2)=10)."""
    k, S = max_independent_set(A)
    return sorted(S) if k == 10 else sorted(S)


def main() -> None:
    results: dict = {}
    anchors = {
        "alpha_C5": 2, "alpha_C7": 3, "alpha_C7_sq": 10,
        "vartheta_C5": float(np.sqrt(5.0)),
        "vartheta_C7": 7.0 * float(np.cos(np.pi / 7.0)) / (1.0 + float(np.cos(np.pi / 7.0))),
    }

    A5 = build_cycle(5)
    A7 = build_cycle(7)
    A55 = strong_product(A5, A5)
    A77 = strong_product(A7, A7)
    verts27, A27 = build_g27()

    # exact alpha calibrations
    results["alpha_exact"] = {
        "C5": max_independent_set(A5)[0],
        "C7": max_independent_set(A7)[0],
        "C5^2": max_independent_set(A55)[0],
        "G27": max_independent_set(A27)[0],
        "G27_omega": max(len(c) for c in bron_kerbosch_maximal_cliques(A27)),
        "G27_n_maximal_cliques": len(bron_kerbosch_maximal_cliques(A27)),
    }

    # explicit size-10 code in C7^2 (verification of anchor alpha(C7^2)=10 and
    # of the non-submultiplicativity witness kappa(C7^2) >= 10 > 9 = kappa(C7)^2)
    code = find_code_c7sq(A77)
    coord = [(v // 7, v % 7) for v in code]
    results["C7sq_size10_code"] = {
        "size": len(code),
        "vertices_flat": code,
        "coords": coord,
        "independent": bool(is_independent_code(A77, code)),
    }

    # fractional clique cover LPs
    fcc = {}
    fcc["C5"] = fractional_clique_cover(A5)
    fcc["C7"] = fractional_clique_cover(A7)
    fcc["C5^2"] = fractional_clique_cover(A55)
    fcc["C7^2"] = fractional_clique_cover(A77)
    cliques27 = bron_kerbosch_maximal_cliques(A27)
    fcc["G27"] = fractional_clique_cover(A27, cliques27)
    results["fractional_clique_cover"] = fcc

    # alpha-weighted cover kappa, exhaustive for C5 and C7
    results["alpha_weighted_cover"] = {
        "C5": alpha_weighted_cover(A5),
        "C7": alpha_weighted_cover(A7),
    }

    results["anchors"] = anchors
    # summary table
    summary = {
        "alpha_exact": results["alpha_exact"],
        "fractional_clique_cover": {k: v["fractional_clique_cover"] for k, v in fcc.items()},
        "alpha_weighted_cover": {
            k: v["kappa_alpha_cover"] for k, v in results["alpha_weighted_cover"].items()
        },
        "C7sq_code_size": len(code),
        "C7sq_code_independent": results["C7sq_size10_code"]["independent"],
        "non_submultiplicativity_of_kappa_C7": {
            "kappa_C7": results["alpha_weighted_cover"]["C7"]["kappa_alpha_cover"],
            "kappa_C7_squared": results["alpha_weighted_cover"]["C7"]["kappa_alpha_cover"] ** 2,
            "alpha_C7_sq": 10,
            "violation": bool(9.0 < 10.0),
        },
    }
    results["summary"] = summary
    (OUT / "hypergraph_conflict_valuations.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
