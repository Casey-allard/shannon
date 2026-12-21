#!/usr/bin/env python3
"""p2-w09 independent refutation-audit reproduction (gate v7 co-homomorphisms).

Verifies the four explicit co-homomorphism maps P3<=Kbar_2, C4<=Kbar_2,
P6<=Kbar_3, P6<=C7 and independently recomputes the P2-W04-CLOSEDWALK-FCC
corner values phi on those graphs by a clean-room LP from the frozen definition.
Never imports any candidate evaluator.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy.optimize import linprog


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


def exact_power_diag(A, j):
    n = A.shape[0]
    N = [[1 if i == k else (1 if A[i, k] else 0) for k in range(n)] for i in range(n)]
    R = [[1 if i == k else 0 for k in range(n)] for i in range(n)]
    for _ in range(j):
        R = [[sum(R[i][t] * N[t][k] for t in range(n)) for k in range(n)] for i in range(n)]
    return [int(R[i][i]) for i in range(n)]


def w_vec(A):
    c4 = exact_power_diag(A, 4)
    c5 = exact_power_diag(A, 5)
    return c4, c5, [(c4[i] ** 3) * (c5[i] ** (-2.23)) for i in range(A.shape[0])]


def phi_w04(A):
    """Clean-room LP for phi(G)=1/max_{b in C(G)} min_v b_v.

    C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ; variables b(n), alpha(m cliques), t:
      max t  s.t.  b_v >= t, b_v <= w_v sum_{C contains v} alpha_C,
                   sum alpha <=1, sum_{v in I} b_v <=1 for maximal independent I.
    """
    n = A.shape[0]
    cliques = [c for c in maximal_cliques(A) if c]
    mis = [c for c in maximal_cliques(complement(A)) if c]
    _, _, w = w_vec(A)
    m = len(cliques)
    nv = n + m + 1
    c = np.zeros(nv)
    c[-1] = -1.0
    A_ub = []
    b_ub = []
    # b_v - t >= 0  ->  -b_v + t <= 0
    for v in range(n):
        row = np.zeros(nv)
        row[v] = -1.0
        row[-1] = 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    # sum alpha <= 1
    row = np.zeros(nv)
    row[n:n + m] = 1.0
    A_ub.append(row)
    b_ub.append(1.0)
    # b_v - w_v sum_{C contains v} alpha_C <= 0
    for v in range(n):
        row = np.zeros(nv)
        row[v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[n + j] -= w[v]
        A_ub.append(row)
        b_ub.append(0.0)
    # independent set constraints
    for I in mis:
        row = np.zeros(nv)
        for v in I:
            row[v] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
    res = linprog(
        c,
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        bounds=[(0, None)] * (n + m) + [(None, None)],
        method="highs",
    )
    if not res.success:
        raise RuntimeError(res.message)
    t = float(res.x[-1])
    return 1.0 / t, t, {"c4": exact_power_diag(A, 4), "c5": exact_power_diag(A, 5), "w": w}


def check_hom(S, T, mp, name):
    """Explicitly verify mp: S -> T is a graph homomorphism."""
    n = S.shape[0]
    ok = True
    edges_checked = 0
    bad = []
    for u in range(n):
        if mp[u] < 0 or mp[u] >= T.shape[0]:
            ok = False
            bad.append(["range", u, mp[u]])
            continue
        for v in range(n):
            if S[u, v]:
                edges_checked += 1
                if not T[mp[u], mp[v]]:
                    ok = False
                    bad.append([u, v, mp[u], mp[v]])
    return {
        "relation": name,
        "map": list(mp),
        "domain_edges_checked": edges_checked,
        "is_homomorphism": bool(ok and not bad),
        "bad_pairs": bad[:5],
    }


def main():
    P3 = path(3)
    C4 = cycle(4)
    P6 = path(6)
    C7 = cycle(7)
    Kbar2 = np.zeros((2, 2), dtype=bool)
    Kbar3 = np.zeros((3, 3), dtype=bool)
    K2 = np.array([[False, True], [True, False]])

    # Explicit co-homomorphism maps: bar(H) -> bar(G) for H <= G.
    homs = [
        check_hom(complement(P3), complement(Kbar2), [0, 0, 1], "P3<=Kbar_2"),
        check_hom(complement(C4), complement(Kbar2), [0, 0, 1, 1], "C4<=Kbar_2"),
        check_hom(complement(P6), complement(Kbar3), [0, 0, 1, 1, 2, 2], "P6<=Kbar_3"),
        check_hom(complement(P6), complement(C7), [0, 1, 2, 3, 4, 5], "P6<=C7"),
    ]

    G = {
        "Kbar_2": Kbar2,
        "Kbar_3": Kbar3,
        "P3": P3,
        "C4": C4,
        "P6": P6,
        "C7": C7,
    }
    phis = {}
    for name, A in G.items():
        val, t, info = phi_w04(A)
        phis[name] = {
            "phi": val,
            "t_max_min_b": t,
            "c4": info["c4"][:6],
            "c5": info["c5"][:6],
            "w_first": info["w"][0],
        }

    # Gate v7 co-homomorphism monotonicity inequalities, tolerance 1e-12.
    tol = 1e-12
    checks = []
    for lower, upper in (("P3", "Kbar_2"), ("C4", "Kbar_2"), ("P6", "Kbar_3"), ("P6", "C7")):
        lo = phis[lower]["phi"]
        up = phis[upper]["phi"]
        passed = lo <= up + tol
        checks.append(
            {
                "check_id": f"gate0.monotonicity.{lower}_le_{upper}",
                "lower": lower,
                "upper": upper,
                "phi_lower": lo,
                "phi_upper": up,
                "passed": bool(passed),
                "excess": lo - up,
                "violation_bits": lo - up,
                "required": f"{lower} <= {upper} + {tol:g}",
            }
        )

    out = {
        "agent": "p2-w09",
        "workstream": "refutation_audit",
        "gate_version": "2026-12-20-v7",
        "object": "P2-W04-CLOSEDWALK-FCC",
        "cohomomorphism_maps_verified": homs,
        "all_four_homs_verified": all(h["is_homomorphism"] for h in homs),
        "independently_recomputed_phi": phis,
        "v7_monotonicity_checks": checks,
        "all_four_v7_checks_fail": all(not c["passed"] for c in checks),
        "note": "Each verified hom bar(H)->bar(G) forces phi(H)<=phi(G) for every co-homomorphism-monotone functional; the independently recomputed W04 corner values violate all four inequalities by margins >> 1e-12.",
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
