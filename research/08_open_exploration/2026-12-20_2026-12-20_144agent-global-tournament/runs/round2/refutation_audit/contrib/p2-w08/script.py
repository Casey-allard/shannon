#!/usr/bin/env python3
"""Independent exact reproduction of the P2-W22-MS-QUAD-47 co-hom violation.

Object: phi(G)=1/q(G), q(G)=min_{x in Delta(V(G))} x^T (I + (4/7) A_G) x.

Reproduces with exact Fractions (no external evaluator imported):
  q(P6)      = 61/201  => phi(P6)      = 201/61 = 3.295081967213...
  q(Kbar_3)  = 1/3     => phi(Kbar_3)  = 3
  hence phi(P6) > phi(Kbar_3): violation of co-hom monotonicity P6 <= Kbar_3.
Also verifies the explicit homomorphism  bar(P6) -> K3 :
  0->0, 1->0, 2->1, 3->1, 4->2, 5->2   (colour classes {0,1},{2,3},{4,5}).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent


def solve_exact(A, b):
    """Exact Gaussian elimination over Fraction; returns None if singular."""
    m = len(A)
    aug = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(m):
        piv = None
        for r in range(col, m):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [v / pv for v in aug[col]]
        for r in range(m):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(m + 1)]
    return [aug[i][m] for i in range(m)]


def p6_analysis():
    """Exact global minimisation of x^T M x on the P6 simplex, M=I+(4/7)A_P6.

    A global minimiser is either a vertex e_i or lies in the relative interior
    of some face S, where it satisfies the KKT equations
        (M x)_i = c for i in S,  sum_{i in S} x_i = 1,
    and (M x)_j >= c for j not in S.  We enumerate all 2^6-1 nonempty supports
    exactly, collect every nonnegative stationary point (all faces are
    nonsingular), and take the minimum of q=x^T M x.
    """
    n = 6
    t = Fraction(4, 7)
    M = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        M[i][i] = Fraction(1)
        if i + 1 < n:
            M[i][i + 1] = M[i + 1][i] = t

    faces = 0
    singular = 0
    stationary = []
    kkt_points = []
    for mask in range(1, 1 << n):
        faces += 1
        S = [i for i in range(n) if (mask >> i) & 1]
        k = len(S)
        A = [[M[i][j] for j in S] + [Fraction(-1)] for i in S]
        A.append([Fraction(1)] * k + [Fraction(0)])
        b = [Fraction(0)] * k + [Fraction(1)]
        sol = solve_exact(A, b)
        if sol is None:
            singular += 1
            continue
        xs = sol[:k]
        c = sol[k]
        if any(x < 0 for x in xs):
            continue
        x = [Fraction(0)] * n
        for i, v in zip(S, xs):
            x[i] = v
        q = sum(x[i] * M[i][j] * x[j] for i in range(n) for j in range(n))
        # q == c for stationary points; verify
        assert q == c
        # gradient M x
        g = [sum(M[i][j] * x[j] for j in range(n)) for i in range(n)]
        assert all(g[i] == c for i in S)
        kkt = all(g[j] >= c for j in range(n) if j not in S)
        stationary.append({"support": S, "q": str(q), "x": [str(z) for z in x],
                           "kkt": kkt})
        if kkt:
            kkt_points.append({"support": S, "q": c, "x": x, "gradient": g})

    all_q = [Fraction(p["q"]) for p in stationary]
    q_min = min(all_q)
    kkt_q = [p["q"] for p in kkt_points]
    assert q_min == Fraction(61, 201), q_min
    assert min(kkt_q) == Fraction(61, 201), kkt_q

    # explicit minimiser and its exact q, gradient
    S_star = [0, 1, 2, 3, 5]
    x_star = [Fraction(49, 201), Fraction(21, 201), Fraction(21, 201),
              Fraction(49, 201), Fraction(0), Fraction(61, 201)]
    assert sum(x_star) == 1 and all(v >= 0 for v in x_star)
    g_star = [sum(M[i][j] * x_star[j] for j in range(n)) for i in range(n)]
    assert all(g_star[i] == Fraction(61, 201) for i in S_star)
    assert g_star[4] == Fraction(440, 1407) >= Fraction(61, 201) == Fraction(427, 1407)
    q_star = sum(x_star[i] * M[i][j] * x_star[j] for i in range(n) for j in range(n))
    assert q_star == Fraction(61, 201)

    return {
        "n": n, "t": "4/7",
        "faces_enumerated": faces, "singular_faces": singular,
        "stationary_point_count": len(stationary),
        "kkt_point_count": len(kkt_points),
        "distinct_stationary_q_values": sorted({str(q) for q in all_q}),
        "min_q_over_all_nonnegative_stationary_points": str(q_min),
        "kkt_q_values": [str(c) for c in kkt_q],
        "minimizer_x": [str(v) for v in x_star],
        "minimizer_support": S_star,
        "minimizer_gradient": [str(v) for v in g_star],
        "q_star_check_fraction": str(q_star),
        "all_faces_nonsingular": singular == 0,
    }


def kbar3_analysis():
    """q(Kbar_3)=min sum x_i^2 =1/3 at x=(1/3,1/3,1/3) (Cauchy-Schwarz)."""
    n = 3
    M = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    x = [Fraction(1, 3)] * n
    q = sum(x[i] * M[i][j] * x[j] for i in range(n) for j in range(n))
    assert q == Fraction(1, 3)
    # Cauchy-Schwarz: sum x_i^2 >= (sum x_i)^2 / 3 = 1/3
    return {"n": n, "minimizer_x": [str(v) for v in x],
            "q_exact": str(q), "proof": "sum x_i^2 >= (sum x_i)^2/3 = 1/3 with equality at uniform"}


def hom_p6bar_k3():
    """Explicit homomorphism bar(P6) -> K3: f=(0,0,1,1,2,2).

    bar(P6) has edge ij iff |i-j|>1.  Each colour class is a clique (edge) of
    P6, so distinct colour classes contain no edge of bar(P6); different
    classes map to distinct vertices of K3, which are adjacent.
    """
    f = [0, 0, 1, 1, 2, 2]
    n = 6
    edges_bar = [(i, j) for i in range(n) for j in range(i + 1, n) if abs(i - j) > 1]
    ok = all(f[i] != f[j] for (i, j) in edges_bar)
    assert ok
    classes = {}
    for v, c in enumerate(f):
        classes.setdefault(c, []).append(v)
    # each class must be a clique of P6: pairwise adjacent |i-j|=1
    class_clique = all(all(abs(a - b) == 1 for idx, a in enumerate(cls)
                           for b in cls[idx + 1:])
                       for cls in classes.values())
    assert class_clique
    return {
        "map_barP6_to_K3": f,
        "color_classes": {str(k): v for k, v in sorted(classes.items())},
        "barP6_edges": [list(e) for e in edges_bar],
        "hom_condition_all_barP6_edges_map_to_distinct_K3_colors": bool(ok),
        "each_class_is_clique_edge_of_P6": bool(class_clique),
        "note": "P6 vertices 0-1-2-3-4-5; bar(P6) edge iff |i-j|>1; K3 complete on {0,1,2}",
    }


def main():
    p6 = p6_analysis()
    k3 = kbar3_analysis()
    hom = hom_p6bar_k3()

    q_p6 = Fraction(p6["q_star_check_fraction"])
    q_k3 = Fraction(k3["q_exact"])
    phi_p6 = 1 / q_p6
    phi_k3 = 1 / q_k3
    excess = phi_p6 - phi_k3
    assert phi_p6 == Fraction(201, 61)
    assert phi_k3 == 3
    assert phi_p6 > phi_k3
    assert excess == Fraction(18, 61)

    out = {
        "agent": "p2-w08",
        "workstream": "refutation_audit",
        "object": "P2-W22-MS-QUAD-47",
        "definition": "phi(G)=1/q(G), q(G)=min_{x in Delta(V(G))} x^T (I+(4/7)A_G) x",
        "p6": p6,
        "kbar3": k3,
        "phi_values": {
            "P6": {"exact": str(phi_p6), "float": float(phi_p6)},
            "Kbar_3": {"exact": str(phi_k3), "float": float(phi_k3)},
        },
        "co_hom_relation": {
            "relation": "P6 <= Kbar_3",
            "hom": "bar(P6) -> K3",
            "explicit_hom": hom,
        },
        "monotonicity_check": {
            "required": "phi(P6) <= phi(Kbar_3) for P6 <= Kbar_3",
            "lhs": str(phi_p6), "rhs": str(phi_k3),
            "lhs_float": float(phi_p6), "rhs_float": float(phi_k3),
            "excess": str(excess), "excess_float": float(excess),
            "violated": bool(phi_p6 > phi_k3),
        },
        "verdict": "REFUTED: P2-W22-MS-QUAD-47 fails co-hom monotonicity P6 <= Kbar_3: phi(P6)=201/61=3.2950819672... > 3=phi(Kbar_3); explicit hom bar(P6)->K3 verified.",
    }
    text = json.dumps(out, indent=2, sort_keys=True)
    (HERE / "output.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
