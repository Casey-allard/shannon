#!/usr/bin/env python3
"""p2-w13 — exact support-enumeration reproduction of the v7 co-homomorphism
refutation of P2-W22-MS-QUAD-47.

Object: M_t(G)=I+t A_G with t=4/7, q(G)=min_{x in Delta} x^T M_t(G) x,
phi(G)=1/q(G).

For P6 (path on 6 vertices) we enumerate every nonempty support S and solve
exactly (Fraction arithmetic) M_SS x = lambda 1, sum x = 1.  All principal
submatrices are nonsingular, so every global minimizer (support S*, x*>0 on S*)
is among the enumerated stationary candidates; conversely every candidate is a
feasible point.  Hence q(P6) is computed exactly.  The same computation for
Kbar_3 and C7 is included.

Also verifies the explicit homomorphism bar(P6) -> K3 with colour classes
{0,1},{2,3},{4,5} and the strict inequality phi(P6)=201/61 > 3=phi(Kbar_3).

Run with CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

from fractions import Fraction
import json

T = Fraction(4, 7)


def path(n: int) -> list[list[bool]]:
    A = [[False] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = True
    return A


def cycle(n: int) -> list[list[bool]]:
    A = [[False] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[i][(i - 1) % n] = True
    return A


def empty_graph(n: int) -> list[list[bool]]:
    return [[False] * n for _ in range(n)]


def complement(A: list[list[bool]]) -> list[list[bool]]:
    n = len(A)
    return [[(i != j and not A[i][j]) for j in range(n)] for i in range(n)]


def M_matrix(A: list[list[bool]]) -> list[list[Fraction]]:
    n = len(A)
    return [[Fraction(1) if i == j else (T if A[i][j] else Fraction(0)) for j in range(n)] for i in range(n)]


def solve_square(mat: list[list[Fraction]], rhs: list[Fraction]):
    """Exact Gaussian elimination.  Returns None if the matrix is singular."""
    n = len(mat)
    aug = [mat[i][:] + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [z / pv for z in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [aug[r][c] - f * aug[col][c] for c in range(n + 1)]
    return [aug[i][n] for i in range(n)]


def quad(A: list[list[bool]], x: list[Fraction]) -> Fraction:
    n = len(A)
    s = Fraction(0)
    for i in range(n):
        s += x[i] * x[i]
        for j in range(n):
            if A[i][j]:
                s += T * x[i] * x[j]
    return s


def support_enumeration(A: list[list[bool]]):
    n = len(A)
    M = M_matrix(A)
    subsets = 0
    singular = 0
    stationary_positive = []
    for mask in range(1, 1 << n):
        subsets += 1
        S = [i for i in range(n) if (mask >> i) & 1]
        k = len(S)
        # Augmented system: M_SS x - lambda 1 = 0 on S; sum x = 1.
        mat = []
        rhs = []
        for i in S:
            mat.append([M[i][j] for j in S] + [Fraction(-1)])
            rhs.append(Fraction(0))
        mat.append([Fraction(1)] * k + [Fraction(0)])
        rhs.append(Fraction(1))
        sol = solve_square(mat, rhs)
        if sol is None:
            singular += 1
            continue
        xs = sol[:k]
        lam = sol[k]
        if all(x > 0 for x in xs):
            # KKT outside support
            outside = {}
            for j in range(n):
                if j in S:
                    continue
                g = sum(M[j][S[a]] * xs[a] for a in range(k))
                outside[str(j)] = {"gradient": str(g), "kkt_ok": bool(g >= lam)}
            stationary_positive.append(
                {
                    "support": S,
                    "x_on_support": [str(x) for x in xs],
                    "lambda": str(lam),
                    "lambda_float": float(lam),
                    "kkt_outside": outside,
                    "direct_value": str(quad(A, [xs[S.index(i)] if i in S else Fraction(0) for i in range(n)])),
                }
            )
    if not stationary_positive:
        raise RuntimeError("no positive stationary candidate")
    best = min(stationary_positive, key=lambda r: Fraction(r["lambda"]))
    q = Fraction(best["lambda"])
    # Build full x and verify objective / KKT independently.
    S = best["support"]
    xs = [Fraction(z) for z in best["x_on_support"]]
    xfull = [Fraction(0)] * n
    for i, v in zip(S, xs):
        xfull[i] = v
    val = quad(A, xfull)
    return {
        "n": n,
        "t": str(T),
        "nonempty_subsets_enumerated": subsets,
        "singular_principal_submatrices": singular,
        "positive_stationary_candidates": len(stationary_positive),
        "all_stationary_positive": stationary_positive,
        "minimizer_support": S,
        "minimizer_x": [str(z) for z in xfull],
        "minimizer_nonzero_x": [str(z) for z in xs],
        "minimizer_lambda": str(q),
        "minimizer_lambda_float": float(q),
        "direct_objective_at_minimizer": str(val),
        "objective_equals_lambda": bool(val == q),
        "q": str(q),
        "q_float": float(q),
        "phi": str(Fraction(1) / q),
        "phi_float": float(Fraction(1) / q),
    }


def main():
    P6 = path(6)
    Kbar3 = empty_graph(3)
    C7 = cycle(7)

    r_p6 = support_enumeration(P6)
    r_k3 = support_enumeration(Kbar3)
    r_c7 = support_enumeration(C7)

    phi_p6 = Fraction(r_p6["phi"])
    phi_k3 = Fraction(r_k3["phi"])
    phi_c7 = Fraction(r_c7["phi"])

    # Explicit homomorphism bar(P6) -> K3 = bar(Kbar_3).
    barP6 = complement(P6)
    K3 = complement(Kbar3)
    hom = {0: 0, 1: 0, 2: 1, 3: 1, 4: 2, 5: 2}
    hom_edges_ok = True
    checked = 0
    for i in range(6):
        for j in range(6):
            if i != j and barP6[i][j]:
                checked += 1
                if not K3[hom[i]][hom[j]]:
                    hom_edges_ok = False
    # Each colour class must be a clique of P6 (independent in bar(P6)).
    color_classes = {}
    for v, c in hom.items():
        color_classes.setdefault(c, []).append(v)
    color_classes_ok = True
    for c, verts in color_classes.items():
        for a in range(len(verts)):
            for b in range(a + 1, len(verts)):
                u, v = verts[a], verts[b]
                # not an edge of bar(P6); for a 2-element class this is equivalent to an edge of P6
                if barP6[u][v]:
                    color_classes_ok = False
    p6_edges = sum(1 for i in range(6) for j in range(i + 1, 6) if P6[i][j])
    bar_p6_edges = sum(1 for i in range(6) for j in range(i + 1, 6) if barP6[i][j])

    strict = phi_p6 > phi_k3
    margin = phi_p6 - phi_k3

    out = {
        "agent": "p2-w13",
        "pod": "pod2_vrana",
        "task": "independent exact reproduction of gate v7 co-homomorphism failure P6 <= Kbar_3 for P2-W22-MS-QUAD-47",
        "definition": {
            "M_t(G)": "I + t A_G",
            "t": "4/7",
            "q(G)": "min_{x in Delta(V(G))} x^T M_t(G) x",
            "phi(G)": "1/q(G)",
        },
        "support_enumeration": {
            "P6": r_p6,
            "Kbar_3": r_k3,
            "C7_context_equality": r_c7,
        },
        "reproduced_values": {
            "q(P6)": r_p6["q"],
            "q(P6)_float": r_p6["q_float"],
            "phi(P6)": str(phi_p6),
            "phi(P6)_float": float(phi_p6),
            "q(Kbar_3)": r_k3["q"],
            "q(Kbar_3)_float": r_k3["q_float"],
            "phi(Kbar_3)": str(phi_k3),
            "phi(Kbar_3)_float": float(phi_k3),
            "phi(C7)": str(phi_c7),
            "q(C7)": r_c7["q"],
            "expected_q_P6": "61/201",
            "expected_q_Kbar3": "1/3",
            "expected_phi_P6": "201/61",
            "expected_phi_Kbar3": "3",
            "matches_expected": bool(
                str(r_p6["q"]) == "61/201"
                and str(r_k3["q"]) == "1/3"
                and str(phi_p6) == "201/61"
                and str(phi_k3) == "3"
            ),
        },
        "homomorphism_P6bar_to_K3": {
            "map": {str(k): v for k, v in hom.items()},
            "colour_classes": {str(k): v for k, v in sorted(color_classes.items())},
            "barP6_edges": bar_p6_edges,
            "P6_edges": p6_edges,
            "ordered_pairs_checked": checked,
            "hom_edges_preserved": bool(hom_edges_ok),
            "colour_classes_are_cliques_of_P6": bool(color_classes_ok),
            "all_verified": bool(hom_edges_ok and color_classes_ok and checked == bar_p6_edges * 2),
            "remark": "colour classes {0,1},{2,3},{4,5} are P6 edges (=cliques of P6 = independent sets of bar(P6)); the map is a proper 3-colouring of bar(P6), i.e. a graph homomorphism bar(P6)->K3=bar(Kbar_3).",
        },
        "cohom_violation": {
            "relation": "P6 <= Kbar_3 via hom bar(P6) -> K3",
            "monotonicity_required": "phi(P6) <= phi(Kbar_3)",
            "observed_phi_P6": str(phi_p6),
            "observed_phi_Kbar3": str(phi_k3),
            "strict_inequality_holds": bool(strict),
            "margin": str(margin),
            "margin_float": float(margin),
            "gate_v7_failed_check": "gate0.monotonicity.P6_le_Kbar3",
            "verdict": "REFUTED: phi(P6)=201/61 > 3=phi(Kbar_3) with explicit hom bar(P6)->K3; P2-W22-MS-QUAD-47 is not a Vrana spectral point.",
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
