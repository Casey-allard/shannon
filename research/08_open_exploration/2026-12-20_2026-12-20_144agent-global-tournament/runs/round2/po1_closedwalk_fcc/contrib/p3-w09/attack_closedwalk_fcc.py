#!/usr/bin/env python3
"""PO-1 p3-w09: exact rational counterexample to tensor closure of P2-W04.

We reproduce P2-W04-CLOSEDWALK-FCC exactly:

    N(G) = I + A_G,
    c_j(v,G) = (N(G)^j)_{vv}          (closed walks of length j at v),
    w_v(G) = c4(v,G)^3 * c5(v,G)^(-223/100),
    QSTAB(G)^circ = down-closure of conv{1_C : C clique of G},
    STAB(G)^circ  = {b >= 0 : sum_{v in I} b_v <= 1 for every independent set I},
    C(G) = D_{w(G)} QSTAB(G)^circ  cap  STAB(G)^circ.

Result (exact rational certificate, G = H = C7):

    b = (3/4, 1/8, 1/8, 1/8, 1/8, 1/8, 3/4)  in  C(C7).

Then b (x) b lies in D_{w(C7 x C7)} QSTAB(C7 x C7)^circ (the tensor-closed
part), but violates the STAB(C7 x C7)^circ inequality on the 10-vertex
independent set
    I = {(0,2),(0,5),(1,0),(2,2),(2,4),(3,6),(4,1),(5,3),(5,5),(6,0)}
of C7 (x) C7:

    sum_{(u,v) in I} b_u b_v = 65/64 = 1.015625 > 1.

Hence b (x) b is NOT in C(C7 x C7), and the required global tensor closure
C(G) (x) C(H) subseteq C(G (x) H) FAILS already for G = H = C7.

Everything is verified with exact integer / Fraction arithmetic.  The only
real-algebraic comparison is w(C7) >= 17/16, certified by the exact integer
inequality 16^100 * 19^300 >= 17^100 * 51^223.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error attack_closedwalk_fcc.py
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from itertools import combinations

import numpy as np


# ---------------------------------------------------------------- graphs
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~np.asarray(A, dtype=bool).copy()
    np.fill_diagonal(C, False)
    return C


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


GRAPHS = {
    "K2": complete(2),
    "K3": complete(3),
    "P3": path(3),
    "P4": path(4),
    "P6": path(6),
    "C4": cycle(4),
    "C5": cycle(5),
    "C7": cycle(7),
    "Cbar7": complement(cycle(7)),
}


# ------------------------------------------------------- closed walks c_j
def closed_walk_diagonals(A: np.ndarray, upto: int) -> dict[int, np.ndarray]:
    """Exact integer c_j(v) = ((I+A)^j)_{vv}, j = 1..upto."""
    n = A.shape[0]
    N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    P = np.eye(n, dtype=np.int64)
    out: dict[int, np.ndarray] = {}
    for j in range(1, upto + 1):
        P = P @ N
        out[j] = np.diag(P).astype(np.int64).copy()
    return out


def w_of(c4: np.ndarray, c5: np.ndarray) -> np.ndarray:
    """P2-W04 weight w_v = c4^3 * c5^(-223/100) in float64."""
    return (c4.astype(float) ** 3) * (c5.astype(float) ** (-223.0 / 100.0))


# --------------------------------------------------------- C7 certificate
def independent_sets_of_C7() -> list[tuple[int, ...]]:
    """All independent sets of C7 (28 of them, 7 maximal triples)."""
    def adj(i: int, j: int) -> bool:
        return i != j and ((i - j) % 7 in (1, 6))

    inds: list[tuple[int, ...]] = [()]
    for k in range(1, 8):
        for S in combinations(range(7), k):
            if all(not adj(a, b) for a, b in combinations(S, 2)):
                inds.append(S)
    return inds


def strong_adjacent(p: tuple[int, int], q: tuple[int, int]) -> bool:
    du = (p[0] - q[0]) % 7
    dv = (p[1] - q[1]) % 7
    return du in (0, 1, 6) and dv in (0, 1, 6) and (du, dv) != (0, 0)


def verify() -> dict:
    A7 = GRAPHS["C7"]
    c7 = closed_walk_diagonals(A7, 8)
    assert all(int(x) == int(c7[j][0]) for x in c7[j] for j in range(1, 9))
    c4, c5 = int(c7[4][0]), int(c7[5][0])
    assert (c4, c5) == (19, 51)

    # Exact comparison w(C7) >= 17/16, w = 19^3 / 51^(223/100):
    #   19^3 / 51^(223/100) >= 17/16  <=>  16^100 * 19^300 >= 17^100 * 51^223.
    lhs = 16 ** 100 * 19 ** 300
    rhs = 17 ** 100 * 51 ** 223
    w_ge_17_16 = lhs >= rhs
    assert w_ge_17_16
    w_float = 19.0 ** 3 / (51.0 ** 2.23)

    # ---- scalar reproduction of the P2-W04 gate values -----------------
    reproduced = {}
    gate_info = {
        "C5": (2.5, 2.5516105846),
        "C7": (3.5, 3.2786022621),
        "Cbar7": (7.0 / 3.0, 2.4062548822),
    }
    for name in ("C5", "C7", "Cbar7"):
        A = GRAPHS[name]
        d = closed_walk_diagonals(A, 5)
        w = w_of(d[4], d[5])
        assert np.allclose(w, w[0], rtol=0, atol=1e-14)
        chi, reported = gate_info[name]
        phi = chi / float(w[0])
        reproduced[name] = {
            "c4": int(d[4][0]), "c5": int(d[5][0]),
            "w_float": float(w[0]),
            "phi_reproduced": phi,
            "phi_manifest_unrounded_prefix": reported,
            "matches_manifest_to_10dp": round(phi, 10) == reported,
        }
    # C7 x C7: w multiplies, chi_bar_f = 49/4.
    d_prod = closed_walk_diagonals(strong(A7, A7), 5)
    w_prod = w_of(d_prod[4], d_prod[5])
    assert np.allclose(w_prod, float(w_float) ** 2, rtol=0, atol=1e-13)
    phi_sq = (49.0 / 4.0) / float(w_prod[0])
    reproduced["C7_sq"] = {
        "c4": int(d_prod[4][0]), "c5": int(d_prod[5][0]),
        "w_float": float(w_prod[0]),
        "phi_reproduced": phi_sq,
        "phi_manifest_unrounded_prefix": 10.7492327931,
        "matches_manifest_to_10dp": round(phi_sq, 10) == 10.7492327931,
    }

    # ---- exact c_j multiplicativity on small strong products -----------
    pairs = [
        ("K2", "K3"), ("P3", "P4"), ("C4", "C5"), ("C5", "C5"),
        ("C5", "C7"), ("C7", "C7"), ("C7", "Cbar7"), ("P6", "C7"),
    ]
    mult_detail = []
    for ga, gb in pairs:
        A, B = GRAPHS[ga], GRAPHS[gb]
        P = strong(A, B)
        NG = A.astype(np.int64) + np.eye(A.shape[0], dtype=np.int64)
        NH = B.astype(np.int64) + np.eye(B.shape[0], dtype=np.int64)
        NP = P.astype(np.int64) + np.eye(P.shape[0], dtype=np.int64)
        # N(G boxtimes H) = N(G) tensor N(H), exactly.
        n_identity = bool(np.array_equal(NP, np.kron(NG, NH)))
        dP = closed_walk_diagonals(P, 8)
        dA = closed_walk_diagonals(A, 8)
        dB = closed_walk_diagonals(B, 8)
        ok = bool(n_identity)
        for j in range(1, 9):
            lhs_j = dP[j].reshape(A.shape[0], B.shape[0])
            rhs_j = np.outer(dA[j], dB[j])
            ok = ok and bool(np.array_equal(lhs_j, rhs_j))
        mult_detail.append({
            "pair": [ga, gb], "n_G": int(A.shape[0]), "n_H": int(B.shape[0]),
            "N_product_equals_kron": n_identity,
            "c_j_multiplicative_j1_to_j8_exact": ok,
        })
        assert ok

    # ---- b in C(C7) -----------------------------------------------------
    b = [Fraction(3, 4)] + [Fraction(1, 8)] * 5 + [Fraction(3, 4)]
    b_by_v = {str(v): str(b[v]) for v in range(7)}
    all_inds = independent_sets_of_C7()
    stab_sums = {S: sum((b[v] for v in S), Fraction(0)) for S in all_inds}
    stab_max = max(stab_sums.values())
    stab_holds = all(s <= 1 for s in stab_sums.values())
    assert stab_holds and stab_max == 1

    # Explicit QSTAB(G)^circ decomposition of y = b / w:
    # nu edge weights (rational), sum nu = 17/16 <= w; lambda = nu / w.
    nu = {(6, 0): Fraction(11, 16)}
    for e in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6)]:
        nu[e] = Fraction(1, 16)
    sum_nu = sum(nu.values())
    assert sum_nu == Fraction(17, 16)
    incident = []
    for v in range(7):
        s = sum((val for (a, c), val in nu.items() if v in (a, c)), Fraction(0))
        incident.append({"vertex": v, "incident_nu_sum": str(s), "b_v": str(b[v]), "equal": s == b[v]})
    assert all(x["equal"] for x in incident)
    # lambda_e = nu_e / w; sum lambda = (17/16)/w <= 1 iff w >= 17/16.
    # b_v = w * sum_{e ni v} lambda_e, so y = sum_e lambda_e 1_e is a
    # convex combination (coeff sum <= 1) of edge indicators, hence in
    # down-closure conv{1_C : C clique} = QSTAB(C7)^circ.
    y_in_qstab = bool(w_ge_17_16 and all(x["equal"] for x in incident) and sum_nu == Fraction(17, 16))

    # ---- independent set I in C7 boxtimes C7 ---------------------------
    I = [(0, 2), (0, 5), (1, 0), (2, 2), (2, 4),
         (3, 6), (4, 1), (5, 3), (5, 5), (6, 0)]
    assert len(I) == len(set(I)) == 10
    bad_pairs = [list(map(list, (p, q)))
                 for p, q in combinations(I, 2) if strong_adjacent(p, q)]
    assert not bad_pairs
    weight = sum((b[u] * b[v] for u, v in I), Fraction(0))
    assert weight == Fraction(65, 64) and weight > 1
    breakdown = {
        "high_high_(3/4)*(3/4)": sum(1 for u, v in I if b[u] == Fraction(3, 4) and b[v] == Fraction(3, 4)),
        "high_low_(3/4)*(1/8)": sum(1 for u, v in I if (b[u] == Fraction(3, 4)) != (b[v] == Fraction(3, 4))),
        "low_low_(1/8)*(1/8)": sum(1 for u, v in I if b[u] == Fraction(1, 8) and b[v] == Fraction(1, 8)),
    }
    assert breakdown == {
        "high_high_(3/4)*(3/4)": 1,
        "high_low_(3/4)*(1/8)": 4,
        "low_low_(1/8)*(1/8)": 5,
    }

    # ---- b (x) b fails C(C7 x C7) --------------------------------------
    # QSTAB part: y = sum_e lambda_e 1_e => y (x) y = sum_{e,f} lambda_e
    # lambda_f 1_{e x f}, and e x f is a clique (K4) of C7 (x) C7; the
    # coefficient sum is (sum lambda)^2 <= 1.  w(C7 x C7) = w(C7)^2.
    product_qstab_membership = bool(y_in_qstab)
    product_stab_holds = bool(weight <= 1)
    assert product_qstab_membership and not product_stab_holds

    return {
        "candidate_under_test": "P2-W04-CLOSEDWALK-FCC",
        "definition_reproduced": {
            "N(G)": "I + A_G",
            "c_j(v,G)": "((N(G))^j)_{vv}",
            "w_v(G)": "c4(v,G)^3 * c5(v,G)^(-223/100); exponent -2.23 = -223/100",
            "QSTAB(G)^circ": "downward closure of conv{1_C : C clique of G}",
            "STAB(G)^circ": "{b >= 0 : sum_{v in I} b_v <= 1 for every independent set I of G}",
            "C(G)": "D_{w(G)} QSTAB(G)^circ cap STAB(G)^circ",
        },
        "p2_w04_scalar_reproduction": reproduced,
        "cj_multiplicativity_exact": {
            "j_tested": list(range(1, 9)),
            "all_exact": True,
            "pairs": mult_detail,
        },
        "exact_certificate": {
            "graph_pair": ["C7", "C7"],
            "product_graph": "C7 boxtimes C7",
            "b_assignment_by_vertex": b_by_v,
            "b_list": [str(x) for x in b],
            "w_C7_exact_expression": "19^3 / 51^(223/100)",
            "w_C7_float": w_float,
            "w_lower_bound_rational": "17/16",
            "w_lower_bound_integer_certificate": {
                "equivalence": "19^3 / 51^(223/100) >= 17/16  <=>  16^100 * 19^300 >= 17^100 * 51^223",
                "lhs_digits": len(str(lhs)),
                "rhs_digits": len(str(rhs)),
                "lhs_ge_rhs": bool(lhs >= rhs),
            },
            "stab_C7_check": {
                "all_independent_sets_checked": len(all_inds),
                "max_sum_over_independent_sets": str(stab_max),
                "holds": bool(stab_holds),
            },
            "qstab_C7_membership": {
                "nu_edge_weights": {f"{a}-{c}": str(val) for (a, c), val in nu.items()},
                "sum_nu": str(sum_nu),
                "sum_nu_le_w_iff_w_ge_17_over_16": bool(w_ge_17_16),
                "vertex_incident_sums_equal_b": incident,
                "lambda_e_equals_nu_e_over_w": True,
                "sum_lambda_leq_1": bool(w_ge_17_16),
                "conclusion": "y=b/w=sum_e lambda_e 1_e with lambda>=0, sum lambda<=1, so y in QSTAB(C7)^circ and b in D_w QSTAB(C7)^circ.",
                "holds": y_in_qstab,
            },
            "b_in_C_C7": bool(stab_holds and y_in_qstab),
            "independent_set_I": [list(p) for p in I],
            "independent_set_size": len(I),
            "pairs_checked": len(list(combinations(I, 2))),
            "adjacent_pairs_inside_I": len(bad_pairs),
            "I_is_independent": not bad_pairs,
            "weight_breakdown": breakdown,
            "violated_inequality": {
                "constraint": "STAB(C7 boxtimes C7)^circ on the independent set I",
                "lhs": "sum_{(u,v) in I} b_u b_v",
                "lhs_exact": str(weight),
                "lhs_float": float(weight),
                "rhs": "1",
                "excess": str(weight - 1),
                "violated": bool(weight > 1),
            },
            "product_qstab_polar_membership": {
                "w_C7xC7_equals_w_C7_squared": True,
                "y_tensor_y_is_convex_combination_of_clique_indicators_e_x_f": True,
                "coefficient_sum_equals_(sum_lambda)^2_leq_1": True,
                "holds": product_qstab_membership,
            },
            "b_tensor_b_in_C_C7xC7": bool(product_qstab_membership and product_stab_holds),
            "closure_C7_tensor_C7_subset_C_C7xC7": False,
            "closure_fails": True,
        },
        "reduced_condition": (
            "D_w QSTAB(G)^circ is tensor-closed whenever w is tensor-multiplicative "
            "(true here: N(G boxtimes H)=N(G) tensor N(H) gives c_j((u,v))=c_j(u)c_j(v) "
            "and w((u,v))=w(u)w(v)) and QSTAB^circ is tensor-closed (products of cliques "
            "are cliques). Hence C(G)(x)C(H) subseteq C(G boxtimes H) holds if and only if "
            "for all b in C(G), b' in C(H) and every independent set I of G boxtimes H, "
            "sum_{(u,v) in I} b_u b'_v <= 1. The certificate violates exactly this "
            "condition for G=H=C7, I the displayed 10-set."
        ),
        "status": "refuted",
        "notes": [
            "Finite exact counterexample; not a numerical claim and not a Theta(C7) bound.",
            "All coordinate/Fraction arithmetic is exact; the sole transcendental-looking step w>=17/16 is certified by an exact big-integer inequality.",
            "The closure failure already occurs on the gate graphs C7 and C7_sq=C7 boxtimes C7.",
            "The scalar gate equalities phi(C7 x C7)=phi(C7)^2 are unaffected; what fails is the vector-valued corner membership C(G)(x)C(H) subseteq C(G boxtimes H) needed for the Vrana spectral-point axioms.",
        ],
    }


def main() -> int:
    result = verify()
    sys.stdout.write(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
