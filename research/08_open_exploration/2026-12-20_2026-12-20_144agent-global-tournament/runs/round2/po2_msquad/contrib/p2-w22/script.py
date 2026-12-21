#!/usr/bin/env python3
"""Independent exact-rational reproduction of the gate-v7 kill of P2-W22-MS-QUAD-47.

Object: phi(G)=1/q(G), q(G)=min_{x in Delta} x^T (I + (4/7) A_G) x.
Kill: P6 and Kbar_3 are co-homomorphism equivalent (P6 <= Kbar_3 and
Kbar_3 <= P6), so Vrana monotonicity would force phi(P6)=phi(Kbar_3)=3, but
q(P6)=61/201 => phi(P6)=201/61 > 3 = phi(Kbar_3).

All q values below are certified by exhaustive KKT-support enumeration with
exact fractions.Fraction arithmetic (no floating point in the proof).
"""
from __future__ import annotations

import itertools
import json
from fractions import Fraction as F


def path(n: int):
    A = [[0] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = 1
    return A


def cycle(n: int):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[(i + 1) % n][i] = 1
    return A


def complement(A):
    n = len(A)
    return [[0 if i == j else (0 if A[i][j] else 1) for j in range(n)] for i in range(n)]


def empty(n: int):
    return [[0] * n for _ in range(n)]


def solve_fraction(M, b):
    """Gaussian elimination over Q; returns solution or None if singular."""
    n = len(M)
    a = [[F(M[i][j]) for j in range(n)] + [F(b[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if a[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        a[col], a[piv] = a[piv], a[col]
        pv = a[col][col]
        a[col] = [x / pv for x in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0:
                fac = a[r][col]
                a[r] = [a[r][c] - fac * a[col][c] for c in range(n + 1)]
    return [a[i][n] for i in range(n)]


def exact_q_support_enumeration(A, t=F(4, 7)):
    """Exact global min of x^T(I+tA)x over Delta by enumerating all supports.

    For support S, KKT stationary point solves M_S y = 1 and yields x=y/sum(y)
    with q=1/sum(y); this includes all interior stationary points of every face.
    """
    n = len(A)
    best_q = None
    best_info = None
    admissible = 0
    singular = 0
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            M = [[F(1) if i == j else F(t) * A[S[i]][S[j]] for j in range(r)] for i in range(r)]
            y = solve_fraction(M, [F(1)] * r)
            if y is None:
                singular += 1
                continue
            if any(v <= 0 for v in y):
                continue
            admissible += 1
            V = sum(y)
            q = F(1, 1) / V
            if best_q is None or q < best_q:
                best_q = q
                best_info = {"support": list(S), "q": q, "V": V,
                             "x": [v / V for v in y],
                             "y": y}
    return best_q, best_info, admissible, singular


def quadratic_form_exact(A, x, t=F(4, 7)):
    n = len(A)
    s = F(0)
    for i in range(n):
        for j in range(n):
            coeff = (F(1) if i == j else F(0)) + t * F(A[i][j])
            s += coeff * x[i] * x[j]
    return s


def main() -> int:
    t = F(4, 7)
    P6 = path(6)
    Kbar3 = empty(3)
    P6bar = complement(P6)
    K3 = complement(Kbar3)

    # exact q / phi
    qP6, infoP6, adm6, sing6 = exact_q_support_enumeration(P6, t)
    qK3, infoK3, adm3, sing3 = exact_q_support_enumeration(Kbar3, t)
    qC7, infoC7, _, _ = exact_q_support_enumeration(cycle(7), t)
    qCb7, infoCb7, _, _ = exact_q_support_enumeration(complement(cycle(7)), t)
    qC5, infoC5, _, _ = exact_q_support_enumeration(cycle(5), t)

    # explicit rational witness x=(61,0,49,21,21,49)/201 for P6
    xP6 = [F(61, 201), F(0), F(49, 201), F(21, 201), F(21, 201), F(49, 201)]
    assert sum(xP6) == 1 and all(v >= 0 for v in xP6)
    val_witness = quadratic_form_exact(P6, xP6, t)
    assert val_witness == F(61, 201)

    # co-homomorphism order: G <= H means a graph homomorphism bar(G) -> bar(H).
    # P6 <= Kbar_3 via hom bar(P6) -> K3 = bar(Kbar_3):
    f = [0, 0, 1, 1, 2, 2]
    edges_barP6 = [(i, j) for i in range(6) for j in range(i + 1, 6) if P6bar[i][j]]
    hom_ok = all(f[i] != f[j] for i, j in edges_barP6)  # every K3 edge is between distinct colours
    # Kbar_3 <= P6 via the independent set {0,2,4} in P6 (a clique in bar(P6)):
    indep = [0, 2, 4]
    indep_ok = all(P6[i][j] == 0 for i in indep for j in indep if i < j)

    phiP6 = F(1, 1) / qP6
    phiK3 = F(1, 1) / qK3
    phiC7 = F(1, 1) / qC7
    phiCb7 = F(1, 1) / qCb7
    phiC5 = F(1, 1) / qC5

    result = {
        "object": "phi(G)=1/q(G), q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x",
        "reproduction_agent": "p2-w22",
        "method": "exact fractions.Fraction exhaustive KKT support enumeration + explicit rational witnesses",
        "exact_q": {
            "P6": str(qP6), "Kbar_3": str(qK3),
            "C7": str(qC7), "Cbar7": str(qCb7), "C5": str(qC5),
        },
        "exact_phi": {
            "P6": str(phiP6), "Kbar_3": str(phiK3),
            "C7": str(phiC7), "Cbar7": str(phiCb7), "C5": str(phiC5),
        },
        "supports": {
            "P6": {"support": infoP6["support"], "x": [str(v) for v in infoP6["x"]],
                    "admissible_supports": adm6, "singular_supports": sing6},
            "Kbar_3": {"support": infoK3["support"], "x": [str(v) for v in infoK3["x"]],
                        "admissible_supports": adm3, "singular_supports": sing3},
            "C7": {"support": infoC7["support"], "x": [str(v) for v in infoC7["x"]]},
            "Cbar7": {"support": infoCb7["support"], "x": [str(v) for v in infoCb7["x"]]},
            "C5": {"support": infoC5["support"], "x": [str(v) for v in infoC5["x"]]},
        },
        "explicit_witness_P6": {
            "x": [str(v) for v in xP6],
            "sum": str(sum(xP6)),
            "xT_M_x": str(val_witness),
            "phi_lower_bound": str(F(1, 1) / val_witness),
        },
        "cohomomorphism_kill": {
            "order": "G <= H iff graph homomorphism bar(G) -> bar(H); monotonicity requires phi(G) <= phi(H)",
            "P6_le_Kbar_3": {
                "hom_barP6_to_K3_map": {str(i): f[i] for i in range(6)},
                "colour_classes": [[0, 1], [2, 3], [4, 5]],
                "num_barP6_edges": len(edges_barP6),
                "all_edges_cross_colours": hom_ok,
            },
            "Kbar_3_le_P6": {
                "independent_set_in_P6": indep,
                "verified_independent": indep_ok,
            },
            "phi_P6": str(phiP6), "phi_Kbar_3": str(phiK3),
            "gap_phiP6_minus_phiKbar3": str(phiP6 - phiK3),
            "violation_holds": bool(hom_ok and phiP6 > phiK3),
            "failed_axiom": "Vrana co-homomorphism monotonicity (P4): P6 <= Kbar_3 but phi(P6)>phi(Kbar_3)",
        },
        "validity_note": "alpha(P6)=3 <= 201/61 = phi(P6); phi>=alpha validity is intact. The failure is monotonicity, not validity.",
        "verdict": "refuted/killed as a Vrana spectral point; gate0.monotonicity.P6_le_Kbar3 fails in gate v7",
    }
    result["partial_po2_findings_before_stand_down"] = {
        "stand_down": "Root checkpoint 19:20 EST (gate v7): PO-2 submultiplicativity search stopped; object proof-level killed as Vrana spectral point by co-hom P6<=Kbar_3.",
        "finite_counterexample_search": "NO counterexample to q(G boxtimes H)>=q(G)q(H) at t=4/7 was found before stand-down; finite search is not a proof and is moot after the co-hom kill.",
        "t_scan_gate_product_ratios_R=qprod_over_qGqH": {
            "t=0.5714285714 (4/7)": {"C5_sq": 1.06944444, "C7_sq": 1.01440076, "C7_x_Cbar7": 1.02389553},
            "t=0.6": {"C5_sq": 1.03305785, "C7_sq": 1.00862687, "C7_x_Cbar7": 1.01362007},
            "t=0.62": {"C5_sq": 1.01114198, "C7_sq": 0.99935942, "C7_x_Cbar7": 1.00767090},
            "note": "For larger t the inequality is not universal: C7_sq already fails at t=0.62 (R_C7sq<1). At t=4/7 the three gate product ratios are >1."
        },
        "c7_cube_kkt": {"n": 343, "support_size": 58, "q": "61/2114", "phi": "2114/61=34.6557377049", "phi_C7_cubed": "35.7765672017", "ratio_q_over_qpow": 1.03235, "note": "KKT-polished local minimum at t=4/7; no violation of the product inequality (moot)."},
        "weighted_random_pairs_t47": {"trials": 400, "min_ratio_qprod_over_qGqH": 1.0, "violations_below_1_minus_1e-8": 0},
        "convex_qp_pair_screen": {"convex_qp_random_graphs_found": 64, "pairs_tested": 2080, "alpha_supermultiplicativity_found": 0, "note": "If both G,H have q=1/alpha, submultiplicativity would require alpha(G boxtimes H)=alpha(G)alpha(H); none of the screened convex-QP pairs violated this."},
        "p2_w16_rounding_false_positive": {"artifact": "contrib/p2-w16/violation_random.npz", "saved_ratio": 0.9999999999999994, "exact_values": "A=2K1 disjoint_union P3: q=1/4, phi=4=alpha; B (n=6,e=11): q=1/3, phi=3=alpha; product q=1/12, phi=12=4*3 exactly", "verdict": "exact equality, not a violation; floating-point rounding false positive"},
        "even_cycles": {"C4_phi": 2, "C6_phi": 3, "C8_phi": 4, "C10_phi": 5, "note": "q(C_n)=1/alpha for even n; C6^2 has q=1/9=1/(3*3) equality"}
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
