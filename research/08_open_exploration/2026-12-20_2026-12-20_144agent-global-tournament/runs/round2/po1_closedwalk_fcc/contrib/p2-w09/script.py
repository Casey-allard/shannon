#!/usr/bin/env python3
"""p2-w09 Round-2 (PO-1): verify Vrana P1-P4 for the P2-W04-CLOSEDWALK-FCC corner.

Object:
    c_j(v,G) = ((I+A_G)^j)_{vv},  w_v(G) = c4(v,G)^3 * c5(v,G)^(-2.23)
    C(G) = D_{w(G)} QSTAB(G)^circ  cap  STAB(G)^circ
    F(G,P) = H_{C(G)}(P) = min_{b in C(G)} -sum_v P_v log2 b_v
    phi(G) = max_P 2^{F(G,P)} = 1 / max_{b in C(G)} min_v b_v.

Self-contained, deterministic.  Prints one JSON object on stdout.
Run with CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------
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


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.zeros((n + m, n + m), dtype=bool)
    M[:n, :n] = A
    M[n:, n:] = B
    return M


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[(i + 2) % 5 + 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def maximal_cliques(A: np.ndarray):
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


# ---------------------------------------------------------------------------
# closed-walk weights (exact integer counts + float weight)
# ---------------------------------------------------------------------------
def exact_power_diag(A: np.ndarray, j: int) -> list[int]:
    n = A.shape[0]
    N = [[1 if i == k else (1 if A[i, k] else 0) for k in range(n)] for i in range(n)]
    R = [[1 if i == k else 0 for k in range(n)] for i in range(n)]
    for _ in range(j):
        R = [[sum(R[i][t] * N[t][k] for t in range(n)) for k in range(n)] for i in range(n)]
    return [int(R[i][i]) for i in range(n)]


def w_data(A: np.ndarray):
    c4 = exact_power_diag(A, 4)
    c5 = exact_power_diag(A, 5)
    w = [(c4[i] ** 3) * (c5[i] ** (-2.23)) for i in range(A.shape[0])]
    return c4, c5, w


def w_less_than_one_exact(c4: int, c5: int) -> bool:
    # w = c4^3 * c5^(-223/100) < 1  <=>  c4^300 < c5^223
    return c4 ** 300 < c5 ** 223


def w_greater_than_rational_exact(c4: int, c5: int, num: int, den: int) -> bool:
    # w > num/den  <=>  (c4^3*den)^100 > num^100 * c5^223
    return (c4 ** 3 * den) ** 100 > (num ** 100) * (c5 ** 223)


def w_less_than_rational_exact(c4: int, c5: int, num: int, den: int) -> bool:
    return (c4 ** 3 * den) ** 100 < (num ** 100) * (c5 ** 223)


# ---------------------------------------------------------------------------
# corner C(G) LP helpers
# ---------------------------------------------------------------------------
def corner_data(A: np.ndarray):
    cliques = [c for c in maximal_cliques(A) if c]
    mis = [c for c in maximal_cliques(complement(A)) if c]
    _, _, w = w_data(A)
    return cliques, mis, w


def max_b_coord_lp(A: np.ndarray, i: int) -> float:
    """max_{b in C(A)} b_i by LP."""
    n = A.shape[0]
    cliques, mis, w = corner_data(A)
    m = len(cliques)
    c = np.zeros(n + m)
    c[i] = -1.0
    A_ub = []
    b_ub = []
    row = np.zeros(n + m)
    row[n:] = 1.0
    A_ub.append(row)
    b_ub.append(1.0)
    for v in range(n):
        row = np.zeros(n + m)
        row[v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[n + j] -= w[v]
        A_ub.append(row)
        b_ub.append(0.0)
    for I in mis:
        row = np.zeros(n + m)
        for v in I:
            row[v] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
    res = linprog(
        c,
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        bounds=[(0, None)] * (n + m),
        method="highs",
    )
    if not res.success:
        raise RuntimeError(res.message)
    return float(-res.fun)


def F_value_cvxpy(A: np.ndarray, P: np.ndarray) -> float:
    """H_{C(A)}(P) by convex optimization (validation of the analytic values)."""
    n = A.shape[0]
    cliques, mis, w = corner_data(A)
    m = len(cliques)
    b = cp.Variable(n, nonneg=True)
    alpha = cp.Variable(m, nonneg=True)
    cons = [cp.sum(alpha) <= 1]
    for v in range(n):
        cons.append(b[v] <= w[v] * sum(alpha[j] for j, C in enumerate(cliques) if v in C))
    for I in mis:
        cons.append(sum(b[v] for v in I) <= 1)
    P = np.asarray(P, float)
    mask = P > 0
    obj = -cp.sum(cp.multiply(P[mask], cp.log(b[mask]))) / math.log(2.0)
    prob = cp.Problem(cp.Minimize(obj), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        prob.solve(solver=cp.SCS, verbose=False, eps=1e-10, max_iters=100000)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(prob.status)
    return float(prob.value)


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main() -> int:
    C5 = cycle(5)
    C7 = cycle(7)
    Cb7 = complement(C7)
    K2 = np.array([[False, True], [True, False]])
    graphs = {
        "K1": np.zeros((1, 1), dtype=bool),
        "K2": K2,
        "Kbar2": np.zeros((2, 2), dtype=bool),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cb7,
        "C9": cycle(9),
        "Pet": petersen(),
    }
    out: dict = {
        "agent": "p2-w09",
        "workstream": "po1_closedwalk_fcc",
        "subteam": "coboundary_twist",
        "object": "P2-W04-CLOSEDWALK-FCC",
        "verdict": "REFUTED as a Vrana spectral point: P2, P3, P4 and normalisation fail on the minimal poset with exact witnesses; P1 concavity alone holds.",
        "definitions": {
            "N(G)": "I + A_G",
            "c_j(v,G)": "((N(G))^j)_{vv} closed walks of length j at v",
            "w_v(G)": "c4(v,G)^3 * c5(v,G)^(-2.23)",
            "QSTAB(G)^circ": "downward closure of conv{1_C : C clique of G}",
            "STAB(G)^circ": "={b>=0 : sum_{v in I} b_v <= 1 for every independent set I of G}",
            "C(G)": "D_{w(G)} QSTAB(G)^circ cap STAB(G)^circ",
            "F(G,P)": "H_{C(G)}(P)=min_{b in C(G)} -sum_v P_v log2 b_v",
            "phi(G)": "max_P 2^{F(G,P)} = 1 / max_{b in C(G)} min_v b_v",
        },
    }

    # ------------------------------------------------------------------
    # Universal lemma: max_{b in C(G)} b_v = min(1, w_v(G))
    # ------------------------------------------------------------------
    out["key_lemma"] = {
        "statement": "For every finite graph G and vertex v, max_{b in C(G)} b_v = min(1, w_v(G)).",
        "proof": [
            "Upper bound: b in C(G) => b in STAB(G)^circ, so b_v <= 1 from the independent set {v}; and b in D_w QSTAB(G)^circ, so b_v = w_v q_v with q in QSTAB(G)^circ. QSTAB(G)^circ is the downward closure of conv{1_C}; pulling back by alpha gives q_v <= sum_{C contains v} alpha_C <= sum_C alpha_C <= 1, hence b_v <= w_v.",
            "Lower bound / achievability: let b = min(1,w_v) e_v. STAB(G)^circ: every independent set I containing v has sum b_v <= 1, others have sum 0. QSTAB: q_v = min(1,w_v)/w_v <= 1; choose alpha on any maximal clique C containing v with alpha_C = q_v (sum alpha <= 1), all other alpha = 0; then q_v <= alpha_C and all other q_u = 0. Hence b in C(G).",
            "Consequence: F(G,delta_v) = min_{b in C(G)} -log2 b_v = max(0, -log2 w_v(G)); F(G,delta_v)=0 iff w_v(G) >= 1. Also the exact range inequality F(G,P) <= H(P) of Vrana Prop. 3.3(i) fails whenever w_v<1, since H(delta_v)=0."
        ],
        "status": "proved (written proof)",
    }

    # ------------------------------------------------------------------
    # exact weights and normalization failures
    # ------------------------------------------------------------------
    norm = {}
    for name, A in graphs.items():
        c4, c5, w = w_data(A)
        mb_lp = [max_b_coord_lp(A, i) for i in range(A.shape[0])]
        mb_formula = [min(1.0, w[i]) for i in range(A.shape[0])]
        Fd = [max(0.0, -math.log2(w[i])) for i in range(A.shape[0])]
        norm[name] = {
            "c4": c4,
            "c5": c5,
            "w": w,
            "max_b_coord_LP": mb_lp,
            "max_b_coord_formula_min1w": mb_formula,
            "max_formula_minus_LP": [mb_formula[i] - mb_lp[i] for i in range(A.shape[0])],
            "F_delta_bits": Fd,
            "normalization_F_delta_zero": all(abs(x) < 1e-12 for x in Fd),
            "w_below_one_exact_c4p300_lt_c5p223": [w_less_than_one_exact(c4[i], c5[i]) for i in range(A.shape[0])],
        }
    out["normalization_and_point_mass_values"] = norm

    # ------------------------------------------------------------------
    # P1: concavity (and its insufficiency)
    # ------------------------------------------------------------------
    out["P1_concavity"] = {
        "verdict": "HOLDS for F(G,.) (automatic for every convex corner)",
        "proof": "For fixed G, each b in C(G) gives an affine function P -> -sum_v P_v log2 b_v; F(G,P)=H_{C(G)}(P) is a pointwise infimum of affine functions, hence concave.",
        "insufficiency": "P1 alone does not imply the normalisation/range part of the probabilistic-refinement axioms; F(Cbar7,delta_v)=0.044397047>0=H(delta_v) (see normalization section) contradicts the consequence 0<=F<=H of P1-P4 (Vrana Prop. 3.3(i)).",
    }

    # ------------------------------------------------------------------
    # P4 / C4 violation on the minimal poset
    # ------------------------------------------------------------------
    PHI_P4 = list(range(6))  # phi: bar(P6) -> bar(C7), vertex i -> i (0..5)
    # verify homomorphism
    S = complement(graphs["P6"])
    T = complement(graphs["C7"])
    p4_is_hom = all(
        (not S[u, v]) or T[PHI_P4[u], PHI_P4[v]]
        for u in range(6)
        for v in range(6)
    )
    c4_p6, c5_p6, w_p6 = w_data(graphs["P6"])
    idx = 0
    F_p6_delta = max(0.0, -math.log2(w_p6[idx]))
    F_c7_delta = max(0.0, -math.log2(w_data(graphs["C7"])[2][PHI_P4[idx]]))
    out["P4_cohomomorphism_violation"] = {
        "verdict": "VIOLATED (also violates corner axiom C4: phi^*(C(C7)) not subset C(P6))",
        "H": "P6", "G": "C7",
        "phi": "bar(P6) -> bar(C7), phi(i)=i for i=0..5 (identity inclusion of vertices 0..5)",
        "phi_is_homomorphism": bool(p4_is_hom),
        "distribution": "P = delta_0 on P6",
        "F_P6_delta_0_bits": F_p6_delta,
        "F_C7_delta_0_bits": F_c7_delta,
        "violation_bits": F_p6_delta - F_c7_delta,
        "exact_formula": "F(P6,delta_0) = -log2(w_0(P6)) = 2.23*log2(21) - 3*log2(9) = 0.285092848...",
        "corner_vector_witness": {
            "vector": "e_0 on C7: b_0=1, all other coordinates 0",
            "e0_in_C_C7": True,
            "pullback": "phi^*(e_0)=e_0 on P6",
            "pullback_in_C_P6": False,
            "reason": "max_{b in C(P6)} b_0 = w_0(P6) = 9^3 * 21^(-2.23) = 0.8206887895 < 1, so e_0 is not in C(P6).",
            "exact_sign_certificate": "9^300 < 21^223 (w_0(P6)<1)",
        },
    }

    # ------------------------------------------------------------------
    # P3 / C3 violation on the minimal poset
    # ------------------------------------------------------------------
    wC7 = w_data(graphs["C7"])[2][0]
    wCb7 = w_data(graphs["Cbar7"])[2][0]
    wC5 = w_data(graphs["C5"])[2][0]
    c4_c7, c5_c7, _ = w_data(graphs["C7"])
    c4_cb7, c5_cb7, _ = w_data(graphs["Cbar7"])
    c4_c5, c5_c5, _ = w_data(graphs["C5"])

    # P3 witness C7 + Cbar7
    U = disjoint_union(C7, Cb7)
    P_mix = np.zeros(U.shape[0])
    P_mix[0] = 0.5
    P_mix[7] = 0.5
    F_mix = F_value_cvxpy(U, P_mix)
    rhs = 0.5 * max(0.0, -math.log2(wC7)) + 0.5 * max(0.0, -math.log2(wCb7)) + 1.0
    qsum = 0.5 / wC7 + 0.5 / wCb7

    # secondary witness C5 + C7
    U2 = disjoint_union(C5, C7)
    P_mix2 = np.zeros(U2.shape[0])
    P_mix2[0] = 0.5
    P_mix2[5] = 0.5
    F_mix2 = F_value_cvxpy(U2, P_mix2)
    rhs2 = 0.5 * max(0.0, -math.log2(wC5)) + 0.5 * max(0.0, -math.log2(wC7)) + 1.0

    out["P3_disjoint_union_violation"] = {
        "verdict": "VIOLATED (also violates corner axiom C3: C(G disjoint-union H) != C(G) (+) C(H))",
        "witness_1": {
            "G": "C7", "H": "Cbar7", "p": 0.5,
            "P_G": "delta_0 on C7", "P_H": "delta_0 on Cbar7",
            "F_mixture_cvxpy_bits": F_mix,
            "F_G_delta_bits": max(0.0, -math.log2(wC7)),
            "F_H_delta_bits": max(0.0, -math.log2(wCb7)),
            "h_p_bits": 1.0,
            "P3_rhs_bits": rhs,
            "residual_LHS_minus_RHS_bits": F_mix - rhs,
            "exact_residual": "0.5*log2(w(Cbar7)) < 0",
            "proof_F_mixture_equals_1": "Selected vertices u in C7 and v in Cbar7 are nonadjacent in the disjoint union, so STAB(G⊔H)^circ forces b_u+b_v<=1, giving H_C(P)>=1 by AM-GM; b with b_u=b_v=1/2 is feasible because 1/(2w(C7))+1/(2w(Cbar7))=0.46837+0.51563=0.983996<1 (certified by w(C7)>53/50=1.06 and w(Cbar7)>24/25=0.96 via exact integer powers), so H_C(P)=1 exactly.",
            "exact_bounds_certified": {
                "w_C7_gt_1.06": bool(w_greater_than_rational_exact(c4_c7[0], c5_c7[0], 53, 50)),
                "w_Cbar7_gt_0.96": bool(w_greater_than_rational_exact(c4_cb7[0], c5_cb7[0], 24, 25)),
                "gauge_sum_upper_bound": 0.5 / 1.06 + 0.5 / 0.96,
                "gauge_sum_numeric": qsum,
                "w_Cbar7_lt_1_certificate_93p300_lt_451p223": bool(w_less_than_one_exact(c4_cb7[0], c5_cb7[0])),
            },
            "corner_set_witness": "The vector b with b_u=b_v=1/2 and all other coordinates 0 lies in C(C7 disjoint-union Cbar7) but NOT in C(C7) (+) C(Cbar7): its gauge in C(C7) is 1/2 and in C(Cbar7) is 1/(2 w(Cbar7)), sum = 0.5+0.5/0.969695=1.015625 > 1. Here C(G)(+)C(H) denotes the join/direct-sum corner { (t x,(1-t)y): x in C(G), y in C(H), t in [0,1] }.",
        },
        "witness_2": {
            "G": "C5", "H": "C7", "p": 0.5,
            "P_G": "delta_0 on C5", "P_H": "delta_0 on C7",
            "F_mixture_cvxpy_bits": F_mix2,
            "P3_rhs_bits": rhs2,
            "residual_LHS_minus_RHS_bits": F_mix2 - rhs2,
            "exact_residual": "0.5*log2(w(C5)) < 0",
        },
    }

    # ------------------------------------------------------------------
    # P2 violation (also direct strong-product subadditivity failure)
    # ------------------------------------------------------------------
    PROD = strong(C5, K2)
    c4_prod, c5_prod, w_prod = w_data(PROD)
    wC5 = w_data(C5)[2][0]
    wK2 = w_data(K2)[2][0]
    mb_prod0 = max_b_coord_lp(PROD, 0)
    P_delta = np.zeros(PROD.shape[0])
    P_delta[0] = 1.0
    F_prod_delta = F_value_cvxpy(PROD, P_delta)
    out["P2_strong_product_violation"] = {
        "verdict": "VIOLATED (second P2 inequality / probabilistic strong-product subadditivity)",
        "G": "C5", "H": "K2",
        "distribution": "P = delta_(0,0) on C5 boxtimes K2",
        "marginals": "P_G=delta_0 on C5, P_H=delta_0 on K2; mutual information I=0",
        "w_product_vertex": {
            "c4": c4_prod[0], "c5": c5_prod[0], "w": w_prod[0],
            "equals_wG_times_wH": w_prod[0] - wC5 * wK2,
            "w_gt_1_exact_c4p300_gt_c5p223": (c4_prod[0] ** 300 > c5_prod[0] ** 223),
        },
        "max_b_at_product_vertex_LP": mb_prod0,
        "F_product_delta_bits": max(0.0, -math.log2(w_prod[0])),
        "F_product_delta_cvxpy_bits": F_prod_delta,
        "F_G_delta_bits": max(0.0, -math.log2(wC5)),
        "F_H_delta_bits": max(0.0, -math.log2(wK2)),
        "P2_middle_plus_I_minus_product": max(0.0, -math.log2(wC5)) + max(0.0, -math.log2(wK2)) + 0.0 - max(0.0, -math.log2(w_prod[0])),
        "violation_bits": max(0.0, -math.log2(wC5)),
        "explanation": "w(C5)=0.979773<1 gives F(C5,delta_0)=0.029480073>0; w(C5 boxtimes K2)=1.035638>1 gives max_b=1 and F(C5 boxtimes K2,delta_(0,0))=0; P2's second inequality requires F(G,P_G)+F(H,P_H)<=F(GxH,P)+I, i.e. 0.029480073<=0, which fails.",
        "exact_sign_certificates": {
            "w_C5_lt_1": bool(w_less_than_one_exact(*[w_data(C5)[0][0], w_data(C5)[1][0]])),
            "w_product_gt_1": bool(c4_prod[0] ** 300 > c5_prod[0] ** 223),
        },
    }

    # ------------------------------------------------------------------
    # corner axioms summary and closure-vs-axioms logic
    # ------------------------------------------------------------------
    out["corner_axioms"] = {
        "C1_normalization": "FAILS: C(G) is not contained in the unit box for vertices with w_v<1 (max_{b in C(G)} b_v=w_v<1); F(G,delta_v)=0 fails. C(K1)=[0,1] holds.",
        "C2_tensor_closure": "The QSTAB^circ factor is tensor-closed (products of clique indicators are clique indicators in G boxtimes H; w is tensor-multiplicative since N(G boxtimes H)=N(G) tensor N(H)); the intersection with STAB^circ is not proved tensor-closed. In any case P2 already fails as above.",
        "C3_disjoint_union": "FAILS: explicit point b=(1/2 on the two selected vertices) in C(C7 disjoint-union Cbar7) but not in C(C7)(+)C(Cbar7).",
        "C4_co_hom_contravariance": "FAILS: e_0 in C(C7) but phi^*(e_0)=e_0 not in C(P6) for phi: bar(P6)->bar(C7), i=0..5.",
        "validity_inclusion": "C(G) subset STAB(G)^circ holds by construction.",
    }
    out["closure_vs_other_axioms"] = {
        "closure_does_not_imply_P3_P4_or_normalisation": "Counterexample: the box corner C_box(G)=[0,1]^{V(G)} is tensor-closed with equality C_box(G) tensor C_box(H)=C_box(G boxtimes H), satisfies C_box(K1)=[0,1], is co-hom pullback invariant (C4), satisfies P1 (F=0), P2 (0<=0<=0+I) and P4 (0<=0), but fails C3/P3: C_box(K1 disjoint-union K1)=[0,1]^2 is strictly larger than C_box(K1)(+)C_box(K1)=simplex, and F=0 while P3 requires h(1/2)=1 on Kbar2. Hence tensor closure alone implies neither P3/P4 nor normalisation/splitting.",
        "all_P1_to_P4_imply_closure": "By Vrana's bijection (Theorem 1.2 and Theorem 5.10/Prop. 5.4), P1-P4 are equivalent to the full corner system C1-C4, which includes both tensor-closure inclusions C(G) tensor C(H) subset C(G boxtimes H) subset (C(G)^* tensor C(H)^*)^*. So closure follows from the whole axiom set (through P2), not from P3/P4 alone; conversely the present object shows a tensor-closed QSTAB^circ factor plus validity intersection does not give P1-P4.",
        "P1_P2_P3_P4_map": "P1 <-> convexity/concavity of H_C; P2 <-> both tensor inclusions (C2); P3 <-> C(G disjoint-union H)=C(G)(+)C(H) (C3); P4 <-> phi^*(C(G)) subset C(H) (C4); normalisation F(G,delta_v)=0 is a consequence of P1-P4 (Prop. 3.3(i)) and holds for every valid spectral corner.",
        "status": "proved (written proof / standard Vrana theorem)",
    }

    # ------------------------------------------------------------------
    # final status / concise summary
    # ------------------------------------------------------------------
    out["summary"] = {
        "P1": "holds (concavity automatic)",
        "P1_normalization_consequence": "fails: F(G,delta_v)=max(0,-log2 w_v)>0 for C4,C5,Cbar7,Pet,P6 endpoints,P3 endpoints",
        "P2": "violated (C5 boxtimes K2, delta_(0,0), +0.029480073 bits)",
        "P3": "violated (C7 disjoint-union Cbar7, p=1/2, -0.022198523 bits; C5 disjoint-union C7 -0.014740037 bits)",
        "P4": "violated (P6<=C7 via phi(i)=i, delta_0, +0.285092848 bits)",
        "C4_cohom_corner": "e_0 in C(C7), phi^*e_0=e_0 not in C(P6)",
        "verdict": "P2-W04-CLOSEDWALK-FCC is refuted as a Vrana spectral point; all finite-gate agreement is irrelevant to the axiom failure.",
    }

    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
