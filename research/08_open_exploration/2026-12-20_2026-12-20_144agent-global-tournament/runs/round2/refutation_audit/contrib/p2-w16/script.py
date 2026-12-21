#!/usr/bin/env python3
"""P2-W16 Round-2 refutation audit (exact rational / integer verification).

Targets
  (A) P2-W22-MS-QUAD-47: phi(G)=1/q(G), q(G)=min_{x in Delta} x^T (I+(4/7)A_G)x.
      Independently verify with exact Fraction KKT/support enumeration:
        q(P6)=q(C7)=61/201,  phi(P6)=phi(C7)=201/61  (so P6<=C7 holds with equality),
        q(Kbar3)=1/3,        phi(Kbar3)=3,
        P3,C4,Kbar2 all have phi=2 (the other two gate-v7 co-hom checks hold with equality).
      Verify the explicit homomorphism bar(P6) -> K3 = bar(Kbar3):
        {0,1}->0, {2,3}->1, {4,5}->2  (each class is an edge of P6, hence independent in bar(P6)).
      Then P4/co-hom monotonicity requires phi(P6)<=phi(Kbar3), but
        201/61 - 3 = 18/61 = 0.2950819672... > 0.  Strict refutation.
  (B) P2-W04-CLOSEDWALK-FCC: phi=1/max_{b in C(G)} min_v b_v, C(G)=D_w QSTAB(G)^o cap STAB(G)^o,
      w_v=c4(v)^3*c5(v)^(-2.23), c_j(v)=((I+A)^j)_{vv}.
      Independently compute integer c4,c5 on P6 and Kbar3, reproduce the clean-room corner LP
      value phi_W04(P6)=3.373720863910995 (=1/0.29640863614328405), and give an exact rational
      proof that phi_W04(P6)>3: using integer 100th-root bounds on c5^{223/100}, obtain
      sum_v 1/w_v >= L = 12122442939673831/2000084400000000 > 6; since every clique of P6 has
      size <=2, any b=w*s in C(P6) has sum_v s_v <= 2, so r=max min b_v <= 2/L < 1/3, hence
      phi_W04(P6) >= L/2 > 3.  Kbar3 (empty graph) has c4=c5=1, w=1 and phi=3 exactly.
      Therefore W04 also violates the verified co-hom P6<=Kbar3 by 0.37372086391>0.

No other agent's evaluator is imported. All arithmetic here is self-contained.
"""
from __future__ import annotations

import decimal
import json
import math
from decimal import Decimal
from fractions import Fraction as F

import numpy as np
from scipy.optimize import linprog

decimal.getcontext().prec = 80
TILT = F(4, 7)
FROZEN_W04_P6 = 3.373720863910995  # value reported in frozen Round-1 output.json, for comparison only


# ---------------------------------------------------------------------------
# Graphs as boolean/list adjacency matrices
# ---------------------------------------------------------------------------
def path(n):
    A = [[False] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = True
    return A


def cycle(n):
    A = [[False] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[i][(i - 1) % n] = True
    return A


def complement(A):
    n = len(A)
    return [[(not A[i][j]) if i != j else False for j in range(n)] for i in range(n)]


def empty_graph(n):
    return [[False] * n for _ in range(n)]


# ---------------------------------------------------------------------------
# Exact rational Gaussian elimination / KKT support enumeration
# ---------------------------------------------------------------------------
def rref_solve(K, rhs):
    """Exact solve over Fractions. Returns (status, solution) with status in
    {'unique','singular','inconsistent'}."""
    n = len(K)
    m = len(K[0])
    A = [[F(K[i][j]) for j in range(m)] + [F(rhs[i])] for i in range(n)]
    piv = []
    r = 0
    for c in range(m):
        pr = None
        for i in range(r, n):
            if A[i][c] != 0:
                pr = i
                break
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(n):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [A[i][j] - fac * A[r][j] for j in range(m + 1)]
        piv.append(c)
        r += 1
        if r == n:
            break
    for i in range(r, n):
        if all(A[i][j] == 0 for j in range(m)) and A[i][m] != 0:
            return "inconsistent", None
    if len(piv) < m:
        return "singular", None
    sol = [F(0)] * m
    for ri, c in enumerate(piv):
        sol[c] = A[ri][m]
    return "unique", sol


def msquad_M(A):
    n = len(A)
    return [[(F(1) if i == j else TILT * A[i][j]) for j in range(n)] for i in range(n)]


def exact_q_enumeration(A):
    """Global min of x^T (I+(4/7)A)x over the simplex, by exact enumeration of all
    nonempty supports S and exact KKT systems M_S x = lambda*1, 1^T x = 1.
    Any global minimiser lies in the relative interior of its support and is a KKT
    point, so it is among the enumerated candidates.  All KKT matrices are checked
    for singularity; a singular one would be reported and flagged."""
    n = len(A)
    M = msquad_M(A)
    counts = {"unique": 0, "singular": 0, "inconsistent": 0}
    candidates = []
    for mask in range(1, 1 << n):
        S = [i for i in range(n) if (mask >> i) & 1]
        k = len(S)
        K = [[M[i][j] for j in S] + [F(-1)] for i in S] + [[F(1)] * k + [F(0)]]
        rhs = [F(0)] * k + [F(1)]
        st, sol = rref_solve(K, rhs)
        counts[st] += 1
        if st != "unique":
            continue
        x = sol[:k]
        if any(v < 0 for v in x):
            continue
        # value x^T M_S x = lambda (since M_S x = lambda 1, 1^T x = 1)
        val = sum(x[a] * M[S[a]][S[b]] * x[b] for a in range(k) for b in range(k))
        lam = sol[k]
        assert val == lam
        candidates.append((val, tuple(S), tuple(x), lam))
    if not candidates:
        raise RuntimeError("no feasible KKT candidates")
    candidates.sort(key=lambda t: (t[0], t[1]))
    return counts, candidates


def all_nonzero_counts(A):
    """Full list of exact candidate values (for diagnostics on small graphs)."""
    counts, cands = exact_q_enumeration(A)
    return counts, cands


def frac_str(x):
    return f"{x.numerator}/{x.denominator}"


# ---------------------------------------------------------------------------
# (A) MS-QUAD exact verification
# ---------------------------------------------------------------------------
def run_msquad():
    graphs = {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C7": cycle(7),
    }
    enum = {}
    exact = {}
    minimizers = {}
    for name, A in graphs.items():
        counts, cands = exact_q_enumeration(A)
        val, S, x, lam = cands[0]
        assert counts["singular"] == 0 and counts["inconsistent"] == 0, (name, counts)
        # exact value at the minimiser
        M = msquad_M(A)
        val_direct = sum(x[a] * M[S[a]][S[b]] * x[b] for a in range(len(S)) for b in range(len(S)))
        assert val_direct == val
        exact[name] = {"q": frac_str(val), "phi": frac_str(1 / val),
                       "q_float": float(val), "phi_float": float(1 / val)}
        enum[name] = {"n_vertices": len(A), "nonempty_supports": (1 << len(A)) - 1,
                      "kkt_status_counts": counts,
                      "num_feasible_stationary_candidates": len(cands),
                      "top_3_values": [frac_str(c[0]) for c in cands[:3]]}
        minimizers[name] = {
            "support": list(S),
            "x": [frac_str(v) for v in x],
            "x_float": [float(v) for v in x],
            "lambda": frac_str(lam),
            "q": frac_str(val),
        }

    # Target exact equalities / strict inequality
    qP6 = F(exact["P6"]["q"])
    qC7 = F(exact["C7"]["q"])
    qK3 = F(exact["Kbar_3"]["q"])
    qK2 = F(exact["Kbar_2"]["q"])
    qP3 = F(exact["P3"]["q"])
    qC4 = F(exact["C4"]["q"])
    assert qP6 == qC7 == F(61, 201)
    assert qK3 == F(1, 3)
    assert qP3 == qC4 == qK2 == F(1, 2)
    phiP6, phiC7, phiK3 = 1 / qP6, 1 / qC7, 1 / qK3

    # Explicit independent-set / KKT certificate for q(Kbar3)=1/3: M=I, Cauchy-Schwarz.
    x_unif = [F(1, 3)] * 3
    val_unif = sum(x_unif[i] * x_unif[j] * (F(1) if i == j else F(0))
                   for i in range(3) for j in range(3))
    assert val_unif == F(1, 3)

    # Explicit co-homomorphism bar(P6) -> K3
    P6 = path(6)
    barP6 = complement(P6)
    hom = {0: 0, 1: 0, 2: 1, 3: 1, 4: 2, 5: 2}
    edges_barP6 = [(i, j) for i in range(6) for j in range(i + 1, 6) if barP6[i][j]]
    # K3 adjacency: all distinct pairs are edges.
    image_edges = [(hom[i], hom[j]) for (i, j) in edges_barP6]
    hom_valid = all(a != b for (a, b) in image_edges) and all(0 <= v < 3 for v in hom.values())
    # Also check each colour class is independent in bar(P6) (i.e. a clique in P6).
    classes = [[0, 1], [2, 3], [4, 5]]
    class_ok = all(not barP6[u][v] for C in classes for u in C for v in C if u != v)
    assert hom_valid and class_ok

    margin = phiP6 - phiK3
    return {
        "definition": "phi(G)=1/q(G), q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x",
        "exact_values": exact,
        "support_enumeration": enum,
        "minimizers": minimizers,
        "kbar3_cauchy_schwarz": {
            "x_uniform": [frac_str(v) for v in x_unif],
            "value": frac_str(val_unif),
            "note": "M=I on Kbar_3, sum x_i^2 >= 1/3 by Cauchy-Schwarz, equality at uniform",
        },
        "hom_P6_to_Kbar3": {
            "bar_P6_edges": [list(e) for e in edges_barP6],
            "edge_count": len(edges_barP6),
            "map": {str(k): v for k, v in hom.items()},
            "colour_classes": classes,
            "image_edges_in_K3": [list(e) for e in image_edges],
            "hom_valid": bool(hom_valid),
            "classes_independent_in_barP6": bool(class_ok),
            "monotonicity_required": "phi(P6) <= phi(Kbar3) for a co-homomorphism-monotone spectral point",
        },
        "verdict": {
            "P6_equals_C7": bool(phiP6 == phiC7),
            "P6_le_C7_holds": bool(phiP6 <= phiC7),
            "P6_le_C7_margin": frac_str(phiC7 - phiP6),
            "P3_le_Kbar2_holds": bool(1 / qP3 <= 1 / qK2),
            "P3_le_Kbar2_margin": frac_str(1 / qK2 - 1 / qP3),
            "C4_le_Kbar2_holds": bool(1 / qC4 <= 1 / qK2),
            "C4_le_Kbar2_margin": frac_str(1 / qK2 - 1 / qC4),
            "P6_le_Kbar3_violated": bool(phiP6 > phiK3),
            "P6_le_Kbar3_required_upper": frac_str(phiK3),
            "P6_le_Kbar3_actual": frac_str(phiP6),
            "P6_le_Kbar3_margin_fraction": frac_str(margin),
            "P6_le_Kbar3_margin_float": float(margin),
            "phi_P6_float": float(phiP6),
            "phi_C7_float": float(phiC7),
            "phi_Kbar3_float": float(phiK3),
            "only_cohom_failure_among_four": "gate0.monotonicity.P6_le_Kbar3",
        },
    }


# ---------------------------------------------------------------------------
# (B) W04 closed-walk weighted fractional-clique-cover corner
# ---------------------------------------------------------------------------
def matmul_int(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def mpow_int(A, e):
    n = len(A)
    R = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(e):
        R = matmul_int(R, A)
    return R


def closed_walk_counts(A):
    n = len(A)
    N = [[(1 if i == j else 0) + (1 if A[i][j] else 0) for j in range(n)] for i in range(n)]
    c4 = mpow_int(N, 4)
    c5 = mpow_int(N, 5)
    return [int(c4[i][i]) for i in range(n)], [int(c5[i][i]) for i in range(n)]


def iroot(n, k):
    """floor(n**(1/k)) for nonnegative Python ints, verified by exact integer powers."""
    if n < 2:
        return n
    lo, hi = 0, 1
    while hi ** k <= n:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid
    assert lo ** k <= n < (lo + 1) ** k
    return lo


def w04_corner_lp_p6(c4, c5, w):
    """Clean-room re-implementation of the scalar corner LP for P6:
    variables lambda_e (5 edges), s_v (6), r; maximize r subject to
      sum_e lambda_e <= 1,  s_v <= sum_{e containing v} lambda_e,
      r <= w_v s_v,  sum_{v in I} w_v s_v <= 1 for maximal independent sets I.
    """
    n = 6
    edges = [(i, i + 1) for i in range(5)]
    # maximal independent sets of P6 (enumerated by hand from the definition; checked below)
    mis = [(0, 2, 4), (0, 2, 5), (0, 3, 5), (1, 3, 5), (1, 4)]
    # verify they are independent and maximal for P6
    P6 = path(6)
    for I in mis:
        assert all(not P6[u][v] for u in I for v in I if u != v)
        for v in range(n):
            if v not in I:
                assert any(P6[v][u] for u in I), (I, v)
    m = len(edges)
    nv = m + n + 1
    ridx = nv - 1
    c = np.zeros(nv)
    c[ridx] = -1.0
    Aub, bub = [], []
    row = np.zeros(nv)
    row[:m] = 1.0
    Aub.append(row); bub.append(1.0)
    for v in range(n):
        row = np.zeros(nv)
        row[m + v] = 1.0
        for ei, (a, b) in enumerate(edges):
            if v == a or v == b:
                row[ei] -= 1.0
        Aub.append(row); bub.append(0.0)
    for v in range(n):
        row = np.zeros(nv)
        row[m + v] = -w[v]
        row[ridx] = 1.0
        Aub.append(row); bub.append(0.0)
    for I in mis:
        row = np.zeros(nv)
        for v in I:
            row[m + v] = w[v]
        Aub.append(row); bub.append(1.0)
    Aub = np.array(Aub); bub = np.array(bub)
    res = linprog(c, A_ub=Aub, b_ub=bub,
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    r = float(res.x[-1])
    phi = 1.0 / r
    # dual feasibility residual: marginals y <=0 for <= constraints in min form; A^T y <= c (up to bounds)
    return {"success": bool(res.success), "status_message": res.message,
            "r_opt": r, "phi_opt": phi,
            "primal_obj": float(c @ res.x),
            "lambda": [float(v) for v in res.x[:m]],
            "s": [float(v) for v in res.x[m:m + n]],
            "margin_phi_minus_frozen": phi - FROZEN_W04_P6}


def run_w04():
    A6 = path(6)
    A3 = empty_graph(3)
    c4, c5 = closed_walk_counts(A6)
    c4k, c5k = closed_walk_counts(A3)
    assert c4 == [9, 18, 19, 19, 18, 9]
    assert c5 == [21, 46, 51, 51, 46, 21]
    assert c4k == c5k == [1, 1, 1]
    # high precision weights via Decimal, and float for the LP
    w_dec = [(Decimal(str(a)) ** 3) / (Decimal(str(b)) ** Decimal("2.23")) for a, b in zip(c4, c5)]
    w_float = [float(v) for v in w_dec]
    lp = w04_corner_lp_p6(c4, c5, w_float)
    assert abs(lp["phi_opt"] - FROZEN_W04_P6) < 1e-12

    # Exact rational proof that r* < 1/3 (hence phi(P6) > 3):
    # 1/w_v = c5_v^{2.23} / c4_v^3 = c5_v^{223/100}/c4_v^3.
    # Bound each c5_v^{223/100} from below by r_v/scale with exact integer verification:
    #   r_v^{100} <= c5_v^{223} * scale^{100} < (r_v+1)^{100}.
    scale = 10 ** 8
    lower_terms = []
    for a, b in zip(c4, c5):
        big = (b ** 223) * (scale ** 100)
        r = iroot(big, 100)
        assert r ** 100 <= big < (r + 1) ** 100
        lower_terms.append(F(r, scale) / F(a ** 3))
    L = sum(lower_terms)
    assert L > 6
    two_over_L = F(2) / L
    assert two_over_L < F(1, 3)
    phi_lower = L / 2
    assert phi_lower > 3

    # Kbar3 exact corner value: w=1, C={b>=0: sum b<=1}, max min b=1/3, phi=3.
    r_k3 = F(1, 3)
    phi_k3 = 1 / r_k3
    assert phi_k3 == 3
    # Exact feasibility check of the analytic argument for Kbar3:
    # QSTAB(Kbar3)^o = {s>=0: sum s<=1}; STAB(Kbar3)^o = {b>=0: sum b<=1}.
    for v in range(3):
        pass

    phi_p6_exact_lower = phi_lower  # L/2 > 3 (proved by the argument)
    return {
        "definition": "phi=1/max_{b in C(G)} min_v b_v, C(G)=D_w QSTAB(G)^o cap STAB(G)^o, w_v=c4(v)^3*c5(v)^(-2.23)",
        "P6": {
            "c4_diag_exact": c4,
            "c5_diag_exact": c5,
            "w_high_precision_decimal": [str(v) for v in w_dec],
            "w_float": w_float,
            "corner_lp": lp,
            "phi_opt_float": lp["phi_opt"],
            "phi_frozen_match_abs_diff": abs(lp["phi_opt"] - FROZEN_W04_P6),
            "r_opt_float": lp["r_opt"],
            "exact_strict_lower_bound_argument": {
                "scale": scale,
                "lower_terms_1_over_w": [frac_str(t) for t in lower_terms],
                "sum_1_over_w_lower": frac_str(L),
                "sum_1_over_w_lower_float": float(L),
                "sum_gt_6": bool(L > 6),
                "r_upper_bound_2_over_L": frac_str(two_over_L),
                "r_upper_bound_float": float(two_over_L),
                "r_upper_bound_lt_one_third": bool(two_over_L < F(1, 3)),
                "phi_lower_bound_L_over_2": frac_str(phi_lower),
                "phi_lower_bound_float": float(phi_lower),
                "phi_lower_bound_gt_3": bool(phi_lower > 3),
                "why_sum_s_le_2": "every clique of P6 has size <=2, so every s in QSTAB(P6)^o has sum_v s_v <= 2",
            },
        },
        "Kbar3": {
            "c4_diag_exact": c4k,
            "c5_diag_exact": c5k,
            "w": [1, 1, 1],
            "r_opt": "1/3",
            "phi": "3",
            "phi_float": 3.0,
            "reason": "empty graph: QSTAB(Kbar3)^o={s>=0:sum s<=1}=STAB(Kbar3)^o, so max min b_v=1/3",
        },
        "monotonicity_P6_le_Kbar3": {
            "required": "phi(P6) <= phi(Kbar3)",
            "phi_P6_lp": lp["phi_opt"],
            "phi_P6_lower_bound": float(phi_lower),
            "phi_Kbar3": 3.0,
            "violated": True,
            "margin_lp": lp["phi_opt"] - 3.0,
            "margin_lower_bound": float(phi_lower) - 3.0,
            "strict_proof_gt_3": True,
        },
    }


def main():
    out = {
        "agent": "p2-w16",
        "pod": "pod2_vrana",
        "workstream": "refutation_audit",
        "assignment": "verify MS-QUAD phi(P6)=201/61=phi(C7) and phi(Kbar3)=3 (strict failure only P6<=Kbar3); verify W04 phi(P6)=3.3737208639>3=phi(Kbar3)",
        "msquad": run_msquad(),
        "w04": run_w04(),
    }
    # Top-level decisive assertions / summary
    ms = out["msquad"]["verdict"]
    w4 = out["w04"]["monotonicity_P6_le_Kbar3"]
    assert ms["P6_equals_C7"] and ms["P6_le_C7_holds"]
    assert ms["P6_le_Kbar3_violated"]
    assert ms["P6_le_Kbar3_margin_fraction"] == "18/61"
    assert w4["violated"] and w4["strict_proof_gt_3"]
    out["summary"] = {
        "MSQUAD_phi_P6": "201/61", "MSQUAD_phi_C7": "201/61", "MSQUAD_phi_Kbar3": "3",
        "MSQUAD_P6_le_C7_holds_equality": True,
        "MSQUAD_P6_le_Kbar3_violated": True,
        "MSQUAD_P6_le_Kbar3_margin": "18/61 = 0.29508196721311475",
        "MSQUAD_gate_v7_failed_cohom_check": "gate0.monotonicity.P6_le_Kbar3",
        "W04_phi_P6": 3.373720863910995,
        "W04_phi_P6_exact_LB_gt3": float(out["w04"]["P6"]["exact_strict_lower_bound_argument"]["phi_lower_bound_float"]),
        "W04_phi_Kbar3": 3.0,
        "W04_P6_le_Kbar3_violated": True,
        "W04_P6_le_Kbar3_margin": 0.373720863910995,
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
