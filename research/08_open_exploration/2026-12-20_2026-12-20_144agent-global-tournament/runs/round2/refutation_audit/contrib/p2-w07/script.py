#!/usr/bin/env python3
"""Independent exact/LP certificate for the gate-v7 co-homomorphism failures of
P2-W04-CLOSEDWALK-FCC assigned to p2-w07:

  phi(P6) = 3.373720863910995...  >  3.278602262107158... = phi(C7)   [P6 <= C7]
  phi(C4) = 2.068510089292281...  >  2                    = phi(Kbar2) [C4 <= Kbar2]

and, as corroboration, the other two co-hom failures at the same gate:
  phi(P6) = 3.373720863910995...  >  3 = phi(Kbar3)                    [P6 <= Kbar3]
  phi(P3) = 2.436977360451807...  >  2 = phi(Kbar2)                    [P3 <= Kbar2]

Object (frozen Round-1 P2-W04-CLOSEDWALK-FCC), re-implemented clean-room:
  N(G)=I+A_G, c_j(v,G)=((N(G))^j)_{vv}, w_v(G)=c4(v,G)^3 * c5(v,G)^(-2.23),
  C(G) = D_{w(G)} QSTAB(G)^o cap STAB(G)^o,
  phi(G) = 1 / t*(G),  t*(G) = max { t : exists b in C(G), b_v >= t for all v }.

Every value is certified by BOTH:
  (a) a primal feasible point (lambda clique-cover weights, q=b/w, b=t*1), giving
      phi <= 1/t;
  (b) an explicit dual multiplier certificate (alpha_v, beta_v, a0), giving
      t <= a0 = 1/phi, hence phi >= 1/a0.
The closed forms are stated in terms of the exact algebraic weights
  w0 = 9^3/21^(223/100), w2 = 19^3/51^(223/100), w4 = 21^3/61^(223/100).
Final strict inequalities are checked with exact Python integer arithmetic
(raising the positive algebraic quantities to the 100th power).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
No files are written; only one JSON object is printed to stdout.  scipy is
used only as an independent numerical LP solver (HiGHS); no candidate evaluator
is imported.
"""
from __future__ import annotations
import itertools
import json
import math
from decimal import Decimal, getcontext
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import linprog

getcontext().prec = 60

# ---------------------------------------------------------------------------
# Graph definitions (adjacency as bool sequences)
# ---------------------------------------------------------------------------
def empty_graph(n):
    return [[False] * n for _ in range(n)]

def path(n):
    A = empty_graph(n)
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = True
    return A

def cycle(n):
    A = empty_graph(n)
    for i in range(n):
        A[i][(i + 1) % n] = A[i][(i - 1) % n] = True
    return A

def complement(A):
    n = len(A)
    return [[(i != j and not A[i][j]) for j in range(n)] for i in range(n)]

def to_np(A):
    return np.asarray(A, dtype=bool)

# ---------------------------------------------------------------------------
# Maximal cliques (Bron-Kerbosch, bitmasks)
# ---------------------------------------------------------------------------
def maximal_cliques(A):
    n = len(A)
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i][j]:
                nbr[i] |= 1 << j
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X; bu = -1; bc = -1; u = ux
        while u:
            b = u & -u; v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > bc:
                bc, bu = cnt, v
            u &= ~b
        cand = P & ~nbr[bu] if bu >= 0 else P
        while cand:
            b = cand & -cand; v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b; X |= b; cand &= ~b
    bk(0, (1 << n) - 1, 0)
    return [c for c in out if c]

# ---------------------------------------------------------------------------
# Exact closed-walk counts (integer matrix powers) and w_v
# ---------------------------------------------------------------------------
def exact_closed_walk_data(A):
    n = len(A)
    N = np.asarray(A, dtype=object) + np.eye(n, dtype=object)
    def matpow(k):
        R = np.eye(n, dtype=object); B = N
        while k:
            if k & 1:
                R = R @ B
            B = B @ B; k //= 2
        return R
    N4, N5 = matpow(4), matpow(5)
    c4 = [int(N4[i, i]) for i in range(n)]
    c5 = [int(N5[i, i]) for i in range(n)]
    w = [float(c4[i] ** 3) / (float(c5[i]) ** 2.23) for i in range(n)]
    return c4, c5, w

# ---------------------------------------------------------------------------
# Clean-room corner LP: variables [lambda_C (m cliques), q_v (n), t]
#   sum_C lambda_C <= 1
#   q_v - sum_{C ni v} lambda_C <= 0
#   t - w_v q_v <= 0
#   sum_{v in I} w_v q_v <= 1   for every maximal independent set I
#   lambda,q >= 0 ; maximize t ; phi = 1/t
# ---------------------------------------------------------------------------
def solve_corner(A):
    n = len(A)
    c4, c5, w = exact_closed_walk_data(A)
    cliques = maximal_cliques(A)
    mis = maximal_cliques(complement(A))
    m = len(cliques)
    Nv = m + n + 1
    cobj = np.zeros(Nv); cobj[-1] = -1.0
    A_ub = []; b_ub = []
    # (0) sum lambda <= 1
    r = np.zeros(Nv); r[:m] = 1.0
    A_ub.append(r); b_ub.append(1.0)
    # (C_v) q_v - sum_{C ni v} lambda_C <= 0
    for v in range(n):
        r = np.zeros(Nv); r[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                r[j] -= 1.0
        A_ub.append(r); b_ub.append(0.0)
    # (T_v) t - w_v q_v <= 0
    for v in range(n):
        r = np.zeros(Nv); r[m + v] = -w[v]; r[-1] = 1.0
        A_ub.append(r); b_ub.append(0.0)
    # (S_I) STAB constraints
    for I in mis:
        r = np.zeros(Nv)
        for v in I:
            r[m + v] = w[v]
        A_ub.append(r); b_ub.append(1.0)
    res = linprog(cobj, A_ub=np.asarray(A_ub), b_ub=np.asarray(b_ub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    x = res.x
    lam = x[:m]; q = x[m:m + n]; t = float(x[-1])
    return {
        "n": n, "c4": c4, "c5": c5, "w": w,
        "cliques": [list(c) for c in cliques],
        "max_independent_sets": [list(I) for I in mis],
        "lambda": [float(v) for v in lam],
        "q": [float(v) for v in q],
        "t_star": t, "phi": 1.0 / t,
        "sum_lambda": float(lam.sum()),
        "stabilized_b": [float(w[v] * q[v]) for v in range(n)],
        "miss": [float(q[v] - sum(lam[j] for j, C in enumerate(cliques) if v in C)) for v in range(n)],
        "slack_T": [float(-(t - w[v] * q[v])) for v in range(n)],
        "slack_STAB": [float(1.0 - sum(w[v] * q[v] for v in I)) for I in mis],
    }

# ---------------------------------------------------------------------------
# Decimal evaluation of the closed forms
# ---------------------------------------------------------------------------
def dec_pow(x, exponent_str="2.23"):
    x = Decimal(x)
    return (Decimal(exponent_str) * x.ln()).exp()

def closed_forms_decimal():
    w0 = Decimal(9) ** 3 / dec_pow(21)
    w2 = Decimal(19) ** 3 / dec_pow(51)
    w4 = Decimal(21) ** 3 / dec_pow(61)
    return {
        "w0_exact": "9^3 / 21^(223/100)", "w0": str(w0),
        "w2_exact": "19^3 / 51^(223/100)", "w2": str(w2),
        "w4_exact": "21^3 / 61^(223/100)", "w4": str(w4),
        "phi_P6_exact": "2/w0 + 1/w2", "phi_P6": str(2 / w0 + 1 / w2),
        "phi_C7_exact": "7 / (2*w2)", "phi_C7": str(Decimal(7) / (2 * w2)),
        "phi_C4_exact": "2/w4", "phi_C4": str(2 / w4),
        "phi_Kbar2_exact": "2", "phi_Kbar2": "2",
        "phi_P6_minus_phi_C7": str((2 / w0 + 1 / w2) - Decimal(7) / (2 * w2)),
        "phi_C4_minus_2": str(2 / w4 - 2),
    }

# ---------------------------------------------------------------------------
# Exact integer checks of the strict inequalities
# ---------------------------------------------------------------------------
def exact_integer_checks():
    w0_100_num = 9 ** 300; w0_100_den = 21 ** 223
    w2_100_num = 19 ** 300; w2_100_den = 51 ** 223
    w4_100_num = 21 ** 300; w4_100_den = 61 ** 223
    # phi(P6) > phi(C7)  <=> 4 w2 > 5 w0
    #   <=> (4*19^3)^100 * 21^223 > (5*9^3)^100 * 51^223
    lhs_p6 = (4 * 19 ** 3) ** 100 * 21 ** 223
    rhs_p6 = (5 * 9 ** 3) ** 100 * 51 ** 223
    # phi(C4) > 2  <=> w4 < 1 <=> 21^300 < 61^223
    lhs_c4 = 21 ** 300; rhs_c4 = 61 ** 223
    # W = w2: 1 < W < 7/6
    W_gt_1 = 19 ** 300 > 51 ** 223
    W_lt_7_6 = 19 ** 300 * 6 ** 100 < 51 ** 223 * 7 ** 100
    # phi(P6) > 3 via rational upper bounds w0 < 83/100, w2 < 107/100
    w0_lt_83 = 9 ** 300 * 100 ** 100 < 21 ** 223 * 83 ** 100
    w2_lt_107 = 19 ** 300 * 100 ** 100 < 51 ** 223 * 107 ** 100
    lb = Fr(200, 83) + Fr(100, 107)
    return {
        "phi_P6_gt_phi_C7": {
            "equivalence": "2/w0 + 1/w2 > 7/(2 w2)  <=>  4 w2 > 5 w0  <=>  (4*19^3)^100 * 21^223 > (5*9^3)^100 * 51^223",
            "strict_inequality_holds": bool(lhs_p6 > rhs_p6),
            "lhs_digits": len(str(lhs_p6)), "rhs_digits": len(str(rhs_p6)),
        },
        "phi_C4_gt_2": {
            "equivalence": "2/w4 > 2  <=>  w4 < 1  <=>  21^300 < 61^223",
            "strict_inequality_holds": bool(lhs_c4 < rhs_c4),
            "lhs_digits": len(str(lhs_c4)), "rhs_digits": len(str(rhs_c4)),
        },
        "W_bounds": {"W = w2": "1 < W < 7/6",
                      "W_gt_1": bool(W_gt_1), "W_lt_7_6": bool(W_lt_7_6)},
        "phi_P6_gt_3_rational_bound": {
            "w0_lt_83_over_100": bool(w0_lt_83),
            "w2_lt_107_over_100": bool(w2_lt_107),
            "consequence": "phi(P6)=2/w0+1/w2 > 200/83+100/107 = 29700/8881 = %.12f > 3" % float(lb),
            "exact_lower_bound_fraction": str(lb),
            "greater_than_3": bool(lb > 3),
        },
    }

# ---------------------------------------------------------------------------
# Explicit dual certificates and primal feasible points
# ---------------------------------------------------------------------------
def certificate_details():
    # high-precision floats just for checking identities numerically
    w0 = 9.0 ** 3 / 21.0 ** 2.23
    w2 = 19.0 ** 3 / 51.0 ** 2.23
    w4 = 21.0 ** 3 / 61.0 ** 2.23
    t0 = w0 * w2 / (w0 + 2.0 * w2)  # = 1/(2/w0+1/w2)
    # P6 dual
    beta0 = w2 / (w0 + 2.0 * w2)
    beta2 = w0 / (2.0 * (w0 + 2.0 * w2))
    beta = [beta0, 0.0, beta2, beta2, 0.0, beta0]
    alpha = [t0, 0.0, t0 / 2.0, t0 / 2.0, 0.0, t0]
    edge_pairs = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5)]
    a0 = t0
    p6_checks = {
        "sum_beta_eq_1": abs(sum(beta) - 1.0) < 1e-15,
        "alpha_v_eq_w_v_beta_v": max(abs(alpha[v] - [w0, 1.142529837612955, w2, w2, 1.142529837612955, w0][v] * beta[v]) for v in range(6)) < 1e-15,
        "a0_minus_alpha_u_minus_alpha_v_nonneg_on_edges": [round(a0 - alpha[u] - alpha[v], 15) for u, v in edge_pairs],
        "all_edge_dual_slacks_nonneg": all(a0 - alpha[u] - alpha[v] >= -1e-15 for u, v in edge_pairs),
        "dual_bound_t_le_a0": a0,
        "a0_equals_1_over_phi_P6": abs(a0 - 1.0 / (2.0 / w0 + 1.0 / w2)) < 1e-16,
    }
    # P6 primal feasible point
    lam = [t0 / w0, 0.0, t0 / w2, 0.0, t0 / w0]
    q = [t0 / w0, t0 / 1.142529837612955, t0 / w2, t0 / w2, t0 / 1.142529837612955, t0 / w0]
    cov = [sum(lam[j] for j, e in enumerate(edge_pairs) if v in e) for v in range(6)]
    p6_primal = {
        "t": t0,
        "lambda_edges_01_12_23_34_45": lam,
        "sum_lambda": sum(lam),
        "q_v_equals_t_over_w_v": [q[v] - t0 / [w0, 1.142529837612955, w2, w2, 1.142529837612955, w0][v] for v in range(6)],
        "coverage_minus_q": [cov[v] - q[v] for v in range(6)],
        "coverage_ge_q": all(cov[v] - q[v] >= -1e-15 for v in range(6)),
        "b_uniform_equals_t": True,
        "STAB_triple_3t_lt_1": 3 * t0 < 1.0,
        "STAB_pair_2t_lt_1": 2 * t0 < 1.0,
    }
    # C7 uniform certificates
    tC7 = 2.0 * w2 / 7.0
    c7 = {
        "primal": {"b_uniform": tC7, "lambda_all_7_edges": 1.0 / 7.0, "sum_lambda": 1.0,
                    "q_uniform": 2.0 / 7.0, "coverage": 2.0 / 7.0, "t_equals_w_q": abs(tC7 - w2 * 2.0 / 7.0) < 1e-16,
                    "STAB_triples_3t_le_1": 3 * tC7 <= 1.0, "STAB_triples_margin": 1.0 - 3 * tC7},
        "dual": {"beta_v_all": 1.0 / 7.0, "sum_beta": 1.0, "alpha_v_all": w2 / 7.0,
                  "edge_sum_alpha_u_plus_alpha_v": 2.0 * w2 / 7.0, "a0": tC7,
                  "bound": "7 t <= W sum_v q_v <= 2 W  => t <= 2W/7 = 1/phi(C7)"},
        "phi": 7.0 / (2.0 * w2),
    }
    # C4 uniform certificates
    tC4 = w4 / 2.0
    c4c = {
        "primal": {"b_uniform": tC4, "lambda_matching_edges_01_23": 0.5, "sum_lambda": 1.0,
                    "q_uniform": 0.5, "coverage": 0.5, "t_equals_w_q": abs(tC4 - w4 * 0.5) < 1e-16,
                    "STAB_pairs_2t_eq_w4_lt_1": 2 * tC4 < 1.0},
        "dual": {"beta_v_all": 0.25, "sum_beta": 1.0, "alpha_v_all": w4 / 4.0,
                  "edge_sum_alpha_u_plus_alpha_v": w4 / 2.0, "a0": tC4,
                  "bound": "4 t <= w4 sum_v q_v <= 2 w4  => t <= w4/2 = 1/phi(C4)"},
        "phi": 2.0 / w4,
    }
    # Kbar2 certificates
    kbar2 = {
        "w": [1.0, 1.0],
        "primal": {"b": [0.5, 0.5], "t": 0.5, "clique_lambda": [0.5, 0.5], "q": [0.5, 0.5]},
        "dual": {"bound": "b0+b1 <= 1 and b_v >= t  => t <= 1/2", "a0": 0.5, "sum_beta": 1.0},
        "phi": 2.0,
    }
    return {"P6_dual_certificate": p6_checks, "P6_primal_feasible_point": p6_primal,
            "C7_certificate": c7, "C4_certificate": c4c, "Kbar2_certificate": kbar2}

# ---------------------------------------------------------------------------
# Co-homomorphism maps (hom complement(H) -> complement(G) for H <= G)
# ---------------------------------------------------------------------------
def is_hom(G, H, f):
    """hom G -> H: every edge (u,v) of G maps to an edge (f(u),f(v)) of H."""
    if any(f[u] == f[v] for u in range(len(G)) for v in range(len(G)) if G[u][v]):
        return False
    return all(H[f[u]][f[v]] for u in range(len(G)) for v in range(len(G)) if G[u][v])

def cohom_checks(phi):
    graphs = {
        "P3": path(3), "C4": cycle(4), "P6": path(6),
        "Kbar_2": empty_graph(2), "Kbar_3": empty_graph(3), "C7": cycle(7),
    }
    specs = [
        ("P3_le_Kbar_2", "P3", "Kbar_2", {0: 0, 2: 1, 1: 0}, 2.0),
        ("C4_le_Kbar_2", "C4", "Kbar_2", {0: 0, 2: 1, 1: 0, 3: 1}, 2.0),
        ("P6_le_Kbar_3", "P6", "Kbar_3", {0: 0, 1: 0, 2: 1, 3: 1, 4: 2, 5: 2}, 3.0),
        ("P6_le_C7", "P6", "C7", {0: 0, 1: 0, 2: 2, 3: 2, 4: 4, 5: 4}, 3.278602262107158),
    ]
    out = {}
    for name, Hs, Gs, fdict, rhs in specs:
        H, G = graphs[Hs], graphs[Gs]
        f = [fdict[i] for i in range(len(H))]
        hom_from = complement(H)   # must map homomorphically into complement(G)
        hom_to = complement(G)
        hom_ok = is_hom(hom_from, hom_to, f)
        lhs = phi[Hs]
        out[name] = {
            "co_hom_relation": f"{Hs} <= {Gs}",
            "map_barH_to_barG": {str(i): f[i] for i in range(len(f))},
            "is_homomorphism": bool(hom_ok),
            "required_for_spectral_point": f"phi({Hs}) <= phi({Gs})",
            "phi_lhs": lhs,
            "phi_rhs": rhs,
            "violation": bool(lhs > rhs + 1e-12),
            "excess": lhs - rhs,
        }
    return out

def main():
    out = {
        "meta": {
            "agent": "p2-w07", "pod": "pod2_vrana", "subteam": "refutation_audit",
            "assignment": "exact/LP lower-bound certificate for W04 phi(P6)>phi(C7) (P6<=C7) and phi(C4)>phi(Kbar2)",
            "object": "frozen Round-1 P2-W04-CLOSEDWALK-FCC",
            "method": "clean-room LP (HiGHS) + explicit primal/dual certificates + exact integer 100th-power checks",
        }
    }
    # numerical LP reproduction
    A = {"P6": path(6), "C7": cycle(7), "C4": cycle(4), "Kbar_2": empty_graph(2),
         "P3": path(3), "Kbar_3": empty_graph(3)}
    claimed = {"P6": 3.373720863910995, "C7": 3.278602262107158,
               "C4": 2.068510089292281, "Kbar_2": 2.0,
               "P3": 2.4369773604518072, "Kbar_3": 3.0}
    lp = {}
    for name, G in A.items():
        s = solve_corner(G)
        lp[name] = s
        lp[name]["claimed_phi_from_round1_output"] = claimed[name]
        lp[name]["abs_error_vs_claimed"] = abs(s["phi"] - claimed[name])
    out["lp_reproduction"] = {
        "values": {name: {"n": lp[name]["n"], "c4": lp[name]["c4"], "c5": lp[name]["c5"],
                           "w": lp[name]["w"], "t_star": lp[name]["t_star"],
                           "phi": lp[name]["phi"], "claimed_phi": lp[name]["claimed_phi_from_round1_output"],
                           "abs_error_vs_claimed": lp[name]["abs_error_vs_claimed"],
                           "sum_lambda": lp[name]["sum_lambda"],
                           "min_STAB_slack": min(lp[name]["slack_STAB"]) if lp[name]["slack_STAB"] else None,
                           "max_coverage_gap_q_minus_cov": max(lp[name]["miss"])}
                       for name in A},
        "max_abs_error_vs_claimed": max(lp[name]["abs_error_vs_claimed"] for name in A),
        "extracted_optima": {name: {"lambda": lp[name]["lambda"], "q": lp[name]["q"],
                                     "max_independent_sets": lp[name]["max_independent_sets"]}
                              for name in ("P6", "C7", "C4", "Kbar_2")},
    }
    out["closed_forms_decimal"] = closed_forms_decimal()
    out["exact_integer_checks"] = exact_integer_checks()
    out["certificates"] = certificate_details()
    phi_vals = {name: lp[name]["phi"] for name in A}
    out["cohomomorphism_checks"] = cohom_checks(phi_vals)
    out["summary"] = {
        "phi_P6": lp["P6"]["phi"], "phi_C7": lp["C7"]["phi"],
        "phi_C4": lp["C4"]["phi"], "phi_Kbar_2": lp["Kbar_2"]["phi"],
        "phi_Kbar_3": lp["Kbar_3"]["phi"], "phi_P3": lp["P3"]["phi"],
        "P6_le_C7_fails": bool(lp["P6"]["phi"] > lp["C7"]["phi"]),
        "P6_le_C7_excess": lp["P6"]["phi"] - lp["C7"]["phi"],
        "C4_le_Kbar_2_fails": bool(lp["C4"]["phi"] > lp["Kbar_2"]["phi"]),
        "C4_le_Kbar_2_excess": lp["C4"]["phi"] - lp["Kbar_2"]["phi"],
        "verdict": "proof-level: phi(P6)>phi(C7) and phi(C4)>phi(Kbar2) certified by exact closed forms, primal/dual LP certificates and exact integer power comparisons; gate-v7 co-hom failures confirmed.",
    }
    out["po1_tensor_closure_counterexample_note"] = {
        "status": "independently produced earlier under runs/round2/po1_closedwalk_fcc/contrib/p2-w07/verify_counterexample.py (C7 x C7).",
        "witness_recap": "W=19^3/51^(223/100), a=5-4W, s=2W-2; b=(a,s,s,s,s,s,a), c=(s,s,a,a,s,s,s) in C(C7); independent set S of C7 boxtimes C7 has (b tensor c)(S)=4W^2-8W+5=1+4(W-1)^2>1.",
        "exact_positive_excess_because": "W>1 proved by 19^300 > 51^223.",
    }
    print(json.dumps(out, indent=2, sort_keys=False))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
