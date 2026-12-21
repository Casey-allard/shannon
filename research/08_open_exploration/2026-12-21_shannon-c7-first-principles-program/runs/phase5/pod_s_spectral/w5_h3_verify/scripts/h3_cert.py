#!/usr/bin/env python3
"""w5 Phase-5 certification: Phase-3 Q^2 21-set + H3 lower bound on C.

1. Rebuild Q = Cay(Z7^2,S_H) independently, load Phase-3 q2_21set.json, verify
   21 distinct points, indices mapping, and all 210 pairs non-conflicting in
   Q boxtimes Q (strong product).
2. Read Phase-4 w1 rho2(Q) values/dual rounded bound:
   exact lower rho2(Q)>=alpha(Q)=4; numeric upper rho2(Q)<=4.006566105809835
   (rounding a valid dual; see w1 03_rho2_dual_cert.json).
   Then H3  rho2(G boxtimes H)<= C rho2(G)rho2(H)  implies for Q:
     rho2(Q^2) <= C rho2(Q)^2, and alpha(Q^2)>=21 <= rho2(Q^2),
     so C >= 21/rho2(Q)^2 >= 21/r_upper^2.
   We compute exact Fraction/Decimal interval for C_lower and compare with
   C_upper = theta(Q)/4 = 1.304188688184... (if rho2(Q)=4; more generally
   C < theta(Q)/rho2(Q) <= theta(Q)/4).
3. Calibration C5/G27.

Run:
 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
   /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/h3_cert.py
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P3_Q2 = os.path.join(CAMPAIGN, "runs", "phase3", "pod_l_lower", "members", "c7-l-w1", "outputs", "q2_21set.json")
P4_W1 = os.path.join(CAMPAIGN, "runs", "phase4", "pod_s_spectral", "w1_spectral_relaxations", "outputs")
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from number_field import qc  # noqa: E402


def build_Q():
    S = sorted({((x[1] - 2 * x[0]) % 7, (x[2] - 3 * x[0]) % 7)
                for x in __import__("itertools").product((-1, 0, 1), repeat=3)
                if x != (0, 0, 0)})
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    A = np.zeros((49, 49), dtype=int)
    Sset = set(S)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j and ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7) in Sset:
                A[i, j] = 1
    return S, verts, idx, A


def theta_Q_bracket(digits=45):
    # theta(Q)=theta(C7)^3/7 via cubic theta(C7) root
    def p(t):
        return t ** 3 + 7 * t ** 2 - 49 * t + 49
    a, b = Fraction(3), Fraction(4)
    target = Fraction(1, 10 ** digits)
    while b - a > target:
        m = (a + b) / 2
        if p(m) < 0:
            a = m
        else:
            b = m
    return a ** 3 / 7, b ** 3 / 7


def main():
    S, verts, idx, A = build_Q()
    out = {"Q": {"n": 49, "|S|": len(S), "edges": int(A.sum() // 2), "degree": int(A.sum(1)[0])}}
    # --- 21-set ---
    with open(P3_Q2) as fh:
        data = json.load(fh)
    pts_raw = data["points"]
    pts = [((int(a[0]), int(a[1])), (int(b[0]), int(b[1]))) for a, b in pts_raw]
    n = len(pts)
    distinct = len(set(pts)) == n
    # verify indices mapping if present: index = a*49+b for first/second Q coordinate
    idx_ok = None
    if "indices_Q2" in data:
        calc = [p[0][0] * 7 * 49 + p[0][1] * 49 + p[1][0] * 7 + p[1][1] for p in pts]
        idx_ok = calc == list(data["indices_Q2"])
    conflicts = []
    for i in range(n):
        a1, a2 = pts[i]
        for j in range(i + 1, n):
            b1, b2 = pts[j]
            same1 = a1 == b1
            same2 = a2 == b2
            adj1 = bool(A[idx[a1], idx[b1]])
            adj2 = bool(A[idx[a2], idx[b2]])
            # strong product adjacency: (same1 or adj1) and (same2 or adj2) and not identical
            conflict = (same1 or adj1) and (same2 or adj2) and not (same1 and same2)
            if conflict:
                conflicts.append((i, j))
    out["q2_21set"] = {
        "source": P3_Q2, "n_points": n, "distinct": distinct,
        "mapping_point_index_check": idx_ok,
        "pair_count_checked": n * (n - 1) // 2,
        "conflict_count": len(conflicts), "conflicts_sample": conflicts[:5],
        "valid_independent_set": bool(n == 21 and distinct and len(conflicts) == 0),
        "conclusion": "alpha(Q boxtimes Q)>=21 (0 conflicts among 210 pairs)",
    }
    # --- rho2 bounds from Phase 4 w1 ---
    with open(os.path.join(P4_W1, "02_rho2_q.json")) as fh:
        r02 = json.load(fh)
    with open(os.path.join(P4_W1, "03_rho2_dual_cert.json")) as fh:
        r03 = json.load(fh)
    dual = r03["dual_rounding"]["1000000"]
    r_upper_dec = dual["bound_using_x_abs_le_1"]
    r_upper = Fraction(str(r_upper_dec))  # exact decimal rational from reported value
    r_lower = Fraction(4)
    sum_check = Fraction(str(dual["dual_objective"])) + Fraction(str(dual["sum_abs_stationarity_residual"]))
    # C lower interval from rho2 in [4, r_upper]
    c_from_upper = Fraction(21, 1) / (r_upper * r_upper)  # C >= 21/rho2^2 >= 21/r_upper^2
    c_from_lower = Fraction(21, 1) / (r_lower * r_lower)  # C <= 21/alpha^2? (not an upper on C, only on this bound); exact at rho2=4
    tlo, thi = theta_Q_bracket(45)
    c_upper_if_rho2_4 = thi / 4
    # if actual rho2 in [4,r_upper], any sufficient C must satisfy C < theta(Q)/rho2(Q) <= theta(Q)/4
    out["rho2_Q"] = {
        "lower_exact_from_alpha_Q": str(r_lower),
        "upper_from_w1_rounded_dual": str(r_upper),
        "upper_decimal": float(r_upper),
        "w1_primal_values": {k: v["value"] for k, v in r02["solvers"].items()},
        "dual_certificate_components": {
            "dual_objective": dual["dual_objective"],
            "sum_abs_stationarity_residual": dual["sum_abs_stationarity_residual"],
            "min_eig_all_blocks": dual["min_eig_all_blocks"],
            "bound_using_x_abs_le_1": r_upper_dec,
            "objective_plus_residual_minus_bound": str(sum_check - r_upper),
        },
        "theta_Q_bracket": [str(tlo), str(thi)],
        "theta_Q_float": float(thi),
        "below_theta": r_upper < thi,
        "gap_theta_minus_upper": float(thi - r_upper),
        "note": ("Numerical dual blocks PSD (min eig 8.24e-6) and rounded upper bound "
                 "4.00656610581 is valid under |x_U|<=1; lower 4 is exact from alpha(Q)=4. "
                 "CLARABEL primal 3.9999999895 is 1.05e-8 below alpha=4 (optimal_inaccurate, tolerance)."),
    }
    out["H3_C_bounds"] = {
        "H3_statement": "rho2(G boxtimes H) <= C rho2(G) rho2(H) for all graphs G,H (C universal)",
        "derivation": ("Induction: rho2(Q^n)<=C^{n-1}rho2(Q)^n. n=2 and alpha(Q^2)>=21<=rho2(Q^2) "
                       "give 21<=C rho2(Q)^2, so C>=21/rho2(Q)^2. With 4<=rho2(Q)<=r_upper, "
                       "21/r_upper^2 <= C <= 21/16 (the right end is the value at rho2=4, not a global upper on C)."),
        "C_lower_from_r_upper_exact": str(c_from_upper),
        "C_lower_decimal": float(c_from_upper),
        "C_at_rho2_4_exact": "21/16",
        "C_at_rho2_4_decimal": 1.3125,
        "C_upper_for_theta_separation_from_rho2_4": str(c_upper_if_rho2_4),
        "C_upper_for_theta_separation_decimal": float(c_upper_if_rho2_4),
        "required_strict_C_upper_at_rho2_4": "theta(Q)/4 = 1.304188688184...",
        "C_lower_ge_1_30819": c_from_upper >= Fraction(130819, 100000),
        "C_lower_ge_1_308": c_from_upper >= Fraction(1308, 1000),
        "incompatibility_exact": c_from_upper > c_upper_if_rho2_4,
        "incompatibility_decimal_gap": float(c_from_upper - c_upper_if_rho2_4),
        "C_eq_5_over_4_impossible": Fraction(5, 4) < c_from_upper,
        "C_eq_1_3041887_impossible": Fraction(13041887, 10000000) < c_from_upper,
        "conclusion": ("Any H3 constant must satisfy C>=1.30819 (assuming rho2(Q)<=4.0065661); "
                       "the Phase-4 conditional C<1.3041887 (in particular C=5/4) is dead. "
                       "No all-n Theta bound is claimed: H3 itself is open."),
    }
    # calibration
    out["calibration"] = {
        "C5": {"alpha": 2, "rho2": 2, "alpha_C5sq": 5, "H3_forced_C_lower": "5/4=1.25"},
        "G27": {"alpha": 6, "theta": 9, "H_f_upper": 7},
    }
    out["pass"] = bool(out["q2_21set"]["valid_independent_set"] and out["H3_C_bounds"]["incompatibility_exact"])
    with open(os.path.join(OUT_ROOT, "h3_cert.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-5 H3 certification")
    print("=" * 78)
    print("21-set:", out["q2_21set"]["n_points"], "distinct", out["q2_21set"]["distinct"],
          "idx_ok", out["q2_21set"]["mapping_point_index_check"],
          "pairs", out["q2_21set"]["pair_count_checked"], "conflicts", out["q2_21set"]["conflict_count"])
    print("rho2(Q) in [", r_lower, ",", r_upper_dec, "] < theta", float(thi))
    print("C lower from r_upper:", float(c_from_upper), "exact ~", c_from_upper)
    print("C upper for theta sep at rho2=4:", float(c_upper_if_rho2_4), "gap", float(c_from_upper - c_upper_if_rho2_4))
    print("incompatibility:", out["H3_C_bounds"]["incompatibility_exact"],
          "C>=1.30819:", out["H3_C_bounds"]["C_lower_ge_1_30819"],
          "5/4 dead:", out["H3_C_bounds"]["C_eq_5_over_4_impossible"])
    print("PASS" if out["pass"] else "FAIL")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
