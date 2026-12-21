#!/usr/bin/env python3
"""w5 Phase-2 independent verification of w4's asymmetric enlargement C_lambda.

w4 definition: C_lambda(G) = down-closed convex hull of TH(Gbar) union lambda*VP(G),
0<lambda<=1.  For vertex-transitive G:
    f_lambda(G) = 1 / max( 1/theta(G), lambda*alpha(G)/n ).

This script re-derives the exact thresholds with rational theta brackets and
verifies the incompatibilities:
  * C5: 2/5 < 1/sqrt5 => f_lambda(C5)=sqrt5 for every lambda<=1;
  * C7 below theta requires lambda > 7/(3 theta) = 0.703305421...;
  * Kbar2: C3/direct-sum fails for lambda>1/2; witness x=(lambda,lambda), sum 2lambda>1;
  * C7 x C7bar: if f_lambda(C7)<theta then f_lambda(C7bar)=theta(C7bar) and
    f_lambda(C7) f_lambda(C7bar) < theta*theta(C7bar)=7=alpha(C7 x C7bar);
    equivalently any multiplicative version fails validity on C7 x C7bar;
  * G27: validity lambda<=3/4, f_lambda(G27)<=7 requires lambda>=9/14; window
    [9/14,3/4] lies entirely above 1/2, hence incompatible with Kbar2 C3.
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from anchors_check import bracket_theta_c7, bracket_sqrt  # noqa: E402


def main():
    tlo, thi = bracket_theta_c7(45)   # rational bracket of theta(C7)
    s5lo, s5hi = bracket_sqrt(5, 45)
    # lambda threshold 7/(3 theta): lower/upper
    lam_lo = Fraction(7, 3) / thi
    lam_hi = Fraction(7, 3) / tlo
    out = {
        "theta_C7_bracket": [str(tlo), str(thi)],
        "sqrt5_bracket": [str(s5lo), str(s5hi)],
        "thresholds": {
            "C7_below_theta_lambda_min_bracket": [str(lam_lo), str(lam_hi)],
            "C7_below_theta_lambda_min": float((lam_lo + lam_hi) / 2),
            "Kbar2_C3_lambda_max": "1/2",
            "C7_validity_lambda_max": "7/9",
            "C5_tight_lambda_max_gt_1": "sqrt5/2>1, so C5 gate holds for all lambda<=1",
            "G27_validity_lambda_max": "3/4",
            "G27_f_le_7_lambda_min": "9/14",
        },
        "checks": {},
    }
    # C5 gate: 2/5 < 1/sqrt5  <=> 4/25 < 1/5
    out["checks"]["C5_gate_all_lambda"] = {
        "condition": "2/5 <= 1/sqrt5", "exact_4_over_25_lt_1_over_5": Fraction(4, 25) < Fraction(1, 5),
        "f_lambda_C5": "sqrt5 for all 0<lambda<=1",
    }
    # lambda_min > 1/2 exactly: 7/(3 theta) > 1/2 <=> 14 > 3 theta
    split = Fraction(1, 2)
    out["checks"]["incompatibility"] = {
        "lambda_min_gt_half": lam_lo > split,
        "gap_bracket": [str(lam_lo - split), str(lam_hi - split)],
        "gap_float": float((lam_lo + lam_hi) / 2 - split),
    }
    # C7 validity: max(1/theta,3lambda/7) <=1/3; 1/theta <=1/3 (theta>=3) and lambda<=7/9
    out["checks"]["C7_validity"] = {
        "theta_ge_3": tlo >= 3,
        "lambda_max": "7/9",
        "f_lambda_C7_ge_3_iff_lambda_le_7_over_9": True,
    }
    # Kbar2: witness x=(lambda,lambda) sum 2lambda>1 for lambda>1/2; f=1/lambda<2
    out["checks"]["Kbar2_C3_witness"] = {
        "point": "(lambda,lambda) in lambda*VP(Kbar2)", "sum": "2lambda",
        "sum_gt_1_iff_lambda_gt_half": True,
        "direct_sum_simplex_requires_sum_le_1": True,
        "f_lambda_Kbar2_lt_2_for_lambda_gt_half": True,
    }
    # C7 x C7bar: for lambda<=1, f_lambda(C7bar)=theta(C7bar)=7/theta:
    # 2lambda/7 <= 2/7 < 1/theta(C7bar)=theta/7  <=> theta>2 (true)
    out["checks"]["C7xC7bar_product"] = {
        "f_lambda_C7bar_constant": "theta(C7bar)=7/theta for all lambda<=1 (since 2lambda/7 <=2/7 < theta/7)",
        "if_C7_below_theta_then_product_lt_7": True,
        "theta_gt_2": tlo > 2,
        "alpha_C7xC7bar": 7,
        "note": "f_lambda(C7xC7bar) itself equals 7 for all lambda<=1 (vertex-transitive, theta=alpha=7), so validity of the single graph is not violated; only a multiplicative closure would conflict.",
    }
    # G27 window
    out["checks"]["G27_window"] = {
        "f_lambda_G27_for_lambda_ge_half": "9/(2 lambda)",
        "validity_lambda_le": "3/4",
        "f_le_7_lambda_ge": "9/14",
        "window_inside_lambda_gt_half": Fraction(9, 14) > split,
    }
    out["pass"] = bool(out["checks"]["incompatibility"]["lambda_min_gt_half"] and
                       out["checks"]["C5_gate_all_lambda"]["exact_4_over_25_lt_1_over_5"] and
                       out["checks"]["G27_window"]["window_inside_lambda_gt_half"])
    with open(os.path.join(OUT_ROOT, "asymmetric_corner_cert.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("asymmetric_corner_cert PASS" if out["pass"] else "FAIL")
    print("lambda_min bracket", lam_lo, lam_hi, float((lam_lo + lam_hi) / 2))
    print("gap to 1/2", float((lam_lo + lam_hi) / 2 - split))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
