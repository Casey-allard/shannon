#!/usr/bin/env python3
"""Phase 2 / w4: asymmetric enlargement C_lambda and minimal Kbar2 obstructions.

C_lambda(G) = down-closed convex hull of TH(Gbar) union lambda * VP(G), 0 < lambda <= 1,
where TH is the theta body (orthogonality on edges of Gbar) and VP(G) is the
vertex-packing corner of G (conv of independent-set indicators of G).

For vertex-transitive G:
  max geo C_theta(G) = 1/theta(G),   max geo VP(G) = alpha(G)/n,
so max geo C_lambda(G) = max(1/theta(G), lambda*alpha(G)/n),
    f_lambda(G) = 1 / max(1/theta(G), lambda alpha(G)/n).

Exact Kbar2: C(Kbar2)=conv(simplex {x>=0:x1+x2<=1} union lambda [0,1]^2);
C(K1)=[0,1]; the direct sum C(K1) (+) C(K1) is the simplex.  For lambda>1/2 the point
(lambda,lambda) lies in C_lambda(Kbar2) but has sum 2lambda>1, proving C3 fails.
"""
from __future__ import annotations

import json
import math
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "01_asymmetric_enlargement.json"
TH5 = math.sqrt(5.0)
TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
TH7B = 7.0 / TH7  # theta(C7bar) = 1+1/cos(pi/7)


def f_vt(n, alpha, theta, lam):
    base = 1.0 / theta
    return 1.0 / max(base, lam * alpha / n)


def main():
    out = {}
    # thresholds
    th = {
        "C5_tight_lambda_max": TH5 / 2.0,
        "C7_below_theta_lambda_min": 7.0 / (3.0 * TH7),
        "C7_validity_lambda_max": 7.0 / 9.0,
        "Kbar2_validity_C3_lambda_max": 0.5,
        "G27_validity_lambda_max": 27.0 / (2.0 * 6.0) * 0.5 if False else 3.0 / 4.0,
        "C7xbar7_product_lambda_max": 7.0 / (3.0 * TH7),
    }
    out["thresholds"] = th
    out["exact_incompatibility"] = {
        "C7_below_theta_requires_lambda_gt": th["C7_below_theta_lambda_min"],
        "Kbar2_C3_validity_requires_lambda_le": 0.5,
        "gap": th["C7_below_theta_lambda_min"] - 0.5,
        "no_lambda_satisfies_both": bool(th["C7_below_theta_lambda_min"] > 0.5),
    }
    # sample lambda values and values on calibration graphs
    lam_samples = [0.25, 0.5, 0.6, 0.7, 7.0 / (3.0 * TH7), 0.71, 0.75, 7.0 / 9.0, 1.0]
    rows = {}
    specs = {"C5": (5, 2, TH5), "C7": (7, 3, TH7), "C7bar": (7, 2, TH7B),
             "Kbar2": (2, 2, 2.0), "G27": (27, 6, 9.0)}
    for lam in lam_samples:
        key = f"{lam:.8f}"
        rows[key] = {}
        for g, (n, a, thg) in specs.items():
            val = f_vt(n, a, thg, lam)
            rows[key][g] = val
        # product f(C7)*f(C7bar)
        rows[key]["C7_times_C7bar"] = rows[key]["C7"] * rows[key]["C7bar"]
        rows[key]["C5_tight"] = bool(abs(rows[key]["C5"] - TH5) < 1e-12)
        rows[key]["C7_below_theta"] = bool(rows[key]["C7"] < TH7 - 1e-12)
        rows[key]["Kbar2_valid"] = bool(rows[key]["Kbar2"] >= 2.0 - 1e-12)
        rows[key]["G27_valid"] = bool(rows[key]["G27"] >= 6.0 - 1e-12)
    out["sample_values"] = rows
    # exact Kbar2 witness
    out["Kbar2_C3_witness"] = {
        "definition": "C_lambda(Kbar2)=conv(simplex_2 union lambda*[0,1]^2)",
        "direct_sum_C_lambda(K1)(+)C_lambda(K1)": "simplex {x>=0: x1+x2<=1}",
        "witness_point": "(lambda, lambda)",
        "belongs_to_C_lambda_Kbar2": "yes (lambda*(1,1) in lambda VP(Kbar2))",
        "sum": "2*lambda > 1 whenever lambda>1/2",
        "hence_not_in_direct_sum": "yes for lambda>1/2",
        "f_lambda_Kbar2_for_lambda_gt_half": "1/lambda < 2 = alpha(Kbar2)",
    }
    # other wrong-side operations killed on Kbar2
    out["Kbar2_wrong_side_ops"] = {
        "TH(G) (wrong side)": {"C(Kbar2)": "[0,1]^2 cube", "val f": 1.0, "alpha": 2,
                                "reason": "max geo 1; contains (1,1)"},
        "VP(G) (wrong side)": {"C(Kbar2)": "[0,1]^2 square", "val f": 1.0, "alpha": 2,
                               "reason": "max geo 1; C3 fails (1,1) vs simplex"},
        "C_theta(G)* (antiblocker of theta corner)": {
            "C(Kbar2)": "(simplex)* = cube [0,1]^2", "val f": 1.0, "alpha": 2,
            "reason": "antiblocker of simplex is cube; max geo 1; C3 fails"},
        "C_theta(Gbar)=TH(G)": {"val f": 1.0, "alpha": 2, "reason": "same as TH wrong side"},
    }
    # G27 quality window for the family: f<=7 while valid alpha=6
    out["G27_quality_window"] = {
        "f_lambda_G27_for_lambda_gt_half": "9/(2 lambda)",
        "valid_lambda_le": 0.75,
        "f_le_7_requires_lambda_ge": 9.0 / 14.0,
        "window": "[9/14, 3/4] passes G27 validity and G27<=7, but lambda>1/2 already kills Kbar2/C3",
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2)[:4000])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
