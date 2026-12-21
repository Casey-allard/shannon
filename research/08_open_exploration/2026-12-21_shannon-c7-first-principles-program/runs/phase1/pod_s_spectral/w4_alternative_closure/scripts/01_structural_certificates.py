#!/usr/bin/env python3
"""Phase 1 / w4: exact rational certificates and VSC relative-gap analysis.

Covers:
  * theta(C7) < 10/3 via the exact cubic t^3+7t^2-49t+49 (rational sign certificate);
  * the redundancy inequalities (theta/7)^2 < 1/3 and 2 theta/7 < 1 for C7^n, n>=2;
  * C5 analogues (sqrt5/5)^2 = 1/5 < 1/3 and 2 sqrt5/5 < 1;
  * VSC closure diagnostics from recorded VSC(C7^n) at n=1,2,3.
"""
from __future__ import annotations

import json
import math
import pathlib
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs" / "01_structural_certificates.json"

THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def p(t: Fraction) -> Fraction:
    return t ** 3 + 7 * t ** 2 - 49 * t + 49


def dp(t: Fraction) -> Fraction:
    return 3 * t ** 2 + 14 * t - 49


def main() -> None:
    out = {}
    # 1) exact cubic root bracket
    t_lo, t_hi = Fraction(3), Fraction(10, 3)
    out["theta_cubic"] = {
        "polynomial": "t^3+7t^2-49t+49",
        "p(3)": str(p(t_lo)),
        "p(10/3)": str(p(t_hi)),
        "p'(3)": str(dp(t_lo)),
        "p'(10/3)": str(dp(t_hi)),
        "p''(3)": str(6 * t_lo + 14),
        "root_in_interval_3_10_over_3": bool(p(t_lo) < 0 < p(t_hi) and dp(t_lo) > 0 and 6 * 3 + 14 > 0),
        "theta_float": THETA,
    }
    # 2) rational redundancy bounds for C7^n n>=2
    a = Fraction(10, 21)
    out["C7_redundancy_rational"] = {
        "theta_over_7_lt_10_over_21": bool(THETA / 7 < 10 / 21),
        "(theta/7)^2_lt_(10/21)^2": str(a * a),
        "(10/21)^2_lt_1/3": bool(a * a < Fraction(1, 3)),
        "2theta/7_lt_20/21_lt_1": bool(2 * THETA / 7 < 20 / 21 < 1),
        "odd_cycle_rhs_ratio_min_over_L_ge_3": "1/3 (at L=3)",
    }
    # 3) C5 analogues
    s5 = math.sqrt(5)
    out["C5_redundancy"] = {
        "sqrt5_over_5": s5 / 5,
        "(sqrt5/5)^2=1/5_lt_1/3": bool(Fraction(1, 5) < Fraction(1, 3)),
        "2sqrt5/5_lt_1": bool(2 * s5 / 5 < 1),
        "(2sqrt5/5)^2=4/5_lt_1": bool(Fraction(4, 5) < 1),
    }
    # 4) VSC relative gap analysis (recorded values)
    vsc_c7 = {1: 3.0, 2: 10.936722072597528, 3: 36.51221922042966}
    vsc_info = {}
    for n, v in vsc_c7.items():
        thn = THETA ** n
        ratio = v / thn
        root = v ** (1.0 / n)
        vsc_info[str(n)] = {
            "VSC": v,
            "theta_pow": thn,
            "ratio_rho_over_theta_pow": ratio,
            "relative_gap": 1 - ratio,
            "root": root,
            "theta_minus_root": THETA - root,
        }
    gaps = [vsc_info[str(n)]["relative_gap"] for n in (1, 2, 3)]
    out["VSC_relative_gap"] = {
        "values": vsc_info,
        "gap_ratios": {"delta2_over_delta1": gaps[1] / gaps[0], "delta3_over_delta2": gaps[2] / gaps[1]},
        "n2_to_n3_gap_shrink_factor": gaps[1] / gaps[2],
        "note": "Roots rise 3 < 3.3070715 < 3.31751384 < theta=3.3176672. Relative gaps to theta^n shrink strongly; nth root is driven to theta unless there is an exponential absolute deficit.",
    }
    # 5) hypothetical constant-c closure thresholds: need VSC(C7^n) <= c^n for infinitely many n
    thresholds = {}
    for label, c in (("c=3.30", 3.30), ("c=sqrt(11)", math.sqrt(11.0)), ("c=root_n3", vsc_c7[3] ** (1 / 3))):
        thresholds[label] = {
            "c": c,
            "c_squared": c ** 2,
            "c_cubed": c ** 3,
            "passes_n2": bool(vsc_c7[2] <= c ** 2),
            "passes_n3": bool(vsc_c7[3] <= c ** 3),
            "both_observed_powers_pass": bool(vsc_c7[2] <= c ** 2 and vsc_c7[3] <= c ** 3),
        }
    out["constant_c_closure_thresholds"] = thresholds
    out["theta_squared"] = THETA ** 2
    out["theta_cubed"] = THETA ** 3

    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2)[:3000])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
