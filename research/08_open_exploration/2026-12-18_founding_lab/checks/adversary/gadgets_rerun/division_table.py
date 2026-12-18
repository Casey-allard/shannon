#!/usr/bin/env python3
"""Division and W32.3 checks for the auxiliary-gadget seat.

Reproduces every number quoted in seats/gadgets.md.  No solver is called here:
the exact alpha values are read from the exact branch-and-bound / slice-DP
scripts in this directory and from prior art (cited in the report).
"""
from __future__ import annotations
import json, math, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gadget_checks as g

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
TH5 = math.sqrt(5.0)
LOWER = 3.2588407547461085
UPPER = 3.3176672073940954

def main():
    out = {}
    out["constants"] = {
        "theta7": TH7, "theta7bar": TH7C, "theta5": TH5,
        "theta7_times_sqrt5": TH7 * TH5,
        "theta7_times_9": 9 * TH7,
        "six_theta7": 6 * TH7,
        "theta7_times_6": 6 * TH7,
        "seven_theta7": 7 * TH7,
        "theta7bar_times_theta7": TH7C * TH7,
        "7_over_sqrt5": 7.0 / TH5,
        "7_over_theta7": 7.0 / TH7,
        "3.5_times_sqrt5": 3.5 * TH5,
        "theta7bar_sq": TH7C ** 2,
        "theta7_over_3": TH7 / 3,
    }
    # H=G27: Theta in [alpha=6, 7] (Haemers upper); theta=9.
    out["G27"] = {
        "alpha": 6, "theta": 9, "Theta_lower": 6, "Theta_upper": 7,
        "theta_product": 9 * TH7,
        "U_theta_over_L6": 9 * TH7 / 6,
        "U_theta_over_7": 9 * TH7 / 7,
        "clique_cover_U_upper": 3.5 * 7,
        "clique_cover_over_L6": 3.5 * 7 / 6,
        "threshold_U_L6": 6 * TH7,
        "threshold_U_L7": 7 * TH7,
        "alpha_product_exact": 19,
        "alpha_product_div_L6": 19 / 6,
        "alpha_product_div_thetaH": 19 / 9,
        "alpha_product_div_7": 19 / 7,
    }
    # H=C5
    out["C5"] = {
        "Theta": TH5, "theta": TH5,
        "theta_product": TH7 * TH5,
        "threshold_U": TH7 * TH5,
        "alpha_product_exact": 7,
        "alpha_product_div_sqrt5": 7 / TH5,
        "clique_cover_product_bound": 3.5 * TH5,
    }
    # H=C7bar
    out["C7bar"] = {
        "alpha": 2, "alpha_sq": 4, "Theta_lower_from_alpha": math.sqrt(4),
        "theta": TH7C,
        "theta_product": 7.0,
        "Theta_product_exact": 7,
        "alpha_product_exact": 7,
        "7_over_alpha": 7 / 2,
        "7_over_theta_bar": 7 / TH7C,
        "required_L_for_strict_with_U7": 7 / TH7,
    }
    # H=K_m: Theta=theta=1, alpha(C7 x K_m)=3
    out["Km"] = {"Theta": 1, "theta": 1, "alpha_product": 3,
                 "alpha_product_div_ThetaH": 3.0, "theta_product": TH7,
                 "theta_product_div_L": TH7}
    # Kneser: alpha=Theta=theta=binom(n-1,k-1)
    out["kneser"] = {
        "KG52": {"alpha_theta_Theta": 4, "alpha_product_exact": 12, "ratio": 12/4},
        "KG62": {"alpha_theta_Theta": 5, "alpha_product_exact": 15, "ratio": 15/5},
        "KG72": {"alpha_theta_Theta": 6, "alpha_product_exact": 18, "ratio": 18/6},
        "KG73": {"alpha_theta_Theta": 15},
        "theta_products": {"KG52": 4*TH7, "KG62": 5*TH7, "KG72": 6*TH7, "KG73": 15*TH7},
    }
    # W32.3 window and feasible test values
    w32 = {
        "window": [TH7C, TH5],
        "window_lower": TH7C, "window_upper": TH5,
        "7_over_lower_PhiC7": 7 / TH7C,
        "allowed_phiC7_at_phibarsqrt5": [7 / TH5, TH7],
        "allowed_phiC7bar_at_PhiC7_lower": [7 / LOWER, TH5],
        "example_feasible_pair": [3.3, 7 / 3.3],
        "example_product": 7.0,
        "certified_lower_in_allowed_interval": (7 / TH5 < LOWER < TH7),
        "example_pair_in_window": (TH7C < 7 / 3.3 <= TH5),
        "min_phibar_at_certified_lower": 7 / LOWER,
    }
    f = [0, 1, 2, 3, 4, 3, 4]
    c5_adj = lambda a, b: ((a - b) % 5) in (1, 4)
    hom_ok = all(c5_adj(f[i], f[(i + 1) % 7]) for i in range(7))
    w32["C7_to_C5_homomorphism_verified"] = hom_ok
    assert hom_ok
    out["W32_3"] = w32
    out["quantifier_warnings"] = {
        "C7xC5_alpha_div_sqrt5_below_lower": (7 / TH5 < LOWER),
        "C7xG27_alpha_div_6_below_lower": (19 / 6 < LOWER),
        "C7xKm_alpha_div_1_below_lower": (3.0 < LOWER),
        "C7xKG52_alpha_div_4_below_lower": (12 / 4 < LOWER),
        "C7xKG62_alpha_div_5_below_lower": (15 / 5 < LOWER),
        "C7xKG72_alpha_div_6_below_lower": (18 / 6 < LOWER),
    }
    assert abs(TH7 * TH7C - 7) < 1e-12
    assert w32["certified_lower_in_allowed_interval"]
    assert w32["example_pair_in_window"]
    assert w32["allowed_phiC7bar_at_PhiC7_lower"][0] < TH5
    assert out["G27"]["threshold_U_L6"] < 9 * TH7
    assert out["G27"]["U_theta_over_L6"] > TH7
    assert out["C7bar"]["7_over_theta_bar"] > TH7 - 1e-12
    assert all(out["quantifier_warnings"].values())
    p = HERE / "generated" / "division_results.json"
    with open(p, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))
    print("saved", p)

if __name__ == "__main__":
    main()
