#!/usr/bin/env python3
"""Round-2 (c),(d): exact ceilings for broader two-layer families.

Models:
  (F) General nonuniform cross-independent fibres over the outer graph
      C7^boxtimes5.  Code C subset Z7^5 x Z7^5, fibres C_a={y:(a,y) in C},
      weights w_a=|C_a| (integers >=0).  Necessary conditions:
        w_a <= A := alpha(C7^5)                              (each fibre indep.)
        sum_{a in Q} w_a <= A for every 32-clique Q of outer graph
          (Q a translate of {0,1}^5; union of fibres over Q is an
           independent set of the inner graph: within a fibre independent,
           across distinct a,a' in Q outer-adjacent => cross-independent)
        sum_a w_a <= theta(C7)^10 = 161557.9... (ambient theta ceiling).
      The pure clique-LP ceiling is exact by vertex transitivity:
        max sum w_a = |V| * A / omega = (7^5/2^5) A = 525.21875 A.
      With the ambient theta cap the ceiling is min(525.21875 A, 161557).
      Integer w_a >= 0 do not lower these enough to matter (LP value is
      fractional; integer ceiling is at most floor(525.21875 A)).

  (G) Nonuniform fibre refinement of a Gao 7-block product: each of the 7
      routing blocks is a Cartesian product of two independent role sets;
      arbitrary subsets of a block have size at most the full product, and
      the 7 full blocks are pairwise cross-independent (w07/w02 checks).
      Hence any nonuniform subfamily has size <= sum of the 7 full block
      sizes = the profile formula a12.  No nonuniform fibre can exceed a12.

  (P) Profile arithmetic for the Gao two-layer family (verified in Round 1)
      with certified A = 401 and conditional A = 367.

All ceilings are labelled: exact/rigorous where they follow from the
alpha(C7^5) bound and the fibre constraints; the record-size values are the
achieved lower bounds (not upper bounds).
"""
from __future__ import annotations
import json
import math
from fractions import Fraction as Fr
from pathlib import Path
import z7exact as Z

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
NVERT5 = 7 ** 5
OMEGA5 = 2 ** 5


def clique_lp_ceiling(A):
    exact = Fr(NVERT5 * A, OMEGA5)
    return {"A": A, "exact_rational": str(exact), "float": float(exact),
            "integer_ceiling": int(math.floor(exact)),
            "uniform_achieving_weight": A / OMEGA5}


def main():
    OUT.mkdir(exist_ok=True)
    theta10 = Z.theta_power_bound(10)
    res = {
        "theta_C7_pow10_float": theta10["float_lower"],
        "theta_C7_pow10_floor": theta10["floor"],
        "d10_threshold": 135093,
        "models": {}
    }
    # (F) fibre clique LP ceiling
    F = {}
    for A in (401, 367):
        c = clique_lp_ceiling(A)
        c["ambient_theta_floor_cap"] = theta10["floor"]
        c["ceiling_with_ambient_cap"] = min(c["integer_ceiling"], theta10["floor"])
        c["exceeds_threshold_with_ambient_cap"] = c["ceiling_with_ambient_cap"] >= 135093
        F[str(A)] = c
    res["models"]["F_general_nonuniform_fibres"] = F

    # (G) nonuniform refinements of the Gao blocks
    res["models"]["G_nonuniform_Gao_block_refinement"] = {
        "statement": "any subfamily of the 7 full Cartesian routing blocks has size <= a12 = profile product formula; nonuniform fibres cannot exceed uniform",
        "bound": "a12=(a1-t1)(a2-t2)+t1*s2+s1*t2",
        "verified_block_pairs": "21/21 cross-independent for w07 and canonical PS gadgets (sibling qd-p3-w02 s01; prior lq-p3-w07)",
    }

    # (P) profile arithmetic ceilings for the d5+d5 binary Gao family
    P = {}
    for A in (401, 367):
        tmax = A // 2
        M = A * A + tmax * tmax
        P[str(A)] = {"A": A, "t_max": tmax, "max_M": M,
                     "exceeds_threshold": M >= 135093,
                     "gap": M - 135093}
    res["models"]["P_Gao_two_layer_profile_arithmetic"] = P

    # conditional requirement if a=s=367
    res["conditional_requirement_a_s_367"] = {
        "M_formula": "367^2 + t1*t2 = 134689 + t1*t2",
        "beat_iff": "t1*t2 >= 404",
        "symmetric_t_cap_20_M": 367 ** 2 + 20 ** 2,
        "symmetric_t_cap_21_M": 367 ** 2 + 21 ** 2,
        "known_verified_profiles": {
            "w07_seed": {"profile": [367, 4, 367, 349, 9, 9], "t": 4},
            "canonical_PS": {"profile": [367, 8, 367, 322, 26, 19], "t": 8},
        },
        "best_known_two_layer_M": 134753,
    }
    # verdict
    res["verdict"] = {
        "under_alpha5_le_401": {
            "general_fibre_ceiling": F["401"]["ceiling_with_ambient_cap"],
            "profile_ceiling": P["401"]["max_M"],
            "can_reach_threshold_under_stated_bounds": True,
        },
        "under_alpha5_le_367": {
            "general_fibre_ceiling": F["367"]["ceiling_with_ambient_cap"],
            "profile_ceiling": P["367"]["max_M"],
            "can_reach_threshold_under_stated_bounds": True,
        },
        "conclusion": "No exact ceiling below 135093 follows from alpha(C7^5)<=401 or <=367 alone for either the general nonuniform-fibre model or the Gao two-layer profile model. Extra structure (e.g. a private-pair bound t<=20, or denominator/block-size rigidity) is required.",
    }
    (OUT / "two_layer_ceilings.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
