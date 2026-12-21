#!/usr/bin/env python3
"""Exact/numeric ceiling arithmetic for the d4 x d3 d=7 lift study.

Outputs ceilings.json.  All integer comparisons are exact Python big ints;
only the Lovasz-theta bound uses floating point (math.cos) as an illustrative
upper bound: theta(C7)=7cos(pi/7)/(1+cos(pi/7)) < 3.318, so
alpha(C7^4) <= floor(theta(C7)^4) = 121; even replacing 121 by the looser
integer 122 leaves the Gao ceiling unchanged? (checked explicitly below).
"""
import json
import math

import z7lib as z

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
S1 = int(math.floor(theta7 ** 4))
S2 = 33  # public/prior-exact alpha(C7^3); witness M33 exists, see README
a1, a2 = 108, 33
t1max, t2max = 6, 4

best = None
for t1 in range(0, t1max + 1):
    for t2 in range(0, t2max + 1):
        # s1 <= S1, s2 <= S2
        val = (a1 - t1) * (a2 - t2) + t1 * S2 + S1 * t2
        if best is None or val > best["M"]:
            best = {"M": val, "t1": t1, "t2": t2}
best108 = None
for t1 in range(0, t1max + 1):
    for t2 in range(0, t2max + 1):
        val = (a1 - t1) * (a2 - t2) + t1 * S2 + 108 * t2
        if best108 is None or val > best108["M"]:
            best108 = {"M": val, "t1": t1, "t2": t2}
best122 = None
for t1 in range(0, t1max + 1):
    for t2 in range(0, t2max + 1):
        val = (a1 - t1) * (a2 - t2) + t1 * S2 + 122 * t2
        if best122 is None or val > best122["M"]:
            best122 = {"M": val, "t1": t1, "t2": t2}

out = {
    "theta_C7": theta7,
    "theta_C7_pow4": theta7 ** 4,
    "alpha_C7_pow4_upper_floor": S1,
    "alpha_C7_pow3_known_exact": 33,
    "pure_product_d4xd3": a1 * a2,
    "gao_hetero_formula": "a12=(a1-t1)(a2-t2)+t1*s2+s1*t2",
    "gao_ceiling_using_theta4_121": best,
    "gao_ceiling_if_alpha4_108": best108,
    "gao_ceiling_using_looser_122": best122,
    "d7_threshold_to_beat_baseline": z.threshold(7),
    "baseline_relation_M3566": z.baseline_relation(3566, 7),
    "baseline_relation_M3686": z.baseline_relation(3686, 7),
    "baseline_relation_M3904": z.baseline_relation(3904, 7),
    "twisted_full_fibre_base_independent_bound": {
        "M_max_at_A0_108": 108 * 33,
        "M_max_theta_bound": S1 * 33,
    },
    "twisted_two_layer_translate_bound": {
        "s_max": 16,
        "reason": "2s <= alpha(C7^3)=33",
        "M_max_with_two_independent_bases_108": 16 * (108 + 108),
        "M_max_with_two_independent_bases_theta121": 16 * (121 + 121),
        "note": "even with alpha(C7^4)<=121 this is 3872 < 3904",
    },
}
(z.AGENT_DIR / "ceilings.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
