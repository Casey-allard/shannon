#!/usr/bin/env python3
"""Phase 6 audit: lift/theta consequences of alpha(Q^2)=21 vs 22; H3 arithmetic."""
import json, math, os
OUT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/outputs"
th = 5.216754752740535
th2 = th * th
out = {
    "theta_Q": th, "theta_Q2": th2,
    "sqrt21": math.sqrt(21), "sqrt22": math.sqrt(22),
    "alpha_Q2_bounds": [21, 22],
    "lift_sizes_C7_6": [49 * 21, 49 * 22],
    "lift_1029_rate": 1029 ** (1 / 6),
    "lift_1078_rate": 1078 ** (1 / 6),
    "C7_lower_from_Q_sqrt21": (7 * math.sqrt(21)) ** (1 / 3),
    "C7_lower_from_Q_sqrt22": (7 * math.sqrt(22)) ** (1 / 3),
    "alpha_Q3_lower_if_21": 84, "alpha_Q3_lower_if_22": 88,
    "alpha_Q4_lower_if_21": 441, "alpha_Q4_lower_if_22": 484,
    "delta2_if_21": 1 - 21 / th2, "delta2_if_22": 1 - 22 / th2,
    "C_universal_from_C5sq": 5 / 4,
    "C_if_rho2Q_eq_4": 21 / 16,
    "C_numerical_rho2_le_4.0065661": 21 / (4.0065661 ** 2),
    "H3_C_5_4_implied_rho2Q_f2_bound": 1.25 * 4.0987803,
    "theta_over_4": th / 4,
    "theta_over_4.0987803": th / 4.0987803,
    "theta_Gprime_upper": th2,
    "theta_Gprime_lower_if_22": 21,
    "notes": [
        "If alpha(Q^2)=22 then alpha(G')=21 and theta(G')>=21; a proof theta(G')<21 would settle alpha(Q^2)=21.",
        "H3 universal C>=5/4; if rho2(Q)=4 exactly then C>=21/16=1.3125; numerical C>=1.30820158.",
        "Exact Phase-5 disjunction: rho2(Q)>=4.0987803 OR H3 with C<=5/4 fails. H3 C<=5/4 would give F2(Q)<=5.123475375<theta(Q).",
        "All finite numbers are not Theta(C7) proofs."
    ]
}
with open(os.path.join(OUT, "phase6_audit.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
