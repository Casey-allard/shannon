#!/usr/bin/env python3
"""Phase 8 status consolidation for Q theta-tightness."""
import json, math, os
OUT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/outputs"
th = 5.216754752740535
U1 = 4.0628815876049171
U2 = 4.0122175913084609
out = {
    "phase": 8, "worker": "c7-l-w2",
    "status": "consolidation; no new Phase8 sibling theta or strict multiplicative functional found; Q theta-tightness open",
    "theta_Q": th, "theta_Q2": th * th,
    "H3_closed": {"U1": U1, "U2": U2,
                  "C_from_U1": 21 / U1 ** 2, "C_from_U2": 21 / U2 ** 2,
                  "C_rho2_lower": 21 / U2, "theta_Q": th,
                  "statement": "Any H3 constant C satisfies C>=21/U2^2=1.30451879097>theta/4 and C rho2(Q)>=21/U2=5.23401324133>theta(Q); H3=>F2(Q)<theta(Q) route dead for every constant. Universal finite H3 open."},
    "theta_Gprime": {"bounds": [20, 27.214530150240957],
                     "SDP": "unsolved (27-block SDP, 42816 vars, 6759 edge orbits)"},
    "alpha_Q2": {"bounds": [21, 22], "alpha_Gprime_bounds": [20, 21],
                 "if21": {"sqrt_alpha": math.sqrt(21), "lift_size": 1029,
                          "lift_rate": 1029 ** (1 / 6), "alpha_Q3_ge": 84,
                          "alpha_Q4_ge": 441, "delta2": 1 - 21 / (th * th)},
                 "if22": {"sqrt_alpha": math.sqrt(22), "lift_size": 1078,
                          "lift_rate": 1078 ** (1 / 6), "alpha_Q3_ge": 88,
                          "alpha_Q4_ge": 484, "delta2": 1 - 22 / (th * th)}},
    "functionals": {"theta_theta_prime_Delsarte": [th, th, th],
                    "theta_complement": 9.392812643580513,
                    "G_p_best_explicit_Q": 6.398402,
                    "fractional_Haemers_bracket": [math.sqrt(21), 6.125],
                    "new_strict_multiplicative_below_theta": "none found"},
    "phase8_sibling_check": "Snapshot: phase8 pod_l members have no nonempty outputs yet; pod_s has only n2_extreme_best.npy; no new theta/Q multiplicative result available."
}
with open(os.path.join(OUT, "phase8_summary.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print("wrote phase8_summary.json")
