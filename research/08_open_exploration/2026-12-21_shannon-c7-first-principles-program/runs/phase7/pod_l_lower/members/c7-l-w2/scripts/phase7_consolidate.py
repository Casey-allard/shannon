#!/usr/bin/env python3
"""Phase 7 consolidation: H3 closure arithmetic and Q status."""
import json, os
OUT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/outputs"
th = 5.216754752740535
U1 = 4.0628815876049171
U2 = 4.0122175913084609
out = {
    "theta_Q": th, "theta_Q2": th * th,
    "rho2Q_upper_certificates": {"U1": U1, "U2": U2},
    "C_from_U1_if_rho2Q_sq_ge21": 21 / U1 ** 2,
    "C_from_U2_if_rho2Q_sq_ge21": 21 / U2 ** 2,
    "theta_over_4": th / 4,
    "C_rho2Q_lower_from_21_over_U2": 21 / U2,
    "C_rho2Q_lower_from_21_over_U1": 21 / U1,
    "H3_closure": ("If H3 with C: F2(Q)<=C rho2(Q). Since rho2(Q^2)>=alpha(Q^2)>=21 "
                   "and rho2(Q)<=U2, C rho2(Q)>=21/U2=5.234013241329>theta(Q). "
                   "Thus H3 cannot imply F2(Q)<theta(Q); the H3=>F2<theta route is dead. "
                   "Universal finite H3 remains open."),
    "alpha_Q2_bounds": [21, 22],
    "alpha_Gprime_bounds": [20, 21],
    "theta_Gprime_bounds": [20, 27.214530150240957],
    "theta_Gprime_SDP_status": "unsolved (27-block SDP, 42816 vars, 6759 edge orbits; Phase-4 barrier weak y~1915)",
    "fractional_Haemers_bracket": [21 ** 0.5, 6.125],
    "Theta_Q_bounds": [21 ** 0.5, th],
    "theta_theta_prime_Delsarte": [th, th, th],
    "theta_complement_Q": 9.392812643580513,
    "G_p_best_explicit_Q": 6.398402,
    "new_strict_multiplicative_bound_below_theta": "none found",
    "note": "Consolidation only; no finite number is a Theta(C7) proof."
}
with open(os.path.join(OUT, "phase7_summary.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print("wrote phase7_summary.json")
