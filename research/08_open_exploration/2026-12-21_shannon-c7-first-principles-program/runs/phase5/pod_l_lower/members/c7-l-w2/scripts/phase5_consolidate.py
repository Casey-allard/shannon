#!/usr/bin/env python3
"""Phase 5 consolidation of Q theta-tightness status (read-only report)."""
import json, math, os
OUT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/outputs"
theta = 5.216754752740535
out = {
    "phase": "5", "worker": "c7-l-w2",
    "status": "consolidation; no new strict multiplicative bound below theta(Q); theta(Gprime) SDP unsolved",
    "objects": {"theta_Q": theta, "theta_Q2": theta * theta,
                "theta_Gprime_bounds": [20, 27.214530150240957],
                "alpha_Q2_bounds_phase4_synthesis": [21, 22],
                "alpha_Gprime_bounds": [20, 21],
                "Theta_Q_bounds": [math.sqrt(21), theta]},
    "symmetry_reduction": {"Gprime_vertices": 1672, "Gprime_edges": 444588,
                           "G0_order": 72, "vertex_orbits": 45,
                           "ordered_pair_orbits": 42816, "irreps": 27,
                           "sum_d_m": 1672, "sum_m2": 42816,
                           "edge_orbit_constraints": 6759,
                           "adapted_bases_orthonormality_error": 6.359904992815139e-14},
    "functionals": {"theta": theta, "theta_prime": theta, "Delsarte_LP": theta,
                    "theta_of_complement": 9.392812643580513,
                    "G_p_best_explicit_Q_phase4": 6.398402,
                    "fractional_Haemers_bracket": [math.sqrt(21), 6.125],
                    "H3_conditional": {"required_C_lt": theta / 4,
                                       "C_5_4_sufficient": True,
                                       "H3_status": "open (Pod S Phase 4)",
                                       "consequence": "F2(Q)<=4C<=5<theta(Q); refutes equality route for Q only, not Theta(C7)<theta"},
                    "new_strict_multiplicative_below_theta": "none found"},
    "theta_Gprime_attempt": {"method": "matrix-free log-det dual barrier with 27 blocks (Phase 4)",
                              "best_feasible_y_weak": 1915.0,
                              "result": "no useful bound; SDP unsolved"},
    "notes": ["No finite claim is a Theta proof.",
              "Q theta-tightness remains open.",
              "Any strict Q/Gprime bound refutes only the finite equality candidate."]
}
with open(os.path.join(OUT, "phase5_summary.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print("wrote phase5_summary.json")
