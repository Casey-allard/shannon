#!/usr/bin/env python3
"""Entropy / fractional calibration values on C5, C7, G27.
Uses the vertex-transitive identities recorded in the prior program:
  chi_f(G)=n/alpha(G);  theta_f(G)=chi_f(complement G)=n/omega(G) (VT);
  H_K(G,U)=log chi_f(G)=log(n/alpha(G)) (record's normalization);
  exp(max_P H_K(complement G,P))=chi_f(complement G)=theta_f(G);
  max_P Marton lambda(G,P)=log theta(G).
Writes JSON receipt with --out.
"""
import sys, json, math
from calibrate_fractional import build_cycle, build_g27

def main():
    out = {}
    vals = {"C5": (5, 2, 2), "C7": (7, 3, 2), "G27": (27, 6, 3)}
    theta = {"C5": math.sqrt(5.0),
             "C7": 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
             "G27": 9.0}
    for name, (n, alpha, omega) in vals.items():
        chi_f = n / alpha
        theta_f = n / omega
        out[name] = {
            "n": n, "alpha": alpha, "omega": omega,
            "chi_f_n_over_alpha": chi_f,
            "theta_f_n_over_omega": theta_f,
            "H_K_G_uniform_log_chi_f": math.log(chi_f),
            "H_K_G_uniform_chi_f": chi_f,
            "H_K_complement_uniform_log_theta_f": math.log(theta_f),
            "H_K_complement_uniform_theta_f": theta_f,
            "upper_bound_functional_phi_K": theta_f,
            "marton_lambda_max_log_theta": math.log(theta[name]),
            "theta": theta[name],
            "theta_f_minus_theta": theta_f - theta[name],
            "passes_C5_gate": theta_f >= math.sqrt(5.0) - 1e-12 if name == "C5" else None,
            "beats_theta": theta_f < theta[name] - 1e-12,
            "separates_G27_below_9": (theta_f < 9.0) if name == "G27" else None,
        }
    out["identity_notes"] = {
        "H_K_G_uniform": "log chi_f(G) = log(n/alpha(G)) for vertex-transitive G (record normalization; C5 log(5/2), C7 log(7/3))",
        "upper_bound_ghost": "phi_K(G)=exp(max_P H_K(complement G,P))=chi_f(complement G)=theta_f(G)",
        "marton": "max_P lambda(G,P)=log vartheta(G)",
        "theta_f_C7_wall": "theta_f(C7)=7/2=3.5 > vartheta(C7)=3.3176672073940954",
    }
    out["new_candidates"] = {
        "N1_fractional_entropy_clique_cover": {
            "definition": "F_p(G)=1/min_v sum_{C ni v} p_C for p a distribution on cliques; F(G)=inf_p F_p(G)=theta_f(G).",
            "exact_multiplicativity_of_F_p": "F_{p tensor q}(G strong H)=F_p(G)F_q(H) (coverage factorizes)",
            "submultiplicativity_of_inf": "F(G strong H)<=F(G)F(H)",
            "values": {"C5": 2.5, "C7": 3.5, "G27": 9.0},
            "verdict": "collapses to theta_f; 3.5 wall on C7, does not beat theta",
        },
        "N2_hard_core_partition_function": {
            "Z_G(lambda)": "sum_{I independent} lambda^{|I|}",
            "exact_test_C5_sq_lambda2_coeff": {"Z_C5_sq_coeff_2": 200, "Z_C5_sq_coefficient_from_square": 35,
                                                "strict_supermultiplicative": True},
            "verdict": "Z is supermultiplicative on strong products (product independent sets), so no raw upper bound; exact lambda^2 coefficient falsifies submultiplicativity",
        },
    }
    print(json.dumps(out, indent=2), flush=True)
    if "--out" in sys.argv:
        with open(sys.argv[sys.argv.index("--out") + 1], "w") as f:
            json.dump(out, f, indent=2)

if __name__ == "__main__":
    main()
