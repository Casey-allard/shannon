"""04_make_summary.py -- aggregate Phase-4 / w1 outputs into summary.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def main():
    basic = load("01_q_basic.json")
    rho = load("02_rho2_q.json")
    dual = load("03_rho2_dual_cert.json")
    theta_q = 5.216754752740535
    rho_val = rho["solvers"]["SCS"]["value"]
    summary = {
        "worker": "c7-s-w1", "phase": "phase4",
        "target": "Q_H = Q_{<(1,2,3)>}, normal Cayley graph on Z7^2 (49 vertices, 637 edges, 26-regular)",
        "graph": basic["graph"],
        "theta_calibration": {
            "theta_full_CLARABEL": basic["theta"]["full_CLARABEL"],
            "theta_full_SCS": basic["theta"]["full_SCS"],
            "theta_prime_full_CLARABEL": basic["theta"]["theta_prime_full_CLARABEL"],
            "theta_prime_full_SCS": basic["theta"]["theta_prime_full_SCS"],
            "circulant_LP_theta": basic["theta"]["circulant_LP_theta"],
            "circulant_LP_theta_prime": basic["theta"]["circulant_LP_theta_prime"],
            "exact_formula": "theta(Q)=theta(C7)^3/7=5.216754752740535",
            "theta_Q_squared": theta_q ** 2,
            "theta_prime_equals_theta_reason": "translation-invariant theta LP has an optimal circulant X with all entries f_d>=0 (circulant_LP_theta_prime optimum equals theta with f>=0), giving an explicit nonnegative optimal X; hence Schrijver theta'=theta.",
        },
        "rho2_Q": {
            "CLARABEL": rho["solvers"]["CLARABEL"],
            "SCS": rho["solvers"]["SCS"],
            "reconstruction_min_eig_M": rho["reconstruction"]["min_eig_M"],
            "basis_size_full": rho["reconstruction"]["basis_size"],
            "orbit_counts": rho["orbit_counts"],
            "n_variables": rho["n_variables"],
            "blocks": rho["blocks"],
            "exact_lower_bound_alpha": 4,
            "finding": "rho_2(Q)=4=alpha(Q) numerically; strict finite-level separation from theta(Q)=5.216754752740535 by 1.21675475.",
        },
        "rho2_dual_certificate": dual,
        "other_relaxations": {
            "inertia_bound": basic["adjacency_spectrum"]["inertia_bound_n0_plus_min"],
            "inertia_spectrum_counts": {k: basic["adjacency_spectrum"][k] for k in ["n_positive", "n_zero", "n_negative"]},
            "fractional_clique_cover": basic["graph"]["frac_clique_cover_N_over_omega"],
            "ESH_k3": "not computed in wrap budget",
            "Terwilliger_3point": "not computed",
            "PSD_box_Phi_box": "not computed here (w3 nonconic track)",
            "Haemers_minrank": "Phase-2/Pod-L record: probes find no rank <=5; not recomputed here",
            "Lovasz_theta_derived_graphs": "not computed",
        },
        "conditional_all_n": {
            "H3_for_rho2": "rho2(G boxtimes H) <= C rho2(G)rho2(H), open (Phase-1 w2; C>=5/4 forced by C5^2).",
            "implication": "If H3 holds with C, then F_2(Q)=lim rho2(Q^n)^{1/n} <= C rho2(Q)=4C. C=5/4 gives 5 < theta(Q)=5.216754752740535; required C<theta(Q)/4=1.3041886882.",
            "caveat": "Theta(Q)<=F_2(Q) is an upper bound for Q_H, not Theta(C7)<theta(C7). The equality-branch implication was Theta(Q)=theta(Q) => Theta(C7)=theta; a proof Theta(Q)<theta(Q) would refute that route, not give a C7 upper bound.",
        },
        "calibration": basic["calibration"],
        "status": {
            "rho2_Q_equals_4": "numerical two-solver SDP + full moment reconstruction (min eig ~ -2e-8) + exact alpha lower bound 4; numerical dual residual bound ~4.007<theta; no exact rational PSD certificate attempted.",
            "theta_prime_equals_theta": "verified full SDP and translation-invariant LP; explicit nonnegative optimal circulant f.",
        },
    }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("wrote", os.path.join(OUT, "summary.json"))


if __name__ == "__main__":
    main()
