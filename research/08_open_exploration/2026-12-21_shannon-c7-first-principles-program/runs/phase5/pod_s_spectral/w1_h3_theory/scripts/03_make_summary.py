"""03_make_summary.py -- aggregate Phase-5 / w1 outputs into summary.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def main():
    census = load("01_square_census_n6.json")
    q2 = load("02_verify_q2_c_lower.json")
    summary = {
        "worker": "c7-s-w1", "phase": "phase5", "target": "H3 for rho_2: rho_2(G boxtimes H) <= C rho_2(G) rho_2(H)",
        "Q2_correction": q2,
        "small_graph_census": census["summary"],
        "named_graph_square_lower_bounds": {
            "note": "alpha(G^2) exact MILP; rho2(G)=alpha(G) for all these graphs (phase1-4), so alpha(G^2)/alpha(G)^2 is a lower bound on rho2(G^2)/(rho2(G)^2); exploratory run recorded here.",
            "C5": {"alpha": 2, "alpha_G2": 5, "ratio": 1.25},
            "C7": {"alpha": 3, "alpha_G2": 10, "ratio": 10 / 9},
            "C9": {"alpha": 4, "alpha_G2": 18, "ratio": 18 / 16},
            "C10": {"alpha": 5, "alpha_G2": 25, "ratio": 1.0},
            "C11": {"alpha": 5, "alpha_G2": 27, "ratio": 27 / 25},
            "C12": {"alpha": 6, "alpha_G2": 36, "ratio": 1.0},
            "C7bar": {"alpha": 2, "alpha_G2": 4, "ratio": 1.0},
            "C9bar": {"alpha": 2, "alpha_G2": 4, "ratio": 1.0},
            "C10bar": {"alpha": 2, "alpha_G2": 4, "ratio": 1.0},
            "C11bar": {"alpha": 2, "alpha_G2": 4, "ratio": 1.0},
            "Petersen_complement": {"alpha": 2, "alpha_G2": 5, "ratio": 1.25},
            "Grotzsch_complement": {"alpha": 2, "alpha_G2": 5, "ratio": 1.25},
            "Mycielski_complement_M2_M3": {"alpha": 2, "alpha_G2": [5, 5], "ratio": 1.25},
            "Q_H": {"alpha": 4, "alpha_G2_lower": 21, "ratio_lower_with_rho2_le_4.00657": q2["C_lower_from_rho2_upper"], "ratio_lower_if_rho2_4": 1.3125},
        },
        "theory_status": {
            "H3_finite_C": "OPEN. No general proof and no unbounded-ratio family found.",
            "trivial_upper": "rho2(G boxtimes H) <= theta(G) theta(H), so R(G,H)<=d(G)d(H), d=theta/rho2. A universal finite bound on d is not known/proved; Mycielski complements have rho2=2 and theta 2.236,2.400,2.529,2.639 at n=5,11,23,47 (d up to 1.3195), so d is not obviously bounded by a small constant.",
            "exact_partial_theorem": "If theta(G)=rho2(G) and theta(H)=rho2(H) (in particular if both are theta-tight: theta=alpha=rho2), then rho2(G boxtimes H) <= theta(G)theta(H)=rho2(G)rho2(H) and supermultiplicativity gives equality; so R=1. Perfect graphs and Kneser graphs (theta=alpha) are in this class. Q is NOT in this class (rho2=4<theta=5.2168).",
            "class_with_theta_eq_rho2": "Graphs with theta=rho2 (e.g. C5^2, Kneser, perfect) give ratio 1 in every pair among them.",
            "falsifier": "A sequence G_n with rho2(G_n^2)/(rho2(G_n)^2) unbounded (or pair ratio unbounded) refutes finite C. A single pair with ratio > C disproves that C. The Q lower bound 21/(4.00657^2)=1.308199 already exceeds theta(Q)/4=1.304188688, killing the Phase-4 conditional all-n bound F_2(Q)<=4C<theta(Q).",
            "lower_bound_best": "C >= 21/(4.00657^2)=1.308199... (rigorous numerical upper rho2(Q)<=4.00657 from phase4); if rho2(Q)=4 then C>=21/16=1.3125. C=5/4 is excluded.",
        },
        "calibration": {
            "C5": {"rho2": 2, "theta": 5 ** 0.5, "alpha": 2, "rho2_C5_squared": 5, "ratio": 1.25},
            "G27": {"alpha": 6, "rho2": 6, "theta": 9, "Hf_upper": 7},
        },
        "status": "no finite-C proof and no unbounded-ratio family; exact lower bound C>=1.308199 (Q^2 21-set) > theta(Q)/4, so Phase-4 conditional dead; H3 remains open.",
    }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("wrote", os.path.join(OUT, "summary.json"))


if __name__ == "__main__":
    main()
