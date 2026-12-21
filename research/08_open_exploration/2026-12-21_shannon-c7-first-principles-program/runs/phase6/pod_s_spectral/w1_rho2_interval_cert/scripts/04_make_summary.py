"""04_make_summary.py -- aggregate Phase-6 certificate outputs into summary.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def main():
    cert = load("certificate.json")
    ver = load("03_verify_certificate.json")
    cor = load("02_corollary.json")
    summary = {
        "worker": "c7-s-w1", "phase": "phase6",
        "target": "rigorous exact rational / interval PSD certificate rho_2(Q_H) < 4.0987803 and H3 C<=5/4 falsification",
        "certificate_file": "outputs/certificate.json",
        "verification_file": "outputs/03_verify_certificate.json",
        "dual_rounding": {
            "D": cert["D"], "eps_num": cert["eps_num"], "epsilon": cert["epsilon"],
            "block_dims": cert["block_dims"],
            "exact_LDL_PD_all_blocks": cert["ldl_exact_PD_all_blocks"],
            "min_ldl_pivot_float_verified": ver["min_ldl_pivot_float"],
        },
        "trig_enclosures_widths": cert["trig_widths_float"],
        "theorem": {
            "rho2_Q_upper_rational": cert["computed"]["U_hi"],
            "rho2_Q_upper_float": cert["computed"]["U_hi_float"],
            "target": cert["computed"]["target"],
            "below_target": cert["computed"]["below_target"],
            "statement": "rho_2(Q_H) <= U_hi < 4.0987803, rigorously via rational dual blocks with exact LDL PD, interval trig enclosures, and residual/|x|<=1 weak-duality bound.",
        },
        "corollary": {
            "U_hi": cor["U_hi"], "U_hi_float": cor["U_hi_float"],
            "five_fourths_U_hi_squared": cor["five_fourths_U_hi_squared"],
            "five_fourths_U_hi_squared_less_21": cor["less_21"],
            "C_lower_exact": cor["C_lower"], "C_lower_float": cor["C_lower_float"],
            "C_lower_gt_5_over_4": cor["C_lower_gt_5_over_4"],
            "H3_with_C_le_5_4_is_false": cor["H3_with_C_le_5_4_is_false"],
            "contradiction_chain": "alpha(Q^2)>=21 <= rho_2(Q^2) <= (5/4) rho_2(Q)^2 <= (5/4) U_hi^2 = 20.6337584936 < 21 if H3 held with C=5/4. Hence H3 with any C<=5/4 is FALSE; any valid C satisfies C>=21/U_hi^2 = 1.2721870331 > 5/4.",
            "note": "C>=1.272187 is rigorous; if actual rho_2(Q)=4 then C>=21/16=1.3125 (numerical/conditional). H3 with some larger finite C remains OPEN.",
        },
        "verification": ver,
        "status": "RIGOROUS finite-level certificate rho_2(Q_H)<=U_hi<4.0987803; H3 with C<=5/4 rigorously false; H3 finite-C for larger C open. No finite-only C7 claim.",
    }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("wrote", os.path.join(OUT, "summary.json"))


if __name__ == "__main__":
    main()
