"""07_make_summary.py -- aggregate the machine-readable outputs of this worker."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def main():
    lam = load("01_lambda_c5.json")
    th = load("02_weighted_theta.json")
    al = load("03_exact_weighted_alpha.json")
    du = load("04_lambda_dual_cert.json")
    cal = load("05_calibration.json")
    tc = load("06_type_class_calibration.json")

    summary = {
        "worker": "c7-s-w1",
        "pod": "c7-pod-s",
        "topic": "weighted-C5 / type-adaptive route; reduction audit; lambda constants; pinned theta/Haemers functional",
        "conventions": {
            "log": "natural logarithm",
            "C5": "vertices 0..4, edges (i,i+1 mod 5)",
            "q": [359, 19, 8, 8, 348], "sum_q": 742,
            "Pstar_theta_optimal": [0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087],
            "Pstar_q_normalized_WRONG_for_theta_optimum": [x / 742 for x in [359, 19, 8, 8, 348]],
            "lambda_definition": "Marton theta-body entropy H_{TH(C5)}(P) = H(P)+max_{x in TH(C5)} sum P_i log x_i (edge-orthogonal theta body / H22 SDP).",
        },
        "lambda": {
            "U": {"lambda_exact": 0.5 * __import__("math").log(5.0),
                  "lambda_SDP": lam["results"]["U"]["lambda_H22_edge_zero"],
                  "H": lam["results"]["U"]["H"]},
            "P2": {"P": [2 / 7, 1 / 7, 1 / 7, 1 / 7, 2 / 7],
                   "lambda_SDP": du["P"]["P2"]["lambda_primal_SDP"],
                   "lambda_dual": du["P"]["P2"]["lambda_dual_at_w"],
                   "dual_w": du["P"]["P2"]["dual_w"],
                   "H": du["P"]["P2"]["H"]},
            "Pstar": {"P": du["P"]["Pstar"]["P"],
                      "lambda_SDP": du["P"]["Pstar"]["lambda_primal_SDP"],
                      "lambda_dual_at_q": du["P"]["Pstar"]["lambda_dual_at_q"],
                      "H": du["P"]["Pstar"]["H"],
                      "lambda_other_convention_sigmaP": du["P"]["Pstar"].get("lambda_record")},
        },
        "weighted_theta": {
            "theta_w_Pstar_CLARABEL": th["theta"]["q_Pstar"]["solvers"]["CLARABEL"]["theta"],
            "theta_w_Pstar_SCS": th["theta"]["q_Pstar"]["solvers"]["SCS"]["theta"],
            "theta_w_uniform": th["theta"]["q_uniform"]["solvers"]["CLARABEL"]["theta"],
            "exact_rational_bracket_Pstar": th["exact_certificates"]["q_Pstar"],
            "fifth_root_Pstar": th["theta"]["q_Pstar"]["fifth_root"],
            "p_from_SDP": th["theta"]["q_Pstar"]["p_record_comparison"]["p_from_SDP"],
            "p_record": th["theta"]["q_Pstar"]["p_record_comparison"]["p_record"],
            "max_abs_p_diff": th["theta"]["q_Pstar"]["p_record_comparison"]["max_abs_diff"],
        },
        "exact_weighted_alpha": {
            "alpha_m1": al["m1"]["alpha_w"],
            "alpha_m2": al["m2"]["alpha_w"],
            "alpha_m3": al["milp_m3"]["witness_weight_exact"],
            "m3_milp_status": al["milp_m3"]["status"],
            "m3_mip_gap": al["milp_m3"]["mip_gap"],
            "rates": al["rates"],
            "thresholds": al["thresholds"],
        },
        "new_functional": {
            "name": "F_pin = min(F_theta, F_{H_f^{F2}})  (theta-pinned fractional-Haemers refinement)",
            "definition": "F_theta(G,P)=logarithmic probabilistic refinement of Lovasz theta (=Marton entropy for C5); F_{H_f^{F2}} is the refinement of the fractional-Haemers spectral point H_f^{F2}; F_pin=min of the two; f_pin(G)=max_P exp(F_pin(G,P)).",
            "proved": [
                "alpha(G^n[T_P^n]) <= exp(n F_pin(G,P)+o(n)) for every finite graph G and type P (squeeze between two valid upper bounds).",
                "F_pin(C5,U)=log sqrt5 exactly; f_pin(C5)=sqrt5 exactly (uniform C5 pin).",
                "F_pin is concave in P and monotone in the cohomomorphism (type-respecting) order (min preserves both pointwise inequalities).",
                "f_pin(G27)<=H_f^{F2}(G27)<=7<9=theta(G27) (positive control passes for the underlying spectral point).",
                "no finite-level drop on exact type classes n<=4 (theta=alpha on all 120 types) and at n=6 type (2,1,1,1,1) (alpha=45).",
            ],
            "assumed_or_missing": [
                "evaluation lemma: exists P (candidate p*) with F_{H_f^{F2}}(C5,P) < lambda(C5,P) (uniform-in-n upper bound on H_f of type classes).",
                "tensor subadditivity (Vrana P2) for F_pin: it does NOT follow from min; equivalently f_pin is not known to be a spectral point.",
            ],
            "killed_or_excluded": [
                "W32.3 exclusion: F_pin<=F_theta pointwise, so f_pin<=theta pointwise. Any spectral point f with f<=theta cannot satisfy f(C7)<theta(C7), because f(C7bar)<=theta(C7bar)=7/theta(C7) would give f(C7)f(C7bar)<7. Hence F_pin cannot be a strict Theta(C7) engine as a spectral point.",
            ],
            "status": "LIVE for weighted-C5 fixed-type gap; EXCLUDED (by W32.3) as a pointwise-theta-dominated spectral-point route to Theta(C7)<theta.",
        },
        "secondary_relaxations": {
            "schrijver_theta_prime": "equals theta on C5,C5bar,C7,C7bar,G27 and on all exact type graphs n<=4; no separation found.",
            "lasserre_L2_lab": {"C5": 2.000000033959, "C7": 2.999999995856,
                                 "note": "finite laboratory only; not submultiplicative; type-class values not computed."},
        },
        "reduction_audit": {
            "recorded_step21_claim": "spectral_synth/README.md L120 and STEP21_SYNTHESIS.md L89-93: C(C5,p*)<lambda(C5,p*) => Theta_w(P*)<theta_w(P*) => Theta(C7)<theta(C7).",
            "actual_step19_letter_inequality": "STEP19 L56: Theta(C7)^5 >= Theta_w(H6)  (LOWER bound on Theta(C7), not upper).",
            "actual_step19_D2": "r3_dual_prover.md L145-183 / STEP19 L132-146: Theta_w(P*) <= Theta_w(H6) <= 322+Theta_w(Q); an upper bound on P*/H6/Q, not on C7.",
            "gap": "No recorded inequality bounds Theta(C7) above by Theta_w(P*) or Theta_w(H6). The Step21 Bridge A line 'Theta(C7) <= Theta_w(H6)' inverts the proved inequality and drops the fifth power. Zuiddam's theorem only produces a spectral point below theta on C7 if Theta(C7)<theta(C7) is ALREADY known. Hence the fixed-type gap -> Theta(C7)<theta implication is NOT established.",
            "valid_part": "A strict gap at the unique maximizer p* of lambda(C5,P)+P.log q yields Theta_w(C5[q])<theta_w(C5[q]) (weighted-pentagon gap), and a spectral point f with f(C5[q])<theta_w(C5[q]) exists by Zuiddam; but f(C7) is uncontrolled.",
            "normalization_errata": [
                "q=(359,19,8,8,348) sums to 742, not 725 (lead message typo; W-01 has 742).",
                "p* in W-01/H22 is the theta-optimal type (gradient), NOT q/|q|; q/742=(0.483827,0.025606,0.010782,0.010782,0.469003).",
                "W-01 prose says orthonormal representation of C5 uses nonadjacent-orthogonal vectors; that convention gives lambda(C5,sigma_*P) (e.g. 0.789830 for P2, 0.604266 for p*), while the reported numbers 0.141752247105 / 0.759996 are the standard theta-body convention (edges zero; H22).",
                "Vrana's log is base 2; all numbers here use natural log (record lambda=0.1417522471 is natural log).",
                "theta_w(q)=exp(lambda(C5,p*)+sum p*_i log q_i)=367.5885577, not exp(lambda) alone (exp(lambda)=1.1523).",
            ],
        },
        "calibration": {
            "C5_uniform": cal["c5_uniform"],
            "G27": cal["g27"],
            "W32_window_rows": cal["w32_window"]["rows"],
            "finite_weighted_rows": cal["finite_weighted"]["rows"],
            "finite_uniform_C5": cal["finite_uniform_c5"],
            "type_class_tightness": tc["summary"],
            "special_n6_type": tc["special_n6_type_21111"],
        },
        "outputs_files": ["01_lambda_c5.json", "02_weighted_theta.json", "03_exact_weighted_alpha.json",
                          "04_lambda_dual_cert.json", "05_calibration.json", "06_type_class_calibration.json",
                          "summary.json"],
    }
    # fill the Pstar complementary-convention lambda explicitly (from 04)
    summary["lambda"]["Pstar"]["lambda_other_convention_sigmaP"] = du["complement_convention_check"]["Pstar"]["lambda_nonadjacent_zero_SDP"]
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("wrote", os.path.join(OUT, "summary.json"))


if __name__ == "__main__":
    main()
