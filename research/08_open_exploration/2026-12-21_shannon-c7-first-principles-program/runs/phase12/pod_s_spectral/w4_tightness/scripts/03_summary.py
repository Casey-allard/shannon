#!/usr/bin/env python3
"""Phase 12 / w4: summary of equality implication, theta-tight reps, alpha partial and targets."""
from __future__ import annotations
import json, math, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "01_equality_and_targets.json"
U1 = 1 / (2 * math.cos(math.pi / 7))
TH = 7 / (1 + 2 * U1)
TH4_7 = TH ** 4 / 7
B = 3.2588407547461085


def main():
    out = {
        "constants": {
            "theta_C7": TH, "theta_QH_target": TH4_7,
            "theta_QH_squared": TH4_7 ** 2,
            "floor_theta_QH_squared": math.floor(TH4_7 ** 2),
            "sqrt_290": math.sqrt(290), "sqrt_295": math.sqrt(295),
            "known_B_C7": B, "B_fourth_over_7": B ** 4 / 7,
            "M_needed_to_match_B_via_quotient": ((B ** 4 / 7) ** 2),
            "M_needed_to_beat_B_floor": math.ceil((B ** 4 / 7) ** 2),
        },
        "theta_status_resolved_by_w1_w5": {
            "six_tight_reps": [[0, 1, 1, 2], [0, 1, 2, 3], [1, 1, 1, 2], [1, 1, 1, 3], [1, 1, 2, 2], [1, 1, 2, 3]],
            "non_tight_reps": {"[0,0,1,2]": 11.006915699018036, "[0,1,1,3]": 16.576864043046108},
            "five_theta_prime_tight": [[0, 1, 2, 3], [1, 1, 1, 2], [1, 1, 1, 3], [1, 1, 2, 2], [1, 1, 2, 3]],
            "resolution": "w1/w5 independent: (0,1,1,2) is theta-tight (17.3074561721845); (0,1,1,3) theta=16.5768640430 not tight; (0,0,1,2) theta=11.0069156990. Six theta-tight reps total.",
            "source": "phase12/pod_s_spectral/w1_lines_graphs/outputs/01_lines_graphs_theta.json read-only; Pod V/w5 audit",
            "note": "Our own circulant LP script attempt was flawed and removed; theta values are cited from w1/w5, not independently recertified here."
        },
        "equality_implication": {
            "cover": "pi:C7^4->Q_H, degree |H|=7; Q_H=Cay(F7^4/H,S), S=distinct nonzero cosets of D4={0,±1}^4.",
            "noninjective_and_lift": "Even if pi is not injective (or degree varies), preimage of an independent set in Q_H is independent in C7^4: adjacent x,y imply coset difference in S hence adjacent cosets. Conversely an H-invariant independent set descends: if cosets are adjacent, there exist reps with difference in D4; translating both by H gives an edge between selected reps. Thus alpha^H(C7^{4n})=7^n alpha(Q_H^n).",
            "inequality": "alpha^H(C7^{4n})<=alpha(C7^{4n}) => Theta(C7)^4 >= 7 Theta(Q_H).",
            "sandwich": "Theta(C7)^4/7 <= theta(C7)^4/7 = theta(Q_H), so 7 Theta(Q_H) <= Theta(C7)^4 <= theta(C7)^4 = 7 theta(Q_H).",
            "consequence": "Theta(Q_H)=theta(Q_H) for ANY theta-tight H => Theta(C7)=theta(C7). Contrapositive: Theta(C7)<theta(C7) => Theta(Q_H)<theta(Q_H) for all H. Theta-tightness is sufficient, not necessary for equality of Theta(C7).",
            "multiplicative": "If one Q_H is theta-tight, all strong powers satisfy Theta(Q_H^n)=theta(Q_H)^n and lift gives equality of Theta(C7)."
        },
        "alpha_data": {
            "our_run_rep_0123": {"alpha_lower": 14, "milp_dual_bound_at_timeout": 19, "status": "time limit 120s", "selected_indices": [44, 46, 65, 80, 141, 143, 163, 178, 198, 200, 268, 283, 304, 319]},
            "w3_trivial_floor_all_reps": 14,
            "alpha_upper": "alpha(Q_H)<=floor(theta(Q_H))=17 for tight reps; non-tight maybe similar",
            "alpha_QH2": {
                "known_product_lower": 14 * 14,
                "target_for_signal": 290,
                "target_max_possible": 299,
                "theta_floor": math.floor(TH4_7 ** 2),
                "note": "No new alpha(Q_H^2) construction or lower-bound search completed in this sprint; product lower 196 is baseline. alpha>=300 contradicts theta(Q_H)^2; alpha>=290 gives sqrt>=17.03 close to theta=17.307; alpha>=ceil((B^4/7)^2) would beat known C7 lower via quotient."
            }
        },
        "assessment": {
            "proved": "equality implication and H-invariant lift equivalence; six theta-tight quotient candidates (cited w1/w5); alpha(Q_H)>=14 for rep 0123 (our run) and trivial floor14 for tested reps",
            "open": "Theta(Q_H)=theta(Q_H) for any of six tight quotients unproved; exact alpha(Q_H) not completed (bounds14-17); alpha(Q_H^2) unknown with baseline196 and ceiling299; no theta-tightness obstruction found"
        }
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out["constants"], indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
