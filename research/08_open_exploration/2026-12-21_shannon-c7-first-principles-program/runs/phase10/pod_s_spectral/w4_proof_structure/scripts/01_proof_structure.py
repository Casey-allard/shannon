#!/usr/bin/env python3
"""Phase 10 / w4: proof-structure analysis for entropy gap / collision bound at u1."""
from __future__ import annotations
import json, math, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "01_proof_structure.json"
U1 = 1 / (2 * math.cos(math.pi / 7))
TH = 7 / (1 + 2 * U1)
LNTH = math.log(TH)
LN7 = math.log(7)


def main():
    out = {
        "constants": {"u1": U1, "theta": TH, "ln_theta": LNTH, "ln7": LN7,
                      "entropy_gap_target_per_n": (17 / 16) * LNTH,
                      "H_floor_target_per_n": (2 / 3) * LN7,
                      "collision_floor_target": 7 ** (-2 / 3),
                      "weak_collision_target_theta_minus_17_over_16": TH ** (-17 / 16)},
        "known_points": [],
    }
    pts = [
        ("n1 p1", 1, 1.5276377847952858, 1.199261887580058, 0.23085100810568696),
        ("n2 p2", 2, 2.8465342631413355, 2.398523775160116, 0.0631731563098496),
        ("n3 p_H", 3, math.log(49), 3 * LNTH, 1 / 49),
    ]
    for name, n, H, L, coll in pts:
        out["known_points"].append({
            "name": name, "n": n, "H": H, "L": L, "H_per_n": H / n,
            "H_minus_17_16_L": H - (17 / 16) * L,
            "H_minus_2_3_n_ln7": H - (2 / 3) * n * LN7,
            "collision": coll,
            "collision_target_7_minus_2n_over3": 7 ** (-2 * n / 3),
            "collision_weak_theta_minus_17n_over16": TH ** (-17 * n / 16),
            "passes_weak_collision": coll <= TH ** (-17 * n / 16),
            "passes_entropy_gap": H >= (17 / 16) * L,
        })
    out["proof_structure_observations"] = {
        "pointwise_only": "p_x<=theta^{-n} implies H>=H_inf=nln theta; gap to target is 6.25%. For any a=theta^{-n}, a distribution with 1/a atoms at a and infinitesimal remainder has H->nln theta, so max-atom alone (even with arbitrarily large support) cannot prove the gap; equality needs at least two-level mass distribution constraints.",
        "support_only": "Entropy minimum is at a vertex (P_n compact polytope, H concave). Vertices have support<=5^n. Known minimal supports: p1 n1 5, p2 n2 21, p_H n3 49; support lower bounds from sampling are weak. Even support>=7^{-2n/3} alone does not give H floor under max atom theta^{-n}>7^{-2n/3}; need joint mass distribution.",
        "vertex_criterion": "Vertices are supported on sets where the box-character columns are independent with the unique positive solution; nonlinear vertices exist n=2, so Alon-Furedi linear-code dim<=n/3 is not exhaustive.",
        "rank_view": "For any p in P_n, A p=b; on ker(A) (dim 7^n-5^n) the defect form -||v||^2 is negative, so PSD-multiplier SOS degree2 cannot prove C0 collision. Copositivity/higher degree required.",
        "known_relaxation_bounds_n2": {
            "level1_moment_SDP_SCS_prior_phase9_w3": 0.09085203283897389,
            "PD_autocorrelation_LP_prior": 0.0908519722822265,
            "pair_mass_majorization_prior": 0.0907952843,
            "target_7_minus_4_over_3": 7 ** (-4 / 3),
            "all_above_target": True,
            "note": "prior Phase9 w3 outputs; all essentially at max-atom/theta^{-n} bound, not sufficient."
        },
        "weak_vs_strong": {
            "weak_H_target": "H>=17/16 L_n at u1: H>=17/16 n ln theta=1.27421576 n",
            "strong_H_target": "(2/3)n ln7=1.29727343 n",
            "weak_collision_sufficient": "||p||^2<=theta^{-17n/16}; n1 .23085<=.27965, n2 sample .06317<=.07820, n3 p_H .020408<=.02190",
            "equivalence": "H>=H2=-ln||p||^2; weak collision bound suffices for weak entropy gap on u1 face",
        },
        "open_gaps": [
            "no proof of ||p||^2<=7^{-2n/3} or weak ||p||^2<=theta^{-17n/16} for n>=2",
            "no proof of entropy-gap H>=17/16 L_n at u1 for n>=2",
            "no explicit copositive/higher-degree SOS certificate; only degree2 PSD obstruction and relaxation upper bounds",
            "no counterexample: n<=3 samples satisfy floors; n=3 p_H saturates strong collision floor"
        ]
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out["known_points"], indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
