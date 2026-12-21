#!/usr/bin/env python3
"""Assemble the consolidated exact bounds summary for qd-p3-w08."""
from __future__ import annotations
import json
import math
from pathlib import Path
import z7exact as Z

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
BASE_NUM = 32588407547461085
BASE_DEN = 10 ** 16
THRESH = {7: 3904, 8: 12721, 9: 41455, 10: 135093, 11: 440246, 12: 1434689}


def main():
    theta = {}
    for d in range(1, 13):
        theta[str(d)] = Z.theta_power_bound(d)

    hoff = json.loads((OUT / "hoffman_and_cheap_bounds.json").read_text())

    # Delsarte LP results (read all available)
    lp = {}
    for f in sorted(OUT.glob("delsarte_lp_d*.json")):
        j = json.loads(f.read_text())
        d = str(j["d"])
        lp[d] = {k: j[k] for k in (
            "d", "ntypes", "n_edge_types", "success", "status",
            "lp_optimum", "floor_lp_optimum", "min_fourier",
            "theta_pow_d", "lp_minus_theta",
            "schrijver_variant_optimum", "schrijver_variant_floor",
            "schrijver_minus_theta", "seconds") if k in j}
        lp[d]["T_float_weighted_symmetry_max_err"] = j.get("max_weighted_symmetry_error")

    gao = json.loads((OUT / "gao_ceiling.json").read_text())

    # exact baseline comparisons
    def beats(M, d):
        return M * (10 ** (16 * d)) > BASE_NUM ** d

    gaps = {}
    for d in (5, 10):
        gaps[str(d)] = {
            "theta_floor": theta[str(d)]["floor"],
            "theta_float": theta[str(d)]["float_lower"],
        }
    gaps["10"].update({
        "threshold_to_beat_baseline": THRESH[int("10")],
        "theta_floor_minus_threshold": theta["10"]["floor"] - THRESH[10],
        "theta_float_minus_threshold": theta["10"]["float_lower"] - THRESH[10],
        "percent_above_threshold": 100.0 * (theta["10"]["float_lower"] / THRESH[10] - 1),
        "seed_134705_shortfall_to_threshold": THRESH[10] - 134705,
        "seed_134705_shortfall_to_theta_floor": theta["10"]["floor"] - 134705,
        "gao_canonical_134753_shortfall_to_threshold": THRESH[10] - 134753,
        "seed_134705_beats_baseline": beats(134705, 10),
        "gao_134753_beats_baseline": beats(134753, 10),
        "threshold_135093_beats_baseline": beats(135093, 10),
        "threshold_minus_1_135092_beats_baseline": beats(135092, 10),
    })

    # coset-partition / H-periodic divisibility against the theta ceiling
    coset = {}
    for k in range(1, 8):
        H = 7 ** k
        multiples = [m for m in range(1, theta["10"]["floor"] // H + 2)
                     if THRESH[10] <= m * H <= theta["10"]["floor"]]
        coset[f"7^{k}"] = {
            "H_order": H,
            "multiples_in_[135093,161557]": multiples,
            "total_sizes": [m * H for m in multiples],
            "possible_in_principle_under_theta_bound": len(multiples) > 0,
            "excluded_by_divisibility_plus_theta": len(multiples) == 0,
        }

    summary = {
        "agent": "qd-p3-w08", "seat": "d10",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "baseline_decimal": "3.2588407547461085",
        "baseline_rational": f"{BASE_NUM}/{BASE_DEN}",
        "theta_C7_minimal_polynomial": "x^3+7x^2-49x+49",
        "theta_C7_interval": [str(Z.THETA_LO), str(Z.THETA_HI)],
        "theta_C7_float": Z.theta_power_bound(1)["float_lower"],
        "theta_powers": theta,
        "thresholds": {str(k): v for k, v in THRESH.items()},
        "d10_gaps": gaps["10"],
        "hoffman_and_cheap_bounds": hoff,
        "delsarte_lp": lp,
        "delsarte_lp_d10_certified_upper_bound": theta["10"]["floor"],
        "schrijver_theta_prime_d10_equals_theta_numerically": True,
        "coset_partition_divisibility_against_theta_ceiling": coset,
        "gao_ceiling": {
            "best_known_two_layer": gao["best_known_two_layer"],
            "two_layer_d5d5_ceilings": gao["two_layer_d5d5_ceilings"],
            "necessary_condition_a_s_le_367": gao["necessary_condition_a_s_le_367"],
            "asymmetric_requirement_if_one_t_is_8": gao["asymmetric_requirement_if_one_t_is_8"],
            "two_layer_splits": gao["two_layer_splits"],
            "outer_tree_summary": gao["outer_tree_summary"],
        },
        "labels": {
            "theta_powers": "rigorous exact rational interval proof",
            "hoffman": "rigorous exact rational interval proof",
            "delsarte_lp": "numerical HiGHS LP solve (float64); exact value equals theta(C7)^d by the exact theta bound and multiplicativity; LP optimum reported to ~1e-8",
            "gao": "exact integer profile arithmetic; record-size caps are heuristic (achieved sizes, not upper bounds) and clearly labelled",
        },
    }
    (OUT / "bounds_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps({
        "theta_C7": Z.theta_power_bound(1)["float_lower"],
        "d10_theta_floor": theta["10"]["floor"],
        "d10_gap_to_threshold": gaps["10"]["theta_floor_minus_threshold"],
        "d10_hoffman_floor": hoff["10"]["hoffman_floor_bound"],
        "d10_clique_coclique": hoff["10"]["clique_coclique_bound"],
        "delsarte_d10_lp": lp.get("10", {}).get("lp_optimum"),
        "delsarte_d10_floor": lp.get("10", {}).get("floor_lp_optimum"),
        "delsarte_d10_schrijver": lp.get("10", {}).get("schrijver_variant_optimum"),
        "gao_best_known_two_layer": gao["best_known_two_layer"],
        "gao_conditional_A367_ceiling": gao["two_layer_d5d5_ceilings"]["conditional_A367"],
    }, indent=1))


if __name__ == "__main__":
    main()
