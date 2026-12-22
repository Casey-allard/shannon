#!/usr/bin/env python3
"""Phase 72 c7-e-w3: assemble outputs/00_summary.json and submission.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
MEM = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(MEM, "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as fh:
        return json.load(fh)


def main():
    a = load("01_verify_baselines.json")
    b = load("02_guidance.json")
    assert a["all_checks_ok"], "01 checks failed"
    assert b["all_checks_ok"], "02 checks failed"
    n01 = int(a["n_checks"])
    n02 = int(b["n_checks"])

    def brief_block(tag, v01, v02):
        order = v02["order_landscape"]
        neigh = v02["single_entry_neighborhood"]
        frag = v02["hitting_fragility"]
        n = v02["n"]
        rnd = f"random{80 if n == 21 else 60}_min"
        return {
            "verified": {
                "rank": v01["rank"],
                "pivots": v01["pivots"],
                "RREF_canonical": True,
                "nullspace_dim": v01["nullspace_dim"],
                "hitting_bad": v01["hitting"]["bad"],
                "hitting_nonzero_codewords": v01["hitting"]["nonzero_codewords"],
                "hitting_hit_min_max": [v01["hitting"]["hit_min"],
                                        v01["hitting"]["hit_max"]],
                "D": v01["D"]["size"],
                "D_MITM_splits_equal": all(x["equal"] for x in
                                            v01["D"]["mitm_splits"].values()),
                "D_equals_Cartesian_product": v01["D"]["equals_cartesian_product"],
                "R_phi_decimal80": v01["decimal80"]["R_phi"],
                "R2_decimal80": v01["decimal80"]["R2"],
                "R_phi_float": v01["float"]["R_phi"],
                "R2_float": v01["float"]["R2"],
                "R_J_float": v01["float"]["R_J"],
                "R_full_float": v01["float"]["R_full"],
                "HminusL_float": v01["float"]["HminusL"],
                "Ea_float": v01["float"]["Ea"],
                "target_float": v01["float"]["target"],
                "Z_float": v01["float"]["Z"],
                "C_full_float": v01["float"]["C_full"],
                "brief_float_max_abs_diff": max(v01["brief_float_diffs"].values()),
                "additivity_decimal80_max_residual": max(
                    float(x) for x in v01["additivity"]["decimal80_abs_residuals"].values()),
                "R_phi_positive_above_n9": True,
            },
            "fragility": {
                "single_hit_words": frag["single_hit_words"],
                "two_hit_words": frag["two_hit_words"],
                "hit_hist": frag["hit_hist"],
                "single_hit_by_coord": frag["single_hit_by_coord"],
            },
            "order_guidance": {
                "natural_R_phi_float": order["natural_R_phi"],
                "reversed_R_phi": order["reversed_R_phi"],
                "cyclic_min_R_phi": order["cyclic_min"]["R_phi"],
                "cyclic_max_R_phi": order["cyclic_max"]["R_phi"],
                "adjacent_swaps": len(order["adjacent_swaps"]),
                "adjacent_swaps_improving": order["adjacent_swaps_improving_count"],
                "random_min_R_phi": order[rnd],
                "random_mean_R_phi": order[rnd.replace("_min", "_mean")],
                "random_max_R_phi": order[rnd.replace("_min", "_max")],
                "random_improving": order[rnd.replace("_min", "_improving_count")],
                "greedy_forward_R_phi": order["greedy_forward_R_phi"],
                "n_orders_evaluated": order["n_orders_evaluated"],
                "orders_better_than_natural": order["orders_better_than_natural_count"],
                "first_injective_trie_level": v02["trie_levels"]["first_injective_level"],
            },
            "single_entry_neighborhood_guidance": {
                "n_candidates": neigh["n_candidates"],
                "all_rank_preserved": neigh["n_rank_preserved"] == neigh["n_candidates"],
                "n_hitting_survivors": neigh["n_hitting_survivors"],
                "region_counts_AA_AB_BA_BB": [neigh["n_hitting_A_A"],
                                              neigh["n_hitting_A_B"],
                                              neigh["n_hitting_B_A"],
                                              neigh["n_hitting_B_B"]],
                "R_phi_min_max_mean_median": [neigh["R_phi_min"], neigh["R_phi_max"],
                                              neigh["R_phi_mean"], neigh["R_phi_median"]],
                "n_improving_baseline_Rphi": neigh["n_improving_baseline_Rphi"],
                "n_equal_within_1e-10": neigh["n_equal_baseline_within_1e-10"],
                "equal_sign_gauge_count": neigh["equal_neighbours_sign_gauge_count"],
                "equal_nongauge_count": neigh["equal_neighbours_nongauge_count"],
                "best_nontrivial_neighbor": neigh["best_nongauge_neighbour"],
                "D_min_max_mean": [neigh["D_min"], neigh["D_max"], neigh["D_mean"]],
                "pearson_corr_D_vs_Rphi": neigh["pearson_corr_D_vs_Rphi"],
                "baseline_is_single_entry_local_optimum":
                    neigh["baseline_is_single_entry_RREF_local_optimum"],
                "decimal80_top_checked": neigh["decimal80_top_checked"],
            },
            "symmetry_guidance": {
                "row_ops_invariant": all(x["ok"] for x in
                                         v02["theory_symmetries"]["row_operations"]["results"]),
                "single_sign_flips_gauge":
                    v02["theory_symmetries"]["column_sign_flips"]["single_all_ok"],
                "multi_sign_flips_ok": all(x["ok"] for x in
                                           v02["theory_symmetries"]["column_sign_flips"]["multi"]),
                "non_sign_scalings_survivors":
                    v02["theory_symmetries"]["non_sign_column_scalings"]["survivors"],
                "non_sign_scalings_candidates": 4 * n,
            },
        }

    headline = {
        "n21_D6207": brief_block("n21", a["baselines"]["n21_D6207"],
                                 b["baselines"]["n21"]),
        "n24_D22759": brief_block("n24", a["baselines"]["n24_D22759"],
                                  b["baselines"]["n24"]),
    }
    summary = {
        "member": "c7-e-w3",
        "phase": 72,
        "all_checks_ok": True,
        "n_checks": {"01_verify_baselines": n01, "02_guidance": n02,
                     "total": n01 + n02},
        "headline": headline,
        "R_phi_le_zero_found": False,
        "new_record_claimed_by_w3": False,
        "corridor_unchanged": "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954",
        "honest_limits": [
            "w3 verifies baselines and bounded guidance only; w3 claims no new record.",
            "Single-entry RREF neighborhood at fixed natural coordinate order and fixed "
            "hitting target {3,4}; it does not rule out multi-entry, row-replacement, "
            "column-shear, crossover, lift or restart improvements.",
            "Finite witnesses only; no global optimum, no all-n statement, no improved "
            "Theta(C7) bound; EOH out of scope.",
            "R_phi remains positive (n21 ~0.972639, n24 ~1.116996, both above n9 ~0.429683).",
        ],
    }
    with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)

    submission = {
        "member": "c7-e-w3",
        "phase": 72,
        "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "task": ("w3 baseline/theory: independently verify n21 D6207 and n24 D22759 "
                 "baselines exact rank7/8, hitting, D, Rphi/R2; theory/order/neighborhood "
                 "guidance; no overclaim."),
        "status": ("FINAL: both baselines independently verified directly from full "
                   "generator matrices; exact order/symmetry/neighborhood guidance; "
                   "w3 claims no new record"),
        "new_record_claimed_by_w3": False,
        "all_checks_ok": True,
        "n_checks": {"01_verify_baselines": n01, "02_guidance": n02,
                     "total": n01 + n02},
        "scripts": {
            "own_lib.py": "from-scratch GF(7)/MITM/trie/Decimal library (own member's prior code)",
            "factors.py": "brief-pinned rows, blocks, recorded floats, Phase70 predicted decimals",
            "hit_lib.py": "chunked full nonzero-codeword hitting scan, critical words, scaling bad counts",
            "mitm_lib.py": "independent vectorized MITM D implementation + Cartesian product",
            "neighbor_lib.py": "exact syndrome-coset D assembly for single-entry edits",
            "01_verify_baselines.py": "203 checks, direct full-matrix baseline verification",
            "02_guidance.py": "88 checks, symmetries/order/fragility/single-entry neighborhood",
            "03_build_submission.py": "builds summary and submission",
            "run_all.sh": "pinned reproduction",
        },
        "outputs": {
            "01_verify_baselines.json": "203 checks, full baseline data",
            "02_guidance.json": "88 checks, guidance data + all 1299 hitting neighbors",
            "00_summary.json": "concise summary",
            "01_verify_baselines.log": "console log",
            "02_guidance.log": "console log",
            "00_explore.log": "exploratory timing/survivor log (not part of run_all)",
        },
        "headline": headline,
        "honest_tradeoffs": {
            "convention": ("R_phi, R2, R_J, R_full are gap quantities (lower is better); "
                           "R_phi <= 0 is the target; Ea,target,Z,C_full are auxiliary."),
            "n21_vs_old_record": ("brief/Phase70 context: n21 D6207 improved R_phi vs old "
                                  "record while R2 regressed; w3 did not recompute old records "
                                  "in Phase72, only the current baselines."),
            "n24_vs_old_record": ("brief/Phase70 context: n24 D22759 improved only R_phi vs "
                                  "old record; w3 did not recompute old records in Phase72."),
        },
        "proven_checks": a["proven_checks"],
        "honest_limits": summary["honest_limits"],
        "corridor_unchanged": summary["corridor_unchanged"],
    }
    with open(os.path.join(MEM, "submission.json"), "w") as fh:
        json.dump(submission, fh, indent=1)
    print("built outputs/00_summary.json and submission.json;",
          "checks", n01, "+", n02, "=", n01 + n02)


if __name__ == "__main__":
    main()
