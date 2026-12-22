#!/usr/bin/env python3
"""Phase 71 c7-e-w3: build submission.json and outputs/00_summary.json from 01+02."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
ROOT = os.path.dirname(HERE)

with open(os.path.join(OUT, "01_verify_baseline.json")) as fh:
    v = json.load(fh)
with open(os.path.join(OUT, "02_guidance.json")) as fh:
    g = json.load(fh)

nb = g["single_entry_neighborhood"]
ol = g["order_landscape"]

sub = {
    "member": "c7-e-w3",
    "phase": 71,
    "pod": "pod_e_entropy",
    "timeline_tree": "tree-6be26c8968d658d3",
    "task": ("w3 baseline/theory: independently verify n18 D2069 baseline exact rank6, "
             "pivots [0,1,2,3,5,9], hitting bad 0/117648, D 2069, Rphi/R2/RJ/Rfull Decimal; "
             "neighborhood/order/theory guidance; no overclaim."),
    "status": "FINAL: baseline independently verified; exact 1-entry/order/symmetry guidance; no record claimed by w3",
    "new_record_claimed_by_w3": False,
    "all_checks_ok": bool(v["all_checks_ok"] and g["all_checks_ok"]),
    "n_checks": {"01_verify_baseline": v["n_checks"], "02_guidance": g["n_checks"]},
    "headline": {
        "n18_D2069_verified": {
            "K": v["K"],
            "is_canonical_rref": v["is_rref"],
            "rank": v["rank"],
            "pivots": v["pivots"],
            "nullspace_dim": v["nullspace_dim"],
            "hitting_bad": v["hitting"]["bad"],
            "hitting_nonzero_codewords": v["hitting"]["nonzero_codewords"],
            "hitting_hit_min": v["hitting"]["hit_min"],
            "hitting_hit_max": v["hitting"]["hit_max"],
            "hitting_hit_mean": v["hitting"]["hit_mean"],
            "hitting_projective_lines": v["hitting"]["projective"]["n_lines"],
            "D": v["D"]["size"],
            "D_weight_hist": v["D"]["weight_hist"],
            "R_phi_decimal80": v["decimal80"]["R_phi"],
            "R2_decimal80": v["decimal80"]["R2"],
            "R_J_decimal80": v["decimal80"]["R_J"],
            "R_full_decimal80": v["decimal80"]["R_full"],
            "HminusL_decimal80": v["decimal80"]["HminusL"],
            "Ea_decimal80": v["decimal80"]["Ea"],
            "target_decimal80": v["decimal80"]["target"],
            "Z_decimal80": v["decimal80"]["Z"],
            "C_full_decimal80": v["decimal80"]["C_full"],
            "R_phi_float": v["float"]["R_phi"],
            "R2_float": v["float"]["R2"],
            "brief_float_max_absdiff_vs_our_float": max(
                v["recorded_float_diffs"][k]["absdiff_from_our_float"]
                for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]),
            "brief_decimal70_last_digits_note": v["Rphi_decimal_notes"]["note"],
        },
        "guidance": {
            "exact_symmetries": {
                "row_operations_GL6_F7": "rowspace/rank/hitting/D/all metrics exactly invariant (3 random trials)",
                "column_sign_flips_pm1": "18 single + 5 multi sign flips: D sign-relabel, all metrics invariant (<1e-12), hitting 0 bad",
                "non_sign_column_scalings_2_3_4_5": "72/72 single-column candidates break hitting at baseline (0 survivors)",
            },
            "order": {
                "natural_R_phi": ol["natural_R_phi"],
                "n_orders_evaluated": ol["n_orders_evaluated"],
                "orders_beating_natural": ol["orders_better_than_natural_count"],
                "adjacent_swap_improving": ol["adjacent_swaps_improving_count"],
                "random200_min": ol["random200_min"], "random200_mean": ol["random200_mean"],
                "reversed_R_phi": ol["reversed_R_phi"],
                "cyclic_worst": ol["cyclic_max"],
                "greedy_forward_R_phi": ol["greedy_forward_R_phi"],
                "conclusion": ol["conclusion"],
            },
            "hitting_fragility": {
                "single_hit_words": g["hitting_fragility"]["single_hit_words"],
                "two_hit_words": g["hitting_fragility"]["two_hit_words"],
                "hit_hist": g["hitting_fragility"]["hit_hist"],
                "single_hit_by_coord": g["hitting_fragility"]["single_hit_by_coord"],
            },
            "single_entry_RREF_neighbourhood": {
                "n_candidates": nb["n_candidates"],
                "n_rank6": nb["n_rank6"],
                "n_hitting": nb["n_hitting"],
                "n_hitting_interior_col": nb["n_hitting_interior_col"],
                "n_hitting_pivot_col": nb["n_hitting_pivot_col"],
                "R_phi_min": nb["R_phi_min"], "R_phi_max": nb["R_phi_max"],
                "R_phi_median": nb["R_phi_median"],
                "n_improving_baseline_Rphi": nb["n_improving_baseline_Rphi"],
                "equal_neighbours_count": nb["equal_neighbours_count"],
                "equal_neighbours_sign_gauge_count": nb["equal_neighbours_sign_gauge_count"],
                "equal_neighbours_nongauge_count": nb["equal_neighbours_nongauge_count"],
                "best_neighbour": nb["best_neighbour"],
                "best_nongauge_neighbour": nb["best_nongauge_neighbour"],
                "baseline_is_single_entry_RREF_local_optimum": nb["baseline_is_single_entry_RREF_local_optimum"],
                "D_min": nb["D_min"], "D_max": nb["D_max"], "D_mean": nb["D_mean"],
                "pearson_corr_D_vs_Rphi": nb["pearson_corr_D_vs_Rphi"],
                "top5_by_R_phi": nb["top5_by_R_phi"][:5],
                "top5_by_R2": nb["top5_by_R2"][:5],
                "top5_by_R_full": nb["top5_by_R_full"][:5],
                "decimal80_top3": nb["decimal80_top3"],
            },
            "trie_level_structure": {
                "nodes_by_level": g["baseline_trie_levels"]["nodes_by_level"],
                "Ephi_levels": g["baseline_trie_levels"]["Ephi_levels"],
                "EL_levels": g["baseline_trie_levels"]["EL_levels"],
                "note": g["baseline_trie_levels"]["note"],
            },
        },
        "tradeoff_vs_old_D1689": {
            "new_minus_old_Rphi_R2_RJ_Rfull_decimal": v["new_minus_old_D1689"],
            "not_pareto_all": "R_phi/R_full improve; R2 regresses; documented, no overclaim",
        },
        "R_phi_le_zero_found": False,
        "global_or_all_n_claim": False,
        "corridor_unchanged": "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954",
        "EOH": "out of scope",
    },
    "files": {
        "scripts/own_lib.py": "from-scratch GF(7), hitting, MITM/DP D, float + Decimal80 trie, phi",
        "scripts/factors.py": "pinned baseline rows and brief-recorded values",
        "scripts/01_verify_baseline.py": "outputs/01_verify_baseline.json",
        "scripts/02_guidance.py": "outputs/02_guidance.json",
        "scripts/03_build_submission.py": "submission.json + outputs/00_summary.json",
        "scripts/run_all.sh": "pinned run of 01+02+03",
    },
}

with open(os.path.join(ROOT, "submission.json"), "w") as fh:
    json.dump(sub, fh, indent=1)
with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
    json.dump({
        "member": "c7-e-w3", "phase": 71, "all_checks_ok": sub["all_checks_ok"],
        "n_checks": sub["n_checks"],
        "baseline": sub["headline"]["n18_D2069_verified"],
        "guidance": sub["headline"]["guidance"],
        "tradeoff_vs_old_D1689": sub["headline"]["tradeoff_vs_old_D1689"],
        "no_record_claimed_by_w3": True,
        "corridor_unchanged": sub["headline"]["corridor_unchanged"],
    }, fh, indent=1)
print("submission built; all_checks_ok =", sub["all_checks_ok"], "n_checks =", sub["n_checks"])
