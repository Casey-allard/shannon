#!/usr/bin/env python3
"""Phase 84 c7-e-w3: assemble submission.json and outputs/00_summary.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(ROOT, "outputs")

with open(os.path.join(OUT, "01_verify_baseline.json"), "r") as fh:
    b = json.load(fh)
with open(os.path.join(OUT, "02_guidance.json"), "r") as fh:
    g = json.load(fh)
with open(os.path.join(OUT, "03_probes.json"), "r") as fh:
    p = json.load(fh)

BL = b["baseline"]
summ = {
    "phase": 84, "member": "c7-e-w3", "pod": "pod_e_entropy",
    "role": "independent n18 D2069 baseline verification; rank-6 hitting feasibility theory; "
            "critical words/symmetry/order guidance; small exact probes; no record claim",
    "checks": {"01_verify_baseline": b["checks_passed"], "02_guidance": g["checks_passed"],
               "03_probes": p["checks_passed"],
               "total": b["checks_passed"] + g["checks_passed"] + p["checks_passed"],
               "all_ok": bool(b["all_checks_ok"] and g["all_checks_ok"] and
                              p["all_checks_ok"])},
    "baseline": {
        "K18": BL["K"], "K_sha256": BL["K_sha256"],
        "rank": BL["rank"], "pivots": BL["pivots"],
        "n": 18, "bad": 0, "nonzero_codewords": 117648,
        "hit_min": BL["hit_min"], "hit_max": BL["hit_max"],
        "hit_hist": BL["hit_hist"],
        "critical_words": BL["critical_single_hit_words"],
        "critical_by_coord": BL["critical_by_coord"],
        "hits_by_coord_uniform": BL["hits_by_coord"],
        "D": 2069, "D_weight_hist": BL["D_weight_hist"],
        "D_sha256_sorted_rows": BL["D_sha256_sorted_rows"],
        "D_mitm_splits_equal": "(9,9),(8,10),(10,8),(7,11),(11,7) + second vectorized MITM + DP histogram",
        "R_phi_decimal160": BL["R_phi_decimal160"],
        "R2_decimal160": BL["R2_decimal160"],
        "R_J_decimal160": BL["R_J_decimal160"],
        "R_full_decimal160": BL["R_full_decimal160"],
        "HminusL_decimal160": BL["HminusL_decimal160"],
        "Ea_decimal160": BL["Ea_decimal160"],
        "target_decimal160": BL["target_decimal160"],
        "Z_decimal160": BL["Z_decimal160"],
        "C_full_decimal160": BL["C_full_decimal160"],
        "float_trie": BL["float_trie"],
        "brief_float_max_absdiff_vs_decimal":
            max(v["absdiff_brief_vs_decimal"] for v in BL["brief_float_comparison"].values()),
        "brief_decimal70": BL["brief_decimal70_agreement"],
        "trie_nodes_by_level": BL["trie_nodes_by_level"],
        "natural_trie_first_injective_level": 8,
    },
    "theory_guidance": {
        "feasibility": (
            "bad(K+v e_j^T)=#{a in E_j:(c_j+a.v) mod 7 not in {3,4}}; "
            "B=RREF(E_j), U=E_j[:,piv], y=Bv: constraints u.y in {0,bval}, "
            "bval=1 if c=3 else 6; #feasible v=|Y_j|*7^{6-r_j} of 117648. "
            "All feasible replacements keep rank 6; v in ker B feasible."),
        "feasibility_rows": [
            {k: r[k] for k in ["col", "m_critical", "r_j", "Y_size",
                               "feasible_v_count", "feasible_fraction",
                               "kernel_dim"]}
            for r in g["B_column_feasibility"]["rows"]],
        "feasibility_total_feasible_v": g["B_column_feasibility"]["total_feasible_v_all_cols"],
        "feasibility_direct_all_v_validated": True,
        "gauge": g["A_gauge"]["conclusion"],
        "row_shears": g["A_gauge"]["row_shears"],
        "row_swaps": g["A_gauge"]["row_swaps"],
        "sign_flips": "18 single + 5 multi: exact gauge, D sign-relabelled, metrics invariant, bad0",
        "non_sign_scalings": {
            "n": 72, "all_break_hitting": True,
            "min_bad": g["A_gauge"]["non_sign_scalings"]["min_bad"],
            "max_bad": g["A_gauge"]["non_sign_scalings"]["max_bad"]},
        "single_entry": {
            "n_candidates": 648, "all_rank6": True, "n_feasible": 312,
            "n_gauge_ties": 15, "n_nontrivial": 297,
            "feasible_by_col": g["C_single_entry"]["feasible_by_col"],
            "n_nontrivial_improving": 0,
            "pred_equals_full_brute_all": True,
            "min_positive_pred_bad": g["C_single_entry"]["min_positive_pred_bad_infeasible"],
            "best_nontrivial": p["single_entry_neighborhood"]["best_nontrivial"],
            "best_by_R2": p["single_entry_neighborhood"]["best_nontrivial_by_R2"],
            "best_by_R_full": p["single_entry_neighborhood"]["best_nontrivial_by_R_full"],
        },
        "shears": {
            "n_candidates": 1944, "n_feasible": 936,
            "diagonal_feasible_a5_sign_flips": 18,
            "offdiagonal_feasible": 918,
            "n_sign_gauge_ties": 41,
            "n_offdiag_sign_gauge_ties": 23,
            "n_nontrivial": 895, "n_nontrivial_improving": 0,
            "pred_equals_full_brute_all": True,
            "best_nontrivial": p["shears"]["best_nontrivial"],
            "best_by_R2": p["shears"]["best_nontrivial_by_R2"],
            "best_by_R_full": p["shears"]["best_nontrivial_by_R_full"],
        },
        "general_replacement_probes": {
            "n": 18, "n_gauge": p["general_replacement_probes"]["n_gauge"],
            "n_nontrivial_improving": 0,
            "best_nontrivial": p["general_replacement_probes"]["best_nontrivial"],
        },
        "order": {
            "n_orders": g["F_order_landscape"]["n_orders"],
            "orders_beating_natural": 0,
            "adjacent_swaps_ties": g["F_order_landscape"]["adjacent_swap_ties"],
            "adjacent_swaps_strictly_worse":
                g["F_order_landscape"]["adjacent_swap_n_strictly_worse"],
            "cyclic_worst_Rphi": g["F_order_landscape"]["cyclic_worst"]["R_phi"],
            "reversed_delta_Rphi": g["F_order_landscape"]["reversed_delta"],
            "random100_min_delta_Rphi": g["F_order_landscape"]["random100_min_delta"],
            "random100_mean_delta_Rphi": g["F_order_landscape"]["random100_mean_delta"],
        },
    },
    "probes": {
        "n_exact_structural_probes": 312 + 936 + 18,
        "n_strictly_below_baseline": 0,
        "n_exact_decimal_ties": 2 + 4,
        "decimal_probes": [
            {k: r[k] for k in ["label", "R_phi_decimal80",
                               "delta_R_phi_vs_baseline_decimal160",
                               "is_gauge_tie", "worse_than_baseline_Rphi"]}
            for r in p["decimal_probes"]],
        "brute_validation": p["brute_validation"],
        "best_nontrivial_found": p["single_entry_neighborhood"]["best_nontrivial"],
        "verdict": ("baseline holds; 0 probes strictly below exact baseline R_phi; "
                    "gauge ties exact; best nontrivial D2069 R_phi "
                    "0.826276095286756952... > 0.820148703660028165..."),
    },
    "deliverables": {
        "README": "README.md", "submission": "submission.json",
        "scripts": ["scripts/01_verify_baseline_84.py", "scripts/02_feasibility_guidance_84.py",
                    "scripts/03_probes_84.py", "scripts/04_build_submission_84.py",
                    "scripts/own_lib.py", "scripts/hit_lib.py", "scripts/mitm_lib.py",
                    "scripts/neighbor_lib.py", "scripts/baseline_data_84.py"],
        "outputs": ["outputs/00_summary.json", "outputs/01_verify_baseline.json",
                    "outputs/critical_words.json", "outputs/02_guidance.json",
                    "outputs/03_probes.json"],
    },
    "no_record_claimed_by_w3": True,
    "no_global_proof": True,
    "corridor_unchanged": "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954",
    "seeds": {"random": 840031, "shear_samples": 840033, "repl_samples": 840035,
              "order": 840036, "general_replacement_probes": 840041,
              "decimal_selection": 840042},
}
with open(os.path.join(ROOT, "submission.json"), "w") as fh:
    json.dump(summ, fh, indent=1)
with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
    json.dump(summ, fh, indent=1)
print("submission.json + outputs/00_summary.json written; all_ok=",
      summ["checks"]["all_ok"], "checks=", summ["checks"]["total"])
