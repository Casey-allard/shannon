#!/usr/bin/env python3
"""Phase 85 c7-e-w3: assemble submission.json and outputs/00_summary.json."""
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
with open(os.path.join(OUT, "05_propagation.json"), "r") as fh:
    pr = json.load(fh)

BL = b["baseline"]
G = g["F_order_landscape"]
S = p["single_entry_neighborhood"]
H = p["shears"]
R = p["general_replacement_probes"]
N30 = pr["n30_n15_squared_baseline"]
N36 = pr["n36_n21D7721_plus_n15_baseline"]
N21 = pr["n21_factor"]

def short_rows(rows, keys):
    return [{k: r[k] for k in keys} for r in rows]

summ = {
    "phase": 85, "member": "c7-e-w3", "pod": "pod_e_entropy",
    "role": ("independent n15 D563 baseline verification; rank-5 hitting "
             "feasibility theory; critical words/symmetry/order guidance; small "
             "exact probes; n30=n15^2 and n36=n21 D7721 (+) n15 propagation "
             "formula/baseline validation; no record claim"),
    "checks": {
        "01_verify_baseline": b["checks_passed"],
        "02_guidance": g["checks_passed"],
        "03_probes": p["checks_passed"],
        "05_propagation": pr["checks_passed"],
        "total": b["checks_passed"] + g["checks_passed"] + p["checks_passed"] + pr["checks_passed"],
        "all_ok": bool(b["all_checks_ok"] and g["all_checks_ok"] and
                       p["all_checks_ok"] and pr["all_checks_ok"]),
    },
    "baseline_n15_D563": {
        "K15": BL["K"], "K_sha256": BL["K_sha256"],
        "is_canonical_RREF": BL["is_canonical_RREF"],
        "rank": BL["rank"], "pivots": BL["pivots"],
        "n": 15, "bad": 0, "nonzero_codewords": 16806,
        "hit_min": BL["hit_min"], "hit_max": BL["hit_max"],
        "hit_exact_sum": BL["hit_exact_sum"],
        "hit_hist": BL["hit_hist"],
        "hits_by_coord_uniform": BL["hits_by_coord"],
        "critical_words": BL["critical_single_hit_words"],
        "critical_by_coord": BL["critical_by_coord"],
        "D": 563, "D_weight_hist": BL["D_weight_hist"],
        "D_sha256_sorted_rows": BL["D_sha256_sorted_rows"],
        "D_mitm_splits_equal": BL["D_mitm_splits"],
        "D_full_3pow15_scan_equal": BL["D_full_3pow15_scan_equal"],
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
        "brief_decimal_token": BL["brief_decimal_token_agreement"],
        "prior_decimal60_max_absdiff": max(
            float(v) for v in BL["prior_decimal60_abs_diffs"].values()),
        "trie_nodes_by_level": BL["trie_nodes_by_level"],
        "natural_trie_first_injective_level": 7,
        "natural_trie_Ephi_zero_from_level": 8,
    },
    "theory_guidance": {
        "feasibility": (
            "bad(K+v e_j^T)=#{a in E_j:(c_j+a.v) mod 7 not in {3,4}}; "
            "B=RREF(E_j), U=E_j[:,piv], y=Bv: constraints u.y in {0,bval}, "
            "bval=1 if c=3 else 6; #feasible v=|Y_j|*7^{5-r_j} of 16807. "
            "All feasible replacements keep rank 5; v in ker B feasible."),
        "feasibility_rows": short_rows(
            g["B_column_feasibility"]["rows"],
            ["col", "m_critical", "r_j", "Y_size", "feasible_v_count",
             "feasible_fraction", "kernel_dim"]),
        "feasibility_total_feasible_v": g["B_column_feasibility"]["total_feasible_v_all_cols"],
        "feasibility_total_v_choices": g["B_column_feasibility"]["total_v_choices_all_cols"],
        "feasibility_direct_all_v_validated": True,
        "gauge": g["A_gauge"]["conclusion"],
        "row_shears": g["A_gauge"]["row_shears"],
        "row_swaps": g["A_gauge"]["row_swaps"],
        "sign_flips": "15 single + 5 multi: exact gauge, D sign-relabelled, metrics invariant, bad0",
        "non_sign_scalings": {
            "n": 60, "all_break_hitting": True,
            "min_bad": g["A_gauge"]["non_sign_scalings"]["min_bad"],
            "max_bad": g["A_gauge"]["non_sign_scalings"]["max_bad"]},
        "single_entry": {
            "n_candidates": 450, "all_rank5": True, "n_feasible": 199,
            "n_gauge_ties": S["n_gauge"], "n_nontrivial": S["n_nontrivial"],
            "feasible_by_col": g["C_single_entry"]["feasible_by_col"],
            "n_nontrivial_improving": S["n_nontrivial_improving"],
            "pred_equals_full_brute_all": True,
            "min_positive_pred_bad": g["C_single_entry"]["min_positive_pred_bad_infeasible"],
            "D_range": [S["D_min"], S["D_max"]],
            "best_nontrivial": S["best_nontrivial"],
            "best_by_R2": S["best_nontrivial_by_R2"],
            "best_by_R_full": S["best_nontrivial_by_R_full"],
        },
        "shears": {
            "n_candidates": 1350, "n_feasible": 596,
            "diagonal_feasible_a5_sign_flips": 15,
            "offdiagonal_feasible": 581,
            "n_sign_gauge_ties": H["n_gauge"],
            "n_offdiag_sign_gauge_ties": H["n_gauge"] - 15,
            "n_nontrivial": H["n_nontrivial"],
            "n_nontrivial_improving": H["n_nontrivial_improving"],
            "pred_equals_full_brute_all": True,
            "D_range": [H["D_min"], H["D_max"]],
            "best_nontrivial": H["best_nontrivial"],
            "best_by_R2": H["best_nontrivial_by_R2"],
            "best_by_R_full": H["best_nontrivial_by_R_full"],
        },
        "general_replacement_probes": {
            "n": R["n"], "n_gauge": R["n_gauge"],
            "n_nontrivial": R["n"] - R["n_gauge"],
            "n_nontrivial_improving": R["n_nontrivial_improving"],
            "best_nontrivial": R["best_nontrivial"],
        },
        "order": {
            "n_orders": G["n_orders"],
            "orders_beating_natural": G["orders_beating_natural"],
            "adjacent_swaps_ties": G["adjacent_swap_ties"],
            "adjacent_swaps_strictly_worse": G["adjacent_swap_n_strictly_worse"],
            "cyclic_worst_Rphi": G["cyclic_worst"]["R_phi"],
            "reversed_delta_Rphi": G["reversed_delta"],
            "random100_min_delta_Rphi": G["random100_min_delta"],
            "random100_mean_delta_Rphi": G["random100_mean_delta"],
        },
    },
    "probes": {
        "n_exact_structural_probes": S["n"] + H["n"] + R["n"],
        "n_strictly_below_baseline": 0,
        "n_exact_gauge_ties_decimal_checked": 2,
        "decimal_probes": [
            {k: r[k] for k in ["label", "R_phi_decimal80",
                               "delta_R_phi_vs_baseline_decimal160",
                               "is_gauge_tie", "worse_than_baseline_Rphi"]}
            for r in p["decimal_probes"]],
        "brute_validation": p["brute_validation"],
        "verdict": ("baseline holds; 0 of 810 exact structural probes strictly "
                    "below exact baseline R_phi; gauge ties exact; best nontrivial "
                    "(single edit i=3,j=9,t=5 and shear j=9,k=5,a=5) D571 "
                    "R_phi .6958404486897201 (+.008355492638733); no R_phi<=0, "
                    "no negative R2"),
    },
    "propagation_n30_n36": {
        "conditional_only": True,
        "n21_factor_verified": {
            "K": N21["K"], "rank": 7, "pivots": N21["pivots"],
            "D": 7721, "hitting_bad0": 823542,
            "K_sha256": N21["K_sha256"],
            "D_sha256_sorted_rows": N21["D_sha256_sorted_rows"],
            "R_phi_decimal160": N21["decimal160"]["R_phi"],
            "R2_decimal160": N21["decimal160"]["R2"],
            "prior_decimal100_max_absdiff": N21["prior_decimal100_max_absdiff"],
        },
        "n30_n15_squared_baseline": {
            "rank": N30["rank"], "pivots": N30["pivots"], "D": N30["D"],
            "D_formula": N30["D_formula"],
            "hitting_nonzero": N30["hitting_nonzero"],
            "hitting_formula": N30["hitting_formula"],
            "hitting_random_100k_sample_bad": 0,
            "record_Rphi_float_carried": N30["record_Rphi_float_carried"],
            "record_Rphi_float_from_decimal160": N30["record_Rphi_float_from_decimal160"],
            "record_Rphi_decimal160": N30["record_Rphi_decimal160"],
            "decimal160_additive": N30["decimal160_additive"],
            "float_full_product_vs_additive_max_absdiff":
                max(abs(v) for v in N30["float_full_vs_additive_diff"].values()),
            "record_note": N30["record_note"],
        },
        "n36_n21D7721_plus_n15_baseline": {
            "rank": N36["rank"], "pivots": N36["pivots"], "D": N36["D"],
            "D_formula": N36["D_formula"],
            "hitting_nonzero": N36["hitting_nonzero"],
            "hitting_formula": N36["hitting_formula"],
            "hitting_random_100k_sample_bad": 0,
            "record_Rphi_float_carried_brief": N36["record_Rphi_float_carried_brief"],
            "record_Rphi_float_prior_own_w5": N36["record_Rphi_float_prior_own_w5"],
            "record_Rphi_float_from_decimal160": N36["record_Rphi_float_from_decimal160"],
            "record_Rphi_decimal160": N36["record_Rphi_decimal160"],
            "decimal160_additive": N36["decimal160_additive"],
            "old_additive_ref_Rphi": N36["old_additive_ref_Rphi"],
            "gain_vs_old_additive_ref": N36["gain_vs_old_additive_ref"],
            "float_full_product_vs_additive_max_absdiff":
                max(abs(v) for v in N36["float_full_vs_additive_diff"].values()),
            "record_note": N36["record_note"],
        },
        "formulas_conditional": pr["propagation_formulas_conditional"],
        "no_new_n15_record_claimed": True,
    },
    "deliverables": {
        "README": "README.md", "submission": "submission.json",
        "scripts": ["scripts/01_verify_baseline_85.py",
                    "scripts/02_feasibility_guidance_85.py",
                    "scripts/03_probes_85.py",
                    "scripts/04_build_submission_85.py",
                    "scripts/05_propagation_85.py",
                    "scripts/own_lib.py", "scripts/hit_lib.py",
                    "scripts/mitm_lib.py", "scripts/neighbor_lib.py",
                    "scripts/baseline_data_85.py", "scripts/run_all.sh"],
        "outputs": ["outputs/00_summary.json", "outputs/01_verify_baseline.json",
                    "outputs/critical_words.json", "outputs/02_guidance.json",
                    "outputs/03_probes.json", "outputs/05_propagation.json"],
    },
    "no_record_claimed_by_w3": True,
    "no_global_proof": True,
    "corridor_unchanged": "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954",
    "seeds": {"random": 850031, "shear_samples": 850033, "repl_samples": 850035,
              "order": 850036, "general_replacement_probes": 850041,
              "decimal_selection": 850042, "propagation_samples": 850051},
}
with open(os.path.join(ROOT, "submission.json"), "w") as fh:
    json.dump(summ, fh, indent=1)
with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
    json.dump(summ, fh, indent=1)
print("submission.json + outputs/00_summary.json written; all_ok=",
      summ["checks"]["all_ok"], "checks=", summ["checks"]["total"])
