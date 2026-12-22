#!/usr/bin/env python3
"""Phase 86 c7-e-w3: assemble submission.json and outputs/00_summary.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(ROOT, "outputs")


def load(name):
    with open(os.path.join(OUT, name), "r") as fh:
        return json.load(fh)


b = load("01_verify_baseline.json")
g = load("02_guidance.json")
c = load("02b_feasible_classification.json")
p = load("03_probes.json")
o = load("04_order_exact.json")
pr = load("05_propagation.json")

BL = b["baseline"]
G = g["F_order_landscape"]
S = p["single_entry_neighborhood"]
H = p["shears"]
R = p["general_replacement_probes"]
N33 = pr["n33_n21D7721_plus_n12_baseline"]
N21 = pr["n21_factor"]
N12 = pr["n12_factor"]

summ = {
    "phase": 86, "member": "c7-e-w3", "pod": "pod_e_entropy",
    "role": ("independent n12 D153 baseline verification; rank-4 hitting "
             "feasibility theory; critical words/symmetry/order guidance; "
             "exact global order DP; small exact probes; n33 = n21 D7721 (+) "
             "n12 propagation formula/baseline validation; no record claim"),
    "checks": {
        "01_verify_baseline": [b["checks_passed"], b["checks_total"]],
        "02_guidance": [g["checks_passed"], g["checks_total"]],
        "02b_feasible_classification": [c["checks_passed"], c["checks_total"]],
        "03_probes": [p["checks_passed"], p["checks_total"]],
        "04_order_exact": [o["checks_passed"], o["checks_total"]],
        "05_propagation": [pr["checks_passed"], pr["checks_total"]],
        "total": (b["checks_passed"] + g["checks_passed"] + c["checks_passed"] +
                  p["checks_passed"] + o["checks_passed"] + pr["checks_passed"]),
        "total_checks": (b["checks_total"] + g["checks_total"] + c["checks_total"] +
                         p["checks_total"] + o["checks_total"] + pr["checks_total"]),
        "all_ok": bool(b["all_checks_ok"] and g["all_checks_ok"] and
                       c["all_checks_ok"] and p["all_checks_ok"] and
                       o["all_checks_ok"] and pr["all_checks_ok"]),
    },
    "baseline_n12_D153": {
        "K12": BL["K"], "K_sha256": BL["K_sha256"],
        "is_canonical_RREF": BL["is_canonical_RREF"],
        "rank": BL["rank"], "pivots": BL["pivots"],
        "n": 12, "bad": 0, "nonzero_codewords": 2400,
        "hit_min": BL["hit_min"], "hit_max": BL["hit_max"],
        "hit_exact_sum": BL["hit_exact_sum"],
        "hit_hist": BL["hit_hist"],
        "hits_by_coord_uniform_686": BL["hits_by_coord"],
        "critical_words": BL["critical_single_hit_words"],
        "critical_by_coord": BL["critical_by_coord"],
        "critical_values_3_4": BL["critical_values_3_4"],
        "D": 153, "D_weight_hist": BL["D_weight_hist"],
        "D_sha256_sorted_rows": BL["D_sha256_sorted_rows"],
        "D_mitm_splits_equal": BL["D_mitm_splits"],
        "D_full_3pow12_scan_equal": BL["D_full_3pow12_scan_equal"],
        "D_DP_hist_equal": BL["D_DP_hist_equal"],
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
        "brief_float_comparison": BL["brief_float_comparison"],
        "brief_float_note": (
            "Brief floats are float-evaluator values: brief R_phi record "
            ".5590882802896151 matches binary64 of Decimal160 ("
            ".5590882802896152) to 1.1e-16; brief high evaluator "
            ".5590882802896195 differs by 4.3e-15; brief R2 .3340663669789712 "
            "differs from Decimal160-rounded .3340663669789651 by 6.1e-15; "
            "brief RJ .25179456745263584 differs by 1.17e-14; Rfull "
            "-.14440468029020392 differs by 5.6e-17. Exact comparisons use "
            "converged Decimal160; all brief floats lie within 1.2e-14."),
        "brief_decimal_token": BL["brief_decimal_token_agreement"],
        "prior_decimal102_max_absdiff": max(
            float(v) for v in BL["prior_decimal102_abs_diffs"].values()),
        "trie_nodes_by_level": BL["trie_nodes_by_level"],
        "natural_trie_first_injective_level": 7,
        "natural_trie_Ephi_positive_levels": BL["trie_Ephi_positive_levels"],
        "natural_trie_Ephi_zero_levels": BL["trie_Ephi_zero_levels"],
    },
    "theory_guidance": {
        "feasibility": (
            "bad(K+v e_j^T)=#{a in E_j:(c_j+a.v) mod 7 not in {3,4}}; "
            "B=RREF(E_j), U=E_j[:,piv], y=Bv: constraints u.y in {0,bval}, "
            "bval=1 if c=3 else 6; #feasible v=|Y_j|*7^{4-r_j} of 2401. "
            "All feasible replacements keep rank 4; v in ker B feasible."),
        "feasibility_rows": [
            {k: r[k] for k in ["col", "m_critical", "r_j", "Y_size",
                               "feasible_v_count", "feasible_fraction",
                               "kernel_dim"]}
            for r in g["B_column_feasibility"]["rows"]],
        "feasibility_total_feasible_v": g["B_column_feasibility"]["total_feasible_v_all_cols"],
        "feasibility_total_v_choices": g["B_column_feasibility"]["total_v_choices_all_cols"],
        "feasibility_direct_all_v_validated": True,
        "feasible_classification": {
            "total_feasible_v": c["total_feasible_v"],
            "total_single_entry_or_shear": c["total_single_entry_or_shear_feasible"],
            "total_genuinely_new_v": c["total_genuinely_new_v"],
            "genuinely_new_by_col": {str(r["col"]): r["genuinely_new_count"]
                                     for r in c["rows"]},
            "note": ("All 3020 feasible v classified against the 24 single-entry "
                     "vectors and 48 distinct shear vectors (24 overlap): 2815 "
                     "are genuinely new (neither single-entry nor shear)."),
        },
        "gauge": g["A_gauge"]["conclusion"],
        "row_shears": g["A_gauge"]["row_shears"],
        "row_swaps": g["A_gauge"]["row_swaps"],
        "sign_flips": "12 single + 5 multi (4 cols): exact gauge, D sign-relabelled, metrics invariant, bad0",
        "non_sign_scalings": {
            "n": g["A_gauge"]["non_sign_scalings"]["n"],
            "all_break_hitting": g["A_gauge"]["non_sign_scalings"]["all_brute_equal_m_j"],
            "min_bad": g["A_gauge"]["non_sign_scalings"]["min_bad"],
            "max_bad": g["A_gauge"]["non_sign_scalings"]["max_bad"]},
        "single_entry": {
            "n_candidates": 288, "all_rank4": True,
            "n_feasible": g["C_single_entry"]["n_feasible"],
            "n_infeasible": g["C_single_entry"]["n_infeasible"],
            "feasible_by_col": g["C_single_entry"]["feasible_by_col"],
            "n_gauge_ties": S["n_gauge"],
            "n_gauge_sign_flip_rowspace": S["n_gauge_sign_flip_rowspace"],
            "n_gauge_D_sign_only": S["n_gauge_D_sign_only"],
            "n_nontrivial": S["n_nontrivial"],
            "n_nontrivial_improving": S["n_nontrivial_improving"],
            "pred_equals_full_brute_all": True,
            "infeasible_pred_bad_histogram": g["C_single_entry"]["infeasible_pred_bad_histogram"],
            "D_range": [S["D_min"], S["D_max"]],
            "best_nontrivial": S["best_nontrivial"],
            "best_by_R2": S["best_nontrivial_by_R2"],
            "best_by_R_full": S["best_nontrivial_by_R_full"],
        },
        "shears": {
            "n_candidates": 864, "n_feasible": 369,
            "diagonal_feasible_a5_sign_flips": 12,
            "offdiagonal_feasible": 357,
            "n_sign_gauge_ties": H["n_gauge"],
            "n_gauge_sign_flip_rowspace": H["n_gauge_sign_flip_rowspace"],
            "n_gauge_D_sign_only": H["n_gauge_D_sign_only"],
            "n_offdiag_sign_gauge_ties": H["n_offdiag_gauge"],
            "n_nontrivial": H["n_nontrivial"],
            "n_nontrivial_improving": H["n_nontrivial_improving"],
            "pred_equals_full_brute_all": True,
            "infeasible_pred_bad_histogram": g["D_shears"]["infeasible_pred_bad_histogram"],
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
            "note": ("1 deterministic feasible replacement per column chosen "
                     "from the exact feasible set avoiding single-entry/shear "
                     "vectors where possible; for columns 1,2,5,7,9,11 the "
                     "feasible set outside single-entry/shear/kernel was empty "
                     "and the selected vector is a single-entry/shear vector "
                     "(flagged in 03_probes.json rows). All 12 hit (pred_bad 0)."),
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
            "exact_order_dp": {
                "n_states": 4096,
                "R_phi_global_opt_cost": o["dp"]["phi"]["opt_cost"],
                "R_phi_n_optimal_orders": o["dp"]["phi"]["n_optimal_orders"],
                "R_phi_lex_smallest_optimal_order":
                    o["dp"]["phi"]["lex_smallest_saturated_order"],
                "identity_is_global_R_phi_optimum": True,
                "alt_order": o["alt_order"],
                "alt_order_R_phi_ties_identity": True,
                "alt_order_RJ_gain": o["alt_order_direct_cost"]["RJ"] -
                    o["identity_direct_cost"]["RJ"],
                "R2_global_opt_order":
                    o["dp"]["R2"]["lex_smallest_saturated_order"],
                "R2_global_opt_value": o["reconstructed_orders_trie"]["R2"]["trie_R2"],
                "R2_opt_order_R_phi":
                    o["reconstructed_orders_trie"]["R2"]["trie_R_phi"],
                "note": ("Exact subset DP over all 12!=479,001,600 orders: "
                         "identity is a global R_phi optimum (25920 optimal "
                         "orders); identity is NOT R2/RJ optimal (R2-opt order "
                         "lowers R2 to .0637359215687 but raises R_phi to "
                         ".680779910073)."),
            },
        },
    },
    "probes": {
        "n_exact_structural_probes": S["n"] + H["n"] + R["n"],
        "n_strictly_below_baseline": 0,
        "decimal_probes": [
            {k: r[k] for k in ["label", "R_phi_decimal80",
                               "delta_R_phi_vs_baseline_decimal160",
                               "is_gauge_tie", "worse_than_baseline_Rphi"]}
            for r in p["decimal_probes"]],
        "brute_validation": p["brute_validation"],
        "verdict": ("baseline holds; 0 of %d exact structural probes strictly "
                    "below exact baseline R_phi; gauge ties exact (D sign-"
                    "isomorphic, D=153); best nontrivial single edit "
                    "(i=0,j=3,t=5) and best nontrivial shear (j=3,k=0,a=5) "
                    "both have D=139, R_phi .5685935786652183 "
                    "(+.0095052983756); no R_phi<=0, no negative R2; "
                    "R2/RJ/Rfull not simultaneously improved by R_phi-best "
                    "candidate (R2 best is .330688728568 at R_phi .57951679291)" %
                    (S["n"] + H["n"] + R["n"])),
        "gauge_caveat": ("15 of 123 feasible single-entry edits are exact D "
                         "sign-isomorphic ties: 10 have rowspace equal to a "
                         "column-sign flip of K; 5 are D-sign-gauge-only "
                         "(rowspace not a column-sign flip of K) yet identical "
                         "D set up to signs and hence identical all metrics. "
                         "Same for shears: 37 gauge = 27 sign-flip-rowspace "
                         "+ 10 D-sign-gauge-only."),
    },
    "propagation_n33": {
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
        "n12_factor_verified": {
            "D": 153, "rank": 4, "pivots": [0, 1, 2, 3],
            "hitting_bad0": 2400,
            "R_phi_decimal160": N12["decimal160"]["R_phi"],
        },
        "n33_n21D7721_plus_n12_baseline": {
            "rank": N33["rank"], "pivots": N33["pivots"], "D": N33["D"],
            "D_formula": N33["D_formula"],
            "hitting_nonzero": N33["hitting_nonzero"],
            "hitting_formula": N33["hitting_formula"],
            "hitting_random_100k_sample_bad": 0,
            "record_Rphi_float_carried_brief": 1.5059860904577344,
            "record_Rphi_float_binary64_repr": N33["record_Rphi_float_carried"],
            "record_Rphi_float_from_decimal160": N33["record_Rphi_float_from_decimal160"],
            "record_Rphi_decimal160": N33["record_Rphi_decimal160"],
            "prior_decimal79_Rphi_absdiff": N33["prior_decimal79_Rphi_absdiff"],
            "decimal160_additive": N33["decimal160_additive"],
            "float_full_product_vs_additive_max_absdiff":
                max(abs(v) for v in N33["float_full_vs_additive_diff"].values()),
            "record_note": N33["record_note"],
        },
        "formulas_conditional": pr["propagation_formulas_conditional"],
        "no_new_n12_record_claimed": True,
    },
    "baseline_verdict": "PASS",
    "new_record_found_by_w3": False,
    "no_record_claimed_by_w3": True,
    "no_global_proof": True,
    "corridor_unchanged": "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954",
    "seeds": {"random_gl": 860031, "shear_samples": 860033,
              "repl_samples": 860035, "order": 860036,
              "general_replacement_probes": 860041,
              "decimal_selection": 860042, "propagation_samples": 860051},
    "deliverables": {
        "README": "README.md", "submission": "submission.json",
        "scripts": ["scripts/01_verify_baseline_86.py",
                    "scripts/02_feasibility_guidance_86.py",
                    "scripts/02b_feasible_classification_86.py",
                    "scripts/03_probes_86.py",
                    "scripts/04_order_exact_86.py",
                    "scripts/05_propagation_86.py",
                    "scripts/06_build_submission_86.py",
                    "scripts/00_explore_n12.py", "scripts/00b_explore_feas.py",
                    "scripts/own_lib.py", "scripts/hit_lib.py",
                    "scripts/mitm_lib.py", "scripts/neighbor_lib.py",
                    "scripts/baseline_data_12.py", "scripts/run_all.sh"],
        "outputs": ["outputs/00_summary.json", "outputs/01_verify_baseline.json",
                    "outputs/critical_words.json", "outputs/02_guidance.json",
                    "outputs/02b_feasible_classification.json",
                    "outputs/03_probes.json", "outputs/04_order_exact.json",
                    "outputs/05_propagation.json"],
    },
}
with open(os.path.join(ROOT, "submission.json"), "w") as fh:
    json.dump(summ, fh, indent=1)
with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
    json.dump(summ, fh, indent=1)
print("submission.json + outputs/00_summary.json written; all_ok=",
      summ["checks"]["all_ok"], "checks=", summ["checks"]["total"],
      "/", summ["checks"]["total_checks"])
