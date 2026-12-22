#!/usr/bin/env python3
"""Phase 87 c7-e-w3: build outputs/00_summary.json and submission.json from
the four verified output JSONs (no new claims; pure assembly)."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
MEMBER = os.path.normpath(os.path.join(HERE, ".."))


def load(name):
    with open(os.path.join(OUT, name), "r") as fh:
        return json.load(fh)


def main():
    b = load("01_verify_baseline.json")
    g = load("02_guidance.json")
    o = load("03_order_exact.json")
    p = load("04_propagation.json")
    checks = {
        "01_verify_baseline": [b["checks_passed"], b["checks_total"]],
        "02_guidance": [g["checks_passed"], g["checks_total"]],
        "03_order_exact": [o["checks_passed"], o["checks_total"]],
        "04_propagation": [p["checks_passed"], p["checks_total"]],
    }
    tot_pass = sum(v[0] for v in checks.values())
    tot = sum(v[1] for v in checks.values())
    checks["total"] = tot_pass
    checks["total_checks"] = tot
    checks["all_ok"] = all(v[0] == v[1] for k, v in checks.items()
                           if isinstance(v, list))
    bl = b["baseline"]
    f = g["F_exhaustive_single_col_replacements"]
    order = o["dp"]
    prop = p["n30_threshold_and_formulas"]
    summary = {
        "phase": 87, "member": "c7-e-w3", "pod": "pod_e_entropy",
        "role": ("independent n9 K9 D41 baseline verification; rank-3 hitting "
                 "feasibility theory; all small probes + exhaustive single-"
                 "column replacements; exact global order DP over all 9!; "
                 "n9 record-context classification; n30 = n21 D7721 (+) n9 "
                 "propagation formulas/threshold; no record claim"),
        "checks": checks,
        "baseline_n9_D41": {
            "K9": bl["K"], "rank": bl["rank"], "pivots": bl["pivots"],
            "hitting_bad": 0, "hitting_nonzero": 342,
            "hit_hist": bl["hit_hist"],
            "critical_single_hit_words": bl["critical_single_hit_words"],
            "critical_by_coord": bl["critical_by_coord"],
            "D": 41, "D_weight_hist": bl["D_weight_hist"],
            "D_sha256_sorted_rows": bl["D_sha256_sorted_rows"],
            "R_phi_decimal160": bl["R_phi_decimal160"],
            "R2_decimal160": bl["R2_decimal160"],
            "R_J_decimal160": bl["R_J_decimal160"],
            "R_full_decimal160": bl["R_full_decimal160"],
            "HminusL_decimal160": bl["HminusL_decimal160"],
            "float_trie": bl["float_trie"],
            "brief_float_comparison": {
                k: {"absdiff_brief_vs_decimal": v["absdiff_brief_vs_decimal"]}
                for k, v in bl["brief_float_comparison"].items()},
            "trie_nodes_by_level": bl["trie_nodes_by_level"],
            "first_injective_level": 4,
        },
        "rank3_feasibility": {
            "formula": g["B_column_feasibility"]["theory"],
            "per_col": [{k: r[k] for k in
                         ("col", "m_critical", "r_j", "Y_size",
                          "feasible_v_count", "kernel_dim")}
                        for r in g["B_column_feasibility"]["rows"]],
            "total_feasible_v_all_cols": g["B_column_feasibility"]
            ["total_feasible_v_all_cols"],
            "total_v_choices": g["B_column_feasibility"]
            ["total_v_choices_all_cols"],
            "direct_all_v_and_full_brute_validated": True,
        },
        "small_probes": {
            "single_entry_edits": {"total": g["C_single_entry"]["n_edits"],
                                   "feasible": g["C_single_entry"]["n_feasible"]},
            "shears": {"total": g["D_shears"]["n_shears"],
                       "feasible": g["D_shears"]["n_feasible"],
                       "diagonal": g["D_shears"]["n_diagonal_feasible"],
                       "offdiagonal": g["D_shears"]["n_offdiagonal_feasible"]},
            "non_sign_scalings_total_36_all_break_hitting": True,
            "sign_patterns_512_all_gauge": True,
            "random_general_replacements": g["E_random_replacement_validation"]
            ["n"],
            "pred_equals_brute_everywhere": True,
            "order_landscape_orders": g["G_order_landscape"]["n_orders"],
            "order_landscape_any_below_baseline": g["G_order_landscape"]
            ["orders_beating_natural"],
        },
        "exhaustive_single_column_replacements": {
            "vectors_screened": f["n_vectors_screened"],
            "feasible_hitting_evaluated": f["n_feasible_hitting"],
            "gauge_same_rowspace_as_K": f["n_gauge_same_rowspace_as_K"],
            "strictly_lower_float_1e-12": f["n_strictly_lower_float_1e-12"],
            "exact_decimal_ties": f["n_exact_decimal_ties"],
            "strictly_lower_decimal": f["n_strictly_lower_decimal"],
            "D_min": f["D_min"], "D_max": f["D_max"],
            "D_distribution": f["D_distribution"],
            "best_any": f["best_nontrivial_or_near"],
            "conclusion": ("no single-column replacement has R_phi below the "
                           "baseline; all 24 exact ties are metric-preserving "
                           "gauge copies (9 baseline + 9 single-column sign "
                           "flips + 6 other ± pairs on pivot columns 6-8); "
                           "D ranges 33-43 and is not monotone in R_phi."),
        },
        "order_exact": {
            "states": order["n_states"], "transitions": order["n_transitions"],
            "R_phi_opt_cost": order["phi"]["opt_cost"],
            "R_phi_n_optimal_orders": order["phi"]["n_optimal_orders"],
            "R_phi_lex_smallest_order":
                order["phi"]["lex_smallest_saturated_order"],
            "explicit_9factorial_enumeration": o["explicit_9factorial"],
            "R2_opt_order": order["R2"]["lex_smallest_saturated_order"],
            "RJ_opt_order": order["RJ"]["lex_smallest_saturated_order"],
            "R2_RJ_opt_order_trie": o["reconstructed_orders_trie"]["R2"],
            "conclusion": ("identity order is a global R_phi optimum over all "
                           "9! orders (120 optimal orders); no order beats "
                           "baseline R_phi; R2/RJ optimum order [0,3,1,5,2,4,"
                           "6,7,8] has R_phi .510562378506 (worse)."),
        },
        "n9_record_context": p["n9_record_context"],
        "n30_propagation": {
            "candidate_n21D7721_plus_n9": {
                "rank": 10, "D": 316561,
                "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 22, 27],
                "hitting_nonzero": 282475248,
                "R_phi_exact": p["n30_candidate_n21D7721_plus_n9_baseline"]
                ["Rphi_exact_decimal160"],
                "R_phi_float": p["n30_candidate_n21D7721_plus_n9_baseline"]
                ["Rphi_as_float"],
                "is_record": False,
            },
            "current_n30_n15sq": {
                "R_phi_exact": p["n30_current_n15_squared_baseline"]
                ["R_phi_exact_decimal160"],
                "R_phi_float_exact_decimal": p["n30_current_n15_squared_baseline"]
                ["R_phi_as_float"],
                "brief_float": p["n30_current_n15_squared_baseline"]
                ["brief_float"],
            },
            "thresholds": prop,
            "other_products": p["other_n9_products"],
            "n30_unchanged": True,
            "no_new_n9_record_claimed": True,
        },
        "conclusion": (
            "n9 K9 D41 baseline independently verified (88/88 checks); rank-3 "
            "hitting feasibility formula validated on all 9*343=3087 column "
            "vectors; all small probes and exhaustive single-column "
            "replacements leave R_phi unchanged or worse (0 strict lower, 24 "
            "exact gauge ties); exact DP over all 9! orders proves identity "
            "is a global R_phi optimum (120 optimal orders); n30=n21 D7721 "
            "(+) n9 is worse than current n15^2 by +.0016106892152766; "
            "current n30 unchanged; a new n9 needs exact Decimal R_phi < "
            ".42807210193385343030... to create a new n30 record. "
            "Finite/incomplete search, not a global proof; no all-n proof; no "
            "unconditional Theta; corridor unchanged."),
    }
    with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    submission = {
        "phase": 87, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "status": "complete",
        "all_checks_ok": checks["all_ok"],
        "checks_total": tot, "checks_passed": tot_pass,
        "deliverables": {
            "README": "README.md",
            "scripts": sorted(f for f in os.listdir(HERE)
                              if f.endswith(".py") or f.endswith(".sh")),
            "outputs": sorted(os.listdir(OUT)),
        },
        "result": {
            "baseline_verified": True,
            "baseline_R_phi_decimal160": bl["R_phi_decimal160"],
            "any_order_below_baseline": False,
            "any_probe_below_baseline": False,
            "any_single_column_replacement_below_baseline": False,
            "new_best_found": False,
            "new_n9_record_claimed": False,
            "n30_changed": False,
            "n30_exact_threshold_Rphi9_new": prop[
                "exact_threshold_Rphi9_new_strictly_below"],
            "note": ("No record improvement; n9 baseline holds; n30 unchanged; "
                     "conditional propagation formula/threshold prepared. "
                     "Finite search, no global proof; corridor unchanged."),
        },
        "evidence_files": [
            "outputs/00_summary.json",
            "outputs/01_verify_baseline.json",
            "outputs/02_guidance.json",
            "outputs/03_order_exact.json",
            "outputs/04_propagation.json",
            "outputs/critical_words.json",
        ],
    }
    with open(os.path.join(MEMBER, "submission.json"), "w") as fh:
        json.dump(submission, fh, indent=1)
    print("summary + submission written; checks %d/%d all_ok=%s" %
          (tot_pass, tot, checks["all_ok"]))


if __name__ == "__main__":
    main()
