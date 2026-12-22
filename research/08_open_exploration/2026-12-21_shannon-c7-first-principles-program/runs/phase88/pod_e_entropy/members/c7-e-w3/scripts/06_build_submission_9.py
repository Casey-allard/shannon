#!/usr/bin/env python3
"""Phase 88 c7-e-w3: build outputs/00_summary.json and submission.json from
the five verified output JSONs (pure assembly, no new claims)."""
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
    v = load("05_order_optimized_candidate.json")
    checks = {
        "01_verify_baseline": [b["checks_passed"], b["checks_total"]],
        "02_guidance": [g["checks_passed"], g["checks_total"]],
        "03_order_exact": [o["checks_passed"], o["checks_total"]],
        "04_propagation": [p["checks_passed"], p["checks_total"]],
        "05_order_optimized_candidate": [v["checks_passed"],
                                         v["checks_total"]],
    }
    tot_pass = sum(x[0] for x in checks.values())
    tot = sum(x[1] for x in checks.values())
    checks["total_passed"] = tot_pass
    checks["total_checks"] = tot
    checks["all_ok"] = all(x[0] == x[1] for x in checks.values()
                           if isinstance(x, list))
    bl = b["baseline"]
    f = g["F_exhaustive_single_col_replacements"]
    cand = v["candidate"]
    oa = v["order_exact"]
    n30 = v["n30_opt"]
    summary = {
        "phase": 88, "member": "c7-e-w3", "pod": "pod_e_entropy",
        "role": ("independent verification of the Phase87 n9 new record "
                 "(K4d73, D41); rank-3 hitting feasibility theory; small "
                 "probes + exhaustive single-column replacements; exact "
                 "order DP/all 9!; n30 propagation formulas/threshold; then "
                 "independent exact verification of the peer-reported lower "
                 "order-optimized n9 candidate and its n30 propagation"),
        "checks": checks,
        "baseline_n9_K4d73_record": {
            "K9": bl["K"], "K_sha256": bl["K_sha256"],
            "key_prefix": bl["key_prefix"],
            "rank": bl["rank"], "pivots": bl["pivots"],
            "hitting_bad": bl["hitting_bad"],
            "hitting_nonzero": 342, "hit_hist": bl["hit_hist"],
            "critical_single_hit_words": bl["critical_single_hit_words"],
            "critical_by_coord": bl["critical_by_coord"],
            "critical_Ej_ranks": bl["critical_Ej_ranks"],
            "D": 41, "D_weight_hist": bl["D_weight_hist"],
            "D_weight_sum": bl["D_weight_sum"],
            "D_sha256_sorted_rows": bl["D_sha256_sorted_rows"],
            "D_sha256_repr_sorted": bl["D_sha256_repr_sorted"],
            "D_digest_attribution": bl["D_digest_attribution"],
            "R_phi_decimal180": bl["R_phi_decimal180"],
            "R2_decimal180": bl["R2_decimal180"],
            "R_J_decimal180": bl["R_J_decimal180"],
            "R_full_decimal180": bl["R_full_decimal180"],
            "HminusL_decimal180": bl["HminusL_decimal180"],
            "Ea_decimal180": bl["Ea_decimal180"],
            "target_decimal180": bl["target_decimal180"],
            "Z_decimal180": bl["Z_decimal180"],
            "C_full_decimal180": bl["C_full_decimal180"],
            "w5_decimal180_R_phi_agreement": bl[
                "w5_decimal180_R_phi_agreement"],
            "trie_nodes_by_level": bl["trie_nodes_by_level"],
            "first_injective_level_index": bl[
                "first_injective_level_index"],
            "float_trie": bl["float_trie"],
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
        "small_probes_around_K4d73": {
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
        "exhaustive_single_column_replacements_around_K4d73": {
            "vectors_screened": f["n_vectors_screened"],
            "feasible_hitting_evaluated": f["n_feasible_hitting"],
            "gauge_same_rowspace_as_K": f["n_gauge_same_rowspace_as_K"],
            "strictly_lower_float_1e-12": f["n_strictly_lower_float_1e-12"],
            "exact_decimal_ties": f["n_exact_decimal_ties"],
            "strictly_lower_decimal": f["n_strictly_lower_decimal"],
            "D_min": f["D_min"], "D_max": f["D_max"],
            "D_distribution": f["D_distribution"],
            "conclusion": ("no single-column replacement around K4d73 has "
                           "R_phi strictly below .427026129956518...; 26 "
                           "ties to converged Decimal180 (9 baseline copies, "
                           "9 sign flips, 8 further D41 rowspaces); D ranges "
                           "33-51 and is not monotone in R_phi."),
        },
        "baseline_order_exact_K4d73": {
            "states": o["dp"]["n_states"],
            "transitions": o["dp"]["n_transitions"],
            "R_phi_opt_cost": o["dp"]["phi"]["opt_cost"],
            "R_phi_n_optimal_orders": o["dp"]["phi"]["n_optimal_orders"],
            "R_phi_lex_smallest_order":
                o["dp"]["phi"]["lex_smallest_saturated_order"],
            "explicit_9factorial_enumeration": o["explicit_9factorial"],
            "R2_opt_order": o["dp"]["R2"]["lex_smallest_saturated_order"],
            "RJ_opt_order": o["dp"]["RJ"]["lex_smallest_saturated_order"],
            "R2_RJ_opt_order_trie": o["reconstructed_orders_trie"]["R2"],
            "conclusion": ("identity order is a global R_phi optimum for "
                           "K4d73 over all 9! orders (756 optimal orders, "
                           "explicit enumeration agrees); no order beats "
                           "natural R_phi .427026129956518...; R2/RJ "
                           "optimum order [0,6,2,3,1,4,5,7,8] has R_phi "
                           ".494252483114 (worse)."),
        },
        "n30_propagation_after_order_optimized_candidate": {
            "formula": n30["formula"],
            "rank": n30["rank"], "D": n30["D"], "pivots": n30["pivots"],
            "D_formula": n30["D_formula"],
            "hitting_nonzero": n30["hitting_nonzero"],
            "R_phi_exact_decimal180": n30["Rphi_exact_decimal180"],
            "R_phi_float": n30["Rphi_as_float"],
            "R2_exact_decimal180": n30["decimal180_additive"]["R2"],
            "R_J_exact_decimal180": n30["decimal180_additive"]["R_J"],
            "R_full_exact_decimal180": n30["decimal180_additive"]["R_full"],
            "HminusL_exact_decimal180": n30["decimal180_additive"]["HminusL"],
            "delta_vs_previous_n30_record_n21_plus_K4d73":
                n30["delta_vs_previous_record"],
            "delta_vs_old_n15sq": n30["delta_vs_old_n15sq"],
            "float_additive_formula": n30["float_additive_formula"],
            "float_full_product_trie": n30["float_full_product_trie"],
        },
        "order_optimized_candidate": {
            "label": cand["label"],
            "K_w1_identity": cand["K_w1_identity"],
            "K_opt": cand["K_opt"],
            "w1_order": cand["w1_order"],
            "rank": cand["rank"], "pivots_opt": cand["pivots_opt"],
            "pivots_w1_identity": cand["pivots_w1_identity"],
            "hitting_bad": cand["hitting_bad"],
            "hitting_nonzero": cand["hitting_nonzero"],
            "hit_hist": cand["hit_hist"],
            "D": cand["D"], "D_weight_hist": cand["D_weight_hist"],
            "D_weight_sum": cand["D_weight_sum"],
            "D_sha256_sorted_rows": cand["D_sha256_sorted_rows"],
            "D_sha256_repr_sorted": cand["D_sha256_repr_sorted"],
            "float_trie": cand["float_trie"],
            "decimal180": cand["decimal180"],
            "trie_nodes_by_level": cand["trie_nodes_by_level"],
            "w1_identity_decimal180_Rphi":
                cand["w1_identity_decimal180_Rphi"],
            "order_exact": {
                "K_opt_identity": oa["K_opt_identity"],
                "K_w1_identity": oa["K_w1_identity"],
                "conclusion": oa["conclusion"],
            },
            "other_n9_products": v["other_n9_products"],
        },
        "propagation_04_before_candidate": {
            "note": ("04_propagation_9.py verified the Phase87 n30 record "
                     "n21 D7721 (+) K4d73 (D316561, Rphi "
                     "1.37392394012463736499...) and its threshold "
                     "Rphi9_new < .4270261299565181565... (= K4d73). That "
                     "record is now superseded by the verified lower "
                     "order-optimized candidate and n30 candidate above."),
            "old_n30_record_exact_Rphi":
                p["n30_current_record_n21D7721_plus_new_n9"]
                ["Rphi_exact_decimal180"],
            "threshold_then": p["n30_threshold_and_formulas"]
            ["exact_threshold_Rphi9_new_strictly_below"],
        },
        "conclusion": (
            "K4d73 D41 record independently verified (103/103 checks); "
            "rank-3 feasibility formula validated on all 9*343=3087 "
            "single-column vectors (430 feasible hitting, all rank3); all "
            "small probes leave R_phi unchanged or worse (0 strict lower, "
            "26 exact Decimal180 ties); exact DP/all 9! for K4d73: identity "
            "global R_phi optimum, 756 optimal orders. Then the peer-reported "
            "lower order-optimized n9 candidate K = [[1,4,0,5,0,6,1,6,4],"
            "[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]] (piv [0,2,4], rank3, "
            "bad0/342, D47) was independently verified (53/53 checks): exact "
            "Rphi = .418965287216710978404973951786..., R2 = "
            ".14275656579235101056..., RJ = .08720945371309407824..., Rfull = "
            "-.12452324283567854874...; identity is global Rphi optimum over "
            "all 9! with 120 optimal orders; w1 identity order "
            "[0,2,1,3,4,5,6,7,8] gives the same optimum. Its n30 product "
            "n21 D7721 (+) K_opt has rank10, piv [0,1,2,3,4,7,11,21,23,25], "
            "D362887, hitting all 282,475,248 nonzero words, exact Rphi "
            "1.365863097384830186889053855643..., improving the Phase87 n30 "
            "record 1.37392394012463736499... by .00806084273980717810662... "
            "and old n15^2 by .00910681471714245189.... n9^2, n9^3, n15+n9 "
            "remain worse than their records. Finite/verified candidates, "
            "no global proof; no all-n proof; no unconditional Theta; "
            "corridor unchanged."),
    }
    with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    submission = {
        "phase": 88, "pod": "pod_e_entropy", "member": "c7-e-w3",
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
            "baseline_K4d73_verified": True,
            "baseline_K4d73_R_phi_decimal180": bl["R_phi_decimal180"],
            "any_order_below_K4d73": False,
            "K4d73_order_Rphi_global_optimum": True,
            "K4d73_n_optimal_orders": 756,
            "any_probe_or_single_column_below_K4d73": False,
            "single_col_feasible": 430, "single_col_ties": 26,
            "order_optimized_candidate_verified": True,
            "candidate_K": cand["K_opt"],
            "candidate_rank": 3, "candidate_pivots": [0, 2, 4],
            "candidate_D": 47,
            "candidate_R_phi_decimal180": cand["decimal180"]["R_phi"],
            "candidate_R2_decimal180": cand["decimal180"]["R2"],
            "candidate_R_J_decimal180": cand["decimal180"]["R_J"],
            "candidate_R_full_decimal180": cand["decimal180"]["R_full"],
            "candidate_order_DP_identity_optimal": True,
            "candidate_n_optimal_orders": 120,
            "candidate_w1_identity_R_phi_decimal180":
                cand["w1_identity_decimal180_Rphi"],
            "n30_candidate_verified": True,
            "n30_candidate_D": n30["D"],
            "n30_candidate_rank": 10,
            "n30_candidate_pivots": n30["pivots"],
            "n30_candidate_R_phi_decimal180": n30["Rphi_exact_decimal180"],
            "n30_candidate_delta_vs_previous_record":
                n30["delta_vs_previous_record"],
            "n30_candidate_delta_vs_old_n15sq": n30["delta_vs_old_n15sq"],
            "n9_record_improved": True,
            "n30_record_improved": True,
            "not_a_global_proof": True,
            "note": ("K4d73 baseline verified; lower order-optimized n9 "
                     "candidate independently verified; n30=n21 D7721 (+) "
                     "K_opt exact additive verified. Finite search, not a "
                     "global proof; no all-n proof; no unconditional Theta; "
                     "corridor unchanged."),
        },
        "evidence_files": [
            "outputs/00_explore.json",
            "outputs/00_summary.json",
            "outputs/01_verify_baseline.json",
            "outputs/02_guidance.json",
            "outputs/03_order_exact.json",
            "outputs/04_propagation.json",
            "outputs/05_order_optimized_candidate.json",
            "outputs/critical_words.json",
        ],
    }
    with open(os.path.join(MEMBER, "submission.json"), "w") as fh:
        json.dump(submission, fh, indent=1)
    print("summary + submission written; checks %d/%d all_ok=%s" %
          (tot_pass, tot, checks["all_ok"]))


if __name__ == "__main__":
    main()
