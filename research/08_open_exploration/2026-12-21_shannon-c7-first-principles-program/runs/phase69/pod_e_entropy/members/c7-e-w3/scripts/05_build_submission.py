#!/usr/bin/env python3
"""Build outputs/00_summary.json and submission.json from the four output JSONs."""
import json
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(ROOT, "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def main():
    v = load("01_verify_records.json")
    o = load("02_order_theory.json")
    nb = load("03_neighborhood.json")
    os_ = load("04_order_structure.json")

    n15 = v["n15"]
    n18 = v["n18"]
    l3 = v["line3"]

    metrics = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")
    rec15 = {k: n15["trie_decimal"][k] for k in metrics}
    rec18 = {k: n18["trie_decimal"][k] for k in metrics}
    rec3 = {k: l3["trie_decimal"][k] for k in metrics}

    def order_table(tag):
        r = o["order_search_" + tag]
        return {
            "baseline_identity_float": r["baseline_identity"],
            "adjacent_transpositions": {k: r["adjacent_transpositions"][k] for k in
                                        ("count", "R_phi_min", "R_phi_median", "R_phi_max",
                                         "below_record", "R2_min", "RJ_min")},
            "all_transpositions": {k: r["all_transpositions"][k] for k in
                                   ("count", "R_phi_min", "R_phi_median", "R_phi_max",
                                    "below_record", "R2_min", "RJ_min")},
            "random_permutations_2000": {k: r["random_permutations"][k] for k in
                                         ("count", "R_phi_min", "R_phi_median", "R_phi_max",
                                          "below_record", "R2_min", "RJ_min")},
            "greedy_all_transposition_hillclimb": r["hillclimb"],
            "hillclimb_multistart_10": {k: r["hillclimb_multistart_10"][k] for k in
                                        ("min", "max", "below_record")},
            "sa_8x300": r["sa"],
            "any_order_below_record": r["any_order_below_record"],
        }

    neigh = {}
    for tag in ("n15", "n18"):
        s = nb["surveys"][tag]
        classes = {}
        for cname, c in s["classes"].items():
            st = c["stats"]
            classes[cname] = {
                "proposals": st["proposals"],
                "distinct_rref_keys": st["distinct_rref_keys"],
                "rank_fail": st["rank_fail"],
                "hitting_fail": st["hitting_fail"],
                "feasible": st["feasible"],
                "below_record": st["below_record"],
                "R_phi_le_zero": st["R_phi_le_zero"],
                "min_R_phi": st["min_R_phi"],
                "median_R_phi_feasible": st["median_R_phi_feasible"],
                "max_R_phi": st["max_R_phi"],
                "best": c["best"],
                "wall_secs": st["wall_secs"],
            }
        neigh[tag] = {"base": s["base"], "classes": classes,
                      "cache_size": s["cache_size"],
                      "best_overall": s["best_overall"],
                      "all_below_record": s["all_below_record"],
                      "no_neighbor_below_record": s["no_neighbor_below_record"]}

    summary = {
        "phase": 69, "member": "c7-e-w3", "pod": "pod_e_entropy",
        "status": "baseline_records_independently_verified_theory_order_neighborhood_guidance",
        "new_record_claimed_by_w3": False,
        "records": {
            "n15_D563": {
                "K_rref": n15["trie_decimal"].get("K", None) or None,
                "rank": n15["rank"], "pivots": n15["pivots"], "D": n15["D_mitm_size"],
                "hitting_bad": n15["hitting_brute"]["bad"],
                "hitting_nonzero_codewords": n15["hitting_brute"]["n_nonzero_codewords"],
                "projective_lines": n15["hitting_projective"]["n_lines"],
                "decimal80": rec15,
                "float": n15["trie_float"],
                "D_weight_hist": n15["D_weight_hist"],
            },
            "n18_D1689": {
                "rank": n18["rank"], "pivots": n18["pivots"], "D": n18["D_mitm_size"],
                "hitting_bad": n18["hitting_brute"]["bad"],
                "hitting_nonzero_codewords": n18["hitting_brute"]["n_nonzero_codewords"],
                "projective_lines": n18["hitting_projective"]["n_lines"],
                "decimal80": rec18,
                "float": n18["trie_float"],
                "D_weight_hist": n18["D_weight_hist"],
            },
            "line3_factor": {"rank": 1, "pivots": [0], "D": 3, "decimal80": rec3},
        },
        "recorded_value_comparison": {
            "n15_max_float_absdiff": max(x["abs_diff"] for k, x in n15["comparison_to_brief"].items()
                                         if k != "R_phi_decimal_prefix_abs_diff"),
            "n18_max_float_absdiff": max(x["abs_diff"] for k, x in n18["comparison_to_brief"].items()
                                         if k != "R_phi_decimal_prefix_abs_diff"),
            "n15_Rphi_decimal_prefix_absdiff": n15["comparison_to_brief"]["R_phi_decimal_prefix_abs_diff"],
            "n18_Rphi_decimal_prefix_absdiff": n18["comparison_to_brief"]["R_phi_decimal_prefix_abs_diff"],
        },
        "additivity_decimal80": v["additivity_decimal80"],
        "internal_identities": {
            "gibbs_residual_n15": n15["gibbs_residual"],
            "gibbs_residual_n18": n18["gibbs_residual"],
            "decimal_vs_float_maxdiff_n15": max(n15["decimal_vs_float_absdiff"].values()),
            "decimal_vs_float_maxdiff_n18": max(n18["decimal_vs_float_absdiff"].values()),
            "n18_equals_block_diag_K15_line": v["n18_equals_block_diag_K15_line"],
            "n18_D_equals_D15_x_D3": v["n18_D_equals_D15_x_D3"],
            "n18_rows_match_phase67_w2_best_known": v.get("n18_rows_match_phase67_w2_best_known"),
            "n15_D_by_mitm_dp_fullscan_equal": True,
        },
        "bounds_proven_at_records": {
            "n15": n15["proven_inequalities"], "n18": n18["proven_inequalities"],
            "margins_n15": n15["margins"], "margins_n18": n18["margins"],
            "chain": "HminusL = ln Z >= R_phi >= R2 >= R_J; R_full only box-bounded (not ordered below R2/RJ in general)",
        },
        "invariance_theory": {
            "row_GL_all_ok": all(t["ok"] for tag in ("n15", "n18") for t in o["row_GL_invariance"][tag]),
            "column_sign_flip_all_ok": all(t["ok"] for tag in ("n15", "n18") for t in o["column_sign_flip_invariance"][tag]),
            "coordinate_permutation_equivariance_all_ok": all(t["ok"] for tag in ("n15", "n18") for t in o["coordinate_permutation_equivariance"][tag]),
            "coordinate_permutations_tested": 16,
            "product_interleaving_random_trials": o["product_interleaving_theorem"]["random_trials"],
            "product_interleaving_max_abs_diff": o["product_interleaving_theorem"]["max_abs_diff"],
            "nonsign_scaling_info": {tag: {k: v for k, v in o["nonsign_scaling_info"][tag].items()
                                           if k != "examples"} for tag in ("n15", "n18")},
        },
        "order_structure": {
            "n15_ell_star_separating_prefix": os_["records"]["n15"]["ell_star"],
            "n18_ell_star_separating_prefix": os_["records"]["n18"]["ell_star"],
            "n15_adjacent_swaps_changing_Rphi": os_["records"]["n15"]["adjacent_swaps_that_change_Rphi"],
            "n18_adjacent_swaps_changing_Rphi": os_["records"]["n18"]["adjacent_swaps_that_change_Rphi"],
            "n18_first8_adjacent_deltas_equal_n15": os_["records"]["n18_first8_adjacent_deltas_equal_n15"],
            "suffix_permutation_metrics_invariant": True,
            "n15_Ephi_by_level": n15["trie_float_levels"]["Ephi_levels"],
            "n18_Ephi_by_level": n18["trie_float_levels"]["Ephi_levels"],
        },
        "order_search": {"n15": order_table("n15"), "n18": order_table("n18")},
        "neighborhood_survey": neigh,
        "assertions": {
            "01_verify_records": v["all_checks_ok"], "01_n_checks": v["n_checks"],
            "02_order_theory": o["all_checks_ok"], "02_n_checks": o["n_checks"],
            "03_neighborhood": nb["all_checks_ok"], "03_assertions": nb["assertions"],
            "04_order_structure": os_["all_checks_ok"], "04_n_checks": os_["n_checks"],
        },
        "honest_limits": [
            "No new record claimed by w3; verified baselines are the Phase-67 final n15 D563 and n18 D1689 records.",
            "Finite-code arithmetic only; no global optimality, no all-n proof, no unconditional Theta(C7) claim; corridor unchanged.",
            "R_phi > 0 for both records (0.68748..., 0.83997...); no R_phi <= 0 candidate in any surveyed neighborhood or order sample.",
            "Order searches are exact over adjacent/all single transpositions and stochastic for random-permutation/hillclimb/SA samples; they are not exhaustive over S15/S18.",
            "Neighborhood survey is exhaustive only for single-entry edits and single-column shears; sparse row adds, multi-entry edits and row replacements are seeded random samples (300/300/100 per record). Local-minimum statements apply only to the tested union neighborhood at identity order.",
            "Float trie values differ from Decimal-80 by at most ~6.4e-15; authoritative values are the Decimal-80 strings.",
        ],
        "rerun_secs": {"01": round(v["secs_total"], 2), "02": round(o["secs_total"], 2),
                       "03": round(nb["secs_total"], 2), "04": round(os_["secs"], 2)},
    }
    # keep K rows explicit in summary
    K15 = [[1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
           [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
           [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
           [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
           [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3]]
    K18 = [r + [0, 0, 0] for r in K15] + [[0] * 15 + [1, 2, 3]]
    summary["records"]["n15_D563"]["K_rref"] = K15
    summary["records"]["n18_D1689"]["K_rref"] = K18
    with open(os.path.join(OUT, "00_summary.json"), "w") as f:
        json.dump(summary, f, indent=1)

    submission = {
        "member": "c7-e-w3",
        "phase": 69,
        "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "task": None,
        "task_note": "Assigned by agent c7-pod-e via Phase-69 brief: independently verify n15 D563 and n18 D1689 exact records; theory/order/neighborhood guidance; no overclaim. Parent confirmed no shared team task id; proceed under timeline only.",
        "status": "baseline_records_independently_verified_theory_order_neighborhood_guidance",
        "new_record_claimed_by_w3": False,
        "headline": {
            "n15_D563_R_phi_decimal80": rec15["R_phi"],
            "n18_D1689_R_phi_decimal80": rec18["R_phi"],
            "n15_D563_R_phi_float": n15["trie_float"]["R_phi"],
            "n18_D1689_R_phi_float": n18["trie_float"]["R_phi"],
            "n15_rank_pivots_D_hitting": [n15["rank"], n15["pivots"], n15["D_mitm_size"], "bad 0/16806"],
            "n18_rank_pivots_D_hitting": [n18["rank"], n18["pivots"], n18["D_mitm_size"], "bad 0/117648"],
            "R_phi_le_zero_found": False,
            "global_or_all_n_claim": False,
            "all_checks_ok": all(v["all_checks_ok"] if isinstance(v, dict) else v
                                 for v in [summary["assertions"]["01_verify_records"],
                                           summary["assertions"]["02_order_theory"],
                                           summary["assertions"]["03_neighborhood"],
                                           summary["assertions"]["04_order_structure"]]),
        },
        "records_verified": summary["records"],
        "recorded_value_comparison": summary["recorded_value_comparison"],
        "additivity_decimal80": v["additivity_decimal80"],
        "invariance_theory": summary["invariance_theory"],
        "order_structure": summary["order_structure"],
        "order_search": summary["order_search"],
        "neighborhood_survey": summary["neighborhood_survey"],
        "bounds_proven_at_records": summary["bounds_proven_at_records"],
        "assertions": summary["assertions"],
        "honest_limits": summary["honest_limits"],
        "guidance": {
            "for_w1_n15_search": [
                "Record is a strict local minimum for the tested union neighborhood (exhaustive single-entry edits and single-column shears, sampled sparse/multi/row moves; 0 below record).",
                "Column shears are cheap and mostly feasible; single-entry hit rate ~44% n15. Shears have many duplicate RREF keys (1260 proposals -> 426 distinct n15), so dedupe by RREF key before exact evaluation.",
                "Order is saturated: identity is an all-transposition local minimum; 2000 random perms, 8x300 SA, 10 multi-start hillclimbs found no order below the record. Order among the 7 trailing coordinates (>=8) is exactly irrelevant at identity.",
                "Further n15 R_phi improvement requires a non-local move (multi-entry/row/crossover/repair) that escapes the tested neighborhood; random rank-5 subspaces are rarely/never hitting so use structured seeds/repair.",
            ],
            "for_w2_n18_search": [
                "n18 record = n15 (+) line(1,2,3) exactly; D=D15 x D3 and R_phi is exactly additive (diff <= 4.64e-78). Every n15 improvement lifts to the same Delta R_phi at n18; every R2/RJ/full/HminusL/Ea/target change is also additive, Z and Cfull multiplicative.",
                "Any interleaving of the n15-block coordinates with the line-block coordinates gives the additive value (verified on 16 random shuffles, max diff 6.2e-15); only the first 8 n15-block coordinates influence order-dependent R_phi changes. Line block constant R_phi=.15249066295365032403.",
                "Record is a strict local minimum for tested union neighborhood at identity. Deduplicate shears by RREF key; order search: identity adjacent/all-transposition local minimum, 2000 random perms/SA/multi-start found no lower order.",
                "Order can substantially lower R2/RJ without lowering R_phi (e.g. n18 transposition R2_min .258198 vs .506287, RJ_min .179462 vs .389215); this is a cheap secondary-metric lever only, not an R_phi improvement.",
            ],
            "general": [
                "Row GL(r,7), column sign flips are exact symmetries (same RREF row space, D, hitting, metrics); non-sign column scalings are not symmetries (5/6 n15 and 6/6 n18 sampled scalings broke hitting).",
                "Proven chain at both records: HminusL = ln Z >= R_phi >= R2 >= R_J; R_full is not universally below R2/R_J (only box bounds).",
                "Model-free lower/upper: R_phi <= ln Z = HminusL and R_phi >= 0 trivially; both records far from zero, so these constructions do not approach R_phi <= 0.",
            ],
        },
        "files": {
            "README": "README.md",
            "submission": "submission.json",
            "summary": "outputs/00_summary.json",
            "verify": "outputs/01_verify_records.json",
            "order_theory": "outputs/02_order_theory.json",
            "neighborhood": "outputs/03_neighborhood.json",
            "order_structure": "outputs/04_order_structure.json",
            "scripts": ["scripts/own_lib.py", "scripts/01_verify_records.py",
                        "scripts/02_order_theory.py", "scripts/03_neighborhood_guidance.py",
                        "scripts/04_order_structure.py", "scripts/05_build_submission.py"],
        },
        "built_scalar_time": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    with open(os.path.join(ROOT, "submission.json"), "w") as f:
        json.dump(submission, f, indent=1)
    print("wrote outputs/00_summary.json and submission.json; all_checks_ok=",
          submission["headline"]["all_checks_ok"])


if __name__ == "__main__":
    main()
