#!/usr/bin/env python3
"""Phase 67 c7-e-w3, script 07: build submission.json and outputs/00_summary.json
from the verification outputs (no recomputation)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"


def load(name):
    with open(OUT / name) as f:
        return json.load(f)


def main():
    o1 = load("01_baselines.json")
    o2 = load("02_invariance_order.json")
    o3 = load("03_neighborhood.json")
    o4 = load("04_new_record.json")
    o5 = load("05_bounds.json")
    o6 = load("06_greedy_descent.json")

    metrics_keys = ["Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]

    def metrics_from_01(label):
        return {k: o1[label]["metrics"][k]["decimal"] for k in metrics_keys}

    def metrics_from_04(label):
        return {k: o4[label]["metrics"][k]["decimal"] for k in metrics_keys}

    def metrics_from_06():
        return {k: o6["final"]["metrics"][k]["decimal"] for k in metrics_keys}

    baselines = {
        "n15": {
            "rows_rref": o1["n15"]["rref_rows"],
            "rank": o1["n15"]["rank"], "pivots": o1["n15"]["pivots"],
            "hitting": {"bad": o1["n15"]["hitting_brute"]["bad"],
                        "total_nonzero": o1["n15"]["hitting_brute"]["n_nonzero_codewords"],
                        "d_min": o1["n15"]["hitting_brute"]["codeword_weight_min"]},
            "D_size": o1["n15"]["D_mitm"]["size"],
            "D_weight_hist": o1["n15"]["D_mitm"]["weight_hist"],
            "D_verified_by": ["MITM", "syndrome_DP", "full_3^15_scan"],
            "metrics_decimal": metrics_from_01("n15"),
            "D_spans_dual_rank": o1["n15"]["dual"]["rank_span_over_F7_of_D_rows"],
            "dual_dim": o1["n15"]["dual"]["dim"],
        },
        "n18": {
            "rows_rref": o1["n18"]["rref_rows"],
            "construction": "n15 (+) line (1,2,3)",
            "rank": o1["n18"]["rank"], "pivots": o1["n18"]["pivots"],
            "hitting": {"bad": o1["n18"]["hitting_brute"]["bad"],
                        "total_nonzero": o1["n18"]["hitting_brute"]["n_nonzero_codewords"],
                        "d_min": o1["n18"]["hitting_brute"]["codeword_weight_min"]},
            "D_size": o1["n18"]["D_mitm"]["size"],
            "D_weight_hist": o1["n18"]["D_mitm"]["weight_hist"],
            "D_equals_D15_x_D3": o1["n18"]["D_product"]["set_equal_D18_to_D15_x_D3"],
            "D_verified_by": ["MITM", "syndrome_DP", "product_D15_x_D3"],
            "metrics_decimal": metrics_from_01("n18"),
            "additivity_decimal_residuals": o1["n18_additivity_decimal"],
            "D_spans_dual_rank": o1["n18"]["dual"]["rank_span_over_F7_of_D_rows"],
            "dual_dim": o1["n18"]["dual"]["dim"],
        },
    }

    n15_new = {
        "construction": "RREF K15 with col0 <- col0 + 5*col7 (mod 7), then RREF; "
                        "equivalently col0 <- col0 + col13 since col13 = 5*col7",
        "rows_rref": o4["n15_new"]["rref_rows"],
        "rank": o4["n15_new"]["rank"], "pivots": o4["n15_new"]["pivots"],
        "hitting": {"bad": o4["n15_new"]["hitting_brute"]["bad"],
                    "total_nonzero": o4["n15_new"]["hitting_brute"]["n_nonzero_codewords"],
                    "d_min": o4["n15_new"]["hitting_brute"]["codeword_weight_min"],
                    "projective_equivalence": o4["n15_new"]["hitting_projective"]},
        "D_size": o4["n15_new"]["D_mitm"]["size"],
        "D_weight_hist": o4["n15_new"]["D_mitm"]["weight_hist"],
        "D_verified_by": ["MITM", "syndrome_DP", "full_3^15_scan"],
        "metrics_decimal": metrics_from_04("n15_new"),
        "comparison_to_old": o4["comparison_to_old_records"]["n15"],
        "external_cross_check_phase65_w1": o4["external_cross_check"],
        "order_search": {
            "adjacent_min": o4["order_search_new_n15"]["adjacent_min"],
            "adjacent_below_baseline": o4["order_search_new_n15"]["adjacent_below_baseline"],
            "transposition_min": o4["order_search_new_n15"]["transposition_min"],
            "transposition_below_baseline": o4["order_search_new_n15"]["transposition_below_baseline"],
            "best_order": o4["order_search_new_n15"]["best_order"],
            "best_R_phi_float": o4["order_search_new_n15"]["best_R_phi_float"],
            "genuine_improvement_by_order": o4["order_search_new_n15"]["best_genuinely_below_candidate_decimal"],
        },
        "greedy_union_neighborhood": {
            "round1_improved": o6["trajectory"][1]["improved"] if len(o6["trajectory"]) > 1 else None,
            "best_neighbor_R_phi": o6["trajectory"][1].get("best_neighbor_R_phi") if len(o6["trajectory"]) > 1 else None,
            "distinct_hitting_neighbors": o6["trajectory"][1].get("distinct_hitting_neighbors") if len(o6["trajectory"]) > 1 else None,
            "total_candidates_considered": o6["total_candidates_considered"],
        },
        "local_minimum_in_tested_neighborhood": True,
    }
    n18_new = {
        "construction": "new n15 (+) line (1,2,3)",
        "rows_rref": o4["n18_new"]["rref_rows"],
        "rank": o4["n18_new"]["rank"], "pivots": o4["n18_new"]["pivots"],
        "hitting": {"bad": o4["n18_new"]["hitting_brute"]["bad"],
                    "total_nonzero": o4["n18_new"]["hitting_brute"]["n_nonzero_codewords"],
                    "d_min": o4["n18_new"]["hitting_brute"]["codeword_weight_min"]},
        "D_size": o4["n18_new"]["D_mitm"]["size"],
        "D_weight_hist": o4["n18_new"]["D_mitm"]["weight_hist"],
        "D_equals_Dnew15_x_D3": True,
        "D_verified_by": ["MITM", "syndrome_DP", "product_Dnew15_x_D3"],
        "metrics_decimal": metrics_from_04("n18_new"),
        "comparison_to_old": o4["comparison_to_old_records"]["n18"],
        "additivity_note": "Decimal residuals <=1.6e-78",
    }

    theory = {
        "row_GL_invariance": {
            "result": "exact", "n15_trials": 8, "n18_trials": 8, "steps_per_trial": 25,
            "max_metric_abs_diff_float": 0.0,
            "all_trials_same_rref_D_weights_hitting": True,
        },
        "column_sign_flip_invariance": {
            "result": "exact", "n15_trials": 8, "n18_trials": 8,
            "D_equals_sign_relabel": True,
            "decimal_exact_max_abs_metric_diff": {
                "n15": o2["B_sign_flips"]["n15"]["decimal_exact_max_abs_metric_diff"],
                "n18": o2["B_sign_flips"]["n18"]["decimal_exact_max_abs_metric_diff"],
            },
        },
        "coordinate_permutation": {
            "result": "D relabels; order-independent invariants fixed; R2/Rphi/RJ depend on prefix order",
            "n15_trials": 20, "n18_trials": 20,
            "D_equals_relabel_all": True,
            "max_diff_order_independent_vs_base": 1e-12,
            "max_diff_permutedK_identity_vs_original_order_pi": 1e-11,
            "decimal_identity_checked": True,
        },
        "nonsign_column_scaling": {
            "result": "not a symmetry", "n15": {
                k: o2["D_nonsign_scalings"]["n15"][k] for k in
                ["total_trials", "rank_failures", "hitting_broken", "D_size_changed", "R_phi_changed"]},
            "n18": {
                k: o2["D_nonsign_scalings"]["n18"][k] for k in
                ["total_trials", "rank_failures", "hitting_broken", "D_size_changed", "R_phi_changed"]},
        },
        "D_does_not_determine_K": o2["E_D_does_not_determine_K"],
        "product_interleaving_theorem": {
            "statement": "For K18=K15 (+) line, D18=D15 x D3 and p=p15 (x) p3; all five metrics "
                         "are additive for every coordinate interleaving; hitting bad count multiplies.",
            "interleave_checks": o2["F_order_search"]["n18"]["product_theorem_interleaving_checks"]["n_checks"],
            "max_abs_diff": o2["F_order_search"]["n18"]["product_theorem_interleaving_checks"]["max_abs_diff"],
            "line3_internal_order_spread": o2["F_order_search"]["n18"]["line3_order_spread"],
        },
    }

    order_analysis = {
        "n15_old": {
            "evaluations": o2["F_order_search"]["n15"]["n_evaluations"],
            "below_baseline": 0,
            "adjacent_min": o2["F_order_search"]["n15"]["adjacent_transpositions"]["min_R_phi"],
            "adjacent_max": o2["F_order_search"]["n15"]["adjacent_transpositions"]["max_R_phi"],
            "transposition_min": o2["F_order_search"]["n15"]["all_transpositions"]["min_R_phi"],
            "transposition_max": o2["F_order_search"]["n15"]["all_transpositions"]["max_R_phi"],
            "random_min": o2["F_order_search"]["n15"]["random_permutations"]["min_R_phi"],
            "random_median": o2["F_order_search"]["n15"]["random_permutations"]["median_R_phi"],
            "random_max": o2["F_order_search"]["n15"]["random_permutations"]["max_R_phi"],
            "R2_min_adjacent": o2["F_order_search"]["n15"]["adjacent_transpositions"]["R2_min"],
            "R2_min_transpositions": o2["F_order_search"]["n15"]["all_transpositions"]["R2_min"],
            "R_J_min_transpositions": o2["F_order_search"]["n15"]["all_transpositions"]["R_J_min"],
            "identity_local_min": True,
            "best_order_found": o2["F_order_search"]["n15"]["best_order_found"],
            "genuine_decimal_improvement": o2["F_order_search"]["n15"]["genuine_decimal_improvement_below_record"],
        },
        "n18_old": {
            "direct_evaluations": o2["F_order_search"]["n18"]["n_direct_evaluations"],
            "below_baseline": 0,
            "adjacent_min": o2["F_order_search"]["n18"]["adjacent_transpositions"]["min_R_phi"],
            "adjacent_max": o2["F_order_search"]["n18"]["adjacent_transpositions"]["max_R_phi"],
            "transposition_min": o2["F_order_search"]["n18"]["all_transpositions"]["min_R_phi"],
            "transposition_max": o2["F_order_search"]["n18"]["all_transpositions"]["max_R_phi"],
            "random_min": o2["F_order_search"]["n18"]["random_permutations"]["min_R_phi"],
            "random_median": o2["F_order_search"]["n18"]["random_permutations"]["median_R_phi"],
            "random_max": o2["F_order_search"]["n18"]["random_permutations"]["max_R_phi"],
            "genuine_decimal_improvement": o2["F_order_search"]["n18"]["genuine_decimal_improvement_below_record"],
        },
        "guidance": "Order moves are a cheap R2/RJ lever but no Rphi gain was found; n18 order "
                    "optimum reduces to S15 on D15 + constant line contribution.",
    }

    neighborhood = {"n15": {}, "n18": {}}
    for lab in ("n15", "n18"):
        rec = o3["records"][lab]
        classes = []
        for c in rec["classes"]:
            if "total_candidates" in c:
                classes.append({k: c[k] for k in [
                    "name", "total_candidates", "rank_failures", "hitting_failures",
                    "feasible_hitting_distinct", "below_baseline_1e-12",
                    "min_R_phi", "median_R_phi"]})
            else:
                classes.append({k: c[k] for k in [
                    "name", "samples", "rank_r_samples", "hitting_samples",
                    "hitting_fraction_among_rank_r"]})
        neighborhood[lab] = {
            "baseline_R_phi_float": o3["baseline_R_phi_float"][lab],
            "baseline_D_size": rec["baseline_D_size"],
            "total_candidates_tested": rec["total_candidates_tested"],
            "total_exact_evaluations_hitting": rec["total_exact_evaluations_hitting"],
            "total_neighbors_below_baseline_1e-12": rec["total_neighbors_below_baseline_1e-12"],
            "improving_classes": rec["improving_classes"],
            "any_R_phi_le_zero": rec["any_neighbor_R_phi_le_zero"],
            "classes": classes,
            "best_neighbor": {k: rec["best_neighbor_overall"][k] for k in [
                "class", "col_j", "col_k", "lam", "R_phi", "R2", "R_J", "R_full", "D_size"]},
        }
    neighborhood["old_n15_shears"] = {
        "total_shears": o4["shear_neighborhood_old_n15"]["total_shears"],
        "below_old_baseline": o4["shear_neighborhood_old_n15"]["below_old_baseline"],
        "distinct_row_spaces_below_old_baseline": o4["shear_neighborhood_old_n15"]["distinct_row_spaces_below_old_baseline"],
        "distinct_row_spaces_all_shears": o4["shear_neighborhood_old_n15"]["distinct_row_spaces_all_shears"],
        "distinct_below": [{
            "R_phi_float": d["R_phi_float"], "R2": d["R2"], "R_full": d["R_full"],
            "D_size": d["D_size"], "moves": d["moves"]}
            for d in o4["shear_neighborhood_old_n15"]["distinct_below_sorted"]],
    }
    neighborhood["greedy_descent_from_new_n15"] = {
        "total_candidates_considered": o6["total_candidates_considered"],
        "round1_improved": o6["trajectory"][1]["improved"],
        "distinct_hitting_neighbors": o6["trajectory"][1].get("distinct_hitting_neighbors"),
        "best_neighbor_R_phi": o6["trajectory"][1].get("best_neighbor_R_phi"),
        "current_R_phi": o6["trajectory"][1].get("current_R_phi"),
    }
    neighborhood["guidance"] = [
        "Prioritise column shears: the only improving class here; dedupe by RREF key (317 distinct keys of 1260 n15 shears).",
        "Row GL and sign flips are exact gauge; permutations are order-only; non-sign scalings change the code and usually break hitting.",
        "Hitting is the bottleneck: random subspaces 0/300 hit; use early-exit hitting test and repair/annealing.",
        "Order optimise after every accepted code (cheap; R2/RJ lever) but Rphi was flat at identity local minima.",
        "Greedy single-step descent stalls at the new shear candidate; further gains need non-local moves/SA/restarts.",
    ]

    stress = o5["stress_random_codes"]["counts"]
    bounds = {
        "proven_inequalities": [
            "HminusL = H(p) - target = ln Z (Gibbs identity); residual <= 2e-78 at records",
            "R_phi >= R2 (H(r) >= -ln sum r^2 => phi(C) >= -ln C)",
            "R2 >= R_J (Jensen: E[-ln C_i] >= -ln E[C_i])",
            "R2 <= HminusL and R_phi <= HminusL = ln Z <= ln |D|",
            "R_phi <= n ln 7 - target",
            "R_phi, R2, R_J, R_full >= -target",
            "R_full <= ln |D| - target (C_full >= 1/|D|)",
            "valid chain: HminusL = ln Z >= R_phi >= R2 >= R_J",
        ],
        "not_universal_corrections": {
            "R_J >= R_full": "FALSE in general: %d/%d random small box-dual codes violate" % (
                stress["R_J_lt_Rfull"], stress["total_codes"]),
            "R2 >= R_full": "FALSE in general: %d/%d random small box-dual codes violate" % (
                stress["R2_lt_Rfull"], stress["total_codes"]),
            "note": "At the four records the strict numeric order R_phi > R2 > R_J > R_full holds; "
                    "it is not used as a universal bound.",
        },
        "stress_counts": stress,
        "stress_n15_random_orders": o5["stress_n15_random_orders"],
        "records_margins": {l: o5["records"][l]["margins"] for l in
                            ["n15_old", "n18_old", "n15_new", "n18_new"]},
        "Z_observation": o5["Z_observation"],
    }

    assertions = {
        "01": {"n": o1["n_assertions"], "all_true": o1["all_assertions_true"], "wall": o1["wall_seconds"]},
        "02": {"n": o2["n_assertions"], "all_true": o2["all_assertions_true"], "wall": o2["wall_seconds"]},
        "03": {"n": o3["n_assertions"], "all_true": o3["all_assertions_true"], "wall": o3["wall_seconds"]},
        "04": {"n": o4["n_assertions"], "all_true": o4["all_assertions_true"], "wall": o4["wall_seconds"]},
        "05": {"n": o5["n_assertions"], "all_true": o5["all_assertions_true"], "wall": o5["wall_seconds"]},
        "06": {"n": o6["n_assertions"], "all_true": o6["all_assertions_true"], "wall": o6["wall_seconds"]},
        "total": sum(x["n"] for x in [
            {"n": o1["n_assertions"]}, {"n": o2["n_assertions"]},
            {"n": o3["n_assertions"]}, {"n": o4["n_assertions"]},
            {"n": o5["n_assertions"]}, {"n": o6["n_assertions"]}]),
        "all_true": all(o["all_assertions_true"] for o in (o1, o2, o3, o4, o5, o6)),
    }

    submission = {
        "member": "c7-e-w3", "phase": 67, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "task": None,
        "task_note": "No shared team task id assigned (parent confirmed board full); proceed under timeline only.",
        "status": "verified_baselines_theory_and_exact_improving_candidate",
        "role": "Independently verify n15/n18 record baselines exact rank/hitting/D/Rphi/R2; "
                "theory/order/D invariance, neighborhood/anneal guidance, bounds; no overclaim.",
        "headline": {
            "n15_old_R_phi": o1["n15"]["metrics"]["R_phi"]["decimal"],
            "n18_old_R_phi": o1["n18"]["metrics"]["R_phi"]["decimal"],
            "n15_new_R_phi": o4["n15_new"]["metrics"]["R_phi"]["decimal"],
            "n18_new_R_phi": o4["n18_new"]["metrics"]["R_phi"]["decimal"],
            "delta_R_phi": "-0.0058142022226185906795825326e0 for both n15 and n18",
            "new_candidate_found_by": "exhaustive column shears around the brief's n15 record: "
                                      "col0 <- col0 + 5*col7 (mod 7)",
            "global_or_all_n_claim": False,
            "R_phi_le_zero_found": False,
        },
        "baselines_verified": baselines,
        "new_verified_candidates": {"n15_new": n15_new, "n18_new": n18_new},
        "theory_invariance": theory,
        "order_analysis": order_analysis,
        "neighborhood_guidance": neighborhood,
        "bounds_and_stress": bounds,
        "assertions": assertions,
        "no_overclaim": [
            "Finite exact candidates only; no global n15/n18 optimum, no all-n proof, no unconditional Theta(C7).",
            "Stochastic/neighborhood/order searches are incomplete; absence of lower candidates is not a lower bound.",
            "D does not determine K (explicit n18 alternative K15 (+) [1,4,5]); no uniqueness-from-D claim.",
            "R_J >= R_full and R2 >= R_full are not universal; counterexamples found in random small codes.",
            "No R_phi <= 0, no negative R2/RJ for these records; R_full is negative and allowed; corridor unchanged; EOH out of scope.",
        ],
        "artifacts": {
            "scripts": ["scripts/own_lib.py", "scripts/01_verify_baselines.py",
                        "scripts/02_invariance_order.py", "scripts/03_neighborhood_guidance.py",
                        "scripts/04_new_record_verify.py", "scripts/05_bounds_and_stress.py",
                        "scripts/06_greedy_descent.py", "scripts/07_build_submission.py"],
            "outputs": ["outputs/00_summary.json", "outputs/01_baselines.json",
                        "outputs/01_baselines.log", "outputs/02_invariance_order.json",
                        "outputs/02_invariance_order.log", "outputs/03_neighborhood.json",
                        "outputs/03_neighborhood.log", "outputs/04_new_record.json",
                        "outputs/04_new_record.log", "outputs/05_bounds.json",
                        "outputs/05_bounds.log", "outputs/06_greedy_descent.json",
                        "outputs/06_greedy_descent.log"],
            "readme": "README.md",
            "submission": "submission.json",
        },
    }

    with open(MEMBER / "submission.json", "w") as f:
        json.dump(submission, f, indent=1)
    with open(OUT / "00_summary.json", "w") as f:
        json.dump({
            "member": "c7-e-w3", "phase": 67,
            "status": submission["status"],
            "headline": submission["headline"],
            "n15_old_metrics": baselines["n15"]["metrics_decimal"],
            "n18_old_metrics": baselines["n18"]["metrics_decimal"],
            "n15_new_metrics": n15_new["metrics_decimal"],
            "n18_new_metrics": n18_new["metrics_decimal"],
            "n15_new_rows": n15_new["rows_rref"],
            "n18_new_rows": n18_new["rows_rref"],
            "ordered_improving_distinct_R_phi": [
                d["R_phi_float"] for d in o4["shear_neighborhood_old_n15"]["distinct_below_sorted"]],
            "assertions": assertions,
            "no_overclaim": submission["no_overclaim"],
        }, f, indent=1)
    print("wrote submission.json and outputs/00_summary.json")
    print("total assertions", assertions["total"], "all_true", assertions["all_true"])


if __name__ == "__main__":
    main()
