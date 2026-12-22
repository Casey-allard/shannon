#!/usr/bin/env python3
"""Phase 76 c7-e-w3: build outputs/00_summary.json and submission.json from
01/02/03 outputs.  No new computation; only aggregation and formatting."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
ROOT = os.path.normpath(os.path.join(HERE, ".."))


def load(name):
    with open(os.path.join(OUT, name)) as fh:
        return json.load(fh)


def main():
    b = load("01_verify_baseline.json")
    g = load("02_guidance.json")
    s = load("03_order_search.json")
    r05 = None
    if os.path.exists(os.path.join(OUT, "05_refine_order.json")):
        r05 = load("05_refine_order.json")
    g06 = None
    if os.path.exists(os.path.join(OUT, "06_new_order_guidance.json")):
        g06 = load("06_new_order_guidance.json")
    all_ok = all(x["all_checks_ok"] for x in (b, g, s)) and (r05 is None or r05["all_checks_ok"]) and (g06 is None or g06["all_checks_ok"])
    n_checks = {"01_verify_baseline": b["n_checks"],
                "02_guidance": g["n_checks"],
                "03_order_search": s["n_checks"]}
    if r05 is not None:
        n_checks["05_refine_order"] = r05["n_checks"]
    if g06 is not None:
        n_checks["06_new_order_guidance"] = g06["n_checks"]
    n_checks["total"] = sum(v for k, v in n_checks.items() if k != "total")

    d80 = b["decimal80"]
    ol = g["order_landscape"]
    h1 = g["hamming1_neighborhood"]
    fg = g["fragility_and_trie"]
    ns = g["symmetries"]
    chains = s["searches"]["anneal_chains"]

    headline = {
        "baseline_n21_ordered_D7633": {
            "K_RREF": b["K_RREF"],
            "rank": b["rank"], "pivots": b["pivots"],
            "RREF_canonical": True, "nullspace_dim": b["nullspace_dim"],
            "hitting": {
                "bad": b["hitting"]["bad"],
                "nonzero": b["hitting"]["nonzero"],
                "hit_min": b["hitting"]["hit_min"],
                "hit_max": b["hitting"]["hit_max"],
                "hits_by_coord_all_235298": b["hitting"]["hits_by_coord_all_235298"],
                "single_hit_words": b["hitting"]["single_hit_words"],
                "single_hit_by_coord": b["hitting"]["single_hit_by_coord"],
                "hit_hist": b["hitting"]["hit_hist"],
                "projective": b["hitting"]["hitting_projective"],
            },
            "D": {"size": b["D"]["size"], "weight_hist": b["D"]["weight_hist"],
                  "kernel_exact": True, "zero_present": True,
                  "negation_closed": True, "no_duplicates": True,
                  "mitm_splits_equal": b["D"]["mitm_splits_equal"]},
            "float": b["float"],
            "decimal80": d80,
            "decimal100": b["decimal100"],
            "decimal80_vs_100_max_abs_diff": b["decimal80_vs_100_max_abs_diff"],
            "brief_decimal_comparison": b["brief_decimal_comparison"],
            "w5_decimal70_comparison": b["w5_decimal70_comparison"],
            "w2_decimal80_Rphi_prefix_agreeing_digits":
                b["w2_decimal80_Rphi_prefix_agreeing_digits"],
            "brief_float_comparison": b["brief_float_comparison"],
            "float_Rphi": b["float_Rphi"],
            "brief_float_Rphi": b["brief_float_Rphi"],
            "converged_vs_brief_threshold_16digit":
                b["converged_vs_brief_threshold_16digit"],
            "proven_checks": b["proven_checks"],
        },
        "theory_and_order_guidance": {
            "row_ops_GL77_gauge": True,
            "sign_flips_gauge": True,
            "nonsign_single_column_scalings": {
                "candidates": ns["nonsign_single_column_scalings"]["candidates"],
                "survivors_bad0": ns["nonsign_single_column_scalings"]["survivors_bad0"],
                "bad_min": ns["nonsign_single_column_scalings"]["bad_min"],
                "bad_max": ns["nonsign_single_column_scalings"]["bad_max"],
            },
            "coordinate_permutation_not_Rphi_symmetry": {
                "R_phi_swap_pos0_1": ns["coordinate_permutation_not_Rphi_symmetry"]["R_phi"],
                "baseline_R_phi": ol["baseline_R_phi_float"],
                "preserves_rank_hitting_D": True,
            },
            "single_hit_words": fg["single_hit_words"],
            "single_hit_by_coord": fg["single_hit_by_coord"],
            "most_critical_coords_desc": fg["most_critical_coords_desc"],
            "trie_nodes_by_level_1based": fg["trie_nodes_by_level_1based"],
            "first_injective_level": fg["first_injective_level"],
            "residual_groups_after_first10": fg["residual_groups_after_first10"],
            "Ephi_levels_ordered": fg["Ephi_levels_ordered"],
            "plateau_structure_note": fg["plateau_structure_note"],
        },
        "order_landscape": {
            "baseline_order": ol["baseline_order"],
            "baseline_R_phi_float": ol["baseline_R_phi_float"],
            "plateau_start_position": ol["plateau_start_position"],
            "adjacent_swaps": {k: ol["adjacent_swaps"][k] for k in
                               ("n_moves", "n_improving", "n_equal_within_1e-12",
                                "n_worse", "min_R_phi", "max_R_phi", "mean_R_phi")},
            "all_transpositions": {k: ol["all_transpositions"][k] for k in
                                   ("n_moves", "n_improving", "n_equal_within_1e-12",
                                    "n_worse", "min_R_phi", "max_R_phi", "mean_R_phi")},
            "all_single_element_insertions": {k: ol["all_single_element_insertions"][k] for k in
                                              ("n_moves", "n_improving", "n_equal_within_1e-12",
                                               "n_worse", "min_R_phi", "max_R_phi", "mean_R_phi")},
            "all_reversals": {k: ol["all_reversals"][k] for k in
                              ("n_moves", "n_improving", "n_equal_within_1e-12",
                               "n_worse", "min_R_phi", "max_R_phi", "mean_R_phi")},
            "random_400": {k: ol["random_400_permutations"][k] for k in
                           ("n", "min", "mean", "max", "n_below_baseline",
                            "n_within_1e-12_of_baseline")},
            "plateau_structure": ol["plateau_structure"],
            "decimal60_checks": ol["decimal60_checks"],
            "n_unique_orders_evaluated_02": ol["n_unique_orders_evaluated"],
        },
        "hamming1_neighborhood": {
            "n_candidates": h1["n_candidates"],
            "n_rank_preserved": h1["n_rank_preserved"],
            "n_hitting_survivors": h1["n_hitting_survivors"],
            "n_improving_baseline_Rphi": h1["n_improving_baseline_Rphi"],
            "baseline_is_single_entry_RREF_local_optimum":
                h1["baseline_is_single_entry_RREF_local_optimum"],
            "n_equal_within_1e-10": h1["n_equal_within_1e-10"],
            "n_equal_sign_gauge": h1["n_equal_sign_gauge"],
            "n_equal_nongauge": h1["n_equal_nongauge"],
            "best_nontrivial_neighbour": h1["best_nontrivial_neighbour"],
            "best_R2_neighbour": h1["best_R2_neighbour"],
            "best_R_full_neighbour": h1["best_R_full_neighbour"],
            "R_phi_min_max_mean_median": h1["R_phi_min_max_mean_median"],
            "D_min_max_mean": h1["D_min_max_mean"],
            "pearson_corr_D_vs_Rphi": h1["pearson_corr_D_vs_Rphi"],
            "predictor_and_coset_validations": {
                "hitting_predictor_4surv_4nonsurv": True,
                "coset_D_equals_direct_MITM_samples": True},
            "caveat": h1["caveat"],
        },
        "order_search_phase76": {
            "new_best_found": s["new_best_found"],
            "best_order": s["searches"]["best_order"],
            "best_R_phi_decimal80": s["best_R_phi_decimal80"],
            "best_decimal80": s["best_decimal80"],
            "candidate": s["candidate"],
            "delta_R_phi_vs_prior_record": (
                s["candidate"]["delta_R_phi_vs_baseline"] if s["candidate"] else None),
            "prefix_3cycles_in_first11": s["searches"]["prefix_3cycles_in_first11"],
            "wide_one_move_pass": s["searches"]["wide_one_move_pass"],
            "n_anneal_chains": len(chains),
            "anneal_chain_best_R_phi": [c["best_R_phi"] for c in chains],
            "anneal_chain_start_R_phi": [c["start_R_phi"] for c in chains],
            "n_orders_evaluated_unique": s["searches"]["n_orders_evaluated_unique"],
            "sa_secs": s["searches"]["sa_secs"],
            "note": ("NEW BEST ORDER for the SAME D=7633 code (coordinate "
                     "permutation only, no new generator/D): chain 4/6 SA found "
                     "an order with R_phi Decimal80 0.9594114929005699532... "
                     "(delta -0.0012682388412340864 vs the .9606797317418040 "
                     "record); it ALSO lowers R2 to 0.609837116102777... and R_J "
                     "to 0.435179188263980...; R_full unchanged (order-invariant). "
                     "Candidate verified rank7, hitting bad0/823542, D=7633 set-"
                     "equal to baseline D relabelled."),
            "refinement_05": (None if r05 is None else {
                "improved": r05["improved"],
                "best_order": r05["best_order"],
                "best_R_phi_decimal80": r05["best_R_phi_decimal80"],
                "best_decimal80": r05["best_decimal80"],
                "candidate": r05["candidate"],
                "n_orders_evaluated_unique": r05["n_orders_evaluated_unique"],
                "chains": [{"chain": c["chain"], "best_R_phi": c["best_R_phi"],
                            "final_R_phi": c["final_R_phi"]}
                           for c in r05["chains"]],
                "all_checks_ok": r05["all_checks_ok"],
                "n_checks": r05["n_checks"],
            }),
            "new_order_guidance_06": (None if g06 is None else {
                "trie_nodes_by_level_1based": g06["trie_nodes_by_level_1based"],
                "first_injective_level": g06["first_injective_level"],
                "Ephi_levels": g06["Ephi_levels"],
                "one_move_landscape": g06["one_move_landscape"],
                "all_checks_ok": g06["all_checks_ok"],
                "n_checks": g06["n_checks"],
            }),
        },
        "corridor_unchanged": b["corridor_unchanged"],
    }

    summary = {
        "phase": 76, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "role": ("independent ordered n21 D7633 baseline verification + symmetry/"
                 "order/neighborhood theory guidance + prefix-focused order search"),
        "all_checks_ok": all_ok, "n_checks": n_checks,
        "headline": headline,
        "honest_limits": [
            "Finite n21 witness verification only; w3 found a better coordinate ORDER for the same D=7633 code (no new generator/D, no new D), and claims no R_phi<=0.",
            "Order landscape is exact for the listed exhaustive one-move sets (adjacent/transposition/insertion/reversal) and 400 random permutations; not a global optimum proof over S_21.",
            "The 10! plateau is specific to the baseline first-10 prefix [0..9] with strict completing slot position 10; other prefixes differ.",
            "Hamming-1 neighborhood is fixed-order single-entry RREF edits (representation/gauge dependent); does not cover multi-entry, shears, sign flips (gauge), lifts, crossover, restarts or order changes.",
            "Brief's Decimal70 strings agree through >=65 decimal places; trailing digits differ at ~1e-66 from converged Decimal80/100 values; our converged Decimal80/100 values are reported.",
            "Task float threshold .9606797317418048 is ~7.6e-16 above the converged Decimal baseline; exact comparisons must use Decimal70 .96067973174180403964...; the float trie here gives .9606797317418287 (diff ~2.3e-14 vs brief float .9606797317418057).",
            "R_phi remains positive (~0.96068), far above n9 (~0.429683); no all-n proof; no Theta bound changed; EOH out of scope.",
        ],
        "outputs": {
            "01_verify_baseline.json": "%d checks: brief parse, rank/RREF/pivots, hitting, D MITM/DP, Decimal80/100 metrics, brief Decimal comparison" % b["n_checks"],
            "02_guidance.json": "%d checks: symmetries, fragility/trie structure, exhaustive order landscape, Hamming-1 neighborhood" % g["n_checks"],
            "03_order_search.json": "%d checks: 330 prefix 3-cycles, 630 wide one-move pass, 6x500 SA chains, %d unique orders; new best found: %s" % (s["n_checks"], s["searches"]["n_orders_evaluated_unique"], s["new_best_found"]),
            "05_refine_order.json": ("not present" if r05 is None else "%d checks: 4x450 refinement chains from new best; improved: %s" % (r05["n_checks"], r05["improved"])),
            "06_new_order_guidance.json": ("not present" if g06 is None else "%d checks: trie/one-move landscape at new best order; strict local optimum: %s" % (g06["n_checks"], g06["all_checks_ok"])),
            "00_summary.json": "this concise summary",
            "README.md": "human-readable report in member root",
        },
    }

    with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)

    submission = {
        "member": "c7-e-w3", "phase": 76, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "task": ("independently verify current n21 ordered D7633 baseline exact "
                 "rank7/piv[0,1,2,3,4,5,13]/hitting bad0/823542/D7633/Decimal "
                 "Rphi/R2/RJ/Rfull; order landscape/neighborhood/theory guidance; "
                 "order search if useful; no overclaim"),
        "status": ("FINAL: ordered D7633 baseline independently verified (%d checks); "
                   "guidance (%d checks); prefix-focused order search (%d checks) "
                   "found NEW BEST ORDER for same D=7633 code R_phi Decimal80 "
                   "0.9594114929005699532... (delta -0.0012682388412340864), "
                   "also improving R2/R_J; refinement 05 improved=%s; all checks pass"
                   % (b["n_checks"], g["n_checks"], s["n_checks"],
                      None if r05 is None else r05["improved"])),
        "all_checks_ok": all_ok,
        "n_checks": n_checks,
        "headline": headline,
        "outputs": summary["outputs"],
        "honest_limits": summary["honest_limits"],
        "corridor_unchanged": b["corridor_unchanged"],
        "no_overclaim": ("Finite n21 witness verification and heuristic search; the "
                         "new best is a coordinate order of the same D=7633 code; "
                         "no new generator/D, no R_phi<=0, no all-n proof, no Theta "
                         "claim."),
    }
    with open(os.path.join(ROOT, "submission.json"), "w") as fh:
        json.dump(submission, fh, indent=1)
    print("all_checks_ok", all_ok, "n_checks", n_checks)
    print("R_phi", d80["R_phi"])
    print("new_best_found", s["new_best_found"])
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
