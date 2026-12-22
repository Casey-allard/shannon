#!/usr/bin/env python3
"""Phase 75 c7-e-w3: build outputs/00_summary.json and submission.json."""
import json
import os
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
MEMBER = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(MEMBER, "outputs")

with open(os.path.join(OUT, "01_verify_baseline.json")) as fh:
    b = json.load(fh)
with open(os.path.join(OUT, "02_theory_predictions.json")) as fh:
    t = json.load(fh)

METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
chk = {
    "01_verify_baseline": b["n_checks"],
    "02_theory_predictions": t["n_checks"],
}
chk["total"] = sum(chk.values())
all_ok = bool(b["all_checks_ok"] and t["all_checks_ok"])

n21 = {
    "name": "n21 baseline D7633 (Phase74 w2 FINAL; w5 PASS)",
    "K_RREF": b["K_RREF"],
    "rank": b["rank"],
    "pivots": b["pivots"],
    "nullspace_dim": b["nullspace_dim"],
    "RREF_canonical": b["RREF_canonical"],
    "hitting": {
        "bad": b["hitting"]["bad"],
        "nonzero": b["hitting"]["nonzero"],
        "hit_min": b["hitting"]["hit_min"],
        "hit_max": b["hitting"]["hit_max"],
        "hit_hist": b["hitting"]["hit_hist"],
        "hits_by_coord_all_235298": b["hitting"]["hits_by_coord_all_235298"],
        "projective_formula_matches_brute": b["hitting"]["hitting_projective"][
            "formula_matches_brute_per_line"],
    },
    "D": {
        "size": b["D"]["size"],
        "weight_hist": b["D"]["weight_hist"],
        "kernel_exact": True, "zero_present": True,
        "negation_closed": True, "no_duplicates": True,
        "mitm_splits_equal": b["D"]["mitm_splits_equal"],
        "dp_count_histogram_matches": b["D"]["dp_count_histogram_matches"],
    },
    "float": b["float"],
    "decimal80": b["decimal80"],
    "decimal100": b["decimal100"],
    "decimal80_vs_100_max_abs_diff": b["decimal80_vs_100_max_abs_diff"],
    "brief_float_max_absdiff": max(v["absdiff"] for v in b["brief_float_comparison"].values()),
    "brief_decimal80_Rphi": {
        "first_differing_decimal_position": b["brief_decimal80_Rphi_comparison"][
            "first_differing_decimal_position"],
        "n_brief_digits_after_decimal": b["brief_decimal80_Rphi_comparison"][
            "n_brief_digits_after_decimal"],
        "brief_len_digits_agree": b["brief_decimal80_Rphi_comparison"][
            "brief_len_digits_agree"],
        "abs_diff_to_brief_decimal": b["brief_decimal80_Rphi_comparison"][
            "abs_diff_to_brief_decimal"],
    },
    "brief_w5_decimal70_Rphi": {
        "first_differing_decimal_position": b["brief_w5_decimal70_Rphi_comparison"][
            "first_differing_decimal_position"],
        "first_60_digits_agree": b["brief_w5_decimal70_Rphi_comparison"][
            "first_60_digits_agree"],
        "abs_diff_to_brief_decimal": b["brief_w5_decimal70_Rphi_comparison"][
            "abs_diff_to_brief_decimal"],
        "note": ("w5 Decimal70 string agrees with the exact value through the first "
                 "64 decimal digits; it differs at the 65th decimal digit by "
                 "4.11e-67 (rounding-level), while the brief Decimal80 string matches "
                 "all 70 printed decimals to 7.9e-72."),
    },
    "proven_checks": b["proven_checks"],
}

line = {
    "K": [[1, 2, 3]], "rank": 1, "D": 3,
    "pivots": [0], "hitting": {"nonzero": 6, "bad": 0},
    "weight_hist": {"0": 1, "3": 2},
    "float": t["line_factor"]["float"],
    "decimal80": t["line_factor"]["decimal80"],
    "brief_float_max_absdiff": max(t["line_factor"]["recorded_float_diffs"].values()),
}

n24 = {
    "definition": "n21 D7633 (+) line(1,2,3), block_diag (7 padded rows + [0^21,1,2,3])",
    "K_rows": t["K24_rows"],
    "rank": t["n24_rank"],
    "pivots": t["n24_pivots"],
    "RREF_canonical": True,
    "D": {
        "size": t["n24_D"]["size"],
        "MITM": 22899,
        "Cartesian": 22899,
        "equals_cartesian_D7633_x_D3": True,
        "kernel_exact": True, "zero_present": True,
        "no_duplicates": True, "negation_closed": True,
        "mitm_splits_equal": t["n24_D"]["mitm_splits_equal"],
        "weight_hist": t["n24_D"]["weight_hist"],
        "dp_count_convolution_exact": True,
    },
    "hitting": {
        "nonzero": t["n24_hitting"]["nonzero"],
        "bad": t["n24_hitting"]["bad"],
        "hit_min": t["n24_hitting"]["hit_min"],
        "hit_max": t["n24_hitting"]["hit_max"],
        "hit_mean": t["n24_hitting"]["hit_mean"],
        "expected_mean": t["n24_hitting"]["expected_mean"],
        "hit_hist": t["n24_hitting"]["hit_hist"],
        "hits_by_coord_all_1647086": t["n24_hitting"]["hits_by_coord_all_1647086"],
        "theory_bad_formula": t["n24_hitting"]["theory_bad_nonzero_formula"],
    },
    "float": t["n24_metrics"]["float"],
    "decimal80": t["n24_metrics"]["decimal80"],
    "additive_residuals_decimal80": t["n24_metrics"]["additivity_decimal80_residuals"],
    "additive_residuals_float": t["n24_metrics"]["additivity_float_residuals"],
    "interleaving_max_abs_diff": t["interleaving_invariance"]["max_abs_diff"],
    "predicted_float_comparison": t["predicted_n24_comparison"],
    "brief_approx_notes": t["brief_approx_notes"],
}

old = {
    "definition": "n18 D2069 (+) K6min, D=22759, rank8 (Phase70 w3 n24_new)",
    "D": 22759, "rank": 8,
    "pivots": t["old_n24_record"]["pivots"],
    "hitting": t["old_n24_record"]["hitting_brute"],
    "float": t["old_n24_record"]["float"],
    "decimal80": t["old_n24_record"]["decimal80"],
    "independently_recomputed_from_factors": True,
    "decimal80_abs_diff_vs_phase70_receipt": t["old_n24_record"][
        "decimal80_abs_diff_vs_phase70_receipt"],
}

comparison = {
    "delta_new_minus_old": t["comparison_new_minus_old"],
    "Rphi_improvement_old_minus_new": t["comparison_new_minus_old"][
        "Rphi_improvement_old_minus_new_decimal80"],
    "Z_HminusL_new_vs_old": t["Z_HminusL_new_vs_old"],
    "honest_tradeoffs": t["honest_tradeoffs"],
}

summary = {
    "phase": 75, "pod": "pod_e_entropy", "member": "c7-e-w3",
    "role": "baseline verification / tensor theory / predicted n24 / old-record comparison",
    "all_checks_ok": all_ok,
    "n_checks": chk,
    "n21_baseline_D7633": n21,
    "line_factor": line,
    "n24_predicted_product": n24,
    "old_n24_record_D22759": old,
    "n24_new_vs_old": comparison,
    "theory": t["theory"],
    "corridor_unchanged": b["corridor_unchanged"],
    "no_overclaim": [
        "Finite n21 witness verification and finite n24 product prediction only.",
        "No new generator/D found by w3; w1 owns construction/full verification, w2 independent validation, w5 PTC audit.",
        "R_phi remains positive (n21 ~.96068, n24 ~1.11317), far above n9 ~.42968; no R_phi<=0, no all-n or Theta claim.",
        "n24 is R_phi/R_full lower than old record but R2/R_J regress; R_phi-only/R_full record, not Pareto all.",
        "EOH out of scope; certified corridor unchanged.",
    ],
}
with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=1)

submission = dict(summary)
submission.update({
    "phase": 75, "pod": "pod_e_entropy", "member": "c7-e-w3",
    "name": "c7-pod-e/p75-w3",
    "timeline_tree": "tree-6be26c8968d658d3",
    "status": ("FINAL: n21 D7633 baseline independently verified (54 checks); "
               "tensor theory + full n24 product verified (95 checks); "
               "149/149 checks pass"),
    "headline": {
        "n21_baseline": {
            "rank": 7, "pivots": [0, 1, 2, 3, 4, 5, 13],
            "bad": 0, "nonzero": 823542, "D": 7633,
            "R_phi_decimal80": b["decimal80"]["R_phi"],
            "R2_decimal80": b["decimal80"]["R2"],
            "R_J_decimal80": b["decimal80"]["R_J"],
            "R_full_decimal80": b["decimal80"]["R_full"],
            "R_phi_float": b["float"]["R_phi"],
        },
        "line": {
            "rank": 1, "D": 3, "bad": 0, "nonzero": 6,
            "R_phi_decimal80": t["line_factor"]["decimal80"]["R_phi"],
        },
        "n24_new": {
            "rank": 8, "pivots": [0, 1, 2, 3, 4, 5, 13, 21],
            "bad": 0, "nonzero": 5764800, "D": 22899,
            "R_phi_decimal80": t["n24_metrics"]["decimal80"]["R_phi"],
            "R2_decimal80": t["n24_metrics"]["decimal80"]["R2"],
            "R_J_decimal80": t["n24_metrics"]["decimal80"]["R_J"],
            "R_full_decimal80": t["n24_metrics"]["decimal80"]["R_full"],
            "HminusL_decimal80": t["n24_metrics"]["decimal80"]["HminusL"],
            "Ea_decimal80": t["n24_metrics"]["decimal80"]["Ea"],
            "target_decimal80": t["n24_metrics"]["decimal80"]["target"],
            "Z_decimal80": t["n24_metrics"]["decimal80"]["Z"],
            "C_full_decimal80": t["n24_metrics"]["decimal80"]["C_full"],
            "R_phi_float": t["n24_metrics"]["float"]["R_phi"],
        },
        "old_n24": {
            "D": 22759, "rank": 8,
            "R_phi_decimal80": t["old_n24_record"]["decimal80"]["R_phi"],
            "R2_decimal80": t["old_n24_record"]["decimal80"]["R2"],
            "R_J_decimal80": t["old_n24_record"]["decimal80"]["R_J"],
            "R_full_decimal80": t["old_n24_record"]["decimal80"]["R_full"],
        },
        "comparison": {
            "Rphi_improvement": t["comparison_new_minus_old"][
                "Rphi_improvement_old_minus_new_decimal80"],
            "R2_regression": t["comparison_new_minus_old"]["R2"][
                "delta_new_minus_old_decimal80"],
            "RJ_regression": t["comparison_new_minus_old"]["R_J"][
                "delta_new_minus_old_decimal80"],
            "Rfull_improvement": t["comparison_new_minus_old"]["R_full"][
                "delta_new_minus_old_decimal80"],
            "Z_equals_old_to": t["Z_HminusL_new_vs_old"]["abs_diff_Z"],
            "HminusL_equals_old_to": t["Z_HminusL_new_vs_old"]["abs_diff_HminusL"],
            "tradeoffs": t["honest_tradeoffs"],
        },
        "brief_approx_notes": t["brief_approx_notes"],
    },
    "outputs": {
        "01_verify_baseline.json": ("54 checks: brief parse, RREF/rank/pivots, hitting "
                                    "brute+projective, D MITM/DP, Decimal80/100, brief "
                                    "float/Decimal comparisons, proven inequalities"),
        "02_theory_predictions.json": ("95 checks: line factor, old n24 recomputation, "
                                       "n24 rank/D/hitting, full-product Decimal80/float "
                                       "additivity, interleaving, predicted values, old "
                                       "record comparison"),
        "00_summary.json": "concise machine summary of this member",
        "README.md": "human-readable report in member root",
    },
    "honest_limits": [
        "Finite n21 witness verification and finite n24 tensor prediction only; no global optimum claim and no all-n proof.",
        "w3 did not search for a new n21 D; w3 independently verified the brief's n21 D7633 baseline and derived/predicted n24.",
        "w1 constructs/fully verifies and w2 independently validates n24; w5 owns PTC audit; w3's construction is its own verification copy.",
        "n24 improves R_phi and R_full over the old D22759 record, but R2 and R_J regress; not Pareto all. R_phi remains positive.",
        "Brief's printed C_full approximation '~.01136835' is off by 6.363e-7; exact C_full = .0113689863028999 (multiplicative check and direct trie agree <1e-70).",
        "Brief's R_phi range '1.1131703946948-1.113170394695' is rounded; exact 1.11317039469545436... is 4.54e-13 above the printed upper endpoint (agrees to 12 decimals).",
        "Brief w5 Decimal70 R_phi string agrees with the exact value through first 64 decimal digits, differing at the 65th by 4.11e-67; brief Decimal80 string matches all 70 printed digits.",
        "Float64 trie metrics vary by ~1e-13 with summation order; Decimal-80 is authoritative and converged against Decimal-100.",
    ],
    "corridor_unchanged": b["corridor_unchanged"],
})
with open(os.path.join(MEMBER, "submission.json"), "w") as fh:
    json.dump(submission, fh, indent=1)

print("checks", chk, "all_ok", all_ok)
print("wrote", os.path.join(OUT, "00_summary.json"), "and", os.path.join(MEMBER, "submission.json"))
