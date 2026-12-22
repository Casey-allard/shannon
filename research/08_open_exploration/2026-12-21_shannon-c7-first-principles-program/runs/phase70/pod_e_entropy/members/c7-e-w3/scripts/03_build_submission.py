#!/usr/bin/env python3
"""Build submission.json and outputs/00_summary.json from the two JSON outputs."""
import json
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
ROOT = os.path.normpath(os.path.join(HERE, ".."))

with open(os.path.join(OUT, "01_verify_n18_D2069.json")) as fh:
    A = json.load(fh)
with open(os.path.join(OUT, "02_theory_and_predictions.json")) as fh:
    B = json.load(fh)

M = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def slim_product(r):
    return {
        "n": r["n"], "rank": r["rank"], "pivots": r["pivots"],
        "D": r["D_mitm"], "D_cartesian_size": r["D_cartesian_size"],
        "D_equals_cartesian_product": r["D_equals_cartesian_product"],
        "D_weight_hist_equals_convolution": r["D_weight_hist_equals_convolution"],
        "hitting": {k: r["hitting_brute"][k] for k in
                    ["nonzero_codewords", "bad", "hit_min", "hit_max", "hit_mean"]},
        "hitting_theory_predicted_bad": r["hitting_theory_predicted_bad"],
        "rank_additive": r["rank_additive"],
        "float": r["float"], "decimal80": r["decimal80"],
        "additivity_decimal80_residuals": r["additivity_decimal80_residuals"],
        "interleaving_invariance_max_abs_diff":
            r["interleaving_invariance"]["max_abs_diff_over_trials"],
        "brief_predicted_float_diffs": r.get("brief_predicted_float_diffs"),
    }


def slim_old(r):
    return {
        "n": r["n"], "rank": r["rank"], "D": r["D"],
        "hitting": {k: r["hitting_brute"][k] for k in
                    ["nonzero_codewords", "bad", "hit_min", "hit_max", "hit_mean"]},
        "float": r["float"], "decimal80": r["decimal80"],
        "additivity_decimal80_residuals": r["additivity_decimal80_residuals"],
        "brief_recorded_R_phi": r.get("brief_recorded_R_phi"),
        "brief_recorded_minus_computed_float": r.get("brief_recorded_minus_computed_float"),
    }


sub = {
    "member": "c7-e-w3",
    "phase": 70,
    "pod": "pod_e_entropy",
    "timeline_tree": "tree-6be26c8968d658d3",
    "task": "w3 baseline/theory: verify n18 D2069 baseline rows exact rank6,bad0/117648,D2069,"
            "Rphi/R2; theory additive/rank/D/hitting; compute predicted n21/n24 and compare "
            "old records; no overclaim.",
    "status": "baseline_independently_verified_theory_proved_predictions_computed_old_records_compared",
    "new_record_claimed_by_w3": False,
    "all_checks_ok": bool(A["all_checks_ok"] and B["all_checks_ok"]),
    "n_checks": {"01_verify_n18_D2069": A["n_checks"],
                 "02_theory_and_predictions": B["n_checks"]},
    "headline": {
        "n18_D2069_verified": {
            "rank": A["rank"], "pivots": A["pivots"],
            "hitting_bad": A["hitting"]["bad"],
            "hitting_nonzero_codewords": A["hitting"]["nonzero_codewords"],
            "D": A["D"]["size"],
            "R_phi_decimal80": A["decimal80"]["R_phi"],
            "R2_decimal80": A["decimal80"]["R2"],
            "R_phi_float": A["float"]["R_phi"],
            "R2_float": A["float"]["R2"],
            "improves_old_n18_D1689_R_phi_by_decimal80":
                A["improvement_vs_old_n18_D1689"]["delta_R_phi_decimal80"],
        },
        "predicted_n21_new": {
            "definition": "n18(D2069) (+) line(1,2,3)", "rank": 7, "D": 6207,
            "hitting": "bad 0 / 823542 (brute over all nonzero codewords)",
            "R_phi_decimal80": B["n21_new"]["decimal80"]["R_phi"],
            "R_phi_float": B["n21_new"]["float"]["R_phi"],
            "old_record_R_phi_decimal80": B["old_records"]["n21_old_n15D563_x_K6min"]["decimal80"]["R_phi"],
            "delta_R_phi_new_minus_old_decimal80":
                B["comparison"]["n21_new_vs_old"]["R_phi"]["delta_new_minus_old_decimal80"],
            "is_new_n21_record": True,
        },
        "predicted_n24_new": {
            "definition": "n18(D2069) (+) K6min", "rank": 8, "D": 22759,
            "hitting": "bad 0 / 5764800 (brute over all nonzero codewords)",
            "R_phi_decimal80": B["n24_new"]["decimal80"]["R_phi"],
            "R_phi_float": B["n24_new"]["float"]["R_phi"],
            "old_record_R_phi_decimal80": B["old_records"]["n24_old_n15D563_x_n9C1"]["decimal80"]["R_phi"],
            "delta_R_phi_new_minus_old_decimal80":
                B["comparison"]["n24_new_vs_old"]["R_phi"]["delta_new_minus_old_decimal80"],
            "is_new_n24_record": True,
        },
        "R_phi_le_zero_found": False,
        "global_or_all_n_claim": False,
        "corridor_unchanged": "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954",
    },
    "baseline_n18_D2069": {
        "K": A["K"], "rank": A["rank"], "pivots": A["pivots"],
        "is_rref": A["is_rref"],
        "rows_equal_phase69_w2_best_known": A["n18_rows_equal_phase69_w2_best_known_K"],
        "hitting": {
            "nonzero_codewords": A["hitting"]["nonzero_codewords"],
            "bad": A["hitting"]["bad"], "hit_min": A["hitting"]["hit_min"],
            "hit_max": A["hitting"]["hit_max"], "hit_mean": A["hitting"]["hit_mean"],
            "projective_line_count": A["hitting"]["projective"]["n_lines"],
            "projective_equiv": A["hitting"]["projective"]["equivalence_hitting_iff_all_lines_cover_3_classes"],
        },
        "D": A["D"],
        "float": A["float"], "decimal80": A["decimal80"],
        "float_minus_decimal80": A["float_minus_decimal80"],
        "recorded_float_diffs": A["recorded_float_diffs"],
        "Rphi_decimal_minus_brief_decimal70": A["Rphi_decimal_minus_brief_decimal70"],
        "precision_convergence_80_vs_100": A["precision_convergence"],
        "bounds": A["bounds"], "margins_decimal80": A["margins_decimal80"],
        "improvement_vs_old_n18_D1689": A["improvement_vs_old_n18_D1689"],
        "old_n18_D1689": A["old_n18_D1689"],
        "Z_identity_old_new": A["Z_identity_old_new"],
    },
    "factors": {
        k: {"rank": v["rank"], "pivots": v["pivots"], "D": v["D"],
            "D_weight_hist": v["D_weight_hist"], "hitting": v["hitting"],
            "float": v["float"], "decimal80": v["decimal80"],
            "recorded_float_diffs": v.get("recorded_float_diffs")}
        for k, v in B["factors"].items()
    },
    "predicted_products": {
        "n21_new_n18D2069_x_line": slim_product(B["n21_new"]),
        "n24_new_n18D2069_x_K6min": slim_product(B["n24_new"]),
    },
    "old_records_recomputed": {
        "n21_old_n15D563_x_K6min": slim_old(B["old_records"]["n21_old_n15D563_x_K6min"]),
        "n24_old_n15D563_x_n9C1": slim_old(B["old_records"]["n24_old_n15D563_x_n9C1"]),
    },
    "comparison_new_vs_old": B["comparison"],
    "honest_tradeoffs": B["honest_tradeoffs"],
    "Z_identity_new_vs_old": B["Z_identity_new_vs_old"],
    "theory": B["theory"],
    "k6min_phase68_variant_note": B["k6min_phase68_variant"],
    "assertions": {
        "01_all_checks_ok": A["all_checks_ok"], "01_n_checks": A["n_checks"],
        "02_all_checks_ok": B["all_checks_ok"], "02_n_checks": B["n_checks"],
    },
    "honest_limits": [
        "w3 verifies the n18 D2069 baseline and computes additive predictions; w3 claims no new record and ran no search. w1/w2 own construction/independent validation of the n21/n24 witnesses; w5 owns PTC audit.",
        "n21/n24 values are exact additive predictions (+ direct trie recomputation on the product D sets) for the contiguous block-diagonal constructions listed in predicted_products; they are not independent search results.",
        "R_phi remains positive: n21 ~0.97264, n24 ~1.116996; far above n9 ~0.42968; no R_phi <= 0 found; no global optimum or all-n claim; corridor unchanged; EOH out of scope.",
        "Direction convention: R_phi,R2,R_J,R_full are gap quantities (lower better). n21 improves R_phi, R_J, R_full vs old n21 but regresses R2 (+0.0052693). n24 improves only R_phi vs old n24 and regresses R2 (+0.0064762), R_J (+0.0068478), R_full (+0.0041560).",
        "Brief's Decimal70 R_phi string for n18 D2069 agrees with our Decimal-80 value through 66 decimals; the last ~3 digits differ by 8.97e-68 (70-digit rounding in the brief). Our Decimal-80 value is converged at prec=100 (<1e-77). Brief float values match own float trie within 2.5e-14 (float summation-order noise); authoritative numbers are Decimal-80.",
        "Old-record values recomputed from Phase-68 published factors with this member's own library; brief float old records differ by ~1e-14 (n21) / ~6e-14 (n24) from the exact Decimal sums (published float noise).",
        "Exact additivity is a theorem for block-diagonal D products; Decimal-80 direct-vs-additive residuals are <=1.1e-75 (n24) / <=2.1e-76 (n21), floating accumulation only.",
        "K6min: the Phase-70 brief's RREF rows and the Phase-68 published rows are different rank-2 length-6 codes with the same weight enumerator and identical Decimal-80 metrics; we use the brief's RREF rows as pinned.",
        "Hitting brute counts n24 use 5,764,800 nonzero codewords chunked; no projective-line cross-check was run for n24 (projective check run for n18 baseline and agrees with brute).",
    ],
    "files": {
        "README": "README.md",
        "submission": "submission.json",
        "summary": "outputs/00_summary.json",
        "verify_n18": "outputs/01_verify_n18_D2069.json",
        "theory_predictions": "outputs/02_theory_and_predictions.json",
        "scripts": ["scripts/own_lib.py", "scripts/factors.py",
                    "scripts/01_verify_n18_D2069.py",
                    "scripts/02_theory_and_predictions.py",
                    "scripts/03_build_submission.py", "scripts/run_all.sh"],
    },
    "built": time.strftime("%Y-%m-%dT%H:%M:%S"),
}

with open(os.path.join(ROOT, "submission.json"), "w") as fh:
    json.dump(sub, fh, indent=1)
with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
    json.dump({"member": "c7-e-w3", "phase": 70, "all_checks_ok": sub["all_checks_ok"],
               "headline": sub["headline"], "honest_tradeoffs": sub["honest_tradeoffs"],
               "assertions": sub["assertions"]}, fh, indent=1)
print("wrote submission.json; all_checks_ok", sub["all_checks_ok"], sub["n_checks"])
