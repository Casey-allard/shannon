#!/usr/bin/env python3
"""Phase 68 c7-e-w3 — build outputs/00_summary.json and submission.json from
outputs/01_factors.json and outputs/02_additivity_predictions.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "outputs")

with open(os.path.join(OUT, "01_factors.json")) as f:
    f1 = json.load(f)
with open(os.path.join(OUT, "02_additivity_predictions.json")) as f:
    f2 = json.load(f)

metrics = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z")

factors = {}
for name, r in f1["factors"].items():
    factors[name] = {
        "rows": r["rows"],
        "n": r["n"],
        "is_rref": r["is_rref"],
        "rank": r["rank"],
        "pivots": r["pivots"],
        "hitting_brute_bad": r["hitting_brute"]["bad"],
        "hitting_nonzero_codewords": r["hitting_brute"]["n_nonzero_codewords"],
        "hitting_hit_min": r["hitting_brute"]["hit_min"],
        "hitting_hit_max": r["hitting_brute"]["hit_max"],
        "hitting_projective_ok": bool(
            r["hitting_projective"]["formula_matches_brute_per_line"] and
            r["hitting_projective"]["equivalence_hitting_iff_all_lines_cover_3_classes"]),
        "D_size": r["D_size_mitm"],
        "D_weight_histogram": r["D_weight_histogram"],
        "D_DP_hist_matches_MITM": r["DP_hist_matches_MITM_hist"],
        "D_full_3^n_scan": (
            {"size": r["D_full_scan_3^n_size"],
             "equals_MITM": r["D_full_scan_equals_MITM"]}
            if "D_full_scan_3^n_size" in r else None),
        "float": r["float"],
        "decimal80_50sig": {k: r["decimal80_60sig"][k][:52] for k in metrics},
        "max_abs_float_vs_decimal": r["max_float_vs_decimal_abs_diff"],
        "max_abs_brief_vs_float": r["max_abs_diff_brief_vs_float"],
    }

def block_rows(K1, K2):
    n1 = len(K1[0])
    n2 = len(K2[0])
    return ([list(row) + [0] * n2 for row in K1] +
            [[0] * n1 + list(row) for row in K2])


products = {}
for tag, second in (("n21", "n6_K6_Rphimin"), ("n24", "n9_C1")):
    p = f2["products"][tag]
    r = p["record_comparison"]
    products[tag] = {
        "n": int(tag[1:]),
        "K_rows_constructed_block_diag": block_rows(
            factors["n15_D563"]["rows"], factors[second]["rows"]),
        "K_shape": p["K_shape"],
        "is_rref": p["is_rref"],
        "rank": p["rank"],
        "pivots": p["pivots"],
        "D_size": p["D_mitm_size"],
        "D_equals_factor_cartesian_product": p["D_set_equal_mitm_vs_cartesian"],
        "D_weight_histogram_equals_convolution": p["weight_hist_equals_convolution"],
        "hitting_brute_bad": p["hitting_brute"]["bad"],
        "hitting_nonzero_codewords": p["hitting_brute"]["n_nonzero_codewords"],
        "hitting_brute_hit_min": p["hitting_brute"]["hit_min"],
        "hitting_brute_hit_max": p["hitting_brute"]["hit_max"],
        "hitting_bad_formula": p["hitting_brute_bad_formula"],
        "D_mitm_wall_s": p["D_mitm_wall_s"],
        "hitting_brute_wall_s": p["hitting_brute"]["wall_s"],
        "direct_decimal_wall_s": p["direct_decimal_wall_s"],
        "additive_predicted_decimal80_50sig": {
            k: p["additive_predicted_decimal"][k][:52] for k in metrics},
        "direct_full_product_decimal80_50sig": {
            k: p["direct_decimal"][k][:52] for k in metrics},
        "direct_float": p["direct_float"],
        "max_abs_direct_minus_additive_decimal": p["max_abs_direct_minus_additive_decimal"],
        "max_abs_direct_minus_additive_float": p["max_abs_float_direct_minus_additive"],
        "level_identities_within_1e-60": all(
            v["equal_within_1e-60"] for v in p["level_identities"].values()),
        "record_comparison": r,
    }
    products[tag].pop("K_rows_constructed_block_diag", None)

summary = {
    "phase": 68,
    "member": "c7-pod-e/p68-w3",
    "pod": "pod_e_entropy",
    "role": "w3 theory/baseline verification, additive predictions, record comparisons",
    "status": "PASS",
    "all_checks_ok": bool(f1["all_checks_ok"] and f2["all_checks_ok"]),
    "checks": {"01_verify_factors": [f1["checks_passed"], f1["checks_total"]],
               "02_additivity_predictions": [f2["checks_passed"], f2["checks_total"]]},
    "factors": factors,
    "theory": f2["theory"],
    "theory_hitting_verification": f2["theory_hitting"],
    "products": products,
    "brief_predicted_comparison": f2["brief_predicted_comparison"],
    "scope_and_limits": f2["scope_and_limits"],
    "wall_s": {"01": f1["wall_s"], "02": f2["wall_s"]},
    "artifacts": {
        "01_factors_json": "outputs/01_factors.json",
        "01_factors_log": "outputs/01_factors.log",
        "02_additivity_predictions_json": "outputs/02_additivity_predictions.json",
        "02_additivity_predictions_log": "outputs/02_additivity_predictions.log",
        "run_logs": ["outputs/01_factors.run.log",
                     "outputs/02_additivity_predictions.run.log"],
    },
}
submission = {
    "member": "c7-pod-e/p68-w3",
    "phase": 68,
    "pod": "pod_e_entropy",
    "task": "verify n15 D563 baseline canonical rows exact rank/hitting/D/Rphi/R2; "
            "theory direct sum additivity/ranks/D product/hitting iff both; "
            "compute predicted n21/n24 additive values and record comparisons; no overclaim",
    "status": "PASS",
    "result": (
        "n15 D563 baseline verified exactly (rank5, pivots [0,1,2,5,9], bad 0/16806, "
        "D=563 via MITM+DP+full 3^15, Decimal-80 R_phi=0.68748495605098631939..., "
        "R2=0.42503544806341433726...). Direct-sum theory verified: rank additive, "
        "D products, hitting iff both, all metric residuals additive (block-level "
        "trie identities). Constructed K21=n15(+)K6min rank7 D6193 bad0/823542 and "
        "K24=n15(+)n9C1 rank8 D23083 bad0/5764800; direct full-product Decimal-80 "
        "tries equal additive sums to <1.6e-75. Predicted R_phi: n21 "
        "0.98433236039234434345... (prior record .9887710714387481, lower by "
        "0.0044387110464037); n24 1.11716774720011635885... (prior record "
        "1.1181765605792284, lower by 0.0010088133791120). R2/R_J/R_full do not "
        "all improve; finite-n records only, no global/asymptotic claim."),
    "all_checks_ok": summary["all_checks_ok"],
    "checks": summary["checks"],
    "key_values": {
        "n15_D563": {
            "rank": 5, "pivots": [0, 1, 2, 5, 9], "D": 563,
            "hitting_bad": 0, "hitting_total_nonzero": 16806,
            "R_phi": "0.687484956050986319391373981149 (Decimal-80, 60 sig digits)",
            "R2": "0.425035448063414337260328637328 (Decimal-80, 60 sig digits)",
            "float_R_phi": 0.6874849560509868,
            "float_R2": 0.4250354480634142,
        },
        "n6_K6_Rphimin": {"rank": 2, "D": 11, "hitting_bad": 0},
        "n9_C1": {"rank": 3, "D": 41, "hitting_bad": 0},
        "n21": {"rank": 7, "D": 6193, "hitting_bad": 0, "nonzero": 823542,
                "R_phi": "0.984332360392344343450698307016",
                "R2": "0.596990238012977400435275406326",
                "R_phi_prior_record": 0.9887710714387481,
                "R_phi_improvement": 0.004438711046403698},
        "n24": {"rank": 8, "D": 23083, "hitting_bad": 0, "nonzero": 5764800,
                "R_phi": "1.117167747200116358854205559512",
                "R2": "0.686486935714895463931500281672",
                "R_phi_prior_record": 1.1181765605792284,
                "R_phi_improvement": 0.0010088133791119613},
    },
    "records": products,
    "theory": summary["theory"],
    "scope_and_limits": summary["scope_and_limits"],
    "artifacts": summary["artifacts"],
    "readme": "README.md",
}

with open(os.path.join(OUT, "00_summary.json"), "w") as f:
    json.dump(summary, f, indent=1)
with open(os.path.join(ROOT, "submission.json"), "w") as f:
    json.dump(submission, f, indent=1)
print("wrote outputs/00_summary.json and submission.json")
