#!/usr/bin/env python3
r"""04_write_submission.py -- assemble submission.json + outputs/SUMMARY.json.

Reads the four verification outputs of this member (00 selftest, 01 baseline
n21 D7633, 02 product n24, 03 old-record comparison) and emits a concise
machine-readable submission plus a summary JSON.  No new computation/claims.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"

sys.path.insert(0, str(HERE))
import p75_lib as P  # noqa: E402


def load(name):
    return json.loads((OUT / name).read_text())


def main():
    s0 = load("00_selftest.json")
    b = load("01_baseline_n21_D7633_verification.json")
    pr = load("02_product_n24_verification.json")
    cm = load("03_record_comparison.json")

    keys = ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z",
            "HminusL"]
    prod_float = pr["stats_product_float"]
    prod_spread = {}
    for k in keys:
        vals = [prod_float[p][k] for p in prod_float]
        prod_spread[k] = {"min": min(vals), "max": max(vals),
                          "spread": max(vals) - min(vals)}
    comp_table = {}
    for k in keys:
        r = cm["comparison"][k]
        comp_table[k] = {
            "new_float_TL_np": r["new_float_TL_np"],
            "old_float_TL_np": r["old_float_TL_np"],
            "delta_float_new_minus_old": r["delta_float_new_minus_old_TL_np"],
            "new_decimal80": r["new_decimal80"],
            "old_decimal80": r["old_decimal80"],
            "delta_decimal80_new_minus_old": r["delta_decimal80_new_minus_old"],
            "verdict": r["verdict"],
        }

    sub = {
        "member": "c7-pod-e/p75-w1",
        "parent": "c7-pod-e",
        "phase": 75,
        "pod": "pod_e_entropy",
        "role": "construct + full exact verification of n24 = n21 D7633 (+) line(1,2,3)",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "status": "PASS" if all(x["all_pass"] for x in (s0, b, pr, cm))
        else "FAIL",
        "all_checks_pass": all(x["all_pass"] for x in (s0, b, pr, cm)),
        "construction": {
            "n21_baseline": "n21 D7633 (PHASE75_BRIEF line 7 canonical RREF)",
            "line": "line(1,2,3) rank1 D3",
            "product": "K24 = block_diag(K21_D7633, line(1,2,3)): 7 n21 rows padded [+0,0,0] plus row [0^21,1,2,3]",
            "K21": P.K21_ROWS,
            "LINE": P.LINE_ROWS,
            "K24": pr["K"],
            "rank": 8,
            "pivots": [0, 1, 2, 3, 4, 5, 13, 21],
            "D": 22899,
        },
        "checks_summary": {
            "00_selftest": {"all_pass": s0["all_pass"], "n_pass": s0["n_pass"],
                            "n_checks": s0["n_checks"]},
            "01_baseline_n21_D7633": {"all_pass": b["all_pass"],
                                      "n_pass": b["n_pass"],
                                      "n_checks": b["n_checks"]},
            "02_product_n24": {"all_pass": pr["all_pass"],
                               "n_pass": pr["n_pass"],
                               "n_checks": pr["n_checks"]},
            "03_old_n24_comparison": {"all_pass": cm["all_pass"],
                                      "n_pass": cm["n_pass"],
                                      "n_checks": cm["n_checks"]},
        },
        "baseline_n21_D7633": {
            "rank": 7, "pivots": [0, 1, 2, 3, 4, 5, 13], "D": 7633,
            "D_digest_lex": b["D"]["digest_lex"],
            "hitting": {"staged_bad": 0, "brute_bad_nonzero": 0,
                        "nonzero_total": 823542,
                        "paths": ["NL brute", "own int16 brute",
                                  "AL.hitting_brute", "TL.brute_hitcheck"]},
            "D_methods": {"NL_mitm_10_11": b["D"]["size_NL_mitm"],
                          "nullspace_enum_3pow14": b["D"]["size_nullspace_enum"],
                          "DP_full_F7_7": b["D"]["size_DP"],
                          "AL_mitm_splits": [10, 11, 9, 12],
                          "all_sets_lex_equal": True},
            "stats_float_NL_fast": b["stats_float"]["NL_fast"],
            "stats_float_all_paths": b["stats_float"],
            "stats_max_pair_diff": b["stats_max_pair_diff"],
            "level_max_pair_diff": b["level_max_pair_diff"],
            "decimal80": b["decimal80"],
            "decimal70_R_phi": b["decimal70"]["R_phi"],
            "weight_histogram": b["D"]["weight_histogram"],
        },
        "product_n24": {
            "rank": 8, "pivots": [0, 1, 2, 3, 4, 5, 13, 21], "D": 22899,
            "D_digest_lex": pr["D"]["digest_lex"],
            "hitting": {
                "brute_nonzero_total": 5764800, "bad_nonzero": 0,
                "paths": ["own int16 brute all 7^8-1", "AL.hitting_brute",
                          "TL.brute_hitcheck", "block-diagonal structural"],
                "own_int16_brute": pr["hitting"]["own_int16_brute"],
                "AL_brute": pr["hitting"]["AL_brute"],
                "TL_brute": pr["hitting"]["TL_brute"],
            },
            "D_methods": {
                "exact_cartesian_product_7633x3": 22899,
                "AL_MITM_splits": {k: v["size"] for k, v in
                                   pr["D"]["splits"].items()},
                "DP_full_F7_8_size": pr["D"]["DP_full_F7_8"]["size"],
                "DP_full_F7_8_matches_MITM": pr["D"]["DP_full_F7_8"]["matches_MITM"],
                "DP_factorized_size": pr["D"]["DP_factorized"]["size"],
                "DP_factorized_matches_MITM": pr["D"]["DP_factorized"]["matches_MITM"],
            },
            "weight_histogram": pr["D"]["weight_histogram"],
            "hist21": pr["D"]["hist21"],
            "histL": pr["D"]["histL"],
            "stats_float_paths": prod_float,
            "stats_float_spread_across_paths": prod_spread,
            "stats_max_pair_diff": pr["stats_product_max_pair_diff"],
            "additivity_float": {
                "additive_pred_TL_np": pr["additivity_float"]["additive_pred_TL_np"],
                "max_abs_diff_product_vs_additive": pr["additivity_float"]["max_abs_diff_product_vs_additive"],
                "level_concat_max_abs_diff": pr["additivity_levels_concat"]["max_abs_diff"],
            },
            "decimal80": pr["decimal80"]["product"],
            "decimal80_additive_diffs": pr["decimal80"]["product_vs_additive_abs_diffs"],
            "decimal80_HminusL_vs_lnZ_abs_diff": pr["decimal80"]["HminusL_vs_lnZ_abs_diff"],
            "brief_expected_float": pr["brief_expected_floats"],
            "brief_float_comparison": pr["brief_float_comparison"],
            "HminusL_lnZ_float_abs_diffs": pr["HminusL_lnZ_abs_diffs"],
        },
        "comparison_vs_old_n24_record": {
            "old_record": "n18 D2069 (+) K6min, rank8, pivots [0,1,2,3,5,9,18,19], D=22759",
            "new_record": "n21 D7633 (+) line(1,2,3), rank8, pivots [0,1,2,3,4,5,13,21], D=22899",
            "headline": cm["headline"],
            "structural": cm["structural_comparison"],
            "table": comp_table,
            "old_recomputed_float_TL_np": cm["old_record"]["stats_float"]["TL_np"],
            "old_recomputed_decimal80": cm["old_record"]["decimal80"],
            "old_brief_float_checks": {k: v["pass"] for k, v in
                                       cm["old_record"]["brief_float_comparison"].items()},
        },
        "artifacts": {
            "scripts": sorted(p.name for p in HERE.iterdir()
                              if p.is_file() and not p.name.startswith(".")),
            "outputs": sorted(p.name for p in OUT.iterdir()
                              if p.is_file() and not p.name.startswith(".")),
            "README": str(MEMBER / "README.md"),
            "submission": str(MEMBER / "submission.json"),
        },
        "caveats": [
            "Verification is exact for this explicit block_diag record only; no global optimality or all-n claim.",
            "Theta(C7) corridor unchanged; no unconditional Theta claim; EOH out of scope.",
            "New n24 improves R_phi and R_full (and lowers C_full) but regresses R2 and R_J; not Pareto-dominant on all metrics.",
            "D increases 22759 -> 22899 (+140); rank stays 8; pivots change.",
            "Weight histograms of new/old n24 differ, yet Z and H-L = ln Z are exactly equal because the weight-difference polynomial vanishes at u=1/(2 cos(pi/7)); C_full's numerator polynomial does not vanish, so C_full differs.",
            "Float64 paths differ only by summation order (~1e-12); Decimal80 values are authoritative for exact comparisons."
        ],
    }

    P.save_json(MEMBER / "submission.json", sub)

    summary = {
        "member": sub["member"], "status": sub["status"],
        "all_checks_pass": sub["all_checks_pass"],
        "checks": sub["checks_summary"],
        "R_phi_new_n24_decimal80": pr["decimal80"]["product"]["R_phi"],
        "R_phi_new_n24_float_TL_np": prod_float["TL_np"]["R_phi"],
        "R_phi_old_n24_decimal80": cm["old_record"]["decimal80"]["R_phi"],
        "R_phi_improvement_exact": cm["headline"]["R_phi_improvement_decimal"],
        "new_float_stats_TL_np": prod_float["TL_np"],
        "old_float_stats_TL_np": cm["old_record"]["stats_float"]["TL_np"],
        "deltas_decimal80": {k: cm["comparison"][k]["delta_decimal80_new_minus_old"]
                             for k in keys},
        "verdicts": {k: cm["comparison"][k]["verdict"] for k in keys},
        "D_new": 22899, "D_old": 22759,
        "pivots_new": [0, 1, 2, 3, 4, 5, 13, 21],
        "pivots_old": [0, 1, 2, 3, 5, 9, 18, 19],
        "pareto": cm["headline"]["pareto"],
    }
    P.save_json(OUT / "SUMMARY.json", summary)
    print("WROTE submission.json + outputs/SUMMARY.json status=", sub["status"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
