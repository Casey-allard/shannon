#!/usr/bin/env python3
"""Assemble a compact machine-readable summary (output.json) from audit artifacts."""

from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent


def load(name):
    p = HERE / name
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))


def main():
    selftest = load("selftest_result.json")
    seeds = load("seed_verification.json")
    phi = load("phi_stats.json")
    report = load("verified_report.json")

    summary = {
        "agent": "lq-p1-w22",
        "pod": "pod1_lower_records",
        "role": "independent exact verifier / witness audit / Phi_I void statistics (audit only; no record claim)",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "certified_baseline": "3.2588407547461085",
        "selftest": {
            "n_checks": selftest["n_checks"] if selftest else None,
            "n_failures": selftest["n_failures"] if selftest else None,
            "all_ok": selftest["all_ok"] if selftest else None,
        },
        "seeds": [],
        "phi_stats": [],
        "witness_audit": {
            "scan_index": report.get("scan_index") if report else None,
            "generated_utc": report.get("generated_utc") if report else None,
            "n_witness_files": report.get("n_witness_files") if report else None,
            "n_pass": report.get("n_pass") if report else None,
            "n_fail": report.get("n_fail") if report else None,
            "explicit_no_witness_statement": report.get("explicit_no_witness_statement") if report else None,
            "witnesses": [
                {
                    "path": w.get("relative_path", w.get("source_path")),
                    "witness_id": w.get("witness_id"),
                    "d": w.get("d"),
                    "claimed_M": w.get("claimed_M"),
                    "pass": w.get("pass"),
                    "bitmask": w.get("methods", {}).get("bitmask", {}).get("status"),
                    "direct_chebyshev": w.get("methods", {}).get("direct_chebyshev", {}).get("status"),
                    "sha256": w.get("file_sha256"),
                    "certified_baseline_improvement": w.get("certified_baseline_improvement"),
                    "beats_seed_record": w.get("beats_seed_record"),
                    "intermediate_record_only": w.get("intermediate_record_only"),
                    "threshold_min_M_to_beat_certified_baseline": w.get(
                        "threshold_min_M_to_beat_certified_baseline"
                    ),
                    "conflict_pairs": w.get("methods", {}).get("direct_chebyshev", {}).get("conflict_pairs"),
                    "min_chebyshev_distance": w.get("methods", {}).get("direct_chebyshev", {}).get("min_chebyshev_distance_over_pairs"),
                    "bitmask_overlap_bits": w.get("methods", {}).get("bitmask", {}).get("open_neighbourhood_overlap_bits"),
                    "bitmask_distinct_bit_count": w.get("methods", {}).get("bitmask", {}).get("distinct_bit_count"),
                    "timestamp_utc": w.get("timestamp_utc"),
                }
                for w in (report.get("witnesses", []) if report else [])
            ],
            "n_text_candidates": report.get("n_text_candidates") if report else None,
            "n_text_pass": report.get("n_text_pass") if report else None,
            "n_text_fail": report.get("n_text_fail") if report else None,
            "text_candidates": [
                {
                    "path": c.get("path"),
                    "d": c.get("d"),
                    "expected_M": c.get("expected_M"),
                    "parsed_M": c.get("parsed_M"),
                    "pass": c.get("pass"),
                    "conflict_pairs": c.get("conflict_pairs"),
                    "min_chebyshev_distance": c.get("min_chebyshev_distance"),
                    "bitmask": c.get("bitmask", {}).get("status"),
                    "direct_chebyshev": c.get("direct_chebyshev", {}).get("status"),
                    "sha256": c.get("file_sha256"),
                    "certified_baseline_improvement": c.get("certified_baseline_improvement"),
                    "intermediate_record_only": c.get("intermediate_record_only"),
                    "json_witness_point_set_matches": c.get("json_witness_point_set_matches"),
                }
                for c in (
                    (report.get("text_coordinate_candidates") or {}).get("candidates", [])
                    if report
                    else []
                )
            ],
        },
    }

    if seeds:
        for s in seeds["seeds"]:
            summary["seeds"].append(
                {
                    "d": s["d"],
                    "M": s["parsed_M"],
                    "M_matches_expected": s["M_matches_expected"],
                    "format_ok": s["format"]["ok"],
                    "bitmask_status": s["methods"]["bitmask"]["status"],
                    "bitmask_universe_bits": s["methods"]["bitmask"]["universe_bits"],
                    "bitmask_distinct": s["methods"]["bitmask"]["distinct"],
                    "bitmask_overlap_bits": s["methods"]["bitmask"]["open_neighbourhood_overlap_bits"],
                    "direct_status": s["methods"]["direct_chebyshev"]["status"],
                    "pairs_checked": s["methods"]["direct_chebyshev"]["pairs_checked"],
                    "conflict_pairs": s["methods"]["direct_chebyshev"]["conflict_pairs"],
                    "min_chebyshev_distance": s["methods"]["direct_chebyshev"]["min_chebyshev_distance_over_pairs"],
                    "pass_zero_conflict": s["pass"],
                    "sha256": s["sha256"],
                    "matches_seeds_readme_prefix": s["matches_seeds_readme_prefix"],
                    "threshold_min_M_to_beat_certified_baseline": s["threshold_min_M_to_beat_certified_baseline"],
                    "exact_inequality_M_gt_baseline_pow_d": s["exact_inequality_M_gt_baseline_pow_d"],
                }
            )

    if phi:
        for r in phi["seeds"]:
            pi = r["indicator_kernel_Phi_I"]
            pw = r["weighted_lovasz_field_Phi_I_0"]
            summary["phi_stats"].append(
                {
                    "d": r["d"],
                    "M": r["seed_M"],
                    "grid_points": r["grid_points"],
                    "indicator_kernel": {
                        "min": pi["min"],
                        "max": pi["max"],
                        "mean": pi["mean"],
                        "variance_population": pi["variance_population"],
                        "quantiles_percent": pi["quantiles_percent"],
                        "count_Phi_eq_0": pi["count_Phi_eq_0"],
                        "count_Phi_lt_0p7": pi["count_Phi_lt_0p7"],
                        "sum_identity_exact": pi["sum_identity_exact"],
                    },
                    "weighted_lovasz_field_secondary": {
                        "min": pw["min"],
                        "max": pw["max"],
                        "mean": pw["mean"],
                        "variance_population": pw["variance_population"],
                        "quantiles_percent": pw["quantiles_percent"],
                        "count_Phi_eq_0": pw["count_Phi_eq_0"],
                        "count_Phi_lt_0p7": pw["count_Phi_lt_0p7"],
                        "min_abs_gap_to_0p7": pw["min_abs_gap_to_0p7"],
                        "count_within_1e-9_of_0p7": pw["count_within_1e-9_of_0p7"],
                        "max_abs_deviation_on_I_from_1": pw["max_abs_deviation_on_I_from_1"],
                        "relative_sum_error": pw["relative_sum_error"],
                    },
                    "insertable_points_count": r["insertable_points"]["count"],
                }
            )

    out = HERE / "output.json"
    out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("wrote", out)
    print(
        "SUMMARY: selftest=%s/%s seeds_pass=%d/%d scans=%s witnesses_found=%s witnesses_pass=%s text_candidates=%s text_pass=%s phi_seeds=%d"
        % (
            summary["selftest"]["n_checks"],
            summary["selftest"]["n_failures"],
            sum(1 for s in summary["seeds"] if s["pass_zero_conflict"]),
            len(summary["seeds"]),
            summary["witness_audit"]["scan_index"],
            summary["witness_audit"]["n_witness_files"],
            summary["witness_audit"]["n_pass"],
            summary["witness_audit"]["n_text_candidates"],
            summary["witness_audit"]["n_text_pass"],
            len(summary["phi_stats"]),
        )
    )


if __name__ == "__main__":
    main()
