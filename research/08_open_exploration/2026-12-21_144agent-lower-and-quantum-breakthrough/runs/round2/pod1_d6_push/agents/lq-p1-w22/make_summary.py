#!/usr/bin/env python3
"""Assemble compact Round-2 audit summary output.json from JSON artifacts."""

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
    start = load("start_verification.json")
    report = load("verified_report_round2.json")
    pod6 = load("pod6_verifier_results.json")
    history = load("scan_history_round2.json")

    summary = {
        "agent": "lq-p1-w22",
        "pod": "pod1_d6_push",
        "task": "task-29",
        "tree": "tree-cf3b9aaf4be9b9c1",
        "role": "Round-2 independent exact verifier / witness audit only -- no record claim",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "certified_baseline": "3.2588407547461085",
        "round2_targets": report.get("round2_targets") if report else None,
        "selftest": {
            "n_checks": selftest.get("n_checks") if selftest else None,
            "n_failures": selftest.get("n_failures") if selftest else None,
            "all_ok": selftest.get("all_ok") if selftest else None,
        },
        "starting_witness": (
            {
                "relative_path": start.get("relative_path"),
                "witness_id": start.get("witness_id"),
                "d": start.get("d"),
                "claimed_M": start.get("claimed_M"),
                "actual_M": start.get("actual_M"),
                "pass": start.get("pass"),
                "sha256": start.get("file_sha256"),
                "round2_class": start.get("round2_class"),
                "min_M_to_beat_certified_baseline": start.get("round2_min_M_to_beat_certified_baseline"),
                "certified_baseline_improvement": start.get("round2_certified_baseline_improvement"),
                "bitmask_status": start.get("methods", {}).get("bitmask", {}).get("status"),
                "bitmask_bits": start.get("methods", {}).get("bitmask", {}).get("universe_bits"),
                "direct_status": start.get("methods", {}).get("direct_chebyshev", {}).get("status"),
                "conflict_pairs": start.get("methods", {}).get("direct_chebyshev", {}).get("conflict_pairs"),
                "pairs_checked": start.get("methods", {}).get("direct_chebyshev", {}).get("pairs_checked"),
                "min_chebyshev_distance": start.get("methods", {}).get("direct_chebyshev", {}).get("min_chebyshev_distance_over_pairs"),
            }
            if start
            else None
        ),
        "latest_scan": {
            "scan_index": report.get("scan_index") if report else None,
            "generated_utc": report.get("generated_utc") if report else None,
            "completed_utc": report.get("completed_utc") if report else None,
            "n_scanned_witness_files": report.get("n_scanned_witness_files") if report else None,
            "n_total_records_including_start": report.get("n_total_records_including_start") if report else None,
            "n_pass": report.get("n_pass") if report else None,
            "n_fail": report.get("n_fail") if report else None,
            "n_audit_pass": report.get("n_audit_pass") if report else None,
            "n_audit_fail": report.get("n_audit_fail") if report else None,
            "all_independent_exact_checks_pass": report.get("all_independent_exact_checks_pass") if report else None,
            "distinct_witness_ids": (report.get("unique_witness_ids") or {}).get("n_distinct_witness_ids") if report else None,
            "distinct_content_digests": (report.get("unique_witness_ids") or {}).get("n_distinct_content_digests") if report else None,
            "id_collisions_different_content": (report.get("unique_witness_ids") or {}).get("collisions_different_content") if report else None,
            "pod6": report.get("shared_pod6_verifier") if report else None,
        },
        "records": [],
        "pod6_results": [],
        "scan_history": [],
    }

    if report:
        for r in report.get("records", []):
            summary["records"].append(
                {
                    "relative_path": r.get("relative_path"),
                    "origin": r.get("origin"),
                    "witness_id": r.get("witness_id"),
                    "d": r.get("d"),
                    "claimed_M": r.get("claimed_M"),
                    "actual_M": r.get("actual_M"),
                    "pass": r.get("pass"),
                    "independent_exact_pass": r.get("independent_exact_pass"),
                    "audit_pass": r.get("audit_pass"),
                    "format_ok": r.get("format", {}).get("ok"),
                    "distinct_in_range": bool(
                        r.get("methods", {}).get("bitmask", {}).get("distinct") is True
                    ) if r.get("methods", {}).get("bitmask", {}).get("status") in ("pass", "fail") else None,
                    "sha256": r.get("file_sha256"),
                    "bitmask_status": r.get("methods", {}).get("bitmask", {}).get("status"),
                    "bitmask_universe_bits": r.get("methods", {}).get("bitmask", {}).get("universe_bits"),
                    "bitmask_distinct_bit_count": r.get("methods", {}).get("bitmask", {}).get("distinct_bit_count"),
                    "bitmask_overlap_bits": r.get("methods", {}).get("bitmask", {}).get("open_neighbourhood_overlap_bits"),
                    "direct_status": r.get("methods", {}).get("direct_chebyshev", {}).get("status"),
                    "conflict_pairs": r.get("methods", {}).get("direct_chebyshev", {}).get("conflict_pairs"),
                    "pairs_checked": r.get("methods", {}).get("direct_chebyshev", {}).get("pairs_checked"),
                    "min_chebyshev_distance": r.get("methods", {}).get("direct_chebyshev", {}).get("min_chebyshev_distance_over_pairs"),
                    "min_M_to_beat_certified_baseline": r.get("round2_min_M_to_beat_certified_baseline"),
                    "exact_inequality_M_gt_baseline_pow_d": r.get("round2_exact_inequality_M_gt_baseline_pow_d"),
                    "meets_certified_baseline_target": r.get("round2_meets_certified_baseline_target"),
                    "certified_baseline_improvement": r.get("round2_certified_baseline_improvement"),
                    "exceeds_start_record": r.get("round2_exceeds_start_record"),
                    "round2_class": r.get("round2_class"),
                    "witness_id_status": r.get("witness_id_status"),
                    "unique_witness_id_ok": r.get("unique_witness_id_ok"),
                    "same_sha256_as_start": r.get("same_sha256_as_start"),
                    "same_point_set_as_start": r.get("same_point_set_as_start"),
                    "pod6_accepted": r.get("shared_pod6_verifier", {}).get("accepted"),
                    "pod6_status": r.get("shared_pod6_verifier", {}).get("status"),
                    "pod6_json_report_path": r.get("shared_pod6_verifier", {}).get("json_report_path"),
                    "timestamp_utc": r.get("timestamp_utc"),
                }
            )

    if pod6:
        summary["pod6_results"] = [
            {
                "relative_path": p.get("relative_path"),
                "sha256": p.get("sha256"),
                "exit_code": p.get("exit_code"),
                "accepted": p.get("accepted"),
                "status": p.get("status"),
                "pod6_reported_sha256": p.get("pod6_reported_sha256"),
                "sha256_matches_audit": p.get("sha256_matches_audit"),
                "beats_certified_baseline": p.get("beats_certified_baseline"),
                "failed_checks": p.get("failed_checks"),
                "json_report_path": p.get("json_report_path"),
                "timestamp_utc": p.get("timestamp_utc"),
            }
            for p in pod6.get("results", [])
        ]

    if history:
        for h in history:
            summary["scan_history"].append(
                {
                    "scan_index": h.get("scan_index"),
                    "scan_utc": h.get("scan_utc"),
                    "completed_utc": h.get("completed_utc"),
                    "n_scanned_witness_files": h.get("n_scanned_witness_files"),
                    "n_total_records_including_start": h.get("n_total_records_including_start"),
                    "n_pass": h.get("n_pass"),
                    "n_fail": h.get("n_fail"),
                    "n_pod6_accepted": h.get("n_pod6_accepted"),
                    "n_pod6_failed": h.get("n_pod6_failed"),
                    "new_files_since_previous_scan": h.get("new_files_since_previous_scan"),
                    "changed_files_since_previous_scan": h.get("changed_files_since_previous_scan"),
                    "n_distinct_witness_ids": h.get("n_distinct_witness_ids"),
                    "files": h.get("files"),
                }
            )

    out = HERE / "output.json"
    out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    ls = summary["latest_scan"]
    print(
        "ROUND2 SUMMARY: selftest=%s/%s scan_index=%s scanned_witness_files=%s total_records=%s pass=%s fail=%s audit_pass=%s audit_fail=%s pod6_accepted=%s pod6_failed=%s distinct_ids=%s"
        % (
            summary["selftest"]["n_checks"],
            summary["selftest"]["n_failures"],
            ls["scan_index"],
            ls["n_scanned_witness_files"],
            ls["n_total_records_including_start"],
            ls["n_pass"],
            ls["n_fail"],
            ls["n_audit_pass"],
            ls["n_audit_fail"],
            (ls["pod6"] or {}).get("n_accepted"),
            (ls["pod6"] or {}).get("n_failed"),
            ls["distinct_witness_ids"],
        )
    )
    best = {}
    for r in summary["records"]:
        if r["independent_exact_pass"] and isinstance(r["d"], int) and isinstance(r["actual_M"], int):
            if r["d"] not in best or r["actual_M"] > best[r["d"]]["actual_M"]:
                best[r["d"]] = r
    for d in sorted(best):
        r = best[d]
        print(
            "BEST verified d=%d: M=%d class=%s witness=%s sha256=%s"
            % (d, r["actual_M"], r["round2_class"], r["witness_id"], r["sha256"])
        )


if __name__ == "__main__":
    main()
