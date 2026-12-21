#!/usr/bin/env python3
"""Assemble captured/artifact_manifest.json and submission.json from captured evidence."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
CAP = HERE / "captured"


def sha_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def entry(path: Path):
    return {"path": str(path.relative_to(HERE)), "sha256": sha_file(path),
            "size_bytes": path.stat().st_size}


def main():
    expected = json.loads((HERE / "EXPECTED.json").read_text(encoding="utf-8"))
    run_log = json.loads((CAP / "run_log.json").read_text(encoding="utf-8"))
    independent = json.loads((CAP / "independent_check.json").read_text(encoding="utf-8"))
    determinism = json.loads((CAP / "determinism.json").read_text(encoding="utf-8"))
    build_det = json.loads((CAP / "build_determinism.json").read_text(encoding="utf-8"))
    identity = json.loads((CAP / "verifier_identity.json").read_text(encoding="utf-8"))

    excluded = {"submission.json", "captured/artifact_manifest.json"}
    rows = []
    for p in sorted(HERE.rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(HERE))
        if rel in excluded:
            continue
        rows.append(entry(p))
    manifest_doc = {
        "schema": "pod6-artifact-manifest/1",
        "agent": "qd-p6-w03",
        "file_count": len(rows),
        "files": rows,
    }
    manifest_path = CAP / "artifact_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest_doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    manifest_sha = sha_file(manifest_path)

    key_paths = [
        "README.md",
        "EXPECTED.json",
        "scripts/build_fixtures.py",
        "scripts/run_suite.py",
        "scripts/independent_check.py",
        "scripts/check_build_determinism.py",
        "scripts/make_submission.py",
        "captured/run_log.json",
        "captured/summary.md",
        "captured/exit_codes.json",
        "captured/independent_check.json",
        "captured/determinism.json",
        "captured/build_determinism.json",
        "captured/verifier_identity.json",
        "captured/verifier_selftest.json",
        "captured/verifier_schema.json",
        "captured/batch_accept.json",
        "captured/batch_all.json",
        "captured/artifact_manifest.json",
    ]
    key_hashes = {}
    for rel in key_paths:
        p = HERE / rel
        if p.exists():
            key_hashes[rel] = {"sha256": sha_file(p), "size_bytes": p.stat().st_size}

    findings = [
        "All 129 fixtures matched their expected classification and exact ordered failed_checks; "
        "29 expected accepts exited 0 with accepted=true and 100 expected rejects exited 1 with accepted=false.",
        "Cyclic-Linfinity boundary convention confirmed: distance exactly 1 in at least one coordinate "
        "is accepted (including wrap side 0 vs 5/2), while strictly <1 in every coordinate is rejected "
        "via conflict_certificate with the exact first pair.",
        "Exact Fraction arithmetic is not fooled by float64 rounding: d=1 and d=2 pairs at exact "
        "distance 1-10^-30 are rejected, while 1+10^-30 and wrap-side 5/2-10^-30 are accepted; "
        "7/2+10^-30, -10^-30 and 7/2 are rejected by the exact half-open [0,7/2) range check.",
        "Integral-valued JSON floats (0.0, 1.0, 1e0) are rejected as floats; decimal/scientific strings, "
        "zero denominators (1/0, 0/0), negative or plus-signed denominators (1/-2, 1/+2), and malformed "
        "strings including trailing newlines and non-ASCII digits are rejected under "
        "schema.coords_exact_rational_in_range.",
        "Quoted 'NaN'/'Infinity' strings fail schema.coords_exact_rational_in_range as bad rational "
        "strings; bare JSON NaN/Infinity/-Infinity, 1e400 overflow, duplicate object keys, trailing comma, "
        "UTF-8 BOM and invalid UTF-8 are rejected earlier as kind=parse_error with failed_checks "
        "['json.strict_parse'].",
        "Duplicate points fail both duplicates_unique and conflict_certificate; canonical Fraction "
        "equality catches 1/2 vs 2/4, JSON int 1 vs string 2/2, and a huge-denominator equivalent of 1/2.",
        "Missing/invalid kind returns the single early failure schema.kind (result kind 'unknown' when "
        "missing/non-object); missing points, invalid d, invalid claimed_M and other envelope failures "
        "produce exactly the schema failures recorded in EXPECTED.json without over-running skipped checks.",
        "Large-M integer-LCM path verified in both branches: d=6 M=729 numpy int64 path and d=5 M=243 "
        "pure-Python big-int path (P=3.5e20 > 2^62). Both accept valid boundary packings with "
        "fraction_crosscheck_sample passing, and both reject tampered conflict pairs [0,1] with failed "
        "checks ['fraction_crosscheck_sample','conflict_certificate'].",
        "No accept/reject discrepancy or verifier defect was found in the pinned v1.1.0 continuous_torus "
        "path within this adversarial scope.",
    ]

    submission = {
        "schema": "pod6-agent-submission/1",
        "agent": "qd-p6-w03",
        "pod": "pod6_audit",
        "role": "independent adversarial auditor (worker w03)",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "round": 1,
        "status": "complete",
        "assignment": "Deterministic adversarial fixture suite for the exact Fraction continuous_torus "
                      "path: valid exact rational packings including boundary cases must be accepted; "
                      "tampered/invalid ones must be rejected with captured exit codes and exact failed_checks.",
        "pinned_verifier": {
            "path": "checks/verify_lower_and_quantum.py",
            "version": identity["version_pinned"],
            "sha256_pinned": identity["sha256_pinned"],
            "sha256_before_runs": identity["sha256_before"],
            "sha256_after_runs": identity["sha256_after"],
            "selftest": run_log["batch_controls"]["selftest"],
        },
        "fixture_suite": {
            "expected_table": "EXPECTED.json",
            "expected_sha256": key_hashes["EXPECTED.json"]["sha256"],
            "fixtures_dir": "fixtures/",
            "fixture_count": expected["counts"]["total"],
            "expected_accept": expected["counts"]["expected_accept"],
            "expected_reject": expected["counts"]["expected_reject"],
            "accept_exit_code": 0,
            "reject_exit_code": 1,
            "categories": run_log["counts"]["categories"],
            "per_fixture_assertions_passed": run_log["counts"]["assertions_passed"],
            "per_fixture_assertions_failed": run_log["counts"]["assertions_failed"],
            "all_assertions_passed": run_log["all_assertions_passed"],
        },
        "captured_checks": {
            "run_log": "captured/run_log.json",
            "exit_codes": "captured/exit_codes.json",
            "per_fixture_reports_dir": "captured/reports/",
            "summary_table": "captured/summary.md",
            "batch_controls": run_log["batch_controls"],
        },
        "independent_recheck": {
            "script": "scripts/independent_check.py",
            "summary": independent["summary"],
            "note": "Independent reimplementation; does not import the pinned verifier. Uses strict JSON "
                    "re-parsing plus exact Fraction and integer-LCM cyclic-distance methods.",
        },
        "determinism": {
            "verifier_replay": determinism,
            "fixture_build_replay": build_det,
        },
        "findings": findings,
        "limitations": [
            "Scope is the pinned v1.1.0 continuous_torus exact Fraction path only; other verifier kinds "
            "are not exercised here.",
            "Round-1 isolation observed: no Pod-1..5 outputs were read; only campaign-root briefs, the "
            "shared checks/ verifier and this agent's own workspace were used.",
            "Large-M fixtures are structured product-grid packings designed to trigger exact integer-LCM "
            "branches at modest size; they are verifier-path tests, not record-scale torus constructions.",
            "Passing this suite checks the pinned implementation on these adversarial classes; it is not "
            "a proof of universal verifier correctness.",
        ],
        "reproduce_commands": [
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
            '/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_fixtures.py',
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
            '/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/independent_check.py',
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
            '/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_suite.py',
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
            '/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_suite.py --determinism',
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
            '/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/check_build_determinism.py',
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
            '/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_submission.py',
        ],
        "key_artifact_hashes": key_hashes,
        "artifact_manifest": {
            "path": "captured/artifact_manifest.json",
            "file_count": len(rows),
            "sha256": manifest_sha,
        },
        "hygiene": {
            "no_git_commands": True,
            "no_installs": True,
            "no_other_campaign_writes": True,
            "pods_1_to_5_outputs_unread": True,
            "no_pycache_or_pyc": True,
            "no_binaries": True,
            "scratch_removed": True,
        },
    }
    (HERE / "submission.json").write_text(
        json.dumps(submission, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8")
    print(json.dumps({
        "submission": "submission.json",
        "manifest_files": len(rows),
        "manifest_sha256": manifest_sha,
        "fixtures": expected["counts"]["total"],
        "all_assertions_passed": run_log["all_assertions_passed"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
