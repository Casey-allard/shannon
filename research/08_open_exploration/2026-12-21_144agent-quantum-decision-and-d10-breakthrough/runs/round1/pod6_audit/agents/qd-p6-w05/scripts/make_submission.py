#!/usr/bin/env python3
"""Derive submission.json from the captured suite outputs (deterministic).

Agent: qd-p6-w05.  Reads fixtures/spec.json, outputs/results.json,
outputs/results_required_only.json, README.md and scripts; writes submission.json
under this agent directory only. No timestamps.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent.parent


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(rel):
    with (AGENT_DIR / rel).open(encoding="utf-8") as fh:
        return json.load(fh)


def compact_actual(actual):
    return {
        "returncode": actual["returncode"],
        "ok": actual["ok"],
        "accepted": actual["accepted"],
        "status": actual["status"],
        "failed_checks": actual["failed_checks"],
        "stderr_bytes": actual["stderr_bytes"],
        "raw_stdout": actual["raw_stdout"],
    }


def main() -> int:
    spec = load("fixtures/spec.json")
    full = load("outputs/results.json")
    required = load("outputs/results_required_only.json")

    artifact_paths = [
        "README.md",
        "fixtures/spec.json",
        "scripts/build_fixtures.py",
        "scripts/run_adversarial_suite.py",
        "scripts/make_submission.py",
        "outputs/results.json",
        "outputs/results_required_only.json",
        "outputs/SUMMARY.md",
        "outputs/SUMMARY_required_only.md",
        "outputs/full_run.stdout.txt",
        "outputs/full_run.stderr.txt",
        "outputs/required_only.stdout.txt",
        "outputs/required_only.stderr.txt",
        "outputs/fixtures_hashes_run1.txt",
        "outputs/fixtures_hashes_run2.txt",
        "outputs/full_run_hashes_run1.txt",
        "outputs/full_run_hashes_run2.txt",
    ]
    artifacts = {}
    for rel in artifact_paths:
        p = AGENT_DIR / rel
        artifacts[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}

    required_outcomes = []
    gap_outcomes = []
    for rec in full["cases"]:
        item = {
            "case_id": rec["case_id"],
            "category": rec["category"],
            "manifest": rec["manifest"],
            "description": rec["description"],
            "expected_verdict": rec["expected"]["verdict"],
            "expected_failed_checks": rec["expected"]["failed_checks"],
            "actual": compact_actual(rec["actual"]),
            "conforms": rec["conforms"],
        }
        if rec["category"] == "verifier_hole":
            item["pinned_verifier_predicted_actual"] = rec.get("pinned_verifier_predicted_actual")
            item["defect_reproduced"] = rec.get("defect_reproduced")
            gap_outcomes.append(item)
        else:
            required_outcomes.append(item)

    required_ids = sorted(r["case_id"] for r in required["cases"])
    full_required_ids = sorted(
        c["case_id"] for c in full["cases"] if c["category"] != "verifier_hole")
    assert required_ids == full_required_ids
    assert required["summary"]["required_conforming"] == required["summary"]["required_total"] == 57

    submission = {
        "schema": "pod6-adversarial-fixture-suite-submission/1",
        "agent": "qd-p6-w05",
        "pod": "pod6_audit",
        "role": "independent adversarial auditor (worker)",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "assignment": "Deterministic adversarial fixture suite for the pinned `povm_code` manifest path (m=11 C7\u229e\u00b2 POVM / control).",
        "status": "completed_with_critical_verifier_contract_finding",
        "summary": {
            "verifier_path": spec["verifier"]["path"],
            "verifier_sha256": full["verifier"]["sha256"],
            "verifier_pinned_sha256": full["verifier"]["pinned_sha256"],
            "verifier_pinned_match": full["verifier"]["pinned_match"],
            "fixtures_integrity_ok": full["fixtures_integrity"]["ok"],
            "required_cases_total": full["summary"]["required_total"],
            "required_cases_conforming": full["summary"]["required_conforming"],
            "required_cases_nonconforming": full["summary"]["required_nonconforming"],
            "positive_controls_conforming": full["summary"]["by_category"]["positive_control"]["conforming"],
            "must_reject_required_cases": full["summary"]["required_total"] - full["summary"]["by_category"]["positive_control"]["total"],
            "must_reject_required_conforming": full["summary"]["required_nonconforming"] == 0,
            "gap_probes_total": full["summary"]["holes_total"],
            "gap_probes_accepted_contrary_to_contract": full["summary"]["holes_nonconforming"],
            "full_run_contract_ok": full["contract_ok"],
            "full_run_exit_code": 1,
            "required_only_contract_ok": required["contract_ok"],
            "required_only_exit_code": 0,
            "by_category": full["summary"]["by_category"],
        },
        "accept_reject_semantics_confirmed": {
            "povm_control_passing_all_checks": {
                "returncode": 0, "ok": True, "accepted": False,
                "status": "checked_noncertificate",
                "note": "Schema allows honest partial control manifests; they are never alpha*(C7^2) certificates.",
            },
            "povm_m11_code_passing_all_checks": {
                "returncode": 0, "ok": True, "accepted": True,
                "status": "verified_m11_code",
                "note": "No genuine passing m=11 fixture exists here (that is the open lower-bound construction); this branch is only exercised by the false-accept defect probes.",
            },
            "any_failed_check": {
                "returncode": 1, "ok": False, "accepted": False, "status": "rejected",
            },
            "strict_json_parse_error": {
                "returncode": 1, "ok": False, "accepted": False, "status": "rejected",
                "kind": "parse_error", "failed_checks": ["json.strict_parse"],
            },
        },
        "findings": [
            {
                "id": "W05-F1",
                "severity": "critical",
                "title": "Missing/non-object `data` bypasses all array checks and is accepted as verified_m11_code (exit 0).",
                "verifier": "checks/verify_lower_and_quantum.py v1.1.0",
                "verifier_sha256": "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d",
                "location": "verify_povm(): data = obj.get('data') at line 1343; array/rho/effects/completeness/orthogonality block gated by `if sites_ok and m_ok and is_int(rank) and rank >= 1 and isinstance(data, dict):` at line 1353 with no else/unconditional schema.data check; ok = chk.ok() at line 1521; accepted=True branch at line 1522.",
                "trigger": "manifest_kind='povm_code', valid claim_id/claim_type='povm_m11_code'/graph='C7\u229e\u00b2'/m=11/rank=1/local_dimension=1/all-49-vertices sites, and `data` absent, null, list, or string.",
                "observed": {
                    "returncode": 0, "ok": True, "accepted": True,
                    "status": "verified_m11_code", "failed_checks": [],
                    "checks_emitted": 9,
                    "checks": ["schema.manifest_kind", "schema.claim_id", "schema.claim_type",
                               "schema.graph_c7_square", "schema.m", "schema.rank",
                               "schema.local_dimension", "schema.sites_all_49_vertices",
                               "claim.m_equals_11"],
                    "verifier_note": "Synthetic/schema-complete m=11 code certificate.",
                },
                "contract_expected": {"returncode": 1, "ok": False, "accepted": False, "status": "rejected", "failed_checks_nonempty": True},
                "evidence_fixtures": [
                    "fixtures/holes/hole_missing_data_m11_claim.json",
                    "fixtures/holes/hole_data_null_m11_claim.json",
                    "fixtures/holes/hole_data_empty_list_m11_claim.json",
                    "fixtures/holes/hole_data_string_m11_claim.json",
                    "fixtures/holes/hole_missing_data_control.json",
                ],
                "evidence_raw_outputs": [
                    "outputs/raw/hole_missing_data_m11_claim.json",
                    "outputs/raw/hole_data_null_m11_claim.json",
                    "outputs/raw/hole_data_empty_list_m11_claim.json",
                    "outputs/raw/hole_data_string_m11_claim.json",
                    "outputs/raw/hole_missing_data_control.json",
                ],
                "impact": "A zero-array, schema-invalid manifest is reported as an accepted m=11 POVM certificate with exit 0. Any automated scan accepting `accepted=true`/`status=verified_m11_code` would admit a false certificate.",
                "suggested_fix": "Add an unconditional schema check (e.g. chk.add('schema.data_object', isinstance(data, dict), type(data).__name__)) immediately after the other schema checks and before the gated data block; optionally also require path/sha256 keys there. Re-run this suite; the 5 hole probes should flip to rejected/exit 1 and full-run contract_ok should become true.",
                "fix_applied_by_w05": False,
                "fix_reason_not_applied": "Assignment forbids modifying checks/; reported to lead qd-pod6.",
            }
        ],
        "secondary_observations": [
            {
                "id": "W05-O1", "severity": "minor",
                "title": "Malformed `vectors` emits check name `vectors.shape_m_49_r` twice.",
                "evidence_fixtures": ["reject_vectors_wrong_shape", "reject_vectors_wrong_dtype"],
                "detail": "Line 1468 adds the initial shape check and line 1477 adds the same name again for an invalid shape/dtype. reject_vectors_wrong_shape captured failed_checks ['vectors.shape_m_49_r', 'vectors.shape_m_49_r'].",
            },
            {
                "id": "W05-O2", "severity": "minor",
                "title": "No dedicated `vectors.finite` check; NaN vectors are rejected via the Gram residual NaN comparison only.",
                "evidence_fixtures": ["reject_vectors_nan"],
                "detail": "Captured failed_checks ['gram.effects_equal_vectors_outer']. Rejection is currently correct.",
            },
            {
                "id": "W05-O3", "severity": "minor",
                "title": "effects shape/dtype failure short-circuits PSD, Gram, completeness and orthogonality; missing/non-square rho never emits the completeness check.",
                "evidence_fixtures": ["reject_rho_key_missing", "reject_rho_nonsquare_shape", "reject_rho_wrong_ndim",
                                      "reject_effects_wrong_site_axis", "reject_effects_wrong_m_axis",
                                      "reject_effects_wrong_rank_axis"],
                "detail": "These still reject (rc 1), but failed_checks is shorter than a fully diagnostic report; see exact lists in required_case_outcomes.",
            },
            {
                "id": "W05-O4", "severity": "info",
                "title": "Non-finite rho/effects are zero-filled by nan_to_num and downstream checks continue on the zeroed arrays.",
                "evidence_fixtures": ["reject_rho_nan", "reject_rho_posinf", "reject_effects_nan", "reject_effects_posinf"],
                "detail": "The *.finite failure already rejects; additional rho.trace_one, rho.numeric_rank_equals_rank and completeness failures are artifacts of zero-filling.",
            },
            {
                "id": "W05-O5", "severity": "info",
                "title": "claim_type and graph are normalized; several aliases are accepted.",
                "evidence_fixtures": ["control_claim_type_case_whitespace", "control_graph_alias_c7_caret_2"],
                "detail": "claim_type is strip().lower()-ed; graph accepts C7\u229eC7, C7\u229e\u00b2, C7\u229e2, C7^2, C7\u00d7C7, C7xC7, C7 strong C7 etc. Accepted as honest controls, not certificates.",
            },
            {
                "id": "W05-O6", "severity": "info",
                "title": "data.sha256 mismatch does not short-circuit array evaluation, but the manifest is correctly rejected.",
                "evidence_fixtures": ["reject_data_sha256_mismatch"],
                "detail": "Only data.sha256 fails; arrays are still loaded and otherwise pass.",
            },
            {
                "id": "W05-O7", "severity": "info",
                "title": "Arrays are looked up relative to the manifest directory with up to 8 ancestor fallbacks.",
                "evidence_fixtures": ["control_m10_classical"],
                "detail": "Our manifests use ../arrays/<name>.npz; no absolute paths are used. Integrity relies on data.sha256, which is checked before load.",
            },
        ],
        "required_case_outcomes": required_outcomes,
        "gap_probe_outcomes": gap_outcomes,
        "determinism": {
            "fixture_builder_byte_deterministic": True,
            "fixture_tree_files_hashed": 97,
            "fixture_hashes_run1_equals_run2": True,
            "full_run_results_json_sha256": artifacts["outputs/results.json"]["sha256"],
            "full_run_results_byte_deterministic_across_two_runs": True,
            "per_case_verifier_stderr_bytes_total": sum(c["actual"]["stderr_bytes"] for c in full["cases"]),
            "raw_stdout_files": 62,
            "raw_stderr_files": 62,
        },
        "reproduction": {
            "cwd": "runs/round1/pod6_audit/agents/qd-p6-w05",
            "env": {"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1"},
            "python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
            "commands": [
                "scripts/build_fixtures.py",
                "scripts/run_adversarial_suite.py   # full: exit 1 expected (5 contract defects)",
                "scripts/run_adversarial_suite.py --only-required   # required: exit 0, 57/57 conform",
                "scripts/make_submission.py",
            ],
        },
        "honesty_and_scope": [
            "No genuine passing m=11 POVM fixture is included: constructing one is the open alpha*(C7\u229e\u00b2) lower-bound problem. Positive controls are honest partial povm_control manifests only.",
            "The 51 required must-reject fixtures test manifest schema/array integrity and check plumbing, not a mathematical impossibility proof.",
            "No files outside runs/round1/pod6_audit/agents/qd-p6-w05/ were written; checks/ was not modified.",
            "Round-1 isolation: no Pod-1..5 Round-1 outputs were read.",
        ],
        "artifacts": artifacts,
    }

    out = AGENT_DIR / "submission.json"
    out.write_text(json.dumps(submission, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
                   encoding="utf-8")
    print(f"wrote {out}")
    print(f"submission sha256={sha256_file(out)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
