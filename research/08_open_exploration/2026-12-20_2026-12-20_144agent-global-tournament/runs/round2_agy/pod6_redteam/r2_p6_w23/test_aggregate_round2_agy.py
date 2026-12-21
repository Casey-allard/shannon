#!/opt/homebrew/opt/python@3.15/bin/python3
"""Synthetic dry-run test suite for aggregate_round2_agy.py.

Creates an isolated synthetic directory strictly inside this agent directory
(.dryrun_fixture/), exercises every collection branch and isolation guardrail
without reading any sibling pod outputs under runs/round2_agy/, writes verified
summary metrics to output.json, and removes .dryrun_fixture/ afterward.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGG = HERE / "aggregate_round2_agy.py"
FIXTURE_ROOT = HERE / ".dryrun_fixture" / "round2_agy"
OUTSIDE_SECRET = HERE / ".dryrun_fixture" / "outside_secret.json"


def _write_json(path: Path, obj: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _build_fixture() -> None:
    if (HERE / ".dryrun_fixture").exists():
        shutil.rmtree(HERE / ".dryrun_fixture")

    # Outside file targeted by an escaping symlink (MUST be ignored).
    _write_json(OUTSIDE_SECRET, {"agent": "ESCAPED", "pod": "pod1_transplant", "claim": "should never be read"})

    # 1. Pod 1: valid submission + candidate passing v8 sync rerun + high-severity Exclusion 1 & Bucket 29 flag
    p1 = FIXTURE_ROOT / "pod1_transplant" / "subteams" / "g1_global_positivity" / "r2_p1_w01"
    _write_text(p1 / "evaluate.py", "import cvxpy as cp\nprint('{}')\n")
    _write_json(p1 / "output.json", {"ok": True})
    _write_text(p1 / "README.md", "# Test agent\n")
    _write_json(
        p1 / "submission.json",
        {
            "agent": "r2_p1_w01",
            "pod": "pod1_transplant",
            "subteam": "g1_global_positivity",
            "claim": "Tests a Paulsen gamma_2 variant related to POD1C-FINITE-POSET-ANSATZ global extension.",
            "status": "conjecture",
            "is_candidate": True,
            "gate_passed": True,
            "scripts": ["evaluate.py"],
            "outputs": ["output.json"],
            "files": ["README.md"],
            "falsifier": "Check Cbar_7 sqcup K_1.",
            "closed_bucket_check": {
                "closest_buckets": [3],
                "why_not_closed": "Attempts to evade Hilbert collapse via asymmetric scaling.",
            },
        },
    )
    _write_json(
        p1 / "manifest.json",
        {
            "candidate_id": "SYN-CAND-001",
            "species": "species2",
            "claim": "Synthetic valid species2 candidate for aggregator dry-run.",
            "definitions": "Synthetic definition meeting minimum length requirement.",
            "source": {"pod": "pod1_transplant", "agent": "r2_p1_w01"},
            "script": "evaluate.py",
            "uses_sdp": True,
            "novelty": {
                "closest_buckets": [3],
                "why_not_any_closed_bucket": "Synthetic explanation long enough to pass the 40-char Gate v8 check.",
                "prior_art_queries": ["paulsen gamma2"],
            },
        },
    )
    _write_json(
        p1 / "gate_result.json",
        {
            "gate_version": "2026-12-20-v8",
            "python_executable": "/opt/homebrew/opt/python@3.15/bin/python3",
            "candidate_id": "SYN-CAND-001",
            "species": "species2",
            "passed": True,
            "failed_checks": [],
            "ast_audit": {"is_hardcoded": False, "imports_cvxpy": True},
            "checks": [{"id": "solver.clarabel_certified_receipt", "passed": True}],
            "raw_output": {
                "species": "species2",
                "values": {k: 2.0 for k in (
                    "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
                    "C9", "Cbar9", "C13", "Pet", "Petbar", "C5", "C7", "Cbar7",
                    "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
                )},
                "solver_receipt": {
                    "solver": "CLARABEL",
                    "status": "optimal",
                    "min_dual_eig": -1.2e-11,
                    "max_eq_residual": 3.5e-10,
                    "duality_gap": 4.0e-9,
                },
            },
        },
    )
    _write_json(
        p1 / "gate_result_sync_r2.json",
        {
            "gate_version": "2026-12-20-v8",
            "python_executable": "/opt/homebrew/opt/python@3.15/bin/python3",
            "candidate_id": "SYN-CAND-001",
            "species": "species2",
            "passed": True,
            "failed_checks": [],
            "ast_audit": {"is_hardcoded": False, "imports_cvxpy": True},
            "checks": [{"id": "solver.clarabel_certified_receipt", "passed": True}],
            "raw_output": {
                "species": "species2",
                "values": {k: 2.0 for k in (
                    "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
                    "C9", "Cbar9", "C13", "Pet", "Petbar", "C5", "C7", "Cbar7",
                    "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
                )},
                "solver_receipt": {
                    "solver": "CLARABEL",
                    "status": "optimal",
                    "min_dual_eig": -1.2e-11,
                    "max_eq_residual": 3.5e-10,
                    "duality_gap": 4.0e-9,
                },
            },
        },
    )

    # 2. Pod 2: self-run PASSED but sync rerun FAILED (mismatch + bad CLARABEL receipt) + retired p2_w11 killed (info)
    p2 = FIXTURE_ROOT / "pod2_vrana" / "r2_p2_w02"
    _write_text(p2 / "eval2.py", "print('{}')\n")
    _write_json(p2 / "out2.json", {"ok": False})
    _write_text(p2 / "README.md", "# Killed p2_w11 check\n")
    _write_json(
        p2 / "submission.json",
        {
            "agent": "r2_p2_w02",
            "pod": "pod2_vrana",
            "claim": "Confirms retired p2_w11 T_7(1.75) fails P_6 <= Kbar_3.",
            "status": "killed",
            "is_candidate": False,
            "gate_passed": True,
            "scripts": ["eval2.py"],
            "outputs": ["out2.json"],
            "files": ["README.md"],
            "falsifier": "Check P_6 = 3.266140 > 3.",
            "closed_bucket_check": {
                "closest_buckets": [37],
                "why_not_closed": "Killed as duplicate of Bucket 37 retired seat.",
            },
        },
    )
    _write_json(
        p2 / "manifest.json",
        {
            "candidate_id": "SYN-CAND-002",
            "species": "species1",
            "claim": "Synthetic species1 candidate failing sync rerun and CLARABEL receipt.",
            "definitions": "Synthetic definition meeting minimum length requirement.",
            "source": {"pod": "pod2_vrana", "agent": "r2_p2_w02"},
            "script": "eval2.py",
            "uses_sdp": True,
            "novelty": {
                "closest_buckets": [25],
                "why_not_any_closed_bucket": "Synthetic explanation long enough to pass the 40-char check.",
                "prior_art_queries": ["shearer"],
            },
        },
    )
    _write_json(
        p2 / "gate_result.json",
        {
            "gate_version": "2026-12-20-v8",
            "python_executable": "/opt/homebrew/opt/python@3.15/bin/python3",
            "candidate_id": "SYN-CAND-002",
            "species": "species1",
            "passed": True,
            "failed_checks": [],
            "ast_audit": {"is_hardcoded": False, "imports_cvxpy": True},
        },
    )
    _write_json(
        p2 / "gate_result_sync_r2.json",
        {
            "gate_version": "2026-12-20-v8",
            "python_executable": "/opt/homebrew/opt/python@3.14/bin/python3",
            "candidate_id": "SYN-CAND-002-WRONG",
            "species": "species1",
            "passed": False,
            "failed_checks": ["species1.c5_null_separation", "solver.clarabel_certified_receipt"],
            "ast_audit": {"is_hardcoded": True, "imports_cvxpy": True},
            "checks": [
                {"id": "species1.c5_control_present", "passed": True},
                {"id": "species1.c5_null_separation", "passed": False},
            ],
            "raw_output": {
                "species": "species1",
                "is_certified_all_coords": False,
                "assumes_irrational_integer_size": True,
                "solver_receipt": {
                    "solver": "SCS",
                    "status": "optimal",
                    "min_dual_eig": -1e-5,
                    "max_eq_residual": 1e-4,
                    "duality_gap": 1e-3,
                },
            },
        },
    )

    # 3. Pod 3: Exclusion 2 & Exclusion 3 candidates (high severity) + invalid bucket ID 99
    p3 = FIXTURE_ROOT / "pod3_globald" / "r2_p3_w03"
    _write_text(p3 / "script.py", "print('{}')\n")
    _write_json(p3 / "output.json", {"ok": True})
    _write_text(p3 / "README.md", "# Test\n")
    _write_json(
        p3 / "submission.json",
        {
            "agent": "r2_p3_w03",
            "pod": "pod3_globald",
            "claim": "Proposes T4-SHEARER-TC-1118 and single-vertex P_3^d local Lovasz-field Phi_I(x).",
            "status": "numerical",
            "is_candidate": True,
            "gate_passed": False,
            "scripts": ["script.py"],
            "outputs": ["output.json"],
            "files": ["README.md"],
            "falsifier": "Check k < d ceiling.",
            "closed_bucket_check": {
                "closest_buckets": [99],
                "why_not_closed": "Testing invalid bucket detection.",
            },
        },
    )

    # 4. Pod 4: Witness catalog with duplicate SHA-256 + Gate v8 counterexamples + record code
    p4 = FIXTURE_ROOT / "pod4_witness" / "r2_p4_w04"
    _write_text(p4 / "data" / "witness_d7_3686_copy1.txt", "0 0 0 0 0 0 0\n")
    _write_text(p4 / "data" / "witness_d7_3686_copy2.txt", "0 0 0 0 0 0 0\n")
    _write_json(
        p4 / "data" / "counterexample_C9_sq_18.json",
        {"graph": "C9_sq", "M": 18, "conflicts": 0, "all_verified_pass": True},
    )
    _write_json(
        p4 / "data" / "counterexample_Paley17.json",
        {"graph": "Paley17", "M": 17, "conflicts": 0},
    )
    _write_json(
        p4 / "data" / "pod4_witness_catalog.json",
        {"total_records_checked": 2, "verified_count": 2, "failed_count": 0, "all_verified_pass": True},
    )
    _write_text(p4 / "script.py", "print('{}')\n")
    _write_json(p4 / "output.json", {"ok": True})
    _write_text(p4 / "README.md", "# Pod 4 fixture\n")
    _write_json(
        p4 / "submission.json",
        {
            "agent": "r2_p4_w04",
            "pod": "pod4_witness",
            "claim": "Verified C9_sq M=18 and Paley17 counterexamples.",
            "status": "computer-assisted (exact arithmetic)",
            "is_candidate": False,
            "gate_passed": False,
            "scripts": ["script.py"],
            "outputs": ["output.json"],
            "files": ["README.md"],
            "falsifier": "Re-verify zero edge conflicts.",
            "closed_bucket_check": {
                "closest_buckets": [37],
                "why_not_closed": "Counterexample witness library for Gate v8.",
            },
        },
    )

    # 5. Pod 5: one clean Lean file + one dirty Lean file (real sorry, comment sorry ignored) + JSON & text logs
    p5 = FIXTURE_ROOT / "pod5_lean" / "staging"
    _write_text(
        p5 / "CleanMod.lean",
        "-- sorry in a comment should NOT trigger\ntheorem clean_ok : True := by trivial\n#print axioms clean_ok\n",
    )
    _write_text(
        p5 / "DirtyMod.lean",
        "theorem bad_thm : True := by\n  sorry\n",
    )
    _write_json(
        FIXTURE_ROOT / "pod5_lean" / "lean_audit_report.json",
        {
            "lean_version": "4.32.2",
            "standalone_passed": 1,
            "standalone_total": 2,
            "unique_kernel_axioms": ["Classical.choice", "Quot.sound", "propext"],
        },
    )
    _write_text(
        FIXTURE_ROOT / "pod5_lean" / "lean_compile.log",
        "'clean_ok' depends on axioms: [propext, Classical.choice]\nDirtyMod.lean:2:2: warning: declaration uses 'sorry'\n",
    )

    # 6. Escaping symlink inside pod1 (MUST be skipped by _safe_walk_files)
    escaped_link = FIXTURE_ROOT / "pod1_transplant" / "escaped_submission"
    escaped_link.mkdir(parents=True, exist_ok=True)
    os.symlink(OUTSIDE_SECRET, escaped_link / "submission.json")


def _run_agg(extra_args: list[str]) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run(
        [sys.executable, "-B", "-W", "error", str(AGG), *extra_args],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def main() -> int:
    _build_fixture()
    checks: list[dict] = []

    def check(name: str, ok: bool, detail: object = None) -> None:
        checks.append({"check": name, "passed": bool(ok), "detail": detail})

    try:
        # Test 1: main dry-run against synthetic round2_agy
        proc = _run_agg(["--round-dir", str(FIXTURE_ROOT), "--dry-run", "--print-json"])
        check("dry_run_exit_zero", proc.returncode == 0, {"rc": proc.returncode, "stderr": proc.stderr[:300]})
        report = json.loads(proc.stdout)
        s = report["summary"]

        check("escaping_symlink_ignored", all(sub.get("agent") != "ESCAPED" for sub in report["submissions"]))
        check("submissions_total_4", s["submissions_total"] == 4, s["submissions_total"])
        check("pod1_subteam_counted", s["pod1_subteam_counts"].get("g1_global_positivity") == 1, s["pod1_subteam_counts"])
        check("sync_gates_collected_2", s["gate_result_sync_r2_total"] == 2, s["gate_result_sync_r2_total"])
        check("eligible_v8_sync_passers_1", s["eligible_v8_sync_passers"] == 1, s["eligible_v8_sync_passers"])
        check("eligible_id_is_SYN_CAND_001", [e["candidate_id"] for e in report["eligible_v8_sync_passers"]] == ["SYN-CAND-001"])
        check("self_vs_sync_mismatch_1", s["self_vs_sync_mismatches"] == 1, s["self_vs_sync_mismatches"])
        check("sync_gate_cid_mismatch_caught", any(i["kind"] == "sync_gate_candidate_id_mismatch" for i in report["contract_issues"]))

        # Lean checks
        check("lean_files_total_2", s["lean_files_total"] == 2, s["lean_files_total"])
        check("lean_staging_2", s["lean_staging_files"] == 2, s["lean_staging_files"])
        check("lean_static_failures_1", s["lean_static_failures"] == 1, [f["path"] for f in report["lean"]["static_failures"]])
        check("lean_clean_comment_sorry_ignored", any("CleanMod.lean" in f["path"] and f["clean_static"] for f in report["lean"]["files"]))
        check("lean_audit_logs_2", s["lean_audit_logs_total"] == 2, s["lean_audit_logs_total"])
        check("lean_axioms_captured", set(s["lean_unique_axioms"]) == {"Classical.choice", "Quot.sound", "propext"}, s["lean_unique_axioms"])

        # Pod 4 witness checks
        p4cat = report["pod4_witness_catalog"]
        check("pod4_duplicate_sha_detected", len(p4cat["duplicate_sha256_groups"]) == 1, p4cat["duplicate_sha256_groups"])
        check("pod4_c9_sq_tagged", "C9_sq" in p4cat["counterexample_coverage"], list(p4cat["counterexample_coverage"]))
        check("pod4_paley17_tagged", "Paley17" in p4cat["counterexample_coverage"], list(p4cat["counterexample_coverage"]))
        check("pod4_record_d7_3686_tagged", any(r["dim"] == 7 and r["M"] == 3686 for r in p4cat["record_code_hits"]), p4cat["record_code_hits"])
        check("pod4_catalog_json_found", p4cat["catalog_json_count"] == 1, p4cat["catalog_json_count"])

        # Exclusion / duplicate flags
        high_rules = {f["rule"] for f in report["exclusion_audit"]["high_severity_flags"]}
        info_rules = {f["rule"] for f in report["exclusion_audit"]["info_flags"]}
        check("flag_bucket29_high", "BUCKET_29" in high_rules, sorted(high_rules))
        check("flag_exclusion1_high", "EXCLUSION_1_POD1C_GLOBAL" in high_rules, sorted(high_rules))
        check("flag_exclusion2_high", "EXCLUSION_2_SHEARER_TC_1118" in high_rules, sorted(high_rules))
        check("flag_exclusion3_high", "EXCLUSION_3_P3D_LOCAL_PHI" in high_rules, sorted(high_rules))
        check("flag_retired_p2_w11_info_only", "RETIRED_P2_W11" in info_rules and "RETIRED_P2_W11" not in high_rules, {"high": sorted(high_rules), "info": sorted(info_rules)})
        check("invalid_bucket_99_caught", any(i["kind"] == "submission_contract" and i.get("invalid_buckets") == [99] for i in report["contract_issues"]))

        # Test 2: --strict returns exit code 1 when high-severity flags/issues exist
        strict_proc = _run_agg(["--round-dir", str(FIXTURE_ROOT), "--dry-run", "--strict"])
        check("strict_mode_exits_1", strict_proc.returncode == 1, strict_proc.returncode)

        # Test 3: guardrail refuses protected runs/round2 path
        guard_proc = _run_agg(["--round-dir", "/tmp/runs/round2", "--dry-run"])
        check("refuses_protected_round2", guard_proc.returncode != 0 and "protected" in guard_proc.stderr.lower(), {"rc": guard_proc.returncode, "stderr": guard_proc.stderr.strip()})

        # Test 4: guardrail refuses non-round2_agy directory without --allow-custom-root
        custom_dir = HERE / ".dryrun_fixture" / "wrong_name"
        custom_dir.mkdir(parents=True, exist_ok=True)
        name_proc = _run_agg(["--round-dir", str(custom_dir), "--dry-run"])
        check("refuses_wrong_root_name", name_proc.returncode != 0, {"rc": name_proc.returncode, "stderr": name_proc.stderr.strip()})

        # Test 5: markdown rendering via --md-out and --json-out
        tmp_json = HERE / ".dryrun_fixture" / "agg_out.json"
        tmp_md = HERE / ".dryrun_fixture" / "agg_out.md"
        write_proc = _run_agg(["--round-dir", str(FIXTURE_ROOT), "--json-out", str(tmp_json), "--md-out", str(tmp_md)])
        check("json_and_md_written", write_proc.returncode == 0 and tmp_json.is_file() and tmp_md.is_file())
        md_text = tmp_md.read_text(encoding="utf-8") if tmp_md.is_file() else ""
        check("md_contains_expected_sections", "p6_r2_lead" in md_text and "SYN-CAND-001" in md_text and "EXCLUSION_1_POD1C_GLOBAL" in md_text)

        passed_count = sum(1 for c in checks if c["passed"])
        result = {
            "agent": "r2_p6_w23",
            "script": "aggregate_round2_agy.py",
            "test_harness": "test_aggregate_round2_agy.py",
            "python_executable": sys.executable,
            "python_version": sys.version,
            "mode": "synthetic_dry_run_fixture_no_sibling_pod_reads",
            "checks_passed": passed_count,
            "checks_total": len(checks),
            "all_passed": passed_count == len(checks),
            "checks": checks,
            "fixture_summary": s,
        }
        (HERE / "output.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({"checks_passed": passed_count, "checks_total": len(checks), "all_passed": result["all_passed"]}, indent=2))
        return 0 if result["all_passed"] else 1
    finally:
        if (HERE / ".dryrun_fixture").exists():
            shutil.rmtree(HERE / ".dryrun_fixture")


if __name__ == "__main__":
    raise SystemExit(main())
