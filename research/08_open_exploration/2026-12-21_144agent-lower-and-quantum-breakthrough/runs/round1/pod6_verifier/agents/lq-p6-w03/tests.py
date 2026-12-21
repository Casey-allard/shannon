#!/usr/bin/env python3
"""Deterministic self-tests for the CLARABEL-only degree-4 NPA manifest
verifier prototype (task lq-p6-w03).

Runs `verify_npa_manifest.verify_manifest_file` on every synthetic fixture in
`fixtures/` and asserts the expected verdict and required reason codes.  Also
exercises the CLI exit codes (0 = pass, 1 = fail) in clean subprocesses.

Run:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error tests.py

Writes results/test_results.json.  Exit 0 iff every expectation holds.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURES = HERE / "fixtures"
RESULTS = HERE / "results"
sys.path.insert(0, str(HERE))

import verify_npa_manifest as V  # noqa: E402

# fixture -> (expected ok, reason codes that MUST be present)
EXPECTED: dict[str, tuple[bool, list[str]]] = {
    # positive fixtures
    "toy_good_upper": (True, []),
    "toy_good_relaxation_upper": (True, []),
    "toy_good_lower": (True, []),
    # solver discipline
    "bad_solver_scs": (False, ["solver_scs_only_rejected", "solver_not_clarabel"]),
    "bad_solver_mixed_name": (False, ["solver_scs_only_rejected", "solver_not_clarabel"]),
    "bad_solver_status": (False, ["solver_status_invalid"]),
    # degree / basis / block metadata
    "bad_degree3": (False, ["degree_invalid"]),
    "bad_missing_localizer": (False, ["localizer_basis_missing"]),
    "bad_missing_moment_basis": (False, ["moment_basis_missing"]),
    "bad_missing_moment_block": (False, ["block_role_missing"]),
    # numeric certificate failures
    "bad_nonpsd_dual": (False, ["dual_psd_violation"]),
    "bad_nonpsd_primal": (False, ["primal_psd_violation"]),
    "bad_inconsistent_equalities": (False, ["primal_equality_violation"]),
    "bad_stationarity": (False, ["dual_stationarity_violation"]),
    "bad_asymmetric_dual": (False, ["asymmetric_dual_block"]),
    # receipt tampering
    "bad_objective_tamper": (False, ["receipt_mismatch"]),
    "bad_receipt_eig_tamper": (False, ["receipt_mismatch"]),
    "bad_dual_receipt_tamper": (False, ["receipt_mismatch"]),
    "bad_margin_tamper": (False, ["receipt_mismatch"]),
    "bad_bound_tamper": (False, ["receipt_mismatch"]),
    # direction / claim logic
    "bad_certificate_direction": (False, ["certificate_direction_mismatch"]),
    "bad_model_direction": (False, ["claim_direction_inconsistent_with_model"]),
    "bad_relation_direction": (False, ["direction_relation_mismatch"]),
    "bad_claim_unmet": (False, ["claim_not_certified"]),
    "bad_required_margin": (False, ["claim_not_certified"]),
    # file integrity / loading
    "bad_hash_mismatch": (False, ["hash_mismatch"]),
    "bad_unsafe_path": (False, ["unsafe_path"]),
    "bad_missing_array": (False, ["array_missing"]),
    "bad_nonfinite": (False, ["nonfinite_value"]),
}

CLI_CHECKS = {
    "toy_good_upper": 0,
    "toy_good_lower": 0,
    "toy_good_relaxation_upper": 0,
    "bad_solver_scs": 1,
    "bad_nonpsd_dual": 1,
    "bad_claim_unmet": 1,
}


def run_all_tests() -> dict:
    failures: list[str] = []
    entries: list[dict] = []
    present = sorted(p.name for p in FIXTURES.iterdir() if p.is_dir()) if FIXTURES.is_dir() else []
    missing_fixtures = sorted(set(EXPECTED) - set(present))
    extra_fixtures = sorted(set(present) - set(EXPECTED))
    if missing_fixtures:
        failures.append(f"missing fixtures: {missing_fixtures} (run make_fixtures.py first)")
    if extra_fixtures:
        failures.append(f"unexpected fixtures without expectations: {extra_fixtures}")

    for name in sorted(EXPECTED):
        exp_ok, required_codes = EXPECTED[name]
        mp = FIXTURES / name / "manifest.json"
        if not mp.is_file():
            entries.append({"fixture": name, "pass": False, "error": "manifest missing"})
            continue
        report = V.verify_manifest_file(mp)
        codes = sorted({r["code"] for r in report["reasons"]})
        checks = []
        ok_verdict = report["ok"] is exp_ok and report["verdict"] == ("pass" if exp_ok else "fail")
        checks.append({"check": "verdict", "pass": ok_verdict,
                       "detail": f"expected ok={exp_ok}, got ok={report['ok']} ({report['verdict']})"})
        for code in required_codes:
            c_ok = code in codes
            checks.append({"check": f"reason:{code}", "pass": c_ok,
                           "detail": "present" if c_ok else f"missing; actual codes={codes}"})
        if exp_ok:
            no_reasons = len(report["reasons"]) == 0
            checks.append({"check": "no_reasons_on_pass", "pass": no_reasons,
                           "detail": f"reasons={codes}"})
        # report must be JSON-serialisable
        try:
            json.dumps(report, sort_keys=True)
            serial_ok = True
        except Exception as exc:  # pragma: no cover
            serial_ok = False
            checks.append({"check": "json_serialisable", "pass": False, "detail": str(exc)})
        if serial_ok:
            checks.append({"check": "json_serialisable", "pass": True, "detail": ""})
        passed = all(c["pass"] for c in checks)
        if not passed:
            failures.append(f"{name}: " + "; ".join(c["detail"] for c in checks if not c["pass"]))
        cert = report.get("certified", {})
        entries.append({
            "fixture": name,
            "expected_ok": exp_ok,
            "actual_ok": report["ok"],
            "verdict": report["verdict"],
            "reason_codes": codes,
            "certified_bound": cert.get("certified_bound"),
            "margin_to_claim": cert.get("margin_to_claim"),
            "checks": checks,
            "pass": passed,
        })

    # ---- CLI subprocess checks -------------------------------------------
    cli_results: list[dict] = []
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for name, expected_rc in CLI_CHECKS.items():
        mp = FIXTURES / name / "manifest.json"
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(HERE / "verify_npa_manifest.py"), str(mp)],
            capture_output=True, text=True, env=env, cwd=str(HERE), timeout=120,
        )
        ok = proc.returncode == expected_rc
        want_word = "PASS" if expected_rc == 0 else "FAIL"
        word_ok = want_word in proc.stdout
        if not (ok and word_ok):
            failures.append(f"cli {name}: rc={proc.returncode} expected {expected_rc}; stdout={proc.stdout!r} stderr={proc.stderr!r}")
        cli_results.append({
            "fixture": name, "expected_rc": expected_rc, "returncode": proc.returncode,
            "stdout": proc.stdout.strip(), "stderr": proc.stderr.strip()[:500],
            "pass": bool(ok and word_ok),
        })

    summary = {
        "total_fixtures": len(EXPECTED),
        "fixtures_passed": sum(1 for e in entries if e.get("pass")),
        "cli_checks": len(cli_results),
        "cli_passed": sum(1 for e in cli_results if e["pass"]),
        "failures": failures,
        "all_pass": len(failures) == 0,
        "thresholds": V.DEFAULT_TOLERANCES,
        "fixtures": entries,
        "cli": cli_results,
    }
    return summary


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    summary = run_all_tests()
    (RESULTS / "test_results.json").write_text(json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8")
    for e in summary["fixtures"]:
        status = "OK  " if e.get("pass") else "FAIL"
        print(f"[{status}] {e['fixture']:30s} ok={e.get('actual_ok')} codes={e.get('reason_codes')}")
    for c in summary["cli"]:
        print(f"[{'OK  ' if c['pass'] else 'FAIL'}] cli {c['fixture']:30s} rc={c['returncode']} :: {c['stdout']}")
    print(f"\nfixtures {summary['fixtures_passed']}/{summary['total_fixtures']} pass; "
          f"CLI {summary['cli_passed']}/{summary['cli_checks']} pass; all_pass={summary['all_pass']}")
    if summary["failures"]:
        print("FAILURES:")
        for f in summary["failures"]:
            print("  -", f)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
