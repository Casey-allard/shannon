#!/usr/bin/env python3
"""Run every rational-Farkas fixture through the shared verifier and compare
actual ok/accepted with the expected labels.

The authoritative verifier is ``<campaign_root>/checks/verify_rational_farkas.py``
(v1.0.0).  This runner is read-only with respect to checks/: it invokes the CLI
as a subprocess and records the raw JSON reports.

Exit codes:
  0  verifier present and every fixture matched expected_ok/expected_accepted
     (and every expected failed-check substring matched)
  1  verifier present and at least one fixture mismatched
  2  unexpected environment / IO problem
  3  verifier absent and --require-verifier was passed (otherwise 0 with
     status "pending_verifier")

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_fixtures.py
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORKDIR = HERE.parent
CAMPAIGN_ROOT = WORKDIR.parents[4]
DEFAULT_VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_rational_farkas.py"
DEFAULT_EXPECTED = WORKDIR / "expected" / "expected_results.json"
DEFAULT_OUT = WORKDIR / "outputs" / "runner_report.json"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def child_env() -> dict:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def run_json(cmd: list, cwd: Path):
    proc = subprocess.run(cmd, cwd=str(cwd), env=child_env(),
                          capture_output=True, text=True)
    parsed = None
    try:
        parsed = json.loads(proc.stdout)
    except (ValueError, TypeError):
        parsed = None
    return {
        "returncode": proc.returncode,
        "stdout_sha256": hashlib.sha256(proc.stdout.encode("utf-8")).hexdigest(),
        "stderr_sha256": hashlib.sha256(proc.stderr.encode("utf-8")).hexdigest(),
        "stderr_tail": proc.stderr[-2000:],
        "parsed": parsed,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verifier", default=str(DEFAULT_VERIFIER))
    ap.add_argument("--expected", default=str(DEFAULT_EXPECTED))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--require-verifier", action="store_true")
    ap.add_argument("--skip-selftest", action="store_true")
    ap.add_argument("--oracle", default=str(HERE / "independent_oracle.py"),
                    help="optional independent oracle script; skipped if missing")
    ap.add_argument("--no-oracle", action="store_true")
    args = ap.parse_args(argv)

    verifier = Path(args.verifier)
    expected_path = Path(args.expected)
    out_path = Path(args.out)

    if not expected_path.is_file():
        print(f"ERROR: missing expected results {expected_path}", file=sys.stderr)
        return 2
    expected = json.loads(expected_path.read_text(encoding="utf-8"))
    entries = expected["fixtures"]

    report = {
        "tool": "qd-p6-w20/run_fixtures.py",
        "verifier_path": str(verifier),
        "verifier_present": verifier.is_file(),
        "expected_path": str(expected_path),
        "expected_count": len(entries),
    }

    if not verifier.is_file():
        report["status"] = "pending_verifier"
        report["verifier_absent_reason"] = "checks/verify_rational_farkas.py not present"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n",
                            encoding="utf-8")
        print(json.dumps(report, sort_keys=True))
        if args.require_verifier:
            return 3
        return 0

    report["verifier_sha256"] = sha256_file(verifier)
    env = child_env()
    py = sys.executable
    # -- schema version ---
    schema_run = run_json([py, "-B", "-W", "error", str(verifier), "--schema"],
                          cwd=CAMPAIGN_ROOT)
    schema = schema_run.get("parsed") or {}
    report["verifier_schema"] = {
        "returncode": schema_run["returncode"],
        "tool": schema.get("tool"),
        "version": schema.get("version"),
        "stdout_sha256": schema_run["stdout_sha256"],
    }
    # --- verifier selftest ---
    if not args.skip_selftest:
        st_run = run_json([py, "-B", "-W", "error", str(verifier), "--selftest"],
                          cwd=CAMPAIGN_ROOT)
        st = (st_run.get("parsed") or {}).get("selftest") or {}
        report["verifier_selftest"] = {
            "returncode": st_run["returncode"],
            "ok": bool(st.get("ok")),
            "passed": st.get("passed"),
            "total": st.get("total"),
            "failed": st.get("failed"),
        }

    results = []
    matched = 0
    for ent in entries:
        fixture_path = WORKDIR / ent["file"]
        record = {
            "fixture_id": ent["fixture_id"],
            "file": ent["file"],
            "expected_ok": ent["expected_ok"],
            "expected_accepted": ent["expected_accepted"],
            "expected_verdict": ent["expected_verdict"],
            "expected_failed_check_contains": ent["expected_failed_check_contains"],
        }
        if not fixture_path.is_file():
            record.update({"error": "missing fixture file", "matched": False})
            results.append(record)
            continue
        run = run_json([py, "-B", "-W", "error", str(verifier),
                        "--manifest", str(fixture_path)], cwd=CAMPAIGN_ROOT)
        parsed = run.get("parsed")
        res0 = None
        if isinstance(parsed, dict):
            rlist = parsed.get("results")
            if isinstance(rlist, list) and rlist:
                res0 = rlist[0]
        if isinstance(res0, dict):
            actual_ok = bool(res0.get("ok"))
            actual_accepted = bool(res0.get("accepted"))
            failed_checks = list(res0.get("failed_checks") or [])
            record["actual_ok"] = actual_ok
            record["actual_accepted"] = actual_accepted
            record["failed_checks"] = failed_checks
        else:
            actual_ok = False
            actual_accepted = False
            failed_checks = []
            record["actual_ok"] = actual_ok
            record["actual_accepted"] = actual_accepted
            record["failed_checks"] = failed_checks
            record["parse_error"] = True
        record["returncode"] = run["returncode"]
        record["stdout_sha256"] = run["stdout_sha256"]
        record["stderr_tail"] = run["stderr_tail"] if run["returncode"] != 0 else ""
        verdict_match = (actual_ok == ent["expected_ok"]
                         and actual_accepted == ent["expected_accepted"])
        missing_expected_checks = [
            sub for sub in ent["expected_failed_check_contains"]
            if not any(sub in fc or fc in sub for fc in failed_checks)
        ]
        record["failed_check_expectations_matched"] = not missing_expected_checks
        record["missing_expected_failed_checks"] = missing_expected_checks
        ok_all = verdict_match and not missing_expected_checks
        record["matched"] = ok_all
        if ok_all:
            matched += 1
        results.append(record)

    report["results"] = results
    report["summary"] = {
        "total": len(results),
        "matched": matched,
        "mismatched": len(results) - matched,
        "actual_accepted_count": sum(1 for r in results if r.get("actual_accepted")),
        "actual_ok_count": sum(1 for r in results if r.get("actual_ok")),
    }
    # --- optional independent oracle cross-check ---
    oracle_path = Path(args.oracle)
    if not args.no_oracle and oracle_path.is_file():
        orun = run_json([py, "-B", "-W", "error", str(oracle_path),
                         "--expected", str(expected_path)], cwd=WORKDIR)
        op = orun.get("parsed")
        report["independent_oracle"] = {
            "script": str(oracle_path),
            "returncode": orun["returncode"],
            "stdout_sha256": orun["stdout_sha256"],
            "summary": (op or {}).get("summary"),
            "agrees_with_verifier": (
                bool(op and op.get("ok"))
                and (op.get("summary") or {}).get("matched") == len(entries)
            ),
        }

    report["all_matched"] = matched == len(results)
    report["status"] = "pass" if report["all_matched"] else "mismatch"
    report["ok"] = report["all_matched"]

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, sort_keys=True, indent=2,
                                   allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": report["status"],
        "all_matched": report["all_matched"],
        "summary": report["summary"],
        "verifier_selftest": report.get("verifier_selftest"),
        "independent_oracle": report.get("independent_oracle"),
        "out": str(out_path),
    }, sort_keys=True))
    return 0 if report["all_matched"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
