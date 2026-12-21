#!/usr/bin/env python3
"""Run the qd-p6-w09 adversarial fixture suite against a verifier.

Targets
-------
  cli        run checks/verify_rational_farkas.py --manifest <fixture> once per
             fixture in a fresh pinned-Python subprocess and compare its
             'accepted' verdict with mathematical ground truth in
             expected_results.json.
  reference  run the independent exact-arithmetic reference semantics in
             rf_fixture_lib.py (correct exact PSD, same documented schema).
  auto       use cli if the verifier file exists, else reference.

An "anomaly" is a verdict mismatch:
  * accepted_tampered : expected reject, verifier accepted (soundness failure)
  * rejected_valid    : expected accept, verifier rejected (completeness failure)
  * other             : inconsistent ok/accepted/exit-code

Exit codes: 0 all fixtures match; 1 any mismatch/anomaly; 2 usage/target error.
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
ROOT = HERE.parent
CAMPAIGN = ROOT.parents[4]
DEFAULT_VERIFIER = CAMPAIGN / "checks" / "verify_rational_farkas.py"
PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TARGET_VERSION = "1.0.1"
TARGET_SHA256 = "37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232"
sys.path.insert(0, str(HERE))


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_expected():
    return json.loads((ROOT / "expected_results.json").read_text(encoding="utf-8"))


def run_reference(fixture_path):
    import rf_fixture_lib as rf
    res = rf.verify_manifest_file_exact(fixture_path)
    return {
        "accepted": bool(res["accepted"]),
        "ok": bool(res["ok"]),
        "exit_code": 0 if res["ok"] else 1,
        "failed_checks": list(res.get("failures", [])),
        "detail": "; ".join(res.get("failures", []))[:500],
        "stderr": "",
    }


def run_cli(verifier, fixture_path, timeout=120):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [PYTHON, "-B", "-W", "error", str(verifier), "--manifest", str(fixture_path)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout,
                              env=env, cwd=str(CAMPAIGN))
    except subprocess.TimeoutExpired:
        return {"accepted": False, "ok": False, "exit_code": None,
                "failed_checks": ["runner.timeout"], "detail": "timeout", "stderr": ""}
    try:
        report = json.loads(proc.stdout)
        results = report.get("results", [])
        if results:
            r0 = results[0]
            accepted = bool(r0.get("accepted"))
            ok = bool(r0.get("ok"))
            failed = list(r0.get("failed_checks", []))
            # compact detail: first failing check details
            details = [f"{c.get('name')}: {c.get('detail')}"
                       for c in r0.get("checks", []) if not c.get("ok")]
            detail = " | ".join(details)[:900]
        else:
            accepted = False
            ok = False
            failed = ["runner.no_results"]
            detail = json.dumps(report)[:500]
    except Exception as exc:
        accepted = False
        ok = False
        failed = ["runner.unparseable_cli_output"]
        detail = f"{type(exc).__name__}: {exc}; stdout={proc.stdout[:300]!r}"
    return {
        "accepted": accepted,
        "ok": ok,
        "exit_code": proc.returncode,
        "failed_checks": failed,
        "detail": detail,
        "stderr": proc.stderr[-500:],
    }


def classify(entry, actual):
    expected_accept = entry["expected"] == "accept"
    got_accept = bool(actual["accepted"])
    if expected_accept == got_accept:
        # Consistency of accepted/ok/exit code.
        if got_accept and (not actual["ok"] or actual["exit_code"] != 0):
            return "other"
        if not got_accept and (actual["ok"] or actual["exit_code"] == 0):
            return "other"
        return None
    if got_accept and not expected_accept:
        return "accepted_tampered"
    if expected_accept and not got_accept:
        return "rejected_valid"
    return "other"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", choices=["cli", "reference", "auto"], default="auto")
    ap.add_argument("--verifier", default=str(DEFAULT_VERIFIER))
    ap.add_argument("--json-out", default=None)
    ap.add_argument("--only", action="append", default=[])
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    exp = load_expected()
    fixtures = exp["fixtures"]
    if args.only:
        fixtures = [e for e in fixtures if any(s in e["id"] for s in args.only)]
    verifier = Path(args.verifier)
    target = args.target
    if target == "auto":
        target = "cli" if verifier.exists() else "reference"
    if target == "cli" and not verifier.exists():
        print(f"ERROR: verifier CLI not found: {verifier}", file=sys.stderr)
        return 2

    meta = {"runner": "run_fixtures.py", "target": target,
            "expectations": "expected_results.json",
            "expected_total": len(fixtures), "campaign_root": str(CAMPAIGN)}
    if target == "cli":
        meta["verifier"] = str(verifier)
        meta["verifier_sha256"] = sha256_file(verifier)
        meta["verifier_sha256_matches_pinned_v101"] = (meta["verifier_sha256"] == TARGET_SHA256)
        env = dict(os.environ); env["CUDA_VISIBLE_DEVICES"] = ""; env["PYTHONDONTWRITEBYTECODE"] = "1"
        try:
            sp = subprocess.run([PYTHON, "-B", "-W", "error", str(verifier), "--schema"],
                                capture_output=True, text=True, timeout=30, env=env)
            sd = json.loads(sp.stdout)
            meta["verifier_version"] = sd.get("version")
        except Exception as exc:
            meta["verifier_version"] = None
            meta["schema_error"] = str(exc)

    results = []
    anomalies = []
    for i, entry in enumerate(fixtures, 1):
        fpath = ROOT / entry["file"]
        sha_ok = fpath.exists() and sha256_file(fpath) == entry["sha256"]
        if not sha_ok:
            actual = {"accepted": False, "ok": False, "exit_code": None,
                      "failed_checks": ["runner.fixture_sha_mismatch"],
                      "detail": "fixture file missing or edited after generation", "stderr": ""}
        elif target == "cli":
            actual = run_cli(verifier, fpath)
        else:
            actual = run_reference(fpath)
        kind = "other" if not sha_ok else classify(entry, actual)
        rec = {
            "id": entry["id"],
            "file": entry["file"],
            "expected": entry["expected"],
            "category": entry["category"],
            "actual_accepted": bool(actual["accepted"]),
            "actual_ok": bool(actual["ok"]),
            "exit_code": actual["exit_code"],
            "failed_checks": actual["failed_checks"],
            "detail": actual["detail"],
            "anomaly": kind,
            "passed": kind is None,
        }
        results.append(rec)
        if kind is not None:
            anomalies.append(rec)
            if not args.quiet:
                print(f"FAIL [{kind:17s}] {entry['id']}: expected {entry['expected']}, "
                      f"accepted={rec['actual_accepted']} ok={rec['actual_ok']} rc={rec['exit_code']}")
                if rec["failed_checks"]:
                    print(f"      failed_checks={rec['failed_checks'][:6]}")
                if rec["detail"]:
                    print(f"      detail={rec['detail'][:300]}")
        elif not args.quiet and i % 25 == 0:
            print(f"  ... {i}/{len(fixtures)} checked")

    passed = sum(1 for r in results if r["passed"])
    out = {
        "meta": meta,
        "counts": {
            "total": len(results),
            "passed": passed,
            "failed": len(results) - passed,
            "expected_accept": sum(1 for e in fixtures if e["expected"] == "accept"),
            "expected_reject": sum(1 for e in fixtures if e["expected"] == "reject"),
            "accepted_tampered": sum(1 for a in anomalies if a["anomaly"] == "accepted_tampered"),
            "rejected_valid": sum(1 for a in anomalies if a["anomaly"] == "rejected_valid"),
            "other": sum(1 for a in anomalies if a["anomaly"] == "other"),
        },
        "anomalies": anomalies,
        "results": results,
    }
    out_path = Path(args.json_out) if args.json_out else (
        ROOT / ("actual_cli_results.json" if target == "cli" else "actual_reference_results.json"))
    out_path.write_text(json.dumps(out, sort_keys=True, indent=2, ensure_ascii=True,
                                   allow_nan=False) + "\n", encoding="utf-8")
    c = out["counts"]
    print(f"target={target} checked={c['total']} passed={c['passed']} failed={c['failed']} "
          f"(accepted_tampered={c['accepted_tampered']}, rejected_valid={c['rejected_valid']}, "
          f"other={c['other']}); report={out_path}")
    if target == "cli":
        print(f"verifier_version={meta.get('verifier_version')} "
              f"sha256_matches_pinned_v101={meta.get('verifier_sha256_matches_pinned_v101')}")
    return 0 if not anomalies else 1


if __name__ == "__main__":
    raise SystemExit(main())
