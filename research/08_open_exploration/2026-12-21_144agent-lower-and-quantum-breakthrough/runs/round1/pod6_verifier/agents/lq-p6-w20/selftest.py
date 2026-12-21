#!/usr/bin/env python3
"""Deterministic selftest for the w20 synthetic receipt fixtures.

For every entry in fixtures/index.json it runs check_receipt.py in a clean
subprocess (exact Python, -B -W error, CUDA_VISIBLE_DEVICES="") and checks:
  * exit code 0 for expected-accepted, 1 for expected-rejected;
  * result.accepted equals the expected boolean;
  * every expected reason code is present;
  * the good fixture's primal and dual objectives match the analytic optimum 18.

It also runs one extra in-memory-style hash tamper test via a temporary
directory under results/ (removed afterwards).

Writes results/selftest_report.json. Exit code 0 iff all tests pass.
"""
from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHECKER = HERE / "check_receipt.py"
FIXTURES_DIR = HERE / "fixtures"
RESULTS_DIR = HERE / "results"
ANALYTIC_OPTIMUM = 18.0
OPTIMUM_TOL = 1e-6


def run_checker(manifest_path: Path):
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env.setdefault("OMP_NUM_THREADS", "1")
    env.setdefault("MKL_NUM_THREADS", "1")
    env.setdefault("NUMEXPR_NUM_THREADS", "1")
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(CHECKER), str(manifest_path), "--json"],
        capture_output=True,
        text=True,
        env=env,
        timeout=180,
    )
    try:
        parsed = json.loads(proc.stdout)
    except Exception:
        parsed = None
    return {
        "returncode": proc.returncode,
        "result": parsed,
        "stdout_tail": proc.stdout[-2000:],
        "stderr_tail": proc.stderr[-2000:],
    }


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    index = json.loads((FIXTURES_DIR / "index.json").read_text(encoding="utf-8"))
    report = {
        "schema": "lq-p6-w20/selftest/v0.1",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python": sys.version.split()[0],
        "python_executable": sys.executable,
        "checker": str(CHECKER),
        "fixture_results": [],
        "extra_checks": [],
        "all_pass": True,
    }

    for entry in index["fixtures"]:
        path = FIXTURES_DIR / entry["file"]
        run = run_checker(path)
        res = run["result"]
        accepted = res.get("accepted") if isinstance(res, dict) else None
        codes = res.get("reason_codes", []) if isinstance(res, dict) else []
        expected_accepted = bool(entry["expected_accepted"])
        expected_rc = 0 if expected_accepted else 1
        expected_codes = list(entry.get("expected_reason_codes", []))
        missing_codes = [c for c in expected_codes if c not in codes]
        ok = (
            res is not None
            and run["returncode"] == expected_rc
            and accepted is expected_accepted
            and not missing_codes
        )
        extra_optimum_ok = True
        if expected_accepted:
            metrics = res.get("metrics", {}) if isinstance(res, dict) else {}
            p = metrics.get("primal_objective")
            d = metrics.get("dual_objective")
            extra_optimum_ok = (
                isinstance(p, (int, float))
                and isinstance(d, (int, float))
                and abs(float(p) - ANALYTIC_OPTIMUM) <= OPTIMUM_TOL
                and abs(float(d) - ANALYTIC_OPTIMUM) <= OPTIMUM_TOL
            )
            ok = ok and extra_optimum_ok
        row = {
            "id": entry["id"],
            "file": entry["file"],
            "purpose": entry.get("purpose"),
            "expected_accepted": expected_accepted,
            "expected_reason_codes": expected_codes,
            "returncode": run["returncode"],
            "accepted": accepted,
            "reason_codes": codes,
            "missing_expected_codes": missing_codes,
            "analytic_optimum_ok": bool(extra_optimum_ok)
            if expected_accepted
            else None,
            "pass": bool(ok),
            "metrics": {
                k: (res.get("metrics", {}).get(k) if isinstance(res, dict) else None)
                for k in (
                    "primal_objective",
                    "dual_objective",
                    "duality_gap_dual_minus_primal",
                    "primal_affine_residual_max_abs",
                    "dual_consistency_residual_max_abs",
                    "primal_min_eigenvalue_all_blocks",
                    "dual_min_eigenvalue_all_blocks",
                )
            },
            "failures": (res.get("failures", []) if isinstance(res, dict) else []),
            "stderr_tail": run["stderr_tail"] if run["returncode"] not in (0, 1) else "",
        }
        report["fixture_results"].append(row)
        print(
            ("PASS" if ok else "FAIL"),
            f"{entry['id']}: expected_accepted={expected_accepted} "
            f"get={accepted} rc={run['returncode']} codes={codes}"
            + (f" missing={missing_codes}" if missing_codes else ""),
        )
        if not ok:
            report["all_pass"] = False

    # ------------------------------------------------------------------
    # Extra check: tamper with a stored matrix without updating its hash.
    # The checker must reject with hash_mismatch (plus semantic failures).
    # ------------------------------------------------------------------
    good = json.loads((FIXTURES_DIR / "good_manifest.json").read_text(encoding="utf-8"))
    tampered = copy.deepcopy(good)
    tampered["receipt_id"] = "lq-p6-w20-tampered-good-v1"
    tampered["primal"]["blocks"]["moment_matrix"][0][0] += 1e-4
    with tempfile.TemporaryDirectory(prefix="w20_tamper_", dir=RESULTS_DIR) as tmp:
        tmp_path = Path(tmp) / "tampered.json"
        tmp_path.write_text(json.dumps(tampered, indent=2) + "\n", encoding="utf-8")
        run = run_checker(tmp_path)
        res = run["result"]
        codes = res.get("reason_codes", []) if isinstance(res, dict) else []
        ok = (
            res is not None
            and run["returncode"] == 1
            and res.get("accepted") is False
            and "hash_mismatch" in codes
        )
        report["extra_checks"].append(
            {
                "id": "hash_tamper_without_rehash",
                "expected_reason_code": "hash_mismatch",
                "returncode": run["returncode"],
                "accepted": res.get("accepted") if isinstance(res, dict) else None,
                "reason_codes": codes,
                "pass": bool(ok),
            }
        )
        print(
            ("PASS" if ok else "FAIL"),
            f"hash_tamper_without_rehash: rc={run['returncode']} codes={codes}",
        )
        if not ok:
            report["all_pass"] = False

    (RESULTS_DIR / "selftest_report.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print("ALL PASS" if report["all_pass"] else "SELFTEST FAILURES")
    print(f"wrote {RESULTS_DIR / 'selftest_report.json'}")
    return 0 if report["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
