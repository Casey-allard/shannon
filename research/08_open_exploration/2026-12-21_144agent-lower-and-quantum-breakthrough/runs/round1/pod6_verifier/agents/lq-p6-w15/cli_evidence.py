#!/usr/bin/env python3
"""Create rational-torus fixtures and exercise rational_torus_checker.py CLI.

For every fixture x every method (sweep, grid, naive) this runs the actual CLI
in a clean subprocess with `CUDA_VISIBLE_DEVICES="" python3 -B -W error` and
records the exit code plus full JSON stdout.  Writes:

  fixtures/*.json       explicit witnesses (valid + intentionally bad)
  cli_evidence.json     machine-readable run log
  cli_evidence.log      human-readable command/output transcript
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHECKER = HERE / "rational_torus_checker.py"
FIX = HERE / "fixtures"
METHODS = ("sweep", "grid", "naive")


def witness(witness_id, d, points, claimed_M=None, kind="continuous_torus", notes=""):
    return {
        "witness_id": witness_id,
        "kind": kind,
        "d": d,
        "claimed_M": len(points) if claimed_M is None else claimed_M,
        "points": points,
        "source": {"pod": "pod6_verifier", "agent": "lq-p6-w15", "method": "cli_evidence"},
        "notes": notes,
    }


def main():
    FIX.mkdir(exist_ok=True)
    fixtures = [
        ("valid_boundary_d2", witness(
            "w15-fixture-valid-boundary-d2", 2, [["0", "0"], ["1", "0"]],
            notes="exact cyclic L_inf equals 1 in coordinate 0 -> valid"),
         True, "valid"),
        ("valid_wrap_boundary_d1", witness(
            "w15-fixture-valid-wrap-d1", 1, [["3"], ["1/2"]],
            notes="wrap-around arc distance exactly 1 -> valid"),
         True, "valid"),
        ("valid_boundary_d14", witness(
            "w15-fixture-valid-boundary-d14", 14,
            [["0"] * 14, ["1"] * 14],
            notes="d=14 exact distance 1 -> valid"),
         True, "valid"),
        ("valid_grid_d3_27", witness(
            "w15-fixture-valid-grid-d3", 3,
            [[str(1 + 7 * a) + "/7", str(1 + 7 * b) + "/7", str(1 + 7 * c) + "/7"]
             for a in range(3) for b in range(3) for c in range(3)],
            notes="shifted {0,1,2}^3 grid, 27 valid points, distances exactly 1"),
         True, "valid"),
        ("conflict_near_boundary_d2", witness(
            "w15-fixture-conflict-near-boundary-d2", 2,
            [["0", "0"], ["999999/1000000", "999999/1000000"]],
            notes="both coordinates 1-1e-6 < 1 -> conflict"),
         False, "conflict"),
        ("conflict_wrap_minus_eps_d1", witness(
            "w15-fixture-conflict-wrap-minus-eps-d1", 1,
            [["3"], ["499999/1000000"]],
            notes="wrap arc distance 1-1e-6 < 1 -> conflict"),
         False, "conflict"),
        ("duplicate_normalized_d2", witness(
            "w15-fixture-duplicate-normalized-d2", 2,
            [["1/2", "1/3"], ["3/6", "2/6"]],
            notes="distinct strings, equal canonical Fractions -> duplicate conflict"),
         False, "duplicate_point"),
        ("invalid_half_open_boundary_d1", witness(
            "w15-fixture-invalid-half-open-d1", 1, [["0"], ["7/2"]],
            notes="7/2 is excluded from the half-open range [0,7/2)"),
         False, "invalid_witness"),
        ("invalid_negative_d1", witness(
            "w15-fixture-invalid-negative-d1", 1, [["-1/1000000"], ["0"]],
            notes="negative coordinate"),
         False, "invalid_witness"),
        ("invalid_float_coordinate_d1", witness(
            "w15-fixture-invalid-float-d1", 1, [["0"], [0.5]],
            notes="JSON float 0.5 must be rejected, never converted"),
         False, "invalid_witness"),
        ("invalid_claimed_M_d2", witness(
            "w15-fixture-invalid-claimed-m", 2, [["0", "0"], ["1", "0"]],
            claimed_M=3, notes="claimed_M != len(points)"),
         False, "invalid_witness"),
        ("invalid_decimal_string_d1", witness(
            "w15-fixture-invalid-decimal-string", 1, [["0"], ["0.5"]],
            notes="decimal string is not an exact p/q rational string"),
         False, "invalid_witness"),
    ]

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    rows = []
    log_lines = []
    all_ok = True
    for stem, w, expected_ok, expected_reason in fixtures:
        path = FIX / f"{stem}.json"
        path.write_text(json.dumps(w, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        for method in METHODS:
            cmd = [sys.executable, "-B", "-W", "error", str(CHECKER),
                   "--witness", str(path), "--method", method, "--json"]
            proc = subprocess.run(cmd, cwd=str(HERE), env=env,
                                  capture_output=True, text=True, check=False)
            try:
                parsed = json.loads(proc.stdout)
            except Exception:  # noqa: BLE001
                parsed = None
            expected_rc = 0 if expected_ok else 1
            ok = (
                proc.returncode == expected_rc
                and isinstance(parsed, dict)
                and parsed.get("ok") == expected_ok
                and parsed.get("reason") == expected_reason
            )
            all_ok = all_ok and ok
            row = {
                "fixture": stem,
                "method": method,
                "expected_ok": expected_ok,
                "expected_reason": expected_reason,
                "expected_returncode": expected_rc,
                "returncode": proc.returncode,
                "ok": ok,
                "stdout": parsed,
                "stderr": proc.stderr,
            }
            rows.append(row)
            log_lines.append("$ " + " ".join(cmd))
            log_lines.append(f"returncode={proc.returncode} (expected {expected_rc})")
            log_lines.append(proc.stdout.rstrip())
            if proc.stderr.strip():
                log_lines.append("STDERR: " + proc.stderr.strip())
            log_lines.append("")

    doc = {
        "agent": "lq-p6-w15",
        "pod": "pod6_verifier",
        "subprocess_env": "CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1",
        "python": sys.version,
        "n_runs": len(rows),
        "all_ok": all_ok,
        "rows": rows,
    }
    (HERE / "cli_evidence.json").write_text(
        json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (HERE / "cli_evidence.log").write_text("\n".join(log_lines) + "\n", encoding="utf-8")
    print(f"CLI evidence runs: {len(rows)}, all_ok={all_ok}")
    if not all_ok:
        for r in rows:
            if not r["ok"]:
                print("FAILED", r["fixture"], r["method"], r["returncode"],
                      r.get("stdout"), r.get("stderr"))
        return 1
    print("CLI EVIDENCE PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
