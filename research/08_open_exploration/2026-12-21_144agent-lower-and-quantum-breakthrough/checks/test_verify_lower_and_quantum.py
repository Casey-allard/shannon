#!/usr/bin/env python3
"""Self-test entry for the shared lower-bound/quantum verifier.

Run from the campaign root with the locked interpreter:

  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      checks/test_verify_lower_and_quantum.py

The test executes `verify_lower_and_quantum.py --selftest` in a fresh
subprocess, parses the deterministic JSON report, and requires:
  * exit code 0;
  * `selftest.ok == true`;
  * every self-test case matched;
  * at least the 60 baseline cases present;
  * `--schema` returns valid JSON with `manifest_formats` containing all
    accepted manifest kinds.

No files are written (no bytecode: `-B`), no network, no GPU.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERIFIER = HERE / "verify_lower_and_quantum.py"
EXPECTED_MANIFEST_KINDS = {"npa_degree4", "povm_code", "lean_module"}


def main() -> int:
    if not VERIFIER.is_file():
        print(f"FAIL: missing verifier {VERIFIER}", file=sys.stderr)
        return 1
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER), "--selftest"]
    proc = subprocess.run(cmd, cwd=str(HERE.parent), env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        print("FAIL: selftest exit code", proc.returncode, file=sys.stderr)
        print(proc.stderr[-2000:], file=sys.stderr)
        return 1
    try:
        report = json.loads(proc.stdout)
    except json.JSONDecodeError as exc:
        print(f"FAIL: selftest stdout is not valid JSON: {exc}", file=sys.stderr)
        return 1
    st = report.get("selftest", {})
    if not report.get("ok") or not st.get("ok"):
        print("FAIL: selftest report not ok", file=sys.stderr)
        return 1
    if st.get("failed") != 0:
        print("FAIL: selftest has failures", file=sys.stderr)
        return 1
    if st.get("total", 0) < 60 or st.get("passed") != st.get("total"):
        print("FAIL: unexpected selftest totals", file=sys.stderr)
        return 1
    if any(not t.get("matched") for t in st.get("tests", [])):
        print("FAIL: a selftest case did not match expected outcome", file=sys.stderr)
        return 1
    # Schema smoke check
    scmd = [sys.executable, "-B", "-W", "error", str(VERIFIER), "--schema"]
    sproc = subprocess.run(scmd, cwd=str(HERE.parent), env=env, capture_output=True, text=True)
    if sproc.returncode != 0:
        print("FAIL: --schema exit code", sproc.returncode, file=sys.stderr)
        return 1
    schema = json.loads(sproc.stdout)
    got = set(schema.get("manifest_formats", {}).keys())
    if not EXPECTED_MANIFEST_KINDS.issubset(got):
        print(f"FAIL: schema manifest kinds {sorted(got)} missing {sorted(EXPECTED_MANIFEST_KINDS - got)}",
              file=sys.stderr)
        return 1
    print(f"PASS: verifier selftest {st['passed']}/{st['total']} matched; schema OK; exit 0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
