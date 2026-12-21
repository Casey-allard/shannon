#!/usr/bin/env python3
"""Independently verify every generated w16 fixture and check expectations.

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/check_fixtures.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pod5_evidence as pe  # noqa: E402


def main() -> int:
    root = HERE.parent.resolve()
    lean_bin = pe.DEFAULT_LEAN.resolve()
    expected_path = root / "fixtures" / "generated" / "EXPECTED.json"
    expected = json.loads(expected_path.read_text(encoding="utf-8"))
    results: dict[str, object] = {}
    all_ok = True
    for name, spec in expected.items():
        mpath = root / spec["manifest"]
        report = pe.verify_manifest(
            mpath, root=root, lean_bin=lean_bin, allow_prefix=None, timeout=None
        )
        errs = " | ".join(
            e for m in report["modules"] for e in m["errors"]
        ) + " | " + " | ".join(report["global_errors"])
        ok = (report["passed"] == spec["expect_pass"]) and all(
            sub in errs for sub in spec["expect_error_substrings"]
        )
        all_ok = all_ok and ok
        results[name] = {
            "expect_pass": spec["expect_pass"],
            "actual_pass": report["passed"],
            "expected_error_substrings": spec["expect_error_substrings"],
            "errors": [e for m in report["modules"] for e in m["errors"]]
            + report["global_errors"],
            "ok": ok,
            "report": report,
        }
        print(
            ("OK  " if ok else "BAD "),
            name,
            "expect_pass=",
            spec["expect_pass"],
            "actual_pass=",
            report["passed"],
        )
    out = {"all_expectations_met": all_ok, "results": results}
    out_path = root / "logs" / "fixture_verification.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"all_expectations_met": all_ok, "count": len(results), "out": str(out_path)}))
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
