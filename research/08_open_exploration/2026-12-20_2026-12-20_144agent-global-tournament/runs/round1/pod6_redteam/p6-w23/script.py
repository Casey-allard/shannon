#!/usr/bin/env python3
"""Runnable selftest for p6-w23: hard-sync audit driver + reallocation orders.

Run from the repository root:

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        python3 -B -W error <this-dir>/script.py

It builds synthetic fixture trees in a tempfile (valid species-2 candidate,
valid species-1 candidate, failing-gate candidate, duplicate-signature
candidate, stale-output evidence candidate, prose-only submissions, and a pod
with missing expected workers), runs the full audit driver on them against the
frozen shared verifier, and prints one deterministic JSON report.  Nothing
outside the tempfile is written; the tempfile is removed on exit.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from sync_audit import AUDIT_VERSION, run_selftest  # noqa: E402


def main() -> int:
    report = run_selftest()
    report["script"] = "p6-w23/script.py"
    report["audit_version"] = AUDIT_VERSION
    print(json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False))
    return 0 if report.get("all_passed") else 1


if __name__ == "__main__":
    raise SystemExit(main())
