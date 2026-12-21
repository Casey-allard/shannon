#!/usr/bin/env python3
"""Runnable driver for the p6-w21 benchmark sanity / Lovasz-theta kill audit.

Run from the repository root:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        python3 -B -W error \
        research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w21/script.py

Prints one JSON object to stdout (captured in output.json).  Exit code 0 means
all self-tests and benchmark expectations passed.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import record_kill  # noqa: E402  (local sibling module, not a candidate evaluator)


def main() -> int:
    report = record_kill.run_full_audit(verify_seeds=True)
    json.dump(report, sys.stdout, indent=2, allow_nan=False)
    sys.stdout.write("\n")
    return 0 if report["summary"]["all_expectations_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
