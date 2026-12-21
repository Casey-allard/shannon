#!/usr/bin/env python3
"""script.py -- runnable selftest driver for evidence_audit.py (p6-w12).

Builds synthetic candidate directories in tempfiles covering every evidence
status class and prints the full expected-vs-actual selftest report as JSON.

Run from the repository root:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        python3 -B -W error <this-dir>/script.py

The stdout of this script is captured verbatim into output.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import evidence_audit  # noqa: E402  (local module in the same directory)


def main() -> int:
    report = evidence_audit.run_selftest()
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["summary"]["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
