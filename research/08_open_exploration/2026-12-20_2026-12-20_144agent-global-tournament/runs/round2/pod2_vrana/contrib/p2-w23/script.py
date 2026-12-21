#!/usr/bin/env python3
"""Round-2 independent auditor entry point (agent p2-w23).

Run from anywhere:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    python3 -B -W error script.py --write > output.json

Writes ROUND2_AUDIT.json and ROUND2_AUDIT.md in this directory and prints the
same machine-readable audit to stdout.  Rescans all PO-1/PO-2 contrib dirs.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import round2_audit  # noqa: E402


if __name__ == "__main__":
    raise SystemExit(round2_audit.main())
