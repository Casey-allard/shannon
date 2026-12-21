#!/usr/bin/env python3
"""Runnable validation driver for the p6-w09 bucket-signature database.

Run from the repository root:

    python3 -B -W error \
      research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w09/script.py

Prints one deterministic JSON validation report to stdout; exits 0 iff every
assertion in validate_signatures.py passes.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from validate_signatures import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
