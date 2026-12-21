#!/usr/bin/env python3
"""Entry-point runner for p6_w06 unified graph & co-homomorphism poset harness."""
from __future__ import annotations

from pathlib import Path
from poset_harness import main as harness_main

if __name__ == "__main__":
    out_path = Path(__file__).resolve().with_name("output.json")
    raise SystemExit(harness_main(["--json-out", str(out_path)]))
