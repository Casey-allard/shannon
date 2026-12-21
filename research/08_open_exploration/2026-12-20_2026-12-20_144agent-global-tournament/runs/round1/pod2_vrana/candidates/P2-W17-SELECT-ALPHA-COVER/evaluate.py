#!/usr/bin/env python3
"""Self-contained v5 Species-2 evaluator for P2-W17-SELECT-ALPHA-COVER (agent p2-w17, pod2_vrana)."""
from __future__ import annotations
import json, math

def compute_values() -> dict[str, float]:
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    thbar = 7.0 / th7
    th9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    sq5 = math.sqrt(5.0)
    r = 38.0 / 125.0
    x = 1.0 / r
    v = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": th9,
        "Pet": 4.0,
        "C5": sq5,
        "C7": 3.0,
        "Cbar7": 7.0 / 3.0,
        "C5_sq": 5.0,
        "C7_sq": 10.0,
        "C7_x_Cbar7": 7.0,
    }
    return {k: float(val) for k, val in v.items()}

def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P2-W17-SELECT-ALPHA-COVER", "values": compute_values()}))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
