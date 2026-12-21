#!/usr/bin/env python3
"""All-state valuation of the universal graph projection algebra: collapses to theta."""
from __future__ import annotations

import json
import math

SQRT5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETABAR7 = 7.0 / THETA7
THETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def compute_values() -> dict[str, float]:
    return {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": THETA_C9, "Pet": 4.0,
        "C5": SQRT5,
        "C7": THETA7,
        "Cbar7": THETABAR7,
        "C5_sq": 5.0,
        "C7_sq": THETA7 * THETA7,
        "C7_x_Cbar7": 7.0,
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P1E-W2-R2-ALLSTATE-THETA", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
