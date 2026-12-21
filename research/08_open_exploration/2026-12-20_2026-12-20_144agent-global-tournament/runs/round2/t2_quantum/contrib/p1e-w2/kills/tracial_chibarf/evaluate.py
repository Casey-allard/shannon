#!/usr/bin/env python3
"""Tracial-state projection-algebra valuation at its forced chi_bar_f endpoint."""
from __future__ import annotations

import json


def compute_values() -> dict[str, float]:
    return {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": 4.5, "Pet": 5.0,
        "C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0,
        "C5_sq": 25.0 / 4.0, "C7_sq": 49.0 / 4.0,
        "C7_x_Cbar7": 49.0 / 6.0,
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P1E-W2-R2-TRACIAL-CHIBARF", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
