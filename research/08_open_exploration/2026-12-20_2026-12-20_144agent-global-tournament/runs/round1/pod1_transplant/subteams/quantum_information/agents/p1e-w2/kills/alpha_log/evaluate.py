#!/usr/bin/env python3
"""Evaluator for the naive contracting ansatz theta^(1-t) alpha^t at t=0.01."""
from __future__ import annotations

import json
import math

T = 0.01
SQRT5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETABAR7 = 7.0 / THETA7
THETA9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def compute_values() -> dict[str, float]:
    c7 = THETA7 ** (1.0 - T) * 3.0 ** T
    cbar7 = THETABAR7 ** (1.0 - T) * 2.0 ** T
    extra = {"P3": (2.0, 2.0), "C4": (2.0, 2.0), "P6": (3.0, 3.0),
             "C9": (THETA9, 4.0), "Pet": (4.0, 4.0)}
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        **{k: a ** (1.0 - T) * b ** T for k, (a, b) in extra.items()},
        "C5": SQRT5 ** (1.0 - T) * 2.0 ** T,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": 5.0,
        "C7_sq": (THETA7 ** 2) ** (1.0 - T) * 10.0 ** T,
        "C7_x_Cbar7": 7.0,
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P1E-W2-ALPHA-LOG-T001", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
