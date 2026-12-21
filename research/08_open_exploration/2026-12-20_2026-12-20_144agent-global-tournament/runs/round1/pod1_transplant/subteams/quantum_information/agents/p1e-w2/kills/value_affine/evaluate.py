#!/usr/bin/env python3
"""Evaluator for value-linear interpolation (1-t) theta + t chi_bar_f at t=1/2."""
from __future__ import annotations

import json
import math

T = 0.5
SQRT5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETABAR7 = 7.0 / THETA7
THETA9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def compute_values() -> dict[str, float]:
    c5 = (1.0 - T) * SQRT5 + T * 2.5
    c7 = (1.0 - T) * THETA7 + T * 3.5
    cbar7 = (1.0 - T) * THETABAR7 + T * (7.0 / 3.0)
    extra = {"P3": (2.0, 2.0), "C4": (2.0, 2.0), "P6": (3.0, 3.0),
             "C9": (THETA9, 4.5), "Pet": (4.0, 5.0)}
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        **{k: (1.0 - T) * a + T * b for k, (a, b) in extra.items()},
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": (1.0 - T) * 5.0 + T * (25.0 / 4.0),
        "C7_sq": (1.0 - T) * (THETA7 ** 2) + T * (49.0 / 4.0),
        "C7_x_Cbar7": (1.0 - T) * 7.0 + T * (49.0 / 6.0),
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P1E-W2-AFFINE-THETA-CHI-T050", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
