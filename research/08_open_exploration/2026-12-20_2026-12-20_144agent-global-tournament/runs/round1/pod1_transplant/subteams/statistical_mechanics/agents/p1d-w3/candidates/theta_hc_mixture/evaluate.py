#!/usr/bin/env python3
"""Secondary killed Species-2 candidate evaluator (deterministic, stdlib only)."""
from __future__ import annotations

import json
import math

POLYS = {
    "Kbar_2": [1, 2, 1],
    "Kbar_3": [1, 3, 3, 1],
    "Kbar_4": [1, 4, 6, 4, 1],
    "P3": [1, 3, 1],
    "C4": [1, 4, 2],
    "P6": [1, 6, 10, 4],
    "C9": [1, 9, 27, 30, 9],
    "Pet": [1, 10, 30, 30, 5],
    "C5": [1, 5, 5],
    "C7": [1, 7, 14, 7],
    "Cbar7": [1, 7, 7],
    "C5_sq": [1, 25, 200, 600, 575, 10],
    "C7_sq": [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980],
    "C7_x_Cbar7": [1, 49, 833, 6027, 19257, 25823, 11515, 14],
}
KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")


def independence_value(poly, lam):
    out = 0
    for c in reversed(poly):
        out = out * lam + c
    return out


def fhc(poly, lam=500.0):
    return math.log(independence_value(poly, lam)) / math.log(1.0 + lam)


THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA = {
    "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0,
    "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
    "Pet": 4.0,
    "C5": math.sqrt(5.0), "C7": THETA7, "Cbar7": 7.0 / THETA7,
    "C5_sq": 5.0, "C7_sq": THETA7 ** 2, "C7_x_Cbar7": 7.0,
}


def main():
    s = 0.5
    values = {k: THETA[k] ** (1.0 - s) * fhc(POLYS[k], 500.0) ** s for k in KEYS}
    out = {"species": "species2", "candidate_id": "P1D-W3-THETA-HC-MIX-S05", "values": values,
           "diagnostics": {"s": s, "lambda": 500.0, "theta_values": THETA,
                           "defect_C5_sq": values["C5_sq"] - values["C5"] ** 2,
                           "defect_C7_sq": values["C7_sq"] - values["C7"] ** 2,
                           "defect_cross": values["C7_x_Cbar7"] - values["C7"] * values["Cbar7"]}}
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
