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


def kappas(poly, K):
    a = list(poly) + [0.0] * (K + 1)
    kap = [0.0] * (K + 1)
    kap[1] = a[1]
    for k in range(2, K + 1):
        acc = 0.0
        for j in range(1, k):
            acc += j * kap[j] * a[k - j]
        kap[k] = (k * a[k] - acc) / k
    return kap


def phi(poly, lam=0.1, K=3):
    kap = kappas(poly, K)
    return sum(kap[k] * lam ** k for k in range(1, K + 1)) / math.log(1.0 + lam)


def main():
    values = {k: phi(POLYS[k], 0.1, 3) for k in KEYS}
    out = {"species": "species2", "candidate_id": "P1D-W3-CLUSTER-TRUNC3-LAM01", "values": values,
           "diagnostics": {"lambda": 0.1, "order": 3,
                           "kappas": {k: kappas(POLYS[k], 3) for k in KEYS}}}
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
