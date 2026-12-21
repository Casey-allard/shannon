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


NV = {"Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4, "P3": 3, "C4": 4, "P6": 6, "C9": 9, "Pet": 10,
      "C5": 5, "C7": 7, "Cbar7": 7, "C5_sq": 25, "C7_sq": 49, "C7_x_Cbar7": 49}
EDGES = {"Kbar_2": 0, "Kbar_3": 0, "Kbar_4": 0, "P3": 2, "C4": 4, "P6": 5, "C9": 9, "Pet": 15,
         "C5": 5, "C7": 7, "Cbar7": 14, "C5_sq": 100, "C7_sq": 196, "C7_x_Cbar7": 343}


def phi(nv, ne, lam=0.5):
    return nv - ne * (lam / (1.0 + lam)) ** 2 / math.log(1.0 + lam)


def main():
    lam = 0.5
    values = {k: phi(NV[k], EDGES[k], lam) for k in KEYS}
    out = {"species": "species2", "candidate_id": "P1D-W3-MAYER-VIRIAL1-LAM05", "values": values,
           "diagnostics": {"lambda": lam, "nV": NV, "nE": EDGES,
                           "definitions": "phi(G)=|V|-|E|(lambda/(1+lambda))^2/log(1+lambda)"}}
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
