#!/usr/bin/env python3
"""Species-2 evaluator for the KILLED complement-reflection theta mixture F4.

f_t(G) = theta(G)^(1-t) * theta(Gbar)^t with t = 0.01 fixed.
theta = Lovasz theta; for vertex-transitive G, theta(Gbar)=|V(G)|/theta(G).

This is a genuine closed-form family defined on all finite graphs (theta is
defined on every graph), but it is NOT a spectral point: it fails additivity
on Kbar_2 = K1 + K1 and validity on Kbar_m.  The manifest is retained as a
gate-tested kill record.
"""
from __future__ import annotations

import json
import math

T = 0.01
PI = math.pi
SQRT5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
THETA_CBAR7 = 1.0 + 1.0 / math.cos(PI / 7.0)
THETA_C9 = 9.0 * math.cos(PI / 9.0) / (1.0 + math.cos(PI / 9.0))
THETA_PET = 4.0

# theta(G) on the 14 v5 gate graphs
THETA = {
    "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": THETA_C9, "Pet": THETA_PET,
    "C5": SQRT5, "C7": THETA_C7, "Cbar7": THETA_CBAR7,
    "C5_sq": 5.0, "C7_sq": THETA_C7 ** 2, "C7_x_Cbar7": 7.0,
}

# theta(Gbar) on the same graphs
THETA_BAR = {
    "Kbar_2": 1.0, "Kbar_3": 1.0, "Kbar_4": 1.0,          # complement = K_m
    "P3": 2.0, "C4": 2.0, "P6": 2.0,                        # perfect graphs
    "C9": 9.0 / THETA_C9, "Pet": 10.0 / THETA_PET,          # vertex-transitive
    "C5": SQRT5, "C7": THETA_CBAR7, "Cbar7": THETA_C7,
    "C5_sq": 5.0, "C7_sq": THETA_CBAR7 ** 2, "C7_x_Cbar7": 7.0,
}


def compute_values() -> dict[str, float]:
    vals = {}
    for k in THETA:
        vals[k] = (THETA[k] ** (1.0 - T)) * (THETA_BAR[k] ** T)
    return vals


def main() -> int:
    print(json.dumps({
        "species": "species2",
        "candidate_id": "POD1F-W2-complement-reflection",
        "t": T,
        "values": compute_values(),
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
