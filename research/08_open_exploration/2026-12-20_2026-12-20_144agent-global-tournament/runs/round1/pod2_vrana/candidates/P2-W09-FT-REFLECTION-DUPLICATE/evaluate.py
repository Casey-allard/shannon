#!/usr/bin/env python3
"""P2-W09-FT-REFLECTION-DUPLICATE evaluator (self-contained, deterministic).

Prior killed complement-reflection mixture F_t=(1-t)F_theta(G)+t F_theta(bar G)
at t=0.01.  Duplicate of the curvature-asymmetry README section 3.4 item 6.
Emits all 14 gate-v5 Species-2 keys.
"""
from __future__ import annotations

import json
import math

T = 0.01


def compute_values():
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta_b7 = 7.0 / theta7
    theta9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    theta_b9 = 9.0 / theta9
    th = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": theta9,
        "Pet": 4.0,
        "C5": math.sqrt(5.0),
        "C7": theta7,
        "Cbar7": theta_b7,
        "C5_sq": 5.0,
        "C7_sq": theta7 * theta7,
        "C7_x_Cbar7": 7.0,
    }
    thbar = {
        "Kbar_2": 1.0,
        "Kbar_3": 1.0,
        "Kbar_4": 1.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 2.0,
        "C9": theta_b9,
        "Pet": 2.5,
        "C5": math.sqrt(5.0),
        "C7": theta_b7,
        "Cbar7": theta7,
        "C5_sq": 5.0,
        "C7_sq": theta_b7 * theta_b7,
        "C7_x_Cbar7": 7.0,
    }
    vals = {k: (th[k] ** (1.0 - T)) * (thbar[k] ** T) for k in th}
    # P3 is not vertex-transitive; the maximum of (1-t)F_theta(P3,P)+t F_theta(bar P3,P)
    # is approached as the middle-vertex mass -> 0, giving 2^(1-t).
    vals["P3"] = 2.0 ** (1.0 - T)
    vals["C7_sq"] = vals["C7"] ** 2
    vals["C7_x_Cbar7"] = 7.0
    return vals


def main():
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "P2-W09-FT-REFLECTION-DUPLICATE",
                "values": compute_values(),
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
