#!/usr/bin/env python3
"""Evaluator for the theta complement-reflection family phi_t(G)=theta(G)^(1-t) theta(bar G)^t, t=0.01."""
from __future__ import annotations

import json
import math

T = 0.01
SQRT5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETABAR7 = 7.0 / THETA7
THETA9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
THETABAR9 = 9.0 / THETA9


def compute_values() -> dict[str, float]:
    c7 = THETA7 ** (1.0 - T) * THETABAR7 ** T
    cbar7 = THETABAR7 ** (1.0 - T) * THETA7 ** T
    # Extra minimal-poset graphs: theta(P3)=2, theta(bar P3)=3;
    # theta(C4)=2, theta(bar C4)=4; theta(P6)=3, theta(bar P6)=2;
    # theta(C9)=9cos(pi/9)/(1+cos(pi/9)), theta(bar C9)=9/theta(C9);
    # theta(Pet)=4 (Petersen vertex-transitive / Hoffman tight), theta(bar Pet)=10/4.
    extra_theta = {"P3": (2.0, 3.0), "C4": (2.0, 4.0), "P6": (3.0, 2.0),
                   "C9": (THETA9, THETABAR9), "Pet": (4.0, 2.5)}
    return {
        "Kbar_2": 2.0 ** (1.0 - T),
        "Kbar_3": 3.0 ** (1.0 - T),
        "Kbar_4": 4.0 ** (1.0 - T),
        **{k: g ** (1.0 - T) * gb ** T for k, (g, gb) in extra_theta.items()},
        "C5": SQRT5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": 5.0,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": 7.0,
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P1E-W2-THETA-REFLECTION-T001", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
