#!/usr/bin/env python3
"""Evaluator for the geometric theta/chibar_f interpolation at t=0.01."""
from __future__ import annotations

import json
import math

T = 0.01
SQRT5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETABAR7 = 7.0 / THETA7
CHI5 = 2.5
CHI7 = 3.5
CHIBAR7 = 7.0 / 3.0
THETA9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def g(a: float, b: float) -> float:
    return a ** (1.0 - T) * b ** T


def compute_values() -> dict[str, float]:
    c5 = g(SQRT5, CHI5)
    c7 = g(THETA7, CHI7)
    cbar7 = g(THETABAR7, CHIBAR7)
    # theta=alpha=chi_bar_f on the three perfect graphs P3,C4,P6;
    # C9: theta=9cos(pi/9)/(1+cos(pi/9)), chi_bar_f=9/2;
    # Petersen: theta=4, chi_bar_f=10/omega=5.
    extra_theta_chi = {"P3": (2.0, 2.0), "C4": (2.0, 2.0), "P6": (3.0, 3.0),
                       "C9": (THETA9, 4.5), "Pet": (4.0, 5.0)}
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        **{k: g(a, b) for k, (a, b) in extra_theta_chi.items()},
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": g(5.0, 25.0 / 4.0),
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": g(7.0, 49.0 / 6.0),
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P1E-W2-GEOM-THETA-CHI-T001", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
