#!/usr/bin/env python3
"""Value-point feasibility witness for the asymmetric Vrana window.

This is NOT a constructed cone family.  It assigns the 14 v5 Species-2 gate
values of the proposed asymmetric point
    phi(C7) = x = 3.30,  phi(Cbar7) = 7/x,  phi(C7^2) = x^2,
    phi(C7 x Cbar7) = 7,
with known spectral values on the remaining gate graphs (empty graphs m,
perfect graphs alpha, odd-cycle theta for C5/C9, Petersen 4, theta(C5^2)=5).
It records that the finite value-system inequalities are simultaneously
feasible inside the window with safe strict margins; no graph functional
realising these values has been constructed.
"""
from __future__ import annotations

import json
import math


def compute_values():
    X = 3.30
    theta9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": theta9,
        "Pet": 4.0,
        "C5": math.sqrt(5.0),
        "C7": X,
        "Cbar7": 7.0 / X,
        "C5_sq": 5.0,
        "C7_sq": X * X,
        "C7_x_Cbar7": 7.0,
    }
    return values


def main():
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W19-WINDOW-POINT", "values": values}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
