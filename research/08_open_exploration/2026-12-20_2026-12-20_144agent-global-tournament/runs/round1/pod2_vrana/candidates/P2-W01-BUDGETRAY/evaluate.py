#!/usr/bin/env python3
"""P2-W01-BUDGETRAY -- uniform-ray Kronecker control (gate-feasibility only).

Base corners
------------
Kbar_m: pinned simplex Delta_m, phi(Kbar_m)=m.
C5, C7, Cbar7: uniform rays C(G)=conv(0,c_G*1) with
    c_C5 = 25/56 (phi=2.24), c_C7 = 10/33 (phi=3.30),
    c_Cbar7 = 100/213 (phi=2.13).
Composition rule: the standard Kronecker tensor product (b (x) c)_{(i,j)}=b_i c_j.
For rays, the product corner is the ray c_G c_H * 1, so
    phi(G boxtimes H) = phi(G) phi(H).

This is a nine-graph gate-feasibility control only: the assignment of
radii to connected graphs is not compatible with the disjoint-union axiom
(C3/P3), so it is NOT a spectral point.

Gate-v5 extension (computed from the same corner functional)
------------------------------------------------------------
P3, C4, P6 are perfect graphs: pinned values phi(P3)=2, phi(C4)=2, phi(P6)=3.
C9 is the theta-budget odd cycle with phi(C9)=vartheta(C9)=9 cos(pi/9)/
(1+cos(pi/9)); Pet is the Petersen graph with theta(Pet)=4=alpha(Pet), so
phi(Pet)=4.  These five graphs are base graphs and are not Kronecker products
of the window-ray cycles.
"""
from __future__ import annotations

import json
import math

PHI5 = 56.0 / 25.0
PHI7 = 33.0 / 10.0
PHIB = 213.0 / 100.0
THETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def compute_values() -> dict[str, float]:
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": PHI5,
        "C7": PHI7,
        "Cbar7": PHIB,
        "C5_sq": PHI5 * PHI5,
        "C7_sq": PHI7 * PHI7,
        "C7_x_Cbar7": PHI7 * PHIB,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": THETA_C9,
        "Pet": 4.0,
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P2-W01-BUDGETRAY", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
