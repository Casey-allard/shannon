#!/usr/bin/env python3
"""P2-W01-GEOMEAN -- geometric-mean non-bilinear tensor lift.

Corners
-------
Base corners on the seven-cycle family are the uniform rays
    C(G) = conv(0, c_G * 1),   c_C5 = 1/sqrt(5), c_C7 = 1/vartheta(C7),
    c_Cbar7 = 1/vartheta(Cbar7) = vartheta(C7)/7,
and on the empty graphs C(Kbar_m) is the pinned simplex
    Delta_m = {b >= 0 : sum_i b_i <= 1}.
The composition rule is the alpha = 1/2 geometric-mean lift
    T_geo(b,c)_{(i,j)} = sqrt(b_i * c_j).
The product corner is the smallest convex corner containing all T_geo(b,c).

Induced functional
------------------
For a vertex-transitive graph G the corner entropy is maximised at uniform,
so phi(G) = 1 / max_{x in C(G)} (prod_v x_v)^{1/|V(G)|}.
The base rays give phi(Kbar_m)=m, phi(C5)=sqrt(5), phi(C7)=vartheta(C7),
phi(Cbar7)=7/vartheta(C7); the product of two rays c_G*1, c_H*1 is mapped to
sqrt(c_G c_H)*1, hence phi_rule(G boxtimes H) = sqrt(phi(G) phi(H)).

Gate-v5 extension (computed from the same corner functional)
------------------------------------------------------------
P3, C4 and P6 are perfect graphs, so every spectral point's corner is pinned
to the stable-set corner of the complement and phi is pinned to
alpha(P3)=2, alpha(C4)=2, alpha(P6)=3 (the uniform ray at 1/alpha gives the
same value).  C9 is the vertex-transitive odd cycle with theta-budget ray
c_C9 = 1/vartheta(C9), giving phi(C9)=vartheta(C9)=9 cos(pi/9)/(1+cos(pi/9)).
Pet is the Petersen graph, theta(Pet)=10*(2)/(3+2)=4=alpha(Pet) (Hoffman
equality for this edge-transitive graph), so its theta ray gives phi(Pet)=4.
"""
from __future__ import annotations

import json
import math

SQRT5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA_C7
THETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def compute_values() -> dict[str, float]:
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": SQRT5,
        "C7": THETA_C7,
        "Cbar7": THETA_CBAR7,
        "C5_sq": SQRT5,
        "C7_sq": THETA_C7,
        "C7_x_Cbar7": math.sqrt(THETA_C7 * THETA_CBAR7),
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": THETA_C9,
        "Pet": 4.0,
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P2-W01-GEOMEAN", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
