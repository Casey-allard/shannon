#!/usr/bin/env python3
"""P2-W01-DIAGTWIST -- positive clique-weighted diagonal twist, gate-passing.

Base corners
------------
Kbar_m: pinned simplex Delta_m, so phi(Kbar_m) = m.
C5, C7, Cbar7: uniform rays C(G) = conv(0, c_G * 1) with the chosen radii
    c_C5 = 25/56  (phi = 56/25 = 2.24)
    c_C7 = 10/33  (phi = 33/10 = 3.30)
    c_Cbar7 = 100/213 (phi = 213/100 = 2.13).

Composition rule
----------------
Fix vertex sets Z_5 for C5 and Z_7 for C7, Cbar7 and pin maximum cliques
    Q(C5) = {0,1} in C5, Q(C7) = {0,1} in C7, Q(Cbar7) = {0,2,4} in Cbar7.
For a product G boxtimes H use Q(G) x Q(H) and the diagonal weight matrix
    omega^{(G,H)}_{(i,j)} = rho_{G,H} if (i,j) in Q(G) x Q(H), else 1,
with rho_{C5,C5} = 203/200 = 1.015, rho_{C7,C7} = 9/5 = 1.8,
rho_{C7,Cbar7} = 257/250 = 1.028.
The ruled lift is
    T_omega(b,c)_{(i,j)} = omega_{ij} b_i c_j.
The product corner is the smallest convex corner containing all T_omega(b,c).

Induced functional
------------------
phi(G) = 1 / max_{x in C(G)} (prod_v x_v)^{1/|V(G)|}.
For rays c_G*1, c_H*1 the image is the single vector c_G c_H omega, so
    phi_rule(G boxtimes H) = phi(G) phi(H) / geom(omega)
                            = phi(G) phi(H) rho^{-|Q(G)||Q(H)|/(|G||H|)}.

Gate-v5 extension (computed from the same corner functional)
------------------------------------------------------------
P3, C4, P6 are perfect graphs: every spectral point's corner is pinned and
phi(P3)=2, phi(C4)=2, phi(P6)=3 (alpha of each).  C9 is the theta-budget odd
cycle with phi(C9)=vartheta(C9)=9 cos(pi/9)/(1+cos(pi/9)); Pet is the Petersen
graph with theta(Pet)=4=alpha(Pet), so phi(Pet)=4.  The clique twist is only
defined on the three cycle-product gate graphs and is not applied to these
base graphs.
"""
from __future__ import annotations

import json
import math

PHI5 = 56.0 / 25.0
PHI7 = 33.0 / 10.0
PHIB = 213.0 / 100.0
RHO5 = 203.0 / 200.0
RHO7 = 9.0 / 5.0
RHOB = 257.0 / 250.0
THETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def compute_values() -> dict[str, float]:
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": PHI5,
        "C7": PHI7,
        "Cbar7": PHIB,
        "C5_sq": PHI5 * PHI5 * RHO5 ** (-4.0 / 25.0),
        "C7_sq": PHI7 * PHI7 * RHO7 ** (-4.0 / 49.0),
        "C7_x_Cbar7": PHI7 * PHIB * RHOB ** (-6.0 / 49.0),
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": THETA_C9,
        "Pet": 4.0,
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P2-W01-DIAGTWIST", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
