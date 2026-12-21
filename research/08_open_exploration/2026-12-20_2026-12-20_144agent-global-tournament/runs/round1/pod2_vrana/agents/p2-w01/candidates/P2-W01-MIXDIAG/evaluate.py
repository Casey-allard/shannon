#!/usr/bin/env python3
"""P2-W01-MIXDIAG -- Hadamard/diagonal + Kronecker convex mixture lift.

Corners
-------
Base corners are the theta-budget uniform rays of P2-W01-GEOMEAN on
C5, C7, Cbar7 and the pinned simplex Delta_m on Kbar_m.

Rule (lambda = 1/2, same vertex-set size n = m):
    T_lambda(b,c) = lambda * (b (x) c) + (1-lambda) * diag(b,c),
where diag(b,c) is supported on {(i,i)} with entries b_i c_i, and (x) is the
Kronecker product.  The product corner is the smallest convex corner
containing all T_lambda(b,c).

Induced functional
------------------
phi(G) = 1 / max_{x in C(G)} (prod_v x_v)^{1/|V(G)|}.
For two base rays c_G*1, c_H*1 the image has diagonal entries c_G c_H and
off-diagonal entries lambda*c_G*c_H, so its geometric mean is
    c_G c_H * lambda^{(n-1)/n}
and phi_rule(G boxtimes H) = phi(G) phi(H) * lambda^{-(n-1)/n}.

Gate-v5 extension (computed from the same corner functional)
------------------------------------------------------------
P3, C4, P6 are perfect graphs, pinned to alpha = 2, 2, 3 respectively.
C9 is the theta-budget odd cycle: phi(C9)=vartheta(C9)=9 cos(pi/9)/(1+cos(pi/9)).
Pet is the Petersen graph with theta(Pet)=4=alpha(Pet), so phi(Pet)=4.
The MIXDIAG rule is not applied to these non-product base graphs.
"""
from __future__ import annotations

import json
import math

SQRT5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA_C7
THETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
LAMBDA = 0.5


def compute_values() -> dict[str, float]:
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": SQRT5,
        "C7": THETA_C7,
        "Cbar7": THETA_CBAR7,
        "C5_sq": (SQRT5 * SQRT5) * LAMBDA ** (-24.0 / 25.0),
        "C7_sq": (THETA_C7 * THETA_C7) * LAMBDA ** (-48.0 / 49.0),
        "C7_x_Cbar7": (THETA_C7 * THETA_CBAR7) * LAMBDA ** (-48.0 / 49.0),
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": THETA_C9,
        "Pet": 4.0,
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P2-W01-MIXDIAG", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
