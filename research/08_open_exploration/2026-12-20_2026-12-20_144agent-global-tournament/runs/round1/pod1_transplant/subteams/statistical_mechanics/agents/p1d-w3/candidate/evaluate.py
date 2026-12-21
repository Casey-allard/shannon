#!/usr/bin/env python3
"""Species-2 evaluator (gate v5, 14 keys): hard-core free-energy functional
F_HC(G; lambda) = log I_G(lambda) / log(1+lambda) at lambda=500.

I_G(lambda) = sum_{S independent in G} lambda^{|S|} is the independence polynomial.
Exact integer coefficients on the 14 gate graphs are embedded; the strong-product
polynomials and the new P3/C4/P6/C9/Pet polynomials were computed in exact integer
arithmetic (transfer matrix / direct enumeration) and cross-checked.
Deterministic, pure standard library, ~1 ms.
"""
from __future__ import annotations

import json
import math

LAM = 500
KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")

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


def independence_value(poly, lam):
    out = 0
    for c in reversed(poly):
        out = out * lam + c
    return out


def phi(poly, lam=LAM):
    return math.log(independence_value(poly, lam)) / math.log(1.0 + lam)


def compute_values():
    return {k: phi(POLYS[k]) for k in KEYS}


def main():
    values = compute_values()
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    out = {
        "species": "species2",
        "candidate_id": "P1D-W3-HC-FUGACITY-500",
        "values": values,
        "diagnostics": {
            "lambda": LAM,
            "definitions": "phi_lambda(G)=log I_G(lambda)/log(1+lambda)",
            "exact_independence_polynomials": POLYS,
            "gate_excess": {
                "C5_minus_sqrt5": values["C5"] - math.sqrt(5.0),
                "theta7_minus_C7": theta7 - values["C7"],
                "Cbar7_minus_thetabar7": values["Cbar7"] - 7.0 / theta7,
                "C5_sq_minus_C5_sq_product": values["C5_sq"] - values["C5"] ** 2,
                "C7_sq_minus_C7_sq_product": values["C7_sq"] - values["C7"] ** 2,
                "C7x_Cbar7_minus_product": values["C7_x_Cbar7"] - values["C7"] * values["Cbar7"],
                "complement_product": values["C7"] * values["Cbar7"],
            },
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
