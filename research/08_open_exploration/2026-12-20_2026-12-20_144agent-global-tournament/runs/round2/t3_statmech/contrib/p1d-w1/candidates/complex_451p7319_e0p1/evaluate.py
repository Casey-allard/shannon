#!/usr/bin/env python3
"""Species-2 evaluator for P1D-W1-CX-451P73-E0P1 (14 keys).

complex fugacity phi_z(G)=log|I_G(z)|/log|1+z| at z=451.7318910362237+45.32437115765998 i (inside the Gate-3 C7<vartheta window, only 3 v6 failures)

Definition: for finite graph G, I_G(x)=sum_{S independent in G} x^{|S|}.
phi_z(G) = log|I_G(z)| / log|1+z|   (z = r=454, theta=0.1 rad, z=451.7318910362237+45.32437115765998j),
so phi_z(Kbar_m)=log|1+z|^m/log|1+z|=m exactly (Kbar_m is edgeless on m vertices).

Exact integer independence polynomials on all 14 v6/v7 gate graphs are embedded.
Deterministic, pure standard library, < 5 ms.
"""
from __future__ import annotations

import json
import math

CANDIDATE_ID = 'P1D-W1-CX-451P73-E0P1'
Z = (451.7318910362237+45.32437115765998j)

POLYS = {
    "Kbar_2": [
        1,
        2,
        1
    ],
    "Kbar_3": [
        1,
        3,
        3,
        1
    ],
    "Kbar_4": [
        1,
        4,
        6,
        4,
        1
    ],
    "P3": [
        1,
        3,
        1
    ],
    "C4": [
        1,
        4,
        2
    ],
    "P6": [
        1,
        6,
        10,
        4
    ],
    "C9": [
        1,
        9,
        27,
        30,
        9
    ],
    "Pet": [
        1,
        10,
        30,
        30,
        5
    ],
    "C5": [
        1,
        5,
        5
    ],
    "C7": [
        1,
        7,
        14,
        7
    ],
    "Cbar7": [
        1,
        7,
        7
    ],
    "C5_sq": [
        1,
        25,
        200,
        600,
        575,
        10
    ],
    "C7_sq": [
        1,
        49,
        980,
        10388,
        63553,
        229908,
        486668,
        576856,
        346381,
        81095,
        980
    ],
    "C7_x_Cbar7": [
        1,
        49,
        833,
        6027,
        19257,
        25823,
        11515,
        14
    ]
}

KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")


def eval_poly(coeffs, z):
    out = 0j
    for c in reversed(coeffs):
        out = out * z + c
    return out


def compute_values():
    den = math.log(abs(1.0 + Z))
    if abs(den) < 1e-15:
        raise ValueError("degenerate fugacity: log|1+z| ~ 0")
    values = {}
    for k in KEYS:
        a = abs(eval_poly(POLYS[k], Z))
        if a == 0.0:
            raise ValueError("fugacity is a zero of I_" + k)
        values[k] = math.log(a) / den
    return values


def main():
    values = compute_values()
    out = {
        "species": "species2",
        "candidate_id": CANDIDATE_ID,
        "values": values,
        "diagnostics": {
            "parameter": 'r=454, theta=0.1 rad, z=451.7318910362237+45.32437115765998j',
            "fugacity_re": Z.real,
            "fugacity_im": Z.imag,
            "definition": "phi_z(G)=log|I_G(z)|/log|1+z|",
            "exact_independence_polynomials_low_to_high": POLYS,
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
