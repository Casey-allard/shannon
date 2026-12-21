#!/usr/bin/env python3
"""Secondary killed Species-2 candidate evaluator (deterministic, stdlib only)."""
from __future__ import annotations

import json
import math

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
KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")


def durand_kerner(coeffs_low_to_high):
    """Roots of polynomial with real coefficients given low-to-high; machine precision."""
    coeffs = list(reversed(coeffs_low_to_high))
    n = len(coeffs) - 1
    a = [complex(c) / coeffs[0] for c in coeffs]
    R = 1.0 + max(abs(c) for c in a[1:])
    z = [R * complex(math.cos(2 * math.pi * (k + 0.37) / n), math.sin(2 * math.pi * (k + 0.37) / n)) for k in range(n)]
    for _ in range(4000):
        new = z[:]
        maxstep = 0.0
        for i in range(n):
            num = 0j
            for c in a:
                num = num * z[i] + c
            den = 1 + 0j
            for j in range(n):
                if j != i:
                    den *= z[i] - z[j]
            if abs(den) == 0.0:
                continue
            step = num / den
            new[i] = z[i] - step
            maxstep = max(maxstep, abs(step))
        z = new
        if maxstep < 1e-15:
            break
    return z


def leeyang_phi(poly):
    alpha = max(i for i, c in enumerate(poly) if c != 0)
    roots = durand_kerner([float(c) for c in poly[: alpha + 1]])
    r = min(abs(x) for x in roots)
    return alpha / r, alpha, r


def main():
    values = {}
    radii = {}
    for k in KEYS:
        v, alpha, r = leeyang_phi(POLYS[k])
        values[k] = v
        radii[k] = r
    out = {"species": "species2", "candidate_id": "P1D-W3-LEEYANG-RADIUS", "values": values,
           "diagnostics": {"lee_yang_radii": radii,
                           "definitions": "phi(G)=alpha(G)/r(G), r(G)=min modulus zero of I_G"}}
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
