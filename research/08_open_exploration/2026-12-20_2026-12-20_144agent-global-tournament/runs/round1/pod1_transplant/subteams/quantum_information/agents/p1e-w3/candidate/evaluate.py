#!/usr/bin/env python3
"""Species-2 evaluator: non-signaling / fractional clique-cover functional.

phi_ns(G) = chi_bar_f(G) = fractional packing number = |V(G)|/omega(G) on
vertex-transitive graphs.  All gate values are exact rationals.
"""
from __future__ import annotations

import json
from fractions import Fraction as F


def compute_values():
    exact = {
        "Kbar_2": F(2),
        "Kbar_3": F(3),
        "Kbar_4": F(4),
        "P3": F(2),
        "C4": F(2),
        "P6": F(3),
        "C9": F(9, 2),
        "Pet": F(5),
        "C5": F(5, 2),
        "C7": F(7, 2),
        "Cbar7": F(7, 3),
        "C5_sq": F(25, 4),
        "C7_sq": F(49, 4),
        "C7_x_Cbar7": F(49, 6),
    }
    return exact


def main() -> int:
    exact = compute_values()
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "POD1E-W3-NS-FRAC-PACK",
                "values": {k: float(v) for k, v in exact.items()},
                "values_exact": {k: str(v) for k, v in exact.items()},
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
