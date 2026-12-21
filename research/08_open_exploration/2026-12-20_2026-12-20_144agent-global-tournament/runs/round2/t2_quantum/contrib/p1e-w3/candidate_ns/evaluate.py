#!/usr/bin/env python3
"""Species-2 evaluator: NS homomorphism threshold phi_ns(G)=chi_bar_f(G).

Exact rational fractional clique-cover numbers of the 14 v6 gate graphs,
certified in ../script.py by uniform maximal-clique covers and explicit
non-uniform primal/dual certificates for P3 and P6.
"""
from __future__ import annotations

import json
from fractions import Fraction as F

EXACT = {
    "Kbar_2": F(2), "Kbar_3": F(3), "Kbar_4": F(4),
    "P3": F(2), "C4": F(2), "P6": F(3), "C9": F(9, 2), "Pet": F(5),
    "C5": F(5, 2), "C7": F(7, 2), "Cbar7": F(7, 3),
    "C5_sq": F(25, 4), "C7_sq": F(49, 4), "C7_x_Cbar7": F(49, 6),
}


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "POD1E-W32-HOM-NS-FRAC",
                "values": {k: float(v) for k, v in EXACT.items()},
                "values_exact": {k: str(v) for k, v in EXACT.items()},
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
