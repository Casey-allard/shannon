#!/usr/bin/env python3
"""Species-2 evaluator for P2-W18-POSET-FEAS-01 (gate v5, 14 keys).

This evaluator returns a finite poset-consistency value table.  It is NOT a
closed-form construction of a Vrana spectral point: it is the explicit
feasibility witness checked in ../../script.py and ../../output.json against
the exact 11-graph homomorphism/co-homomorphism poset, P3 additivity, P4
monotonicity, complement duality, certified lower bounds, fractional
clique-cover upper bounds and small-strong-product homomorphism constraints.
"""
from __future__ import annotations

import json


def compute_values() -> dict[str, float]:
    # base values
    Kbar_2 = 2.0
    Kbar_3 = 3.0
    Kbar_4 = 4.0
    P3 = 2.0
    C4 = 2.0
    P6 = 3.0
    C9 = 4.35
    Pet = 4.30
    C5 = 2.30
    C7 = 3.29
    Cbar7 = 2.15
    # exact strong-product multiplicativity
    C5_sq = C5 * C5
    C7_sq = C7 * C7
    C7_x_Cbar7 = C7 * Cbar7
    return {
        "Kbar_2": Kbar_2,
        "Kbar_3": Kbar_3,
        "Kbar_4": Kbar_4,
        "P3": P3,
        "C4": C4,
        "P6": P6,
        "C9": C9,
        "Pet": Pet,
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C5_sq": C5_sq,
        "C7_sq": C7_sq,
        "C7_x_Cbar7": C7_x_Cbar7,
    }


def main() -> int:
    print(json.dumps({
        "species": "species2",
        "candidate_id": "P2-W18-POSET-FEAS-01",
        "values": compute_values(),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
