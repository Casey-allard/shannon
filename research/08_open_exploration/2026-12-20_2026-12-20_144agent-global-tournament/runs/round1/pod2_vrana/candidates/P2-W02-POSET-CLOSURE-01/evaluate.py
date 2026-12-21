#!/usr/bin/env python3
"""Species-2 evaluator for P2-W02-POSET-CLOSURE-01 (Vrana finite-poset partial functional).

Finitely-presented partial functional F = log_2(phi) on the closure of the
minimal Vrana poset {K2, P6, C5, C7, Cbar7, C9, Pet} under strong product
and disjoint union (isomorphism classes of order <= 13, plus the perfect
graphs P3 and C4).  On the gate graphs the values are fixed rationals:

  phi(Kbar_m) = m (m = 2,3,4)
  phi(P3) = 2, phi(C4) = 2, phi(P6) = 3
  phi(C5) = 9/4, phi(C7) = 33/10, phi(Cbar7) = 9/4
  phi(C9) = 4, phi(Pet) = 4
  phi(C5_sq) = phi(C5)^2 = 81/16
  phi(C7_sq) = phi(C7)^2 = 1089/100
  phi(C7_x_Cbar7) = phi(C7)*phi(Cbar7) = 297/40

The full finite table of the partial functional is the rational LP-feasible
assignment recorded in the parent script.py output; the evaluator emits the
nine (now fourteen, gate v5) required graph values.
"""
from __future__ import annotations

import json


def compute_values() -> dict[str, float]:
    c5 = 9.0 / 4.0
    c7 = 33.0 / 10.0
    cbar7 = 9.0 / 4.0
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": 4.0,
        "Pet": 4.0,
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": c5 * c5,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * cbar7,
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P2-W02-POSET-CLOSURE-01", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
