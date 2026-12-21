#!/usr/bin/env python3
"""Gate-calibration counterexample: additive-over-components fractional chromatic
number. This is NOT a proposed spectral point.  It passes every numeric Species-2
gate check yet is provably not a Vrana spectral point:
  phi(C7) = chi_f(C7) = 7/alpha(C7) = 7/3 < 3 = alpha(C7),
  phi(C5^2)=5 < 25/4 = phi(C5)^2 (S2 demands equality).
It is included only to demonstrate that the shared numerical gate is a filter,
not a proof of spectrality.
"""
from __future__ import annotations

import json
from fractions import Fraction


def main() -> int:
    vals = {
        "Kbar_2": Fraction(2, 1),
        "Kbar_3": Fraction(3, 1),
        "Kbar_4": Fraction(4, 1),
        "P3": Fraction(2, 1),      # bipartite with an edge: chi_f = 2
        "C4": Fraction(2, 1),      # bipartite: chi_f = 2
        "P6": Fraction(2, 1),      # bipartite: chi_f = 2 (NOT alpha(P6)=3)
        "C9": Fraction(9, 4),      # vertex-transitive odd cycle: n/alpha = 9/4
        "Pet": Fraction(5, 2),     # vertex-transitive: n/alpha = 10/4
        "C5": Fraction(5, 2),
        "C7": Fraction(7, 3),
        "Cbar7": Fraction(7, 2),
        "C5_sq": Fraction(5, 1),
        "C7_sq": Fraction(49, 10),
        "C7_x_Cbar7": Fraction(7, 1),
    }
    print(json.dumps({"species": "species2", "candidate_id": "P1A-W2-GATE-CALIB-CHI-F-ADD", "values": {k: float(v) for k, v in vals.items()}}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
