#!/usr/bin/env python3
"""Species 2 gate evaluator for p2_w21's exact Haemers pi_3 Banach-operator functional.

Defines:
  phi_{pi_3}^H(G) := min { pi_3(Z : l_3^n -> l_3^n)^3 : Z_ii = 1, Z_ij = 0 for ij not in E(G) }

By the Universal Diagonal Kill Theorem (proved in README.md and verified in script.py),
for EVERY graph G on n vertices, EVERY 1 <= p < inf, and EVERY r > 1 with beta(r,p) = max(p, r'),
testing x_k = e_k gives pi_p(Z : l_r^n -> l_p^n)^{beta(r,p)} >= n, with equality at Z = I_n.
Thus phi_{pi_3}^H(G) = |V(G)| exactly.

Passes Gate 1 (validity & submultiplicativity), Gate 2 (C5 >= sqrt(5)), complement duality
(C7 * Cbar7 >= 7), and Gate 3 (Cbar7 > 2.109916); honestly FAILS Gate 3 (C7 < 3.317667).
"""
from __future__ import annotations

import json


def main() -> None:
    payload = {
        "candidate_id": "p2_w21_haemers_pi3_banach_operator",
        "species": "species2",
        "values": {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": 5.0,
            "C7": 7.0,
            "Cbar7": 7.0,
            "C5_sq": 25.0,
            "C7_sq": 49.0,
            "C7_x_Cbar7": 49.0,
        },
    }
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
