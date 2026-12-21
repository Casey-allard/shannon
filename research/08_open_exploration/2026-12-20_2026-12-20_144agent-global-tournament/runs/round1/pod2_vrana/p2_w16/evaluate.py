#!/usr/bin/env python3
"""Species 2 gate evaluator for SAGE-3 free-edge Lovasz handle (K_exp conic corner).

Emits a single JSON object on stdout conforming to checks/verify_candidate.py.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

from script import adj_comp, adj_cycle, adj_empty, solve_sage3_vt


def main() -> None:
    K1 = np.zeros((1, 1), dtype=int)
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)

    specs = [
        ("Kbar_2", adj_empty(2), K1),
        ("Kbar_3", adj_empty(3), K1),
        ("Kbar_4", adj_empty(4), K1),
        ("C5", C5, K1),
        ("C7", C7, K1),
        ("Cbar7", Cbar7, K1),
        ("C5_sq", C5, C5),
        ("C7_sq", C7, C7),
        ("C7_x_Cbar7", C7, Cbar7),
    ]
    values = {}
    details = {}
    for key, A, B in specs:
        r = solve_sage3_vt(A, B, free_edges=True)
        values[key] = float(r["phi"])
        details[key] = {
            "status": r["status"],
            "closed_form": r["closed_form_free"],
            "bar_d": r["bar_d"],
            "e_G_Nbar0": r["e_G_Nbar0"],
        }

    out = {
        "species": "species2",
        "candidate_id": "p2_w16_sage3_free_kexp_handle",
        "values": values,
        "notes": "Exact Z_{n1} x Z_{n2} symmetry-reduced CLARABEL ExpCone (K_exp) solve for phi_{SAGE,3}^{free}(G). Honest negative result: fails Gate 3 (C7 = 19/5 = 3.80 > vartheta(C7)) and Gate 1 submultiplicativity on C5_sq (193/17), C7_sq (1393/41), and C7_x_Cbar7 (841/35).",
        "details": details,
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
