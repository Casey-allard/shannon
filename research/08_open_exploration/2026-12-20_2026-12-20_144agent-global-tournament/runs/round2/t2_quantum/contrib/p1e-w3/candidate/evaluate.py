#!/usr/bin/env python3
"""Species-2 evaluator: Bell-local homomorphism threshold phi_loc(G)=chi_bar(G).

Exact integer clique-cover numbers of the 14 v6 gate graphs.  These are
certified independently in ../script.py by enumerating maximal cliques and
solving the set-cover MILP with explicit covers recorded in ../output.json.
"""
from __future__ import annotations

import json

VALUES = {
    "Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4,
    "P3": 2, "C4": 2, "P6": 3, "C9": 5, "Pet": 5,
    "C5": 3, "C7": 4, "Cbar7": 3,
    "C5_sq": 8, "C7_sq": 14, "C7_x_Cbar7": 11,
}


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "POD1E-W32-HOM-LOCAL-CLIQUECOVER",
                "values": VALUES,
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
