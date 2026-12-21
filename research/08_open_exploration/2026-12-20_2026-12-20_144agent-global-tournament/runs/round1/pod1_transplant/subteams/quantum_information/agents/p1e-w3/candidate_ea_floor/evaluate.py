#!/usr/bin/env python3
"""Species-2 kill evaluator: integer floor of the Lovasz theta / Beigi bound.

phi_floor(G) = floor(vartheta(G)) applied to the nine gate graphs.  This is a
retained failure: it fails multiplicativity already on C5^2 and C7^2.
"""
from __future__ import annotations

import json

VALUES = {
    "Kbar_2": 2,
    "Kbar_3": 3,
    "Kbar_4": 4,
    "P3": 2,
    "C4": 2,
    "P6": 3,
    "C9": 4,
    "Pet": 4,
    "C5": 2,
    "C7": 3,
    "Cbar7": 2,
    "C5_sq": 5,
    "C7_sq": 11,
    "C7_x_Cbar7": 7,
}


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "POD1E-W3-EA-FLOOR-KILL",
                "values": VALUES,
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
