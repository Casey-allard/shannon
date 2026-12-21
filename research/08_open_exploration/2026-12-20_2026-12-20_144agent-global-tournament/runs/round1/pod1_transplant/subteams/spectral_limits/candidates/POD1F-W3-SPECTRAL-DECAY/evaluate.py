#!/usr/bin/env python3
"""Species-1 evaluator: normalized Perron / spectral-radius margin.

For C7^{\\boxtimes d} the adjacency spectral radius is rho(A_d) = 3^d - 1
(exact, since A_d = (I+A(C7))^{otimes d} - I and the Perron eigenvalue of
I+A(C7) is 3).  The margin tested here is

    M(d) = rho(A_d) / 7^d = (3^d - 1)/7^d = (3/7)^d - 7^{-d}.

It is computed from the exact global tensor-power spectrum of all 7^d
coordinates.  It is strictly BELOW the local-conditioning decay (3/7)^d for
every d >= 1, so the Species-1 gate must fail at d = 5,6,7.
"""
from __future__ import annotations

import json


def compute_margins() -> dict[str, float]:
    return {f"d{d}": (3 ** d - 1) / (7 ** d) for d in (4, 5, 6, 7)}


def main() -> int:
    values = compute_margins()
    print(
        json.dumps(
            {
                "species": "species1",
                "candidate_id": "POD1F-W3-SPECTRAL-DECAY",
                "metric_name": "normalized_perron_spectral_radius_margin",
                "direction": "higher_is_better",
                "values": values,
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
