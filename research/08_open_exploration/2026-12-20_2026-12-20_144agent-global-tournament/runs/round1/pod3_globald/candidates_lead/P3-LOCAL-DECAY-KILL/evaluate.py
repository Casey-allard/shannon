#!/usr/bin/env python3
"""Species-1 negative-control (kill record) evaluator for P3-LOCAL-DECAY-KILL.

This is NOT a new upper-bound mechanism.  It re-proposes the closed Bucket-27
O(1)-vertex conditioning scale m_d = (3/7)^d and must fail the frozen strict
local-decay gate at d = 5,6,7 with excess exactly 0.0.

The reported values deliberately use the same IEEE-754 double expression,
(3.0 / 7.0) ** d, that checks/verify_candidate.py uses for its baseline, so the
float comparison is exact equality (excess 0.0).  The exact rational values are
3**d / 7**d; the nearest double to the exact fraction happens to be 1 ulp above
the gate's evaluated baseline, which is a rounding artifact and NOT a strict
mathematical beat (the exact excess is 0 at every d).
"""
from __future__ import annotations

import json

CANDIDATE_ID = "P3-LOCAL-DECAY-KILL"
METRIC_NAME = "local_vertex_conditioning_decay"
DIMS = (4, 5, 6, 7)


def compute_margins() -> dict[str, float]:
    """Return (3/7)^d at d = 4,5,6,7 in the frozen gate's double arithmetic."""
    return {f"d{d}": (3.0 / 7.0) ** d for d in DIMS}


def main() -> int:
    print(
        json.dumps(
            {
                "candidate_id": CANDIDATE_ID,
                "species": "species1",
                "metric_name": METRIC_NAME,
                "direction": "higher_is_better",
                "values": compute_margins(),
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
