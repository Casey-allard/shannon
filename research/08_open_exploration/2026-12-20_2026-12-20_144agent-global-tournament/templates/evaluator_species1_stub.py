#!/usr/bin/env python3
"""Species-1 evaluator template. Replace every placeholder with a real computation."""
from __future__ import annotations

import json


def compute_margins() -> dict[str, float]:
    raise NotImplementedError("Compute the certified global margin for d=4,5,6,7 from all 7^d coordinates.")


def main() -> int:
    values = compute_margins()
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "replace-with-the-certified-margin-name",
                "direction": "higher_is_better",
                "values": values,
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
