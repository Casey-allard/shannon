#!/usr/bin/env python3
"""Species-2 evaluator template. Replace every placeholder with a real computation."""
from __future__ import annotations

import json


def compute_values() -> dict[str, float]:
    raise NotImplementedError("Implement the proposed multiplicative functional on all fourteen gate graphs.")


def main() -> int:
    values = compute_values()
    print(json.dumps({"species": "species2", "values": values}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
