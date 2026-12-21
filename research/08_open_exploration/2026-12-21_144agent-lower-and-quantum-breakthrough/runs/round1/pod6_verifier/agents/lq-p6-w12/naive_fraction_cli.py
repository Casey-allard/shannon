#!/usr/bin/env python3
"""DELIBERATELY NAIVE demo candidate for the red-team harness. NOT a verifier.

This models a plausible legacy verifier that reads JSON with plain json.loads,
does not check JSON value types, and feeds every coordinate straight into
fractions.Fraction().  The harness quantifies exactly which adversarial torus
fixtures such a verifier would falsely accept.  Do not use this as a checker.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

MOD = Fraction(7, 2)


def main() -> int:
    if len(sys.argv) != 2:
        return 2
    try:
        doc = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    except Exception:
        return 2
    if not isinstance(doc, dict):
        return 2
    if doc.get("kind") != "continuous_torus":
        return 2
    d = doc.get("d")
    pts = doc.get("points")
    claimed = doc.get("claimed_M")
    if not isinstance(pts, list):
        return 2
    if not isinstance(d, int) or isinstance(d, bool) or not (1 <= d <= 16):
        return 2
    if not isinstance(claimed, int) or isinstance(claimed, bool) or claimed < 1:
        return 2
    if len(pts) != claimed:
        return 2
    vals = []
    for row in pts:
        if not isinstance(row, list) or len(row) != d:
            return 2
        try:
            x = [Fraction(c) for c in row]  # VULNERABLE: no type / canonical-text gate
        except Exception:
            return 2
        if any(v < 0 or v >= MOD for v in x):
            return 2
        vals.append(tuple(x))
    if len(set(vals)) != len(vals):
        return 2
    for i in range(len(vals)):
        for j in range(i + 1, len(vals)):
            dist = max(
                min(abs(a - b), MOD - abs(a - b)) for a, b in zip(vals[i], vals[j])
            )
            if dist < 1:
                return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
