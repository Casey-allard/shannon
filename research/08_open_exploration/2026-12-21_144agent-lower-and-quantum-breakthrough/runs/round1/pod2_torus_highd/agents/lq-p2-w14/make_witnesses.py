#!/usr/bin/env python3
"""Rebuild exact rational continuous-torus witnesses for the cyclic-family
packings found by lq-p2-w14 and verify them with the shared Pod-2 exact tool.

Run from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_witnesses.py
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "tools"))
from pod2_exact import verify_witness_file  # noqa: E402

# (d, M, c) ; points are t=0..M-1, x_i(t) = 7*((t*c_i) mod M)/(2M) in [0,7/2)
CASES = [
    (3, 31, [1, 3, 9]),
    (4, 105, [15, 5, 9, 32]),
    (5, 325, [160, 146, 24, 113, 74]),
    (6, 1050, [250, 73, 300, 445, 285, 511]),
]

METHOD = {
    3: "exhaustive rank-1 cyclic set-cover (bitmask branch-and-bound), M=31 is the exact maximum",
    4: "exhaustive rank-1 cyclic set-cover (bitmask branch-and-bound), M=105 is the exact maximum",
    5: "randomized greedy + 1-swap local search on exact bitmask cover; best cyclic packing found (not exhaustive)",
    6: "randomized greedy + 1-swap local search on exact bitmask cover; best cyclic packing found (not exhaustive)",
}


def build_points(M, c):
    d = len(c)
    pts = []
    for t in range(M):
        pts.append([str(Fraction(7 * ((t * ci) % M), 2 * M)) for ci in c])
    assert d == len(c)
    return pts


def main():
    summary = []
    for d, M, c in CASES:
        g = 0
        from math import gcd
        for x in c:
            g = gcd(g, x)
        assert gcd(g, M) == 1, (d, M, c)
        pts = build_points(M, c)
        obj = {
            "witness_id": f"pod2-w14-cyclic-d{d}-M{M}-v1",
            "kind": "continuous_torus",
            "d": d,
            "claimed_M": M,
            "points": pts,
            "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w14",
                       "method": "rank-1 cyclic subgroup x_i(t)=7*((t*c_i) mod M)/(2M) mod 7/2, "
                                 f"M={M}, c={c}; " + METHOD[d]},
            "notes": "Exact rational cyclic-subgroup torus packing. Pairwise cyclic L_inf >= 1 "
                     "verified with fractions.Fraction.",
        }
        path = HERE / f"witness_d{d}_M{M}_cyclic.json"
        path.write_text(json.dumps(obj, indent=1) + "\n")
        r = verify_witness_file(path)
        row = {"file": path.name, "ok": r["ok"], "sha256": r["sha256"],
               "verification": r["verification"], "bound": r["bound"]}
        print(json.dumps(row))
        summary.append(row)
    (HERE / "verification_summary.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
