#!/usr/bin/env python3
"""Assemble the exact witness data used by lq-p5-w16.lean.
Sources of each set:
  d=1 M=3 : hand-written {0,2,4}
  d=2 M=7 : linear code {(t, 2t mod 7) : t=0..6}
  d=2 M=10: randomized greedy independent-set search in C7 x C7
  d=3 M=33: exact ILP (SciPy/HiGHS MILP) max independent set in C7^3,
            feasibility with sum x = 33, optimal at 32.96s.
All sets are verified exactly (pure Python ints, two independent methods)
by verify_witnesses.py.  Run with:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_witnesses.py
"""
import json

S1 = [(0,), (2,), (4,)]
S2_7 = [(t, (2 * t) % 7) for t in range(7)]
S2_10 = [(5, 5), (5, 0), (3, 1), (0, 6), (6, 2),
         (3, 6), (0, 4), (4, 3), (1, 2), (2, 4)]
S3_33 = [(0, 1, 0), (0, 3, 1), (0, 4, 4), (0, 5, 2), (0, 6, 4),
         (1, 0, 2), (1, 2, 3), (1, 2, 5), (1, 4, 6), (1, 6, 0),
         (2, 2, 1), (2, 4, 2), (2, 4, 4), (2, 6, 5), (3, 1, 4),
         (3, 1, 6), (3, 4, 0), (3, 6, 1), (3, 6, 3), (4, 1, 2),
         (4, 3, 3), (4, 3, 5), (4, 6, 6), (5, 0, 4), (5, 1, 0),
         (5, 3, 1), (5, 5, 2), (5, 5, 4), (6, 0, 2), (6, 2, 3),
         (6, 2, 5), (6, 4, 6), (6, 6, 6)]
data = {
    "d1_M3": {"d": 1, "M": 3, "points": [list(p) for p in S1]},
    "d2_M7": {"d": 2, "M": 7, "points": [list(p) for p in S2_7]},
    "d2_M10": {"d": 2, "M": 10, "points": [list(p) for p in S2_10]},
    "d3_M33": {"d": 3, "M": 33, "points": [list(p) for p in S3_33]},
}
with open("witnesses_raw.json", "w") as f:
    json.dump(data, f, indent=1)
    f.write("\n")
print("wrote witnesses_raw.json")
