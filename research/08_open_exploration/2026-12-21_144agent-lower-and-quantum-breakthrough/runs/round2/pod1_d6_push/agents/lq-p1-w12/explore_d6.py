"""Pair-cell structure and affine concentration scan of the d6 M=1120 start."""
from itertools import combinations
from pathlib import Path

import numpy as np

import d6lib

HERE = Path(__file__).resolve().parent
START = HERE.parents[1] / "START_d6_M1120.json"
doc, pl = d6lib.load_witness_json(START)
pts = np.array(pl, dtype=np.int64)
M = len(pts)
print("pairs: nonzero cells /49, max cell, chi2")
for a, b in combinations(range(6), 2):
    tab = np.zeros((7, 7), int)
    np.add.at(tab, (pts[:, a], pts[:, b]), 1)
    exp = M / 49
    chi2 = float(((tab - exp) ** 2 / exp).sum())
    print(" (%d,%d): nz=%d max=%d chi2=%.1f" % (a, b, int((tab > 0).sum()), int(tab.max()), chi2))
print()
print("affine concentration: min over c=1..6 of chi2 of (b - c*a mod7)")
for a, b in combinations(range(6), 2):
    best = []
    for c in range(1, 7):
        cnt = np.bincount((pts[:, b] - c * pts[:, a]) % 7, minlength=7)
        exp = M / 7
        chi2 = float(((cnt - exp) ** 2 / exp).sum())
        best.append((chi2, c, cnt.tolist()))
    best.sort()
    print(" (%d,%d): best c=%d chi2=%.1f cnt=%s" % (a, b, best[0][1], best[0][0], best[0][2]))
