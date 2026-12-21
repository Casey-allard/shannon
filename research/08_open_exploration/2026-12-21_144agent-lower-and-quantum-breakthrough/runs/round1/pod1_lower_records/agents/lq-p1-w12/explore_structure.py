"""Deeper structure of d=7 M=3686 seed: marginals, pair distances, cluster geometry."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np

import d7lib

HERE = Path(__file__).resolve().parent
SEED = HERE.parents[4] / "seeds" / "d7_M3686.txt"
pts = np.array(d7lib.load_points_txt(SEED), dtype=np.int16)
M = len(pts)
flat = d7lib.points_to_flat(pts)

# joint 2D tables and chi-square-style nonuniformity
print("=== pair marginals ===")
pairs_info = []
for a, b in combinations(range(7), 2):
    tab = np.zeros((7, 7), dtype=np.int32)
    np.add.at(tab, (pts[:, a], pts[:, b]), 1)
    exp = M / 49.0
    chi2 = float(((tab - exp) ** 2 / exp).sum())
    pairs_info.append((chi2, a, b, tab))
pairs_info.sort(reverse=True, key=lambda t: t[0])
for chi2, a, b, tab in pairs_info[:8]:
    print("pair (%d,%d) chi2=%.1f" % (a, b, chi2))
    print(tab)

print("\n=== pairwise cyclic Chebyshev distance distribution ===")
# compute min/max over pairwise; M=3686 -> 13.6M pairs manageable in chunks
hist = np.zeros(8, dtype=np.int64)
mind = np.zeros(M, dtype=np.int8) + 7
# also count for each point near-neighbours (distance 2,3)
for s in range(0, M, 256):
    e = min(M, s + 256)
    diff = np.abs(pts[s:e, None, :].astype(np.int16) - pts[None, :, :].astype(np.int16))
    dist = np.minimum(diff, 7 - diff).max(axis=2)  # (chunk, M)
    for d in range(8):
        if d == 0:
            continue
        hist[d] += int((dist == d).sum())
    # exclude diagonal
print("ordered pair counts by Chebyshev distance (includes diagonal at 0):")
for d in range(1, 8):
    print("  dist=%d : %d ordered (i!=j) ; per-point avg %.3f" % (d, hist[d], hist[d] / M))
print("  diagonal: %d" % M)

# distance-2 graph degrees and structure: how many code points at Chebyshev distance 2 from each point
deg2 = np.zeros(M, dtype=np.int32)
for s in range(0, M, 256):
    e = min(M, s + 256)
    diff = np.abs(pts[s:e, None, :].astype(np.int16) - pts[None, :, :].astype(np.int16))
    dist = np.minimum(diff, 7 - diff).max(axis=2)
    deg2[s:e] = (dist == 2).sum(axis=1)
print("\nChebyshev-distance-2 degree: min %d max %d mean %.3f" % (deg2.min(), deg2.max(), deg2.mean()))
vals, cc = np.unique(deg2, return_counts=True)
print("deg2 histogram:", {int(a): int(b) for a, b in zip(vals, cc)})

# coordinates: for each axis, distribution of values conditional on parity? print all marginal arrays
print("\nmarginals:")
for ax in range(7):
    print(" axis %d:" % ax, [int((pts[:, ax] == k).sum()) for k in range(7)])

# check joint table of axes 5,6
tab56 = np.zeros((7, 7), dtype=np.int32)
np.add.at(tab56, (pts[:, 5], pts[:, 6]), 1)
print("\njoint table (axis5 rows, axis6 cols):")
print(tab56)

# check whether some coordinates are functions of others: entropy-ish stats
# check linear relations x_i + x_j + ... mod 7 small support?
print("\nlinear-form support sizes (number of residue classes used) for all subsets:")
from itertools import product
for a in range(7):
    # single
    pass
res = {}
for coeffs in [(1, 1, 0, 0, 0, 0, 0)]:
    pass

# For each pair, table of (x_i - x_j) mod 7
print("\npair difference tables (x_i - x_j mod 7):")
for a, b in combinations(range(7), 2):
    cnt = np.bincount((pts[:, a] - pts[:, b]) % 7, minlength=7)
    if cnt.max() > 1.5 * M / 7:
        print(" pair (%d,%d):" % (a, b), cnt.tolist())

summary = {
    "M": M,
    "chebyshev_distance_ordered_counts": {str(d): int(hist[d]) for d in range(1, 8)},
    "deg2_min": int(deg2.min()), "deg2_max": int(deg2.max()), "deg2_mean": float(deg2.mean()),
    "marginals": [[int((pts[:, ax] == k).sum()) for k in range(7)] for ax in range(7)],
    "pairs_chi2": [{"a": int(a), "b": int(b), "chi2": float(c)} for c, a, b, _ in pairs_info[:10]],
}
(HERE / "explore_structure_output.json").write_text(json.dumps(summary, indent=1) + "\n")
