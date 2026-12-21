"""Analyze the d=8 M=12143 seed structure and exactly verify it."""
import os
import sys
import time

import numpy as np

import z7lib

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))


def main():
    print("seed:", SEED)
    print("sha256:", z7lib.sha256_file(SEED))
    pts = z7lib.load_points_txt(SEED)
    d = len(pts[0])
    n = len(pts)
    print("M=%d d=%d" % (n, d))
    P = np.array(pts, dtype=np.int64)
    print("coord min/max:", P.min(0).tolist(), P.max(0).tolist())
    # exact verification both ways
    t0 = time.time()
    ok2, m2 = z7lib.direct_verify(pts, d)
    print("direct verify:", ok2, m2, "%.2fs" % (time.time() - t0))
    t0 = time.time()
    ok1, m1 = z7lib.bitmask_verify(pts, d)
    print("bitmask verify:", ok1, m1, "%.2fs" % (time.time() - t0))
    # coordinate histograms
    for j in range(d):
        cnt = np.bincount(P[:, j], minlength=7)
        print("coord %d counts:" % j, cnt.tolist())
    # prefix slice histograms for first k coords
    for k in range(1, 5):
        keys = P[:, :k] @ (7 ** np.arange(k))
        vals, counts = np.unique(keys, return_counts=True)
        print("prefix k=%d: distinct slices=%d min=%d max=%d mean=%.2f hist=%s" % (
            k, len(vals), counts.min(), counts.max(), counts.mean(),
            np.bincount(counts).tolist()[:12]))
    # suffix slice histograms
    for k in range(1, 4):
        keys = P[:, -k:] @ (7 ** np.arange(k))
        vals, counts = np.unique(keys, return_counts=True)
        print("suffix k=%d: distinct slices=%d min=%d max=%d mean=%.2f" % (
            k, len(vals), counts.min(), counts.max(), counts.mean()))
    # pair-difference statistics: for each coord, how often |diff| cyclic = 0,1,2,3
    rng = np.random.default_rng(0)
    idx = rng.integers(0, n, size=(20000, 2))
    diff = P[idx[:, 0]] - P[idx[:, 1]]
    cyc = np.minimum(diff % 7, (-diff) % 7)
    for j in range(d):
        print("pair coord %d cyclic-dist hist:" % j, np.bincount(cyc[:, j], minlength=4).tolist())
    # translation invariance tests: count how many pts whose +e_j image is in S
    flatidx = P @ (7 ** np.arange(d))
    S = set(int(v) for v in flatidx)
    for j in range(d):
        shifted = P.copy()
        shifted[:, j] = (shifted[:, j] + 1) % 7
        sidx = shifted @ (7 ** np.arange(d))
        inside = sum(1 for v in sidx if int(v) in S)
        print("translation e_%d invariance: %d/%d" % (j, inside, n))
    # pairwise conflict symmetry of coordinate positions: do dims 0..7 play equal role?
    # projections: distinct values in pair (i,j) and fiber counts
    for (i, j) in [(0, 1), (0, 7), (1, 2), (6, 7), (0, 2)]:
        keys = P[:, i] * 7 + P[:, j]
        cnt = np.bincount(keys, minlength=49)
        print("pair (%d,%d) occupancy min/max/nonzero: %d %d %d" % (
            i, j, cnt.min(), cnt.max(), int((cnt > 0).sum())))


if __name__ == "__main__":
    main()
