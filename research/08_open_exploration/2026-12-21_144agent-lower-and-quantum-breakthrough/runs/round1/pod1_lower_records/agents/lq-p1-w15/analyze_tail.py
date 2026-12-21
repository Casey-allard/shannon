#!/usr/bin/env python3
"""Tail-structure analysis of the d=7 M=3686 seed.

Focus: coordinates (5,6) as 2D tail over a 5D prefix; 1D occupancy tables;
multiplicities of prefixes; P4-like substructures.
"""
import json
import os
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds"))


def load(name, d):
    pts = []
    with open(os.path.join(SEEDS, name), "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = tuple(int(t) for t in s.split())
            assert len(row) == d
            pts.append(row)
    return pts


def main():
    pts = load("d7_M3686.txt", 7)
    M = len(pts)
    out = {"M": M}

    # 2D tail occupancy for all coordinate pairs, report sorted cell counts
    for a, b in [(5, 6), (4, 5), (4, 6), (0, 1), (0, 5), (3, 5)]:
        mat = np.zeros((7, 7), dtype=np.int64)
        for p in pts:
            mat[p[a], p[b]] += 1
        out["tail_%d_%d" % (a, b)] = {
            "matrix": mat.tolist(),
            "nonzero_cells": int((mat > 0).sum()),
            "counts": sorted([int(v) for v in mat.flatten() if v > 0], reverse=True),
        }

    # prefix multiplicities over first 5 coordinates
    pref = Counter(p[:5] for p in pts)
    out["distinct_prefixes_5d"] = len(pref)
    out["prefix_multiplicity_histogram"] = dict(sorted(Counter(pref.values()).items()))
    tail_by_pref = defaultdict(list)
    for p in pts:
        tail_by_pref[p[:5]].append((p[5], p[6]))
    # which prefixes are in the balanced part? Check tail patterns used
    tail_pattern_counts = Counter(tuple(sorted(v)) for v in tail_by_pref.values())
    out["top_tail_patterns_by_prefix"] = [
        {"pattern": [list(x) for x in pat], "num_prefixes": c}
        for pat, c in tail_pattern_counts.most_common(20)
    ]

    # 2D tail (5,6): group points by cell and get distinct prefixes in each
    by_cell = defaultdict(set)
    for p in pts:
        by_cell[(p[5], p[6])].add(p[:5])
    out["cell_prefix_counts"] = {
        "%d,%d" % k: len(v) for k, v in sorted(by_cell.items())
    }
    # prefix overlaps between adjacent tail cells
    cells = sorted(by_cell)
    overlaps = {}
    for i in range(len(cells)):
        for j in range(i + 1, len(cells)):
            a, b = cells[i], cells[j]
            inter = len(by_cell[a] & by_cell[b])
            if inter:
                overlaps["%d,%d|%d,%d" % (a + b)] = inter
    out["adjacent_cell_prefix_overlaps_nonempty"] = overlaps
    out["num_cell_pairs_pref_overlap"] = len(overlaps)

    # Check whether each prefix has a tail pattern satisfying: for same prefix,
    # distinct tails must be at cyclic distance >=2 in at least one coordinate.
    # Histogram of tail set sizes
    out["tailset_size_hist"] = dict(sorted(Counter(len(v) for v in tail_by_pref.values()).items()))

    # distribution of the 2D tail values among the "heavy" cells
    counts56 = np.zeros((7, 7), dtype=np.int64)
    for p in pts:
        counts56[p[5], p[6]] += 1
    out["counts56"] = counts56.tolist()

    # For each fixed coord5 value, occupancy across coord6
    out["coord5_rows"] = {str(a): counts56[a].tolist() for a in range(7)}
    # Support of the 21 nonzero tail cells
    support = [[int(a), int(b)] for a in range(7) for b in range(7) if counts56[a, b] > 0]
    out["tail56_support"] = support

    # Check whether the 21 support cells are independent in C7 x C7?
    # A 2D tail support T must have no two cells at cyclic distance <=1 in both coords.
    bad = []
    for i in range(len(support)):
        for j in range(i + 1, len(support)):
            a, b = support[i], support[j]
            if max(min(abs(a[0] - b[0]), 7 - abs(a[0] - b[0])),
                   min(abs(a[1] - b[1]), 7 - abs(a[1] - b[1]))) <= 1:
                bad.append((a, b))
    out["tail56_support_conflicts"] = bad[:10]
    out["tail56_support_is_independent"] = len(bad) == 0

    # 2D slice counts of first five coordinates conditional on tail support:
    # how many distinct prefixes overall and how many points per prefix
    out["points_per_prefix_minmax"] = [
        min(len(v) for v in tail_by_pref.values()),
        max(len(v) for v in tail_by_pref.values()),
    ]

    # How many points in each 1D slice of coordinate 5,6 combination:
    # tails by 7x7 matrix already.

    # Check the first 5 coordinates projection: is it independent in Z7^5?
    pref5 = [p[:5] for p in pts]
    arr = np.array(pref5, dtype=np.int16)
    d = 5
    offsets = np.array(list(np.ndindex(*([3] * d))), dtype=np.int16) - 1
    powers = (7 ** np.arange(d - 1, -1, -1)).astype(np.int64)
    n = 7 ** d
    bits = bytearray((n + 7) // 8)
    conflict = False
    for p in arr:
        idx = (((p[None, :] + offsets) % 7) * powers[None, :]).sum(axis=1)
        for v in idx.tolist():
            byte_i, bit_i = divmod(v, 8)
            if bits[byte_i] & (1 << bit_i):
                conflict = True
                break
        if conflict:
            break
        pidx = int((p.astype(np.int64) * powers).sum())
        bits[pidx // 8] |= 1 << (pidx % 8)
    out["projection_5d_has_duplicate_or_conflict"] = conflict
    out["distinct_projection_5d"] = len(set(tuple(int(x) for x in p) for p in pref5))

    print(json.dumps(out, indent=2))
    with open(os.path.join(HERE, "tail_analysis.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
