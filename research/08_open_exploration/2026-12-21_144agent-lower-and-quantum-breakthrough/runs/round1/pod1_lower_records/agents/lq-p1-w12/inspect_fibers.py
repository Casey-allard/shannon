"""Inspect the (x5,x6)-fiber structure of the d=7 M=3686 seed and compare with d5 seed."""
import json
from pathlib import Path

import numpy as np

import d7lib

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
pts = np.array(d7lib.load_points_txt(ROOT / "seeds" / "d7_M3686.txt"), dtype=np.int32)
pts5 = np.array(d7lib.load_points_txt(ROOT / "seeds" / "d5_M367.txt", ndim=5), dtype=np.int32)
M = len(pts)

cells = {}
for p in pts:
    cells.setdefault((int(p[5]), int(p[6])), []).append(tuple(int(c) for c in p[:5]))
print("nonzero (x5,x6) cells: %d" % len(cells))
for k in sorted(cells, key=lambda k: -len(cells[k])):
    print("  cell %s size %d" % (str(k), len(cells[k])))

# big cells = those with size > 100
big = {k: set(v) for k, v in cells.items() if len(v) > 100}
print("\nbig cells:", sorted(big, key=lambda k: -len(big[k])))

def norm(S):
    """Translate so lexicographically smallest point -> 0. Return frozenset or None if not a set."""
    pts_ = sorted(S)
    b = np.array(pts_[0])
    return frozenset(tuple((np.array(x) - b) % 7) for x in pts_)

n_rows = {}
for k, S in big.items():
    n_rows[k] = norm(S)

ns = norm(set(map(tuple, pts5)))
print("\nnormalized d5 seed size:", len(ns))
for k in sorted(big):
    same = n_rows[k] == ns
    print("  fiber %s norm-equal-to-d5-seed: %s (size %d)" % (str(k), same, len(big[k])))
# pairwise equal up to translation
keys = sorted(big)
print("\npairwise translation-equivalence among big fibers:")
for i, a in enumerate(keys):
    eq = [b for b in keys[i+1:] if n_rows[a] == n_rows[b]]
    print("  ", a, "==", eq)
# unions / intersections after normalization
from collections import Counter
alln = Counter()
for k in keys:
    for x in n_rows[k]:
        alln[x] += 1
print("\nnormalized big-fiber multiset: %d distinct normalized points; frequency histogram:" % len(alln))
print({int(v): int(c) for v, c in sorted(Counter(alln.values()).items())})

# Are big fibers all translates of a common set? compare against largest (4,2)
ref = n_rows[(4, 2)]
print("\nref fiber (4,2) normalized size:", len(ref))
for k in keys:
    print("  ", k, "diff vs ref:", len(n_rows[k] ^ ref), "inter", len(n_rows[k] & ref))

# For each big fiber, check whether its set is exactly a subset of a translate of the d5 seed
# crude: try all 7^5 translations of d5 seed and find max overlap
print("\ntranslation overlap of each big fiber with d5 seed:")
flatseed = np.zeros(7 ** 5, dtype=np.int8)
for x in pts5:
    flatseed[d7lib.flat(tuple(int(c) for c in x) + (0, 0))] = 1
# d7lib.flat uses 7 coords; write 5-dim flat helper
def flat5(x):
    return int(sum(int(x[j]) * (7 ** j) for j in range(5)))
seed_set = set(tuple(int(c) for c in x) for x in pts5)
res = {}
for k in keys:
    S = big[k]
    sl = list(S)
    best = 0
    # candidate translations: map some point of S to some point of seed; 367*len(S) ~ 130k translations each intersection cost...
    # cheaper: for each s in S, t = seedpoint - s for each seedpoint -> test a few? do all via hashing sets
    cand = set()
    for x in sl[:10]:
        for y in list(seed_set)[:60]:
            cand.add(tuple((np.array(y) - np.array(x)) % 7))
    for t in cand:
        inter = sum(1 for x in sl if tuple((np.array(x) + np.array(t)) % 7) in seed_set)
        if inter > best:
            best = inter
    res[str(k)] = {"size": len(S), "best_translate_overlap_with_d5_seed": int(best)}
    print("  fiber %s size %d best overlap with translate(d5 seed) = %d" % (str(k), len(S), best))

(HERE / "inspect_fibers_output.json").write_text(json.dumps({
    "cells": {str(k): len(v) for k, v in sorted(cells.items())},
    "big_cells": [list(k) for k in keys],
    "fiber_seed_overlap": res,
}, indent=1) + "\n")
