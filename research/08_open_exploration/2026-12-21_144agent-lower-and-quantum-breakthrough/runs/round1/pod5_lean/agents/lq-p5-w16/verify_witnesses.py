#!/usr/bin/env python3
"""Independent exact two-method verification of witnesses_raw.json.

Method 1 (direct cyclic coordinate): for every pair, some coordinate has
cyclic distance mod 7 >= 2, and all coordinates are in 0..6, all points distinct.
Method 2 (big-integer bitmask): index Z_7^d lexicographically; for each selected
point p build the integer bitmask adj[p] of all q conflicting with p; verify
(adj[p] & selected_mask) == (1 << p) for every selected p.
No floating point is used.  Run with:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witnesses.py
"""
import itertools
import json
import sys


def cyc7(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


def main(path="witnesses_raw.json"):
    with open(path) as f:
        data = json.load(f)
    all_ok = True
    for key, rec in data.items():
        d, M, raw = rec["d"], rec["M"], rec["points"]
        pts = [tuple(p) for p in raw]
        assert len(pts) == M, (key, "length")
        assert len(set(pts)) == M, (key, "duplicate")
        assert all(len(p) == d and all(0 <= c < 7 for c in p) for p in pts), (key, "range")
        # Method 1: direct cyclic coordinate test over every pair.
        bad = 0
        for i in range(M):
            for j in range(i + 1, M):
                if all(cyc7(pts[i][k], pts[j][k]) < 2 for k in range(d)):
                    bad += 1
        # Method 2: big-integer bitmask over the lexicographic vertex index.
        universe = list(itertools.product(range(7), repeat=d))
        idx = {p: i for i, p in enumerate(universe)}
        selected = 0
        for p in pts:
            selected |= 1 << idx[p]
        mask_bad = 0
        for p in pts:
            adj = 0
            for q in universe:
                if all(cyc7(p[k], q[k]) < 2 for k in range(d)):
                    adj |= 1 << idx[q]
            if (adj & selected) != (1 << idx[p]):
                mask_bad += 1
        ok = (bad == 0 and mask_bad == 0)
        all_ok = all_ok and ok
        print(f"{key}: d={d} M={M} method1_conflicts={bad} method2_mask_violations={mask_bad} PASS={ok}")
    print("ALL_PASS=", all_ok)
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
