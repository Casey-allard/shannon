#!/usr/bin/env python3
"""Exact structural analysis of the Round-2 d=6 M=1120 start witness."""
import json
import os
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))
SEEDS = os.path.normpath(os.path.join(
    HERE, "..", "..", "..", "..", "..", "seeds"))


def load_start():
    with open(START, "r", encoding="utf-8") as fh:
        obj = json.load(fh)
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    return obj, pts


def check_bitmask(pts, d=6):
    """Packed-bitmask occupied-set neighborhood check (exact)."""
    n = 7 ** d
    bits = bytearray((n + 7) // 8)
    offsets = np.array(list(np.ndindex(*([3] * d))), dtype=np.int16) - 1
    powers = (7 ** np.arange(d - 1, -1, -1)).astype(np.int64)
    for p in pts:
        pa = np.array(p, dtype=np.int16)
        idx = (((pa[None, :] + offsets) % 7) * powers[None, :]).sum(axis=1)
        for v in idx.tolist():
            bi, bj = divmod(v, 8)
            if bits[bi] & (1 << bj):
                return False, "conflict at %r" % (p,)
        pi = int((pa.astype(np.int64) * powers).sum())
        bits[pi // 8] |= 1 << (pi % 8)
    if sum(b.bit_count() for b in bits) != len(pts):
        return False, "duplicate"
    return True, "ok"


def check_direct(pts, d=6):
    arr = np.array(pts, dtype=np.int16)
    N = len(pts)
    for start in range(0, N, 256):
        blk = arr[start:start + 256]
        diff = np.abs(blk[:, None, :] - arr[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        bad = np.all(diff <= 1, axis=2)
        for i in range(blk.shape[0]):
            bad[i, start + i] = False
        if bad.any():
            return False, "conflict in chunk %d" % start
    return True, "ok"


def main():
    obj, pts = load_start()
    M = len(pts)
    out = {"start_file": START, "M": M, "witness_id": obj.get("witness_id")}
    assert len(set(pts)) == M

    ok1, m1 = check_bitmask(pts)
    ok2, m2 = check_direct(pts)
    out["check_bitmask"] = {"ok": ok1, "msg": m1}
    out["check_direct"] = {"ok": ok2, "msg": m2}
    print("check_bitmask", ok1, m1, "| check_direct", ok2, m2)

    arr = np.array(pts, dtype=np.int16)
    d = 6

    # 1D fiber occupancy
    one_d = {}
    for c in range(d):
        cnt = Counter(int(v) for v in arr[:, c])
        one_d[str(c)] = [cnt.get(t, 0) for t in range(7)]
    out["one_d_slice_counts"] = one_d

    # 2D occupancy for all coordinate pairs: support size, min/max, sorted counts
    two_d = {}
    for a, b in combinations(range(d), 2):
        cnt = Counter()
        for x, y in zip(arr[:, a], arr[:, b]):
            cnt[(int(x), int(y))] += 1
        vals = [cnt.get((i, j), 0) for i in range(7) for j in range(7)]
        two_d["%d,%d" % (a, b)] = {
            "nonzero_cells": sum(1 for v in vals if v > 0),
            "min_nonzero": min(v for v in vals if v > 0) if any(vals) else 0,
            "max": max(vals),
            "counts": sorted([v for v in vals if v > 0], reverse=True),
        }
    out["two_d_pair_stats"] = two_d

    # Split candidates: choose tail coordinates = pair with fewest occupied cells
    sparse = sorted(two_d.items(), key=lambda kv: (kv[1]["nonzero_cells"], kv[1]["max"]))
    out["sparsest_pairs"] = [(k, v["nonzero_cells"], v["max"]) for k, v in sparse[:6]]

    # For each candidate tail pair, prefix multiplicity hist
    for key in [sparse[0][0]]:
        a, b = map(int, key.split(","))
        tail_coords = (a, b)
        pref_coords = [c for c in range(d) if c not in tail_coords]
        tails_by_pref = defaultdict(list)
        for p in pts:
            tails_by_pref[tuple(p[c] for c in pref_coords)].append((p[a], p[b]))
        mult = Counter(len(v) for v in tails_by_pref.values())
        out["candidate_tail_%d_%d" % (a, b)] = {
            "tail_coords": [a, b],
            "prefix_coords": pref_coords,
            "distinct_prefixes": len(tails_by_pref),
            "prefix_multiplicity_histogram": dict(sorted(mult.items())),
            "tail_pattern_histogram": [
                {"tails": [list(t) for t in sorted(pat)], "num_prefixes": c}
                for pat, c in Counter(tuple(sorted(v)) for v in tails_by_pref.values()).most_common(20)
            ],
        }

    print(json.dumps(out, indent=2))
    with open(os.path.join(HERE, "start_analysis.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
