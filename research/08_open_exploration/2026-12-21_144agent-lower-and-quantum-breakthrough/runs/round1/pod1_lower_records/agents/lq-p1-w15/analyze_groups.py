#!/usr/bin/env python3
"""Group decomposition of the d=7 M=3686 seed by 2D tail cell (coords 5,6)."""
import json
import os
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds"))
D5 = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt"))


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


def is_indep(pts, d):
    """Exact Z7^d conflict check on a small list."""
    s = set(pts)
    offsets = []
    import itertools
    for off in itertools.product((-1, 0, 1), repeat=d):
        if off == (0,) * d:
            continue
        offsets.append(off)
    for p in pts:
        for off in offsets:
            q = tuple((p[i] + off[i]) % 7 for i in range(d))
            if q in s:
                return False, (p, q, off)
    return True, None


def main():
    pts = load("d7_M3686.txt", 7)
    d5 = load("d5_M367.txt", 5)
    d5set = set(d5)
    out = {"M7": len(pts), "M5seed": len(d5set)}

    # group by 5-prefix
    tail_by_pref = defaultdict(list)
    for p in pts:
        tail_by_pref[p[:5]].append((p[5], p[6]))
    # pattern -> prefix set
    by_pattern = defaultdict(set)
    for pref, tails in tail_by_pref.items():
        by_pattern[tuple(sorted(tails))].add(pref)
    out["patterns"] = []
    for pat, prefs in sorted(by_pattern.items(), key=lambda kv: -len(kv[1]) * len(kv[0])):
        ok, wit = is_indep(list(prefs), 5)
        patset = set(pat)
        # is this pattern an independent set in Z7^2?
        ok2, wit2 = is_indep(list(patset), 2)
        inter_d5 = len(prefs & d5set)
        out["patterns"].append({
            "tail_pattern": [list(t) for t in pat],
            "tail_size": len(pat),
            "num_prefixes": len(prefs),
            "product": len(pat) * len(prefs),
            "prefixes_independent_in_Z7^5": ok,
            "witness": None if ok else [list(wit[0]), list(wit[1])],
            "tail_independent_in_Z7^2": ok2,
            "prefix_intersection_with_d5_seed": inter_d5,
        })

    # Per-cell prefix sets S_t and their sizes
    S = defaultdict(set)
    for p in pts:
        S[(p[5], p[6])].add(p[:5])
    cells = sorted(S)
    out["cell_sizes"] = {"%d,%d" % c: len(S[c]) for c in cells}
    out["cell_independence_in_Z7^5"] = {}
    out["cell_intersection_with_d5_seed"] = {}
    out["cell_equals_d5_seed"] = []
    for c in cells:
        ok, _ = is_indep(list(S[c]), 5)
        out["cell_independence_in_Z7^5"]["%d,%d" % c] = ok
        out["cell_intersection_with_d5_seed"]["%d,%d" % c] = len(S[c] & d5set)
        if len(S[c]) == len(d5set) and S[c] == d5set:
            out["cell_equals_d5_seed"].append("%d,%d" % c)

    # pairwise tail conflict matrix and cross-independence check
    def conflict_tail(a, b):
        return (min(abs(a[0] - b[0]), 7 - abs(a[0] - b[0])) <= 1 and
                min(abs(a[1] - b[1]), 7 - abs(a[1] - b[1])) <= 1)

    pair_checks = []
    for i in range(len(cells)):
        for j in range(i + 1, len(cells)):
            a, b = cells[i], cells[j]
            if conflict_tail(a, b):
                # Need no p in S[a], q in S[b] with p-q in S^5.
                close = 0
                for p in S[a]:
                    for q in S[b]:
                        if all(min(abs(p[k] - q[k]), 7 - abs(p[k] - q[k])) <= 1 for k in range(5)):
                            close += 1
                pair_checks.append({
                    "cells": ["%d,%d" % a, "%d,%d" % b],
                    "tail_conflict": True,
                    "close_prefix_pairs": close,
                })
    out["conflicting_tail_pairs"] = pair_checks
    out["all_conflicting_tail_pairs_compatible"] = all(x["close_prefix_pairs"] == 0 for x in pair_checks)

    # sizes of S_t for a fixed tail t: number of points with that tail = |S_t|
    out["num_cells"] = len(cells)
    out["total_check"] = sum(len(S[c]) for c in cells)

    print(json.dumps(out, indent=2))
    with open(os.path.join(HERE, "group_analysis.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
