#!/usr/bin/env python3
"""Tail-pattern compatibility structure of the d=7 M=3686 seed."""
import json
import os
from collections import defaultdict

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


def cyc(a, b):
    return min(abs(a - b), 7 - abs(a - b))


def conflict2(t, u):
    return cyc(t[0], u[0]) <= 1 and cyc(t[1], u[1]) <= 1


def close5(p, q):
    return all(cyc(p[k], q[k]) <= 1 for k in range(5))


def main():
    pts = load("d7_M3686.txt", 7)
    d5 = set(load("d5_M367.txt", 5))
    tail_by_pref = defaultdict(list)
    for p in pts:
        tail_by_pref[p[:5]].append((p[5], p[6]))
    by_pattern = defaultdict(set)
    for pref, tails in tail_by_pref.items():
        by_pattern[tuple(sorted(tails))].add(pref)

    pats = sorted(by_pattern, key=lambda t: (-len(by_pattern[t]) * len(t), -len(t)))
    names = {}
    for i, pat in enumerate(pats):
        names[pat] = "P%d" % i
    info = []
    for i, pat in enumerate(pats):
        info.append({
            "name": names[pat],
            "tail_size": len(pat),
            "num_prefixes": len(by_pattern[pat]),
            "pattern": [list(x) for x in pat],
        })
    out = {"groups": info}

    # compatibility between tail patterns
    compat = {}
    for i in range(len(pats)):
        for j in range(i + 1, len(pats)):
            a, b = pats[i], pats[j]
            compatible = not any(conflict2(t, u) for t in a for u in b)
            # check whether union of prefix sets is independent in Z7^5
            UA = by_pattern[a] | by_pattern[b]
            # verify no close pair (exact)
            bad = 0
            for p in by_pattern[a]:
                for q in by_pattern[b]:
                    if close5(p, q):
                        bad += 1
            # also within same groups known independent
            compat["%s-%s" % (names[a], names[b])] = {
                "tail_compatible": compatible,
                "cross_close_prefix_pairs": bad,
                "union_prefixes": len(UA),
                "union_independent": bad == 0,
            }
    out["pair_compat"] = compat
    out["tail_compatible_pairs"] = [k for k, v in compat.items() if v["tail_compatible"]]

    # check all unions of groups that contain P_B etc against d5 seed
    A = by_pattern[pats[0]]
    out["group_names"] = {names[p]: {"tail_size": len(p), "num_prefixes": len(by_pattern[p])} for p in pats}
    # union of the two tail-compatible big groups through T10 structure
    # find which groups carry tail T2A={(4,0),(6,1)} and T8
    out["tail_cell_to_groups"] = {}
    cell_groups = defaultdict(list)
    for pat in pats:
        for t in pat:
            cell_groups[t].append(names[pat])
    for t in sorted(cell_groups):
        out["tail_cell_to_groups"]["%d,%d" % t] = cell_groups[t]

    # For each pattern group, which points lie in d5 seed
    overlap_d5 = {names[p]: len(by_pattern[p] & d5) for p in pats}
    out["overlap_with_d5_seed"] = overlap_d5

    # Candidate unions: for each pair with tail_compatible False, the union
    # is an independent set in Z7^5. Compare to d5 seed.
    unions = {}
    for i in range(len(pats)):
        for j in range(i + 1, len(pats)):
            a, b = pats[i], pats[j]
            if compat["%s-%s" % (names[a], names[b])]["tail_compatible"]:
                continue
            U = by_pattern[a] | by_pattern[b]
            unions["%s+%s" % (names[a], names[b])] = {
                "size": len(U),
                "equals_d5_seed": U == d5,
                "intersection_d5": len(U & d5),
            }
    out["incompatible_unions"] = unions

    print(json.dumps(out, indent=2))
    with open(os.path.join(HERE, "compat_analysis.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
