#!/usr/bin/env python3
"""Exact enumeration of all maximal independent sets of C7^2 (49 cells).
Uses Bron-Kerbosch on the complement graph; deterministic.  Writes the
full list to mis_c7sq.json and a size summary to mis_c7sq_summary.json."""
import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
n = 49


def cyc(a, b):
    return min(abs(a - b), 7 - abs(a - b))


adj = [0] * n
for a in range(7):
    for b in range(7):
        i = a * 7 + b
        m = 0
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                if da == 0 and db == 0:
                    continue
                j = ((a + da) % 7) * 7 + ((b + db) % 7)
                m |= 1 << j
        adj[i] = m
comp = [((1 << n) - 1) & ~(adj[i] | (1 << i)) for i in range(n)]
maxsets = []


def bk(R, P, X):
    if P == 0 and X == 0:
        maxsets.append(R)
        return
    U = P | X
    bestu = -1
    best = -1
    uu = U
    while uu:
        lb = uu & -uu
        u = lb.bit_length() - 1
        uu ^= lb
        c = (P & comp[u]).bit_count()
        if c > best:
            best = c
            bestu = u
    pu = P & ~comp[bestu]
    while pu:
        lb = pu & -pu
        v = lb.bit_length() - 1
        pu ^= lb
        bk(R | (1 << v), P & comp[v], X & comp[v])
        P &= ~(1 << v)
        X |= 1 << v


def show(m):
    return [(i // 7, i % 7) for i in range(n) if (m >> i) & 1]


def main():
    bk(0, (1 << n) - 1, 0)
    hist = Counter(m.bit_count() for m in maxsets)
    out = {
        "graph": "C7^2 = C7 strong product C7 on 49 cells",
        "num_maximal_independent_sets": len(maxsets),
        "size_histogram": {str(k): v for k, v in sorted(hist.items())},
        "alpha_C7_sq": max(hist),
        "num_maximum_size_10": hist[10],
        "all_sets_verified_independent": None,
    }
    # exact self-check of each enumerated set
    allok = True
    for m in maxsets:
        mm = m
        while mm:
            lb = mm & -mm
            v = lb.bit_length() - 1
            mm ^= lb
            if m & (adj[v] & ~0):
                allok = False
                break
        if not allok:
            break
    out["all_sets_verified_independent"] = allok
    print(json.dumps(out, indent=2))
    with open(os.path.join(HERE, "mis_c7sq_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    with open(os.path.join(HERE, "mis_c7sq.json"), "w", encoding="utf-8") as fh:
        json.dump([show(m) for m in maxsets], fh)


if __name__ == "__main__":
    main()
