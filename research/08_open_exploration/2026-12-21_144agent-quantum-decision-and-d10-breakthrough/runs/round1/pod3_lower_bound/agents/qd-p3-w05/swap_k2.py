#!/usr/bin/env python3
"""Exhaustive exact analysis of 2-centre swap moves.

Remove R={s1,s2} from the seed.  Cells that become addable are exactly those
whose entire blocker set lies in R:
  - private neighbours of s1 and of s2 (from blocker_hist_out.json)
  - c=2 cells with blocker pair exactly {s1,s2} (from analyze3_out.json)
We compute alpha of that unlocked set exactly (conflict graph is tiny) and
gain = alpha - 2.  Every pair with a c=2 cell is tested; pairs without c=2
cells have alpha<=2 (private sets are cliques) so gain<=0.
"""
import json
from collections import defaultdict
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent


def conf(a, b):
    for k in range(10):
        d = (a[k] - b[k]) % 7
        if d > 1 and d < 6:
            return False
    return True


def mis_size(adj, n):
    """exact MIS size of graph on n<=~12 vertices given adjacency bitmasks."""
    # branch and bound with memo on mask
    memo = {}

    def f(mask):
        if mask == 0:
            return 0
        if mask in memo:
            return memo[mask]
        # pick vertex with max degree inside mask (simple branching)
        best_v = -1
        best_d = -1
        mm = mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            d = (adj[v] & mask).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
            mm ^= lsb
        v = best_v
        a = f(mask & ~(1 << v))
        b = 1 + f(mask & ~(1 << v) & ~adj[v])
        r = a if a > b else b
        memo[mask] = r
        return r

    return f((1 << n) - 1)


def main():
    bh = json.loads((AGENT_DIR / "blocker_hist_out.json").read_text())
    an = json.loads((AGENT_DIR / "analyze3_out.json").read_text())
    priv = defaultdict(list)
    for z, c in bh["private_list"]:
        priv[tuple(c)].append(tuple(z))
    pairs = defaultdict(list)
    for z, bl in an["c2_list"]:
        b1, b2 = tuple(bl[0]), tuple(bl[1])
        pairs[(b1, b2)].append(tuple(z))
    print("centres with private:", len(priv), "c2 blocker pairs:", len(pairs))
    # sanity: pair keys unordered with b1<b2? 
    canon = {}
    for (b1, b2), zs in pairs.items():
        key = (b1, b2) if b1 < b2 else (b2, b1)
        canon.setdefault(key, []).extend(zs)
    print("canonical c2 pairs:", len(canon))

    gain_hist = defaultdict(int)
    best = []
    pos_pairs = []
    n_tested = 0
    for (s1, s2), c2cells in canon.items():
        cells = []
        seen = set()
        for z in priv.get(s1, []) + priv.get(s2, []) + c2cells:
            if z not in seen:
                seen.add(z)
                cells.append(z)
        n = len(cells)
        adj = [0] * n
        for i in range(n):
            for j in range(i + 1, n):
                if conf(cells[i], cells[j]):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        a = mis_size(adj, n)
        g = a - 2
        gain_hist[g] += 1
        n_tested += 1
        if g > 0:
            pos_pairs.append((g, s1, s2, cells, a))
            if len(best) < 20:
                best.append((g, s1, s2, a, n))
    print("pairs tested:", n_tested, "gain histogram:", dict(sorted(gain_hist.items())))
    pos_pairs.sort(key=lambda x: -x[0])
    print("positive-gain pairs:", len(pos_pairs))
    for g, s1, s2, cells, a in pos_pairs[:20]:
        print("  gain", g, "alpha", a, "ncell", len(cells), "R=", s1, s2)
    # distribution of positive gains
    pg = defaultdict(int)
    for item in pos_pairs:
        pg[item[0]] += 1
    print("positive gain distribution:", dict(sorted(pg.items())))

    out = {
        "pairs_tested": n_tested,
        "gain_histogram": {str(k): v for k, v in sorted(gain_hist.items())},
        "positive_pairs": len(pos_pairs),
        "positive_gain_distribution": {str(k): v for k, v in sorted(pg.items())},
        "top_positive": [
            {"gain": g, "alpha": a, "R": [list(s1), list(s2)], "ncell": len(cells),
             "cells": [list(z) for z in cells]}
            for g, s1, s2, cells, a in pos_pairs[:200]
        ],
    }
    (AGENT_DIR / "swap_k2_out.json").write_text(json.dumps(out, separators=(",", ":")))
    print("wrote swap_k2_out.json")


if __name__ == "__main__":
    main()
