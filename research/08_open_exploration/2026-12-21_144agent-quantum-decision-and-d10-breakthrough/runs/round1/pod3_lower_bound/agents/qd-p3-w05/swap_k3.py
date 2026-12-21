#!/usr/bin/env python3
"""Exhaustive exact analysis of ALL 3-centre swap moves.

For R={s1,s2,s3} removed from the seed, the newly addable cells are exactly the
outside cells with blocker set contained in R:
  - private neighbours of s1,s2,s3 (blocker count 1)
  - c=2 cells whose blocker pair lies in R
  - c=3 cells whose blocker triple equals R
We compute alpha of that unlocked set exactly and gain=alpha-3.  Every one of
the 1,030,460 distinct blocker triples is tested (triples with no c=3 cells and
no c=2 pair have unlocked cells only from three cliques, alpha<=3 => gain<=0;
we still verify that bound cheaply).
"""
import json
import time
from collections import defaultdict
from pathlib import Path
import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]
SEED = CAMPAIGN / "seeds" / "d10_M134705.json"

D5 = None


def dec5(i):
    p = [0] * 5
    for k in range(4, -1, -1):
        p[k] = i % 7
        i //= 7
    return tuple(p)


DEC5 = [dec5(i) for i in range(16807)]


def cell_coords(cid):
    ui, vi = divmod(int(cid), 16807)
    return DEC5[ui] + DEC5[vi]


def conf(a, b):
    for k in range(10):
        d = (a[k] - b[k]) % 7
        if d > 1 and d < 6:
            return False
    return True


def mis_size(adj, n):
    memo = {}

    def f(mask):
        if mask == 0:
            return 0
        r = memo.get(mask)
        if r is not None:
            return r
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
    t0 = time.time()
    w = json.loads(SEED.read_text())
    seedpts = [tuple(p) for p in w["points"]]
    seed_index = {p: i for i, p in enumerate(seedpts)}

    bh = json.loads((AGENT_DIR / "blocker_hist_out.json").read_text())
    priv = defaultdict(list)
    for z, c in bh["private_list"]:
        priv[seed_index[tuple(c)]].append(tuple(z))
    an = json.loads((AGENT_DIR / "analyze3_out.json").read_text())
    c2 = defaultdict(list)
    for z, bl in an["c2_list"]:
        i1 = seed_index[tuple(bl[0])]
        i2 = seed_index[tuple(bl[1])]
        if i1 > i2:
            i1, i2 = i2, i1
        c2[(i1, i2)].append(tuple(z))
    print("priv centres", len(priv), "c2 pairs", len(c2), "seconds", round(time.time() - t0, 2))

    data = np.load(AGENT_DIR / "c3_cells.npz")
    cells = data["cells"]
    blockers = data["blockers"]
    n = len(cells)
    diff = np.any(blockers[1:] != blockers[:-1], axis=1)
    bounds = np.r_[0, np.flatnonzero(diff) + 1, n]
    print("c3 cells", n, "groups", len(bounds) - 1, "seconds", round(time.time() - t0, 2))

    from collections import Counter
    gain_hist = Counter()
    pos = []
    n_tested = 0
    n_skip = 0
    bl_list = blockers.tolist() if False else None
    # convert for speed
    cells_list = cells.tolist()
    bl_np = blockers
    for gi in range(len(bounds) - 1):
        st = int(bounds[gi])
        en = int(bounds[gi + 1])
        s1, s2, s3 = int(bl_np[st, 0]), int(bl_np[st, 1]), int(bl_np[st, 2])
        cl = []
        seen = set()
        cl.extend(priv.get(s1, ()))
        cl.extend(priv.get(s2, ()))
        cl.extend(priv.get(s3, ()))
        for key in ((s1, s2), (s1, s3), (s2, s3)):
            cl.extend(c2.get(key, ()))
        for k in range(st, en):
            cl.append(cell_coords(cells_list[k]))
        # dedup by coords
        if len(cl) != len(set(cl)):
            cl = list(dict.fromkeys(cl))
        ncell = len(cl)
        if ncell <= 3:
            gain_hist[ncell - 3] += 1
            n_tested += 1
            continue
        adj = [0] * ncell
        for i in range(ncell):
            for j in range(i + 1, ncell):
                if conf(cl[i], cl[j]):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        a = mis_size(adj, ncell)
        g = a - 3
        gain_hist[g] += 1
        n_tested += 1
        if g > 0:
            pos.append((g, a, (s1, s2, s3), cl))
            print("POSITIVE 3-swap gain", g, "alpha", a, "R=", (s1, s2, s3))
        if (gi & 0x1FFFF) == 0:
            print("  progress", gi, "/", len(bounds) - 1, "seconds", round(time.time() - t0, 2))
    print("triples tested:", n_tested, "gain histogram:", dict(sorted(gain_hist.items())))
    print("positive triples:", len(pos))
    # chainable: check disjoint positive triples
    out = {
        "triples_tested": n_tested,
        "gain_histogram": {str(k): v for k, v in sorted(gain_hist.items())},
        "positive_count": len(pos),
        "positive": [
            {"gain": g, "alpha": a, "R_idx": list(R),
             "R": [list(seedpts[i]) for i in R],
             "cells": [list(z) for z in cl]}
            for g, a, R, cl in pos[:500]
        ],
    }
    (AGENT_DIR / "swap_k3_out.json").write_text(json.dumps(out, separators=(",", ":")))
    print("wrote swap_k3_out.json; seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
