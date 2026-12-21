#!/usr/bin/env python3
"""Build a rich pool of candidate inner slices (canonical gadget named sets,
I\\A hole slices for all subsets A of the 8 private centres, and maximal
independent sets of the hole H(A)) and price them against every allowed region
of the canonical-PS M=134753 witness.

If any pool option strictly larger than the current slice fits in a coset's
allowed region, replacing that slice gives a strictly larger valid code.
"""
from __future__ import annotations

import collections
import itertools
import json
import time
from pathlib import Path

from outerlib import (
    NVERT, OFFS5, OMASK, bitmask, closed_neighborhood_mask, is_independent_bits,
    popcount, points_from_mask,
)

HERE = Path(__file__).resolve().parent
CAMP = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
BASE = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/input_w09_base_data.json"


def build_pool():
    with open(BASE) as f:
        bd = json.load(f)
    raw = {k: bitmask(bd[k]) for k in ["canonical_PS_I5", "B5", "R5_centers", "PH5", "PV5", "X05", "XH5", "XV5", "X5"]}
    pairs = [(tuple(p["center"]), tuple(p["private_neighbor"])) for p in bd["private_pairs"]]
    bits = {"I": raw["canonical_PS_I5"], "B": raw["B5"], "R": raw["R5_centers"],
            "PH": raw["PH5"], "PV": raw["PV5"], "X": raw["X5"],
            "X0": raw["X05"], "XH": raw["XH5"], "XV": raw["XV5"]}
    pool = {}
    def add(label, m):
        if m in pool:
            return
        if m != 0 and not is_independent_bits(m):
            return
        pool[m] = label
    add("empty", 0)
    names = list(bits)
    for n in names:
        add(n, bits[n])
    for n1, n2 in itertools.combinations(names, 2):
        add(n1 + "|" + n2, bits[n1] | bits[n2])
    I = bits["I"]
    centers = [r for r, q in pairs]
    qs = [q for r, q in pairs]
    ALL = (1 << NVERT) - 1
    # all I\A for A subset of 8 centers
    for k in range(0, 9):
        for comb in itertools.combinations(range(8), k):
            A = bitmask([centers[i] for i in comb])
            add(f"Iminus_{comb}", I & ~A)
    # hole H(A) for every A subset of centres: enumerate maximal independent
    # sets (H(A) is small: |H(A)| = 2|A| for the canonical private pairs).
    hsizes = collections.Counter()
    for k in range(0, 9):
        for comb in itertools.combinations(range(8), k):
            A = bitmask([centers[i] for i in comb])
            H = ALL & ~closed_neighborhood_mask(I & ~A)
            hsizes[(k, popcount(H))] += 1
            if k == 0:
                continue
            verts = [i for i in range(NVERT) if (H >> i) & 1]
            n = len(verts)
            idxm = {v: i for i, v in enumerate(verts)}
            adj = [0] * n
            for i, v in enumerate(verts):
                m = OMASK[v] & H
                a = 0
                while m:
                    lsb = m & -m
                    a |= 1 << idxm[lsb.bit_length() - 1]
                    m ^= lsb
                adj[i] = a
            # enumerate independent subsets (n<=16) and keep maximal-by-size
            best = 0
            maxind = []
            for mi in range(1 << n):
                pc = mi.bit_count()
                if pc < best:
                    continue
                ok = True
                mm = mi
                while mm:
                    lsb = mm & -mm
                    i = lsb.bit_length() - 1
                    if adj[i] & mi:
                        ok = False
                        break
                    mm ^= lsb
                if ok:
                    if pc > best:
                        best = pc
                        maxind = []
                    if pc == best:
                        maxind.append(mi)
            for mi in maxind:
                mm = 0
                for i in range(n):
                    if (mi >> i) & 1:
                        mm |= 1 << verts[i]
                add(f"Hmax_{comb}_{mi}", mm)
    return pool, hsizes


def main():
    t0 = time.time()
    pool, hsizes = build_pool()
    print("pool size", len(pool), "H size distribution", sorted(hsizes.items())[:30], flush=True)
    print("pool weight hist", dict(sorted(collections.Counter(popcount(m) for m in pool).items())), flush=True)
    with open(HERE / "ps135473_analysis.json") as f:
        a = json.load(f)
    cos = a["cosets"]
    # group by (allowed region, current fiber size) - recompute allowed region
    by_region = collections.defaultdict(list)
    for x in cos:
        c = tuple(x["c"])
        U = 0
        for nb in x["neighbors"]:
            # need neighbour slice; build map
            pass
    cmap = {tuple(x["c"]): x for x in cos}
    for x in cos:
        c = tuple(x["c"])
        U = 0
        for nb in x["neighbors"]:
            ys = cmap[tuple(nb)]["slice"]
            U |= closed_neighborhood_mask(bitmask(ys))
        reg = ((1 << NVERT) - 1) & ~U
        by_region[reg].append(x)
    out = {"pool_size": len(pool),
           "pool_weight_hist": {str(k): v for k, v in sorted(collections.Counter(popcount(m) for m in pool).items())},
           "regions": []}
    improved = False
    for reg, xs in sorted(by_region.items(), key=lambda kv: -popcount(kv[0])):
        regsize = popcount(reg)
        cur = collections.Counter(x["fiber_size"] for x in xs)
        best_w = -1
        best_m = None
        best_label = None
        for m, lab in pool.items():
            if m & ~reg:
                continue
            w = popcount(m)
            if w > best_w:
                best_w, best_m, best_label = w, m, lab
        entry = {"region_size": regsize, "cosets": len(xs),
                 "current_sizes": {str(k): v for k, v in cur.items()},
                 "pool_best_weight": best_w, "pool_best_label": best_label,
                 "exceeds_current": bool(best_w > max(cur)),
                 "sample_coset": xs[0]["c"]}
        out["regions"].append(entry)
        print(entry, flush=True)
        if best_w > max(cur):
            improved = True
    out["any_improvement"] = improved
    out["seconds"] = round(time.time() - t0, 1)
    with open(HERE / "pool_scan_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("any_improvement", improved, "seconds", out["seconds"])


if __name__ == "__main__":
    main()
