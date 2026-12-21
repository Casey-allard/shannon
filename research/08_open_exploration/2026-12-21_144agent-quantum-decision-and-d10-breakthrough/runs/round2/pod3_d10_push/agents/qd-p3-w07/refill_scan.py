#!/usr/bin/env python3
"""Scan symmetry images of known d=5 367-codes inside each allowed inner
region left by the neighbours of a canonical-PS M=134753 coset.

If an image S' of a d=5 367-code satisfies S' subset of the allowed region of
coset c (region = Z7^5 \\ N[union of fixed neighbour slices]) and
|S'| > |current slice of c|, replacing the slice of c gives a strictly larger
zero-conflict d=10 code.
"""
from __future__ import annotations

import argparse
import collections
import itertools
import json
import time
from pathlib import Path

import numpy as np

from outerlib import NVERT, POW7, bitmask, closed_neighborhood_mask, popcount, points_from_mask, is_independent_bits

HERE = Path(__file__).resolve().parent
CAMP = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
WIT = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
BASE = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/input_w09_base_data.json"
W07G = CAMP.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="translations", choices=["translations", "signed", "random"])
    ap.add_argument("--bases", default="canonical_I,canonical_X,w07_I")
    args = ap.parse_args()
    t0 = time.time()
    with open(WIT) as f:
        w = json.load(f)
    pts = [tuple(p) for p in w["points"]]
    slices = collections.defaultdict(set)
    for p in pts:
        slices[p[:5]].add(tuple(p[5:]))
    L = sorted(slices)
    sb = {c: bitmask(slices[c]) for c in L}
    Nb = {c: closed_neighborhood_mask(sb[c]) for c in L}
    ALL = (1 << NVERT) - 1
    # neighbours in outer support
    Lidx = {c: i for i, c in enumerate(L)}
    adj = {c: [] for c in L}
    for ci in L:
        for d in itertools.product((-1, 0, 1), repeat=5):
            cj = tuple((ci[k] + d[k]) % 7 for k in range(5))
            if cj in Lidx and cj != ci:
                adj[ci].append(cj)
    # allowed region per coset
    region_groups = collections.defaultdict(list)
    for c in L:
        U = 0
        for j in adj[c]:
            U |= Nb[j]
        reg = ALL & ~U
        region_groups[reg].append(c)
    print("distinct regions", len(region_groups), flush=True)
    for reg, cs in sorted(region_groups.items(), key=lambda kv: -popcount(kv[0])):
        sizes = collections.Counter(len(slices[c]) for c in cs)
        print("region size", popcount(reg), "cosets", len(cs), "current sizes", dict(sizes),
              "sample c", cs[0], flush=True)

    with open(BASE) as f:
        bd = json.load(f)
    with open(W07G) as f:
        g7 = json.load(f)
    code_sets = {
        "canonical_I": bd["canonical_PS_I5"],
        "canonical_X": bd["X5"],
        "canonical_B": bd["B5"],
        "canonical_X0": bd["X05"],
        "w07_I": g7["I"],
        "w07_X": g7["X"],
    }
    bases = [b for b in args.bases.split(",") if b in code_sets]
    POW = np.array(POW7, dtype=np.int64)
    out = {"mode": args.mode, "regions": []}
    for reg, cs in sorted(region_groups.items(), key=lambda kv: -popcount(kv[0])):
        regsize = popcount(reg)
        cur_sizes = collections.Counter(len(slices[c]) for c in cs)
        cur_max = max(cur_sizes)
        regarr = np.array([(reg >> i) & 1 for i in range(NVERT)], dtype=np.uint8)
        entry = {"region_size": regsize, "cosets": len(cs),
                 "current_sizes": {str(k): v for k, v in cur_sizes.items()},
                 "sample_coset": list(cs[0]), "bases": {}}
        if regsize == NVERT:
            print("skip full region", regsize, flush=True)
            out["regions"].append(entry)
            continue
        for bname in bases:
            P = np.array(code_sets[bname], dtype=np.int64)
            best = (-1, None)
            hist = {}
            if args.mode == "translations":
                ts = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
                for st in range(0, len(ts), 512):
                    chunk = ts[st:st + 512]
                    idx = ((P[None, :, :] + chunk[:, None, :]) % 7) @ POW
                    ins = regarr[idx].sum(axis=1)
                    for k, t in zip(ins, chunk):
                        k = int(k)
                        hist[k] = hist.get(k, 0) + 1
                        if k > best[0]:
                            best = (k, [int(x) for x in t])
            elif args.mode == "signed":
                ts = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
                signs = np.array(list(itertools.product((1, -1), repeat=5)), dtype=np.int64)
                for sg in signs:
                    Q = (P * sg) % 7
                    for st in range(0, len(ts), 512):
                        chunk = ts[st:st + 512]
                        idx = ((Q[None, :, :] + chunk[:, None, :]) % 7) @ POW
                        ins = regarr[idx].sum(axis=1)
                        for k, t in zip(ins, chunk):
                            k = int(k)
                            hist[k] = hist.get(k, 0) + 1
                            if k > best[0]:
                                best = (k, {"signs": [int(x) for x in sg],
                                            "shift": [int(x) for x in t]})
            else:
                rng = np.random.default_rng(20261222)
                for si in range(20000):
                    perm = rng.permutation(5)
                    sg = rng.choice(np.array([1, -1], dtype=np.int64), size=5)
                    t = rng.integers(0, 7, size=5)
                    Q = (P[:, perm] * sg + t) % 7
                    idx = Q @ POW
                    k = int(regarr[idx].sum())
                    hist[k] = hist.get(k, 0) + 1
                    if k > best[0]:
                        best = (k, {"perm": [int(x) for x in perm],
                                    "signs": [int(x) for x in sg],
                                    "shift": [int(x) for x in t]})
            entry["bases"][bname] = {
                "base_size": len(code_sets[bname]),
                "best_intersection": best[0],
                "best_params": best[1],
                "exceeds_current": bool(best[0] > cur_max),
                "hist_tail": dict(sorted(hist.items())[-8:]),
            }
            print("region", regsize, "base", bname, "best", best[0],
                  "exceeds", best[0] > cur_max, "params", best[1], flush=True)
            if best[0] > cur_max:
                # materialize candidate slice set and test exact independence /
                # compatibility with every neighbour slice of each coset in group
                # (the region itself was built from the union of neighbour closed
                # neighbourhoods, so any subset of reg is compatible with all
                # fixed neighbours).
                regmask = bitmask(points_from_mask(reg))
                if args.mode == "translations":
                    # compute image mask
                    pass
        out["regions"].append(entry)
    out["seconds"] = round(time.time() - t0, 1)
    with open(HERE / f"refill_scan_{args.mode}.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", f"refill_scan_{args.mode}.json", out["seconds"], "s")


if __name__ == "__main__":
    main()
