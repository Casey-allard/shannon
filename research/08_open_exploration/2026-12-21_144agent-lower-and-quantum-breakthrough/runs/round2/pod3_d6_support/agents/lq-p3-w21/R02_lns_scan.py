#!/usr/bin/env python3
"""Scan destroy-reoptimize neighborhood sizes for d=6 M=1120 base seed.

For each region B: R = seed∩B, F = {v in B\\I : conflicting-seed-mask(v) subset R}.
Writes results/lns_scan.json and results/lns_scan_regions.json (F lists are
recomputed by the MILP script to keep JSON small).
"""
import itertools
import json
import os
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../../../../.."))
BASE = os.path.join(ROOT, "runs", "round2", "pod3_d6_support", "common", "base", "witness_d6_M1120.json")
D = 6
SIZE = 7 ** D
W = 7 ** np.arange(D - 1, -1, -1, dtype=np.int64)


def encode(p):
    idx = 0
    for x in p:
        idx = idx * 7 + int(x)
    return idx


def load(seed_pts_path=None):
    if seed_pts_path is None:
        seed_pts_path = BASE
    with open(seed_pts_path, "r", encoding="utf-8") as f:
        w = json.load(f)
    pts = [tuple(int(x) for x in p) for p in w["points"]]
    return pts


def build_data(pts):
    M = len(pts)
    pts_arr = np.array(pts, dtype=np.int16)
    idx = np.arange(SIZE, dtype=np.int64)
    coords = np.empty((SIZE, D), dtype=np.int8)
    tmp = idx.copy()
    for j in range(D - 1, -1, -1):
        coords[:, j] = (tmp % 7).astype(np.int8)
        tmp //= 7
    encs = [encode(p) for p in pts]
    seed_bit = [0] * SIZE
    for si, e in enumerate(encs):
        seed_bit[e] = 1 << si
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int16)
    nb_idx = ((pts_arr[:, None, :].astype(np.int16) + offs[None, :, :]) % 7).astype(np.int64)
    nb_idx = (nb_idx * W[None, None, :]).sum(axis=2)
    cm = [0] * SIZE
    for si in range(M):
        bit = 1 << si
        for q in nb_idx[si]:
            cm[int(q)] |= bit
    return pts, pts_arr, coords, encs, seed_bit, cm


def region_indices(coords, reg):
    """Return numpy array of vertex indices in region."""
    if reg["kind"] == "fix2":
        a, b = reg["fixed"]
        vals = reg["vals"]
        return np.flatnonzero((coords[:, a] == vals[0]) & (coords[:, b] == vals[1]))
    if reg["kind"] == "fix1":
        j = reg["fixed"][0]
        return np.flatnonzero(coords[:, j] == reg["vals"][0])
    if reg["kind"] == "fix3":
        a, b, c = reg["fixed"]
        vals = reg["vals"]
        return np.flatnonzero((coords[:, a] == vals[0]) & (coords[:, b] == vals[1]) & (coords[:, c] == vals[2]))
    if reg["kind"] == "fix4":
        a, b, c, d = reg["fixed"]
        vals = reg["vals"]
        return np.flatnonzero((coords[:, a] == vals[0]) & (coords[:, b] == vals[1]) & (coords[:, c] == vals[2]) & (coords[:, d] == vals[3]))
    if reg["kind"] == "band":
        j = reg["fixed"][0]
        return np.flatnonzero(np.isin(coords[:, j], reg["vals"]))
    raise ValueError(reg)


def stats_for(coords, encs, seed_bit, cm, reg):
    idxs = region_indices(coords, reg)
    Rmask = 0
    r = 0
    F = []
    for qi in idxs:
        qi = int(qi)
        sb = seed_bit[qi]
        if sb:
            Rmask |= sb
            r += 1
    if r > 0:
        inv = ~Rmask
        for qi in idxs:
            qi = int(qi)
            if seed_bit[qi]:
                continue
            v = cm[qi]
            if v is not None and (v & inv) == 0:
                F.append(qi)
    return r, len(F)


def main():
    t0 = time.time()
    pts = load()
    pts, pts_arr, coords, encs, seed_bit, cm = build_data(pts)
    print("built data", round(time.time() - t0, 2), "s", flush=True)

    families = {}
    # fix2: 735 C7^4 fibers (2401 cells)
    recs = []
    for fixed in itertools.combinations(range(D), 2):
        for vals in itertools.product(range(7), repeat=2):
            reg = {"kind": "fix2", "fixed": list(fixed), "vals": list(vals)}
            r, nf = stats_for(coords, encs, seed_bit, cm, reg)
            recs.append({"fixed": list(fixed), "vals": list(vals), "r": r, "F": nf})
    families["fix2"] = recs
    print("fix2 scan done", round(time.time() - t0, 1), "s", flush=True)
    # fix3: 6860 C7^3 slices (343 cells)
    recs = []
    for fixed in itertools.combinations(range(D), 3):
        for vals in itertools.product(range(7), repeat=3):
            reg = {"kind": "fix3", "fixed": list(fixed), "vals": list(vals)}
            r, nf = stats_for(coords, encs, seed_bit, cm, reg)
            recs.append({"fixed": list(fixed), "vals": list(vals), "r": r, "F": nf})
    families["fix3"] = recs
    print("fix3 scan done", round(time.time() - t0, 1), "s", flush=True)
    # fix1: 42 C7^5 layers (16807 cells)
    recs = []
    for j in range(D):
        for val in range(7):
            reg = {"kind": "fix1", "fixed": [j], "vals": [val]}
            r, nf = stats_for(coords, encs, seed_bit, cm, reg)
            recs.append({"fixed": [j], "vals": [val], "r": r, "F": nf})
    families["fix1"] = recs
    print("fix1 scan done", round(time.time() - t0, 1), "s", flush=True)
    # bands: width 2 and 3 cyclic coordinate bands
    recs = []
    for j in range(D):
        for start in range(7):
            for width in (2, 3):
                vals = [(start + k) % 7 for k in range(width)]
                # only do width 2 fully? do both; band width 3 = 3/7 of 117649=50421 cells
                reg = {"kind": "band", "fixed": [j], "vals": vals, "width": width}
                r, nf = stats_for(coords, encs, seed_bit, cm, reg)
                recs.append({"fixed": [j], "vals": vals, "width": width, "r": r, "F": nf})
    families["band"] = recs
    print("band scan done", round(time.time() - t0, 1), "s", flush=True)

    out = {"base": "witness_d6_M1120.json", "seconds": round(time.time() - t0, 2), "families": {}}
    for fam, recs in families.items():
        out["families"][fam] = {
            "n_regions": len(recs),
            "r_hist": {str(k): v for k, v in sorted(Counter(x["r"] for x in recs).items())},
            "F_hist": {str(k): v for k, v in sorted(Counter(x["F"] for x in recs).items())},
            "max_r": max(x["r"] for x in recs),
            "max_F": max(x["F"] for x in recs),
            "sum_F": sum(x["F"] for x in recs),
            "top15_by_F": sorted(recs, key=lambda x: (-x["F"], x["r"]))[:15],
            "records": recs,
        }
        print(fam, "n=", len(recs), "max_r=", out["families"][fam]["max_r"],
              "max_F=", out["families"][fam]["max_F"], "F_hist=", out["families"][fam]["F_hist"], flush=True)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "lns_scan.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("wrote results/lns_scan.json", round(time.time() - t0, 1), "s")


if __name__ == "__main__":
    main()
