#!/usr/bin/env python3
"""Scan seed-independent exchange neighborhoods (slabs/fibers/layers) for
destroy-and-reoptimize LNS.  Reports |R| (seed vertices in region), |F|
(free vertices inside region that conflict with no kept seed).

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_lns_scan.py
Writes results/lns_scan.json and prints a summary.
"""
import itertools
import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../../../../.."))
SEED = os.path.join(ROOT, "seeds", "d5_M367.txt")
D = 5
SIZE = 7 ** D


def encode(p):
    idx = 0
    for x in p:
        idx = idx * 7 + x
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


COORDS = [decode(i) for i in range(SIZE)]


def parse_seed(path):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in line.split()))
    return pts


def build_conf(seed_pts):
    """vertex idx -> frozenset(conflicting seed ids), all outside vertices."""
    seed_set = {encode(p) for p in seed_pts}
    conf = {}
    for si, p in enumerate(seed_pts):
        for off in itertools.product((-1, 0, 1), repeat=D):
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            qi = encode(q)
            if qi in seed_set:
                continue
            s = conf.get(qi)
            if s is None:
                conf[qi] = {si}
            else:
                s.add(si)
    return {qi: frozenset(v) for qi, v in conf.items()}


def main():
    seed_pts = parse_seed(SEED)
    conf = build_conf(seed_pts)
    conf_items = [(qi, COORDS[qi], cs) for qi, cs in conf.items()]
    seed_idx = [encode(p) for p in seed_pts]
    seed_coords = [COORDS[i] for i in seed_idx]
    assert all(len(cs) >= 1 for cs in conf.values())

    def stats(pred_seed, pred_any):
        R = {si for si in range(len(seed_pts)) if pred_seed(seed_coords[si])}
        F = [qi for qi, co, cs in conf_items if pred_any(co) and cs <= R]
        return len(R), len(F)

    result = {"seed_M": len(seed_pts), "outside_with_conflicts": len(conf)}
    rng = range(7)

    # 3-coord fixed: 49-cell C7^2 slices
    slice3 = []
    for fixed in itertools.combinations(range(D), 3):
        for vals in itertools.product(rng, repeat=3):
            fv = tuple(zip(fixed, vals))
            r, nf = stats(lambda c, fv=fv: all(c[i] == v for i, v in fv),
                          lambda c, fv=fv: all(c[i] == v for i, v in fv))
            slice3.append({"fixed": list(fixed), "vals": list(vals), "r": r, "F": nf})
    result["fix3_C7_2_slices"] = {
        "count": len(slice3),
        "r_hist": {str(k): v for k, v in sorted(Counter(x["r"] for x in slice3).items())},
        "F_hist": {str(k): v for k, v in sorted(Counter(x["F"] for x in slice3).items())},
        "max_F": max(x["F"] for x in slice3),
        "top10_by_F": sorted(slice3, key=lambda x: -x["F"])[:10],
    }

    # 2-coord fixed: 343-cell C7^3 fibres (called slabs in task)
    fiber2 = []
    for fixed in itertools.combinations(range(D), 2):
        for vals in itertools.product(rng, repeat=2):
            fv = tuple(zip(fixed, vals))
            r, nf = stats(lambda c, fv=fv: all(c[i] == v for i, v in fv),
                          lambda c, fv=fv: all(c[i] == v for i, v in fv))
            fiber2.append({"fixed": list(fixed), "vals": list(vals), "r": r, "F": nf})
    result["fix2_C7_3_slabs"] = {
        "count": len(fiber2),
        "r_hist": {str(k): v for k, v in sorted(Counter(x["r"] for x in fiber2).items())},
        "F_hist": {str(k): v for k, v in sorted(Counter(x["F"] for x in fiber2).items())},
        "max_F": max(x["F"] for x in fiber2),
        "top15_by_F": sorted(fiber2, key=lambda x: -x["F"])[:15],
    }

    # 1-coord fixed: 2401-cell C7^4 layers
    layers = []
    for coord in range(D):
        for val in rng:
            r, nf = stats(lambda c, coord=coord, val=val: c[coord] == val,
                          lambda c, coord=coord, val=val: c[coord] == val)
            layers.append({"fixed": [coord], "vals": [val], "r": r, "F": nf})
    result["fix1_C7_4_layers"] = {
        "count": len(layers),
        "r_hist": {str(k): v for k, v in sorted(Counter(x["r"] for x in layers).items())},
        "F_hist": {str(k): v for k, v in sorted(Counter(x["F"] for x in layers).items())},
        "max_F": max(x["F"] for x in layers),
        "list": layers,
    }

    # coordinate bands of width 2 or 3
    subs = []
    for coord in range(D):
        for start in rng:
            for width in (2, 3):
                Svals = frozenset((start + k) % 7 for k in range(width))
                r, nf = stats(lambda c, coord=coord, Svals=Svals: c[coord] in Svals,
                              lambda c, coord=coord, Svals=Svals: c[coord] in Svals)
                subs.append({"fixed": [coord], "S": sorted(Svals), "r": r, "F": nf})
    result["coord_bands_width2_3"] = {
        "count": len(subs),
        "r_hist": {str(k): v for k, v in sorted(Counter(x["r"] for x in subs).items())},
        "F_hist": {str(k): v for k, v in sorted(Counter(x["F"] for x in subs).items())},
        "max_F": max(x["F"] for x in subs),
        "top10_by_F": sorted(subs, key=lambda x: -x["F"])[:10],
    }

    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "lns_scan.json"), "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
    print("fix3 C7^2 slices: F hist", result["fix3_C7_2_slices"]["F_hist"], "maxF", result["fix3_C7_2_slices"]["max_F"])
    print("fix2 C7^3 slabs: F hist", result["fix2_C7_3_slabs"]["F_hist"], "maxF", result["fix2_C7_3_slabs"]["max_F"])
    print("top fix2:", result["fix2_C7_3_slabs"]["top15_by_F"][:10])
    print("fix1 C7^4 layers: F hist", result["fix1_C7_4_layers"]["F_hist"])
    print("layers:", result["fix1_C7_4_layers"]["list"])
    print("coord bands width 2/3: F hist", result["coord_bands_width2_3"]["F_hist"], "maxF", result["coord_bands_width2_3"]["max_F"])
    print("top bands:", result["coord_bands_width2_3"]["top10_by_F"][:8])


if __name__ == "__main__":
    main()
