#!/usr/bin/env python3
"""Short bounded probe: augmenting-set (r-for-r+1) search on the d5/d6 seeds.

Also records exclusive-relocation candidate counts for the variance engine.
Writes augment_probe_output.json.
"""
import json
import time
from pathlib import Path

import numpy as np

import lovasz_field as lf
from search_engine import Engine, find_augmenting

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEEDS = CAMP / "seeds"


def main():
    out = {}
    for d, M in [(5, 367), (6, 1118)]:
        t0 = time.time()
        pts = lf.load_points(SEEDS / f"d{d}_M{M}.txt")
        eng = Engine(pts, d)
        xs, pids = eng.exclusive_sites()
        # exclusive alternatives per point (excluding the point itself)
        per_point = {}
        for x, pid in zip(xs, pids):
            per_point.setdefault(int(pid), []).append(int(x))
        alt_counts = [len(v) for v in per_point.values()]
        # candidates that are themselves seed points are excluded already by engine
        found, stats = find_augmenting(eng, max_r=2)
        rec = {
            "d": d, "M": M,
            "exclusive_alternative_sites_not_in_I": int(len(xs)),
            "points_with_alternative": len(per_point),
            "max_alternatives_per_point": int(max(alt_counts)) if alt_counts else 0,
            "sum_alternatives": int(sum(alt_counts)),
            "augmenting_search_stats": stats,
            "augmenting_found": found,
            "seconds": round(time.time() - t0, 2),
        }
        out[f"d{d}_M{M}"] = rec
        print(f"d={d} M={M}: exclusive_alt_sites={len(xs)} points_with_alt={len(per_point)} "
              f"max_alt_per_pt={rec['max_alternatives_per_point']} "
              f"augmenting_found={len(found)} stats={stats} t={rec['seconds']}s")
    with open(HERE / "augment_probe_output.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
