"""Exact single-base-cell (2D fiber) release-and-repack for the d=7 M=3686 seed.

Base = coordinates 0..4 (Z7^5, 16807 cells); fiber = coordinates 5,6 (C7^2, 49
points, alpha=10).  For every base cell b (occupied or free) we hold all points
outside b fixed, compute the exact set of fiber points compatible with the
boundary, and solve the induced maximum independent set in C7^2 exactly by
branch-and-bound.  Any cell whose exact optimum exceeds its current occupancy
would directly give a larger 0-conflict set.
"""
import json
import os
import sys
import time
from collections import Counter, defaultdict
from itertools import combinations

import common as C
import fiber_model as FM

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d7_M3686.txt"))
D5 = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt"))
FULL = (1 << 49) - 1


def candidates_for_cell(b, fibers):
    cand = FULL
    for bp in FM.base_nb(b):
        if bp == b:
            continue
        fs = fibers.get(bp)
        if fs:
            for f in fs:
                cand &= ~FM.FIBER_NB_MASK[f]
    return cand


def main():
    t0 = time.time()
    pts = C.load_points(SEED)
    M = len(pts)
    v = C.verify_both_fast(pts)
    assert v["all_ok"], v
    fibers = FM.build(pts)
    out = {}
    out["seed_M"] = M
    out["verify"] = v
    occ = Counter(len(fs) for fs in fibers.values())
    out["base_cell_occupancy"] = {str(k): int(occ.get(k, 0)) for k in range(0, 11)}
    out["base_fibers_occupied"] = len(fibers)
    out["base_fibers_free"] = FM.NB - len(fibers)

    # Compare large base support with the d=5 M=367 seed.
    d5 = set(C.load_points(D5, d=5))
    big = set(FM.base_tuple(b) for b, fs in fibers.items() if len(fs) >= 7)
    out["big_base_support_size"] = len(big)
    out["d5_seed_size"] = len(d5)
    out["big_base_equals_d5_seed"] = big == d5
    out["big_base_symdiff_d5"] = len(big ^ d5)
    small = set(FM.base_tuple(b) for b, fs in fibers.items() if len(fs) <= 3)
    out["small_base_support_size"] = len(small)

    # Fiber-pattern census by occupancy class
    patternexamples = {}
    for b, fs in fibers.items():
        k = len(fs)
        if k not in patternexamples:
            patternexamples[k] = [list(map(FM.fiber_tuple, sorted(fs)))]
        elif len(patternexamples[k]) < 3:
            patternexamples[k].append(list(map(FM.fiber_tuple, sorted(fs))))
    out["fiber_pattern_examples"] = {str(k): v for k, v in patternexamples.items()}

    # Single-cell exact release over ALL 16807 base cells.
    hist_cur = Counter()
    hist_best = Counter()
    gains = []
    best_hist_delta = Counter()
    cand_sizes = Counter()
    for b in range(FM.NB):
        cur = len(fibers.get(b, ()))
        cand = candidates_for_cell(b, fibers)
        cand_sizes[cand.bit_count()] += 1
        if cand == 0:
            best, chosen = 0, 0
        else:
            best, chosen = FM.exact_mis_fiber(cand)
        hist_cur[cur] += 1
        hist_best[best] += 1
        best_hist_delta[best - cur] += 1
        if best > cur:
            gains.append({
                "base": list(FM.base_tuple(b)), "base_idx": b,
                "current": cur, "exact_best": best,
                "cand_size": cand.bit_count(),
                "allowed_fiber_indices": [f for f in range(49) if (cand >> f) & 1],
                "current_fiber_indices": sorted(fibers.get(b, ())),
                "best_fiber_indices": [f for f in range(49) if (chosen >> f) & 1],
            })
    out["single_cell_release"] = {
        "cells": FM.NB,
        "gain_count": len(gains),
        "max_gain": max([g["exact_best"] - g["current"] for g in gains], default=0),
        "gain_positive_examples": gains[:20],
        "hist_current_occupancy": {str(k): int(hist_cur.get(k, 0)) for k in range(11)},
        "hist_exact_best": {str(k): int(hist_best.get(k, 0)) for k in range(11)},
        "delta_hist": {str(k): int(best_hist_delta.get(k, 0)) for k in sorted(best_hist_delta)},
        "candidate_size_hist": {str(k): int(cand_sizes.get(k, 0)) for k in sorted(cand_sizes)},
    }
    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, "release_single_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "single_cell_release"}, indent=1))
    print("single_cell_release summary:")
    s = out["single_cell_release"]
    print(" gain_count", s["gain_count"], "max_gain", s["max_gain"])
    print(" hist_cur", s["hist_current_occupancy"])
    print(" hist_best", s["hist_exact_best"])
    print(" delta_hist", s["delta_hist"])
    print(" cand_size_hist", s["candidate_size_hist"])
    if gains:
        print(" FIRST GAIN:", json.dumps(gains[0], indent=1))


if __name__ == "__main__":
    main()
