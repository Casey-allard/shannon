#!/usr/bin/env python3
"""Round-2 Step 2: exhaustive exchange census |R|<=3 from d6 M1120 base.

P(R) = outside vertices with conflict signature subset of R.  Any net-gaining
exchange removes R, adds independent A subseteq P(R), net = |A|-|R| <= alpha(P(R))-|R|.
Exact alpha by bitset branch-and-bound.

For |R|=3 every R with alpha(P(R))>=4 must contain a signature of size >=2
(a set of 3 seed vertices contains at most 3 size-1 signatures).  We cover:
  A: R is a 3-signature;
  B: R contains a 2-signature: R = S2 union {x} (vectorized over x);
  plus direct exhaustive r=1 and r=2.
Candidate R with |P(R)|>3 are solved exactly.

Outputs: results_exchange_r123_d6.json
"""
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import d6lib

HERE = Path(__file__).resolve().parent
M = 1120


def main():
    t0 = time.time()
    pts_seed = d6lib.load_base_points()
    seed_idx = [d6lib.encode(p) for p in pts_seed]
    groups = d6lib.build_groups(5)
    byk = defaultdict(list)
    for mask, lst in groups.items():
        byk[mask.bit_count()].append((mask, len(lst)))
    n1 = np.zeros(M, dtype=np.int16)
    n2 = np.zeros((M, M), dtype=np.int16)
    n3by = defaultdict(list)
    masks1, masks2, masks3 = [], [], []
    for mask, cnt in byk[1]:
        a = mask.bit_length() - 1
        n1[a] = cnt
        masks1.append(mask)
    for mask, cnt in byk[2]:
        a, b = d6lib.bits_to_idx(mask)
        n2[a, b] = n2[b, a] = cnt
        masks2.append(mask)
    for mask, cnt in byk[3]:
        a, b, c = d6lib.bits_to_idx(mask)
        n3by[(a, b)].append((c, cnt))
        n3by[(a, c)].append((b, cnt))
        n3by[(b, c)].append((a, cnt))
        masks3.append(mask)
    n3some = np.zeros((M, M, M), dtype=np.int16) if False else None

    def align_others(a, b):
        # helper not used
        return np.arange(M)

    def alpha_pool_for_R(R):
        pool = d6lib.pool_for_mask(R, groups)
        pts = [d6lib.decode(v) for v in pool]
        al, chosen = d6lib.max_indep_bnb(pts) if pts else (0, [])
        return al, chosen, pool

    solution_examples = []
    best_gain = -10
    results = {"d": 6, "base_M": M, "definition": "P(R)=outside vertices with conflict signature subset R; exact alpha B&B", "by_r": {}}

    # ---------------- r = 1 ----------------
    t1 = time.time()
    stats = {"r": 1, "num_R": M, "pool_hist": {}, "max_gain": -10, "num_gain_gt0": 0, "examples": []}
    for a in range(M):
        sz = int(n1[a])
        stats["pool_hist"][str(sz)] = stats["pool_hist"].get(str(sz), 0) + 1
        if sz > 1:
            al, chosen, pool = alpha_pool_for_R(1 << a)
            gain = al - 1
            stats["max_gain"] = max(stats["max_gain"], gain)
            if gain > 0:
                stats["num_gain_gt0"] += 1
                ex = {"r": 1, "R": [a], "gain": int(gain),
                      "added": [list(p) for p in chosen]}
                stats["examples"].append(ex)
                solution_examples.append(ex)
        else:
            stats["max_gain"] = max(stats["max_gain"], sz - 1)
    for k in list(stats["pool_hist"]):
        stats["pool_hist"][k] = int(stats["pool_hist"][k])
    stats["max_gain"] = int(stats["max_gain"])
    stats["elapsed_s"] = round(time.time() - t1, 3)
    results["by_r"]["1"] = stats
    print("r=1", {k: stats[k] for k in ["num_R", "max_gain", "num_gain_gt0", "elapsed_s"]}, stats["pool_hist"], flush=True)

    # ---------------- r = 2 ----------------
    t2 = time.time()
    stats = {"r": 2, "num_R": M * (M - 1) // 2, "pool_hist": {}, "max_gain": -10,
             "num_gain_gt0": 0, "num_pool_gt2": 0, "examples": []}
    ph = Counter()
    n1l = n1.tolist()
    n2l = n2  # numpy scalar lookup
    for a in range(M):
        n1a = n1l[a]
        n2a = n2l[a]
        for b in range(a + 1, M):
            sz = n1a + n1l[b] + int(n2a[b])
            ph[sz] += 1
            if sz > 2:
                stats["num_pool_gt2"] += 1
                al, chosen, pool = alpha_pool_for_R((1 << a) | (1 << b))
                gain = al - 2
                if gain > stats["max_gain"]:
                    stats["max_gain"] = int(gain)
                if gain > 0:
                    stats["num_gain_gt0"] += 1
                    ex = {"r": 2, "R": [a, b], "gain": int(gain),
                          "added": [list(p) for p in chosen]}
                    if len(stats["examples"]) < 20:
                        stats["examples"].append(ex)
                    if len(solution_examples) < 200:
                        solution_examples.append(ex)
            else:
                stats["max_gain"] = max(stats["max_gain"], sz - 2)
    stats["pool_hist"] = {str(k): int(v) for k, v in sorted(ph.items())}
    stats["max_gain"] = int(stats["max_gain"])
    stats["elapsed_s"] = round(time.time() - t2, 3)
    results["by_r"]["2"] = stats
    print("r=2", {k: stats[k] for k in ["num_R", "max_gain", "num_gain_gt0", "num_pool_gt2", "elapsed_s"]}, flush=True)

    # ---------------- r = 3 ----------------
    t3 = time.time()
    stats = {"r": 3, "num_R_total": M * (M - 1) * (M - 2) // 6,
             "candidates_pool_gt3": 0, "max_gain": 0, "num_gain_gt0": 0,
             "examples": [], "pool_size_hist_candidates": {}}
    candidates = set()
    arr = np.arange(M, dtype=np.int64)

    # Case A: R is a 3-signature
    for mask in masks3:
        a, b, c = d6lib.bits_to_idx(mask)
        sz = int(n1[a] + n1[b] + n1[c] + n2[a, b] + n2[a, c] + n2[b, c] + groups[mask].__len__())
        if sz > 3:
            candidates.add(mask)

    # Case B: R = {a,b} union {x} for every 2-signature {a,b}
    for mask in masks2:
        a, b = d6lib.bits_to_idx(mask)
        base = int(n1[a] + n1[b] + n2[a, b])
        total = base + n1[arr].astype(np.int32) + n2[a, arr].astype(np.int32) + n2[b, arr].astype(np.int32)
        # add n3[a,b,x]
        for x, cnt in n3by.get((a, b), []):
            total[x] += cnt
        bad = np.zeros(M, dtype=bool)
        bad[a] = True
        bad[b] = True
        good = np.nonzero((total > 3) & (~bad))[0]
        for x in good:
            candidates.add(mask | (1 << int(x)))
    stats["candidates_pool_gt3"] = len(candidates)
    ph = Counter()
    for R in candidates:
        al, chosen, pool = alpha_pool_for_R(R)
        gain = al - 3
        ph[len(pool)] += 1
        if gain > stats["max_gain"]:
            stats["max_gain"] = int(gain)
        if gain > 0:
            stats["num_gain_gt0"] += 1
            ex = {"r": 3, "R": d6lib.bits_to_idx(R), "gain": int(gain),
                  "added": [list(p) for p in chosen]}
            if len(stats["examples"]) < 20:
                stats["examples"].append(ex)
            if len(solution_examples) < 200:
                solution_examples.append(ex)
    stats["pool_size_hist_candidates"] = {str(k): int(v) for k, v in sorted(ph.items())}
    stats["max_gain"] = int(stats["max_gain"])
    stats["elapsed_s"] = round(time.time() - t3, 3)
    results["by_r"]["3"] = stats
    print("r=3", {k: stats[k] for k in ["num_R_total", "candidates_pool_gt3", "max_gain", "num_gain_gt0", "pool_size_hist_candidates", "elapsed_s"]}, flush=True)

    results["max_gain_over_r_le_3"] = int(max(results["by_r"][str(r)]["max_gain"] for r in (1, 2, 3)))
    results["any_gain_gt0"] = bool(any(results["by_r"][str(r)]["num_gain_gt0"] > 0 for r in (1, 2, 3)))
    results["solution_examples"] = solution_examples[:200]
    results["elapsed_s"] = round(time.time() - t0, 3)
    (HERE / "results_exchange_r123_d6.json").write_text(json.dumps(results, indent=2) + "\n")
    print("TOTAL", results["elapsed_s"], "maxgain", results["max_gain_over_r_le_3"],
          "any", results["any_gain_gt0"], flush=True)


if __name__ == "__main__":
    main()
