#!/usr/bin/env python3
"""Bounded exhaustive d=4 canonical column-HNF scan, product M in [100,121].

Canonical form: lower triangular B, diag d_i>0, 0 <= B[i][j] < d_i (i>j),
diag product M.  d_3 <= 3 forced (last diagonal gives pure short vector otherwise).
Parallel over diagonal tuples; reports valid packings (7*min_cyc >= 2M).
"""
from __future__ import annotations

import itertools
import json
import sys
import time

from search_tools import evaluate_B
from small_d_search import diag_tuples_with_product


def enum_tuple(diag):
    d = len(diag)
    # ranges for below-diagonal entries: (i,j) i>j -> 0..diag[i]-1
    slots = []
    for i in range(1, d):
        for j in range(i):
            slots.append((i, j, diag[i]))
    best = {}
    cnt = 0
    B = [[0] * d for _ in range(d)]
    for i in range(d):
        B[i][i] = diag[i]
    vals = [range(0, s[2]) for s in slots]
    for combo in itertools.product(*vals):
        cnt += 1
        for (i, j, _), v in zip(slots, combo):
            B[i][j] = v
        r = evaluate_B(B)
        if r is not None and r.get("ok") and not r.get("vacuous"):
            M = r["M"]
            if M not in best or r["min_cyc"] > best[M][0]:
                best[M] = (r["min_cyc"], [row[:] for row in B], float(r["ratio"]))
    return diag, cnt, {str(M): {"min_cyc": v[0], "B": v[1], "ratio": v[2]} for M, v in best.items()}


if __name__ == "__main__":
    import multiprocessing as mp
    ts = diag_tuples_with_product(4, 100, 121, last_max=3)
    t0 = time.time()
    results = {}
    total = 0
    with mp.Pool(8) as pool:
        for diag, cnt, best in pool.imap_unordered(enum_tuple, ts, chunksize=4):
            total += cnt
            for M, v in best.items():
                if M not in results or v["min_cyc"] > results[M]["min_cyc"]:
                    results[M] = v
            if len(results) and cnt > 1000:
                pass
    out = {"range": [100, 121], "d": 4, "n_tuples": len(ts), "matrices_enumerated": total,
           "valid": results, "best_M": max((int(k) for k in results), default=None),
           "seconds": round(time.time() - t0, 1)}
    with open("d4_exhaust_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("DONE", json.dumps({k: v for k, v in out.items() if k != "valid"}))
    print("valid M list", sorted(int(k) for k in results))
