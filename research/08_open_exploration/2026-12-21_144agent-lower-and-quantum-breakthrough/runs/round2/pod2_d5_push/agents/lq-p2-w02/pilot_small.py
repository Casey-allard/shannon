#!/usr/bin/env python3
"""Pilot greedy MIS stats on small pivot-pair families."""
import sys, time, json
import numpy as np
from quotient_lib import *

def run_pair(p, q, orders=8, seed=0, verbose=True):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    nH = 0; npass = 0; best = 0; bestinfo = None
    fcounts = []
    hist = {}
    for vals in all_vals(p, q):
        nH += 1
        r1, r2, K = build_rows(p, q, vals)
        if not check_H(r1, r2):
            continue
        npass += 1
        F = compute_F_full(r1, r2, K, p, q)
        fcounts.append(int(len(F)))
        bestH = 0
        for o in range(orders):
            order = rng.permutation(343)
            sel = greedy(order, F)
            if len(sel) > bestH:
                bestH = len(sel)
        hist[bestH] = hist.get(bestH, 0) + 1
        if bestH > best:
            best = bestH; bestinfo = (vals, int(len(F)), r1.tolist(), r2.tolist(), K)
    if verbose:
        meanF = f"{np.mean(fcounts):.1f}" if fcounts else "None"
        print(f"pair ({p},{q}): nH={nH} pass={npass} best={best} maxF={max(fcounts) if fcounts else None} minF={min(fcounts) if fcounts else None} meanF={meanF} hist={hist} t={time.time()-t0:.1f}s")
    return {"pair": [p, q], "nH": nH, "npass": npass, "best_greedy": best, "best_info": bestinfo,
            "minF": int(min(fcounts)) if fcounts else None, "maxF": int(max(fcounts)) if fcounts else None,
            "hist": hist}

if __name__ == "__main__":
    res = []
    for (p, q) in [(3,4),(2,4),(2,3),(1,4),(0,4),(1,3)]:
        res.append(run_pair(p, q, orders=8, seed=100+p*7+q))
    with open("pilot_small_results.json", "w") as f:
        json.dump(res, f, indent=1)
