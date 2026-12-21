#!/usr/bin/env python3
"""Sample random H in the three large pivot-pair families to see pass rate, |F|, greedy IS."""
import sys, time, json
import numpy as np
from quotient_lib import *

def sample_pair(p, q, n=200, orders=8, seed=0):
    rng = np.random.default_rng(seed + 1000*p + q)
    K, f1, f2 = free_cols(p, q)
    nfree = len(f1) + len(f2)
    t0 = time.time()
    npass = 0; fcounts = []; hist = {}; best = 0; bestinfo = None; examples = []
    for it in range(n):
        vals = [int(x) for x in rng.integers(0, 7, size=nfree)]
        r1, r2, K = build_rows(p, q, vals)
        if not check_H(r1, r2):
            continue
        npass += 1
        F = compute_F_full(r1, r2, K, p, q)
        fcounts.append(len(F))
        b = 0
        for o in range(orders):
            sel = greedy(rng.permutation(343), F)
            b = max(b, len(sel))
        hist[b] = hist.get(b, 0) + 1
        if b > best:
            best = b; bestinfo = {"vals": vals, "F": int(len(F)), "r1": r1.tolist(), "r2": r2.tolist(), "alpha_greedy": b}
        if len(examples) < 5:
            examples.append({"vals": vals, "F": int(len(F)), "greedy": b})
    print(f"pair ({p},{q}) sampled {n}: pass={npass} minF={min(fcounts) if fcounts else None} maxF={max(fcounts) if fcounts else None} meanF={np.mean(fcounts) if fcounts else 0:.1f} hist={hist} best={best} t={time.time()-t0:.1f}s", flush=True)
    print("  examples:", examples, flush=True)
    return {"pair": [p,q], "sampled": n, "pass": npass, "hist": hist, "best": best, "bestinfo": bestinfo,
            "minF": int(min(fcounts)) if fcounts else None, "maxF": int(max(fcounts)) if fcounts else None,
            "meanF": float(np.mean(fcounts)) if fcounts else None}

if __name__ == "__main__":
    res = []
    for (p, q) in [(0,2),(0,3),(1,2)]:
        res.append(sample_pair(p, q, n=200, orders=8, seed=5))
    with open("sample_pairs_results.json", "w") as f:
        json.dump(res, f, indent=1)
