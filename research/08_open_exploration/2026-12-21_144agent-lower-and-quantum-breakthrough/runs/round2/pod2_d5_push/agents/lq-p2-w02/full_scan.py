#!/usr/bin/env python3
"""Exhaustive greedy/multi-order MIS scan over all 22,401 2-dim F7-subspaces H<=F7^5
with pivot pairs other than (0,1).  Records pass counts, |F| stats, greedy best hist,
and all promising H (greedy best >= 7 or unusually small |F|)."""
from __future__ import annotations
import sys, os, json, time, argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from quotient_lib import (all_vals, build_rows, check_H, compute_F_full, greedy,
                          free_cols, DIFF_TABLE, is_independent)

PAIRS = [(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]

def mix_seed(base, code):
    return int((base * 1000003 + code * 7919 + 12345) & 0x7FFFFFFF)

def worker(task):
    p, q, start, end, nord, base_seed = task
    K, f1, f2 = free_cols(p, q)
    nfree = len(f1) + len(f2)
    rng = np.random.default_rng(mix_seed(base_seed, start))
    nH = 0; npass = 0
    fcounts = []
    hist = {}
    bestoverall = 0
    promising = []   # greedy best>=7
    smallF = []      # |F| <= SMALL_F
    nvalid8 = []
    t0 = time.time()
    for code in range(start, end):
        nH += 1
        x = code
        vals = []
        for _ in range(nfree):
            vals.append(x % 7); x //= 7
        r1, r2, Kk = build_rows(p, q, vals)
        if not check_H(r1, r2):
            continue
        npass += 1
        F = compute_F_full(r1, r2, Kk, p, q)
        fl = int(len(F))
        fcounts.append(fl)
        best = 0; bestsel = None
        for o in range(nord):
            sel = greedy(rng.permutation(343), F)
            l = len(sel)
            if l > best:
                best = l; bestsel = sel
        hist[best] = hist.get(best, 0) + 1
        if best > bestoverall: bestoverall = best
        rec = {"p": p, "q": q, "vals": [int(v) for v in vals], "F": fl,
               "greedy_best": int(best), "sel": [int(v) for v in bestsel]}
        if best >= 7:
            promising.append(rec)
        if fl <= SMALL_F and best < 7:
            smallF.append(rec)
        if best >= 8:
            nvalid8.append(rec)
    return {"p": p, "q": q, "start": start, "end": end, "nH": nH, "npass": npass,
            "fcounts": [int(x) for x in fcounts], "hist": {str(k): int(v) for k, v in hist.items()},
            "best": int(bestoverall), "promising": promising, "smallF": smallF,
            "valid8": nvalid8, "seconds": time.time() - t0}

SMALL_F = 140

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nord", type=int, default=12)
    ap.add_argument("--nproc", type=int, default=8)
    ap.add_argument("--chunks", type=int, default=48)
    ap.add_argument("--seed", type=int, default=777)
    ap.add_argument("--out", type=str, default="full_scan_results.json")
    args = ap.parse_args()
    # build tasks: split each pair's range into chunks
    tasks = []
    totalH = 0
    for (p, q) in PAIRS:
        nH = 7 ** (7 - p - q)
        totalH += nH
        # chunk sizes roughly equal across all pairs
        nch = max(1, min(args.chunks, nH))
        bounds = [0]
        for c in range(1, nch + 1):
            bounds.append(nH * c // nch)
        for c in range(nch):
            if bounds[c] < bounds[c + 1]:
                tasks.append((p, q, bounds[c], bounds[c + 1], args.nord, args.seed))
    assert totalH == 22401, totalH
    print(f"total H={totalH} tasks={len(tasks)} nord={args.nord}", flush=True)
    t0 = time.time()
    agg = {}
    promising_all = []; smallF_all = []; valid8_all = []
    done = 0
    with ProcessPoolExecutor(max_workers=args.nproc) as ex:
        futs = [ex.submit(worker, t) for t in tasks]
        for fut in as_completed(futs):
            r = fut.result(); done += 1
            key = (r["p"], r["q"])
            a = agg.setdefault(key, {"nH": 0, "npass": 0, "fcounts": [], "hist": {}, "best": 0})
            a["nH"] += r["nH"]; a["npass"] += r["npass"]
            a["fcounts"].extend(r["fcounts"])
            for k, v in r["hist"].items():
                a["hist"][k] = a["hist"].get(k, 0) + v
            a["best"] = max(a["best"], r["best"])
            promising_all.extend(r["promising"])
            smallF_all.extend(r["smallF"])
            valid8_all.extend(r["valid8"])
            if done % 8 == 0 or done == len(tasks):
                print(f"  done {done}/{len(tasks)} elapsed {time.time()-t0:.1f}s valid8={len(valid8_all)} promising={len(promising_all)} smallF={len(smallF_all)}", flush=True)
    summary = {}
    for (p, q) in PAIRS:
        a = agg.get((p, q), {"nH": 0, "npass": 0, "fcounts": [], "hist": {}, "best": 0})
        fc = a["fcounts"]
        summary[f"{p},{q}"] = {"nH": a["nH"], "npass": a["npass"],
                               "minF": int(min(fc)) if fc else None, "maxF": int(max(fc)) if fc else None,
                               "meanF": float(np.mean(fc)) if fc else None,
                               "hist_greedy": a["hist"], "best_greedy": a["best"]}
        print("PAIR", (p, q), summary[f"{p},{q}"], flush=True)
    # freq tables of |F|
    fhist = {}
    for (p, q) in PAIRS:
        fc = agg.get((p, q), {}).get("fcounts", [])
        fhist[f"{p},{q}"] = {str(k): int(v) for k, v in zip(*np.unique(fc, return_counts=True))} if fc else {}
    out = {"nord": args.nord, "seconds": time.time() - t0, "summary": summary,
           "F_hist": fhist, "promising": promising_all, "smallF": smallF_all,
           "valid8": valid8_all}
    with open(args.out, "w") as f:
        json.dump(out, f)
    print(f"DONE elapsed {time.time()-t0:.1f}s valid8={len(valid8_all)} promising(best>=7)={len(promising_all)} smallF={len(smallF_all)}", flush=True)

if __name__ == "__main__":
    main()
