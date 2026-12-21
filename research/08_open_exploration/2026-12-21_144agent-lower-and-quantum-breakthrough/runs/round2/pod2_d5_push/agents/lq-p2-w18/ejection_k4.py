#!/usr/bin/env python3
"""Exhaustive k=4 exchange: R subset of seed, |R|=4, candidates = outside vertices with
blocker-set subset R; need independent 5-set for M=368."""
import itertools, json, time, sys
from collections import defaultdict
import numpy as np
import conf_core as C
from ejection_small_k import indep_exists

t0 = time.time()
S = C.load_seed(); S_encs = C.enc(S); counts = C.conflict_counts(S)
bl = C.build_blockers(S, S_encs)
blk = defaultdict(list)  # mask -> vertices (counts 1..4)
for v, lst in bl.items():
    if len(lst) <= 4:
        m = 0
        for i in lst: m |= 1 << i
        blk[m].append(int(v))
masks = list(blk.keys())
sizes = defaultdict(int)
for m in masks: sizes[m.bit_count()] += 1
print("blocker masks by size:", dict(sizes), "vertices:", {k: sum(len(v) for m, v in blk.items() if m.bit_count()==k) for k in sizes}, flush=True)
le2 = [m for m in masks if m.bit_count() <= 2]
le3 = [m for m in masks if m.bit_count() <= 3]
R = set(m for m in masks if m.bit_count() == 4)
# pairs among le3
for i, a in enumerate(le3):
    for b in le3[i+1:]:
        u = a | b
        if u.bit_count() <= 4:
            R.add(u)
print("after pair le3:", len(R), round(time.time()-t0, 1), flush=True)
# closure of le2
frontier = set(le2); R |= frontier
while frontier:
    new = set()
    for r in frontier:
        for b in le2:
            u = r | b
            if u.bit_count() <= 4 and u not in R:
                new.add(u)
    R |= new
    frontier = new
    print("  le2 closure frontier:", len(frontier), "R:", len(R), round(time.time()-t0,1), flush=True)
    if len(R) > 3000000:
        print("CAP"); break
print("R4 total:", len(R), round(time.time()-t0,1), flush=True)
# evaluate support
hits = []
maxsup = 0; arg = None
checked = 0
for RR in R:
    # subsets
    subs = []
    bits = []
    x = RR
    while x:
        lb = x & -x; bits.append(lb); x ^= lb
    sub = 0
    for b in bits:
        sub |= b
        subs.append(sub)
    # all nonempty subsets via standard enumeration
    support = 0; cands = []
    ss = RR
    while ss:
        if ss in blk:
            vs = blk[ss]
            support += len(vs); cands.extend(vs)
        ss = (ss - 1) & RR
    checked += 1
    if support > maxsup:
        maxsup = support; arg = (RR, cands)
    if support >= 5:
        sol = indep_exists(np.array(cands, dtype=np.int64), 5)
        if sol is not None:
            hits.append({"R_seed_indices": [i for i in range(367) if (RR >> i) & 1], "support": support, "A": sol})
            print("HIT k=4!", json.dumps(hits[-1]), flush=True)
            break
print(json.dumps({"R4": len(R), "checked": checked, "max_support": maxsup,
                  "num_hits": len(hits), "elapsed": round(time.time()-t0,1)}), flush=True)
if arg:
    print("argmax support R:", [i for i in range(367) if (arg[0] >> i) & 1], "support", len(arg[1]),
          "cand coords:", C.coords_of(np.array(arg[1], dtype=np.int64)).tolist(), flush=True)
with open("ejection_k4.json", "w") as f:
    json.dump({"R4": len(R), "max_support": maxsup, "hits": hits,
               "argmax_R": [i for i in range(367) if (arg[0] >> i) & 1] if arg else None,
               "argmax_candidates": arg[1] if arg else None,
               "elapsed": round(time.time()-t0,1)}, f)
