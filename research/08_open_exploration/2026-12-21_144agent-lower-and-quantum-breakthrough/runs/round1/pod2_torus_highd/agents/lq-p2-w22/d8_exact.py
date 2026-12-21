#!/usr/bin/env python3
"""Decide whether D(3) >= 8 (i.e. k(8) >= 5).

Normalise 3 linearly independent vectors of a hypothetical 8-element valid set
to e1,e2,e3.  Then signed sums of the basis form B3={-1,0,1}^3.  The remaining
5 vectors v1..v5 must satisfy T(V) cap B3 = {0}, where
T(V) = { sum eps_i v_i : eps_i in {-1,0,1} }.

We BFS over reachable sets T (only T matters), i.e. states are ternary sumsets.
If no state of depth 5 exists, D(3)=7 exactly.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
import numpy as np

P = 7
ELEMS = np.array(list(itertools.product(range(P), repeat=3)), dtype=np.int8)
# index of tuple in ELEMS: base-7 encode
ENC = np.zeros(len(ELEMS), dtype=np.int64)
for i, e in enumerate(ELEMS):
    ENC[i] = int(e[0]) * 49 + int(e[1]) * 7 + int(e[2])
# ELEMS[i] corresponds to index ENC[i]; we want index = ENC itself ordering
# reorder so element idx has coordinates (idx//49, (idx//7)%7, idx%7)
B3MASK = np.zeros(343, dtype=bool)
for t in itertools.product((0, 1, 6), repeat=3):
    B3MASK[int(t[0]) * 49 + int(t[1]) * 7 + int(t[2])] = True
B3NONZERO = B3MASK.copy()
B3NONZERO[0] = False


def translate_mask(T, v):
    """Return indicator of T + v (elementwise mod 7), index = a*49+b*7+c."""
    Tv = T.reshape(7, 7, 7)
    vv = tuple(int(x) for x in v)
    # rolling axis k by v[k] gives new[x]=old[x-v]; to get {t+v} use roll by -vv
    return np.roll(Tv, tuple((-x) % P for x in vv), axis=(0, 1, 2)).reshape(-1)


def main(max_depth=5, time_limit=120.0):
    t0 = time.time()
    # allowed single vectors: v not in {0}; T({v})={0,v,-v}; need avoid B3nonzer
    single = [v for v in itertools.product(range(P), repeat=3)
              if v != (0, 0, 0)
              and not B3MASK[int(v[0]) * 49 + int(v[1]) * 7 + int(v[2])]]
    print("allowed single vectors outside B3:", len(single), flush=True)
    # state: (bytes of T, depth, witness V)
    T0 = np.zeros(343, dtype=bool)
    T0[0] = True
    # BFS
    cur = {T0.tobytes(): (T0, [])}
    print("depth 0 states:", len(cur), flush=True)
    for depth in range(1, max_depth + 1):
        nxt = {}
        for key, (T, V) in cur.items():
            for v in single:
                encv = int(v[0]) * 49 + int(v[1]) * 7 + int(v[2])
                if T[encv]:
                    continue
                Tv = translate_mask(T, v)
                negv = tuple((-x) % P for x in v)
                Tnv = translate_mask(T, negv)
                # need T_new = T | Tv | Tnv ; overlap with B3nonzero empty
                # T and T already avoid; check Tv, Tnv
                if (Tv & B3NONZERO).any() or (Tnv & B3NONZERO).any():
                    continue
                Tnew = T | Tv | Tnv
                k = Tnew.tobytes()
                if k not in nxt:
                    nxt[k] = (Tnew, V + [v])
        cur = nxt
        print(f"depth {depth}: states {len(cur)}  t={time.time()-t0:.1f}s", flush=True)
        if not cur:
            print("NO VALID SET OF DEPTH", depth, "-> D(3) <", 3 + depth, flush=True)
            return {"found": False, "max_depth": depth - 1}
        if time.time() - t0 > time_limit:
            print("time limit hit", flush=True)
            return {"found": None, "states": len(cur), "depth": depth}
    # found witness
    key = next(iter(cur))
    T, V = cur[key]
    A = [(1, 0, 0), (0, 1, 0), (0, 0, 1)] + [tuple(int(x) for x in v) for v in V]
    print("FOUND valid 8-set:", A, flush=True)
    return {"found": True, "A": A}


if __name__ == "__main__":
    dl = float(sys.argv[1]) if len(sys.argv) > 1 else 120.0
    res = main(max_depth=5, time_limit=dl)
    with open("out_d8_exact.json", "w") as f:
        json.dump(res, f, indent=1)
