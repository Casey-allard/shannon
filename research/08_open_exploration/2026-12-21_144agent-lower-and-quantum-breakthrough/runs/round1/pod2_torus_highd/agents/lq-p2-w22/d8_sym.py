#!/usr/bin/env python3
"""Symmetry-reduced BFS for D(3) >= 8.

Group G = signed coordinate permutations (hyperoctahedral, order 48) stabilises
B3 = {-1,0,1}^3, so ternary sumsets T may be canonicalised under G.
States at depth 5 exist  <=>  D(3) >= 8  <=> k(8) >= 5.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
import numpy as np

P = 7
B3MASK = np.zeros(343, dtype=bool)
for t in itertools.product((0, 1, 6), repeat=3):
    B3MASK[t[0] * 49 + t[1] * 7 + t[2]] = True
B3NONZERO = B3MASK.copy()
B3NONZERO[0] = False

# build group permutations: for each signed permutation g, array P s.t. (gT)[i]=T[P[i]]
PERMS = []
coords = np.array([(i // 49, (i // 7) % 7, i % 7) for i in range(343)], dtype=np.int64)
for sig in itertools.permutations(range(3)):
    for signs in itertools.product((1, 6), repeat=3):
        # g(x)_k = signs[k] * x_{sig[k]} mod 7
        y = coords[:, sig] * np.array(signs, dtype=np.int64) % P
        idx_y = y[:, 0] * 49 + y[:, 1] * 7 + y[:, 2]
        # (gT)[y] = T[x]; so for output index i, input index P[i]=g^{-1}(i)
        P_arr = np.empty(343, dtype=np.int64)
        P_arr[idx_y] = np.arange(343)
        PERMS.append(P_arr)
assert len(PERMS) == 48


def canon(T):
    return min(T[P].tobytes() for P in PERMS)


def translate(T, v):
    vv = (int(v[0]), int(v[1]), int(v[2]))
    return np.roll(T.reshape(7, 7, 7), vv, axis=(0, 1, 2)).reshape(-1)


def main(max_depth=5, time_limit=150.0):
    t0 = time.time()
    single = [(a, b, c) for a in range(P) for b in range(P) for c in range(P)
              if (a, b, c) != (0, 0, 0) and not B3MASK[a * 49 + b * 7 + c]]
    T0 = np.zeros(343, dtype=bool)
    T0[0] = True
    cur = {canon(T0): (T0, [])}
    print("depth 0:", len(cur), flush=True)
    for depth in range(1, max_depth + 1):
        nxt = {}
        for key, (T, V) in cur.items():
            for v in single:
                encv = v[0] * 49 + v[1] * 7 + v[2]
                if T[encv]:
                    continue
                Tv = translate(T, v)
                if (Tv & B3NONZERO).any():
                    continue
                Tnv = translate(T, tuple((-x) % P for x in v))
                if (Tnv & B3NONZERO).any():
                    continue
                Tnew = T | Tv | Tnv
                ck = canon(Tnew)
                if ck not in nxt:
                    nxt[ck] = (Tnew, V + [v])
            if time.time() - t0 > time_limit:
                break
        cur = nxt
        print(f"depth {depth}: orbits {len(cur)}  t={time.time()-t0:.1f}s", flush=True)
        if not cur:
            print("EMPTY at depth", depth, "-> D(3) =", 2 + depth, flush=True)
            return {"found": False, "max_d": 2 + depth}
        if time.time() - t0 > time_limit:
            print("TIME LIMIT at depth", depth, flush=True)
            return {"found": None, "depth": depth, "orbits": len(cur)}
    key = next(iter(cur))
    T, V = cur[key]
    A = [(1, 0, 0), (0, 1, 0), (0, 0, 1)] + [tuple(int(x) for x in v) for v in V]
    print("FOUND 8-set:", A, flush=True)
    return {"found": True, "A": A}


if __name__ == "__main__":
    dl = float(sys.argv[1]) if len(sys.argv) > 1 else 150.0
    res = main(5, dl)
    with open("out_d8_sym.json", "w") as f:
        json.dump(res, f, indent=1)
