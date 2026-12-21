#!/usr/bin/env python3
"""Exploration: distribution of |F| and validity for random/structured H in d=9."""
import sys, json, time
import numpy as np
from lib import *

rng = np.random.default_rng(20261221)
d = 9
cube = all_cube(d)

def rand_subspace(k):
    while True:
        rows = rng.integers(0, 7, size=(k, d))
        b, piv = rref(rows, d)
        if len(b) == k:
            return b, piv

out = {}
for k in [1, 2, 3, 4]:
    t0 = time.time()
    stats = []
    for trial in range(40 if k <= 3 else 80):
        H, piv = rand_subspace(k)
        ok = valid_subspace(H, d)
        Pmat = parity_check(H, d, piv)
        F = cube_image(Pmat, d, cube)
        m = d - k
        stats.append({"valid": bool(ok), "F": int(len(F)), "N": 7 ** m})
    val = [s for s in stats if s["valid"]]
    out[k] = {
        "trials": len(stats),
        "valid": len(val),
        "F_min": min(s["F"] for s in stats),
        "F_max": max(s["F"] for s in stats),
        "F_mean": float(np.mean([s["F"] for s in stats])),
        "F_valid_mean": float(np.mean([s["F"] for s in val])) if val else None,
        "F_valid_min": min((s["F"] for s in val), default=None),
        "elapsed": time.time() - t0,
    }
    print(k, out[k], flush=True)

# structured examples
def from_rows(rows):
    b, piv = rref(rows, d)
    return b, piv

def inspect(name, rows):
    H, piv = from_rows(rows)
    k = len(H)
    if k == 0:
        print(name, "dependent rows!"); return
    ok = valid_subspace(H, d)
    Pmat = parity_check(H, d, piv)
    F = cube_image(Pmat, d, cube)
    print(name, "k=", k, "valid=", ok, "|F|=", len(F), "deg=", len(F) - 1, flush=True)
    return H, piv, Pmat, F

examples = [
    ("h_2_1", [[2,1,0,0,0,0,0,0,0]]),
    ("h_2_1_1", [[2,1,1,0,0,0,0,0,0]]),
    ("h_2_1_1_1", [[2,1,1,1,0,0,0,0,0]]),
    ("h_2_1x4", [[2,1,1,1,1,0,0,0,0]]),
    ("h_1_2_3", [[1,2,3,0,0,0,0,0,0]]),
    ("h_1_1_2_3", [[1,1,2,3,0,0,0,0,0]]),
    ("h_2_1_0_0_1_1", [[2,1,0,0,1,1,0,0,0]]),
    ("k2_disjoint", [[2,1,0,0,0,0,0,0,0],[0,0,2,1,0,0,0,0,0]]),
    ("k2_overlap", [[2,1,0,0,0,0,0,0,0],[0,2,1,0,0,0,0,0,0]]),
    ("k2_blocks3", [[2,1,1,0,0,0,0,0,0],[0,0,0,2,1,1,0,0,0]]),
    ("k2_adj_sparse", [[2,1,0,0,0,0,0,0,0],[0,0,0,2,1,0,0,0,0]]),
    ("k3_blocks3", [[2,1,1,0,0,0,0,0,0],[0,0,0,2,1,1,0,0,0],[0,0,0,0,0,0,2,1,1]]),
]
for name, rows in examples:
    try:
        inspect(name, rows)
    except Exception as e:
        print(name, "ERR", e)

print(json.dumps(out, indent=1))
