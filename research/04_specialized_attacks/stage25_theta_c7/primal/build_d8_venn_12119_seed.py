#!/usr/bin/env python3
"""Materialize the exact d=8 |S|=12,119 strong product seed from V_2(3) x V_4(5)."""
import json
import numpy as np
from ortools.sat.python import cp_model

P = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
v3 = json.load(open(f"{P}/venn_d3_deep.json"))["champion_theta"]
v5 = json.load(open(f"{P}/venn_d5_v4_champion.json"))

n1, e1, w1, nm1, a1 = v3["n_atoms"], v3["edges"], v3["atom_weights"], v3["atom_names"], v3["atoms"]
n2, e2, w2, nm2, a2 = v5["nv"], v5["edges"], v5["atom_weights"], v5["atom_names"], v5["atoms"]

e1s = {(min(u, v), max(u, v)) for u, v in e1}
e2s = {(min(u, v), max(u, v)) for u, v in e2}

m = cp_model.CpModel()
x = [[m.NewBoolVar(f"x_{i}_{j}") for j in range(n2)] for i in range(n1)]
for i1 in range(n1):
    for j1 in range(n2):
        for i2 in range(i1, n1):
            for j2 in range(n2):
                if (i1, j1) >= (i2, j2):
                    continue
                adj1 = (i1 == i2) or ((min(i1, i2), max(i1, i2)) in e1s)
                adj2 = (j1 == j2) or ((min(j1, j2), max(j1, j2)) in e2s)
                if adj1 and adj2:
                    m.AddBoolOr([x[i1][j1].Not(), x[i2][j2].Not()])
m.Maximize(sum(w1[i] * w2[j] * x[i][j] for i in range(n1) for j in range(n2)))
s = cp_model.CpSolver()
s.parameters.max_time_in_seconds = 5.0
st = s.Solve(m)

def to_arr(vs, d):
    if len(vs) == 0:
        return np.zeros((0, d), dtype=np.int8)
    if isinstance(vs[0], (list, tuple)):
        return np.array(vs, dtype=np.int8)
    pow7 = [7 ** (d - 1 - c) for c in range(d)]
    out = np.zeros((len(vs), d), dtype=np.int8)
    for idx, v in enumerate(vs):
        xx = int(v)
        for c in range(d):
            out[idx, c] = xx // pow7[c]
            xx %= pow7[c]
    return out

pts = []
for i in range(n1):
    for j in range(n2):
        if s.Value(x[i][j]) == 1:
            c1 = to_arr(a1[nm1[i]], 3)
            c2 = to_arr(a2[nm2[j]], 5)
            for r1 in c1:
                for r2 in c2:
                    pts.append(r1.tolist() + r2.tolist())

arr = np.array(pts, dtype=np.int8)
# Verify zero duplicates and zero conflicts!
pow7 = np.array([7 ** (7 - c) for c in range(8)], dtype=np.int64)
ids = (arr.astype(np.int64) * pow7[None, :]).sum(axis=1)
assert len(np.unique(ids)) == len(arr), "duplicate!"
for i in range(0, len(arr), 256):
    ch = arr[i:i + 256]
    df = np.abs(ch[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
    cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
    for r in range(len(ch)):
        cl[r, i + r] = False
    assert not np.any(cl), "conflict!"

min1d = min(int(np.sum(arr[:, c] == r)) for c in range(8) for r in range(7))
s_set = set(int(z) for z in ids)
neg_ids = (((7 - arr) % 7).astype(np.int64) * pow7[None, :]).sum(axis=1)
raw_inv = sum(1 for z in neg_ids if int(z) in s_set)
out_path = f"{P}/d8_venn_v2x4_12119.json"
with open(out_path, "w") as f:
    json.dump({
        "d": 8, "size": len(arr), "rate": len(arr) ** (1.0 / 8.0),
        "min_1d_slice": min1d, "raw_inv": raw_inv, "vertices": arr.tolist(),
    }, f)
print(f"[PASS] Saved {out_path} | |S|={len(arr)} (r={len(arr)**0.125:.6f}) | min1d={min1d} | raw_inv={raw_inv}", flush=True)
