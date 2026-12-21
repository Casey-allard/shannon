#!/usr/bin/env python3
"""Evaluate Schatten-p fractional-functional G_p along convex paths
M(t) = I + t (M0 - I), which remain valid d-representations for every t.

Loads the AP representations found by block_representation_probe.py.
"""
import json
import sys
import numpy as np

OUTDIR = sys.argv[1] if len(sys.argv) > 1 else "outputs"
res = {}
ps = [0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0]
ts = [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0,
      1.1, 1.25, 1.5, 2.0, 3.0, 5.0, 10.0]
for key, d, q in [("C5_d2_r5", 2, 5), ("C7_d2_r7", 2, 7), ("C7_d4_r14", 4, 7)]:
    M0 = np.load(f"{OUTDIR}/block_representation_probe_{key}_M.npy")
    N = M0.shape[0]
    I = np.eye(N, dtype=complex)
    table = {}
    best = {}
    for t in ts:
        M = I + t * (M0 - I)
        s = np.linalg.svd(M, compute_uv=False)
        s = s[s > 1e-8]
        row = {}
        for p in ps:
            val = float(np.sum(s ** p) / d)
            row[str(p)] = val
            if p not in best or val < best[p][0]:
                best[p] = (val, t)
        table[str(t)] = dict(nuclear=float(np.sum(s)), rank=int(len(s)),
                             profile=row)
    res[key] = dict(table=table, best={str(p): best[p] for p in best})
    print(f"\n=== {key} ===")
    for p in ps:
        val, t = best[p]
        print(f"  p={p:<5} best G_p={val:.5f} at t={t}   (H_f-ref, n={q})")
# reference targets
print("\nreference: theta(C7)=3.3176672073940954, H_f(C7)=3.5, theta(C5)=2.2360679, H_f(C5)=2.5")
with open(f"{OUTDIR}/path_probe.json", "w") as f:
    json.dump(res, f, indent=1)
print("DONE")
