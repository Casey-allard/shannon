#!/usr/bin/env python3
"""Recompute explicit REAL vectors in R^4 for the d=4 sum-13 counterexample."""
import json, sys
import numpy as np
sys.path.insert(0, 'scripts')
from vecopt import Pattern

active = [(0,3,1),(0,4,1),(1,0,1),(1,4,1),(2,6,1),(2,2,1),(3,1,1),
          (3,4,1),(4,5,1),(4,6,1),(5,0,1),(5,1,1),(6,3,1),(6,2,1)]
pat = Pattern(4, active)
n = len(active)
# forbidden pairs as list from W
pairs = [(a, c) for a in range(n) for c in range(a+1, n) if pat.W[a, c] > 0]

best = (1e9, None)
for seed in range(30):
    rng = np.random.default_rng(seed)
    F = rng.standard_normal((4, n))
    F = F / np.linalg.norm(F, axis=0, keepdims=True)
    lr = 0.25
    for it in range(5000):
        G = F.T @ F
        val = float(sum(G[a, c] ** 2 for a, c in pairs))
        if val < best[0]:
            best = (val, F.copy())
        if val < 1e-30:
            break
        grad = 2.0 * (F @ (pat.W * G))
        c = np.sum(F * grad, axis=0)
        F = F - lr * (grad - F * c)
        F = F / np.linalg.norm(F, axis=0, keepdims=True)
        if it % 600 == 599:
            lr *= 0.6
    if best[0] < 1e-26:
        break
F = best[1]
# final Newton polish? not needed.
G = F.T @ F
max_forb = max(abs(G[a, c]) for a, c in pairs)
# clean signs: make first nonzero entry positive
for j in range(n):
    idx = np.argmax(np.abs(F[:, j]))
    if F[idx, j] < 0:
        F[:, j] = -F[:, j]
# spans per message
spans = {}
for i in range(7):
    cols = [a for a, (ii, b, r) in enumerate(active) if ii == i]
    sv = np.linalg.svd(F[:, cols], compute_uv=False)
    spans[i] = int(np.sum(sv > 1e-7))
data = {
  "claim": "C7-cyclic cross-orthogonal line family in R^4 with sum_i dim V_i = 13 > 12 = 3d",
  "d": 4,
  "n_columns": 7,
  "active_slots": [{"message": i, "column": b, "rank": r} for i, b, r in active],
  "vectors_columns": np.round(F, 15).tolist(),
  "sum_dim_V_i": sum(spans.values()),
  "dim_V_i": spans,
  "max_forbidden_inner_product": max_forb,
  "loss": best[0],
  "note": "Vectors are real unit vectors, given as columns of vectors_columns (4 x 14)."
}
with open('outputs/d4_sum13_real_construction.json', 'w') as f:
    json.dump(data, f, indent=1)
print(json.dumps({k: data[k] for k in ['sum_dim_V_i','dim_V_i','max_forbidden_inner_product','loss']}, indent=1))
