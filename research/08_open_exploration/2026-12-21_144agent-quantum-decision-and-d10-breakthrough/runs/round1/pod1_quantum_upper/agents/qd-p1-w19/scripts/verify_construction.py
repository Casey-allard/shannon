#!/usr/bin/env python3
"""Independent verification of the saved d=4 sum-13 counterexample vectors."""
import json
import numpy as np

with open('outputs/d4_sum13_real_construction.json') as f:
    data = json.load(f)
F = np.array(data['vectors_columns'], dtype=float)  # 4 x 14
slots = data['active_slots']
n = len(slots)
assert F.shape == (4, n)
# unit columns (tol)
norms = np.linalg.norm(F, axis=0)
max_forb = 0.0
for a in range(n):
    for c in range(a + 1, n):
        i, b = slots[a]['message'], slots[a]['column']
        j, bp = slots[c]['message'], slots[c]['column']
        if i == j:
            continue
        if min((b - bp) % 7, (bp - b) % 7) <= 1:
            max_forb = max(max_forb, abs(float(F[:, a] @ F[:, c])))
spans = {}
for i in range(7):
    cols = [k for k in range(n) if slots[k]['message'] == i]
    sv = np.linalg.svd(F[:, cols], compute_uv=False)
    spans[i] = int(np.sum(sv > 1e-7))
res = {
    "n_slots": n,
    "unit_norm_residual": float(np.max(np.abs(norms - 1.0))),
    "max_forbidden_inner_product": max_forb,
    "dim_V_i": spans,
    "sum_dim_V_i": sum(spans.values()),
    "beats_3d": sum(spans.values()) > 12,
}
print(json.dumps(res, indent=1))
with open('outputs/verify_output.json', 'w') as f:
    json.dump(res, f, indent=1)
