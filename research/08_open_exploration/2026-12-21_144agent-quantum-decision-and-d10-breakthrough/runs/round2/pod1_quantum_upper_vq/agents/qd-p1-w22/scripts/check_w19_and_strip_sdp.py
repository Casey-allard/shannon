#!/usr/bin/env python3
"""Independently verify w19 d=4 SD counterexample and optimize the exact
strip-local effect trace on its 14 rays (uniform H=I_4, target T<=12)."""
import json, sys
from pathlib import Path
import numpy as np
import cvxpy as cp

HERE = Path(__file__).resolve().parent
W19 = HERE.parents[1] / "qd-p1-w19" / "outputs" / "d4_sum13_real_construction.json"
d = json.loads(W19.read_text())
dima = 4
slots = [(int(s["message"]), int(s["column"])) for s in d["active_slots"]]
cols = np.array(d["vectors_columns"], dtype=float)  # 4 x 14
assert cols.shape == (4, len(slots))
V = []
for k in range(cols.shape[1]):
    v = cols[:, k].astype(float)
    v = v / np.linalg.norm(v)
    V.append(v)

# 1. independent check of forbidden orthogonality
max_orth = 0.0
for a in range(len(slots)):
    ia, ba = slots[a]
    for b in range(a + 1, len(slots)):
        ib, bb = slots[b]
        if ia == ib:
            continue
        dist = min((ba - bb) % 7, (bb - ba) % 7)
        if dist <= 1:
            max_orth = max(max_orth, abs(float(V[a] @ V[b])))
# span dims per message
spans = {}
for i in range(max(s[0] for s in slots) + 1):
    vs = [V[k] for k, (ii, b) in enumerate(slots) if ii == i]
    if vs:
        A = np.stack(vs, axis=1)
        sv = np.linalg.svd(A, compute_uv=False)
        spans[i] = int(np.sum(sv > 1e-8))
    else:
        spans[i] = 0

# 2. SDP: X_i^b = lam_{i,b} P_{v}; maximize total trace with per-message sum <= I_4.
# Use X variables directly as 4x4 PSD rank-ray-constrained via lam, or simply
# variables lam>=0 linear matrix inequality sum_b lam P_v <= I.
lam = cp.Variable(len(slots), nonneg=True)
cons = []
for i in sorted(set(s[0] for s in slots)):
    M = sum(lam[k] * np.outer(V[k], V[k]) for k, (ii, b) in enumerate(slots) if ii == i)
    cons.append(M << np.eye(4))
prob = cp.Problem(cp.Maximize(cp.sum(lam)), cons)
res = {}
for solver in ("CLARABEL", "SCS"):
    try:
        prob.solve(solver=solver)
        res[solver] = {"status": prob.status, "value": float(prob.value),
                       "lam": [float(x) for x in lam.value] if lam.value is not None else None}
    except Exception as e:
        res[solver] = {"error": str(e)}

out = {
 "w19_recheck": {
   "max_forbidden_inner_product": max_orth,
   "sum_dim_V_i": int(sum(spans.values())),
   "dim_V_i": spans,
   "3d": 3 * dima,
   "SD_counterexample_valid": bool(max_orth < 1e-12 and sum(spans.values()) > 3 * dima),
 },
 "strip_local_sdp_on_w19_rays": {
   "H": "I_4 (unnormalised, target sum Tr X <= 3 Tr H = 12)",
   "solver_results": res,
 },
 "note": "SD is FALSE (d=4, sum dim V_i=13>12) but this only refutes the sufficient uniform-H dimension bound; the exact ray SDP on the same supports decides whether it yields any strip-local T>3TrH."
}
print(json.dumps(out, indent=1))
(HERE.parent / "outputs" / "check_w19_and_strip_sdp.json").write_text(json.dumps(out, indent=1) + "\n")
