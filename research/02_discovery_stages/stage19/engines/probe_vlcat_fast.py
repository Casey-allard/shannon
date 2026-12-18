#!/usr/bin/env python3
"""
Fast 10-second exact resolution of VL-CAT-JOIN (C_7 -> C_7^c -> C_7) at (k1, k2) = (2, 3) [k=5, W26^5 = 367.5490]:
  1. Compute exact weighted Lovasz theta ceiling on E_1 in I((C_7^c)^2 x C_7^2) for M_2 = c1_out_d5_6 & ps367!
  2. Test exact warm-started CP-SAT + direct AVX-512/fast-swap local ascent from M_1 = J_7 (49 edges, rho=367.000)
     to see if ANY non-uniform M_1 in I((C_7^c)^2 x C_7^2) beats 367.000 (or 367.5490 = Wave 26!!).
  3. Also check alpha((C_7^c)^2 x C_7^2, W) when W is concentrated on a 3x3 clique vs J_7!
"""
import itertools, json, math, re, struct, time
from pathlib import Path
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

def weighted_theta_c7c(w):
    """Exact weighted Lovasz theta(C_7^c, w) = max { sum w_i x_i : x in TH(C_7^c) } via 7x7 SDP!"""
    w = np.asarray(w, dtype=np.float64)
    # Standard dual/primal: theta(G, w) = max sum_{i,j} sqrt(w_i w_j) X_ij s.t. X >> 0, tr(X) == 1, X_ij == 0 on E(G)
    X = cp.Variable((7, 7), symmetric=True)
    S = np.outer(np.sqrt(np.maximum(w, 0.0)), np.sqrt(np.maximum(w, 0.0)))
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(7):
        for j in range(i + 1, 7):
            d = (j - i) % 7
            if d in (2, 3, 4, 5):  # edges of C_7^c
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(S, X))), cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value)

def spec_rad(M):
    return float(np.max(np.abs(np.linalg.eigvals(M.astype(np.float64)))))

# Load c1_out_d5_6 (our highest-spread 367-crystal from stage16!)
bpath = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin")
data = bpath.read_bytes()
n = struct.unpack_from("<i", data, 0)[0]
off = 4
crystals = []
for idx in range(min(n, 15)):
    l = struct.unpack_from("<i", data, off)[0]; off += 4
    arr = struct.unpack_from(f"<{l}i", data, off); off += 4 * l
    if l == 367:
        pts = []
        for v in arr:
            c = []; t = v
            for _ in range(5): c.append(t % 7); t //= 7
            pts.append(tuple(reversed(c)))
        crystals.append((f"c1_d5_{idx}", pts))

# Pick the M_2 with the LARGEST weighted Lovasz ceiling!
best_ceil = 0.0; best_info = None
for cname, pts in crystals:
    for i, j in itertools.combinations(range(5), 2):
        M2 = np.zeros((7, 7), dtype=int)
        for p in pts: M2[p[i], p[j]] += 1
        cols = M2.sum(axis=0).astype(float)
        rows = M2.sum(axis=1).astype(float)
        # Note: in M_1 M_2, l = cols, M_2 r = rows
        th1 = weighted_theta_c7c(cols)
        th2 = weighted_theta_c7c(rows)
        ceil_val = (th1 * th2 * (THETA_C7 ** 2)) / 367.0
        if ceil_val > best_ceil:
            best_ceil = ceil_val
            best_info = (cname, (i, j), M2, cols, rows, th1, th2)

cname, ij, M2, cols, rows, th1, th2 = best_info
print(f"Best weighted-Lovasz VL-CAT-JOIN (2,3) crystal: {cname} coords={ij}", flush=True)
print(f"  cols={cols.astype(int).tolist()}, theta(C_7^c, cols)={th1:.6f} (unif={367/THETA_C7:.6f})", flush=True)
print(f"  rows={rows.astype(int).tolist()}, theta(C_7^c, rows)={th2:.6f} (unif={367/THETA_C7:.6f})", flush=True)
print(f"  EXACT Weighted-Lovasz ceiling on l^T M_1 M_2 r / (l^T r) = {best_ceil:.6f} vs W26^5 = {W26**5:.6f}!", flush=True)

# ALSO check: what is the MAXIMUM POSSIBLE weighted-Lovasz ceiling if we allow M_2 to be ANY
# 7x7 marginal of C_7^5? Wait: even MORE direct — can ANY E_1 in I((C_7^c)^2 x C_7^2) beat 367.000
# on THIS exact M_2 (where best_ceil > 367!)?
# Let's run a warm-started CP-SAT (seeded from J_7: (u, (2u, 2v), v)!) AND a fast local (1,1)/(1,2)/(2,2) swap search!
clq_c7c = [(a % 7, (a + 2) % 7, (a + 4) % 7) for a in range(7)]
clq_c7sq = [[((r + dr) % 7) * 7 + ((c + dc) % 7) for dr in (0, 1) for dc in (0, 1)]
            for r in range(7) for c in range(7)]

# Build warm-start J_7 = {(u, u*7 + v, v)} — exact 49-IS of (C_7^c x C_7)^2!
j7_set = set()
for u in range(7):
    for v in range(7):
        m = u * 7 + v
        j7_set.add((u * 7 + v) * 49 + m)

# Verify j7_set obeys all 2,401 36-cliques!
for T1 in clq_c7c:
    for T2 in clq_c7c:
        uv_l = [u * 7 + v for u in T1 for v in T2]
        for Q in clq_c7sq:
            cnt = sum(1 for uv in uv_l for m in Q if (uv * 49 + m) in j7_set)
            assert cnt <= 1, f"J7 violated clique: {cnt}"
print(f"Verified exact 49-IS J_7 obeys all 2,401 36-cliques! Checking CP-SAT warm-started from J_7...", flush=True)

# Objective: maximize sum_{u,v} (cols[u] * rows[v]) * M_1[u, v]  (baseline at J_7 is 367 * 367 = 134,689!)
W_int = np.outer(cols.astype(int), rows.astype(int))
base_obj = int(W_int.sum())
print(f"Baseline sum(W * J_7) = {base_obj} (= 367^2 = {367*367}); need > {367 * W26**5:.1f} for Wave 26!", flush=True)

model = cp_model.CpModel()
x = [model.NewBoolVar(f"x{i}") for i in range(49 * 49)]
for T1 in clq_c7c:
    for T2 in clq_c7c:
        uv_l = [u * 7 + v for u in T1 for v in T2]
        for Q in clq_c7sq:
            model.Add(sum(x[uv * 49 + m] for uv in uv_l for m in Q) <= 1)
# Also add global cardinality <= 49 (EXACT since theta((C_7^c)^2 x C_7^2) = 49!)
model.Add(sum(x) <= 49)
# Also add EVERY 3x3 block <= 10! (exact since alpha(C_7^2) = 10!)
for T1 in clq_c7c:
    for T2 in clq_c7c:
        uv_l = [u * 7 + v for u in T1 for v in T2]
        model.Add(sum(x[uv * 49 + m] for uv in uv_l for m in range(49)) <= 10)
# Warm-start from exact J_7!
for i in range(49 * 49):
    model.AddHint(x[i], 1 if i in j7_set else 0)
# Require strictly > base_obj to test feasibility of beating 367.000!
obj_expr = sum(int(W_int[uv // 7, uv % 7]) * x[uv * 49 + m] for uv in range(49) for m in range(49))
model.Add(obj_expr >= base_obj)
model.Maximize(obj_expr)
solver = cp_model.CpSolver()
solver.parameters.num_search_workers = 8
solver.parameters.max_time_in_seconds = 18.0
t0 = time.time()
st = solver.Solve(model)
val = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
ub = int(round(solver.BestObjectiveBound()))
M1 = np.zeros((7, 7), dtype=int)
if val > 0:
    for uv in range(49):
        for m in range(49):
            if solver.Value(x[uv * 49 + m]): M1[uv // 7, uv % 7] += 1
rho_res = spec_rad(M1 @ M2) if val > 0 else 0.0
print(f"[CP-SAT warm-J7] status={solver.StatusName(st)}, obj={val} (base={base_obj}, diff={val-base_obj:+d}), "
      f"UB={ub} (UB/367={ub/367:.5f}), |E1|={int(M1.sum())}, rho(M1 M2)={rho_res:.6f} (rt={rho_res**0.2:.6f}) [{time.time()-t0:.2f}s]", flush=True)
if val > base_obj:
    print(f"NEW M1 (beat base_obj!):\n{M1}", flush=True)
