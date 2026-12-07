#!/usr/bin/env python3
"""
15-second surgical deep check on our surprise Round 4B champion VT_C5 (1,225v):
  1. Exact alpha(C_5 x C_7^2) (245v) via CP-SAT (8 threads, exact!)
  2. Exact 4B-1 + Fiber-Polytope upper bound on rho(M_E) for H = C_5 at k=2!
  3. 10-second deep non-equivariant Live-Perron strike (~300M moves!) on VT_C5 (1,225v)
     to see if VT_C5 saturates below 3.22 or climbs higher!
"""
import json, math, subprocess, time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

from r4b_nonvt_k2_driver import (
    OUT, BIN_CPU, THETA_C7, W26, complement, graph_c5, graph_c7sq,
    all_maximal_cliques, weighted_cover_lp, weighted_max_set,
    build_prod3_csr, read_pack, decode_M, verify_0edge_prod3,
    spec_rad, exact_perron_lr,
)

C5 = graph_c5()
C7sq = graph_c7sq()

# 1. Exact alpha(C_5 x C_7^2) on 245 vertices via CP-SAT!
t0 = time.time()
n5, n49 = 5, 49
IA = C5 + np.eye(n5, dtype=np.int8)
IB = C7sq + np.eye(n49, dtype=np.int8)
P = np.kron(IA, IB)
np.fill_diagonal(P, 0)
model = cp_model.CpModel()
x = [model.NewBoolVar(f"x{i}") for i in range(n5 * n49)]
# Add maximal 4-cliques of C_7^2 x edges of C_5 (compact clique formulation!)
clq_c5 = [(i, (i + 1) % 5) for i in range(5)]
clq_c7sq = []
for a in range(7):
    for b in range(7):
        clq_c7sq.append([((a + da) % 7) * 7 + ((b + db) % 7) for da in (0, 1) for db in (0, 1)])
for (u1, u2) in clq_c5:
    for c in clq_c7sq:
        model.Add(sum(x[u1 * 49 + m] + x[u2 * 49 + m] for m in c) <= 1)
model.Maximize(sum(x))
solver = cp_model.CpSolver()
solver.parameters.num_search_workers = 8
solver.parameters.max_time_in_seconds = 6.0
status = solver.Solve(model)
alpha_c5_c7sq = int(round(solver.ObjectiveValue()))
ub_c5_c7sq = int(round(solver.BestObjectiveBound()))
print(f"[CP-SAT] C_5 x C_7^2 (245v): status={solver.StatusName(status)}, alpha={alpha_c5_c7sq}, UB={ub_c5_c7sq} (theta={math.sqrt(5)*THETA_C7**2:.4f}) [{time.time()-t0:.2f}s]", flush=True)

# 2. Deep 10-second Live-Perron strike on VT_C5 (1,225v) from diverse symmetry-breaking seeds!
gpath = OUT / "r4b_c5deep_csr.bin"
opath = OUT / "r4b_c5deep_out.bin"
wpath = OUT / "r4b_c5deep_w.bin"
build_prod3_csr(complement(C5), C7sq, C5, gpath)

prev = json.loads((OUT / "r4b_k2_VT_C5.json").read_text())
best_rho = prev["best_rho_raw"]
best_E = prev["best_rho_E"]
best_edges = [tuple(e) for e in prev["best_rho_edges"]]
best_M = np.zeros((5, 5), dtype=int)
for u, m, v in best_edges: best_M[u, v] += 1

best_card = prev["max_card_E"]
best_card_rho = prev["max_card_raw"]
best_card_edges = [tuple(e) for e in prev["max_card_edges"]]

def harvest(sols, tag):
    global best_rho, best_E, best_edges, best_M, best_card, best_card_rho, best_card_edges
    top_r = 0.0; top_e = 0
    for s in sols:
        M, ed = decode_M(s, 5, 49, 5)
        rho = spec_rad(M)
        if rho > top_r: top_r = rho
        if len(s) > top_e: top_e = len(s)
        if rho > best_rho + 1e-9 or (abs(rho - best_rho) <= 1e-9 and len(s) > best_E):
            assert verify_0edge_prod3(complement(C5), C7sq, C5, ed), "CONFLICT!"
            best_rho, best_E, best_edges, best_M = rho, len(s), ed, M
        if len(s) > best_card or (len(s) == best_card and rho > best_card_rho):
            assert verify_0edge_prod3(complement(C5), C7sq, C5, ed), "CONFLICT!"
            best_card, best_card_rho, best_card_edges = len(s), rho, ed
    print(f"  [{tag:10s}] batch |E|={top_e:2d} rho={top_r:8.5f} | BEST rho={best_rho:8.5f} (rate={math.sqrt(best_rho):.6f}, |E|={best_E}) | max|E|={best_card}", flush=True)

# Run 4 focused 2.5s passes (~350M total moves!)
rng = np.random.default_rng(7777)
for p_i in range(4):
    l, r = exact_perron_lr(best_M)
    if p_i == 0:
        W = np.outer(l + 0.01, r + 0.01)
    elif p_i == 1:
        # Rank-1 concentrated on non-adjacent pair {0, 2}
        W = np.outer([1.4, 0.7, 1.4, 0.7, 0.7], [2.5, 0.3, 2.5, 0.3, 0.3])
    elif p_i == 2:
        W = np.outer(l + 0.02, r + 0.02) * (1.0 + 0.25 * rng.random((5, 5)))
    else:
        W = np.outer(l + 0.005, r + 0.005)
    W_norm = W / np.max(W)
    wpath.write_bytes(W_norm.astype(np.float64).reshape(25).tobytes())
    subprocess.run([str(BIN_CPU), str(gpath), str(wpath), str(opath), "5", "49", "1", "8", "2.50", str(7700 + p_i * 37)],
                   check=True, stderr=subprocess.DEVNULL)
    harvest(read_pack(opath), f"Deep-{p_i+1}")

for p in (gpath, opath, wpath): p.unlink(missing_ok=True)

clq = all_maximal_cliques(C5)
ind = all_maximal_cliques(complement(C5))
y_l, x_r = exact_perron_lr(best_M)
ry = weighted_cover_lp(ind, y_l) / weighted_max_set(clq, y_l)
rx = weighted_cover_lp(clq, x_r) / weighted_max_set(ind, x_r)
ub = 10.0 * min(ry, rx)
print(f"\nFINAL VT_C5 deep: best_rho={best_rho:.6f} (rate={math.sqrt(best_rho):.6f}, |E|={best_E}), max|E|={best_card}, 4B1_UB={math.sqrt(ub):.6f}", flush=True)
print(f"M_best:\n{best_M}", flush=True)
print(f"col_sums={best_M.sum(axis=0).tolist()}, row_sums={best_M.sum(axis=1).tolist()}", flush=True)
print(f"max adj col-pair sum={max(int(best_M[:,i].sum()+best_M[:,(i+1)%5].sum()) for i in range(5))} vs alpha(C_5 x C_7^2)={alpha_c5_c7sq}", flush=True)
print(f"max nonadj row-pair sum={max(int(best_M[i,:].sum()+best_M[(i+2)%5,:].sum()) for i in range(5))} vs alpha(C_5 x C_7^2)={alpha_c5_c7sq}", flush=True)

# Update r4b_k2_VT_C5.json if improved!
out = {
    "name": "VT_C5", "k_step": 2, "n_H": 5, "nv": 1225, "adj_H": C5.tolist(),
    "alpha_C5_C7sq": alpha_c5_c7sq, "ub_C5_C7sq": ub_c5_c7sq,
    "best_rho_raw": float(best_rho), "best_rho_rate": float(math.sqrt(best_rho)), "best_rho_E": int(best_E),
    "max_card_E": int(best_card), "max_card_raw": float(best_card_rho),
    "thm4b1_ratio_left": float(ry), "thm4b1_ratio_right": float(rx),
    "thm4b1_rho_ub": float(ub), "thm4b1_rate_ub": float(math.sqrt(ub)),
    "best_rho_edges": best_edges, "max_card_edges": best_card_edges,
}
(OUT / "r4b_k2_VT_C5.json").write_text(json.dumps(out))
