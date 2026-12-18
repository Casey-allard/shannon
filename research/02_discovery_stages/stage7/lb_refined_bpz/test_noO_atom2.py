#!/usr/bin/env python3
"""Check exact bar_chi_fw(m=63), warm-started CP-SAT q=2(m=63), and theta(H_710)."""
import sys, time
import numpy as np
from scipy.optimize import linprog
import cvxpy as cp
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage7/lb_refined_bpz")
import test_refined_bpz as tr

t0 = time.time()
nbrs = tr.build_nbr_lookup()
d = np.load(tr.BASER5_NPZ)
base = {k: d[k].tolist() for k in ['B', 'N', 'A', 'D', 'O', 'H', 'V']}

# 1. Exact weighted bar_chi_fw(m=63, w) via maximal cliques of adj_self
seen = set()
frontier_pts = []
for k in ['A', 'D', 'H', 'V', 'O']:
    for v in base[k]:
        if v not in seen:
            seen.add(v)
            frontier_pts.append(v)
sets_63 = [base['B'], base['N']] + [[v] for v in frontier_pts]
w, adj = tr.verify_letters(sets_63, nbrs)
m = len(w)

cliques = []
def bk(R, P, X):
    if not P and not X:
        cliques.append(list(R))
        return
    u = next(iter(P | X))
    nbr_u = {j for j in range(m) if j != u and adj[u, j]}
    for v in list(P - nbr_u):
        nbr_v = {j for j in range(m) if j != v and adj[v, j]}
        bk(R | {v}, P & nbr_v, X & nbr_v)
        P.remove(v)
        X.add(v)
bk(set(), set(range(m)), set())
print(f"[m=63] distinct cliques = {len(cliques)}, elapsed={time.time()-t0:.2f}s", flush=True)

A_clq = np.zeros((len(cliques), m), dtype=np.float64)
for ci, c in enumerate(cliques):
    A_clq[ci, c] = 1.0
res_lp = linprog(-w.astype(np.float64), A_ub=A_clq, b_ub=np.ones(len(cliques)), bounds=(0, None), method="highs")
chi_fw = -res_lp.fun
print(f"[m=63] bar_chi_fw(G_63, w) = {chi_fw:.6f} (5D_rate = {chi_fw**0.2:.8f}, cap_10D = {chi_fw**2:.1f})", flush=True)

# 2. q=2 clique-LP relaxation
w2 = np.outer(w, w).ravel().astype(np.float64)
n2 = m * m
A_rows, A_cols = [], []
k_idx = 0
for c1 in cliques:
    for c2 in cliques:
        for a in c1:
            for b in c2:
                A_rows.append(k_idx)
                A_cols.append(a * m + b)
        k_idx += 1
import scipy.sparse as sp
A2 = sp.csc_matrix((np.ones(len(A_rows)), (A_rows, A_cols)), shape=(k_idx, n2))
res_lp2 = linprog(-w2, A_ub=A2, b_ub=np.ones(k_idx), bounds=(0, None), method="highs")
print(f"[m=63] q=2 clique-LP relaxation = {-res_lp2.fun:.4f} (vs 135092!), elapsed={time.time()-t0:.2f}s", flush=True)

# 3. Warm-started exact CP-SAT on m=63
idx_of_pt = {v: 2 + i for i, v in enumerate(frontier_pts)}
letter_to_indices = {
    'B': [0],
    'N': [1],
    'A': [idx_of_pt[v] for v in base['A']],
    'D': [idx_of_pt[v] for v in base['D']],
    'H': [idx_of_pt[v] for v in base['H']],
    'V': [idx_of_pt[v] for v in base['V']],
}
warm_pairs = set()
for la, lb in [('B','B'), ('N','V'), ('A','H'), ('D','V'), ('H','D'), ('V','N'), ('V','A')]:
    for i in letter_to_indices[la]:
        for j in letter_to_indices[lb]:
            warm_pairs.add((i, j))
print(f"Warm start card={sum(int(w[a]*w[b]) for a,b in warm_pairs)} (expected 134753)", flush=True)

model = cp_model.CpModel()
x = [[model.NewBoolVar(f"x_{a}_{b}") for b in range(m)] for a in range(m)]
for c1 in cliques:
    for c2 in cliques:
        vs = [x[a][b] for a in c1 for b in c2]
        if len(vs) > 1:
            model.AddAtMostOne(vs)
for a in range(m):
    for b in range(m):
        model.AddHint(x[a][b], 1 if (a, b) in warm_pairs else 0)
model.Maximize(sum(int(w[a] * w[b]) * x[a][b] for a in range(m) for b in range(m)))
solver = cp_model.CpSolver()
solver.parameters.num_search_workers = 8
solver.parameters.max_time_in_seconds = 60.0
st = solver.Solve(model)
best_val = int(round(solver.ObjectiveValue()))
best_ub = int(round(solver.BestObjectiveBound()))
print(f"[CP-SAT q=2 WARM] status={solver.StatusName(st)}, best={best_val} (rate={(best_val**0.1):.10f}), ub={best_ub}, elapsed={time.time()-t0:.1f}s", flush=True)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    sel = [(a, b) for a in range(m) for b in range(m) if solver.Value(x[a][b]) == 1]
    assert all(not adj[a1, a2] or not adj[b1, b2] for a1, b1 in sel for a2, b2 in sel if (a1, b1) != (a2, b2))
    print(f"Verified independent blocks={len(sel)}, exact card={sum(int(w[a]*w[b]) for a,b in sel)}", flush=True)

# 4. Exact H_705 union vertex graph Lovasz theta (vectorized)
H_710 = sorted(set(d['I0'].tolist()) | set(d['I1'].tolist()) | set(d['X'].tolist()) | set(base['O']))
nH = len(H_710)
idx_map = {v: i for i, v in enumerate(H_710)}
rows, cols = [], []
for i, v in enumerate(H_710):
    for u in nbrs[v]:
        j = idx_map.get(int(u), -1)
        if j > i:
            rows.append(i)
            cols.append(j)
print(f"[H_{nH} UNION VERTEX GRAPH] vertices={nH}, edges={len(rows)}, solving vectorized SCS...", flush=True)
Xmat = cp.Variable((nH, nH), symmetric=True)
cons = [Xmat >> 0, cp.trace(Xmat) == 1.0, Xmat[np.array(rows), np.array(cols)] == 0.0]
prob = cp.Problem(cp.Maximize(cp.sum(Xmat)), cons)
prob.solve(solver=cp.SCS, eps=1e-5, max_iters=5000)
th_H = float(prob.value)
print(f"[H_{nH} UNION VERTEX GRAPH] theta(H_{nH}) = {th_H:.6f} (cap_10D = {th_H**2:.1f}, Wave25=135092), total_elapsed={time.time()-t0:.1f}s", flush=True)
