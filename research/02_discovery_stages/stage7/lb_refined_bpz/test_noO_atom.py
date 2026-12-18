#!/usr/bin/env python3
"""Quick CP-SAT + Clarabel check of zero-overlap singleton frontier {B, N, singletons(A,D,H,V)}."""
import sys, time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage7/lb_refined_bpz")
import test_refined_bpz as tr

nbrs = tr.build_nbr_lookup()
d = np.load(tr.BASER5_NPZ)
base = {k: d[k].tolist() for k in ['B', 'N', 'A', 'D', 'O', 'H', 'V']}

# Deduplicate singletons across O, H, V, A, D (strictly zero duplicate vertices among frontier singletons)
seen = set()
frontier_pts = []
for k in ['A', 'D', 'H', 'V', 'O']:
    for v in base[k]:
        if v not in seen:
            seen.add(v)
            frontier_pts.append(v)

sets_63 = [base['B'], base['N']] + [[v] for v in frontier_pts]
labels = ['B', 'N'] + [f"f_{v}" for v in frontier_pts]
w, adj = tr.verify_letters(sets_63, nbrs)
th = tr.compute_weighted_lovasz_theta(w, adj)
print(f"[NO-DUP FRONTIER] m={len(sets_63)} (distinct frontier pts={len(frontier_pts)}), theta_w={th:.6f} (5D_rate={th**0.2:.8f})", flush=True)

# Exact CP-SAT for q=2 (d=10): maximize sum_{a,b} w[a]*w[b]*x_{a,b}
# Note: adj_self[a,c] means (a == c) OR adj[a,c]
adj_self = adj.copy()
np.fill_diagonal(adj_self, True)

# Find maximal cliques in adj_self to make CP-SAT super fast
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
print(f"Maximal cliques in 1D conflict graph: {len(cliques)}", flush=True)

model = cp_model.CpModel()
x = [[model.NewBoolVar(f"x_{a}_{b}") for b in range(m)] for a in range(m)]
for c1 in cliques:
    for c2 in cliques:
        vs = [x[a][b] for a in c1 for b in c2]
        if len(vs) > 1:
            model.AddAtMostOne(vs)
# Safety pair check? Note every edge in G^2 is covered by product of two maximal cliques C1 x C2!
model.Maximize(sum(int(w[a] * w[b]) * x[a][b] for a in range(m) for b in range(m)))
solver = cp_model.CpSolver()
solver.parameters.num_search_workers = 4
solver.parameters.max_time_in_seconds = 60.0
st = solver.Solve(model)
best_q2 = int(round(solver.ObjectiveValue()))
ub_q2 = int(round(solver.BestObjectiveBound()))
print(f"[CP-SAT q=2] status={solver.StatusName(st)}, best={best_q2} (rate={best_q2**0.1:.8f}), ub={ub_q2}, vs 134753 / target 135092", flush=True)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    chosen = [(a, b) for a in range(m) for b in range(m) if solver.Value(x[a][b])]
    # Exact independent check in Z_7^10 using direct nbrs
    # Also verify no edge in G_ns^{boxtimes 2}
    for i in range(len(chosen)):
        a1, b1 = chosen[i]
        for j in range(i + 1, len(chosen)):
            a2, b2 = chosen[j]
            assert not (adj_self[a1, a2] and adj_self[b1, b2]), f"Collision {(a1,b1)} vs {(a2,b2)}"
    total_card = sum(int(w[a] * w[b]) for a, b in chosen)
    print(f"Verified q=2 card={total_card} across {len(chosen)} blocks!", flush=True)
