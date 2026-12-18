#!/usr/bin/env python3
"""
Stage 7 Priority #1b:
1) Lossless twin-merging of m=63 frontier into exact minimal equivalence classes + greedy merge to m<=14;
2) Check exact theta_w, q=2 (d=10), and q=3 (d=15 vs target 49,652,823) via OR-Tools CP-SAT;
3) Solve exact alpha(H_705) (CP-SAT) + fast SCS theta(H_705) (max_iters=800).
"""
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage7/lb_refined_bpz")
import test_refined_bpz as tr

t0 = time.time()
nbrs = tr.build_nbr_lookup()
d = np.load(tr.BASER5_NPZ)
base = {k: d[k].tolist() for k in ['B', 'N', 'A', 'D', 'O', 'H', 'V']}

# 1. Exact H_705 union graph: alpha(H_705) and fast theta(H_705)
H_705 = sorted(set(d['I0'].tolist()) | set(d['I1'].tolist()) | set(d['X'].tolist()) | set(base['O']))
nH = len(H_705)
idx_map = {v: i for i, v in enumerate(H_705)}
rows, cols = [], []
for i, v in enumerate(H_705):
    for u in nbrs[v]:
        j = idx_map.get(int(u), -1)
        if j > i:
            rows.append(i)
            cols.append(j)
print(f"[H_{nH}] vertices={nH}, edges={len(rows)}", flush=True)

m_h = cp_model.CpModel()
xh = [m_h.NewBoolVar(f"h_{i}") for i in range(nH)]
for i, j in zip(rows, cols):
    m_h.AddAtMostOne([xh[i], xh[j]])
m_h.Maximize(sum(xh))
sol_h = cp_model.CpSolver()
sol_h.parameters.num_search_workers = 4
sol_h.parameters.max_time_in_seconds = 20.0
sth = sol_h.Solve(m_h)
print(f"[H_{nH} alpha] status={sol_h.StatusName(sth)}, best={int(round(sol_h.ObjectiveValue()))}, ub={int(round(sol_h.BestObjectiveBound()))}, t={time.time()-t0:.2f}s", flush=True)

Xmat = cp.Variable((nH, nH), symmetric=True)
cons = [Xmat >> 0, cp.trace(Xmat) == 1.0, Xmat[np.array(rows), np.array(cols)] == 0.0]
prob = cp.Problem(cp.Maximize(cp.sum(Xmat)), cons)
prob.solve(solver=cp.SCS, eps=1e-4, max_iters=800)
print(f"[H_{nH} fast-SCS theta] status={prob.status}, val={float(prob.value):.4f} (cap_10D={float(prob.value)**2:.1f}), t={time.time()-t0:.2f}s", flush=True)

# 2. Lossless twin-merging of m=63
seen = set()
frontier_pts = []
for k in ['A', 'D', 'H', 'V', 'O']:
    for v in base[k]:
        if v not in seen:
            seen.add(v)
            frontier_pts.append(v)

cur_sets = [base['B'], base['N']] + [[v] for v in frontier_pts]
w, adj = tr.verify_letters(cur_sets, nbrs)

def twin_merge(sets, adj):
    # Merge frontier classes i,j >= 2 that are independent and have identical conflict rows against all k != i,j!
    m = len(sets)
    groups = [list(s) for s in sets]
    changed = True
    while changed:
        changed = False
        m = len(groups)
        for i in range(2, m):
            for j in range(i + 1, m):
                if adj[i, j]:
                    continue
                same = True
                for k in range(m):
                    if k != i and k != j and adj[i, k] != adj[j, k]:
                        same = False
                        break
                if same:
                    groups[i] = sorted(set(groups[i]) | set(groups[j]))
                    groups.pop(j)
                    _, adj = tr.verify_letters(groups, nbrs)
                    changed = True
                    break
            if changed:
                break
    return groups

merged_lossless = twin_merge(cur_sets, adj)
w_ll, adj_ll = tr.verify_letters(merged_lossless, nbrs)
th_ll = tr.compute_weighted_lovasz_theta(w_ll, adj_ll)
print(f"[LOSSLESS TWIN-MERGED] m={len(merged_lossless)} (from 63), weights={w_ll.tolist()}, theta_w={th_ll:.6f} (5D_rate={th_ll**0.2:.8f}), t={time.time()-t0:.2f}s", flush=True)

# Greedy merge to target_m <= 14 (merging pairs i,j >= 2 that are independent AND minimize |diff conflicts| weighted by vertex counts)
def greedy_reduce(sets, target_m=14):
    groups = [list(s) for s in sets]
    w, adj = tr.verify_letters(groups, nbrs)
    while len(groups) > target_m:
        m = len(groups)
        best_pair = None
        best_cost = 10**9
        for i in range(2, m):
            for j in range(i + 1, m):
                if adj[i, j]:
                    continue
                cost = sum(int(w[k]) for k in range(m) if k != i and k != j and (adj[i, k] != adj[j, k]))
                # Penalty weighted by new conflicts created!
                if cost < best_cost:
                    best_cost = cost
                    best_pair = (i, j)
        if best_pair is None:
            break
        i, j = best_pair
        groups[i] = sorted(set(groups[i]) | set(groups[j]))
        groups.pop(j)
        w, adj = tr.verify_letters(groups, nbrs)
    return groups, w, adj

for tm in (14, 11):
    g_c, w_c, adj_c = greedy_reduce(merged_lossless, target_m=tm)
    m_c = len(w_c)
    th_c = tr.compute_weighted_lovasz_theta(w_c, adj_c)
    # Build maximal cliques for CP-SAT q=2 and q=3!
    cliques = []
    def bk(R, P, X):
        if not P and not X:
            cliques.append(list(R))
            return
        u = next(iter(P | X))
        nbr_u = {j for j in range(m_c) if j != u and adj_c[u, j]}
        for v in list(P - nbr_u):
            nbr_v = {j for j in range(m_c) if j != v and adj_c[v, j]}
            bk(R | {v}, P & nbr_v, X & nbr_v)
            P.remove(v)
            X.add(v)
    bk(set(), set(range(m_c)), set())

    # q=2 CP-SAT
    m2 = cp_model.CpModel()
    x2 = [[m2.NewBoolVar(f"x_{a}_{b}") for b in range(m_c)] for a in range(m_c)]
    for c1 in cliques:
        for c2 in cliques:
            vs = [x2[a][b] for a in c1 for b in c2]
            if len(vs) > 1:
                m2.AddAtMostOne(vs)
    m2.Maximize(sum(int(w_c[a] * w_c[b]) * x2[a][b] for a in range(m_c) for b in range(m_c)))
    s2 = cp_model.CpSolver()
    s2.parameters.num_search_workers = 4
    s2.parameters.max_time_in_seconds = 15.0
    st2 = s2.Solve(m2)
    v2 = int(round(s2.ObjectiveValue()))
    ub2 = int(round(s2.BestObjectiveBound()))

    # q=3 CP-SAT (d=15 target >= 49,652,823; check S3b_base7 baseline = ?)
    m3 = cp_model.CpModel()
    x3 = [[[m3.NewBoolVar(f"y_{a}_{b}_{c}") for c in range(m_c)] for b in range(m_c)] for a in range(m_c)]
    for c1 in cliques:
        for c2 in cliques:
            for c3 in cliques:
                vs = [x3[a][b][c] for a in c1 for b in c2 for c in c3]
                if len(vs) > 1:
                    m3.AddAtMostOne(vs)
    m3.Maximize(sum(int(w_c[a] * w_c[b] * w_c[c]) * x3[a][b][c] for a in range(m_c) for b in range(m_c) for c in range(m_c)))
    s3 = cp_model.CpSolver()
    s3.parameters.num_search_workers = 4
    s3.parameters.max_time_in_seconds = 30.0
    st3 = s3.Solve(m3)
    v3 = int(round(s3.ObjectiveValue()))
    ub3 = int(round(s3.BestObjectiveBound()))
    print(f"[COMPACT m={m_c}] cliques={len(cliques)}, theta_w={th_c:.6f}, q2={v2} (ub={ub2}, {s2.StatusName(st2)}), q3={v3} (rate={(v3**(1.0/15.0)):.8f}, ub={ub3}, target=49652823, {s3.StatusName(st3)}), t={time.time()-t0:.2f}s", flush=True)
