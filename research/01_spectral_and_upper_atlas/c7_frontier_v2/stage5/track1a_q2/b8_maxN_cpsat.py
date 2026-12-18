#!/usr/bin/env python3
"""Quick 20s Joint 3-Set CP-SAT checking whether b=8, c=367 around baseR5 can boost N from 322 to >= 335!"""
import time, numpy as np
from ortools.sat.python import cp_model

N5 = 16807
coords = np.array([[(v//2401)%7, (v//343)%7, (v//49)%7, (v//7)%7, v%7] for v in range(N5)], dtype=np.int32)
offs_open = np.array([(a,b,c,d,e) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1)
                      for d in (-1,0,1) for e in (-1,0,1) if (a,b,c,d,e)!=(0,0,0,0,0)], dtype=np.int32)
offs_closed = np.array([(a,b,c,d,e) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1)
                        for d in (-1,0,1) for e in (-1,0,1)], dtype=np.int32)
def nbr_closed(v):
    nb = (coords[v] + offs_closed) % 7
    return (nb[:,0]*2401 + nb[:,1]*343 + nb[:,2]*49 + nb[:,3]*7 + nb[:,4]).tolist()
def nbr_open(v):
    nb = (coords[v] + offs_open) % 7
    return (nb[:,0]*2401 + nb[:,1]*343 + nb[:,2]*49 + nb[:,3]*7 + nb[:,4]).tolist()
def load(name):
    return set(int(x) for x in open(f"/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/base_{name}.txt").read().split())

B0, H0, V0, X0, A0, D0 = [load(k) for k in ("B","H","V","X","A","D")]
# Maximize N = |X \ (N[H] U N[V])| on baseR5 while allowing ALL 16 ports + k closest B & X to move!
# Center around A0 U D0 (the 45 vertices of X currently touching H or V!)
centers = list(A0 | D0)
def min_dist(v):
    d = np.abs(coords[centers] - coords[v])
    d = np.minimum(d, 7 - d)
    return int(np.min(np.sum(d*d, axis=1)))

for k in (25, 45, 65):
    t0 = time.time()
    B_sorted = sorted(B0, key=min_dist)
    X_sorted = sorted(X0, key=min_dist)
    B_fix = set(B_sorted[k:])
    X_fix = set(X_sorted[k:])
    blkB = set(); blkX = set()
    for v in B_fix: blkB.update(nbr_closed(v))
    for v in X_fix: blkX.update(nbr_closed(v))
    U = sorted(v for v in range(N5) if v not in blkB)
    UX = sorted(v for v in range(N5) if v not in blkX)
    model = cp_model.CpModel()
    a = {u: model.NewBoolVar(f"a{u}") for u in U}
    b = {u: model.NewBoolVar(f"b{u}") for u in U}
    x = {u: model.NewBoolVar(f"x{u}") for u in UX}
    model.Add(sum(a.values()) >= 367 - len(B_fix))
    model.Add(sum(b.values()) >= 367 - len(B_fix))
    model.Add(sum(x.values()) >= 367 - len(X_fix))
    Uset, UXset = set(U), set(UX)
    for u in U:
        for nb in nbr_open(u):
            if nb > u and nb in Uset:
                model.Add(a[u] + a[nb] <= 1); model.Add(b[u] + b[nb] <= 1)
    for u in UX:
        for nb in nbr_open(u):
            if nb > u and nb in UXset:
                model.Add(x[u] + x[nb] <= 1)
    h = {}; v = {}
    for u in U:
        hv = model.NewBoolVar(f"h{u}"); vv = model.NewBoolVar(f"v{u}")
        model.Add(hv >= a[u] - b[u]); model.Add(hv <= a[u]); model.Add(hv <= 1 - b[u])
        model.Add(vv >= b[u] - a[u]); model.Add(vv <= b[u]); model.Add(vv <= 1 - a[u])
        h[u] = hv; v[u] = vv
    model.Add(sum(h.values()) >= 8); model.Add(sum(v.values()) >= 8)
    # Track N_cnt = sum over z in X_fix U UX of (x_z == 1 and ih_z == 0 and iv_z == 0)
    n_terms = []
    for z in sorted(X_fix | UXset):
        nbs = nbr_closed(z)
        hn = [h[u] for u in nbs if u in h]
        vn = [v[u] for u in nbs if u in v]
        if not hn and not vn:
            n_terms.append(1 if z in X_fix else x[z])
            continue
        ih = model.NewBoolVar(f"ih{z}") if hn else 0
        iv = model.NewBoolVar(f"iv{z}") if vn else 0
        for he in hn: model.Add(ih >= he)
        for ve in vn: model.Add(iv >= ve)
        if z in X_fix:
            model.Add(ih + iv <= 1)
            nz = model.NewBoolVar(f"n{z}")
            model.Add(nz <= 1 - ih); model.Add(nz <= 1 - iv)
            n_terms.append(nz)
        else:
            model.Add(x[z] + ih + iv <= 2)
            nz = model.NewBoolVar(f"n{z}")
            model.Add(nz <= x[z]); model.Add(nz <= 1 - ih); model.Add(nz <= 1 - iv)
            n_terms.append(nz)
    model.Maximize(sum(n_terms))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 18.0
    solver.parameters.num_search_workers = 4
    st = solver.Solve(model)
    print(f"[MAX-N b>=8 k={k}] |U|={len(U)} |UX|={len(UX)} | status={solver.StatusName(st)} in {time.time()-t0:.2f}s | best_N={solver.ObjectiveValue() if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1} (bound={solver.BestObjectiveBound():.1f})", flush=True)
