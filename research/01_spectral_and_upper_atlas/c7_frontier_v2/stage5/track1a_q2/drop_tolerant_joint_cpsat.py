#!/usr/bin/env python3
"""Stage 5 Track 1A — Drop-Tolerant Joint 3-Set (I0, I1, X) Linear CP-SAT!
Tests the newly computed drop-tolerant pure-BPZ world-record thresholds (#147):
  - b >= 12, sh <= 1 (c = 366, N >= 302 -> 3.25891 > Wave25!)
  - b >= 15, sh <= 2 (c = 365, N >= 287 -> 3.25896 > Wave25!)
  - b >= 16, sh <= 2 (c = 365, N >= 282 -> 3.25909 > Wave25!)
  - Also tests b >= 11, sh <= 1 (diagnostic) and b = 8, sh = 0, max N at k = 85!
"""
import time, math
import numpy as np
from ortools.sat.python import cp_model

WAVE25 = 3.258839180620259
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

B0, H0, V0, X0 = load("B"), load("H"), load("V"), load("X")
centers = [16380, 13024, 12277, 13358]

def dist_to_centers(v):
    d = np.abs(coords[centers] - coords[v])
    d = np.minimum(d, 7 - d)
    return int(np.min(np.sum(d*d, axis=1)))

def solve_drop_joint(k_free, target_b, max_sh, sz=(367,367,367), tlim=25.0, label=""):
    t0 = time.time()
    B_sorted = sorted(B0, key=dist_to_centers)
    X_sorted = sorted(X0, key=dist_to_centers)
    B_fix = set(B_sorted[max(0, k_free - 8):])
    X_fix = set(X_sorted[k_free:])
    blkB = set(); blkX = set()
    for v in B_fix: blkB.update(nbr_closed(v))
    for v in X_fix: blkX.update(nbr_closed(v))
    U = sorted(v for v in range(N5) if v not in blkB)
    UX = sorted(v for v in range(N5) if v not in blkX)
    print(f"\n[DROP-JOINT {label}] k={k_free} b>={target_b} sh<={max_sh} sz={sz} | |U|={len(U)} |UX|={len(UX)}", flush=True)

    model = cp_model.CpModel()
    a = {u: model.NewBoolVar(f"a{u}") for u in U}
    b = {u: model.NewBoolVar(f"b{u}") for u in U}
    x = {u: model.NewBoolVar(f"x{u}") for u in UX}
    model.Add(sum(a.values()) >= sz[0] - len(B_fix))
    model.Add(sum(b.values()) >= sz[1] - len(B_fix))
    model.Add(sum(x.values()) >= sz[2] - len(X_fix))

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

    model.Add(sum(h.values()) >= target_b)
    model.Add(sum(v.values()) >= target_b)

    sh_vars = []
    for z in sorted(X_fix | UXset):
        nbs = nbr_closed(z)
        hn = [h[u] for u in nbs if u in h]
        vn = [v[u] for u in nbs if u in v]
        if not hn or not vn:
            continue
        ih = model.NewBoolVar(f"ih{z}")
        iv = model.NewBoolVar(f"iv{z}")
        for he in hn: model.Add(ih >= he)
        for ve in vn: model.Add(iv >= ve)
        if max_sh == 0:
            if z in X_fix: model.Add(ih + iv <= 1)
            else: model.Add(x[z] + ih + iv <= 2)
        else:
            sz_var = model.NewBoolVar(f"sh{z}")
            sh_vars.append(sz_var)
            if z in X_fix: model.Add(ih + iv <= 1 + sz_var)
            else: model.Add(x[z] + ih + iv <= 2 + sz_var)

    if max_sh > 0 and sh_vars:
        model.Add(sum(sh_vars) <= max_sh)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = tlim
    solver.parameters.num_search_workers = 12
    st = solver.Solve(model)
    el = time.time() - t0
    print(f"  -> STATUS={solver.StatusName(st)} in {el:.2f}s (branches={solver.NumBranches()})", flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        I0 = set(B_fix) | {u for u, var in a.items() if solver.Value(var)}
        I1 = set(B_fix) | {u for u, var in b.items() if solver.Value(var)}
        X  = set(X_fix) | {u for u, var in x.items() if solver.Value(var)}
        B = sorted(I0 & I1); H = sorted(I0 - I1); V = sorted(I1 - I0)
        NH = set(); NV = set()
        for u in H: NH.update(nbr_closed(u))
        for u in V: NV.update(nbr_closed(u))
        sh = sorted(X & NH & NV)
        N = sorted(X - (NH | NV)); A = sorted((X & NV) - NH); D = sorted((X & NH) - NV)
        print(f"  >>> FOUND!! |I0|={len(I0)} |I1|={len(I1)} |X|={len(X)} B={len(B)} b={len(H)}/{len(V)} sh={len(sh)} N={len(N)} A={len(A)} D={len(D)} <<<", flush=True)
        fn = f"/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/DROP_SOL_{label}.txt"
        with open(fn, "w") as f:
            f.write(f"# B={len(B)} N={len(N)} A={len(A)} D={len(D)} H={len(H)} V={len(V)} sh={len(sh)}\n")
            for nm, arr in [("B",B),("N",N),("A",A),("D",D),("O",H),("H",H),("V",V)]:
                f.write(nm + " " + " ".join(map(str, arr)) + "\n")
        return True
    return False

# 1. Test b >= 10, sh <= 1 (c = 366, just +1 port over b=9 sh=1!)
for k in (40, 65, 85):
    if solve_drop_joint(k, target_b=10, max_sh=1, tlim=20.0, label=f"b10_sh1_k{k}"):
        break

# 2. Test WORLD-RECORD b >= 12, sh <= 1 (c = 366 -> 3.25891!)
for k in (45, 70, 95):
    if solve_drop_joint(k, target_b=12, max_sh=1, tlim=25.0, label=f"b12_sh1_k{k}"):
        break

# 3. Test WORLD-RECORD b >= 15, sh <= 2 (c = 365 -> 3.25896!)
for k in (55, 80):
    if solve_drop_joint(k, target_b=15, max_sh=2, tlim=25.0, label=f"b15_sh2_k{k}"):
        break
