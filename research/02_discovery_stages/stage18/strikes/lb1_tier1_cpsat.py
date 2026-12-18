#!/usr/bin/env python3
"""
LB-1 Calibration Gate: Tier 1A ((C_7^3 \ N[0^3]) x C_7, 2212v, target N >= 105 -> 3.225390)
and Tier 1C (H_40 x C_7^2, 1960v, target N >= 98 -> 3.226781).
Uses tight 2^4-box maximal clique formulation + OR-Tools CP-SAT (8 workers) +
fast greedy/swap warm-start hints + exact 0-edge verification.
"""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")

def c7_adj(u, v):
    if u == v:
        return False
    return all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(u, v))

def verify_indep(pts):
    arr = np.array(pts, dtype=np.int16)
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    cdiff = np.minimum(diff, 7 - diff)
    adj = (np.max(cdiff, axis=2) <= 1)
    np.fill_diagonal(adj, False)
    assert int(np.sum(adj)) == 0, "EDGE CONFLICT DETECTED!"
    return True

def kraft_root(k, d1, N, d2):
    # Solve k / r^d1 + N / r^d2 = 1 => r^d2 - k*r^(d2-d1) - N = 0
    coeffs = [0.0] * (d2 + 1)
    coeffs[0] = 1.0
    coeffs[d1] = -float(k)
    coeffs[d2] = -float(N)
    roots = np.roots(coeffs)
    reals = [r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 1.0]
    return float(max(reals))

def build_punched_verts(d_hole, d_tot):
    verts = []
    for p in itertools.product(range(7), repeat=d_tot):
        if any(min(p[j], 7 - p[j]) >= 2 for j in range(d_hole)):
            verts.append(p)
    return verts

def build_maximal_boxes(verts, d_tot):
    pos = {v: i for i, v in enumerate(verts)}
    seen = set()
    boxes = []
    for z in itertools.product(range(7), repeat=d_tot):
        b = tuple(sorted(
            pos[tuple((z[j] + a[j]) % 7 for j in range(d_tot))]
            for a in itertools.product((0, 1), repeat=d_tot)
            if tuple((z[j] + a[j]) % 7 for j in range(d_tot)) in pos
        ))
        if len(b) >= 2 and b not in seen:
            seen.add(b)
            boxes.append(b)
    # Keep only maximal boxes (fast check via set inclusion among size-sorted)
    boxes_s = sorted([frozenset(b) for b in boxes], key=len, reverse=True)
    # Group by element for fast superset check
    elem_to_clqs = [set() for _ in range(len(verts))]
    maximal = []
    for b in boxes_s:
        it = iter(b)
        first = next(it)
        cands = elem_to_clqs[first].copy()
        for e in it:
            cands &= elem_to_clqs[e]
            if not cands:
                break
        if not cands:
            cid = len(maximal)
            maximal.append(tuple(sorted(b)))
            for e in b:
                elem_to_clqs[e].add(cid)
    return maximal

def fast_local_search(verts, d_tot, trials=20, steps=20000, seed=42):
    """Fast randomized (1,2)-swap + kick heuristic to generate strong CP-SAT hints."""
    rng = np.random.default_rng(seed)
    nv = len(verts)
    pos = {v: i for i, v in enumerate(verts)}
    deltas = [dt for dt in itertools.product((-1, 0, 1), repeat=d_tot) if any(dt)]
    adj = [[] for _ in range(nv)]
    for i, v in enumerate(verts):
        for dt in deltas:
            u = tuple((v[j] + dt[j]) % 7 for j in range(d_tot))
            j = pos.get(u)
            if j is not None:
                adj[i].append(j)
    adj_arr = [np.array(a, dtype=np.int32) for a in adj]

    best_S = []
    for tr in range(trials):
        in_S = np.zeros(nv, dtype=np.bool_)
        blk = np.zeros(nv, dtype=np.int16)
        order = rng.permutation(nv)
        for v in order:
            if blk[v] == 0:
                in_S[v] = True
                blk[adj_arr[v]] += 1
        cur = int(in_S.sum())
        for st in range(steps):
            cands = np.flatnonzero((~in_S) & (blk == 1))
            if len(cands) == 0:
                # Try kick: remove 2 random in S, refill
                s_idx = np.flatnonzero(in_S)
                rem = rng.choice(s_idx, size=min(3, len(s_idx)), replace=False)
                for u in rem:
                    in_S[u] = False
                    blk[adj_arr[u]] -= 1
                free = np.flatnonzero((~in_S) & (blk == 0))
                rng.shuffle(free)
                for w in free:
                    if blk[w] == 0:
                        in_S[w] = True
                        blk[adj_arr[w]] += 1
                cur = int(in_S.sum())
                if cur > len(best_S):
                    best_S = np.flatnonzero(in_S).tolist()
                continue
            v = int(cands[rng.integers(len(cands))])
            # Find unique blocker u in adj[v] & S
            nbrs = adj_arr[v]
            u = int(nbrs[in_S[nbrs]][0])
            in_S[u] = False
            blk[adj_arr[u]] -= 1
            in_S[v] = True
            blk[adj_arr[v]] += 1
            # Refill freed neighbors of u
            free = adj_arr[u][(~in_S[adj_arr[u]]) & (blk[adj_arr[u]] == 0)]
            if len(free) > 0:
                if len(free) > 1:
                    rng.shuffle(free)
                for w in free:
                    if blk[w] == 0:
                        in_S[w] = True
                        blk[adj_arr[w]] += 1
            cur = int(in_S.sum())
            if cur > len(best_S):
                best_S = np.flatnonzero(in_S).tolist()
    return best_S

def solve_tier(name, d_hole, d_tot, target_N, time_limit=45.0):
    t0 = time.time()
    verts = build_punched_verts(d_hole, d_tot)
    boxes = build_maximal_boxes(verts, d_tot)
    print(f"\n=== {name}: d_hole={d_hole}, d_tot={d_tot}, |V|={len(verts)}, max_boxes={len(boxes)}, target N>={target_N} ===", flush=True)

    # First inspect LP relaxation of box cliques
    from scipy.optimize import linprog
    from scipy.sparse import csc_matrix
    rows, cols, vals = [], [], []
    for r, b in enumerate(boxes):
        for i in b:
            rows.append(r); cols.append(i); vals.append(1.0)
    A = csc_matrix((vals, (rows, cols)), shape=(len(boxes), len(verts)))
    lp = linprog(-np.ones(len(verts)), A_ub=A, b_ub=np.ones(len(boxes)), bounds=(0, 1), method="highs")
    print(f"  Box-clique LP relaxation bar_chi_f = {-lp.fun:.6f}", flush=True)

    # Fast local search warm start
    hint_idx = fast_local_search(verts, d_tot, trials=12, steps=12000, seed=100 + d_hole)
    hint_pts = [verts[i] for i in hint_idx]
    verify_indep(hint_pts)
    print(f"  Fast local search warm start: N = {len(hint_idx)} ({time.time()-t0:.2f}s)", flush=True)

    # Exact CP-SAT with maximal boxes + warm-start hint
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(len(verts))]
    for b in boxes:
        model.Add(sum(x[i] for i in b) <= 1)

    # Also add exact lossless translation symmetry breaking on the last (d_tot - d_hole) C_7 coordinates:
    # By Z_7^{d_tot - d_hole} translation, fiber 0^{d_tot - d_hole} has >= floor(target_N / 7^(d_tot - d_hole))?
    # Better: maximize without unsafe LB, just break tie by making fiber 0 >= average? No, wait:
    # For d_tot - d_hole == 1 (Tier 1A), fiber t=0 has max cardinality among t=0..6! That's 100% exact!
    if d_tot - d_hole == 1:
        slices = [[] for _ in range(7)]
        for i, v in enumerate(verts):
            slices[v[-1]].append(x[i])
        s0 = sum(slices[0])
        for t in range(1, 7):
            model.Add(s0 >= sum(slices[t]))
        # Rotate hint so slice 0 is maximal
        scnt = [0] * 7
        for i in hint_idx:
            scnt[verts[i][-1]] += 1
        best_t = int(np.argmax(scnt))
        pos = {v: i for i, v in enumerate(verts)}
        hint_idx = [pos[verts[i][:-1] + ((verts[i][-1] - best_t) % 7,)] for i in hint_idx]
    elif d_tot - d_hole == 2:
        # Rotate hint so (0,0) fiber is maximal; add exact max-fiber constraint for a few or just >= ceil(obj/49)?
        # Adding all 48 inequalities is cheap for 1960 vars! Wait: check if it helps or hurts; just pin fiber(0,0) >= 2!
        f00 = [x[i] for i, v in enumerate(verts) if v[-2] == 0 and v[-1] == 0]
        model.Add(sum(f00) >= 2)
        fcnt = {}
        for i in hint_idx:
            key = (verts[i][-2], verts[i][-1])
            fcnt[key] = fcnt.get(key, 0) + 1
        best_f = max(fcnt.items(), key=lambda kv: kv[1])[0]
        pos = {v: i for i, v in enumerate(verts)}
        hint_idx = [pos[verts[i][:-2] + ((verts[i][-2] - best_f[0]) % 7, (verts[i][-1] - best_f[1]) % 7)] for i in hint_idx]

    hint_set = set(hint_idx)
    for i in range(len(verts)):
        model.AddHint(x[i], 1 if i in hint_set else 0)
    model.Maximize(sum(x))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    best_N = int(round(solver.ObjectiveValue()))
    ub = solver.BestObjectiveBound()
    chosen = [list(verts[i]) for i in range(len(verts)) if solver.Value(x[i]) == 1]
    verify_indep([tuple(p) for p in chosen])
    rho = kraft_root(1, d_hole, best_N, d_tot)
    dt = time.time() - t0
    print(f"  CP-SAT ({solver.StatusName(status)}): N = {best_N} (UB = {ub:.2f}) | rho = {rho:.10f} (vs 108^(1/4)={108**0.25:.10f}) | {dt:.2f}s", flush=True)

    # Save witness JSON
    out = {
        "name": name,
        "d_hole": d_hole,
        "d_tot": d_tot,
        "n_verts": len(verts),
        "status": solver.StatusName(status),
        "N": best_N,
        "cp_sat_ub": float(ub),
        "lp_bar_chi_f": float(-lp.fun),
        "rho": float(rho),
        "beats_108_quarter": bool(rho > 108 ** 0.25),
        "points": chosen,
    }
    (OUT_DIR / f"lb1_{name.lower()}.json").write_text(json.dumps(out))
    return out

if __name__ == "__main__":
    # Quick anatomy of exact d=3 H_40 x C_7 = 30
    r0 = solve_tier("tier0_h40_c7", d_hole=2, d_tot=3, target_N=30, time_limit=10.0)
    # Count boundary vs interior in H_40
    pts30 = r0["points"]
    shells = {}
    for p in pts30:
        d0 = min(p[0], 7 - p[0])
        d1 = min(p[1], 7 - p[1])
        key = tuple(sorted((d0, d1)))
        shells[key] = shells.get(key, 0) + 1
    print(f"  H_40 x C_7 (N=30) shell counts by sorted(|x0|,|x1|): {sorted(shells.items())}")
    # Also compare shell sizes in H_40:
    h40_shells = {}
    for p in itertools.product(range(7), repeat=2):
        d0, d1 = min(p[0], 7 - p[0]), min(p[1], 7 - p[1])
        if max(d0, d1) >= 2:
            key = tuple(sorted((d0, d1)))
            h40_shells[key] = h40_shells.get(key, 0) + 1
    print(f"  H_40 total shell sizes (x7 for C_7):                 {sorted((k, v*7) for k, v in h40_shells.items())}")
    print(f"  H_40 x C_7 density per shell:                        {sorted((k, round(shells.get(k,0)/(v*7), 4)) for k, v in h40_shells.items())}")

    r1c = solve_tier("tier1c_h40_c7sq", d_hole=2, d_tot=4, target_N=98, time_limit=45.0)
    r1a = solve_tier("tier1a_h316_c7", d_hole=3, d_tot=4, target_N=105, time_limit=45.0)
