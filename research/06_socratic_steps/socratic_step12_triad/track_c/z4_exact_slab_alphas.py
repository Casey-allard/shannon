#!/usr/bin/env python3
"""GENIUS CHECK on Z4_H150_152_4D:
1. Check what wit26 achieves on each of the 8 3D-slabs, 76 2D-slabs, and 344 1D-tubes!
2. Compute the EXACT maximum of sum c_S(u) x_u over Z4_H150_152_4D for:
     - S_{3,4} (only 272 active vertices!! Wait: if exact max < 32, say 28 or 30, huge LP drop!)
     - Single slice {x_0 = 0} (only ~180 vertices!), {x_0 = 3} (only 272 vertices!)
     - ALL 76 2D-slabs (each has only ~50-120 active vertices!! Exact alpha in <0.1s each!!)
     - 3D-slabs S_{0,1} (383v), S_{1,2} (481v), S_{2,3} (468v) via CP-SAT!
3. Check LP reduced costs and recompute Global LP with ALL exact tightened slab cuts!
"""
from __future__ import annotations
import json, math, os, time
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "2"

import sys
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c")
from z4_exact_decider import build_z4_exact, solve_lp_sub


def exact_max_linear_on_z4(entries, adj_bits, cliques, ub_hint, tlim=10.0, workers=4):
    """Maximize sum_{(u,c) in entries} c * x_u over independent sets of Z4_H150_152_4D."""
    verts = [u for u, _ in entries]
    vmap = {u: i for i, u in enumerate(verts)}
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(verts))]
    for clq in cliques:
        sub = [vmap[u] for u in clq if u in vmap]
        if len(sub) >= 2:
            m.AddAtMostOne(x[i] for i in sub)
    m.Maximize(sum(c * x[vmap[u]] for u, c in entries))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = tlim
    st = s.Solve(m)
    obj = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(math.floor(s.BestObjectiveBound() + 1e-6))
    return s.StatusName(st), obj, ub, round(s.WallTime(), 2)


def main():
    t0 = time.time()
    n, adj, adj_bits, spec, cliques, slab3_cuts, slab2_cuts, tube1_cuts, orb_pts = build_z4_exact()
    wit26 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json"))["local_search"]["witness"]
    wset = set(wit26)

    print("=== 1. EXACT MAX OF ALL 4 DISTINCT 3D-SLABS INSIDE Z4_H150_152_4D ===", flush=True)
    # Note: axis pair (0,2) and (1,3) are isomorphic under N/H! Let's check the 4 slabs on axis 0:
    for t in [0, 1, 2, 3]:
        t1 = (t + 1) % 7
        entries = []
        for u in range(n):
            cnt = sum(1 for p in orb_pts[u] if p[0] in (t, t1))
            if cnt > 0:
                entries.append((u, cnt))
        wval = sum(c for u, c in entries if u in wset)
        st, obj, ub, sec = exact_max_linear_on_z4(entries, adj_bits, cliques, 33, tlim=12.0, workers=4)
        print(f"  3D-slab x0 in {{{t},{t1}}} (|V|={len(entries):3d}, wit26={wval:2d}): status={st:10s} lb={obj:2d} ub={ub:2d} ({sec:.2f}s)", flush=True)

    print("\n=== 2. EXACT MAX OF ALL 76 2D-SLABS INSIDE Z4_H150_152_4D ===", flush=True)
    tighter_slab2 = []
    n_improved = 0
    for idx, (ents, rhs) in enumerate(slab2_cuts):
        # Compute GCD factor used earlier to know original scale
        # Only need to maximize sum c * x_u directly (exact integer RHS <= rhs!)
        st, obj, ub, sec = exact_max_linear_on_z4(ents, adj_bits, cliques, rhs, tlim=1.0, workers=2)
        best_rhs = min(rhs, ub) if st in ("OPTIMAL", "FEASIBLE") else rhs
        if best_rhs < rhs:
            n_improved += 1
            print(f"  [TIGHTENED 2D-SLAB #{idx:2d}] |V|={len(ents):3d} old_rhs={rhs} -> NEW_EXACT_RHS={best_rhs} (status={st}, {sec:.2f}s)!", flush=True)
        tighter_slab2.append((ents, best_rhs))
    print(f"  Improved {n_improved}/{len(slab2_cuts)} 2D-slabs!", flush=True)

    # Check single-slice {x_0 = t} max for t = 0, 1, 2, 3!
    print("\n=== 3. EXACT MAX OF SINGLE SLICES {x_0 = t} INSIDE Z4_H150_152_4D ===", flush=True)
    slice_cuts = []
    for t in [0, 1, 2, 3]:
        entries = []
        for u in range(n):
            cnt = sum(1 for p in orb_pts[u] if p[0] == t)
            if cnt > 0:
                entries.append((u, cnt))
        wval = sum(c for u, c in entries if u in wset)
        st, obj, ub, sec = exact_max_linear_on_z4(entries, adj_bits, cliques, 33, tlim=8.0, workers=4)
        print(f"  1-slice x0 == {t} (|V|={len(entries):3d}, wit26={wval:2d}): status={st:10s} lb={obj:2d} ub={ub:2d} ({sec:.2f}s)", flush=True)
        # Apply to all 4 axes (symmetric under N/H!)
        for ax in range(4):
            for tv in ({t, (-t) % 7}):
                e_ax = [(u, sum(1 for p in orb_pts[u] if p[ax] == tv)) for u in range(n)]
                e_ax = [(u, c) for u, c in e_ax if c > 0]
                slice_cuts.append((e_ax, ub))

    # Recompute Global LP with tightened 2D-slabs + 1-slice cuts + ALL existing cuts!
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    lp_new, x_new = solve_lp_sub(list(range(n)), [], clq_cuts + slab3_cuts + tighter_slab2 + tube1_cuts + slice_cuts)
    print(f"\n>>> NEW GLOBAL LP (with tightened 2D-slabs + 1-slice cuts) = {lp_new:.6f} <<< (in {time.time()-t0:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
