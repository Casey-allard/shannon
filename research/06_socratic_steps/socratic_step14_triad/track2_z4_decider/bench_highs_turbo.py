#!/usr/bin/env python3
"""Step 14 Track 2A — 25-Second Turbo Benchmark for Z4_H150_152_4D (k7..k0):
Tests:
  1. Dominated-clique & redundant-cut pruning on G[rem] (how many of 3,056 cliques survive?!)
  2. HiGHS 1.16.0 options: mip_heuristic_effort=0.0 vs default, 1T vs 6T, cost=-1 vs cost=0!
  3. Whether OR-Tools SCIP is available and how fast it closes k7_u30.v76 (rem=340)!
Strictly -B -W error clean!
"""
from __future__ import annotations

import multiprocessing as mp
import os
import sys
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import highspy
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from z4_cut_supercharge import build_orb_pts_exact


def prune_cliques_for_rem(cliques, rem):
    rset = set(rem)
    # Keep only unique cliques restricted to rem, then remove any C1 subset of C2!
    subs = sorted({frozenset(u for u in clq if u in rset) for clq in cliques if sum(1 for u in clq if u in rset) >= 2},
                  key=len, reverse=True)
    maximal = []
    # Use bitmasks for ultra-fast subset test!
    rmap = {u: i for i, u in enumerate(rem)}
    masks = []
    for s in subs:
        m = 0
        for u in s:
            m |= (1 << rmap[u])
        if any((m & om) == m for om in masks):
            continue
        masks.append(m)
        maximal.append(tuple(sorted(rmap[u] for u in s)))
    return maximal


def run_worker_highs(args):
    lbl, rem, forced, target_rem, max_clqs, geom, threads, cost_neg1, heur_eff, tlim = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", threads)
    h.setOptionValue("time_limit", tlim)
    h.setOptionValue("mip_feasibility_tolerance", 1e-7)
    h.setOptionValue("primal_feasibility_tolerance", 1e-8)
    if heur_eff is not None:
        h.setOptionValue("mip_heuristic_effort", heur_eff)
    h.addVars(nr, np.zeros(nr), np.ones(nr))
    h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
    if cost_neg1:
        h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))
    h.addRow(float(target_rem), highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
    for sub in max_clqs:
        h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
    for ents, b in geom:
        cf = sum(c for u, c in ents if u in fset)
        be = b - cf
        if be < 0:
            return lbl, "Infeasible", 0, 0.0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for idx, _ in sub:
                h.changeColBounds(idx, 0.0, 0.0)
        elif sum(c for _, c in sub) > be:
            h.addRow(-highspy.kHighsInf, float(be), len(sub),
                     np.array([p[0] for p in sub], dtype=np.int32),
                     np.array([float(p[1]) for p in sub], dtype=np.float64))
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    nds = int(h.getInfo().mip_node_count)
    return lbl, st, nds, round(time.time() - t0, 2)


def main():
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    orb_pts = build_orb_pts_exact()
    slice1_cuts = []
    for t_s, g, ub in [(0, 2, 15), (1, 1, 30), (2, 1, 30), (3, 1, 16)]:
        for ax in range(4):
            for tv in sorted({t_s, (-t_s) % 7}):
                ea = [(u, sum(1 for p in orb_pts[u] if p[ax] == tv)) for u in range(n)]
                ea = [(u, c // g) for u, c in ea if c > 0]
                slice1_cuts.append((ea, ub))
    all_geom = slab3_cuts + slab2_cuts + tube1_cuts + slice1_cuts

    forb7 = set()
    for j in range(7):
        forb7 |= set(orbits[j])
    u7 = orbits[7][0]
    rem7 = [v for v in range(n) if v != u7 and v not in adj[u7] and v not in forb7]
    c1_k7 = {32, 33, 39, 40, 76, 77, 83, 84, 190, 191, 197, 198, 229, 235, 236}
    rv76 = [v for v in rem7 if v != 76 and v not in adj[76] and v not in c1_k7]

    t_p = time.time()
    max_clqs_76 = prune_cliques_for_rem(cliques, rv76)
    max_clqs_k7 = prune_cliques_for_rem(cliques, rem7)
    rmap76 = {u: i for i, u in enumerate(rv76)}
    raw_clqs_76 = [tuple(rmap76[u] for u in c if u in rmap76) for c in cliques if sum(1 for u in c if u in rmap76) >= 2]
    print(f"Clique pruning ({time.time()-t_p:.2f}s): rv76 {len(raw_clqs_76)} -> {len(max_clqs_76)} maximal! | k7 {len(cliques)} -> {len(max_clqs_k7)} maximal!", flush=True)

    # Check if OR-Tools SCIP is installed
    try:
        from ortools.linear_solver import pywraplp
        s_scip = pywraplp.Solver.CreateSolver("SCIP")
        print(f"OR-Tools SCIP available: {s_scip is not None}", flush=True)
    except Exception as e:
        print(f"SCIP check error: {e}", flush=True)

    # Run 6 configs in PARALLEL via spawn (each 1T!) to test BOTH spawn safety AND 1T speed simultaneously!!
    ctx = mp.get_context("spawn")
    jobs = [
        ("1T raw_clq cost=-1 heur=def",  rv76, [u7, 76], 25, raw_clqs_76, all_geom, 1, True,  None, 40.0),
        ("1T max_clq cost=-1 heur=def",  rv76, [u7, 76], 25, max_clqs_76, all_geom, 1, True,  None, 40.0),
        ("1T max_clq cost=-1 heur=0.0",  rv76, [u7, 76], 25, max_clqs_76, all_geom, 1, True,  0.0,  40.0),
        ("1T max_clq cost=-1 heur=0.01", rv76, [u7, 76], 25, max_clqs_76, all_geom, 1, True,  0.01, 40.0),
        ("1T max_clq cost=0  heur=0.0",  rv76, [u7, 76], 25, max_clqs_76, all_geom, 1, False, 0.0,  40.0),
        ("1T max_clq base_g  heur=0.0",  rv76, [u7, 76], 25, max_clqs_76, slab3_cuts + slab2_cuts + tube1_cuts, 1, True, 0.0, 40.0),
    ]
    tw = time.time()
    with ctx.Pool(processes=6) as pool:
        results = pool.map(run_worker_highs, jobs)
    print(f"\n=== 6-WAY SPAWN PARALLEL 1T HiGHS RESULTS (total wall = {time.time()-tw:.2f}s) ===", flush=True)
    for lbl, st, nds, sc in results:
        print(f"  [{lbl:30s}] status={st:12s} nodes={nds:6,} ({sc:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
