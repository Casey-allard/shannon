#!/usr/bin/env python3
"""Step 14 Track 2A — 30-Second Verbose Progress Diagnostic on k4_u81.v41 (rem=371) & k4_u81 (rem=442):
Inspects actual SCIP 1T vs HiGHS 1T open-node count & dual-bound trajectory (so we choose the exact
fastest algorithm to close k4..k0 instead of flying blind!).
Also inspects U_5 = O_0 U ... U O_4 structure (80 vertices)!
Strictly -B -W error clean!
"""
from __future__ import annotations

import json
import os
import sys
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

import highspy
import numpy as np
from ortools.linear_solver import pywraplp

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from bench_highs_turbo import prune_cliques_for_rem
from z4_scip_master_decider import solve_lp_sub, pick_best_split_clique


def main():
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    wset = set(wit26)

    # 1. Inspect U_5 = O_0..O_4 (80 vertices!)
    U5 = sorted(u for k in range(5) for u in orbits[k])
    print(f"U5 = O_0..O_4: |U5|={len(U5)}, |wit26 cap U5|={sum(1 for u in U5 if u in wset)}", flush=True)
    for k in range(5):
        u0 = orbits[k][0]
        in_o = [v for v in orbits[k] if v != u0 and v not in adj[u0]]
        print(f"  O_{k} (u0={u0:3d}): |O_k|={len(orbits[k])}, non-nbrs of u0 in O_k = {len(in_o)}, |wit26 cap O_k|={sum(1 for v in orbits[k] if v in wset)}", flush=True)

    # 2. Check k4_u81.v41 (rem=371) with SCIP 1T verbose (25s) AND HiGHS 1T verbose (25s)
    forb4 = set()
    for j in range(4):
        forb4 |= set(orbits[j])
    u4 = orbits[4][0]
    rem4 = [v for v in range(n) if v != u4 and v not in adj[u4] and v not in forb4]
    _, x_lp4 = solve_lp_sub(rem4, [u4], all_lp)
    c1 = pick_best_split_clique(rem4, cliques, adj, x_lp4, max_sz=16)
    c1set = set(c1)
    v0 = c1[0]
    rv0 = [w for w in rem4 if w != v0 and w not in adj[v0] and w not in c1set]
    mc0 = prune_cliques_for_rem(cliques, rv0)
    print(f"\n=== 1. SCIP 1T VERBOSE ON k4_u81.v{v0} (rem={len(rv0)}, target=25, tlim=25s) ===", flush=True)
    fset = {u4, v0}; rmap = {u: i for i, u in enumerate(rv0)}; nr = len(rv0)
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(25000)
    s.SetNumThreads(1)
    s.EnableOutput()
    x = [s.BoolVar(f"x{i}") for i in range(nr)]
    s.Add(sum(x) >= 25)
    for sub in mc0:
        s.Add(sum(x[i] for i in sub) <= 1)
    for ents, b in base_g:
        be = b - sum(c for u, c in ents if u in fset)
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if sub and sum(c for _, c in sub) > be:
            s.Add(sum(c * x[ix] for ix, c in sub) <= be)
    s.Maximize(sum(x))
    s.Solve()

    print(f"\n=== 2. HiGHS 1T VERBOSE ON k4_u81.v{v0} (rem={len(rv0)}, target=25, tlim=25s) ===", flush=True)
    h = highspy.Highs()
    h.setOptionValue("output_flag", True)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", 25.0)
    h.setOptionValue("mip_heuristic_effort", 0.0)
    h.addVars(nr, np.zeros(nr), np.ones(nr))
    h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
    h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))
    h.addRow(25.0, highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
    for sub in mc0:
        h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
    for ents, b in base_g:
        be = b - sum(c for u, c in ents if u in fset)
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if sub and sum(c for _, c in sub) > be:
            h.addRow(-highspy.kHighsInf, float(be), len(sub),
                     np.array([p[0] for p in sub], dtype=np.int32),
                     np.array([float(p[1]) for p in sub], dtype=np.float64))
    h.run()


if __name__ == "__main__":
    main()
