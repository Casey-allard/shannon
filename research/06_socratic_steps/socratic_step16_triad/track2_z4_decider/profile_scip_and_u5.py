#!/usr/bin/env python3
"""Step 16 Track 2 — Profile SCIP & HiGHS on D2_max(306), measure depth-3 (rem~240) cost, and optimize U5 pair-orbit ordering."""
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
from ortools.linear_solver import pywraplp

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from bench_highs_turbo import prune_cliques_for_rem
from z4_scip_master_decider import solve_lp_sub, pick_best_split_clique

# Clean valid SCIP 9.x no-heuristics string (no invalid heuristics/diving/freq!)
SCIP_NO_HEUR_CLEAN = "\n".join([
    "heuristics/feaspump/freq = -1",
    "heuristics/rens/freq = -1",
    "heuristics/rins/freq = -1",
    "heuristics/dins/freq = -1",
    "heuristics/gins/freq = -1",
    "heuristics/alns/freq = -1",
    "heuristics/crossover/freq = -1",
    "heuristics/mutation/freq = -1",
    "heuristics/localbranching/freq = -1",
    "heuristics/locks/freq = -1",
    "heuristics/rounding/freq = -1",
    "heuristics/simplerounding/freq = -1",
    "heuristics/randrounding/freq = -1",
    "heuristics/zirounding/freq = -1",
    "heuristics/shifting/freq = -1",
    "heuristics/intshifting/freq = -1",
    "heuristics/oneopt/freq = -1",
    "heuristics/twoopt/freq = -1",
    "heuristics/undercover/freq = -1",
    "heuristics/subnlp/freq = -1",
    "heuristics/clique/freq = -1",
    "heuristics/vbounds/freq = -1",
    "heuristics/shiftandpropagate/freq = -1",
    "heuristics/completesol/freq = -1",
    "heuristics/coefdiving/freq = -1",
    "heuristics/farkasdiving/freq = -1",
    "heuristics/fracdiving/freq = -1",
    "heuristics/guideddiving/freq = -1",
    "heuristics/linesearchdiving/freq = -1",
    "heuristics/objpscostdiving/freq = -1",
    "heuristics/pscostdiving/freq = -1",
    "heuristics/rootsoldiving/freq = -1",
    "heuristics/veclendiving/freq = -1",
    "heuristics/distributiondiving/freq = -1",
    "heuristics/conflictdiving/freq = -1",
    "heuristics/adaptivediving/freq = -1",
    "heuristics/padm/freq = -1",
    "heuristics/dps/freq = -1",
])


def run_scip_p(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim, pstr, use_obj, verbose = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(int(tlim * 1000))
    s.SetNumThreads(1)
    if verbose:
        s.EnableOutput()
    if pstr:
        ok = s.SetSolverSpecificParametersAsString(pstr)
        if not ok:
            return lbl, "BAD_PARAM", 0, 0.0
    x = [s.BoolVar(f"x{i}") for i in range(nr)]
    s.Add(sum(x) >= target_rem)
    for sub in max_clqs:
        s.Add(sum(x[i] for i in sub) <= 1)
    for ents, b in geom:
        be = b - sum(c for u, c in ents if u in fset)
        if be < 0:
            return lbl, "INFEASIBLE", 0, 0.0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for ix, _ in sub:
                x[ix].SetBounds(0, 0)
        elif sum(c for _, c in sub) > be:
            s.Add(sum(c * x[ix] for ix, c in sub) <= be)
    if use_obj:
        s.Maximize(sum(x))
    st = s.Solve()
    st_map = {
        pywraplp.Solver.OPTIMAL: "OPTIMAL",
        pywraplp.Solver.FEASIBLE: "FEASIBLE",
        pywraplp.Solver.INFEASIBLE: "INFEASIBLE",
        pywraplp.Solver.NOT_SOLVED: "TIMEOUT",
    }
    return lbl, st_map.get(st, str(st)), int(s.nodes()), round(time.time() - t0, 2)


def main():
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    # Build D2_max (rem=306)
    forb4 = set()
    for j in range(4):
        forb4 |= set(orbits[j])
    u4 = orbits[4][0]
    rem4 = [v for v in range(n) if v != u4 and v not in adj[u4] and v not in forb4]
    _, x_lp4 = solve_lp_sub(rem4, [u4], all_lp)
    c1 = pick_best_split_clique(rem4, cliques, adj, x_lp4, max_sz=16)
    c1set = set(c1)
    ch1 = sorted((len([w for w in rem4 if w != v and w not in adj[v] and w not in c1set]), v) for v in c1)
    vmax = ch1[-1][1]
    rvmax = [w for w in rem4 if w != vmax and w not in adj[vmax] and w not in c1set]
    _, x_lpm = solve_lp_sub(rvmax, [u4, vmax], all_lp)
    c2 = pick_best_split_clique(rvmax, cliques, adj, x_lpm, max_sz=10)
    c2set = set(c2)
    ch2 = sorted((len([w for w in rvmax if w != v and w not in adj[v] and w not in c2set]), v) for v in c2)
    vc = ch2[-1][1]
    rvc = [w for w in rvmax if w != vc and w not in adj[vc] and w not in c2set]
    mcc = prune_cliques_for_rem(cliques, rvc)

    # 1. Verbose 1-run SCIP profile on D2_max(306) to see EXACT time breakdown!
    print("=== VERBOSE SCIP PROFILE ON D2_max (rem=306) ===", flush=True)
    res_v = run_scip_p(("verbose", rvc, [u4, vmax, vc], 24, mcc, base_g, 30.0, SCIP_NO_HEUR_CLEAN, True, True))
    print(f"Verbose result: {res_v}", flush=True)

    # 2. Test 12 clean SCIP parameter variants in parallel on D2_max(306)!
    jobs = [
        ("1. default",                     rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, "", True, False),
        ("2. NO_HEUR clean",               rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN, True, False),
        ("3. NO_HEUR feas(cost=0)",        rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN, False, False),
        ("4. NO_HEUR maxroundsroot=2",     rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN + "\nseparating/maxroundsroot = 2\nseparating/maxrounds = 1\n", True, False),
        ("5. NO_HEUR maxroundsroot=0",     rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN + "\nseparating/maxroundsroot = 0\nseparating/maxrounds = 0\n", True, False),
        ("6. NO_HEUR sep_off_except_clq",  rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN + "\nseparating/gomory/freq = -1\nseparating/cmir/freq = -1\nseparating/aggregation/freq = -1\nseparating/mcf/freq = -1\nseparating/strongcg/freq = -1\n", True, False),
        ("7. NO_HEUR presolve_fast",       rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN + "\npresolving/maxrounds = 2\n", True, False),
        ("8. NO_HEUR probing_off",         rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN + "\npropagating/probing/maxprerounds = 0\npropagating/probing/freq = -1\n", True, False),
        ("9. NO_HEUR dfs_nodesel",         rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN + "\nnodeselection/dfs/stdpriority = 500000\n", True, False),
        ("10. NO_HEUR bfs_nodesel",        rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN + "\nnodeselection/bfs/stdpriority = 500000\n", True, False),
        ("11. NO_HEUR conflict_aggr",      rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN + "\nconflict/fuiplevels = 1\nconflict/minmaxvars = 5\n", True, False),
        ("12. NO_HEUR aggr_odd_clq",       rvc, [u4, vmax, vc], 24, mcc, base_g, 40.0, SCIP_NO_HEUR_CLEAN + "\nseparating/clique/freq = 0\nseparating/oddcycle/freq = 0\n", True, False),
    ]
    ctx = mp.get_context("spawn")
    with ctx.Pool(processes=12) as pool:
        res = pool.map(run_scip_p, jobs)
    print("\n=== 12-WAY SCIP TUNING ON D2_max (rem=306) ===", flush=True)
    for lbl, st, nds, sc in sorted(res, key=lambda x: x[3]):
        print(f"  [{lbl:32s}] status={st:11s} nodes={nds:6,} ({sc:5.2f}s)", flush=True)

    # 3. Also check Depth-3 split of D2_max(306) -> child rems, LP values, and solve times!
    _, x_lpc = solve_lp_sub(rvc, [u4, vmax, vc], all_lp)
    c3 = pick_best_split_clique(rvc, cliques, adj, x_lpc, max_sz=10)
    c3set = set(c3)
    d3_jobs = []
    print(f"\n=== DEPTH-3 SPLIT OF D2_max(306) on |C3|={len(c3)} ===", flush=True)
    for v3 in c3:
        rv3 = [w for w in rvc if w != v3 and w not in adj[v3] and w not in c3set]
        lp3, _ = solve_lp_sub(rv3, [u4, vmax, vc, v3], all_lp)
        print(f"  v{v3:3d}: rem={len(rv3):3d}, 4+LP={4+lp3:.4f}", flush=True)
        d3_jobs.append((f"d3_v{v3}(rem={len(rv3)})", rv3, [u4, vmax, vc, v3], 23, prune_cliques_for_rem(cliques, rv3), base_g, 30.0, SCIP_NO_HEUR_CLEAN, True, False))
    rv3_none = [w for w in rvc if w not in c3set]
    lp3n, _ = solve_lp_sub(rv3_none, [u4, vmax, vc], all_lp)
    print(f"  none: rem={len(rv3_none):3d}, 3+LP={3+lp3n:.4f}", flush=True)
    d3_jobs.append((f"d3_none(rem={len(rv3_none)})", rv3_none, [u4, vmax, vc], 24, prune_cliques_for_rem(cliques, rv3_none), base_g, 30.0, SCIP_NO_HEUR_CLEAN, True, False))
    with ctx.Pool(processes=min(16, len(d3_jobs))) as pool:
        d3_res = pool.map(run_scip_p, d3_jobs)
    tot_d3 = sum(x[3] for x in d3_res)
    for lbl, st, nds, sc in d3_res:
        print(f"  [{lbl:24s}] status={st:11s} nodes={nds:5,} ({sc:5.2f}s)", flush=True)
    print(f"Total CPU for splitting D2(306) into {len(d3_res)} depth-3 leaves = {tot_d3:.2f}s (vs unsplit ~11s!)", flush=True)

    # 4. Optimize U5 pair-orbit ordering (put smallest rem_full FIRST so largest rem_full LAST loses U5 vertices!)
    U5 = sorted(u for k in range(5) for u in orbits[k])
    U5_set = set(U5)
    pair_orbs = {}
    for i, u in enumerate(U5):
        for v in U5[i+1:]:
            if v in adj[u]:
                continue
            canon = min(tuple(sorted((p[u], p[v]))) for p in perms)
            pair_orbs.setdefault(canon, []).append((u, v))
    p_list = sorted(pair_orbs.keys(), key=lambda uv: len([w for w in range(n) if w != uv[0] and w != uv[1] and w not in adj[uv[0]] and w not in adj[uv[1]]]))
    pair_to_idx = {}
    for idx, p in enumerate(p_list):
        for a, b in pair_orbs[p]:
            pair_to_idx[(a, b)] = idx; pair_to_idx[(b, a)] = idx
    opt_rems = []
    for idx, (u, v) in enumerate(p_list):
        cnt = 0
        for w in range(n):
            if w == u or w == v or w in adj[u] or w in adj[v]:
                continue
            if w in U5_set and (pair_to_idx[(u, w)] < idx or pair_to_idx[(v, w)] < idx):
                continue
            cnt += 1
        opt_rems.append(cnt)
    print(f"\n=== OPTIMIZED U5 PAIR-ORBIT ORDER (172 cases) ===", flush=True)
    print(f"  rem min/med/p90/max = {min(opt_rems)} / {sorted(opt_rems)[len(opt_rems)//2]} / {sorted(opt_rems)[int(0.9*len(opt_rems))]} / {max(opt_rems)}", flush=True)
    print(f"  <=370: {sum(1 for x in opt_rems if x <= 370)} | 371..390: {sum(1 for x in opt_rems if 371 <= x <= 390)} | 391..410: {sum(1 for x in opt_rems if 391 <= x <= 410)} | >410: {sum(1 for x in opt_rems if x > 410)}", flush=True)


if __name__ == "__main__":
    main()
