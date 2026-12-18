#!/usr/bin/env python3
"""Step 14 Track 2A — 20-Second Check:
1. Does SCIP feas=0 (use_obj=False) + valid no-heuristics beat use_obj=True on v70 (35.57s) & v180 (33.86s)?
2. On k4_u81 (rem=442), if we select split cliques by EXACT LP-DROP (minimizing child_lp & none_lp),
   how far does lp_ub drop compared to blind max-drop splitting (which kept lp=28.750)?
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

import numpy as np
from ortools.linear_solver import pywraplp

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from bench_highs_turbo import prune_cliques_for_rem
from z4_scip_master_decider import solve_lp_sub, pick_best_split_clique

# Verified valid SCIP 9.x heuristic disable parameters (no heuristics/diving/freq!)
SCIP_FAST_INFEAS = "\n".join([
    "heuristics/feaspump/freq = -1",
    "heuristics/rens/freq = -1",
    "heuristics/rins/freq = -1",
    "heuristics/alns/freq = -1",
    "heuristics/gins/freq = -1",
    "heuristics/crossover/freq = -1",
    "heuristics/dins/freq = -1",
    "heuristics/locks/freq = -1",
    "heuristics/rounding/freq = -1",
    "heuristics/simplerounding/freq = -1",
    "heuristics/randrounding/freq = -1",
    "heuristics/zirounding/freq = -1",
    "heuristics/shifting/freq = -1",
    "heuristics/intshifting/freq = -1",
    "heuristics/oneopt/freq = -1",
    "heuristics/undercover/freq = -1",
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


def run_one(args):
    lbl, rem, forced, tg, mc, geom, tlim, pstr, use_obj = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(int(tlim * 1000))
    s.SetNumThreads(1)
    if pstr:
        ok = s.SetSolverSpecificParametersAsString(pstr)
        assert ok, f"SCIP param string rejected for {lbl}!"
    x = [s.BoolVar(f"x{i}") for i in range(nr)]
    s.Add(sum(x) >= tg)
    for sub in mc:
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
    st_map = {pywraplp.Solver.OPTIMAL: "OPT", pywraplp.Solver.FEASIBLE: "FEAS",
              pywraplp.Solver.INFEASIBLE: "INFEASIBLE", pywraplp.Solver.NOT_SOLVED: "TIMEOUT"}
    return lbl, st_map.get(st, str(st)), int(s.nodes()), round(time.time() - t0, 2)


def main():
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    forb4 = set()
    for j in range(4):
        forb4 |= set(orbits[j])
    u4 = orbits[4][0]
    rem4 = [v for v in range(n) if v != u4 and v not in adj[u4] and v not in forb4]
    _, x_lp4 = solve_lp_sub(rem4, [u4], all_lp)

    # 1. Check LP-crushing clique candidates on k4_u81!
    r4set = set(rem4); r4map = {u: i for i, u in enumerate(rem4)}
    cands = []
    seen_c = set()
    for clq in cliques:
        sub = tuple(sorted(u for u in clq if u in r4set))
        if len(sub) < 6 or len(sub) > 16 or sub in seen_c:
            continue
        seen_c.add(sub)
        w = sum(float(x_lp4[r4map[u]]) for u in sub)
        cands.append((w, len(sub), sub))
    cands.sort(reverse=True)
    print(f"Top 8 LP-weight cliques in k4_u81 (rem={len(rem4)}):", flush=True)
    for w, sz, sub in cands[:8]:
        cset = set(sub)
        lp_none, _ = solve_lp_sub([v for v in rem4 if v not in cset], [u4], all_lp)
        ch_lps = []
        ch_rems = []
        for v in sub:
            rv = [u for u in rem4 if u != v and u not in adj[v] and u not in cset]
            lv, _ = solve_lp_sub(rv, [u4, v], all_lp)
            ch_lps.append(2.0 + lv); ch_rems.append(len(rv))
        print(f"  sz={sz:2d} x_sum={w:.3f} | none_lp={1+lp_none:.4f} (rem={len(rem4)-sz}) | "
              f"ch_lp: min={min(ch_lps):.3f} avg={np.mean(ch_lps):.3f} max={max(ch_lps):.3f} | avg_rem={np.mean(ch_rems):.1f}", flush=True)

    # 2. Test SCIP_FAST_INFEAS + feas=0 vs obj on v70 (rem=298, lp=28.75) & v180 (rem=307, lp=28.75)!
    c1 = pick_best_split_clique(rem4, cliques, adj, x_lp4, max_sz=16)
    c1set = set(c1); v0 = c1[0]
    rv0 = [w for w in rem4 if w != v0 and w not in adj[v0] and w not in c1set]
    _, x0 = solve_lp_sub(rv0, [u4, v0], all_lp)
    c2 = pick_best_split_clique(rv0, cliques, adj, x0, max_sz=8)
    c2set = set(c2)
    rv70 = [w for w in rv0 if w != 70 and w not in adj[70] and w not in c2set]
    rv180 = [w for w in rv0 if w != 180 and w not in adj[180] and w not in c2set]
    mc70 = prune_cliques_for_rem(cliques, rv70)
    mc180 = prune_cliques_for_rem(cliques, rv180)

    ctx = mp.get_context("spawn")
    jobs = [
        ("v70  def    obj ", rv70,  [u4, v0, 70],  24, mc70,  base_g, 45.0, "", True),
        ("v70  NOHEUR obj ", rv70,  [u4, v0, 70],  24, mc70,  base_g, 45.0, SCIP_FAST_INFEAS, True),
        ("v70  NOHEUR feas", rv70,  [u4, v0, 70],  24, mc70,  base_g, 45.0, SCIP_FAST_INFEAS, False),
        ("v180 def    obj ", rv180, [u4, v0, 180], 24, mc180, base_g, 45.0, "", True),
        ("v180 NOHEUR obj ", rv180, [u4, v0, 180], 24, mc180, base_g, 45.0, SCIP_FAST_INFEAS, True),
        ("v180 NOHEUR feas", rv180, [u4, v0, 180], 24, mc180, base_g, 45.0, SCIP_FAST_INFEAS, False),
    ]
    t0 = time.time()
    with ctx.Pool(processes=6) as pool:
        res = pool.map(run_one, jobs)
    print(f"\n=== SCIP VALID NO-HEUR & FEAS=0 SHOOTOUT (wall={time.time()-t0:.2f}s) ===", flush=True)
    for lbl, st, nds, sc in res:
        print(f"  [{lbl:18s}] status={st:11s} nodes={nds:6,} ({sc:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
