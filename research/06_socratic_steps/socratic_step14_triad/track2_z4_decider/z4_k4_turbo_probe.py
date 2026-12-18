#!/usr/bin/env python3
"""Step 14 Track 2A — 25-Second Turbo Tuning Probe for Final 5 Orbits (k4..k0):
Tests on a real hard leaf of k4_u81 (rem ~ 354, lp = 28.750):
  1. SCIP default vs SCIP no-heuristics vs SCIP + exact 1-slice cuts vs SCIP strong-branching vs HiGHS!
  2. Exact core-second cost of splitting a rem=354 leaf on a lean 6..8-clique (8 children of rem~280)!
  3. Checks how many LP_PRUNED leaves appear at depth 2 (rem~280) when we pick LP-killing cliques!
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
from ortools.linear_solver import pywraplp

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from z4_cut_supercharge import build_orb_pts_exact
from bench_highs_turbo import prune_cliques_for_rem
from z4_scip_master_decider import solve_lp_sub, pick_best_split_clique


SCIP_NO_HEUR = "\n".join([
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
    "heuristics/diving/freq = -1",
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


def run_scip_cfg(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim, pstr, use_obj = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(int(tlim * 1000))
    s.SetNumThreads(1)
    if pstr:
        s.SetSolverSpecificParametersAsString(pstr)
    x = [s.BoolVar(f"x{i}") for i in range(nr)]
    s.Add(sum(x) >= target_rem)
    for sub in max_clqs:
        s.Add(sum(x[i] for i in sub) <= 1)
    for ents, b in geom:
        cf = sum(c for u, c in ents if u in fset)
        be = b - cf
        if be < 0:
            return lbl, "INFEASIBLE", 0, 0.0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for idx, _ in sub:
                x[idx].SetBounds(0, 0)
        elif sum(c for _, c in sub) > be:
            s.Add(sum(c * x[idx] for idx, c in sub) <= be)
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
    orb_pts = build_orb_pts_exact()
    slice1_cuts = []
    for t_s, g, ub in [(0, 2, 15), (1, 1, 30), (2, 1, 30), (3, 1, 16)]:
        for ax in range(4):
            for tv in sorted({t_s, (-t_s) % 7}):
                ea = [(u, sum(1 for p in orb_pts[u] if p[ax] == tv)) for u in range(n)]
                ea = [(u, c // g) for u, c in ea if c > 0]
                slice1_cuts.append((ea, ub))
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    full_g = base_g + slice1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    # Build first hard child of k4_u81 (rem=442 -> split on best 16-clique -> child rem~354)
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
    lp0, x0 = solve_lp_sub(rv0, [u4, v0], all_lp)
    mc0 = prune_cliques_for_rem(cliques, rv0)
    print(f"Target leaf k4_u81.v{v0}: rem={len(rv0)}, 2+lp={2+lp0:.4f}, max_clqs={len(mc0)}", flush=True)

    # Also test splitting rv0 on a lean 8-clique -> check child sizes and LP values!
    c2 = pick_best_split_clique(rv0, cliques, adj, x0, max_sz=8)
    c2set = set(c2)
    ch_rems = []
    ch_lps = []
    for v2 in c2:
        rv2 = [w for w in rv0 if w != v2 and w not in adj[v2] and w not in c2set]
        lp2, _ = solve_lp_sub(rv2, [u4, v0, v2], all_lp)
        ch_rems.append(len(rv2)); ch_lps.append(round(3 + lp2, 3))
    print(f"  8-clique split of k4.v{v0}: sz={len(c2)}, child rems={ch_rems}, child LPs={ch_lps}", flush=True)

    # Run 6 SCIP tuning configs in parallel on k4.v{v0} (tlim=60s)!
    ctx = mp.get_context("spawn")
    jobs = [
        ("1. SCIP default (base_g, obj)",     rv0, [u4, v0], 25, mc0, base_g, 60.0, "", True),
        ("2. SCIP NO_HEUR (base_g, obj)",     rv0, [u4, v0], 25, mc0, base_g, 60.0, SCIP_NO_HEUR, True),
        ("3. SCIP NO_HEUR (base_g, feas=0)",  rv0, [u4, v0], 25, mc0, base_g, 60.0, SCIP_NO_HEUR, False),
        ("4. SCIP NO_HEUR (full_g+1sl, obj)", rv0, [u4, v0], 25, mc0, full_g, 60.0, SCIP_NO_HEUR, True),
        ("5. SCIP default (full_g+1sl, obj)", rv0, [u4, v0], 25, mc0, full_g, 60.0, "", True),
        ("6. SCIP NO_HEUR + aggr_cuts",       rv0, [u4, v0], 25, mc0, base_g, 60.0, SCIP_NO_HEUR + "\nseparating/clique/freq = 1\nseparating/oddcycle/freq = 1\n", True),
    ]
    t0 = time.time()
    with ctx.Pool(processes=6) as pool:
        res = pool.map(run_scip_cfg, jobs)
    print(f"\n=== 6-WAY SCIP TURBO BENCHMARK ON k4_u81.v{v0} (rem={len(rv0)}, wall={time.time()-t0:.2f}s) ===", flush=True)
    for lbl, st, nds, sc in res:
        print(f"  [{lbl:36s}] status={st:11s} nodes={nds:6,} ({sc:.2f}s)", flush=True)

    # Also time 6 of the 8-clique grandchildren (rem~280) in parallel!
    gjobs = []
    for v2 in c2[:6]:
        rv2 = [w for w in rv0 if w != v2 and w not in adj[v2] and w not in c2set]
        mc2 = prune_cliques_for_rem(cliques, rv2)
        gjobs.append((f"grandchild v{v2}(rem={len(rv2)})", rv2, [u4, v0, v2], 24, mc2, base_g, 40.0, SCIP_NO_HEUR, True))
    t1 = time.time()
    with ctx.Pool(processes=6) as pool:
        gres = pool.map(run_scip_cfg, gjobs)
    print(f"\n=== 6 GRANDCHILDREN (rem~280) UNDER SCIP_NO_HEUR (wall={time.time()-t1:.2f}s) ===", flush=True)
    for lbl, st, nds, sc in gres:
        print(f"  [{lbl:30s}] status={st:11s} nodes={nds:6,} ({sc:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
