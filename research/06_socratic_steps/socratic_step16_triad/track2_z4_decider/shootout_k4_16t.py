#!/usr/bin/env python3
"""Step 16 Track 2 — 16-Core Comprehensive Solver & Formulation Shootout on k4_u81.v41 (rem=371) & k4_u81 (rem=442)."""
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
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from bench_highs_turbo import prune_cliques_for_rem
from z4_scip_master_decider import solve_lp_sub, pick_best_split_clique


def run_highs_cfg(args):
    lbl, rem, forced, target_rem, max_clqs, geom, cfg = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", cfg.get("threads", 1))
    h.setOptionValue("time_limit", cfg.get("tlim", 90.0))
    h.setOptionValue("mip_feasibility_tolerance", 1e-7)
    h.setOptionValue("primal_feasibility_tolerance", 1e-8)
    for k, v in cfg.get("opts", {}).items():
        h.setOptionValue(k, v)

    h.addVars(nr, np.zeros(nr), np.ones(nr))
    h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
    if cfg.get("cost_neg1", True):
        h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))
    if cfg.get("add_target_row", True):
        h.addRow(float(target_rem), highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
    if cfg.get("use_obj_bound", False):
        # Minimizing -sum(x): we want -sum(x) <= -target_rem, so cutoff at -(target_rem - 0.5)
        h.setOptionValue("objective_bound", float(-(target_rem - 0.5)))

    for sub in max_clqs:
        h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
    for ents, b in geom:
        be = b - sum(c for u, c in ents if u in fset)
        if be < 0:
            return lbl, "Infeasible", 0, 0.0, 0.0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for ix, _ in sub:
                h.changeColBounds(ix, 0.0, 0.0)
        elif sum(c for _, c in sub) > be:
            h.addRow(-highspy.kHighsInf, float(be), len(sub),
                     np.array([p[0] for p in sub], dtype=np.int32),
                     np.array([float(p[1]) for p in sub], dtype=np.float64))
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    info = h.getInfo()
    return lbl, st, int(info.mip_node_count), round(time.time() - t0, 2), float(info.mip_dual_bound)


def run_scip_cfg(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim, pstr = args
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
        be = b - sum(c for u, c in ents if u in fset)
        if be < 0:
            return lbl, "INFEASIBLE", 0, 0.0, 0.0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for ix, _ in sub:
                x[ix].SetBounds(0, 0)
        elif sum(c for _, c in sub) > be:
            s.Add(sum(c * x[ix] for ix, c in sub) <= be)
    s.Maximize(sum(x))
    st = s.Solve()
    st_map = {
        pywraplp.Solver.OPTIMAL: "OPTIMAL",
        pywraplp.Solver.FEASIBLE: "FEASIBLE",
        pywraplp.Solver.INFEASIBLE: "INFEASIBLE",
        pywraplp.Solver.NOT_SOLVED: "TIMEOUT",
    }
    return lbl, st_map.get(st, str(st)), int(s.nodes()), round(time.time() - t0, 2), 0.0


def run_cpsat_cfg(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim, workers = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(nr)]
    m.Add(sum(x) >= target_rem)
    for sub in max_clqs:
        m.AddAtMostOne(x[i] for i in sub)
    for ents, b in geom:
        be = b - sum(c for u, c in ents if u in fset)
        if be < 0:
            return lbl, "INFEASIBLE", 0, 0.0, 0.0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for ix, _ in sub:
                m.Add(x[ix] == 0)
        elif sum(c for _, c in sub) > be:
            m.Add(sum(c * x[ix] for ix, c in sub) <= int(be))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = tlim
    s.parameters.linearization_level = 2
    st = s.Solve(m)
    return lbl, s.StatusName(st), int(s.NumBranches()), round(time.time() - t0, 2), 0.0


def main():
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    # Build k4_u81 (rem=442) and its hardest first child k4_u81.v41 (rem=371)!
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

    # First check LP value with different subsets of cuts!
    for name, cuts in [
        ("only_clq", clq_cuts),
        ("clq+slab3", clq_cuts + slab3_cuts),
        ("clq+slab3+slab2", clq_cuts + slab3_cuts + slab2_cuts),
        ("clq+base_g", clq_cuts + base_g),
    ]:
        lv, _ = solve_lp_sub(rv0, [u4, v0], cuts)
        lv4, _ = solve_lp_sub(rem4, [u4], cuts)
        print(f"LP [{name:16s}]: k4_u81={1+lv4:.5f} | k4_u81.v{v0}={2+lv:.5f}", flush=True)

    # Now launch 14 x 1T configs in parallel on k4_u81.v{v0} (rem=371, tlim=90s)!
    highs_jobs = [
        ("H1: base_g, heur=0, cost=-1, row",       rv0, [u4, v0], 25, mc0, base_g, {"tlim": 90.0, "opts": {"mip_heuristic_effort": 0.0}}),
        ("H2: slab3_only, heur=0, cost=-1, row",   rv0, [u4, v0], 25, mc0, slab3_cuts, {"tlim": 90.0, "opts": {"mip_heuristic_effort": 0.0}}),
        ("H3: slab3+s2, heur=0, cost=-1, row",     rv0, [u4, v0], 25, mc0, slab3_cuts + slab2_cuts, {"tlim": 90.0, "opts": {"mip_heuristic_effort": 0.0}}),
        ("H4: ONLY_clq, heur=0, cost=-1, row",     rv0, [u4, v0], 25, mc0, [], {"tlim": 90.0, "opts": {"mip_heuristic_effort": 0.0}}),
        ("H5: base_g, NO_target_row + obj_bound",  rv0, [u4, v0], 25, mc0, base_g, {"tlim": 90.0, "add_target_row": False, "use_obj_bound": True, "opts": {"mip_heuristic_effort": 0.0}}),
        ("H6: slab3, NO_target_row + obj_bound",   rv0, [u4, v0], 25, mc0, slab3_cuts, {"tlim": 90.0, "add_target_row": False, "use_obj_bound": True, "opts": {"mip_heuristic_effort": 0.0}}),
        ("H7: base_g, heur=0, cost=-1, row+obnd",  rv0, [u4, v0], 25, mc0, base_g, {"tlim": 90.0, "add_target_row": True, "use_obj_bound": True, "opts": {"mip_heuristic_effort": 0.0}}),
        ("H8: base_g, heur=0, cost=0, row",        rv0, [u4, v0], 25, mc0, base_g, {"tlim": 90.0, "cost_neg1": False, "opts": {"mip_heuristic_effort": 0.0}}),
        ("H9: base_g, heur=0, sym=off, row",       rv0, [u4, v0], 25, mc0, base_g, {"tlim": 90.0, "opts": {"mip_heuristic_effort": 0.0, "mip_detect_symmetry": False}}),
        ("H10: base_g, heur=0, presolve=off",      rv0, [u4, v0], 25, mc0, base_g, {"tlim": 90.0, "opts": {"mip_heuristic_effort": 0.0, "presolve": "off"}}),
        ("H11: slab3+t1, heur=0, cost=-1, row",    rv0, [u4, v0], 25, mc0, slab3_cuts + tube1_cuts, {"tlim": 90.0, "opts": {"mip_heuristic_effort": 0.0}}),
        ("H12: base_g, heur=0, pscost=4",          rv0, [u4, v0], 25, mc0, base_g, {"tlim": 90.0, "opts": {"mip_heuristic_effort": 0.0, "mip_pscost_minreliable": 4}}),
    ]
    scip_jobs = [
        ("S1: SCIP default base_g",                rv0, [u4, v0], 25, mc0, base_g, 90.0, ""),
        ("S2: SCIP default slab3_only",            rv0, [u4, v0], 25, mc0, slab3_cuts, 90.0, ""),
    ]

    print(f"\nRunning 14 parallel 1T HiGHS/SCIP configs on k4_u81.v{v0} (rem={len(rv0)}, target=25, tlim=90s)...", flush=True)
    t0 = time.time()
    ctx = mp.get_context("spawn")
    with ctx.Pool(processes=14) as pool:
        f_h = [pool.apply_async(run_highs_cfg, (j,)) for j in highs_jobs]
        f_s = [pool.apply_async(run_scip_cfg, (j,)) for j in scip_jobs]
        results = [f.get() for f in f_h] + [f.get() for f in f_s]

    print(f"\n=== 14-WAY FORMULATION SHOOTOUT ON k4_u81.v{v0} (rem={len(rv0)}, wall={time.time()-t0:.2f}s) ===", flush=True)
    for lbl, st, nds, sc, db in sorted(results, key=lambda r: (0 if r[1].upper() == "INFEASIBLE" else 1, r[3])):
        print(f"  [{lbl:38s}] status={st:11s} nodes={nds:7,} db={db:7.2f} ({sc:5.2f}s)", flush=True)

    # Also test 16-worker CP-SAT on k4_u81.v{v0} (30s cap)
    res_cp = run_cpsat_cfg(("CP16: base_g, 16w", rv0, [u4, v0], 25, mc0, base_g, 30.0, 16))
    print(f"  [{res_cp[0]:38s}] status={res_cp[1]:11s} br={res_cp[2]:7,} ({res_cp[3]:5.2f}s)", flush=True)


if __name__ == "__main__":
    main()
