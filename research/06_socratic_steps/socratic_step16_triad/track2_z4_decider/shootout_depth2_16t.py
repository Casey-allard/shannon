#!/usr/bin/env python3
"""Step 16 Track 2 — Analyze k6/k5 proof trees + Depth-2 leaf solver shootout (HiGHS vs SCIP vs CP-SAT, slab3 vs base_g)."""
from __future__ import annotations

import json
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


def collect_leaves(nd, out):
    if nd.get("status") == "SPLIT":
        for ch in nd["children"]:
            collect_leaves(ch, out)
    else:
        out.append(nd)


def run_highs(args):
    lbl, rem, forced, target_rem, max_clqs, geom, add_row, use_obnd, cost_neg1, tlim = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", tlim)
    h.setOptionValue("mip_heuristic_effort", 0.0)
    h.setOptionValue("mip_feasibility_tolerance", 1e-7)
    h.setOptionValue("primal_feasibility_tolerance", 1e-8)
    h.addVars(nr, np.zeros(nr), np.ones(nr))
    h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
    if cost_neg1:
        h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))
    if add_row:
        h.addRow(float(target_rem), highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
    if use_obnd:
        h.setOptionValue("objective_bound", float(-(target_rem - 0.5)))
    for sub in max_clqs:
        h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
    for ents, b in geom:
        be = b - sum(c for u, c in ents if u in fset)
        if be < 0:
            return lbl, "Infeasible", 0, 0.0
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
    # If using obj_bound without target row, check if dual bound proves infeasible (db > -(target_rem - 0.5))
    if not add_row and st in ("Optimal", "Objective bound", "Infeasible"):
        if st == "Infeasible" or info.mip_dual_bound > -(target_rem - 0.5):
            st = "PROVED_INFEAS"
    return lbl, st, int(info.mip_node_count), round(time.time() - t0, 2)


def run_scip(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(int(tlim * 1000))
    s.SetNumThreads(1)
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
    s.Maximize(sum(x))
    st = s.Solve()
    st_map = {
        pywraplp.Solver.OPTIMAL: "OPTIMAL",
        pywraplp.Solver.FEASIBLE: "FEASIBLE",
        pywraplp.Solver.INFEASIBLE: "INFEASIBLE",
        pywraplp.Solver.NOT_SOLVED: "TIMEOUT",
    }
    return lbl, st_map.get(st, str(st)), int(s.nodes()), round(time.time() - t0, 2)


def run_cpsat1(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim = args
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
            return lbl, "INFEASIBLE", 0, 0.0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for ix, _ in sub:
                m.Add(x[ix] == 0)
        elif sum(c for _, c in sub) > be:
            m.Add(sum(c * x[ix] for ix, c in sub) <= int(be))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = tlim
    s.parameters.linearization_level = 2
    st = s.Solve(m)
    return lbl, s.StatusName(st), int(s.NumBranches()), round(time.time() - t0, 2)


def main():
    # 1. Analyze k6 & k5 proof trees from Step 14 cert!
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/z4_scip_master_cert.json") as f:
        cert = json.load(f)
    for okey in ("k6_u227", "k5_u74"):
        leaves = []
        collect_leaves(cert["orbit_trees"][okey]["tree"], leaves)
        rems = [l["n_rem"] for l in leaves]
        secs = [l.get("sec", 0.0) for l in leaves]
        tot_cpu = sum(secs)
        print(f"=== {okey}: {len(leaves)} leaves, total CPU={tot_cpu:.1f}s (wall={cert['orbit_trees'][okey]['wall_sec']}s) ===", flush=True)
        print(f"  rem min/med/max = {min(rems)} / {sorted(rems)[len(rems)//2]} / {max(rems)}", flush=True)
        print(f"  sec min/med/max = {min(secs):.1f} / {sorted(secs)[len(secs)//2]:.1f} / {max(secs):.1f}", flush=True)
        top5 = sorted(leaves, key=lambda l: -l.get("sec", 0.0))[:5]
        for l in top5:
            print(f"    top leaf {l['id']:28s} rem={l['n_rem']:3d} lp={l.get('lp_ub',0):.3f} nodes={l.get('nodes',0):5,} sec={l.get('sec',0):.1f}s", flush=True)

    # 2. Build 3 test leaves from k4_u81:
    #    Leaf A: depth-1 child rem ~ 347 (smaller v_i child of k4_u81!)
    #    Leaf B: depth-2 child rem ~ 305 (child of k4_u81.v41!)
    #    Leaf C: depth-2 child rem ~ 292 (another child of k4_u81.v41!)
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
    c1 = pick_best_split_clique(rem4, cliques, adj, x_lp4, max_sz=16)
    c1set = set(c1)
    ch1 = []
    for v in c1:
        rv = [w for w in rem4 if w != v and w not in adj[v] and w not in c1set]
        ch1.append((len(rv), v, rv))
    ch1.sort()
    print(f"\nk4_u81 depth-1 split clique |C1|={len(c1)}, child rems: {[x[0] for x in ch1]}", flush=True)

    # Pick smallest depth-1 child (Leaf A) and largest depth-1 child split into depth-2 (Leaf B, C)
    _, va, rva = ch1[0]
    _, vmax, rvmax = ch1[-1]
    _, x_lpm = solve_lp_sub(rvmax, [u4, vmax], all_lp)
    c2 = pick_best_split_clique(rvmax, cliques, adj, x_lpm, max_sz=10)
    c2set = set(c2)
    ch2 = []
    for v2 in c2:
        rv2 = [w for w in rvmax if w != v2 and w not in adj[v2] and w not in c2set]
        ch2.append((len(rv2), v2, rv2))
    ch2.sort()
    print(f"k4_u81.v{vmax} (rem={len(rvmax)}) depth-2 split |C2|={len(c2)}, child rems: {[x[0] for x in ch2]}", flush=True)
    _, vb, rvb = ch2[len(ch2)//2]
    _, vc, rvc = ch2[-1]

    test_cases = [
        (f"D1_v{va}(rem={len(rva)})", rva, [u4, va], 25, prune_cliques_for_rem(cliques, rva)),
        (f"D2_mid(rem={len(rvb)})", rvb, [u4, vmax, vb], 24, prune_cliques_for_rem(cliques, rvb)),
        (f"D2_max(rem={len(rvc)})", rvc, [u4, vmax, vc], 24, prune_cliques_for_rem(cliques, rvc)),
    ]

    jobs_h = []
    jobs_s = []
    jobs_c = []
    for cname, rem, fc, tg, mc in test_cases:
        jobs_h.append((f"{cname} | H_base_g",        rem, fc, tg, mc, base_g, True, False, True, 90.0))
        jobs_h.append((f"{cname} | H_slab3_only",    rem, fc, tg, mc, slab3_cuts, True, False, True, 90.0))
        jobs_h.append((f"{cname} | H_slab3+s2",      rem, fc, tg, mc, slab3_cuts + slab2_cuts, True, False, True, 90.0))
        jobs_h.append((f"{cname} | H_slab3_noRow",   rem, fc, tg, mc, slab3_cuts, False, True, True, 90.0))
        jobs_s.append((f"{cname} | SCIP_base_g",     rem, fc, tg, mc, base_g, 90.0))
        jobs_s.append((f"{cname} | SCIP_slab3_only", rem, fc, tg, mc, slab3_cuts, 90.0))
        if "D2_mid" in cname:
            jobs_c.append((f"{cname} | CPSAT_1T_base", rem, fc, tg, mc, base_g, 90.0))

    print(f"\nLaunching {len(jobs_h)+len(jobs_s)+len(jobs_c)} benchmarks across 16 parallel 1T workers...", flush=True)
    t0 = time.time()
    ctx = mp.get_context("spawn")
    with ctx.Pool(processes=16) as pool:
        f_h = [pool.apply_async(run_highs, (j,)) for j in jobs_h]
        f_s = [pool.apply_async(run_scip, (j,)) for j in jobs_s]
        f_c = [pool.apply_async(run_cpsat1, (j,)) for j in jobs_c]
        res = [f.get() for f in f_h + f_s + f_c]

    print(f"\n=== DEPTH-1 & DEPTH-2 EXACT PROOF-TIME SHOOTOUT (wall={time.time()-t0:.2f}s) ===", flush=True)
    for cname, *_ in test_cases:
        print(f"--- {cname} ---", flush=True)
        sub = [r for r in res if r[0].startswith(cname)]
        for lbl, st, nds, sc in sorted(sub, key=lambda x: x[3]):
            print(f"  [{lbl:38s}] status={st:15s} nodes={nds:7,} ({sc:5.2f}s)", flush=True)


if __name__ == "__main__":
    main()
