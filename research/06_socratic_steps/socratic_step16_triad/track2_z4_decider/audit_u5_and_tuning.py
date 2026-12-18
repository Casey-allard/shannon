#!/usr/bin/env python3
"""Step 16 Track 2 — Exact U5 Symmetry-Broken Decomposition Audit + Cut Tightening + SCIP/HiGHS Tuning."""
from __future__ import annotations

import json
import math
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
from z4_k4_turbo_probe import SCIP_NO_HEUR


def run_scip_t(args):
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


def run_highs_t(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim, opts = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", tlim)
    h.setOptionValue("mip_feasibility_tolerance", 1e-7)
    h.setOptionValue("primal_feasibility_tolerance", 1e-8)
    for k, v in opts.items():
        h.setOptionValue(k, v)
    h.addVars(nr, np.zeros(nr), np.ones(nr))
    h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
    h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))
    h.addRow(float(target_rem), highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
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
    return lbl, st, int(info.mip_node_count), round(time.time() - t0, 2)


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    orb_pts = build_orb_pts_exact()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    # 1. Check if any tube1 cuts can be tightened!
    n_t1_tight = 0
    for i, (ents, b) in enumerate(tube1_cuts):
        # Quick check: max IS weighted in ents (tiny: ~15 vertices!)
        vs = [u for u, _ in ents]
        ws = [c for _, c in ents]
        # Exact small DFS for max weighted IS on vs
        m = len(vs)
        vmap = {u: k for k, u in enumerate(vs)}
        adj_m = [0] * m
        for k, u in enumerate(vs):
            for w in adj[u]:
                if w in vmap:
                    adj_m[k] |= (1 << vmap[w])
        best = [0]
        def dfs_w(idx, cur_w, ban):
            if cur_w > best[0]:
                best[0] = cur_w
            if idx == m:
                return
            rem_w = sum(ws[j] for j in range(idx, m) if not (ban & (1 << j)))
            if cur_w + rem_w <= best[0]:
                return
            if not (ban & (1 << idx)):
                dfs_w(idx + 1, cur_w + ws[idx], ban | adj_m[idx])
            dfs_w(idx + 1, cur_w, ban)
        dfs_w(0, 0, 0)
        if best[0] < b:
            n_t1_tight += 1
    print(f"Tube1 exact tightening audit: {n_t1_tight} / {len(tube1_cuts)} can be tightened!", flush=True)

    # 2. Check U5 exact pair-orbits & triple-orbits under N/H!
    U5 = sorted(u for k in range(5) for u in orbits[k])
    U5_set = set(U5)
    # Canonical pair-orbits
    pair_orbs = {}
    for i, u in enumerate(U5):
        for v in U5[i+1:]:
            if v in adj[u]:
                continue
            canon = min(tuple(sorted((p[u], p[v]))) for p in perms)
            pair_orbs.setdefault(canon, []).append((u, v))
    p_list = sorted(pair_orbs.keys())
    print(f"\nU5 exact non-edge pair-orbits under N/H: {len(p_list)} (total pairs = {sum(len(v) for v in pair_orbs.values())})", flush=True)

    # Check rem_out_U5 AND rem_full for all pair-orbits!
    rem_out_lens = []
    rem_full_lens = []
    lp_pruned_out = 0
    # Also test greedy clique cover of G[U5]
    Q = set(U5)
    u5_clqs = []
    while Q:
        best_c = []
        for c in cliques:
            sub = [u for u in c if u in Q]
            if len(sub) > len(best_c):
                best_c = sub
        if not best_c:
            u = next(iter(Q))
            best_c = [u]
        u5_clqs.append(sorted(best_c))
        Q -= set(best_c)
    print(f"Greedy clique cover of G[U5] (80v): {len(u5_clqs)} cliques, sizes={[len(c) for c in u5_clqs]}", flush=True)

    # Check sequential pair-orbit elimination: for pair i=(u,v), forbid all earlier pair-orbits < i?
    # Even simpler: check pair_orb rem_out_U5 (|S cap U5|==2) AND rem_in_U5 (for >=3)!
    rem_in_counts = []
    for (u, v) in p_list:
        rem_f = [w for w in range(n) if w != u and w != v and w not in adj[u] and w not in adj[v]]
        rem_o = [w for w in rem_f if w not in U5_set]
        rem_i = [w for w in rem_f if w in U5_set]
        rem_full_lens.append(len(rem_f))
        rem_out_lens.append(len(rem_o))
        rem_in_counts.append(len(rem_i))
    print(f"Pair-orbits (154): rem_full min/med/max = {min(rem_full_lens)}/{sorted(rem_full_lens)[len(p_list)//2]}/{max(rem_full_lens)}", flush=True)
    print(f"Pair-orbits (154): rem_out_U5 min/med/max = {min(rem_out_lens)}/{sorted(rem_out_lens)[len(p_list)//2]}/{max(rem_out_lens)}", flush=True)
    print(f"Pair-orbits (154): rem_in_U5 min/med/max = {min(rem_in_counts)}/{sorted(rem_in_counts)[len(p_list)//2]}/{max(rem_in_counts)}", flush=True)

    # Count distinct triple-orbits in U5 under N/H!
    triple_orbs = set()
    for (u, v) in p_list:
        for w in U5:
            if w != u and w != v and w not in adj[u] and w not in adj[v]:
                canon = min(tuple(sorted((p[u], p[v], p[w]))) for p in perms)
                triple_orbs.add(canon)
    print(f"U5 exact independent triple-orbits under N/H: {len(triple_orbs)}", flush=True)

    # Check what happens with SEQUENTIAL orbit-elimination of pairs inside U5:
    # Wait: if we order the 154 pair-orbits, for pair_orb[i] = (u,v), we can forbid EVERY w in U5 such that
    # canon(u, w) < i OR canon(v, w) < i! How big is rem_full(i) then?!
    p_rank = {p: idx for idx, p in enumerate(p_list)}
    # Better ordering: order pair-orbits by descending degree / coverage, or just check default vs greedy order!
    # Map every non-edge pair in U5 to its pair-orbit index
    pair_to_idx = {}
    for idx, p in enumerate(p_list):
        for a, b in pair_orbs[p]:
            pair_to_idx[(a, b)] = idx
            pair_to_idx[(b, a)] = idx
    seq_rems = []
    seq_in_u5 = []
    for idx, (u, v) in enumerate(p_list):
        rem_f = []
        in_u = 0
        for w in range(n):
            if w == u or w == v or w in adj[u] or w in adj[v]:
                continue
            if w in U5_set:
                if pair_to_idx[(u, w)] < idx or pair_to_idx[(v, w)] < idx:
                    continue
                in_u += 1
            rem_f.append(w)
        seq_rems.append(len(rem_f))
        seq_in_u5.append(in_u)
    print(f"Sequential pair-orbit elimination (154 cases): rem min/med/p90/max = {min(seq_rems)}/{sorted(seq_rems)[77]}/{sorted(seq_rems)[138]}/{max(seq_rems)}", flush=True)
    print(f"  count with rem <= 350: {sum(1 for x in seq_rems if x <= 350)}, 351..380: {sum(1 for x in seq_rems if 351 <= x <= 380)}, >380: {sum(1 for x in seq_rems if x > 380)}", flush=True)

    # 3. Solver parameter shootout on D2_max(rem=306) AND a rem=345 leaf (from pair_orb[0] rem_out_U5)!
    u0p, v0p = p_list[0]
    rem_pair_out = [w for w in range(n) if w != u0p and w != v0p and w not in adj[u0p] and w not in adj[v0p] and w not in U5_set]
    mc_po = prune_cliques_for_rem(cliques, rem_pair_out)

    # Also build D2_max(rem=306) from k4_u81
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

    # Build slice1 cuts
    slice1_cuts = []
    for t_s, g, ub in [(0, 2, 15), (1, 1, 30), (2, 1, 30), (3, 1, 16)]:
        for ax in range(4):
            for tv in sorted({t_s, (-t_s) % 7}):
                ea = [(u, sum(1 for p in orb_pts[u] if p[ax] == tv)) for u in range(n)]
                ea = [(u, c // g) for u, c in ea if c > 0]
                slice1_cuts.append((ea, ub))
    full_g = base_g + slice1_cuts

    print(f"\nPair-orbit[0] ({u0p},{v0p}) rem_out_U5 = {len(rem_pair_out)} | D2_max rem = {len(rvc)}", flush=True)
    jobs_s = [
        ("D2(306) | SCIP def base_g",         rvc, [u4, vmax, vc], 24, mcc, base_g, 60.0, ""),
        ("D2(306) | SCIP NO_HEUR base_g",     rvc, [u4, vmax, vc], 24, mcc, base_g, 60.0, SCIP_NO_HEUR),
        ("D2(306) | SCIP NO_HEUR full_g",     rvc, [u4, vmax, vc], 24, mcc, full_g, 60.0, SCIP_NO_HEUR),
        ("D2(306) | SCIP NO_HEUR aggr_clq",   rvc, [u4, vmax, vc], 24, mcc, base_g, 60.0, SCIP_NO_HEUR + "\nseparating/clique/freq = 1\nseparating/oddcycle/freq = 1\n"),
        ("D2(306) | SCIP NO_HEUR strong_br",  rvc, [u4, vmax, vc], 24, mcc, base_g, 60.0, SCIP_NO_HEUR + "\nbranching/fullstrong/priority = 100000\n"),
        ("D2(306) | SCIP NO_HEUR relpscost",  rvc, [u4, vmax, vc], 24, mcc, base_g, 60.0, SCIP_NO_HEUR + "\nbranching/relpscost/sbiterquot = 2.0\n"),
        (f"PO({len(rem_pair_out)}) | SCIP def base_g",      rem_pair_out, [u0p, v0p], 25, mc_po, base_g, 60.0, ""),
        (f"PO({len(rem_pair_out)}) | SCIP NO_HEUR base_g",  rem_pair_out, [u0p, v0p], 25, mc_po, base_g, 60.0, SCIP_NO_HEUR),
        (f"PO({len(rem_pair_out)}) | SCIP NO_HEUR full_g",  rem_pair_out, [u0p, v0p], 25, mc_po, full_g, 60.0, SCIP_NO_HEUR),
    ]
    jobs_h = [
        ("D2(306) | HiGHS heur=0 base_g",     rvc, [u4, vmax, vc], 24, mcc, base_g, 60.0, {"mip_heuristic_effort": 0.0}),
        ("D2(306) | HiGHS heur=0 full_g",     rvc, [u4, vmax, vc], 24, mcc, full_g, 60.0, {"mip_heuristic_effort": 0.0}),
        ("D2(306) | HiGHS heur=def base_g",   rvc, [u4, vmax, vc], 24, mcc, base_g, 60.0, {}),
        (f"PO({len(rem_pair_out)}) | HiGHS heur=0 base_g",  rem_pair_out, [u0p, v0p], 25, mc_po, base_g, 60.0, {"mip_heuristic_effort": 0.0}),
        (f"PO({len(rem_pair_out)}) | HiGHS heur=0 full_g",  rem_pair_out, [u0p, v0p], 25, mc_po, full_g, 60.0, {"mip_heuristic_effort": 0.0}),
    ]
    ctx = mp.get_context("spawn")
    with ctx.Pool(processes=14) as pool:
        f_s = [pool.apply_async(run_scip_t, (j,)) for j in jobs_s]
        f_h = [pool.apply_async(run_highs_t, (j,)) for j in jobs_h]
        res = [f.get() for f in f_s + f_h]
    print("\n=== TUNING SHOOTOUT ===", flush=True)
    for lbl, st, nds, sc in sorted(res, key=lambda x: (x[0][:6], x[3])):
        print(f"  [{lbl:38s}] status={st:15s} nodes={nds:6,} ({sc:5.2f}s)", flush=True)
    print(f"Total elapsed: {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
