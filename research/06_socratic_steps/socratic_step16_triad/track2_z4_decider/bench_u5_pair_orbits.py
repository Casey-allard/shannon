#!/usr/bin/env python3
"""Step 16 Track 2 — Optimize U5 pair-orbit ordering + test exact cost of solving rem=371..388 unsplit vs split."""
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

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider")
from profile_scip_and_u5 import SCIP_NO_HEUR_CLEAN

SCIP_FAST = SCIP_NO_HEUR_CLEAN + "\nseparating/maxroundsroot = 2\nseparating/maxrounds = 1\n"


def run_scip_one(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim, pstr, extra_edges = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(int(tlim * 1000))
    s.SetNumThreads(1)
    if pstr:
        assert s.SetSolverSpecificParametersAsString(pstr)
    x = [s.BoolVar(f"x{i}") for i in range(nr)]
    s.Add(sum(x) >= target_rem)
    for sub in max_clqs:
        s.Add(sum(x[i] for i in sub) <= 1)
    for a, b in extra_edges:
        if a in rmap and b in rmap:
            s.Add(x[rmap[a]] + x[rmap[b]] <= 1)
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


def run_highs_one(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim, extra_edges = args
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
    h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))
    h.addRow(float(target_rem), highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
    for sub in max_clqs:
        h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
    for a, b in extra_edges:
        if a in rmap and b in rmap:
            h.addRow(-highspy.kHighsInf, 1.0, 2, np.array([rmap[a], rmap[b]], dtype=np.int32), np.ones(2))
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
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    U5 = sorted(u for k in range(5) for u in orbits[k])
    U5_set = set(U5)
    pair_orbs = {}
    for i, u in enumerate(U5):
        for v in U5[i+1:]:
            if v in adj[u]:
                continue
            canon = min(tuple(sorted((p[u], p[v]))) for p in perms)
            pair_orbs.setdefault(canon, []).append((u, v))
    raw_orbs = sorted(pair_orbs.keys())
    m = len(raw_orbs)

    # Precompute rem_out_U5 and rem_in_U5 for each pair-orbit
    rem_out = {}
    rem_in = {}
    for p in raw_orbs:
        u, v = p
        rf = [w for w in range(n) if w != u and w != v and w not in adj[u] and w not in adj[v]]
        rem_out[p] = [w for w in rf if w not in U5_set]
        rem_in[p] = [w for w in rf if w in U5_set]

    # Map every unordered pair in U5 to its canonical pair-orbit
    pair_to_canon = {}
    for p, lst in pair_orbs.items():
        for a, b in lst:
            pair_to_canon[(a, b)] = p
            pair_to_canon[(b, a)] = p

    # Compare 3 orderings of the 172 pair-orbits via exact cost score sum(1.058 ** (rem - 350)):
    def eval_order(name, order):
        rk = {p: i for i, p in enumerate(order)}
        rems = []
        v_edges_cnt = []
        for i, p in enumerate(order):
            u, v = p
            kept_in = [w for w in rem_in[p] if rk[pair_to_canon[(u, w)]] >= i and rk[pair_to_canon[(v, w)]] >= i]
            rems.append(len(rem_out[p]) + len(kept_in))
            ve = sum(1 for a_i, a in enumerate(kept_in) for b in kept_in[a_i+1:] if b not in adj[a] and rk[pair_to_canon[(a, b)]] < i)
            v_edges_cnt.append(ve)
        cost = sum(1.058 ** (r - 350) for r in rems)
        print(f"Order [{name:22s}]: min/med/p90/max = {min(rems)}/{sorted(rems)[m//2]}/{sorted(rems)[int(0.9*m)]}/{max(rems)} | score={cost:7.1f} | avg_vedge={np.mean(v_edges_cnt):.1f}", flush=True)
        return rems

    # 1. Ascending rem_full
    ord_asc_full = sorted(raw_orbs, key=lambda p: len(rem_out[p]) + len(rem_in[p]))
    eval_order("asc_rem_full", ord_asc_full)

    # 2. Ascending rem_out
    ord_asc_out = sorted(raw_orbs, key=lambda p: (len(rem_out[p]), len(rem_in[p])))
    eval_order("asc_rem_out", ord_asc_out)

    # 3. Greedy backwards (from last position m-1 down to 0: pick remaining orbit that minimizes current rem!)
    # Wait: forwards greedy! At position i (0..m-1), all earlier orbits 0..i-1 are fixed -> pick remaining p minimizing its EXACT rem(i)!
    placed = set()
    ord_greedy_fwd = []
    for i in range(m):
        best_p = None; best_r = 10**9
        for p in raw_orbs:
            if p in placed:
                continue
            u, v = p
            kept_in = sum(1 for w in rem_in[p] if pair_to_canon[(u, w)] not in placed and pair_to_canon[(v, w)] not in placed)
            r = len(rem_out[p]) + kept_in
            if r < best_r:
                best_r = r; best_p = p
        ord_greedy_fwd.append(best_p)
        placed.add(best_p)
    rems_gf = eval_order("greedy_fwd_min_rem", ord_greedy_fwd)

    # 4. Greedy forwards maximizing elimination of U5 for future, i.e., pick orbit with largest |pair_orbs[p]| and smallest rem!
    # Wait: even better, simulated annealing / 2-opt swap on ord_greedy_fwd minimizing sum(1.058**(rem - 350))!
    best_ord = list(ord_greedy_fwd)
    def score_ord(order):
        rk = {p: i for i, p in enumerate(order)}
        s = 0.0
        for i, p in enumerate(order):
            u, v = p
            r = len(rem_out[p]) + sum(1 for w in rem_in[p] if rk[pair_to_canon[(u, w)]] >= i and rk[pair_to_canon[(v, w)]] >= i)
            s += 1.058 ** (r - 350)
        return s
    rng = np.random.default_rng(16)
    cur_s = score_ord(best_ord)
    for _ in range(4000):
        a = int(rng.integers(0, m)); b = int(rng.integers(0, m))
        if a == b:
            continue
        best_ord[a], best_ord[b] = best_ord[b], best_ord[a]
        ns = score_ord(best_ord)
        if ns < cur_s:
            cur_s = ns
        else:
            best_ord[a], best_ord[b] = best_ord[b], best_ord[a]
    rems_opt = eval_order("2opt_min_exp_cost", best_ord)

    # Now pick 3 real cases from best_ord: smallest (min rem), median (med rem), and one around rem=365 (if exists) or rem=375!
    rk = {p: i for i, p in enumerate(best_ord)}
    cases_meta = []
    for i, p in enumerate(best_ord):
        u, v = p
        kept_in = [w for w in rem_in[p] if rk[pair_to_canon[(u, w)]] >= i and rk[pair_to_canon[(v, w)]] >= i]
        rem_full_i = sorted(rem_out[p] + kept_in)
        ve = [(a, b) for a_i, a in enumerate(kept_in) for b in kept_in[a_i+1:] if b not in adj[a] and rk[pair_to_canon[(a, b)]] < i]
        cases_meta.append((len(rem_full_i), i, p, rem_full_i, ve))
    cases_meta.sort()

    # Test 4 representative cases across rem = min, p25, med, p75 in SCIP_FAST vs HiGHS (tlim=120s)!
    pick_idxs = [0, m // 4, m // 2, (3 * m) // 4]
    scip_jobs = []
    highs_jobs = []
    for pi in pick_idxs:
        rlen, idx, (u, v), rem_i, ve = cases_meta[pi]
        mc = prune_cliques_for_rem(cliques, rem_i)
        scip_jobs.append((f"PO#{idx:3d}(rem={rlen},ve={len(ve):3d}) SCIP_FAST", rem_i, [u, v], 25, mc, base_g, 120.0, SCIP_FAST, ve))
        scip_jobs.append((f"PO#{idx:3d}(rem={rlen},ve=  0) SCIP_FAST", rem_i, [u, v], 25, mc, base_g, 120.0, SCIP_FAST, []))
        highs_jobs.append((f"PO#{idx:3d}(rem={rlen},ve={len(ve):3d}) HiGHS    ", rem_i, [u, v], 25, mc, base_g, 120.0, ve))

    # Also test 1-level clique split of the median case!
    rlen_m, idx_m, (um, vm), rem_m, ve_m = cases_meta[m // 2]
    _, x_lpm = solve_lp_sub(rem_m, [um, vm], all_lp)
    cm = pick_best_split_clique(rem_m, cliques, adj, x_lpm, max_sz=12)
    print(f"\nMedian case PO#{idx_m} ({um},{vm}) rem={rlen_m}, split |C|={len(cm)}, child rems={sorted(len([w for w in rem_m if w!=v and w not in adj[v] and w not in set(cm)]) for v in cm)}", flush=True)

    print(f"\nLaunching {len(scip_jobs)+len(highs_jobs)} benchmarks on 12 cores (tlim=120s)...", flush=True)
    t0 = time.time()
    ctx = mp.get_context("spawn")
    with ctx.Pool(processes=12) as pool:
        fs = [pool.apply_async(run_scip_one, (j,)) for j in scip_jobs]
        fh = [pool.apply_async(run_highs_one, (j,)) for j in highs_jobs]
        res = [f.get() for f in fs + fh]
    print(f"\n=== REAL PAIR-ORBIT BENCHMARK (wall={time.time()-t0:.2f}s) ===", flush=True)
    for lbl, st, nds, sc in res:
        print(f"  [{lbl:38s}] status={st:15s} nodes={nds:6,} ({sc:6.2f}s)", flush=True)


if __name__ == "__main__":
    main()
