#!/usr/bin/env python3
"""Step 14 Track 2A — 30-Second SCIP vs HiGHS (1T) Benchmark on k7_u30.v76 (rem=340) & k6_u227 leaf (rem~355):
Tests whether OR-Tools SCIP beats HiGHS 1.16.0 (22.34s on 1T), and measures exact HiGHS 1T time at rem=340..370!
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
from bench_highs_turbo import prune_cliques_for_rem, run_worker_highs


def run_worker_scip(args):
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

    def get_rem(k):
        forb = set()
        for j in range(k):
            forb |= set(orbits[j])
        u0 = orbits[k][0]
        return u0, [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]

    u7, rem7 = get_rem(7)
    c1_k7 = {32, 33, 39, 40, 76, 77, 83, 84, 190, 191, 197, 198, 229, 235, 236}
    rv76 = [v for v in rem7 if v != 76 and v not in adj[76] and v not in c1_k7]
    mc76 = prune_cliques_for_rem(cliques, rv76)

    # Also build 4 leaves of k6_u227 (rem=410) split on its largest clique in rem6!
    u6, rem6 = get_rem(6)
    r6set = set(rem6)
    best_c6 = max(([u for u in clq if u in r6set] for clq in cliques), key=len)
    c6set = set(best_c6)
    k6_leaves = []
    for v in best_c6[:4]:
        rv = [u for u in rem6 if u != v and u not in adj[v] and u not in c6set]
        k6_leaves.append((f"k6.v{v}(rem={len(rv)})", rv, [u6, v], 25, prune_cliques_for_rem(cliques, rv)))
    print(f"k6_u227 rem={len(rem6)}, max clique in rem6 = {len(best_c6)}; sample child rems: {[len(x[1]) for x in k6_leaves]}", flush=True)

    # Run 1 SCIP + 5 HiGHS in parallel via spawn (6 workers total, 1T each!)
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(processes=6) as pool:
        f_scip1 = pool.apply_async(run_worker_scip, (("SCIP  1T k7.v76(rem=340)", rv76, [u7, 76], 25, mc76, base_g, 50.0),))
        f_scip2 = pool.apply_async(run_worker_scip, (("SCIP  1T " + k6_leaves[0][0], k6_leaves[0][1], k6_leaves[0][2], 25, k6_leaves[0][4], base_g, 50.0),))
        f_hs = [
            pool.apply_async(run_worker_highs, (("HiGHS 1T " + lbl, rv, fc, tg, mc, base_g, 1, True, 0.0, 50.0),))
            for lbl, rv, fc, tg, mc in k6_leaves
        ]
        for f in [f_scip1, f_scip2] + f_hs:
            lbl, st, nds, sc = f.get()
            print(f"  [{lbl:30s}] status={st:12s} nodes={nds:6,} ({sc:.2f}s)", flush=True)
    print(f"Wall elapsed: {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
