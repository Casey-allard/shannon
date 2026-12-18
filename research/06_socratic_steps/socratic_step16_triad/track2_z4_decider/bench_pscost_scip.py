#!/usr/bin/env python3
"""Step 16 Track 2 — 30s Zero-Strong-Branching SCIP Shootout on rem=347 & rem=363."""
from __future__ import annotations

import multiprocessing as mp
import os
import sys
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

from ortools.linear_solver import pywraplp

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from bench_highs_turbo import prune_cliques_for_rem
from z4_scip_master_decider import solve_lp_sub, pick_best_split_clique

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider")
from profile_scip_and_u5 import SCIP_NO_HEUR_CLEAN
from tune_scip_and_um import run_scip_v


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
    c1 = pick_best_split_clique(rem4, cliques, adj, x_lp4, max_sz=16)
    c1set = set(c1)
    # rem=363 leaf
    ch1 = sorted((len([w for w in rem4 if w != v and w not in adj[v] and w not in c1set]), v) for v in c1)
    v363 = ch1[0][1]
    r363 = [w for w in rem4 if w != v363 and w not in adj[v363] and w not in c1set]
    mc363 = prune_cliques_for_rem(cliques, r363)
    # rem=347 leaf
    rem4_n = [w for w in rem4 if w not in c1set]
    _, x_n = solve_lp_sub(rem4_n, [u4], all_lp)
    cn2 = pick_best_split_clique(rem4_n, cliques, adj, x_n, max_sz=16)
    rem4_nn = [w for w in rem4_n if w not in set(cn2)]
    _, x_nn = solve_lp_sub(rem4_nn, [u4], all_lp)
    cn3 = pick_best_split_clique(rem4_nn, cliques, adj, x_nn, max_sz=16)
    v347 = cn3[0]
    r347 = [w for w in rem4_nn if w != v347 and w not in adj[v347] and w not in set(cn3)]
    mc347 = prune_cliques_for_rem(cliques, r347)

    NH = SCIP_NO_HEUR_CLEAN + "\n"
    cfgs = [
        ("pscost_r2_1",        NH + "branching/pscost/priority = 100000\nseparating/maxroundsroot = 2\nseparating/maxrounds = 1\n"),
        ("pscost_r1_0",        NH + "branching/pscost/priority = 100000\nseparating/maxroundsroot = 1\nseparating/maxrounds = 0\n"),
        ("pscost_r0_0",        NH + "branching/pscost/priority = 100000\nseparating/maxroundsroot = 0\nseparating/maxrounds = 0\n"),
        ("pscost_r5_0",        NH + "branching/pscost/priority = 100000\nseparating/maxroundsroot = 5\nseparating/maxrounds = 0\n"),
        ("inference_r1_0",     NH + "branching/inference/priority = 100000\nseparating/maxroundsroot = 1\nseparating/maxrounds = 0\n"),
        ("mostinf_r1_0",       NH + "branching/mostinf/priority = 100000\nseparating/maxroundsroot = 1\nseparating/maxrounds = 0\n"),
        ("relps_la1_r1_0",     NH + "branching/relpscost/maxlookahead = 1\nseparating/maxroundsroot = 1\nseparating/maxrounds = 0\n"),
        ("pscost_r0_0_dfs",    NH + "branching/pscost/priority = 100000\nseparating/maxroundsroot = 0\nseparating/maxrounds = 0\nnodeselection/dfs/stdpriority = 500000\n"),
        ("pscost_r0_0_bfs",    NH + "branching/pscost/priority = 100000\nseparating/maxroundsroot = 0\nseparating/maxrounds = 0\nnodeselection/bfs/stdpriority = 500000\n"),
        ("pscost_r1_0_noprob", NH + "branching/pscost/priority = 100000\nseparating/maxroundsroot = 1\nseparating/maxrounds = 0\npropagating/probing/maxprerounds = 0\npropagating/probing/freq = -1\n"),
    ]
    jobs = []
    for name, pstr in cfgs:
        jobs.append((f"347|{name}", r347, [u4, v347], 25, mc347, base_g, 50.0, pstr))
    # Also run top 4 on rem=363 (tlim=90s)!
    for name, pstr in cfgs[:4]:
        jobs.append((f"363|{name}", r363, [u4, v363], 25, mc363, base_g, 90.0, pstr))

    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(processes=14) as pool:
        res = pool.map(run_scip_v, jobs)
    print(f"=== ZERO-STRONG-BRANCHING SHOOTOUT (wall={time.time()-t0:.2f}s) ===", flush=True)
    for tag in ("347|", "363|"):
        print(f"--- {tag} ---", flush=True)
        for lbl, st, nds, sc in sorted([r for r in res if r[0].startswith(tag)], key=lambda x: x[3]):
            print(f"  [{lbl:26s}] status={st:11s} nodes={nds:6,} ({sc:5.2f}s)", flush=True)


if __name__ == "__main__":
    main()
