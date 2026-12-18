#!/usr/bin/env python3
"""Step 14 Track 2A — Dense Balanced-Fraction & Spectral/Geometric Subgraph Cut Hunter on Z4_H150_152_4D!
Tests whether dense induced subgraphs W (where |W cap O_k| / |O_k| = f, or dense geometric/spectral clusters)
achieve alpha(G[W]) / f < 28.75 (or even < 27.0 -> ONE-SHOT GLOBAL PROOF!!):
  1. Exact 1/2-per-orbit (|W|=283), 7/16 (|W|=248), 3/8 (|W|=212), 9/16 (|W|=318) MAX-EDGE-DENSITY subgraphs
     via Fiedler vector + fast intra-orbit swap SA maximizing |E(G[W])|!
     - If 1/2-per-orbit achieves alpha <= 13 -> 2*13 = 26 (INSTANT CHECKMATE!)
     - If 1/2-per-orbit achieves alpha <= 14 -> 2*14 = 28.00 (DROPS LP BY 0.75!)
     - If 7/16-per-orbit achieves alpha <= 12 -> 12/(7/16) = 27.43!
     - If 9/16-per-orbit achieves alpha <= 15 -> 15/(9/16) = 26.67 < 27 (INSTANT CHECKMATE!)
     - If 3/8-per-orbit achieves alpha <= 10 -> 10/(3/8) = 26.67 < 27 (INSTANT CHECKMATE!)
  2. Dense 2D/3D/4D geometric slabs (3x3 2-axis box, 2x3 box, diagonal x0+x1, sheared x0+2x1, 4D sum)!
  3. Dense spectral balls (top/bottom Fiedler & adjacency eigenvectors of sizes 180, 220, 260, 300)!
  4. Recomputes exact Global LP with ALL proved cuts!
Strictly -B -W error clean!
"""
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

import numpy as np
from ortools.linear_solver import pywraplp

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from z4_cut_supercharge import build_orb_pts_exact
from bench_highs_turbo import prune_cliques_for_rem
from z4_subgraph_cut_forge import solve_sym_lp, exact_alpha_sub_worker

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"


def build_max_density_balanced(n, adj, orbits, frac_num, frac_den, init_score, rng, n_swaps=20000):
    """Build W picking EXACTLY round(|O_k| * frac_num / frac_den) vertices from each orbit O_k,
    maximizing internal edge count |E(G[W])| via fast intra-orbit swaps!
    Wait: for exact uniformity across orbits, track exact per-orbit fraction!"""
    in_w = np.zeros(n, dtype=np.int8)
    orb_in = []
    orb_out = []
    for o in orbits:
        k_take = max(0, min(len(o), int(round(len(o) * frac_num / frac_den))))
        # Sort orbit by init_score descending
        ord_o = sorted(o, key=lambda u: -init_score[u])
        tin = ord_o[:k_take]
        tout = ord_o[k_take:]
        for u in tin:
            in_w[u] = 1
        orb_in.append(tin)
        orb_out.append(tout)

    # Maintain deg_in[u] = number of neighbors of u currently in W
    deg_in = np.array([sum(int(in_w[v]) for v in adj[u]) for u in range(n)], dtype=np.int32)
    cur_e = int(np.sum(deg_in[in_w == 1])) // 2

    # Fast hill-climb + simulated annealing intra-orbit swaps maximizing |E(G[W])|!
    valid_orbs = [k for k in range(len(orbits)) if orb_in[k] and orb_out[k]]
    for step in range(n_swaps):
        k = valid_orbs[int(rng.integers(0, len(valid_orbs)))]
        ti, to = orb_in[k], orb_out[k]
        ii = int(rng.integers(0, len(ti)))
        io = int(rng.integers(0, len(to)))
        u = ti[ii]; v = to[io]
        # Delta edges when removing u and adding v:
        uv_edge = 1 if v in adj[u] else 0
        delta = int(deg_in[v]) - int(deg_in[u]) - uv_edge
        temp = 1.5 * ((0.02 / 1.5) ** (step / max(1, n_swaps)))
        if delta >= 0 or rng.random() < math.exp(delta / temp):
            in_w[u] = 0; in_w[v] = 1
            ti[ii] = v; to[io] = u
            for w in adj[u]:
                deg_in[w] -= 1
            for w in adj[v]:
                deg_in[w] += 1
            cur_e += delta
    W = sorted(int(u) for u in range(n) if in_w[u] == 1)
    avg_d = 2.0 * cur_e / max(1, len(W))
    return W, cur_e, avg_d


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    orb_pts = build_orb_pts_exact()
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    wset = set(wit26)

    # Adjacency & Laplacian eigenvectors (0.1s!)
    A = np.zeros((n, n), dtype=np.float64)
    for u in range(n):
        for v in adj[u]:
            A[u, v] = 1.0
    D = np.diag(A.sum(axis=1))
    L = D - A
    ev_L, ec_L = np.linalg.eigh(L)
    fiedler1 = ec_L[:, 1]
    fiedler2 = ec_L[:, 2]
    fiedler3 = ec_L[:, 3]
    ev_A, ec_A = np.linalg.eigh(A)
    top_A = ec_A[:, -1]

    rng = np.random.default_rng(202614)
    cands = []

    # 1. Max-Edge-Density Balanced Fractions (1/2, 7/16, 3/8, 9/16, 1/4)!
    for fn, fd in [(1, 2), (7, 16), (3, 8), (9, 16), (1, 4)]:
        best_W = None; best_e = -1; best_d = 0.0
        for rep, init_sc in enumerate([fiedler1, fiedler2, fiedler3, rng.normal(size=n)]):
            W, ce, ad = build_max_density_balanced(n, adj, orbits, fn, fd, init_sc, rng, n_swaps=25000)
            if ce > best_e:
                best_e = ce; best_W = W; best_d = ad
        cands.append((f"bal_{fn}of{fd}_d{best_d:.1f}", best_W, fn / fd))
        print(f"  Built balanced {fn}/{fd} (|W|={len(best_W):3d}): |E|={best_e:5d}, avg_deg_in_W={best_d:.2f} (random={74.2*fn/fd:.2f})", flush=True)

    # 2. Pure Densest Spectral Clusters (unconstrained across orbits, sizes 180, 230, 283)
    for sz in (180, 230, 283):
        W_f = sorted(np.argsort(fiedler1)[-sz:].tolist())
        e_f = int(A[np.ix_(W_f, W_f)].sum()) // 2
        cands.append((f"fiedler_{sz}_d{2*e_f/sz:.1f}", W_f, sz / n))
        # Also greedily peel lowest-degree vertices from 566 down to sz (densest subgraph heuristic!)
        rem_s = set(range(n))
        deg_c = {u: len(adj[u]) for u in range(n)}
        while len(rem_s) > sz:
            u_min = min(rem_s, key=lambda u: deg_c[u])
            rem_s.remove(u_min)
            for w in adj[u_min]:
                if w in rem_s:
                    deg_c[w] -= 1
        W_p = sorted(rem_s)
        e_p = int(A[np.ix_(W_p, W_p)].sum()) // 2
        cands.append((f"peel_dense_{sz}_d{2*e_p/sz:.1f}", W_p, sz / n))

    # 3. Dense Geometric Slabs in C_7^4 (multi-axis & diagonal!)
    geom_defs = [
        ("box_2x3", lambda p: p[0] in (0, 1) and p[1] in (0, 1, 2)),
        ("box_3x3", lambda p: p[0] in (0, 1, 2) and p[1] in (0, 1, 2)),
        ("box_2x2x3", lambda p: p[0] in (0, 1) and p[1] in (0, 1) and p[2] in (0, 1, 2)),
        ("diag_sum01", lambda p: (p[0] + p[1]) % 7 in (0, 1, 2)),
        ("diag_sum012", lambda p: (p[0] + p[1] + p[2]) % 7 in (0, 1, 2)),
        ("diag_sum4", lambda p: (p[0] + p[1] + p[2] + p[3]) % 7 in (0, 1, 2)),
        ("bragg_12", lambda p: (p[0] + 2 * p[1]) % 7 in (0, 1)),
    ]
    for gname, pred in geom_defs:
        W_any = sorted(u for u in range(n) if any(pred(p) for p in orb_pts[u]))
        if 40 <= len(W_any) <= 340:
            e_g = int(A[np.ix_(W_any, W_any)].sum()) // 2
            cands.append((f"geom_{gname}_{len(W_any)}", W_any, len(W_any) / n))
            print(f"  Built geom {gname:14s}: |W|={len(W_any):3d}, avg_deg={2*e_g/len(W_any):.2f}", flush=True)

    # 4. Evaluate ALL candidates in parallel via 6x1T SCIP (25s cap each)!
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    jobs = []
    for tag, W, frac in cands:
        mc = prune_cliques_for_rem(cliques, W)
        tlim = 25.0 if len(W) <= 290 else 35.0
        jobs.append((tag, W, mc, base_g, tlim))

    print(f"\nEvaluating {len(jobs)} dense balanced/spectral/geometric subgraphs via 6x1T SCIP...", flush=True)
    ctx = mp.get_context("spawn")
    with ctx.Pool(processes=6) as pool:
        results = pool.map(exact_alpha_sub_worker, jobs)

    cuts = list(clq_cuts + base_g)
    lp0, _, _ = solve_sym_lp(n, orbits, cuts)
    print(f"\n=== DENSE SUBGRAPH RESULTS (Base Global LP = {lp0:.6f}) ===", flush=True)
    for (tag, W, st_s, lb, ub, nds, sc), (_, _, frac) in zip(results, cands):
        w_wit = sum(1 for u in W if u in wset)
        assert w_wit <= ub
        implied = ub / frac
        print(f"  {tag:24s} | |W|={len(W):3d} ({frac:5.3f}) | alpha: lb={lb:2d} ub={ub:2d} ({st_s:7s}, {sc:5.2f}s) | ub/f={implied:6.3f} | wit26={w_wit:2d}", flush=True)
        for pm in perms:
            W_img = sorted(pm[u] for u in W)
            cuts.append(([(u, 1) for u in W_img], ub))

    lp_new, _, _ = solve_sym_lp(n, orbits, cuts)
    print(f"\n>>> NEW GLOBAL LP WITH ALL DENSE SUBGRAPH CUTS = {lp_new:.6f} (was {lp0:.6f}) in {time.time()-t0:.2f}s! <<<", flush=True)


if __name__ == "__main__":
    main()
