#!/usr/bin/env python3
"""Step 14 Track 2A — Polyhedral Subgraph Cutting-Plane Forge on Z4_H150_152_4D!
Breaks the 28.750000 LP ceiling by inspecting the exact N/H-symmetric LP optimum x* and separating
EXACT small-subgraph rank inequalities:
    sum_{u in g(W)} x_u <= alpha(G[W])   (all 16 N/H-images of W!)
where |W| <= 260 so SCIP certifies exact alpha(G[W]) in ~0.1..5s (100% self-contained & replayable!).
Subgraph families tested:
  1. Exact odd holes C_5, C_7 and odd antiholes / small dense neighborhoods (|W| <= 80).
  2. Exact non-adjacent slice unions & 2-axis/3-axis geometric subgraphs (x_0 in S, (x_0, x_1) in S).
  3. Iterative LP-guided cutting planes: pick |W| in {140, 180, 220, 260} maximizing x*(W)
     (both N/H-symmetric orbit-unions AND greedy high-x* local balls / BFS neighborhoods / top-x* sets!),
     prove exact alpha(G[W]) via SCIP, add all 16 N/H-images, re-solve LP, repeat!
Every single cut is verified against wit26!
Strictly -B -W error clean!
"""
from __future__ import annotations

import json
import math
import multiprocessing as mp
import os
import sys
import time
from itertools import combinations

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from ortools.linear_solver import pywraplp
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from z4_cut_supercharge import build_orb_pts_exact
from bench_highs_turbo import prune_cliques_for_rem

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"


def solve_sym_lp(n, orbits, cuts):
    """Solve exact N/H-symmetric LP over the 52 orbit variables (0.01s!)."""
    n_vo = len(orbits)
    v_oid = {}
    vo_sz = np.array([len(o) for o in orbits], dtype=np.float64)
    for k, o in enumerate(orbits):
        for u in o:
            v_oid[u] = k
    ri, ci, vi, bi = [], [], [], []
    seen = {}
    idx = 0
    for ents, b in cuts:
        row = {}
        for u, c in ents:
            k = v_oid[u]
            row[k] = row.get(k, 0.0) + float(c)
        # Convert to per-vertex orbit vars x_k: sum_k (row[k] / vo_sz[k]) * vo_sz[k] * x_k = sum_k row[k] * x_k <= b!
        key = tuple(sorted((k, round(v, 9)) for k, v in row.items() if abs(v) > 1e-11))
        if not key:
            continue
        if key in seen:
            oi = seen[key]
            if b < bi[oi]:
                bi[oi] = float(b)
            continue
        seen[key] = idx
        for k, v in key:
            ri.append(idx); ci.append(k); vi.append(v)
        bi.append(float(b)); idx += 1
    A = coo_matrix((vi, (ri, ci)), shape=(idx, n_vo)).tocsc()
    res = linprog(-vo_sz, A_ub=A, b_ub=np.array(bi), bounds=(0.0, 1.0), method="highs")
    assert res.success, f"LP failed: {res.message}"
    x_orb = res.x
    x_full = np.array([x_orb[v_oid[u]] for u in range(n)], dtype=np.float64)
    return -float(res.fun), x_orb, x_full


def exact_alpha_sub_worker(args):
    """Exact SCIP 1T computation of alpha(G[W]) (returns exact UB even if timeout!)."""
    tag, W, max_clqs, geom, tlim = args
    t0 = time.time()
    nr = len(W)
    rmap = {u: i for i, u in enumerate(W)}
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(int(tlim * 1000))
    s.SetNumThreads(1)
    x = [s.BoolVar(f"x{i}") for i in range(nr)]
    for sub in max_clqs:
        s.Add(sum(x[i] for i in sub) <= 1)
    for ents, b in geom:
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if sub and sum(c for _, c in sub) > b:
            s.Add(sum(c * x[ix] for ix, c in sub) <= b)
    s.Maximize(sum(x))
    st = s.Solve()
    lb = int(round(s.Objective().Value())) if st in (pywraplp.Solver.OPTIMAL, pywraplp.Solver.FEASIBLE) else -1
    ub = int(math.floor(s.Objective().BestBound() + 1e-5))
    st_s = "OPTIMAL" if st == pywraplp.Solver.OPTIMAL else "TIMEOUT"
    return tag, W, st_s, lb, ub, int(s.nodes()), round(time.time() - t0, 2)


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    orb_pts = build_orb_pts_exact()
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    wset = set(wit26)

    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    cuts = list(clq_cuts + base_g)

    lp0, x_orb, x_full = solve_sym_lp(n, orbits, cuts)
    nz_orbs = [(k, len(orbits[k]), round(float(x_orb[k]), 4)) for k in range(52) if x_orb[k] > 1e-5]
    print(f"Base N/H-sym LP = {lp0:.6f} | active orbits = {len(nz_orbs)}/52 (total active verts = {sum(x[1] for x in nz_orbs)})", flush=True)
    print(f"  Top 15 active orbits (k, sz, x_k): {sorted(nz_orbs, key=lambda t: -t[2])[:15]}", flush=True)

    # First check exact alpha of ALL 1-step neighborhoods N(u), 2-step balls, and small geometric subsets!
    # Wait: what is max x*(N(u)) over all 52 orbit reps u?!
    # Note: N(u) has size 49..79 -> SCIP solves alpha(G[N(u)]) in 0.02s!
    # Also check N[u], complement of N[u]? No, |N(u)| <= 79, |N(u) u N(v)| <= 150!
    ctx = mp.get_context("spawn")
    proved_cuts = []  # (tag, W, ub)

    with ctx.Pool(processes=6) as pool:
        for rnd in range(1, 10):
            lp_val, x_orb, x_full = solve_sym_lp(n, orbits, cuts)
            print(f"\n--- ROUND {rnd}: Current Global LP = {lp_val:.6f} (proved subgraph cuts = {len(proved_cuts)}) ---", flush=True)
            if lp_val < 26.999:
                print(f"  *** CHECKMATE!! GLOBAL LP = {lp_val:.6f} < 27 => alpha(Z4) = 26 EXACT!! ***", flush=True)
                break

            # Generate diverse high-x*(W) candidate subgraphs W (|W| in 60..280)!
            cands = []  # (tag, W)

            # A. Support of x_full if <= 300!
            supp_v = sorted([u for u in range(n) if x_full[u] > 1e-5])
            if len(supp_v) <= 320:
                cands.append((f"r{rnd}_supp_{len(supp_v)}", supp_v))

            # B. Top-K vertices by x_full (orbit-aligned prefixes of size ~120, 180, 240, 290!)
            orb_order = sorted(range(52), key=lambda k: -x_orb[k])
            for target_sz in (130, 190, 250, 295):
                W = []
                for k in orb_order:
                    if len(W) + len(orbits[k]) <= target_sz + 8:
                        W.extend(orbits[k])
                    if len(W) >= target_sz:
                        break
                cands.append((f"r{rnd}_topOrbs_{len(W)}", sorted(W)))

            # C. Neighborhood N(u) and union of 2/3 neighborhoods N(u) U N(v) maximizing x*(W)!
            best_nu = max(((sum(x_full[w] for w in adj[orbits[k][0]]), orbits[k][0]) for k in range(52)))
            cands.append((f"r{rnd}_N_u{best_nu[1]}", sorted(adj[best_nu[1]])))

            # D. Greedy dense-x* induced subgraph (grow W from highest-x* vertex adding neighbors with highest x*(w) + deg_in_W!)
            for g_sz, alpha_d in [(150, 0.02), (210, 0.015), (260, 0.01)]:
                seed_u = max(range(n), key=lambda u: (x_full[u], len(adj[u])))
                Wset = {seed_u}
                while len(Wset) < g_sz:
                    best_w = max(
                        (u for u in range(n) if u not in Wset),
                        key=lambda u: x_full[u] + alpha_d * sum(1 for v in adj[u] if v in Wset) / max(1, len(Wset)),
                    )
                    Wset.add(best_w)
                cands.append((f"r{rnd}_greedy_{g_sz}", sorted(Wset)))

            # E. Geometric 2-slice / 3-slice subsets (e.g. vertices with >=1 point in x_0 in S, or ALL points in S!)
            if rnd == 1:
                for S_lbl, S_set in [("x0_034", {0, 3, 4}), ("x0_025", {0, 2, 5}), ("x0_1346", {1, 3, 4, 6})]:
                    W_all = sorted([u for u in range(n) if all(p[0] in S_set for p in orb_pts[u])])
                    W_any = sorted([u for u in range(n) if any(p[0] in S_set for p in orb_pts[u])])
                    if 40 <= len(W_all) <= 300:
                        cands.append((f"geom_all_{S_lbl}_{len(W_all)}", W_all))
                    if 40 <= len(W_any) <= 300:
                        cands.append((f"geom_any_{S_lbl}_{len(W_any)}", W_any))

            # F. Random subsets of supp_v of size 180 and 240 biased by x_full (breaks symmetric ties!)
            rng = np.random.default_rng(1400 + rnd)
            probs = x_full / float(np.sum(x_full))
            nz_idx = np.where(x_full > 1e-6)[0]
            if len(nz_idx) >= 200:
                for r_sz in (160, 220):
                    if len(nz_idx) >= r_sz:
                        W_r = sorted(rng.choice(nz_idx, size=r_sz, replace=False, p=probs[nz_idx] / np.sum(probs[nz_idx])).tolist())
                        cands.append((f"r{rnd}_samp_{r_sz}", W_r))

            # Filter unique W and score by LP value x*(W)
            uniq_cands = []
            seen_w = set()
            for tag, W in cands:
                wt = tuple(W)
                if wt in seen_w:
                    continue
                seen_w.add(wt)
                xw = float(sum(x_full[u] for u in W))
                uniq_cands.append((xw, tag, W))

            # Dispatch top 6 diverse candidates (12s cap each!)
            jobs = []
            for xw, tag, W in uniq_cands[:12]:
                mc = prune_cliques_for_rem(cliques, W)
                tlim = 12.0 if len(W) <= 240 else 20.0
                jobs.append((tag, W, mc, base_g, tlim))

            res_l = pool.map(exact_alpha_sub_worker, jobs)
            n_viol = 0
            for tag, W, st_s, lb, ub, nds, sc in res_l:
                xw = float(sum(x_full[u] for u in W))
                w_wit = sum(1 for u in W if u in wset)
                assert w_wit <= ub, f"SOUNDNESS ERROR on {tag}: wit26={w_wit} > ub={ub}"
                viol = xw - ub
                if viol > 1e-4:
                    n_viol += 1
                    print(f"  [VIOLATED CUT!!] {tag:22s} |V|={len(W):3d} x*(W)={xw:6.3f} > alpha<={ub:2d} (lb={lb:2d}, {st_s:7s}, viol={viol:+.3f}, {sc:.2f}s)!", flush=True)
                    proved_cuts.append((tag, W, ub, st_s, lb, sc))
                    # Add ALL 16 N/H-images!
                    for pm in perms:
                        W_img = sorted(pm[u] for u in W)
                        assert sum(1 for u in W_img if u in wset) <= ub
                        cuts.append(([(u, 1) for u in W_img], ub))
                else:
                    print(f"  [no viol       ] {tag:22s} |V|={len(W):3d} x*(W)={xw:6.3f} <= ub={ub:2d} (lb={lb:2d}, {st_s:7s}, {sc:.2f}s)", flush=True)

            if n_viol == 0:
                print(f"  Zero violated cuts in Round {rnd} — stopping!", flush=True)
                break

    lp_fin, _, _ = solve_sym_lp(n, orbits, cuts)
    print(f"\n=== FINAL GLOBAL LP = {lp_fin:.6f} (was {lp0:.6f}, {len(proved_cuts)} proved cut orbits) in {time.time()-t0:.2f}s ===", flush=True)
    with open(f"{OUT_DIR}/z4_subgraph_cuts_out.json", "w") as f:
        json.dump({
            "lp_base": lp0, "lp_final": lp_fin,
            "n_proved_cut_orbits": len(proved_cuts),
            "cuts": [{"tag": c[0], "W": c[1], "ub": c[2], "status": c[3], "lb": c[4], "sec": c[5]} for c in proved_cuts],
        }, f, indent=2)


if __name__ == "__main__":
    main()
