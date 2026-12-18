#!/usr/bin/env python3
"""Step 16 Track 2 — Compare U_k (k=1..5) exact symmetry decompositions + SCIP strong-branching / LP-pricing tuning."""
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

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider")
from profile_scip_and_u5 import SCIP_NO_HEUR_CLEAN

BASE_P = SCIP_NO_HEUR_CLEAN + "\nseparating/maxroundsroot = 2\nseparating/maxrounds = 1\n"


def run_scip_v(args):
    lbl, rem, forced, target_rem, max_clqs, geom, tlim, pstr = args
    t0 = time.time()
    fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(int(tlim * 1000))
    s.SetNumThreads(1)
    assert s.SetSolverSpecificParametersAsString(pstr), f"Bad param in {lbl}"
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


def main():
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    # Part A: Exact cost comparison of U_m decomposition for m = 1, 2, 3, 4, 5!
    # Empirical CPU model calibrated to k6(410)=700s, k5(425)=1660s (with 1.4x SCIP_FAST):
    # cpu(r) ~ 1660 * 1.0586^(r - 425)  [for rem=306 -> 1660 * 1.0586^-119 = 1.9s? Wait: calibrated on D2(306)=9s, k6(410)=700s, k5(425)=1660s ->
    # fit log(cpu) between 306(9s) and 425(1660s): (1660/9)^(1/119) = 1.0448!
    # Let's print BOTH 1.045^r and 1.058^r calibrated to k5(425)=1660s!]
    def est_cpu(r, base_rate=1.050):
        # Anchor at k5(425) = 1660s (SCIP_FAST ~ 0.7 * 2370)
        return 1660.0 * (base_rate ** (r - 425))

    print("=== PART A: EXACT COST COMPARISON OF U_m DECOMPOSITIONS (m=1..5) ===", flush=True)
    # Direct orbit rems for k=4,3,2,1,0:
    orb_rems = {}
    for k in range(5):
        forb = set()
        for j in range(k):
            forb |= set(orbits[j])
        u0 = orbits[k][0]
        orb_rems[k] = len([v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb])
    print(f"Direct orbits k4..k0 rems: {[orb_rems[k] for k in (4,3,2,1,0)]}", flush=True)
    for rate in (1.048, 1.058):
        tot_dir = sum(est_cpu(orb_rems[k], rate) for k in range(5))
        print(f"  Direct k4..k0 (rate={rate:.3f}): total CPU = {tot_dir:8.0f}s ({tot_dir/16/60:5.1f} min on 16T)", flush=True)

    for m_orbs in (5, 4, 3, 2, 1):
        # First close orbits k = 4 down to m_orbs directly; then decompose U_m = O_0..O_{m-1} into singles + pair-orbits!
        dir_ks = list(range(4, m_orbs - 1, -1))
        Um = sorted(u for k in range(m_orbs) for u in orbits[k])
        Um_set = set(Um)
        # Singles (|S cap Um| == 1): m_orbs cases
        singles_rems = [len([w for w in range(n) if w != orbits[k][0] and w not in adj[orbits[k][0]] and w not in Um_set]) for k in range(m_orbs)]
        # Pair-orbits in Um under N/H
        po = {}
        for i, u in enumerate(Um):
            for v in Um[i+1:]:
                if v in adj[u]:
                    continue
                canon = min(tuple(sorted((p[u], p[v]))) for p in perms)
                po.setdefault(canon, []).append((u, v))
        raw = sorted(po.keys())
        p2c = {}
        for p, lst in po.items():
            for a, b in lst:
                p2c[(a, b)] = p; p2c[(b, a)] = p
        ro = {p: [w for w in range(n) if w != p[0] and w != p[1] and w not in adj[p[0]] and w not in adj[p[1]] and w not in Um_set] for p in raw}
        ri = {p: [w for w in range(n) if w != p[0] and w != p[1] and w not in adj[p[0]] and w not in adj[p[1]] and w in Um_set] for p in raw}
        # Greedy forward order
        placed = set(); order = []
        for _ in range(len(raw)):
            bp = min((p for p in raw if p not in placed),
                     key=lambda p: len(ro[p]) + sum(1 for w in ri[p] if p2c[(p[0], w)] not in placed and p2c[(p[1], w)] not in placed))
            order.append(bp); placed.add(bp)
        rk = {p: i for i, p in enumerate(order)}
        po_rems = [len(ro[p]) + sum(1 for w in ri[p] if rk[p2c[(p[0], w)]] >= i and rk[p2c[(p[1], w)]] >= i) for i, p in enumerate(order)]
        c48 = sum(est_cpu(orb_rems[k], 1.048) for k in dir_ks) + sum(est_cpu(r, 1.048) for r in singles_rems) + sum(est_cpu(r, 1.048) for r in po_rems)
        c58 = sum(est_cpu(orb_rems[k], 1.058) for k in dir_ks) + sum(est_cpu(r, 1.058) for r in singles_rems) + sum(est_cpu(r, 1.058) for r in po_rems)
        print(f"  Hybrid direct={dir_ks} + U_{m_orbs}({len(singles_rems)} singles {singles_rems} + {len(po_rems):3d} POs [{min(po_rems)}..{max(po_rems)}]): "
              f"16T = {c48/16/60:5.1f}m (1.048) / {c58/16/60:5.1f}m (1.058)", flush=True)

    # Part B: Fine SCIP tuning on D2_max(306) AND a rem=335 leaf (realistic hard leaf!)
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

    # Also build a rem~335 leaf (k4_u81.none.none -> child v)
    rem4_n = [w for w in rem4 if w not in c1set]
    _, x_n = solve_lp_sub(rem4_n, [u4], all_lp)
    cn2 = pick_best_split_clique(rem4_n, cliques, adj, x_n, max_sz=16)
    rem4_nn = [w for w in rem4_n if w not in set(cn2)]
    _, x_nn = solve_lp_sub(rem4_nn, [u4], all_lp)
    cn3 = pick_best_split_clique(rem4_nn, cliques, adj, x_nn, max_sz=16)
    v335 = cn3[0]
    r335 = [w for w in rem4_nn if w != v335 and w not in adj[v335] and w not in set(cn3)]
    mc335 = prune_cliques_for_rem(cliques, r335)
    print(f"\nBenchmark leaves: D2(rem={len(rvc)}) and D335(rem={len(r335)})", flush=True)

    configs = [
        ("base(maxr2)",        BASE_P),
        ("sbiterquot=0.1",     BASE_P + "branching/relpscost/sbiterquot = 0.1\n"),
        ("sbiterquot=0.25",    BASE_P + "branching/relpscost/sbiterquot = 0.25\n"),
        ("maxlookahead=4",     BASE_P + "branching/relpscost/maxlookahead = 4\n"),
        ("maxlookahead=2",     BASE_P + "branching/relpscost/maxlookahead = 2\n"),
        ("pscost_only",        BASE_P + "branching/pscost/priority = 100000\n"),
        ("lp_pricing_s",       BASE_P + "lp/pricing = s\n"),
        ("lp_pricing_q",       BASE_P + "lp/pricing = q\n"),
    ]
    jobs = []
    for name, pstr in configs:
        jobs.append((f"306|{name}", rvc, [u4, vmax, vc], 24, mcc, base_g, 45.0, pstr))
        jobs.append((f"{len(r335)}|{name}", r335, [u4, v335], 25, mc335, base_g, 60.0, pstr))

    ctx = mp.get_context("spawn")
    with ctx.Pool(processes=16) as pool:
        res = pool.map(run_scip_v, jobs)
    print("\n=== PART B: 16-WAY SCIP FINE TUNING ===", flush=True)
    for tag in ("306|", f"{len(r335)}|"):
        print(f"--- {tag} ---", flush=True)
        for lbl, st, nds, sc in sorted([r for r in res if r[0].startswith(tag)], key=lambda x: x[3]):
            print(f"  [{lbl:24s}] status={st:11s} nodes={nds:6,} ({sc:5.2f}s)", flush=True)


if __name__ == "__main__":
    main()
