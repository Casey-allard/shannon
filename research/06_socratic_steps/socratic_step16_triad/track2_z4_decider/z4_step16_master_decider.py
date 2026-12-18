#!/usr/bin/env python3
"""Step 16 Track 2 — 16-Core Adaptive LPT SCIP-Turbo Exact Decider for Z4_H150_152_4D!
Key Step 16 algorithmic breakthrough (validated by exact 16-way benchmarks):
  - SCIP_TURBO = clean NO_HEUR (all 38 valid heuristics disabled) + pure pseudocost branching
    (branching/pscost/priority=100000, eliminating wasted strong-branching LPs on the flat 28.75 face)
    + zero cut-separation overhead (separating/maxroundsroot=0, maxrounds=0)
    + DFS warm-basis node selection (nodeselection/dfs/stdpriority=500000)
    + probing off -> ~3.8x-4.2x faster than Step 14 default SCIP on rem=347..363!
  - Combined with 16x1T spawn parallel LPT max-heap -> >10x faster wall-clock than Step 14!
  - Automatically copies/resumes from Step 14's verified 47/52 cert into Step 16's own cert file
    (NEVER modifies Step 14 files!).
  - Supports BOTH:
      1) Direct orbit-by-orbit closure (--mode orbits --start 4 --end 0)
      2) Symmetry-broken U_m closure (--mode um --m 3) for remaining orbits O_0..O_{m-1}
         using exact N/H-orbit decomposition: |S cap U_m| == 1 (m singles) + |S cap U_m| >= 2
         (sequential canonical pair-orbits with exact virtual conflict edges!).
  - Checkpoints after EVERY completed orbit / task!
Strictly -B -W error clean!
"""
from __future__ import annotations

import argparse
import heapq
import json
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
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from bench_highs_turbo import prune_cliques_for_rem

STEP14_CERT = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/z4_scip_master_cert.json"
OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider"
CERT_JSON = f"{OUT_DIR}/z4_step16_master_cert.json"

SCIP_TURBO = "\n".join([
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
    "branching/pscost/priority = 100000",
    "separating/maxroundsroot = 0",
    "separating/maxrounds = 0",
    "nodeselection/dfs/stdpriority = 500000",
    "propagating/probing/maxprerounds = 0",
    "propagating/probing/freq = -1",
])


def solve_lp_sub(rem, forced, all_lp, extra_edges=()):
    if not rem:
        return 0.0, np.zeros(0)
    fset = set(forced)
    rmap = {u: i for i, u in enumerate(rem)}
    nr = len(rem)
    r_i, c_i, v_i, rhs_i = [], [], [], []
    ci = 0
    for ents, b in all_lp:
        cf = sum(c for u, c in ents if u in fset)
        be = b - cf
        if be < 0:
            return -999.0, None
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for idx, _ in sub:
                r_i.append(ci); c_i.append(idx); v_i.append(1.0); rhs_i.append(0.0); ci += 1
            continue
        if sum(c for _, c in sub) <= be:
            continue
        for idx, c in sub:
            r_i.append(ci); c_i.append(idx); v_i.append(float(c))
        rhs_i.append(float(be)); ci += 1
    for a, b in extra_edges:
        if a in rmap and b in rmap:
            r_i.append(ci); c_i.append(rmap[a]); v_i.append(1.0)
            r_i.append(ci); c_i.append(rmap[b]); v_i.append(1.0)
            rhs_i.append(1.0); ci += 1
    if ci == 0:
        return float(nr), np.ones(nr)
    A = coo_matrix((v_i, (r_i, c_i)), shape=(ci, nr)).tocsc()
    res = linprog(-np.ones(nr), A_ub=A, b_ub=np.array(rhs_i, dtype=np.float64), bounds=(0.0, 1.0), method="highs")
    if not res.success:
        return -999.0, None
    return -float(res.fun), res.x


def scip_turbo_worker(args):
    """Exact 1T SCIP-Turbo feasibility check: does G[rem] + forced contain an IS of size >= len(forced)+target_rem?"""
    nid, rem, forced, target_rem, max_clqs, geom, extra_edges, tlim = args
    t0 = time.time()
    nr = len(rem)
    if nr < target_rem:
        return {"id": nid, "n_rem": nr, "status": "INFEASIBLE", "nodes": 0, "sec": 0.0, "sol": []}
    fset = set(forced)
    rmap = {u: i for i, u in enumerate(rem)}
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(int(tlim * 1000))
    s.SetNumThreads(1)
    assert s.SetSolverSpecificParametersAsString(SCIP_TURBO), "SCIP_TURBO param error!"
    x = [s.BoolVar(f"x{i}") for i in range(nr)]
    s.Add(sum(x) >= target_rem)
    for sub in max_clqs:
        s.Add(sum(x[i] for i in sub) <= 1)
    for a, b in extra_edges:
        if a in rmap and b in rmap:
            s.Add(x[rmap[a]] + x[rmap[b]] <= 1)
    for ents, b in geom:
        cf = sum(c for u, c in ents if u in fset)
        be = b - cf
        if be < 0:
            return {"id": nid, "n_rem": nr, "status": "INFEASIBLE", "nodes": 0, "sec": round(time.time() - t0, 2), "sol": []}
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
    sname = st_map.get(st, str(st))
    sol = []
    if st in (pywraplp.Solver.OPTIMAL, pywraplp.Solver.FEASIBLE):
        chosen = [rem[i] for i in range(nr) if x[i].solution_value() > 0.5]
        if len(chosen) >= target_rem:
            sol = sorted(list(forced) + chosen)
    return {
        "id": nid, "n_rem": nr, "status": sname,
        "nodes": int(s.nodes()), "sec": round(time.time() - t0, 2), "sol": sol,
    }


def pick_best_split_clique(rem, cliques, adj, x_lp, max_sz=16):
    rset = set(rem)
    rmap = {u: i for i, u in enumerate(rem)}
    deg_in = {u: sum(1 for w in adj[u] if w in rset) for u in rem}
    best_c = None
    best_sc = -1e9
    for clq in cliques:
        sub = [u for u in clq if u in rset]
        sz = len(sub)
        if sz < 4 or sz > max_sz:
            continue
        drops = [deg_in[v] + 1 for v in sub]
        avg_drop = sum(drops) / sz
        min_drop = min(drops)
        lp_w = sum(float(x_lp[rmap[v]]) for v in sub) if x_lp is not None else 0.0
        sc = avg_drop * 1.2 + min_drop * 1.2 + sz * 1.2 + lp_w * 4.0
        if sc > best_sc:
            best_sc = sc
            best_c = sorted(sub)
    return best_c


def solve_subproblem_tree(pool, n_workers, root_id, rem_root, forced_root, target_root,
                          cliques, adj, base_g, all_lp, extra_edges=(),
                          thresh_main=374, thresh_none=360, tlim_hi=180.0, tlim_lo=110.0):
    """Exact 16x1T LPT Adaptive SCIP-Turbo proof tree solver for a single root subproblem."""
    tk = time.time()
    root_node = {
        "id": root_id, "n_rem": len(rem_root), "forced": list(forced_root),
        "target_rem": target_root, "status": "OPEN", "depth": 0,
    }
    node_map = {root_id: root_node}
    rem_map = {root_id: list(rem_root)}

    heap = []
    seq = 0
    heapq.heappush(heap, (-len(rem_root), seq, root_id))
    seq += 1

    in_flight = {}
    n_leaves_closed = 0
    n_lp_pruned = 0
    n_splits = 0
    tot_cpu = 0.0
    found_27 = None

    def expand_node(nid, max_sz=16):
        nonlocal n_splits, seq
        nd = node_map[nid]
        rem_u = rem_map[nid]
        fc = nd["forced"]
        tg = nd["target_rem"]
        _, x_lp = solve_lp_sub(rem_u, fc, all_lp, extra_edges)
        clq = pick_best_split_clique(rem_u, cliques, adj, x_lp, max_sz=max_sz)
        cset = set(clq)
        nd["status"] = "SPLIT"
        nd["split_clq"] = clq
        nd["children"] = []
        n_splits += 1

        rem_none = [v for v in rem_u if v not in cset]
        children_specs = [(f"{nid}.none", rem_none, list(fc), tg)]
        for v in clq:
            rv = [w for w in rem_u if w != v and w not in adj[v] and w not in cset]
            # Also remove virtual neighbors of v under extra_edges!
            if extra_edges:
                vban = {b for a, b in extra_edges if a == v} | {a for a, b in extra_edges if b == v}
                if vban:
                    rv = [w for w in rv if w not in vban]
            children_specs.append((f"{nid}.v{v}", rv, list(fc) + [v], tg - 1))

        for cid, rv, cfc, ctg in children_specs:
            cnode = {
                "id": cid, "n_rem": len(rv), "forced": cfc, "target_rem": ctg,
                "status": "OPEN", "depth": nd["depth"] + 1,
            }
            nd["children"].append(cnode)
            node_map[cid] = cnode
            rem_map[cid] = rv
            heapq.heappush(heap, (-len(rv), seq, cid))
            seq += 1

    def try_dispatch():
        nonlocal n_lp_pruned, n_leaves_closed
        while len(in_flight) < n_workers and heap:
            _, _, nid = heapq.heappop(heap)
            nd = node_map[nid]
            rem_u = rem_map[nid]
            fc = nd["forced"]
            tg = nd["target_rem"]

            if len(rem_u) < tg:
                nd["status"] = "INFEASIBLE"
                nd["nodes"] = 0; nd["sec"] = 0.0
                n_leaves_closed += 1
                continue

            lp_v, _ = solve_lp_sub(rem_u, fc, all_lp, extra_edges)
            nd["lp_ub"] = round(len(fc) + lp_v, 5)
            if len(fc) + lp_v < 27.0 - 1e-6:
                nd["status"] = "LP_PRUNED"
                nd["nodes"] = 0; nd["sec"] = 0.0
                n_lp_pruned += 1
                n_leaves_closed += 1
                continue

            thresh = thresh_none if tg >= target_root else thresh_main
            if len(rem_u) > thresh:
                msz = 16 if len(rem_u) >= 390 else 10
                expand_node(nid, max_sz=msz)
                continue

            mc = prune_cliques_for_rem(cliques, rem_u)
            tlim = tlim_hi if len(rem_u) >= 360 else tlim_lo
            ee_sub = [(a, b) for a, b in extra_edges if a in set(rem_u) and b in set(rem_u)] if extra_edges else []
            ar = pool.apply_async(scip_turbo_worker, ((nid, rem_u, fc, tg, mc, base_g, ee_sub, tlim),))
            in_flight[ar] = nid

    try_dispatch()
    last_log = time.time()
    while in_flight or heap:
        try_dispatch()
        if not in_flight:
            break
        done_ars = [ar for ar in list(in_flight.keys()) if ar.ready()]
        if not done_ars:
            time.sleep(0.05)
            continue
        for ar in done_ars:
            nid = in_flight.pop(ar)
            res = ar.get()
            tot_cpu += res["sec"]
            nd = node_map[nid]
            if res["sol"]:
                sol = res["sol"]
                for i in range(len(sol)):
                    for j in range(i + 1, len(sol)):
                        assert sol[j] not in adj[sol[i]], "BOGUS SOL!"
                found_27 = sol
                nd["status"] = res["status"]
                nd["sol"] = sol
                print(f"\n  *** JACKPOT!! FOUND VERIFIED {len(sol)}-IS IN {root_id} ({nid})!! ***", flush=True)
                break
            elif res["status"] == "INFEASIBLE":
                nd["status"] = "INFEASIBLE"
                nd["nodes"] = res["nodes"]
                nd["sec"] = res["sec"]
                n_leaves_closed += 1
            else:
                print(f"  [SPLIT-ON-TIMEOUT {nid}] rem={nd['n_rem']} lp={nd.get('lp_ub',0):.3f} nodes={res['nodes']:,} ({res['sec']:.1f}s) -> splitting(8)!", flush=True)
                expand_node(nid, max_sz=8)

        if found_27 is not None:
            break
        try_dispatch()
        if time.time() - last_log >= 20.0:
            max_q = -heap[0][0] if heap else 0
            print(
                f"  [{root_id} | {time.time()-tk:5.1f}s] closed={n_leaves_closed:3d} (lp={n_lp_pruned:2d}) | "
                f"splits={n_splits:2d} | pending={len(heap):3d} (max_rem={max_q}) | active={len(in_flight):2d} | cpu={tot_cpu:.0f}s",
                flush=True,
            )
            last_log = time.time()

    def is_closed(nd):
        if nd["status"] in ("INFEASIBLE", "LP_PRUNED"):
            return True
        if nd["status"] == "SPLIT":
            return all(is_closed(ch) for ch in nd["children"])
        return False

    def count_leaves(nd):
        if nd["status"] == "SPLIT":
            return sum(count_leaves(ch) for ch in nd["children"])
        return 1

    closed = (found_27 is None) and is_closed(root_node)
    return {
        "closed": closed,
        "found_27": found_27,
        "n_leaves": count_leaves(root_node),
        "n_lp_pruned": n_lp_pruned,
        "n_splits": n_splits,
        "cpu_sec": round(tot_cpu, 2),
        "wall_sec": round(time.time() - tk, 2),
        "tree": root_node,
    }


def solve_pair_orbits_unified(pool, n_workers, open_pos, master, cliques, adj, base_g, all_lp,
                              thresh_main=358, thresh_none=352, tlim_hi=150.0, tlim_lo=110.0, window=6):
    """Rolling-window unified 16-core LPT heap across all open pair-orbits (zero tail stalls + continuous checkpointing)."""
    t_all = time.time()
    node_map = {}
    rem_map = {}
    owner_map = {}
    po_meta = {}
    heap = []
    seq = 0
    in_flight = {}
    found_27 = None
    pos_iter = iter(open_pos)
    active_pos = set()
    closed_cnt = 0
    tot_pos = len(open_pos)
    tot_cpu_all = 0.0

    def is_closed(nd):
        if nd["status"] in ("INFEASIBLE", "LP_PRUNED"):
            return True
        if nd["status"] == "SPLIT":
            return all(is_closed(ch) for ch in nd["children"])
        return False

    def count_leaves(nd):
        if nd["status"] == "SPLIT":
            return sum(count_leaves(ch) for ch in nd["children"])
        return 1

    def admit_more_pos():
        nonlocal seq
        while len(active_pos) < window or (not heap and len(in_flight) < n_workers):
            try:
                rlen, idx, pkey, fc, rem_p, ve = next(pos_iter)
            except StopIteration:
                break
            root_node = {
                "id": pkey, "n_rem": rlen, "forced": list(fc),
                "target_rem": 25, "status": "OPEN", "depth": 0,
            }
            node_map[pkey] = root_node
            rem_map[pkey] = list(rem_p)
            owner_map[pkey] = pkey
            po_meta[pkey] = {
                "idx": idx, "pair": list(fc), "n_rem": rlen, "ve": list(ve),
                "root": root_node, "open_nodes": 1, "cpu_sec": 0.0, "t0": time.time(),
                "n_lp": 0, "n_splits": 0, "nids": [pkey],
            }
            active_pos.add(pkey)
            heapq.heappush(heap, (-rlen, seq, pkey))
            seq += 1

    def expand_node(nid, max_sz=16):
        nonlocal seq
        pkey = owner_map[nid]
        meta = po_meta[pkey]
        ve = meta["ve"]
        nd = node_map[nid]
        rem_u = rem_map[nid]
        fc = nd["forced"]
        tg = nd["target_rem"]
        _, x_lp = solve_lp_sub(rem_u, fc, all_lp, ve)
        clq = pick_best_split_clique(rem_u, cliques, adj, x_lp, max_sz=max_sz)
        cset = set(clq)
        nd["status"] = "SPLIT"
        nd["split_clq"] = clq
        nd["children"] = []
        meta["n_splits"] += 1

        rem_none = [v for v in rem_u if v not in cset]
        children_specs = [(f"{nid}.none", rem_none, list(fc), tg)]
        for v in clq:
            rv = [w for w in rem_u if w != v and w not in adj[v] and w not in cset]
            if ve:
                vban = {b for a, b in ve if a == v} | {a for a, b in ve if b == v}
                if vban:
                    rv = [w for w in rv if w not in vban]
            children_specs.append((f"{nid}.v{v}", rv, list(fc) + [v], tg - 1))

        meta["open_nodes"] += len(children_specs) - 1
        del rem_map[nid]
        for cid, rv, cfc, ctg in children_specs:
            cnode = {
                "id": cid, "n_rem": len(rv), "forced": cfc, "target_rem": ctg,
                "status": "OPEN", "depth": nd["depth"] + 1,
            }
            nd["children"].append(cnode)
            node_map[cid] = cnode
            rem_map[cid] = rv
            owner_map[cid] = pkey
            meta["nids"].append(cid)
            heapq.heappush(heap, (-len(rv), seq, cid))
            seq += 1

    def mark_leaf_closed(nid):
        nonlocal closed_cnt
        pkey = owner_map[nid]
        meta = po_meta[pkey]
        meta["open_nodes"] -= 1
        rem_map.pop(nid, None)
        if meta["open_nodes"] == 0:
            assert is_closed(meta["root"]), f"Internal bug: {pkey} open_nodes=0 but not closed!"
            active_pos.discard(pkey)
            closed_cnt += 1
            wall_p = round(time.time() - meta["t0"], 2)
            nl = count_leaves(meta["root"])
            master["um_closure"]["pairs"][pkey] = {
                "idx": meta["idx"], "pair": meta["pair"], "n_rem": meta["n_rem"], "n_ve": len(meta["ve"]),
                "closed": True, "n_leaves": nl,
                "cpu_sec": round(meta["cpu_sec"], 2), "wall_sec": wall_p, "tree": meta["root"],
            }
            save_master(master)
            print(
                f"  [{closed_cnt:3d}/{tot_pos}] {pkey} (rem={meta['n_rem']}, ve={len(meta['ve'])}): "
                f"CLOSED leaves={nl} (lp={meta['n_lp']}) cpu={meta['cpu_sec']:.1f}s wall={wall_p:.1f}s "
                f"| active_PO={len(active_pos)} tot_cpu={tot_cpu_all:.0f}s tot_wall={time.time()-t_all:.0f}s",
                flush=True,
            )
            for old_id in meta["nids"]:
                node_map.pop(old_id, None)
                rem_map.pop(old_id, None)
                owner_map.pop(old_id, None)
            del po_meta[pkey]

    def try_dispatch():
        admit_more_pos()
        while len(in_flight) < n_workers:
            if not heap:
                admit_more_pos()
                if not heap:
                    break
            _, _, nid = heapq.heappop(heap)
            pkey = owner_map[nid]
            meta = po_meta[pkey]
            ve = meta["ve"]
            nd = node_map[nid]
            rem_u = rem_map[nid]
            fc = nd["forced"]
            tg = nd["target_rem"]

            if len(rem_u) < tg:
                nd["status"] = "INFEASIBLE"
                nd["nodes"] = 0; nd["sec"] = 0.0
                mark_leaf_closed(nid)
                admit_more_pos()
                continue

            lp_v, _ = solve_lp_sub(rem_u, fc, all_lp, ve)
            nd["lp_ub"] = round(len(fc) + lp_v, 5)
            if len(fc) + lp_v < 27.0 - 1e-6:
                nd["status"] = "LP_PRUNED"
                nd["nodes"] = 0; nd["sec"] = 0.0
                meta["n_lp"] += 1
                mark_leaf_closed(nid)
                admit_more_pos()
                continue

            thresh = thresh_none if tg >= 25 else thresh_main
            if len(rem_u) > thresh:
                msz = 16 if len(rem_u) >= 390 else 10
                expand_node(nid, max_sz=msz)
                continue

            mc = prune_cliques_for_rem(cliques, rem_u)
            tlim = tlim_hi if len(rem_u) >= 355 else tlim_lo
            rset = set(rem_u)
            ee_sub = [(a, b) for a, b in ve if a in rset and b in rset] if ve else []
            ar = pool.apply_async(scip_turbo_worker, ((nid, rem_u, fc, tg, mc, base_g, ee_sub, tlim),))
            in_flight[ar] = nid

    try_dispatch()
    last_log = time.time()
    while in_flight or heap or active_pos:
        try_dispatch()
        if not in_flight:
            break
        done_ars = [ar for ar in list(in_flight.keys()) if ar.ready()]
        if not done_ars:
            time.sleep(0.05)
            continue
        for ar in done_ars:
            nid = in_flight.pop(ar)
            res = ar.get()
            tot_cpu_all += res["sec"]
            pkey = owner_map[nid]
            meta = po_meta[pkey]
            meta["cpu_sec"] += res["sec"]
            nd = node_map[nid]
            if res["sol"]:
                sol = res["sol"]
                for i in range(len(sol)):
                    for j in range(i + 1, len(sol)):
                        assert sol[j] not in adj[sol[i]], "BOGUS SOL!"
                found_27 = sol
                nd["status"] = res["status"]
                nd["sol"] = sol
                master["found_ge_27"] = found_27
                save_master(master)
                print(f"\n  *** JACKPOT!! FOUND VERIFIED {len(sol)}-IS IN {pkey} ({nid})!! ***", flush=True)
                break
            elif res["status"] == "INFEASIBLE":
                nd["status"] = "INFEASIBLE"
                nd["nodes"] = res["nodes"]
                nd["sec"] = res["sec"]
                mark_leaf_closed(nid)
            else:
                print(f"  [SPLIT-ON-TIMEOUT {nid}] rem={nd['n_rem']} lp={nd.get('lp_ub',0):.3f} nodes={res['nodes']:,} ({res['sec']:.1f}s) -> splitting(8)!", flush=True)
                expand_node(nid, max_sz=8)

        if found_27 is not None:
            break
        try_dispatch()
        if time.time() - last_log >= 30.0:
            max_q = -heap[0][0] if heap else 0
            print(
                f"  [U_m PO-POOL | {time.time()-t_all:5.1f}s] POs={closed_cnt}/{tot_pos} (active={len(active_pos)}) | "
                f"pending={len(heap):3d} (max_rem={max_q}) | workers={len(in_flight):2d} | cpu={tot_cpu_all:.0f}s",
                flush=True,
            )
            last_log = time.time()
    return found_27


def load_or_init_master():
    if os.path.exists(CERT_JSON):
        with open(CERT_JSON) as f:
            return json.load(f)
    with open(STEP14_CERT) as f:
        master = json.load(f)
    master["step16_note"] = "Resumed cleanly from Step 14 verified 47/52 cert (k51..k5 closed)."
    master.setdefault("um_closure", None)
    with open(CERT_JSON, "w") as f:
        json.dump(master, f, indent=2)
    return master


def save_master(master):
    tmp = CERT_JSON + ".tmp"
    with open(tmp, "w") as f:
        json.dump(master, f, indent=2)
    os.replace(tmp, CERT_JSON)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["orbits", "um"], default="orbits")
    ap.add_argument("--start", type=int, default=4)
    ap.add_argument("--end", type=int, default=3)
    ap.add_argument("--m", type=int, default=3, help="Number of remaining orbits O_0..O_{m-1} for U_m mode")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--thresh-main", type=int, default=374)
    ap.add_argument("--thresh-none", type=int, default=360)
    args = ap.parse_args()

    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    master = load_or_init_master()

    # Soundness self-test on wit26[:6]
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    f6 = wit26[:6]
    rem6 = [v for v in range(n) if v not in f6 and all(v not in adj[u] for u in f6)]
    r_snd = scip_turbo_worker(("snd", rem6, f6, 20, prune_cliques_for_rem(cliques, rem6), base_g, [], 20.0))
    assert len(r_snd["sol"]) == 26, f"Soundness failed: {r_snd}"
    for i in range(26):
        for j in range(i + 1, 26):
            assert r_snd["sol"][j] not in adj[r_snd["sol"][i]]
    print(f"[SOUNDNESS PASS] SCIP-Turbo found 0-conflict 26-IS in {r_snd['sec']:.2f}s (nodes={r_snd['nodes']}) | Resuming from {master['total_closed_of_52']}/52!", flush=True)

    ctx = mp.get_context("spawn")
    found_27 = master.get("found_ge_27")

    if args.mode == "orbits":
        with ctx.Pool(processes=args.workers) as pool:
            for k_idx in range(args.start, args.end - 1, -1):
                if found_27 is not None:
                    break
                forb = set()
                for j in range(k_idx):
                    forb |= set(orbits[j])
                u0 = orbits[k_idx][0]
                okey = f"k{k_idx}_u{u0}"
                if okey in master["orbit_trees"] and master["orbit_trees"][okey].get("closed"):
                    print(f"Skipping already-closed orbit {okey}!", flush=True)
                    continue
                rem_root = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
                print(f"\n=====================================================================", flush=True)
                print(f"ATTACKING ORBIT {okey} (rem={len(rem_root)}, target_rem=26) via {args.workers}x1T SCIP-Turbo", flush=True)
                print(f"=====================================================================", flush=True)
                res = solve_subproblem_tree(
                    pool, args.workers, okey, rem_root, [u0], 26,
                    cliques, adj, base_g, all_lp, extra_edges=(),
                    thresh_main=args.thresh_main, thresh_none=args.thresh_none,
                )
                found_27 = res["found_27"]
                print(
                    f"==> ORBIT {okey}: {'*** 100% CLOSED INFEASIBLE ***' if res['closed'] else 'OPEN/FOUND'} "
                    f"| leaves={res['n_leaves']} (lp={res['n_lp_pruned']}, splits={res['n_splits']}) "
                    f"| cpu={res['cpu_sec']:.1f}s | wall={res['wall_sec']:.2f}s!",
                    flush=True,
                )
                master["orbit_trees"][okey] = {
                    "k": k_idx, "u0": u0, "closed": res["closed"],
                    "solver": f"SCIP_TURBO_{args.workers}x1T",
                    "n_leaves": res["n_leaves"], "n_lp_pruned": res["n_lp_pruned"], "n_splits": res["n_splits"],
                    "cpu_sec": res["cpu_sec"], "wall_sec": res["wall_sec"],
                    "tree": res["tree"],
                }
                closed_here = sorted([k for k, v in master["orbit_trees"].items() if v["closed"]])
                master["orbits_closed_here"] = closed_here
                master["total_closed_of_52"] = 45 + len(closed_here)
                master["found_ge_27"] = found_27
                master["all_52_closed_proved_26"] = (found_27 is None and master["total_closed_of_52"] == 52)
                master["total_elapsed_sec"] = round(time.time() - t0, 2)
                save_master(master)
                print(f"  [CHECKPOINT SAVED] TOTAL CLOSED: {master['total_closed_of_52']} / 52! (session={time.time()-t0:.1f}s)", flush=True)
    else:
        # U_m exact N/H symmetry-broken closure of remaining orbits O_0..O_{m-1}
        m_orbs = args.m
        # Verify all orbits >= m_orbs are already closed!
        for k in range(m_orbs, 7):
            uk = orbits[k][0]
            assert master["orbit_trees"].get(f"k{k}_u{uk}", {}).get("closed"), f"Orbit k{k}_u{uk} must be closed before U_{m_orbs}!"
        Um = sorted(u for k in range(m_orbs) for u in orbits[k])
        Um_set = set(Um)

        # Build canonical pair-orbits inside U_m under N/H
        pair_orbs = {}
        for i, u in enumerate(Um):
            for v in Um[i+1:]:
                if v in adj[u]:
                    continue
                canon = min(tuple(sorted((p[u], p[v]))) for p in perms)
                pair_orbs.setdefault(canon, []).append((u, v))
        raw = sorted(pair_orbs.keys())
        p2c = {}
        for p, lst in pair_orbs.items():
            for a, b in lst:
                p2c[(a, b)] = p; p2c[(b, a)] = p
        ro = {p: [w for w in range(n) if w != p[0] and w != p[1] and w not in adj[p[0]] and w not in adj[p[1]] and w not in Um_set] for p in raw}
        ri = {p: [w for w in range(n) if w != p[0] and w != p[1] and w not in adj[p[0]] and w not in adj[p[1]] and w in Um_set] for p in raw}

        # Optimize sequential pair-orbit ordering (greedy forward + 2-opt)
        placed = set(); order = []
        for _ in range(len(raw)):
            bp = min((p for p in raw if p not in placed),
                     key=lambda p: len(ro[p]) + sum(1 for w in ri[p] if p2c[(p[0], w)] not in placed and p2c[(p[1], w)] not in placed))
            order.append(bp); placed.add(bp)
        rng = np.random.default_rng(202616)
        def score_ord(ord_):
            rk_ = {p: i for i, p in enumerate(ord_)}
            return sum(1.055 ** (len(ro[p]) + sum(1 for w in ri[p] if rk_[p2c[(p[0], w)]] >= i and rk_[p2c[(p[1], w)]] >= i) - 360) for i, p in enumerate(ord_))
        cur_s = score_ord(order)
        for _ in range(3000):
            a = int(rng.integers(0, len(order))); b = int(rng.integers(0, len(order)))
            if a == b: continue
            order[a], order[b] = order[b], order[a]
            ns = score_ord(order)
            if ns < cur_s: cur_s = ns
            else: order[a], order[b] = order[b], order[a]

        if master.get("um_closure") is None or master["um_closure"].get("m") != m_orbs:
            master["um_closure"] = {
                "m": m_orbs,
                "order": [list(p) for p in order],
                "singles": {},
                "pairs": {},
                "all_closed": False,
            }
            save_master(master)
        else:
            order = [tuple(p) for p in master["um_closure"]["order"]]

        rk = {p: i for i, p in enumerate(order)}
        print(f"\n=====================================================================", flush=True)
        print(f"LAUNCHING EXACT U_{m_orbs} SYMMETRY-BROKEN CLOSURE ({m_orbs} singles + {len(order)} pair-orbits) ON {args.workers} CORES!", flush=True)
        print(f"=====================================================================", flush=True)

        with ctx.Pool(processes=args.workers) as pool:
            # 1. Solve all m singles (|S cap U_m| == 1)
            for k in range(m_orbs - 1, -1, -1):
                if found_27 is not None:
                    break
                u0 = orbits[k][0]
                skey = f"U{m_orbs}_single_k{k}_u{u0}"
                if master["um_closure"]["singles"].get(skey, {}).get("closed"):
                    print(f"Skipping closed single {skey}", flush=True)
                    continue
                rem_s = [w for w in range(n) if w != u0 and w not in adj[u0] and w not in Um_set]
                print(f"\n--- Solving SINGLE {skey} (rem={len(rem_s)}, target_rem=26) ---", flush=True)
                res = solve_subproblem_tree(
                    pool, args.workers, skey, rem_s, [u0], 26,
                    cliques, adj, base_g, all_lp, extra_edges=(),
                    thresh_main=args.thresh_main, thresh_none=args.thresh_none,
                )
                found_27 = res["found_27"]
                print(f"  ==> {skey}: closed={res['closed']} leaves={res['n_leaves']} cpu={res['cpu_sec']:.1f}s wall={res['wall_sec']:.1f}s", flush=True)
                master["um_closure"]["singles"][skey] = {
                    "k": k, "u0": u0, "closed": res["closed"], "n_leaves": res["n_leaves"],
                    "cpu_sec": res["cpu_sec"], "wall_sec": res["wall_sec"], "tree": res["tree"],
                }
                master["found_ge_27"] = found_27
                save_master(master)

            # 2. Solve all sequential pair-orbits in ONE unified 16-core LPT master heap!
            if found_27 is None:
                # Group open pair-orbits and solve them in descending rem order via unified LPT heap!
                open_pos = []
                for idx, p in enumerate(order):
                    pkey = f"U{m_orbs}_po{idx:03d}_{p[0]}_{p[1]}"
                    if master["um_closure"]["pairs"].get(pkey, {}).get("closed"):
                        continue
                    u, v = p
                    kept_in = [w for w in ri[p] if rk[p2c[(u, w)]] >= idx and rk[p2c[(v, w)]] >= idx]
                    rem_p = sorted(ro[p] + kept_in)
                    ve = [(a, b) for a_i, a in enumerate(kept_in) for b in kept_in[a_i+1:] if b not in adj[a] and rk[p2c[(a, b)]] < idx]
                    open_pos.append((len(rem_p), idx, pkey, [u, v], rem_p, ve))
                open_pos.sort(reverse=True)
                print(f"\n--- Solving {len(open_pos)} OPEN PAIR-ORBITS via unified {args.workers}x1T LPT rolling-window pool (max_rem={open_pos[0][0] if open_pos else 0}, min_rem={open_pos[-1][0] if open_pos else 0}) ---", flush=True)
                if open_pos:
                    found_27 = solve_pair_orbits_unified(
                        pool, args.workers, open_pos, master,
                        cliques, adj, base_g, all_lp,
                        thresh_main=args.thresh_main, thresh_none=args.thresh_none,
                    )

            if found_27 is None:
                all_s = len(master["um_closure"]["singles"]) == m_orbs and all(v["closed"] for v in master["um_closure"]["singles"].values())
                all_p = len(master["um_closure"]["pairs"]) == len(order) and all(v["closed"] for v in master["um_closure"]["pairs"].values())
                if all_s and all_p:
                    master["um_closure"]["all_closed"] = True
                    master["total_closed_of_52"] = 52
                    master["all_52_closed_proved_26"] = True
                    save_master(master)

    print(f"\n=====================================================================", flush=True)
    print(f"STEP 16 Z4 DECIDER RUN COMPLETE ({time.time()-t0:.2f}s)", flush=True)
    print(f"  TOTAL ORBITS CLOSED: {master['total_closed_of_52']} / 52", flush=True)
    print(f"  ALL 52 CLOSED => alpha(Z4_H150_152_4D) = 26 EXACT: {master['all_52_closed_proved_26']}", flush=True)
    print(f"  FOUND >= 27: {found_27 is not None}", flush=True)
    print(f"=====================================================================", flush=True)


if __name__ == "__main__":
    main()
