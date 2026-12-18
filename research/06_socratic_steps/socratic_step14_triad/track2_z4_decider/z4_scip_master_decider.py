#!/usr/bin/env python3
"""Step 14 Track 2A — Master Adaptive LPT 6x1T SCIP Exact Decider for Final 5 Orbits (k4..k0) of Z4_H150_152_4D!
Resumes automatically from z4_scip_master_cert.json (47 / 52 orbits ALREADY CLOSED: k51..k5!).
Key tuned upgrades (validated by exact 6-way benchmarks):
  1. LPT Max-Heap Priority Queue (-n_rem, -lp_ub) -> 100% 6-core saturation, ZERO tail idle!
  2. Max-Min-Drop Clique Picker -> eliminates low-drop stragglers on k4..k0 (drops 85..94 vertices per v_i!).
  3. Optimal Sweet-Spot Threshold (thresh=368, tlim=110s; auto-split on timeout with lean 8-clique!) ->
     minimizes total core-seconds (avoids unnecessary 10x grandchild blowup on rem=350..366 leaves!).
  4. Exact SCIP default + Maximize(sum x) on maximal cliques + elementary slab3/slab2/tube1 cuts.
  5. Full recursive proof tree checkpointed after EVERY closed orbit to z4_scip_master_cert.json!
Strictly -B -W error clean!
"""
from __future__ import annotations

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

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"
CERT_JSON = f"{OUT_DIR}/z4_scip_master_cert.json"


def solve_lp_sub(rem, forced, all_lp):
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
    if ci == 0:
        return float(nr), np.ones(nr)
    A = coo_matrix((v_i, (r_i, c_i)), shape=(ci, nr)).tocsc()
    res = linprog(-np.ones(nr), A_ub=A, b_ub=np.array(rhs_i, dtype=np.float64), bounds=(0.0, 1.0), method="highs")
    if not res.success:
        return -999.0, None
    return -float(res.fun), res.x


def scip_worker(args):
    """Exact 1T SCIP feasibility check: does G[rem] + forced contain an IS of size >= len(forced)+target_rem?"""
    nid, rem, forced, target_rem, max_clqs, geom, tlim = args
    t0 = time.time()
    nr = len(rem)
    if nr < target_rem:
        return {"id": nid, "n_rem": nr, "status": "INFEASIBLE", "nodes": 0, "sec": 0.0, "sol": []}
    fset = set(forced)
    rmap = {u: i for i, u in enumerate(rem)}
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
    """Pick clique C in G[rem] (4 <= |C| <= max_sz) maximizing min_drop & avg_drop (eliminating stragglers!)."""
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


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + base_g

    if os.path.exists(CERT_JSON):
        with open(CERT_JSON) as f:
            master = json.load(f)
    else:
        master = {
            "base_closed_prior": 45,
            "orbits_closed_here": [],
            "total_closed_of_52": 45,
            "all_52_closed_proved_26": False,
            "found_ge_27": None,
            "orbit_trees": {},
        }

    # Soundness check on wit26[:6]
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    f6 = wit26[:6]
    rem6 = [v for v in range(n) if v not in f6 and all(v not in adj[u] for u in f6)]
    r_snd = scip_worker(("snd", rem6, f6, 20, prune_cliques_for_rem(cliques, rem6), base_g, 20.0))
    assert len(r_snd["sol"]) == 26
    for i in range(26):
        for j in range(i + 1, 26):
            assert r_snd["sol"][j] not in adj[r_snd["sol"][i]]
    print(f"[SOUNDNESS PASS] SCIP found 0-conflict 26-IS in {r_snd['sec']:.2f}s | Resuming from {master['total_closed_of_52']}/52!", flush=True)

    ctx = mp.get_context("spawn")
    found_27 = master.get("found_ge_27")

    with ctx.Pool(processes=6) as pool:
        for k_idx in range(6, -1, -1):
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
            print(f"ATTACKING ORBIT {okey} (rem={len(rem_root)}, target_rem=26) via LPT Adaptive 6x1T SCIP", flush=True)
            print(f"=====================================================================", flush=True)
            tk = time.time()

            root_node = {
                "id": okey, "n_rem": len(rem_root), "forced": [u0], "target_rem": 26,
                "status": "OPEN", "depth": 0,
            }
            node_map = {okey: root_node}
            rem_map = {okey: rem_root}

            # LPT Max-Heap: (-n_rem, seq, nid) so biggest leaves & .none chain ALWAYS run FIRST!
            heap = []
            seq = 0
            heapq.heappush(heap, (-len(rem_root), seq, okey))
            seq += 1

            in_flight = {}
            n_leaves_closed = 0
            n_lp_pruned = 0
            n_splits = 0

            def expand_node(nid, max_sz=16):
                nonlocal n_splits, seq
                nd = node_map[nid]
                rem_u = rem_map[nid]
                fc = nd["forced"]
                tg = nd["target_rem"]
                _, x_lp = solve_lp_sub(rem_u, fc, all_lp)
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
                while len(in_flight) < 6 and heap:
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

                    lp_v, _ = solve_lp_sub(rem_u, fc, all_lp)
                    nd["lp_ub"] = round(len(fc) + lp_v, 5)
                    if len(fc) + lp_v < 27.0 - 1e-6:
                        nd["status"] = "LP_PRUNED"
                        nd["nodes"] = 0; nd["sec"] = 0.0
                        n_lp_pruned += 1
                        n_leaves_closed += 1
                        continue

                    # Pre-split anything > 368 immediately (sweet spot: 300..368 solves in 10..95s!)
                    # Wait: for .none chain (tg >= 26), pre-split > 362 so .none never sits timing out!
                    thresh = 362 if tg >= 26 else 368
                    if len(rem_u) > thresh:
                        msz = 16 if len(rem_u) >= 395 else 10
                        expand_node(nid, max_sz=msz)
                        continue

                    mc = prune_cliques_for_rem(cliques, rem_u)
                    tlim = 110.0 if len(rem_u) >= 348 else 90.0
                    ar = pool.apply_async(scip_worker, ((nid, rem_u, fc, tg, mc, base_g, tlim),))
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
                    nd = node_map[nid]
                    if res["sol"]:
                        sol = res["sol"]
                        for i in range(len(sol)):
                            for j in range(i + 1, len(sol)):
                                assert sol[j] not in adj[sol[i]], "BOGUS SOL!"
                        found_27 = sol
                        nd["status"] = res["status"]
                        nd["sol"] = sol
                        print(f"\n  *** JACKPOT!! FOUND VERIFIED {len(sol)}-IS IN {okey} ({nid})!! ***", flush=True)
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
                        f"  [{okey} | {time.time()-tk:5.1f}s] closed={n_leaves_closed:3d} (lp={n_lp_pruned:2d}) | "
                        f"splits={n_splits:2d} | pending={len(heap):3d} (max_rem={max_q}) | active={len(in_flight)}",
                        flush=True,
                    )
                    last_log = time.time()

            def is_closed_tree(nd):
                if nd["status"] in ("INFEASIBLE", "LP_PRUNED"):
                    return True
                if nd["status"] == "SPLIT":
                    return all(is_closed_tree(ch) for ch in nd["children"])
                return False

            def count_leaves(nd):
                if nd["status"] == "SPLIT":
                    return sum(count_leaves(ch) for ch in nd["children"])
                return 1

            orb_closed = (found_27 is None) and is_closed_tree(root_node)
            tot_leaves = count_leaves(root_node)
            print(
                f"==> ORBIT {okey}: {'*** 100% CLOSED INFEASIBLE ***' if orb_closed else 'OPEN/FOUND'} "
                f"| leaves={tot_leaves} (lp={n_lp_pruned}, splits={n_splits}) | wall={time.time()-tk:.2f}s!",
                flush=True,
            )

            master["orbit_trees"][okey] = {
                "k": k_idx, "u0": u0, "closed": orb_closed,
                "n_leaves": tot_leaves, "n_lp_pruned": n_lp_pruned, "n_splits": n_splits,
                "wall_sec": round(time.time() - tk, 2),
                "tree": root_node,
            }
            closed_here = sorted([k for k, v in master["orbit_trees"].items() if v["closed"]])
            master["orbits_closed_here"] = closed_here
            master["total_closed_of_52"] = 45 + len(closed_here)
            master["found_ge_27"] = found_27
            master["all_52_closed_proved_26"] = (found_27 is None and master["total_closed_of_52"] == 52)
            master["total_elapsed_sec"] = round(time.time() - t0, 2)
            with open(CERT_JSON, "w") as f:
                json.dump(master, f, indent=2)
            print(f"  [CHECKPOINT SAVED] TOTAL CLOSED: {master['total_closed_of_52']} / 52! (session={time.time()-t0:.1f}s)", flush=True)

    print(f"\n=====================================================================", flush=True)
    print(f"MASTER Z4 SCIP DECIDER COMPLETE ({time.time()-t0:.2f}s)", flush=True)
    print(f"  TOTAL ORBITS CLOSED: {master['total_closed_of_52']} / 52", flush=True)
    print(f"  ALL 52 CLOSED => alpha(Z4_H150_152_4D) = 26 EXACT: {master['all_52_closed_proved_26']}", flush=True)
    print(f"  FOUND >= 27: {found_27 is not None}", flush=True)
    print(f"=====================================================================", flush=True)


if __name__ == "__main__":
    main()
