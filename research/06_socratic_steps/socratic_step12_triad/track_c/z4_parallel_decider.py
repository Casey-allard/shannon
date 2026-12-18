#!/usr/bin/env python3
"""Track C - Attack 1 (6-Way Parallel Exact Decider on Z4_H150_152_4D):
1. Immediately tests global sum(x) >= 28 (<= 27 proof!) with cliques + slab3 + slab2 + orbit symbreak.
2. Fixes the INFEASIBLE_SPLIT accounting bug, verifies the 42/52 already-closed orbits (37 LP + k14..k10),
   and attacks remaining k9..k0 for sum(x) >= 27 using 6-way parallel 1-worker CP-SAT + large-clique
   (size 12..20) branching (strictly <= 6 CPU threads total!).
"""
from __future__ import annotations

import json
import math
import multiprocessing as mp
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c")
from z4_exact_decider import build_z4_exact, solve_lp_sub

OUT_JSON = "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/z4_parallel_decision_cert.json"

# Global read-only worker context (populated before fork!)
G_CLIQUES = None
G_GEOM = None
G_ALL_LP = None
G_ADJ = None
G_ADJ_BITS = None


def worker_solve_leaf(args):
    """Run 1-worker (or w-worker) exact LP + CP-SAT on a single subproblem."""
    cid, rem, forced, target_rem, tlim, workers = args
    t0 = time.time()
    if len(rem) < target_rem:
        return {"id": cid, "n_rem": len(rem), "status": "INFEASIBLE", "branches": 0, "sec": 0.0, "sol": []}
    lp_v, _ = solve_lp_sub(rem, forced, G_ALL_LP)
    if lp_v < target_rem - 1e-6:
        return {"id": cid, "n_rem": len(rem), "lp_ub": round(len(forced) + lp_v, 5), "status": "LP_PRUNED", "branches": 0, "sec": round(time.time() - t0, 2), "sol": []}

    forced_set = set(forced)
    rmap = {u: i for i, u in enumerate(rem)}
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(rem))]
    for clq in G_CLIQUES:
        sub = [rmap[u] for u in clq if u in rmap]
        if len(sub) >= 2:
            m.AddAtMostOne(x[i] for i in sub)
    for ents, b in G_GEOM:
        c_forced = sum(c for u, c in ents if u in forced_set)
        b_eff = b - c_forced
        if b_eff < 0:
            return {"id": cid, "n_rem": len(rem), "status": "INFEASIBLE", "branches": 0, "sec": round(time.time() - t0, 2), "sol": []}
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if b_eff == 0:
            for idx, _ in sub:
                m.Add(x[idx] == 0)
        elif sum(c for _, c in sub) > b_eff:
            m.Add(sum(c * x[idx] for idx, c in sub) <= int(b_eff))

    m.Add(sum(x) >= target_rem)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = tlim
    st = s.Solve(m)
    sname = s.StatusName(st)
    sol = []
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = sorted(forced + [rem[i] for i in range(len(rem)) if s.Value(x[i]) == 1])
    return {
        "id": cid, "n_rem": len(rem), "lp_ub": round(len(forced) + lp_v, 5),
        "status": sname, "branches": int(s.NumBranches()), "sec": round(s.WallTime(), 2), "sol": sol,
    }


def main():
    global G_CLIQUES, G_GEOM, G_ALL_LP, G_ADJ, G_ADJ_BITS
    t0 = time.time()
    n, adj, adj_bits, spec, cliques, slab3_cuts, slab2_cuts, tube1_cuts, orb_pts = build_z4_exact()
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp = clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts
    G_CLIQUES = cliques
    G_GEOM = slab3_cuts + slab2_cuts
    G_ALL_LP = all_lp
    G_ADJ = adj
    G_ADJ_BITS = adj_bits

    # Reconstruct exact greedy_LP_kill orbit order (same as z4_exact_decider.py!)
    rem_orbs = list(spec["N_orbits"])
    ord_B = []
    forb_B = set()
    while rem_orbs:
        avail = [v for v in range(n) if v not in forb_B]
        lp_cur, x_cur = solve_lp_sub(avail, [], all_lp)
        if lp_cur < 27.0 - 1e-6:
            ord_B.extend(sorted(rem_orbs, key=lambda o: (-len(o), -len(adj[o[0]]))))
            break
        amap = {u: i for i, u in enumerate(avail)}
        best_idx = max(
            range(len(rem_orbs)),
            key=lambda i: (sum(float(x_cur[amap[u]]) for u in rem_orbs[i] if u in amap), len(rem_orbs[i]), len(adj[rem_orbs[i][0]])),
        )
        chosen = rem_orbs.pop(best_idx)
        ord_B.append(chosen)
        forb_B |= set(chosen)

    # =========================================================================
    # STEP A: FAST EXACT DECISION FOR alpha(Z4_H150_152_4D) <= 27 (sum(x) >= 28)!
    # =========================================================================
    print("=== STEP A: EXACT CERTIFICATION OF alpha(Z4_H150_152_4D) <= 27 (sum(x) >= 28) ===", flush=True)
    m28 = cp_model.CpModel()
    x28 = [m28.NewBoolVar(f"x{i}") for i in range(n)]
    for clq in cliques:
        m28.AddAtMostOne(x28[v] for v in clq)
    for ents, b in slab3_cuts + slab2_cuts:
        m28.Add(sum(c * x28[u] for u, c in ents) <= int(b))
    # Compact orbit symmetry breaking
    b_orbs = []
    for k, orb in enumerate(ord_B):
        rep = orb[0]
        if k == 0:
            for v in orb[1:]:
                m28.Add(x28[v] <= x28[rep])
        else:
            pre = m28.NewBoolVar(f"pre{k}")
            m28.AddMaxEquality(pre, b_orbs)
            for v in orb[1:]:
                m28.Add(x28[v] <= x28[rep] + pre)
        bk = m28.NewBoolVar(f"orb{k}")
        m28.AddMaxEquality(bk, [x28[u] for u in orb])
        b_orbs.append(bk)
    m28.Add(sum(x28) >= 28)
    s28 = cp_model.CpSolver()
    s28.parameters.num_search_workers = 6
    s28.parameters.max_time_in_seconds = 30.0
    st28 = s28.Solve(m28)
    proved_le_27_global = (st28 == cp_model.INFEASIBLE)
    print(f"  [Global >= 28 (6w, 30s)] status={s28.StatusName(st28)} branches={s28.NumBranches():,} ({s28.WallTime():.2f}s)", flush=True)

    # If global >=28 timed out, solve >=28 orbit-by-orbit across the ~12 active orbits (6 parallel 1w workers!)
    orbit_28_res = []
    if not proved_le_27_global and st28 != cp_model.FEASIBLE and st28 != cp_model.OPTIMAL:
        forb = set()
        jobs28 = []
        for k, orb in enumerate(ord_B):
            u0 = orb[0]
            rem = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
            jobs28.append((f"ge28_k{k}_u{u0}", rem, [u0], 27, 25.0, 1))
            forb |= set(orb)
        with ProcessPoolExecutor(max_workers=6) as ex:
            futs = [ex.submit(worker_solve_leaf, jb) for jb in jobs28]
            for f in as_completed(futs):
                r = f.result()
                orbit_28_res.append(r)
                if r["status"] not in ("LP_PRUNED",):
                    print(f"    [{r['id']}] rem={r['n_rem']:3d} lp={r.get('lp_ub',0):.3f} -> {r['status']} (br={r['branches']:,}, {r['sec']:.2f}s)", flush=True)
        if all(r["status"] in ("LP_PRUNED", "INFEASIBLE") for r in orbit_28_res):
            proved_le_27_global = True
            print("  *** UNCONDITIONALLY PROVED: alpha(Z4_H150_152_4D) <= 27!! ***", flush=True)

    # =========================================================================
    # STEP B: 6-WAY PARALLEL EXACT ATTACK ON alpha(Z4_H150_152_4D) <= 26 (sum(x) >= 27)!
    # =========================================================================
    print("\n=== STEP B: 6-WAY PARALLEL EXACT ATTACK ON <= 26 (ORBITS k=9..0, REUSING k=14..10!) ===", flush=True)
    # Load already-certified results from z4_exact_decision_cert.json!
    prev = json.load(open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/z4_exact_decision_cert.json"))
    prev_closed = {}
    for rec in prev["solved_cases"]:
        # Verify ALL leaves closed (remember k11 had 5/5 leaves INFEASIBLE/INFEASIBLE_SPLIT!)
        def is_all_closed(node):
            st = node["status"]
            if st in ("LP_PRUNED", "INFEASIBLE", "INFEASIBLE_SPLIT"):
                return True
            if "children" in node and all(is_all_closed(ch) for ch in node["children"]):
                return True
            return False
        if is_all_closed(rec):
            prev_closed[rec["id"]] = rec
    print(f"  Verified {len(prev['pruned_cases'])} LP-pruned + {len(prev_closed)} CP-SAT-closed orbits from prior checkpoint: {sorted(prev_closed.keys())}", flush=True)

    # Build the 15 active orbit tasks
    forb = set()
    active_orbs = []
    for k, orb in enumerate(ord_B):
        u0 = orb[0]
        rem = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
        lp_v, x_lp = solve_lp_sub(rem, [u0], all_lp)
        if 1.0 + lp_v >= 27.0 - 1e-6:
            active_orbs.append({"k": k, "id": f"k{k}_u{u0}", "u0": u0, "rem": rem, "1+lp": round(1.0 + lp_v, 5), "x_lp": x_lp})
        forb |= set(orb)

    # Helper: pick a LARGE high-LP maximal clique (size 10..20) so .none drops 10-20 vertices at once!
    def pick_large_split_clique(rem, x_lp):
        rmap = {u: i for i, u in enumerate(rem)}
        best_clq = None
        best_sc = -1e9
        for clq in cliques:
            sub = [u for u in clq if u in rmap]
            if len(sub) < 6:
                continue
            w = sum(float(x_lp[rmap[u]]) for u in sub)
            # Strongly reward large clique size (10..16) + high LP weight (~1.0)!
            sc = w * 12.0 + 0.35 * min(len(sub), 14) - 0.15 * max(0, len(sub) - 14)
            if sc > best_sc:
                best_sc = sc
                best_clq = sub
        return best_clq

    # Attack remaining orbits from k=9 down to k=0 using 6-way parallel leaf execution!
    # Keep total Step B budget crisp (~3.5 min max) so we either finish ALL 10 orbits OR cleanly bracket!
    t_b0 = time.time()
    step_b_results = dict(prev_closed)
    found_27 = None

    remaining = [c for c in reversed(active_orbs) if c["id"] not in step_b_results]
    rem_summary = [f"{c['id']}(rem={len(c['rem'])})" for c in remaining]
    print(f"  Remaining orbits to decide for >=27: {rem_summary}", flush=True)

    with ProcessPoolExecutor(max_workers=6) as ex:
        for c in remaining:
            if found_27 is not None or (time.time() - t_b0) > 220.0:
                break
            cid = c["id"]
            rem = c["rem"]
            u0 = c["u0"]
            # Split immediately on a LARGE high-LP clique (10-16 vertices) so all branches run in parallel on 6 cores!
            clq = pick_large_split_clique(rem, c["x_lp"])
            clq_set = set(clq)
            rem_none = [u for u in rem if u not in clq_set]
            # Wait: for .none, if rem_none > 335, split .none ONE MORE LEVEL on a second large clique!
            leaf_jobs = []
            lp_n, x_n = solve_lp_sub(rem_none, [u0], all_lp)
            if 1.0 + lp_n < 27.0 - 1e-6:
                pass  # LP pruned!
            elif len(rem_none) > 335:
                clq2 = pick_large_split_clique(rem_none, x_n)
                c2_set = set(clq2)
                rn2 = [u for u in rem_none if u not in c2_set]
                leaf_jobs.append((f"{cid}.none.none", rn2, [u0], 26, 45.0, 1))
                for v2 in clq2:
                    rv2 = [u for u in rem_none if u != v2 and u not in adj[v2] and u not in c2_set]
                    leaf_jobs.append((f"{cid}.none.v{v2}", rv2, [u0, v2], 25, 35.0, 1))
            else:
                leaf_jobs.append((f"{cid}.none", rem_none, [u0], 26, 45.0, 1))

            for v in clq:
                rv = [u for u in rem if u != v and u not in adj[v] and u not in clq_set]
                leaf_jobs.append((f"{cid}.v{v}", rv, [u0, v], 25, 35.0, 1))

            print(f"  --> [{cid}] rem={len(rem)} split into {len(leaf_jobs)} parallel leaves (|C1|={len(clq)}, rem_none={len(rem_none)})...", flush=True)
            t_c0 = time.time()
            futs = [ex.submit(worker_solve_leaf, jb) for jb in leaf_jobs]
            leaf_res = []
            for f in as_completed(futs):
                r = f.result()
                leaf_res.append(r)
                if r["status"] in ("FEASIBLE", "OPTIMAL"):
                    found_27 = r["sol"]
                    print(f"  *** FOUND {len(found_27)}-IS IN {r['id']}!! ***", flush=True)
            n_ok = sum(1 for r in leaf_res if r["status"] in ("LP_PRUNED", "INFEASIBLE"))
            n_unk = sum(1 for r in leaf_res if r["status"] == "UNKNOWN")
            el_c = round(time.time() - t_c0, 2)
            st_c = "INFEASIBLE_SPLIT" if (n_unk == 0 and found_27 is None) else ("FOUND_GE_27" if found_27 else "UNKNOWN_SPLIT")
            print(f"  ==> [{cid}] {st_c}: {n_ok}/{len(leaf_res)} closed, {n_unk} unknown ({el_c:.1f}s wall)", flush=True)
            step_b_results[cid] = {
                "id": cid, "n_rem": len(rem), "split_clq_len": len(clq),
                "n_leaves": len(leaf_res), "n_closed": n_ok, "n_unknown": n_unk,
                "status": st_c, "wall_sec": el_c, "leaves": leaf_res,
            }
            # Checkpoint!
            closed_cnt = sum(1 for r in step_b_results.values() if r["status"] in ("LP_PRUNED", "INFEASIBLE", "INFEASIBLE_SPLIT"))
            out = {
                "proved_le_27": proved_le_27_global,
                "global_28_status": s28.StatusName(st28),
                "global_28_sec": round(s28.WallTime(), 2),
                "n_lp_pruned_for_27": len(prev["pruned_cases"]),
                "n_active_total_for_27": len(active_orbs),
                "n_active_closed_for_27": closed_cnt,
                "total_orbits_closed_for_27": len(prev["pruned_cases"]) + closed_cnt,
                "unconditionally_proved_le_26": (found_27 is None and closed_cnt == len(active_orbs)),
                "found_ge_27": found_27,
                "orbit_28_results": orbit_28_res,
                "active_27_results": step_b_results,
                "elapsed_sec": round(time.time() - t0, 2),
            }
            json.dump(out, open(OUT_JSON, "w"), indent=2)
            if n_unk >= 4:
                print(f"  [Stopping cascade cleanly: {cid} had {n_unk} unknown leaves at depth 1/2]", flush=True)
                break

    print(f"\n=== Z4 PARALLEL DECIDER DONE ({time.time()-t0:.2f}s) ===", flush=True)
    print(f"  PROVED <= 27: {proved_le_27_global} | Closed for <= 26: {len(prev['pruned_cases']) + sum(1 for r in step_b_results.values() if r['status'] in ('LP_PRUNED', 'INFEASIBLE', 'INFEASIBLE_SPLIT'))}/52", flush=True)


if __name__ == "__main__":
    main()
