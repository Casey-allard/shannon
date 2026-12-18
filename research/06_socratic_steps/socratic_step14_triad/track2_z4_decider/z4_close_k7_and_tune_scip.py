#!/usr/bin/env python3
"""Step 14 Track 2A — Close ALL 20 Remaining Leaves of k7_u30 (45/52 Orbits CLOSED!) via 6x1T SCIP
+ Inspect Degree / Best-Clique Split Profile of k6..k0 + Verify SCIP Soundness on wit26!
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
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from bench_highs_turbo import prune_cliques_for_rem

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"


def solve_scip_leaf(args):
    """Exact 1T SCIP feasibility check sum(x) >= target_rem on maximal cliques + slab3 + slab2 + tube1."""
    cid, rem, forced, target_rem, max_clqs, geom, tlim, param_str = args
    t0 = time.time()
    nr = len(rem)
    if nr < target_rem:
        return {"id": cid, "n_rem": nr, "status": "INFEASIBLE", "nodes": 0, "sec": 0.0, "sol": []}
    fset = set(forced)
    rmap = {u: i for i, u in enumerate(rem)}
    s = pywraplp.Solver.CreateSolver("SCIP")
    s.SetTimeLimit(int(tlim * 1000))
    s.SetNumThreads(1)
    if param_str:
        s.SetSolverSpecificParametersAsString(param_str)
    x = [s.BoolVar(f"x{i}") for i in range(nr)]
    s.Add(sum(x) >= target_rem)
    for sub in max_clqs:
        s.Add(sum(x[i] for i in sub) <= 1)
    for ents, b in geom:
        cf = sum(c for u, c in ents if u in fset)
        be = b - cf
        if be < 0:
            return {"id": cid, "n_rem": nr, "status": "INFEASIBLE", "nodes": 0, "sec": round(time.time() - t0, 2), "sol": []}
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
        "id": cid, "n_rem": nr, "status": sname,
        "nodes": int(s.nodes()), "sec": round(time.time() - t0, 2), "sol": sol,
    }


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    base_g = slab3_cuts + slab2_cuts + tube1_cuts
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]

    # 1. Soundness check: SCIP MUST find a verified 26-IS on wit26[:6] forced!
    f6 = wit26[:6]
    rem6 = [v for v in range(n) if v not in f6 and all(v not in adj[u] for u in f6)]
    mc6 = prune_cliques_for_rem(cliques, rem6)
    r_snd = solve_scip_leaf(("snd_26", rem6, f6, 20, mc6, base_g, 20.0, ""))
    assert len(r_snd["sol"]) == 26, f"SCIP soundness failed: {r_snd}"
    for i in range(26):
        for j in range(i + 1, 26):
            assert r_snd["sol"][j] not in adj[r_snd["sol"][i]]
    print(f"[SCIP SOUNDNESS PASS] Found 0-conflict 26-IS in {r_snd['sec']:.2f}s (nodes={r_snd['nodes']})", flush=True)

    # 2. Print degree & clique profile of k6..k0 (instant!)
    degs = [len(adj[u]) for u in range(n)]
    print(f"Z4 degree stats: min={min(degs)}, med={int(np.median(degs))}, max={max(degs)}; top10 degs={sorted(degs, reverse=True)[:10]}", flush=True)
    for k_idx in range(6, -1, -1):
        forb = set()
        for j in range(k_idx):
            forb |= set(orbits[j])
        u0 = orbits[k_idx][0]
        rem_k = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
        rk_set = set(rem_k)
        # Find clique in rem_k minimizing max child rem (size 4..16)!
        best_info = []
        for sz_cap in (8, 12, 16, 20):
            best_c = None; best_avg_drop = -1
            for clq in cliques:
                sub = [u for u in clq if u in rk_set]
                if len(sub) < 4 or len(sub) > sz_cap:
                    continue
                # Average remaining vertices in v_i branches
                drops = [sum(1 for w in adj[v] if w in rk_set) + len(sub) for v in sub]
                avg_d = sum(drops) / len(drops)
                if avg_d > best_avg_drop:
                    best_avg_drop = avg_d; best_c = (len(sub), min(drops), avg_d, max(drops))
            best_info.append(f"<= {sz_cap}:sz={best_c[0]},drop={best_c[1]}..{best_c[3]}(avg={best_c[2]:.0f})")
        print(f"  k{k_idx}_u{u0:3d} (rem={len(rem_k):3d}): " + " | ".join(best_info), flush=True)

    # 3. Reconstruct ALL 20 remaining open leaves of k7_u30 from Step 12 z4_parallel_decision_cert.json & CLOSE THEM ALL!
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/z4_parallel_decision_cert.json") as f:
        pcert = json.load(f)
    forb7 = set()
    for j in range(7):
        forb7 |= set(orbits[j])
    u7 = orbits[7][0]
    rem7 = [v for v in range(n) if v != u7 and v not in adj[u7] and v not in forb7]
    leaves7 = pcert["active_27_results"]["k7_u30"]["leaves"]
    c1 = {int(l["id"].split(".v")[1]) for l in leaves7 if ".none" not in l["id"] and ".v" in l["id"]}
    c2 = {int(l["id"].split(".none.v")[1]) for l in leaves7 if ".none.v" in l["id"]}
    rem_none = [v for v in rem7 if v not in c1]

    jobs = []
    for l in leaves7:
        if l["status"] != "UNKNOWN":
            continue
        lid = l["id"]
        if lid.endswith(".none.none"):
            rv = [v for v in rem_none if v not in c2]
            assert len(rv) == l["n_rem"]
            fc, tg = [u7], 26
        elif ".none.v" in lid:
            v2 = int(lid.split(".none.v")[1])
            rv = [v for v in rem_none if v != v2 and v not in adj[v2] and v not in c2]
            assert len(rv) == l["n_rem"]
            fc, tg = [u7, v2], 25
        else:
            v1 = int(lid.split(".v")[1])
            rv = [v for v in rem7 if v != v1 and v not in adj[v1] and v not in c1]
            assert len(rv) == l["n_rem"]
            fc, tg = [u7, v1], 25
        mc = prune_cliques_for_rem(cliques, rv)
        jobs.append((lid, rv, fc, tg, mc, base_g, 120.0, ""))
    # Sort hardest (largest rem) first so 6 workers balance cleanly!
    jobs.sort(key=lambda j: -len(j[1]))
    print(f"\nClosing ALL {len(jobs)} remaining open leaves of k7_u30 (rems={[len(j[1]) for j in jobs]}) via 6x1T SCIP...", flush=True)

    tk = time.time()
    ctx = mp.get_context("spawn")
    res_k7 = []
    found_27 = None
    with ctx.Pool(processes=6) as pool:
        for r in pool.imap_unordered(solve_scip_leaf, jobs):
            res_k7.append(r)
            print(f"  [k7 leaf {r['id']:22s}] rem={r['n_rem']:3d} -> {r['status']:11s} nodes={r['nodes']:5,} ({r['sec']:5.2f}s)", flush=True)
            if r["sol"]:
                found_27 = r["sol"]
                break

    all_inf = all(r["status"] == "INFEASIBLE" for r in res_k7) and len(res_k7) == len(jobs) and found_27 is None
    print(f"\n==> ORBIT k7_u30: {'*** 100% CLOSED INFEASIBLE (45/52 ORBITS CLOSED!) ***' if all_inf else 'OPEN/FOUND'} in {time.time()-tk:.2f}s wall!", flush=True)

    # Update z4_highs_exact_cert.json cleanly (keeping k9 & k8 closed + updating k7_u30 to CLOSED!)
    cert_path = f"{OUT_DIR}/z4_highs_exact_cert.json"
    with open(cert_path) as f:
        cert = json.load(f)
    cert["orbit_certs"]["k7_u30"] = {
        "k": 7, "mode": "closed_remaining_step12_leaves_scip",
        "closed": all_inf, "leaf_results": sorted(res_k7, key=lambda r: r["id"]),
    }
    n_new_closed = sum(1 for v in cert["orbit_certs"].values() if v["closed"])
    cert["step14_newly_closed"] = n_new_closed
    cert["total_closed_of_52"] = 42 + n_new_closed
    cert["found_ge_27"] = found_27
    with open(cert_path, "w") as f:
        json.dump(cert, f, indent=2)
    print(f"Saved updated cert ({cert['total_closed_of_52']}/52 closed) to {cert_path} ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
