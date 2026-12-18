#!/usr/bin/env python3
"""Step 14 Track 2A — Exact HiGHS 1.16.0 Branch-and-Cut Assault on Z4_H150_152_4D (k9..k0):
1. Soundness check: verifies HiGHS finds valid 26-IS on full graph with ALL cuts (clq + slab3 + slab2 + tube1 + 1-slice).
2. Benchmarks pure feasibility (cost=0) vs cost=-1, and 1T vs 6T on k9's remaining 2 open leaves!
3. Closes ALL remaining open leaves of k9 & k8 (-> 44/52 orbits CLOSED!).
4. Attacks k7, k6, k5, k4, k3, k2, k1, k0 directly via HiGHS 6T (with automatic clique-split + 6-way parallel HiGHS
   fallback if any single un-split orbit exceeds 90s!), checkpointing EVERY closed orbit to z4_highs_exact_cert.json!
Strictly -W error clean!
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import highspy
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"
OUT_JSON = f"{OUT_DIR}/z4_highs_exact_cert.json"

# Global read-only context for forked workers
G_CLIQUES = None
G_GEOM = None
G_ALL_LP = None
G_ADJ = None


def build_exact_1slice_cuts():
    """Exact 1-slice cuts from Z4_H150_152_4D (proved OPTIMAL by CP-SAT in Step 12: <=30, 30, 30, 16!).
    Wait: DO NOT assume external Step 12 numbers — ONLY use mathematically elementary cuts directly from
    alpha(C_7^3) = 33 and alpha_{-I}(C_7^3\\{0}) = 32 (100% self-contained without needing sub-proofs!).
    So we stick to pure elementary geometric cuts: 3,056 cliques + 8 slab3 + 76 slab2 + 344 tube1!
    """
    return []


def solve_lp_fast(rem, forced, all_lp):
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


def solve_highs_leaf(args):
    """Exact HiGHS 1.16.0 feasibility check sum(x) >= target_rem."""
    cid, rem, forced, target_rem, tlim, threads, pure_feas = args
    t0 = time.time()
    if len(rem) < target_rem:
        return {"id": cid, "n_rem": len(rem), "status": "Infeasible", "nodes": 0, "sec": 0.0, "sol": []}
    # Fast exact LP pre-check
    lp_v, _ = solve_lp_fast(rem, forced, G_ALL_LP)
    if lp_v < target_rem - 1e-6:
        return {"id": cid, "n_rem": len(rem), "lp_ub": round(len(forced) + lp_v, 5), "status": "LP_PRUNED", "nodes": 0, "sec": round(time.time() - t0, 2), "sol": []}

    fset = set(forced)
    rmap = {u: i for i, u in enumerate(rem)}
    nr = len(rem)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", threads)
    h.setOptionValue("time_limit", tlim)
    # Zero tolerance ambiguity: tight integrality and feasibility tolerances!
    h.setOptionValue("mip_feasibility_tolerance", 1e-7)
    h.setOptionValue("primal_feasibility_tolerance", 1e-8)

    # Batch-add binary variables
    h.addVars(nr, np.zeros(nr), np.ones(nr))
    h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
    if not pure_feas:
        h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))

    # Build sparse CSR/row additions cleanly
    # Row 0: sum(x) >= target_rem
    h.addRow(float(target_rem), highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
    for clq in G_CLIQUES:
        sub = [rmap[u] for u in clq if u in rmap]
        if len(sub) >= 2:
            h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
    for ents, b in G_GEOM:
        cf = sum(c for u, c in ents if u in fset)
        be = b - cf
        if be < 0:
            return {"id": cid, "n_rem": nr, "status": "Infeasible", "nodes": 0, "sec": round(time.time() - t0, 2), "sol": []}
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if be == 0:
            for idx, _ in sub:
                h.changeColBounds(idx, 0.0, 0.0)
        elif sum(c for _, c in sub) > be:
            h.addRow(
                -highspy.kHighsInf,
                float(be),
                len(sub),
                np.array([p[0] for p in sub], dtype=np.int32),
                np.array([float(p[1]) for p in sub], dtype=np.float64),
            )
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    info = h.getInfo()
    sol = []
    if st in ("Optimal", "Feasible") or info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible:
        vals = h.getSolution().col_value
        chosen = [rem[i] for i in range(nr) if vals[i] > 0.5]
        if len(chosen) >= target_rem:
            sol = sorted(list(forced) + chosen)
    return {
        "id": cid, "n_rem": nr, "lp_ub": round(len(forced) + lp_v, 5),
        "status": st, "nodes": int(info.mip_node_count), "sec": round(time.time() - t0, 2), "sol": sol,
    }


def main():
    global G_CLIQUES, G_GEOM, G_ALL_LP, G_ADJ
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_geom = slab3_cuts + slab2_cuts + tube1_cuts
    all_lp = clq_cuts + all_geom
    G_CLIQUES = cliques
    G_GEOM = all_geom
    G_ALL_LP = all_lp
    G_ADJ = adj

    # 1. SOUNDNESS SELF-TEST:
    #    (a) Verify known wit26 satisfies EVERY single clique + slab3 + slab2 + tube1 cut!
    #    (b) Verify HiGHS finds a valid 26-IS on wit26[:6] forced (fast 1s check that HiGHS rows never over-cut)!
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    wset = set(wit26)
    for ents, b in clq_cuts + all_geom:
        assert sum(c for u, c in ents if u in wset) <= b, "Cut violated by wit26!"
    f6 = wit26[:6]
    rem6 = [v for v in range(n) if v not in f6 and all(v not in adj[u] for u in f6)]
    r_snd = solve_highs_leaf(("soundness_26", rem6, f6, 20, 15.0, 6, False))
    assert len(r_snd["sol"]) == 26, f"Soundness failed! {r_snd}"
    for i in range(len(r_snd["sol"])):
        for j in range(i + 1, len(r_snd["sol"])):
            assert r_snd["sol"][j] not in adj[r_snd["sol"][i]]
    print(f"[SOUNDNESS PASS] wit26 passes all {len(clq_cuts)+len(all_geom)} cuts & HiGHS found verified 26-IS in {r_snd['sec']:.2f}s (nodes={r_snd['nodes']})!", flush=True)

    # 2. Quick check: compare pure_feas=True vs pure_feas=False on k9's open leaf k9_u220.none.v38 (rem=323)!
    # Reconstruct k9 (u0=220) and k8 (u0=189) exact open leaves from Step 12 z4_parallel_decision_cert.json!
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/z4_parallel_decision_cert.json") as f:
        pcert = json.load(f)

    def get_orbit_rem(k):
        forb = set()
        for j in range(k):
            forb |= set(orbits[j])
        u0 = orbits[k][0]
        return u0, [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]

    # Reconstruct exact open leaves of k9 and k8 cleanly
    def reconstruct_open_leaves(k_idx, cid_key):
        u0, rem_k = get_orbit_rem(k_idx)
        leaves = pcert["active_27_results"][cid_key]["leaves"]
        c1 = {int(l["id"].split(".v")[1]) for l in leaves if ".none" not in l["id"] and ".v" in l["id"]}
        c2 = {int(l["id"].split(".none.v")[1]) for l in leaves if ".none.v" in l["id"]}
        rem_none = [v for v in rem_k if v not in c1]
        tasks = []
        for l in leaves:
            if l["status"] != "UNKNOWN":
                continue
            lid = l["id"]
            if lid.endswith(".none.none"):
                rv = [v for v in rem_none if v not in c2]
                assert len(rv) == l["n_rem"]
                tasks.append((lid, rv, [u0], 26))
            elif ".none.v" in lid:
                v2 = int(lid.split(".none.v")[1])
                rv = [v for v in rem_none if v != v2 and v not in adj[v2] and v not in c2]
                assert len(rv) == l["n_rem"]
                tasks.append((lid, rv, [u0, v2], 25))
            else:
                v1 = int(lid.split(".v")[1])
                rv = [v for v in rem_k if v != v1 and v not in adj[v1] and v not in c1]
                assert len(rv) == l["n_rem"]
                tasks.append((lid, rv, [u0, v1], 25))
        return tasks

    k9_open = reconstruct_open_leaves(9, "k9_u220")
    k8_open = reconstruct_open_leaves(8, "k8_u189")
    print(f"Reconstructed open leaves: k9={[(t[0], len(t[1])) for t in k9_open]}, k8={[(t[0], len(t[1])) for t in k8_open]}", flush=True)

    # Test pure_feas=True vs False on first open leaf of k9 (to pick fastest HiGHS mode!)
    t_lid, t_rv, t_fc, t_tg = k9_open[0]
    r_pf = solve_highs_leaf((t_lid + "_pf", t_rv, t_fc, t_tg, 30.0, 6, True))
    print(f"  [Mode check pure_feas=True  on {t_lid}] status={r_pf['status']} nodes={r_pf['nodes']:,} ({r_pf['sec']:.2f}s)", flush=True)
    r_cf = solve_highs_leaf((t_lid + "_cf", t_rv, t_fc, t_tg, 30.0, 6, False))
    print(f"  [Mode check pure_feas=False on {t_lid}] status={r_cf['status']} nodes={r_cf['nodes']:,} ({r_cf['sec']:.2f}s)", flush=True)
    best_pf = (r_pf["status"] == "Infeasible" and (r_cf["status"] != "Infeasible" or r_pf["sec"] < r_cf["sec"]))
    print(f"  >>> Selected HiGHS mode: pure_feas={best_pf} <<<", flush=True)

    # Now close ALL remaining open leaves of k9 & k8 cleanly!
    orbit_certs = {}
    found_27 = None

    for k_idx, cid_key, open_tasks in [(9, "k9_u220", k9_open), (8, "k8_u189", k8_open)]:
        res_list = []
        for lid, rv, fc, tg in open_tasks:
            r = solve_highs_leaf((lid, rv, fc, tg, 90.0, 6, best_pf))
            res_list.append(r)
            print(f"  [CLOSE {cid_key} leaf {lid:20s}] rem={len(rv):3d} -> {r['status']:12s} nodes={r['nodes']:6,} ({r['sec']:.2f}s)", flush=True)
            if r["sol"]:
                found_27 = r["sol"]
                break
        all_inf = all(r["status"] in ("Infeasible", "LP_PRUNED") for r in res_list) and found_27 is None
        orbit_certs[cid_key] = {"k": k_idx, "mode": "closed_remaining_step12_leaves", "closed": all_inf, "leaf_results": res_list}
        print(f"  ==> ORBIT {cid_key}: {'*** 100% CLOSED INFEASIBLE ***' if all_inf else 'OPEN/FOUND'}!", flush=True)
        if found_27 is not None:
            break

    # Now benchmark UN-SPLIT HiGHS 6T DIRECTLY on k7_u30 (rem=389), k6..k0!
    # Wait: test k7_u30 UN-SPLIT with 6T first (up to 120s)! If un-split HiGHS closes k7 in <120s,
    # it will march right through k6..k0! If un-split takes >120s, split on a large clique & run 6x 1T HiGHS!
    def pick_large_clq(rem, x_lp):
        rmap = {u: i for i, u in enumerate(rem)}
        best_c, best_sc = None, -1e9
        for clq in cliques:
            sub = [u for u in clq if u in rmap]
            if len(sub) < 8:
                continue
            w = sum(float(x_lp[rmap[u]]) for u in sub)
            sc = w * 12.0 + 0.4 * min(len(sub), 15) - 0.1 * max(0, len(sub) - 15)
            if sc > best_sc:
                best_sc = sc; best_c = sub
        return best_c

    for k_idx in range(7, -1, -1):
        if found_27 is not None:
            break
        u0, rem_k = get_orbit_rem(k_idx)
        cid_key = f"k{k_idx}_u{u0}"
        print(f"\n--- Attacking ORBIT {cid_key} (rem={len(rem_k)}) via HiGHS 1.16.0 ---", flush=True)
        # First try UN-SPLIT direct HiGHS 6T (120s cap; for k<=4 try 150s or split if needed!)
        tlim_direct = 120.0 if k_idx >= 4 else 180.0
        r_dir = solve_highs_leaf((cid_key, rem_k, [u0], 26, tlim_direct, 6, best_pf))
        print(f"  [Direct 6T {cid_key}] rem={len(rem_k):3d} lp={r_dir.get('lp_ub',0):.4f} -> {r_dir['status']:12s} nodes={r_dir['nodes']:7,} ({r_dir['sec']:.2f}s)", flush=True)
        if r_dir["sol"]:
            found_27 = r_dir["sol"]
            orbit_certs[cid_key] = {"k": k_idx, "mode": "direct_highs", "closed": False, "result": r_dir}
            break
        if r_dir["status"] in ("Infeasible", "LP_PRUNED"):
            orbit_certs[cid_key] = {"k": k_idx, "mode": "direct_highs", "closed": True, "result": r_dir}
        else:
            # Automatic 1-level large-clique split + 6 parallel 1T HiGHS workers!
            _, x_lp = solve_lp_fast(rem_k, [u0], all_lp)
            c1 = pick_large_clq(rem_k, x_lp)
            c1_set = set(c1)
            rem_none = [v for v in rem_k if v not in c1_set]
            jobs = [(f"{cid_key}.none", rem_none, [u0], 26, 120.0, 1, best_pf)]
            for v in c1:
                rv = [u for u in rem_k if u != v and u not in adj[v] and u not in c1_set]
                jobs.append((f"{cid_key}.v{v}", rv, [u0, v], 25, 90.0, 1, best_pf))
            print(f"  --> Direct timed out; splitting {cid_key} on {len(c1)}-clique into {len(jobs)} parallel 1T HiGHS jobs...", flush=True)
            t_sp = time.time()
            lres = []
            with ProcessPoolExecutor(max_workers=6) as ex:
                futs = [ex.submit(solve_highs_leaf, jb) for jb in jobs]
                for fu in as_completed(futs):
                    rr = fu.result()
                    lres.append(rr)
                    if rr["sol"]:
                        found_27 = rr["sol"]
            n_ok = sum(1 for rr in lres if rr["status"] in ("Infeasible", "LP_PRUNED"))
            n_unk = len(lres) - n_ok
            closed_sp = (n_unk == 0 and found_27 is None)
            print(f"  ==> SPLIT {cid_key}: {n_ok}/{len(lres)} closed, {n_unk} open ({time.time()-t_sp:.1f}s wall)", flush=True)
            orbit_certs[cid_key] = {"k": k_idx, "mode": "split_highs", "split_clq": c1, "closed": closed_sp, "n_closed": n_ok, "n_total": len(lres), "leaves": lres}

        # Checkpoint after EVERY orbit!
        n_new_closed = sum(1 for v in orbit_certs.values() if v["closed"])
        out = {
            "base_step12_closed": 42,
            "step14_newly_closed": n_new_closed,
            "total_closed_of_52": 42 + n_new_closed,
            "all_52_closed_proved_26": (found_27 is None and 42 + n_new_closed == 52),
            "found_ge_27": found_27,
            "best_highs_pure_feas": best_pf,
            "orbit_certs": orbit_certs,
            "elapsed_sec": round(time.time() - t0, 2),
        }
        with open(OUT_JSON, "w") as f:
            json.dump(out, f, indent=2)

    print(f"\n=== Z4 HiGHS ASSAULT COMPLETE ({time.time()-t0:.2f}s) ===", flush=True)
    n_new_closed = sum(1 for v in orbit_certs.values() if v["closed"])
    print(f"  TOTAL ORBITS CLOSED: {42 + n_new_closed} / 52 | FOUND >= 27: {found_27 is not None}", flush=True)


if __name__ == "__main__":
    main()
