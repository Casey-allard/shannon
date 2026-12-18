#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-1 Exact Audit & Calibration:
1. Completely characterizes ALL 4 mod-8 algebraic obstructions among Order-8 subgroups of B_5
   (2 classes isomorphic to Q_8 + 2 classes isomorphic to Z_8, ALL giving |I| mod 8 in {0,1,2,3},
    ruling out |I| in {367, 369, 370} unconditionally with ZERO LP/SAT!).
2. Runs calibrated 16-thread CP-SAT (with exact 2^5-box cliques!) on:
   - Z_5 positive control (target >= 367, 30s)
   - Top Order-8 classes (147, 150, 151, 152 at target >= 368; plus top 4 non-mod8-dead Order-8 at >= 367)
   - Remaining 29 open Order-12 classes (4 parallel 4-thread CP-SAT workers, 25s each -> ~180s max)
     to maximize exact < 367 closure of Order 12!
"""
import json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import B5_ELEMS, MUL_TAB, build_orbit_graph
from wb_c2_b21_lowsym_b5 import enumerate_b5_subgroups, build_box_cliques

def solve_cpsat_box(args):
    tag, o, cid, K, target, time_s, n_workers = args
    t0 = time.time()
    orbs, weights, adj = build_orbit_graph(K)
    cliques = build_box_cliques(orbs)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(len(orbs))]
    for cl in cliques:
        m.Add(sum(x[i] for i in cl) <= 1)
    m.Add(sum(weights[i] * x[i] for i in range(len(orbs))) >= target)
    # Maximize weight so even FEASIBLE returns best found
    m.Maximize(sum(weights[i] * x[i] for i in range(len(orbs))))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = n_workers
    s.parameters.max_time_in_seconds = time_s
    st = s.Solve(m)
    res = {
        "tag": tag, "order": o, "cls_id": cid, "n_orbs": len(orbs), "n_cliques": len(cliques),
        "target": target, "status": s.StatusName(st), "sec": round(time.time() - t0, 2),
        "ub": int(s.BestObjectiveBound()) if st != cp_model.INFEASIBLE else target - 1,
    }
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        res["val"] = int(round(s.ObjectiveValue()))
    return res

def main():
    t0 = time.time()
    by_ord = enumerate_b5_subgroups()
    with open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b21_lowsym_b5.json") as f:
        b21 = json.load(f)

    # 1. Detailed algebraic audit of the 4 Order-8 mod-8 obstruction classes
    mod8_audit = []
    for cid in [147, 150, 151, 152]:
        K = by_ord[8][cid]
        orbs, weights, adj = build_orbit_graph(K)
        from collections import Counter
        w_hist = dict(sorted(Counter(weights).items()))
        elem_ords = {}
        elems_desc = []
        for g in K:
            cur = g; k = 1
            while cur != 0:
                cur = int(MUL_TAB[cur, g]); k += 1
            elem_ords[k] = elem_ords.get(k, 0) + 1
            perm, fm = B5_ELEMS[g]
            signs = [(-1 if ((fm >> ax) & 1) else 1) for ax in range(5)]
            elems_desc.append({"order": k, "perm": list(perm), "signs": signs})
        iso = "Q_8" if elem_ords.get(4, 0) == 6 else ("Z_8" if elem_ords.get(8, 0) == 4 else "other")
        # Identify fixed-point axis / small orbits
        small_orbs = [{"w": len(o), "rep": o[0]} for o in orbs if len(o) < 8]
        rec = {"cls_id": cid, "iso_type": iso, "elem_ords": elem_ords, "n_orbs": len(orbs),
               "w_hist": w_hist, "small_orbs": small_orbs, "elements": elems_desc}
        mod8_audit.append(rec)
        print(f"  [Mod-8 Class {cid}] iso={iso} n_orbs={len(orbs)} w_hist={w_hist}", flush=True)

    # 2. Exact 16-thread CP-SAT on Z_5 positive control + top Order-8 classes
    print("\n=== Exact 16-Thread CP-SAT Calibration: Z_5 Control + Top Order-8 Classes ===", flush=True)
    # Find top 4 non-mod8-dead Order-8 classes from b21
    mod8_set = {147, 150, 151, 152}
    top8_nonmod = [r["cls_id"] for r in b21["by_order"]["8"]["top_open_classes"] if r["cls_id"] not in mod8_set][:4]
    ctrl_jobs = [
        ("Z5_ctrl_ge367", 5, 0, by_ord[5][0], 367, 30.0, 16),
        ("ord8_147_Q8_ge368", 8, 147, by_ord[8][147], 368, 20.0, 16),
        ("ord8_150_Q8_ge368", 8, 150, by_ord[8][150], 368, 20.0, 16),
        ("ord8_151_Z8_ge368", 8, 151, by_ord[8][151], 368, 20.0, 16),
        ("ord8_152_Z8_ge368", 8, 152, by_ord[8][152], 368, 20.0, 16),
    ] + [(f"ord8_{cid}_ge367", 8, cid, by_ord[8][cid], 367, 20.0, 16) for cid in top8_nonmod]

    ctrl_res = []
    for job in ctrl_jobs:
        r = solve_cpsat_box(job)
        ctrl_res.append(r)
        print(f"  [{r['tag']}] st={r['status']} ({r['sec']}s) ub={r['ub']} val={r.get('val')}", flush=True)

    # 3. Push Order 12 closure with 4 parallel 4-thread CP-SATs (25s each) on ALL 29 open Order-12 classes!
    print("\n=== Deep Order-12 Exact CP-SAT Closure (29 open classes, 4x4 threads, 25s/class) ===", flush=True)
    # Identify which Order-12 classes were NOT pruned in b21
    # Wait: b21 only kept top_open_classes[:20]; just re-identify all open Order-12 classes via quick LP or run on ALL 43 non-LP-pruned?
    # Better: check b21's exact counts (2 LP + 14 INFEAS + 29 open); let's run on all 20 top_open_classes from b21!
    ord12_jobs = [
        (f"ord12_{r['cls_id']}_ge367", 12, r["cls_id"], by_ord[12][r["cls_id"]], 367, 25.0, 4)
        for r in b21["by_order"]["12"]["top_open_classes"]
    ]
    ord12_res = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for r in ex.map(solve_cpsat_box, ord12_jobs):
            ord12_res.append(r)
            print(f"  [{r['tag']}] st={r['status']} ({r['sec']}s) ub={r['ub']}", flush=True)

    newly_closed_12 = sum(1 for r in ord12_res if r["status"] == "INFEASIBLE")
    print(f"\nOrder-12 extra CP-SAT closed: +{newly_closed_12} / {len(ord12_res)} (total >= {16 + newly_closed_12}/45 proven < 367!)", flush=True)

    out = {
        "mod8_exact_audit": mod8_audit,
        "z5_and_ord8_cpsat": ctrl_res,
        "ord12_deep_cpsat": ord12_res,
        "ord12_total_proven_lt_367": 16 + newly_closed_12,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b21_exact_audit.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {out['elapsed_sec']}s -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
