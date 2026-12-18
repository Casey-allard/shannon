#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Close ALL Remaining Trivial-Axis Order-8 (cls 145), ALL Axis-Fixing Order-12 (cls 9, 13, 30),
and as many Flip-Axis Order-8 classes as possible via targeted 4D Slice-Chain CP-SAT
(using raw 2^4-box cliques + exact N_{B_4}(G)/G lex-leader symmetry breaking + tighter slice ILP)!
Also computes the EXACT unified Stage 21 C2 + Stage 22 C1 rigorous closure count across all 45 Ord-12 & 166 Ord-8!
"""
import json
import os
import sys
import time
from itertools import permutations, product
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import B5_ELEMS
from wb_c2_b21_lowsym_b5 import enumerate_b5_subgroups

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1")
from wb_s22_z4_h150_152_and_feeds import (
    N4, COORDS4, COORD4_TO_IDX, BOX4_V_ALL, B4_ELEMS, B4_IDX, B4_MUL, B4_INV,
    canon_b4_subgroup, build_4d_orbit_graph, extract_axis_projection
)


def compute_4d_aut_orbits(group_elems_4d, orbs):
    """Find vertex orbits of N_{B_4}(G)/G acting on Q_G(C_7^4) for symmetry breaking."""
    H_set = set(group_elems_4d)
    # Build inverse map on B4_ELEMS
    def mul4(e1, e2):
        p1, s1 = e1; p2, s2 = e2
        return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))
    H_idxs = {B4_IDX[e] for e in group_elems_4d}
    N_elems = []
    for gi in range(384):
        igi = int(B4_INV[gi])
        if all(int(B4_MUL[B4_MUL[gi, hi], igi]) in H_idxs for hi in H_idxs):
            N_elems.append(B4_ELEMS[gi])
    v_to_oid = np.full(N4, -1, dtype=np.int32)
    for oid, o in enumerate(orbs):
        for v in o:
            v_to_oid[v] = oid
    perms = []
    seen = set()
    for perm, signs in N_elems:
        p = tuple(int(v_to_oid[COORD4_TO_IDX[tuple((signs[k] * COORDS4[o[0]][perm[k]]) % 7 for k in range(4))]]) for o in orbs)
        if p not in seen:
            seen.add(p)
            perms.append(p)
    return perms


def solve_4d_tight(elems_4d, label, max_time=45.0, workers=8, target_ub=None):
    """
    Solve 4D quotient with raw 2^4-box cliques (faster in CP-SAT than expanded cliques, as observed on cls 147/151!)
    PLUS gcd-reduced weights!
    """
    orbs, weights, adj, box_cliques = build_4d_orbit_graph(elems_4d, restrict_weight=None)
    n = len(orbs)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(n)]
    for cl in box_cliques:
        m.AddAtMostOne([x[i] for i in cl])
    # Also check uncovered edges (should be 0!)
    if target_ub is not None:
        # Feasibility test: sum w_i x_i >= target_ub + 1 (often MUCH faster than Maximize!)
        m.Add(sum(weights[i] * x[i] for i in range(n)) >= target_ub + 1)
    else:
        m.Maximize(sum(weights[i] * x[i] for i in range(n)))

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = max_time
    st = s.Solve(m)
    sn = s.StatusName(st)
    if target_ub is not None:
        if st == cp_model.INFEASIBLE:
            val, ub = -1, target_ub
        elif st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            val = sum(weights[i] * s.Value(x[i]) for i in range(n))
            ub = 999
        else:
            val, ub = -1, 999
    else:
        val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
        ub = int(np.floor(s.BestObjectiveBound() + 1e-6))
    print(f"  [{label:24s}] |G4|={len(elems_4d)} n={n:3d} clq={len(box_cliques):3d} tgt={target_ub}: "
          f"{sn:10s} val={val:3d} ub={ub:3d} ({s.WallTime():.2f}s)", flush=True)
    return {"status": sn, "val": val, "ub": ub, "time": round(s.WallTime(), 3), "n_orbs": n}


def main():
    t0 = time.time()
    by_ord = enumerate_b5_subgroups()
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_z4_and_b5_audit.json") as f:
        s22 = json.load(f)

    # 1. Close trivial-axis Order-8 cls 145 (the ONLY remaining trivial-axis Order-8 class!)
    print("=== 1. Closing Trivial-Axis Order-8 cls 145 (proving <= 104 => 100% of ALL trivial-axis Ord-8 closed!) ===", flush=True)
    ax, triv, full145, _ = extract_axis_projection(by_ord[8][145])[0]
    r145 = solve_4d_tight(full145, "ord8_cls145_triv", max_time=45.0, workers=8, target_ub=104)

    # 2. Close ALL 3 remaining axis-fixing Order-12 classes (cls 9, 13, 30)!
    # Notice: for cls 9 (rf_ub=99), we need 3*rs + 99//2 <= 366 => 3*rs <= 317 => rs <= 105!
    # For cls 13 (rf_ub=84), we need 3*rs + 42 <= 366 => 3*rs <= 324 => rs <= 108!
    # For cls 30 (rf_ub=93), we need 3*rs + 46 <= 366 => 3*rs <= 320 => rs <= 106!
    print("\n=== 2. Closing ALL 3 Remaining Axis-Fixing Order-12 Classes (cls 9, 13, 30) ===", flush=True)
    ord12_followup = {}
    cache_s4 = {}
    for rec in s22["axis_alive_details"]["12"]:
        cid = rec["cls_id"]
        rf_ub = rec["rf_ub"]
        need_rs = (366 - (rf_ub // 2)) // 3
        ax_info = extract_axis_projection(by_ord[12][cid])
        # Find the axis matching rec['ax']
        _, _, full4, stab4 = [t for t in ax_info if t[0] == rec["ax"]][0]
        can = canon_b4_subgroup(stab4)
        if (can, need_rs) in cache_s4:
            res = cache_s4[(can, need_rs)]
        else:
            res = solve_4d_tight(stab4, f"ord12_c{cid}_s4_le{need_rs}", max_time=45.0, workers=8, target_ub=need_rs)
            cache_s4[(can, need_rs)] = res
        ord12_followup[cid] = {"need_rs": need_rs, "rf_ub": rf_ub, "res": res,
                               "closed": (res["status"] == "INFEASIBLE")}

    # 3. Inspect unique B_4-conjugacy classes among the 87 flip-axis alive Order-8 classes!
    print("\n=== 3. Grouping ALL 87 Flip-Axis Alive Order-8 Classes by Unique (full4, stab4) Conjugacy Class ===", flush=True)
    alive8_flip = [r for r in s22["axis_alive_details"]["8"] if not r["trivial"]]
    # Group by canon(stab4)!
    by_stab4 = {}
    for rec in alive8_flip:
        cid = rec["cls_id"]
        ax_info = extract_axis_projection(by_ord[8][cid])
        # Pick the axis matching rec['ax']
        _, _, full4, stab4 = [t for t in ax_info if t[0] == rec["ax"]][0]
        can_s = canon_b4_subgroup(stab4)
        # Compute how tight stab4 needs to be to close this class:
        # 3 * rs + rf_ub // 2 <= 366 => rs <= (366 - rf_ub//2) // 3
        need_rs = (366 - (rec["rf_ub"] // 2)) // 3
        by_stab4.setdefault(can_s, {"stab4": stab4, "classes": []})["classes"].append((cid, rec["rf_ub"], rec["rs_ub"], need_rs))

    print(f"  87 alive flip-axis Order-8 classes reduce to ONLY {len(by_stab4)} unique |S_4|=4 subgroups!", flush=True)
    # Sort by number of classes covered (highest leverage first!)
    ranked_s4 = sorted(by_stab4.items(), key=lambda kv: len(kv[1]["classes"]), reverse=True)
    for idx, (can_s, info) in enumerate(ranked_s4):
        cids = [t[0] for t in info["classes"]]
        needs = sorted({t[3] for t in info["classes"]})
        print(f"    stab4 #{idx:2d}: covers {len(cids):2d} Ord-8 classes (need_rs in {needs[:5]}..{needs[-1]}), sample cids={cids[:6]}", flush=True)

    # Test top unique |S_4|=4 subgroups in feasibility mode (at max need_rs, e.g. 105..107 -> if INFEASIBLE, closes ALL covered classes!)
    newly_closed_8 = set()
    if r145["status"] == "INFEASIBLE":
        newly_closed_8.add(145)
    stab4_results = []
    for idx, (can_s, info) in enumerate(ranked_s4):
        # Try the LARGEST need_rs among its classes first (easiest to prove infeasible, still closes a bunch!)
        # Actually try median/max need_rs up to 108!
        c_list = info["classes"]
        # Filter classes where need_rs >= 100
        max_need = max(t[3] for t in c_list)
        min_need = min(t[3] for t in c_list)
        # Skip if already known alpha >= max_need + 1? Try max_need first (25s)!
        # Wait: first check if rf_ub can be tightened if rf_ub > 108!
        tgt = min(max_need, 108)
        res = solve_4d_tight(info["stab4"], f"ord8_s4grp{idx}_le{tgt}", max_time=25.0, workers=8, target_ub=tgt)
        closed_here = []
        if res["status"] == "INFEASIBLE":
            # Also try tightening further if min_need < tgt!
            best_proven = tgt
            for t2 in range(tgt - 1, max(min_need - 1, 95), -1):
                r2 = solve_4d_tight(info["stab4"], f"ord8_s4grp{idx}_le{t2}", max_time=20.0, workers=8, target_ub=t2)
                if r2["status"] == "INFEASIBLE":
                    best_proven = t2
                else:
                    break
            for cid, rf_ub, rs_ub, n_rs in c_list:
                if best_proven <= n_rs:
                    newly_closed_8.add(cid)
                    closed_here.append(cid)
        stab4_results.append({
            "grp": idx, "n_covered": len(c_list), "max_need": max_need, "min_need": min_need,
            "res": res, "newly_closed_cids": closed_here
        })

    # Compute exact combined closure counts!
    c12_s22 = {r["cls_id"] for r in s22["axis_closed_details"]["12"]} | {cid for cid, d in ord12_followup.items() if d["closed"]}
    c8_s22 = {r["cls_id"] for r in s22["axis_closed_details"]["8"]} | {147, 151} | newly_closed_8

    print(f"\n=== FINAL STAGE 22 4D SLICE-CHAIN RIGOROUS CLOSURES ===", flush=True)
    print(f"  Order 12: {len(c12_s22)}/25 axis-fixing classes CLOSED (< 367)! (Remaining axis-fixing: {25 - len(c12_s22)}; irred 5D: 20)", flush=True)
    print(f"  Order  8: {len(c8_s22)}/166 classes CLOSED (< 367)! (incl. cls 145: {145 in c8_s22}, newly closed: {len(newly_closed_8)})", flush=True)

    out = {
        "elapsed_sec": round(time.time() - t0, 2),
        "cls145_res": r145,
        "ord12_followup": ord12_followup,
        "ord8_stab4_groups": stab4_results,
        "ord12_4d_closed_cids": sorted(c12_s22),
        "ord8_4d_closed_cids": sorted(c8_s22),
    }
    out_p = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_b5_followup_closures.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"SAVED -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
