#!/usr/bin/env python3
"""
STAGE 5 TRACK 1C — COUPLED 3-REPLICA B_5 PHASON CP-SAT ENGINE (q = 3, LB-AC4: I_15 >= 49,652,960!)
Tests exact coupled 3-replica B_5 K=2+c2 (934 sites) and K=3 (1,146 sites) phason CP-SAT on BOTH:
  - B_5(X_tandon) against phase-locked rotX (0/10 self-shadow hits!)
  - B_5(phi_B) around C367_B (native 3-state site + |S1|=15!) against best rotated X_tandon & C367_B!
Tests both:
  (A) Fixed I_0 = crystal (367), free (I_1, I_2) in {367, 366, 365} at b_0 >= 10, 14, 18, 22, 26
  (B) ALL THREE (I_0, I_1, I_2) FREE inside B_5 K=2+c2 / K=3 with exact zero triple-shadow (h0+h1+h2 <= 2)!
Directly targets LB-AC4's exact gain condition (b > D_2) and I_15 >= 49,652,960!
"""
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    BASE_DIR, WAVE25_RATE,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids, load_exact_tandon_X, log
)
from calib_and_align import align_b5_to_ref367
from b5_phase_torus_strike import load_c367_b
from strike_b5_k3_s1_breakthrough import build_k_pool
from track1c_breakthrough_hunter import apply_sym_coords
from cavity_exact_strike import eval_lb_ac4_exact, WAVE25_D15


def solve_q3_b5_coupled(pool_ids, X_ids, adj, min_a0, min_a1, min_a2, min_b0,
                        fix_I0_ids=None, max_time=25.0):
    cand_list = sorted(set(pool_ids))
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    if fix_I0_ids is not None:
        s0 = set(fix_I0_ids)
        z0 = [1 if u in s0 else 0 for u in cand_list]
    else:
        z0 = [model.NewBoolVar(f"z0_{i}") for i in range(M)]
        for i, j in edges:
            model.Add(z0[i] + z0[j] <= 1)
        model.Add(sum(z0) >= min_a0)

    z1 = [model.NewBoolVar(f"z1_{i}") for i in range(M)]
    z2 = [model.NewBoolVar(f"z2_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z1[i] + z1[j] <= 1)
        model.Add(z2[i] + z2[j] <= 1)

    model.Add(sum(z1) >= min_a1)
    model.Add(sum(z2) >= min_a2)

    # Bulk b[i] = z0[i] & z1[i] & z2[i]; Port p_r[i] = z_r[i] - b[i]!
    bvar = [model.NewBoolVar(f"b_{i}") for i in range(M)]
    p0 = [model.NewBoolVar(f"p0_{i}") for i in range(M)]
    p1 = [model.NewBoolVar(f"p1_{i}") for i in range(M)]
    p2 = [model.NewBoolVar(f"p2_{i}") for i in range(M)]

    for i in range(M):
        # b[i] <= z0[i], z1[i], z2[i]; b[i] >= z0[i] + z1[i] + z2[i] - 2
        model.Add(bvar[i] <= z0[i])
        model.Add(bvar[i] <= z1[i])
        model.Add(bvar[i] <= z2[i])
        model.Add(bvar[i] >= z0[i] + z1[i] + z2[i] - 2)
        model.Add(p0[i] == z0[i] - bvar[i])
        model.Add(p1[i] == z1[i] - bvar[i])
        model.Add(p2[i] == z2[i] - bvar[i])

    model.Add(sum(p0) >= min_b0)
    # Require genuinely 3 distinct replicas (each replica differs from bulk AND from others)
    # Specifically force sum(p1) >= min_b0 - 4 and sum(p2) >= min_b0 - 4
    model.Add(sum(p1) >= max(4, min_b0 - 4))
    model.Add(sum(p2) >= max(4, min_b0 - 4))
    # Prevent I1 == I2 degeneracy: at least 6 symmetric differences between I1 and I2?
    # Better: directly maximize b_0 - D_2 + extra penalty if z1==z2 (if z1==z2 on a port u in P1 cap P2, u hits BOTH h1 and h2 -> D2 penalty!)

    h0 = [model.NewBoolVar(f"h0_{k}") for k in range(len(X_ids))]
    h1 = [model.NewBoolVar(f"h1_{k}") for k in range(len(X_ids))]
    h2 = [model.NewBoolVar(f"h2_{k}") for k in range(len(X_ids))]
    d2 = [model.NewBoolVar(f"d2_{k}") for k in range(len(X_ids))]
    isN = [model.NewBoolVar(f"N_{k}") for k in range(len(X_ids))]

    for k, x in enumerate(X_ids):
        hits = [c2i[int(nb)] for nb in adj[x] if int(nb) in c2i]
        for ci in hits:
            model.Add(h0[k] >= p0[ci])
            model.Add(h1[k] >= p1[ci])
            model.Add(h2[k] >= p2[ci])
        if not hits:
            model.Add(h0[k] == 0); model.Add(h1[k] == 0); model.Add(h2[k] == 0)
        # EXACT ZERO TRIPLE SHADOW!
        model.Add(h0[k] + h1[k] + h2[k] <= 2)
        # d2[k] = 1 iff h0+h1+h2 == 2!
        model.Add(d2[k] >= h0[k] + h1[k] + h2[k] - 1)
        # isN[k] = 1 iff h0+h1+h2 == 0!
        model.Add(isN[k] + h0[k] <= 1)
        model.Add(isN[k] + h1[k] <= 1)
        model.Add(isN[k] + h2[k] <= 1)

    # Direct LB-AC4 gain proxy: beat 367^3 requires b > D_2!
    # Also enforce D_2 <= b_0 + 4 if we want fast proof, or keep unconstrained so we measure exact min D_2!
    model.Maximize(400 * sum(p0) - 450 * sum(d2) + 25 * sum(isN) + 600 * (sum(z1) + sum(z2)))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = 32
    solver.parameters.linearization_level = 0
    t0 = time.time()
    st = solver.Solve(model)
    el = time.time() - t0
    sname = solver.StatusName(st)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, sname, el, M

    I0 = [cand_list[i] for i in range(M) if (z0[i] == 1 if isinstance(z0[i], int) else solver.Value(z0[i]) == 1)]
    I1 = [cand_list[i] for i in range(M) if solver.Value(z1[i]) == 1]
    I2 = [cand_list[i] for i in range(M) if solver.Value(z2[i]) == 1]
    assert verify_indep5_ids(I0, adj) and verify_indep5_ids(I1, adj) and verify_indep5_ids(I2, adj)
    s0, s1, s2 = set(I0), set(I1), set(I2)
    B = sorted(s0 & s1 & s2)
    P0 = sorted(s0 - set(B)); P1 = sorted(s1 - set(B)); P2 = sorted(s2 - set(B))
    i15, r15, nN, D1, D2, cnts = eval_lb_ac4_exact(B, P0, P1, P2, X_ids, adj)
    return {
        "I15": i15, "r15": r15, "nB": len(B), "a": (len(I0), len(I1), len(I2)),
        "b": (len(P0), len(P1), len(P2)), "N": nN, "D1": D1, "D2": D2, "cnts": cnts,
        "I0": I0, "I1": I1, "I2": I2, "X": list(X_ids),
        "BEATS_WAVE25": (i15 >= WAVE25_D15)
    }, sname, el, M


def main():
    log("=== STAGE 5 TRACK 1C: COUPLED 3-REPLICA B_5 PHASON CP-SAT (q=3, LB-AC4 >= 49,652,960!) ===")
    coords, adj = build_c7_5_adj_table()
    Xt = load_exact_tandon_X()
    Xt_ids = [encode5(v) for v in Xt]
    rotX_c = apply_sym_coords(Xt, [1, 3, 0, 2, 4], [6, 1, 1, 6, 1], [2, 0, 0, 2, 0])
    rotX_ids = [encode5(v) for v in rotX_c]

    al_x = align_b5_to_ref367(Xt)
    pts_X = np.array(al_x["pts_real"], dtype=np.float64)

    c367_b = load_c367_b()
    c367_b_ids = [encode5(v) for v in c367_b]
    al_b = align_b5_to_ref367(c367_b)
    pts_B = np.array(al_b["pts_real"], dtype=np.float64)

    # Pools:
    covX = np.zeros(16807, dtype=int)
    for u in Xt_ids: covX[adj[u]] += 1
    pool_Xt_K2c2 = sorted(set(build_k_pool(pts_X, 2, Xt_ids)) | set(int(u) for u in np.where(covX <= 2)[0]))
    pool_Xt_K3 = build_k_pool(pts_X, 3, Xt_ids)
    pool_B_K3 = build_k_pool(pts_B, 3, c367_b_ids)
    log(f"Pools: Xt_K2c2={len(pool_Xt_K2c2)}, Xt_K3={len(pool_Xt_K3)}, B_K3={len(pool_B_K3)}")

    configs = [
        # (tag, pool, X_ids, min_a0, min_a1, min_a2, min_b0, fix_I0, tmax)
        ("Xt_K2c2_fixI0_367_b10", pool_Xt_K2c2, rotX_ids, 367, 367, 367, 10, Xt_ids, 20.0),
        ("Xt_K2c2_fixI0_366_b16", pool_Xt_K2c2, rotX_ids, 367, 366, 366, 16, Xt_ids, 20.0),
        ("Xt_K2c2_fixI0_365_b20", pool_Xt_K2c2, rotX_ids, 367, 365, 365, 20, Xt_ids, 20.0),
        ("Xt_K2c2_fixI0_365_b26", pool_Xt_K2c2, rotX_ids, 367, 365, 365, 26, Xt_ids, 20.0),
        ("Xt_K2c2_allF_367_b10",  pool_Xt_K2c2, rotX_ids, 367, 367, 367, 10, None,   25.0),
        ("Xt_K2c2_allF_365_b20",  pool_Xt_K2c2, rotX_ids, 367, 365, 365, 20, None,   25.0),
        ("Xt_K3_fixI0_367_b12",   pool_Xt_K3,   rotX_ids, 367, 367, 367, 12, Xt_ids, 25.0),
        ("Xt_K3_fixI0_365_b22",   pool_Xt_K3,   rotX_ids, 367, 365, 365, 22, Xt_ids, 25.0),
        ("B_K3_fixI0_367_b12",    pool_B_K3,    rotX_ids, 367, 367, 367, 12, c367_b_ids, 25.0),
        ("B_K3_fixI0_365_b22",    pool_B_K3,    rotX_ids, 367, 365, 365, 22, c367_b_ids, 25.0),
    ]
    best_i15 = 0; best_tag = ""
    for tag, pool, X_i, a0, a1, a2, b0, fix0, tmax in configs:
        res, sname, el, M = solve_q3_b5_coupled(pool, X_i, adj, a0, a1, a2, b0, fix_I0_ids=fix0, max_time=tmax)
        if res is None:
            log(f"  [{tag:24s} M={M:4d}] {sname} ({el:.1f}s)")
        else:
            log(f"  [{tag:24s} M={M:4d}] {sname} ({el:.1f}s) a={res['a']} B={res['nB']} b={res['b']} "
                f"N={res['N']} D1={res['D1']} D2={res['D2']} I15={res['I15']} (r15={res['r15']:.8f}) BEATS={res['BEATS_WAVE25']}")
            if res["I15"] > best_i15:
                best_i15 = res["I15"]; best_tag = f"{tag} b={res['b']} N={res['N']} D2={res['D2']} r15={res['r15']:.8f}"
            if res["BEATS_WAVE25"]:
                outp = os.path.join(BASE_DIR, f"BREAKTHROUGH_Q3B5_{tag}.json")
                json.dump(res, open(outp, "w"))
                log(f"  *** BOOM!! Q3 B_5 BREAKTHROUGH SAVED TO {outp}!! ***")
    log(f"\n=== [Q3 B_5 3-REPLICA STRIKE DONE] BEST I15={best_i15} ({best_tag}) ===")


if __name__ == "__main__":
    main()
