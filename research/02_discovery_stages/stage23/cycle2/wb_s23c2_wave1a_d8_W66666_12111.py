#!/usr/bin/env python3
"""
Stage 23 Cycle 2 — Wedge B (Wave 1A-Plus: Exact 33 x 367 = 12,111 Seeded d = 8 Feeds!):
Key Discovery:
  The Polak-Schrijver Z_5-invariant 367 crystal (`z5_cold_367`) has 0 empty double-planes (dropping
  4 points per plane into W_{55555}/Z_5, where alpha >= 362), YET lies 100% (367/367!) inside the
  EXACT Z_5-circulant 6^5 box W_{66666} = circ(0, 1, 6, 6, 3) with K_6 = Z_7 \ {4} (7,776v -> ~1,520 Z_5-orbs)!
Exports exact 12,111-seeded (33 x 367, 0 conflicts!) d = 8 quotient feeds for @wave27-gpu-forge:
  1. c7_8_WLxW66666_Z6xZ5 (.qgraph + .meta.json): ~29k orbs (19 x ~1,520), exact 12,111 seed!
  2. c7_8_WLxW66666_Z3xZ5 (.meta.json 2-factor):  ~65k orbs (43 x ~1,520), exact 12,111 seed!
  3. c7_8_WLxC75_Z6xZ5    (.meta.json 2-factor):  62,111 orbs (19 x 3,269), exact 12,111 seed!
"""
import json
import os
import time
from collections import Counter
from itertools import product
import numpy as np
from wb_s23c2_wave1a_d8_WLxW55555 import (
    c7_adj_vec, build_quotient, solve_weighted_mis_cpsat,
    exact_quotient_box_lp, find_aut_z_cyclic, check_seed_in_quotient, export_product_quotient,
)


def main():
    t0 = time.time()
    out_dir = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
    feed_dir = os.path.join(out_dir, "feeds")
    out = {}

    # 1. Factor A: W_L / Z_3 (43v, alpha=33 OPT) & W_L / Z_6 (19v, alpha=33 OPT)
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    V_WL = np.array([p for p in product(range(7), repeat=3)
                     if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 in (0,1,2,5,6) for r in range(3))], dtype=np.int32)
    adj_WL, _ = c7_adj_vec(V_WL)
    _, g_WL_6, _ = find_aut_z_cyclic(V_WL, M_L, [0, 0, 0])
    g_WL_3 = g_WL_6[g_WL_6]
    q_WL_Z3 = build_quotient(V_WL, adj_WL, g_WL_3)
    q_WL_Z6 = build_quotient(V_WL, adj_WL, g_WL_6)
    _, a3, _, sol3, _ = solve_weighted_mis_cpsat(q_WL_Z3["q_n"], q_WL_Z3["q_w"], q_WL_Z3["q_edges"])
    _, a6, _, sol6, _ = solve_weighted_mis_cpsat(q_WL_Z6["q_n"], q_WL_Z6["q_w"], q_WL_Z6["q_edges"])
    assert a3 == 33 and a6 == 33

    # 2. Factor B1: W_{66666} = circ(0, 1, 6, 6, 3), K_6 = {0, 1, 2, 3, 5, 6} (omitting r=4!) / Z_5!
    row = [0, 1, 6, 6, 3]
    A6 = np.array([[row[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=int)
    all5 = np.array(list(product(range(7), repeat=5)), dtype=np.int32)
    Y6 = (all5 @ A6.T) % 7
    V_6 = all5[np.all(Y6 != 4, axis=1)]
    assert len(V_6) == 7776
    vmap6 = {tuple(x.tolist()): i for i, x in enumerate(V_6)}
    perm_z5_6 = np.array([vmap6[tuple(np.roll(x, -1).tolist())] for x in V_6], dtype=np.int32)
    adj_6, _ = c7_adj_vec(V_6)
    q_6_Z5 = build_quotient(V_6, adj_6, perm_z5_6)
    lp_6_Z5, _ = exact_quotient_box_lp(V_6, q_6_Z5, 5)
    print(f"  W_66666(01663)/Z_5: q_n={q_6_Z5['q_n']}/{q_6_Z5['n_tot_orbs']}, |E|={len(q_6_Z5['q_edges']):,}, w_hist={q_6_Z5['w_hist']}, quot_LP={lp_6_Z5:.4f}", flush=True)

    b5 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_b5_quotients.json"))
    pts_367 = b5["z5_cold_367"]["pts"]
    seed_6_Z5 = check_seed_in_quotient(V_6, q_6_Z5, pts_367, "z5_cold_367 in W_66666(01663)/Z_5")
    assert seed_6_Z5 is not None and sum(q_6_Z5["q_w"][i] for i in seed_6_Z5) == 367

    # 3. Factor B2: Full C_7^5 / Z_5 (3,269 indep orbs, alpha >= 367!)
    vmap_all = {tuple(x.tolist()): i for i, x in enumerate(all5)}
    perm_z5_all = np.array([vmap_all[tuple(np.roll(x, -1).tolist())] for x in all5], dtype=np.int32)
    # Build C_7^5 / Z_5 cleanly via deltas
    P7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    DELTAS5 = np.array([dt for dt in product((-1, 0, 1), repeat=5) if any(dt)], dtype=np.int32)
    min_c = all5 @ P7_5
    for s in range(1, 5): min_c = np.minimum(min_c, np.roll(all5, -s, axis=1) @ P7_5)
    ureps, inv_o, osz = np.unique(min_c, return_inverse=True, return_counts=True)
    rep_pts = all5[ureps]
    indep_f = np.ones(len(ureps), dtype=np.bool_)
    for s in range(1, 5):
        img = np.roll(rep_pts, -s, axis=1)
        linf = np.minimum((img - rep_pts) % 7, (rep_pts - img) % 7).max(axis=1)
        indep_f &= (linf != 1)
    v_f = np.nonzero(indep_f)[0]
    assert len(v_f) == 3269
    oid_to_q = np.full(len(ureps), -1, dtype=np.int32)
    oid_to_q[v_f] = np.arange(3269, dtype=np.int32)
    v_to_qf = oid_to_q[inv_o]
    q_f_adj = [set() for _ in range(3269)]
    r_f = rep_pts[v_f]
    for qi in range(3269):
        nbrs = (r_f[qi][None, :] + DELTAS5) % 7
        qjs = v_to_qf[nbrs @ P7_5]
        for qj in qjs[qjs >= 0].tolist():
            if qj != qi: q_f_adj[qi].add(qj); q_f_adj[qj].add(qi)
    q_f_adj = [sorted(s) for s in q_f_adj]
    q_f_w = osz[v_f].tolist()
    q_f_orbs = [[] for _ in range(3269)]
    for vi in range(16807):
        qi = int(v_to_qf[vi])
        if qi >= 0: q_f_orbs[qi].append(vi)
    q_full_Z5 = {
        "n_tot_orbs": len(ureps), "q_n": 3269, "q_w": q_f_w, "q_orbs": q_f_orbs,
        "q_reps": r_f.tolist(), "q_adj": q_f_adj,
        "q_edges": [(u, v) for u in range(3269) for v in q_f_adj[u] if u < v],
        "v_to_q": v_to_qf, "w_hist": {int(k): int(v) for k, v in sorted(Counter(q_f_w).items())},
    }
    seed_f_Z5 = check_seed_in_quotient(all5, q_full_Z5, pts_367, "z5_cold_367 in C_7^5/Z_5")
    assert seed_f_Z5 is not None and sum(q_f_w[i] for i in seed_f_Z5) == 367

    out["W_66666_Z5"] = {"q_n": q_6_Z5["q_n"], "edges": len(q_6_Z5["q_edges"]), "w_hist": q_6_Z5["w_hist"],
                         "quot_lp_ub": round(lp_6_Z5, 4), "seed_weight": 367}
    out["C7_5_Z5"] = {"q_n": 3269, "edges": len(q_full_Z5["q_edges"]), "w_hist": q_full_Z5["w_hist"], "seed_weight": 367}

    # Export!
    exported = []
    # (1) c7_8_WLxW66666_Z6xZ5 (~29k orbs, write .qgraph + .meta.json! EXACT 12,111 seed!)
    exported.append(export_product_quotient(
        "c7_8_WLxW66666_Z6xZ5", q_WL_Z6, q_6_Z5, sol6, seed_6_Z5,
        33.0 * lp_6_Z5, 33.9238 * 401.9427, feed_dir, write_qgraph=True
    ))
    # (2) c7_8_WLxW66666_Z3xZ5 (~66k orbs, compact 2-factor .meta.json! EXACT 12,111 seed!)
    exported.append(export_product_quotient(
        "c7_8_WLxW66666_Z3xZ5", q_WL_Z3, q_6_Z5, sol3, seed_6_Z5,
        34.0 * lp_6_Z5, 33.9238 * 401.9427, feed_dir, write_qgraph=False
    ))
    # (3) c7_8_WLxC75_Z6xZ5 (62,111 orbs, compact 2-factor .meta.json! EXACT 12,111 seed!)
    exported.append(export_product_quotient(
        "c7_8_WLxC75_Z6xZ5", q_WL_Z6, q_full_Z5, sol6, seed_f_Z5,
        33.0 * 401.9427, 33.9238 * 401.9427, feed_dir, write_qgraph=False
    ))
    out["exported_d8_12111"] = exported

    out_p = os.path.join(out_dir, "wb_s23c2_wave1a_d8_W66666_12111.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 1A-PLUS (12,111-SEEDED d=8) in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
