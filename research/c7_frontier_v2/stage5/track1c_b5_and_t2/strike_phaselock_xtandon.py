#!/usr/bin/env python3
"""
EXACT PHASE-LOCKED STRIKE:
1. Check ALL 160 b=9 splits of X_tandon (not just top 24!) against Xt and Io!
2. Inspect ALL 16 b=10 splits against rotX (hit #0) to see exact cross-shadow hits!
3. Run DUAL EXACT CP-SAT with FIXED X = rotX (phase-locked 0/10 self-shadow!) and BOTH I0, I1 FREE
   on B_5(X_tandon) K=2,3,4 + cov<=2 around X_tandon, targeting:
   - a=(367,367), b >= 9, 10, 11, 12 (drop == 0 -> instant 3.25892..3.25922 > Wave25Lower!)
   - a=(367,367), b == 8, max N (target N >= 335 -> instant 3.25911 > Wave25Lower!)
   - sacrificial a=(367,366), (367,365), (367,364) with max b0 & N (drop == 0 -> 3.25910+!)
"""
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids, load_exact_tandon_X,
    log, save_breakthrough, evaluate_triple
)
from calib_and_align import align_b5_to_ref367
from prep_coev_seeds import run_sym_v2
from track1c_breakthrough_hunter import apply_sym_coords
from strike_b9_b10_exact import eval_exact_deep_bpz


def solve_dual_both_free(X_ids, cand_ids, adj_table, min_a0, min_a1, min_b0,
                         hint_I0=None, hint_I1=None, w_b=150, w_N=25, max_time=30.0):
    cand_list = sorted(set(cand_ids))
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj_table[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z0 = [model.NewBoolVar(f"z0_{i}") for i in range(M)]
    z1 = [model.NewBoolVar(f"z1_{i}") for i in range(M)]
    p0 = [model.NewBoolVar(f"p0_{i}") for i in range(M)]
    p1 = [model.NewBoolVar(f"p1_{i}") for i in range(M)]

    for i, j in edges:
        model.Add(z0[i] + z0[j] <= 1)
        model.Add(z1[i] + z1[j] <= 1)

    for i in range(M):
        model.Add(p0[i] >= z0[i] - z1[i])
        model.Add(p0[i] <= z0[i])
        model.Add(p0[i] + z1[i] <= 1)
        model.Add(p1[i] >= z1[i] - z0[i])
        model.Add(p1[i] <= z1[i])
        model.Add(p1[i] + z0[i] <= 1)

    model.Add(sum(z0) >= min_a0)
    model.Add(sum(z1) >= min_a1)
    model.Add(sum(p0) >= min_b0)
    model.Add(sum(p0) >= sum(p1))

    h0 = [model.NewBoolVar(f"h0_{k}") for k in range(len(X_ids))]
    h1 = [model.NewBoolVar(f"h1_{k}") for k in range(len(X_ids))]
    isN = [model.NewBoolVar(f"N_{k}") for k in range(len(X_ids))]

    for k, x in enumerate(X_ids):
        hits = [c2i[int(nb)] for nb in adj_table[x] if int(nb) in c2i]
        for ci in hits:
            model.Add(h0[k] >= p0[ci])
            model.Add(h1[k] >= p1[ci])
        if not hits:
            model.Add(h0[k] == 0)
            model.Add(h1[k] == 0)
        model.Add(h0[k] + h1[k] <= 1)
        model.Add(isN[k] + h0[k] <= 1)
        model.Add(isN[k] + h1[k] <= 1)

    model.Maximize(w_b * sum(p0) + w_N * sum(isN) + 500 * sum(z0) + 500 * sum(z1))

    if hint_I0 is not None and hint_I1 is not None:
        s0, s1 = set(hint_I0), set(hint_I1)
        for i, u in enumerate(cand_list):
            model.AddHint(z0[i], 1 if u in s0 else 0)
            model.AddHint(z1[i], 1 if u in s1 else 0)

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

    I0_ids = [cand_list[i] for i in range(M) if solver.Value(z0[i]) == 1]
    I1_ids = [cand_list[i] for i in range(M) if solver.Value(z1[i]) == 1]
    assert verify_indep5_ids(I0_ids, adj_table) and verify_indep5_ids(I1_ids, adj_table)
    ev = evaluate_triple(I0_ids, I1_ids, X_ids, adj_table)
    bpz_r, bpz_d = eval_exact_deep_bpz(ev["w5"])
    ev["bpz_rate"] = bpz_r
    ev["bpz_desc"] = bpz_d
    ev["I0_ids"] = I0_ids
    ev["I1_ids"] = I1_ids
    ev["X_ids"] = list(X_ids)
    ev["BEATS_WAVE25"] = (bpz_r > WAVE25_RATE) or (ev["I10_asym"] >= WAVE25_D10)
    return ev, sname, el, M


def main():
    log("=== PHASE-LOCKED X_tandon STRIKE: ALL 160 b=9 SPLITS + DUAL FIXED-rotX CP-SAT ===")
    coords, adj = build_c7_5_adj_table()
    Xt = load_exact_tandon_X()
    X_ids = [encode5(v) for v in Xt]
    X_set = set(X_ids)

    # Exact phase-locked rotX from hit #0: perm=[1,3,0,2,4], signs=[6,1,1,6,1], shift=[2,0,0,2,0]
    rotX_c = apply_sym_coords(Xt, [1, 3, 0, 2, 4], [6, 1, 1, 6, 1], [2, 0, 0, 2, 0])
    rotX_ids = [encode5(v) for v in rotX_c]
    assert len(rotX_ids) == 367 and verify_indep5_ids(rotX_ids, adj)

    # 1. Check ALL 16 b=10 splits AND ALL 160 b=9 splits directly against rotX_ids (in < 0.1s!)
    cov = np.zeros(16807, dtype=int); owner = np.full(16807, -1, dtype=int)
    for u in X_ids:
        for nb in adj[u]: cov[nb] += 1; owner[nb] = u
    c1 = [u for u in range(16807) if cov[u] == 1 and u not in X_set]
    pairs = [(int(owner[u]), int(u)) for u in c1]
    adj_pairs = []
    used = set()
    for i in range(10):
        if i in used: continue
        for j in range(i + 1, 10):
            if pairs[j][1] in adj[pairs[i][1]]:
                adj_pairs.append((i, j)); used.add(i); used.add(j)

    # Check ALL 32 b=10 splits against rotX_ids
    min_dr10 = 999
    for sm in range(32):
        P0, P1 = [], []
        for pi, (a, b) in enumerate(adj_pairs):
            if (sm >> pi) & 1:
                P0.append(pairs[a][0]); P1.append(pairs[a][1])
                P0.append(pairs[b][1]); P1.append(pairs[b][0])
            else:
                P0.append(pairs[a][1]); P1.append(pairs[a][0])
                P0.append(pairs[b][0]); P1.append(pairs[b][1])
        m0 = np.zeros(16807, dtype=bool); m1 = np.zeros(16807, dtype=bool)
        for u in P0: m0[adj[u]] = True
        for u in P1: m1[adj[u]] = True
        dr = sum(1 for x in rotX_ids if m0[x] and m1[x])
        if dr < min_dr10: min_dr10 = dr
        if dr <= 2:
            nN = sum(1 for x in rotX_ids if not m0[x] and not m1[x])
            log(f"  [b=10 sm={sm:02d} vs fixed rotX] forb={int(np.sum(m0&m1))} drop={dr} N={nN}")
    log(f"  b=10 vs fixed rotX min_drop = {min_dr10}")

    # Check ALL 160 b=9 splits directly against rotX_ids!
    best9_rotX = 999
    for drop_i in range(10):
        rem = [i for i in range(10) if i != drop_i]
        for bm in range(512):
            if bm > (511 ^ bm): continue
            p0_alts = [pairs[rem[k]][1] for k in range(9) if ((bm >> k) & 1) == 0]
            p1_alts = [pairs[rem[k]][1] for k in range(9) if ((bm >> k) & 1) == 1]
            if not (verify_indep5_ids(p0_alts, adj) and verify_indep5_ids(p1_alts, adj)):
                continue
            P0 = [pairs[rem[k]][1] if ((bm >> k) & 1) == 0 else pairs[rem[k]][0] for k in range(9)]
            P1 = [pairs[rem[k]][0] if ((bm >> k) & 1) == 0 else pairs[rem[k]][1] for k in range(9)]
            m0 = np.zeros(16807, dtype=bool); m1 = np.zeros(16807, dtype=bool)
            for u in P0: m0[adj[u]] = True
            for u in P1: m1[adj[u]] = True
            dr = sum(1 for x in rotX_ids if m0[x] and m1[x])
            if dr < best9_rotX: best9_rotX = dr
            if dr == 0:
                B9 = X_set - set(pairs[i][0] for i in rem)
                I0 = sorted(B9 | set(P0)); I1 = sorted(B9 | set(P1))
                ev = evaluate_triple(I0, I1, rotX_ids, adj)
                br, bd = eval_exact_deep_bpz(ev["w5"])
                log(f"  *** INSTANT BOOM!! b=9 ZERO-DROP ON X_tandon!! drop_i={drop_i} bm={bm} w5={ev['w5']} deep_BPZ={br:.9f} [{bd}] ***")
                ev["bpz_rate"] = br; ev["bpz_desc"] = bd; ev["I0_ids"] = I0; ev["I1_ids"] = I1; ev["X_ids"] = rotX_ids
                ev["BEATS_WAVE25"] = True
                save_breakthrough(f"INSTANT_XT_b9_d{drop_i}_m{bm}", ev)
    log(f"  ALL 160 b=9 splits vs fixed rotX: best_drop = {best9_rotX}")

    # 2. DUAL EXACT CP-SAT: FIXED X = rotX_ids (phase-locked!), BOTH I0 and I1 FREE on B_5(X_tandon) K=2,3,4 + cov<=2!
    al_X = align_b5_to_ref367(Xt)
    pts_X = np.array(al_X["pts_real"], dtype=np.float64)
    corners = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T

    def get_pool(K_box, max_cov):
        s = set(X_ids)
        for u in np.where(cov <= max_cov)[0]:
            s.add(int(u))
        for m in range(len(pts_X)):
            x = pts_X[m]; fl = np.floor(x); frac = x - fl
            d2 = np.sum((corners - frac[None, :]) ** 2, axis=1)
            for idx in np.argsort(d2)[:K_box]:
                s.add(encode5(tuple(int((fl[j] + corners[idx, j]) % 7) for j in range(5))))
        return sorted(s)

    pool_K2_c2 = get_pool(2, 2)   # ~1020 verts (includes ALL 10 cov==1 + ALL 260 cov==2!)
    pool_K3_c2 = get_pool(3, 2)   # ~1350 verts
    pool_K4_c2 = get_pool(4, 2)   # ~1650 verts
    log(f"[Phase-Locked Pools around X_tandon] K2+c2={len(pool_K2_c2)}, K3+c2={len(pool_K3_c2)}, K4+c2={len(pool_K4_c2)}")

    # Build baseR5-equivalent hint inside X_tandon (drop ports 5 and 9 from split 0!)
    rem8 = [i for i in range(10) if i not in (adj_pairs[2][1], adj_pairs[4][1])]
    # Actually just let CP-SAT solve cleanly!
    tasks = [
        ("K2c2_367_367_b9",  pool_K2_c2, 367, 367, 9,  200, 15, 25.0),
        ("K2c2_367_367_b8N", pool_K2_c2, 367, 367, 8,   10, 500, 20.0),
        ("K2c2_367_366_b12", pool_K2_c2, 367, 366, 12, 200, 20, 25.0),
        ("K2c2_367_365_b16", pool_K2_c2, 367, 365, 16, 200, 20, 25.0),
        ("K2c2_367_364_b20", pool_K2_c2, 367, 364, 20, 200, 20, 25.0),
        ("K3c2_367_367_b9",  pool_K3_c2, 367, 367, 9,  200, 15, 35.0),
        ("K3c2_367_365_b16", pool_K3_c2, 367, 365, 16, 200, 20, 35.0),
        ("K4c2_367_367_b9",  pool_K4_c2, 367, 367, 9,  200, 15, 45.0),
    ]
    for tag, pool, a0, a1, b0, wb, wN, tmax in tasks:
        ev, sname, el, M = solve_dual_both_free(rotX_ids, pool, adj, a0, a1, b0, w_b=wb, w_N=wN, max_time=tmax)
        if ev is None:
            log(f"  [{tag:18s} V={M}] {sname} ({el:.1f}s)")
        else:
            log(f"  [{tag:18s} V={M}] {sname} ({el:.1f}s) w5={ev['w5']} a=({ev['a0']},{ev['a1']}) "
                f"I10={ev['I10_asym']} deep_BPZ={ev['bpz_rate']:.9f} [{ev['bpz_desc']}] BEATS={ev['BEATS_WAVE25']}")
            if ev["BEATS_WAVE25"]:
                save_breakthrough(f"PHASELOCK_{tag}", ev)


if __name__ == "__main__":
    main()
