#!/usr/bin/env python3
"""
d5_coupled_elastic_h6.py
COUPLED ELASTIC-CRYSTAL CONSTANT-367 H_6 & SPLIT-PORT VENN SOLVER!

Breakthrough over both forward hard-hole LNS (which froze after dropping hits -> 360)
and inverse hard-zero-hit LNS (which froze at h=0):
  - Starts with THREE certified non-baseR5 M=367 crystals (I_1, I_2, I_3) with h in [5..12]
    and small initial hits = |I_3 cap F_H6| ~ 3..8 (from 360-orientation 5D FFT!).
  - NEVER drops |I_2| or |I_3| below 367!
  - Alternates TWO exact 2-slice / 3-slice / 5D-ball CP-SAT elastic crystal moves at CONSTANT M=367:
      * Half-Step B (Elastic I_3 slide, fixed I_1, I_2):
          Maximize 1,000,000*|I_3| - 20,000*|I_3 cap F_H6| - 120*|I_3 cap U_any| - pen
          -> Slides 4D hyperplanes / 5D balls of I_3 to EJECT hits out of F_H6 while keeping |I_3|=367!
      * Half-Step A (Elastic I_2 slide, fixed I_1, I_3, preserving h >= h_min):
          Soft hit variable hit_z >= d_z + a_z - 1 penalized by -20,000!
          Maximize 1,000,000*|I_2| - 20,000*sum(hit_z) + w_h*h - 120*(|A|+|D|)
          -> Slides (H, V) out of I_3's way while preserving |I_2|=367 and growing h!
  - Once hits == 0, automatically crushes excess (A + D) toward the Balanced-Swap optimum,
    evaluating exact CLARABEL SDP vartheta_w(H_6), vartheta_w(V_r), and concrete big-int s2a!
"""
import json
import multiprocessing as mp
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

from split_port_venn_extractor import (
    make_space,
    closed_nbrs_set,
    connected_swap_pockets,
    lovasz_theta_weighted,
    build_exact_venn_graph,
    evaluate_h6_baseline,
)

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound

D = 5
N, POW7, COORDS, OFFS, BITS5 = make_space(D)
SLICE_VERTS = [[np.where(COORDS[:, c] == r)[0].astype(np.int32) for r in range(7)] for c in range(D)]

def closed_nbrs(v):
    return (((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)

def verify_indep(vs):
    if len(set(vs)) != len(vs):
        return False
    arr = COORDS[vs]
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    cl = np.all(dist <= 1, axis=2)
    np.fill_diagonal(cl, False)
    return not np.any(cl)

def verify_h6_strict(B, N0, A, D0, H, V):
    atoms = {"B": B, "N": N0, "A": A, "D": D0, "H": H, "V": V}
    for nm, vs in atoms.items():
        if not verify_indep(vs):
            return False, f"atom {nm} not indep"
    nbrs = {nm: closed_nbrs_set(vs, COORDS, OFFS, POW7) for nm, vs in atoms.items()}
    for u, v in [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]:
        if len(atoms[u]) > 0 and np.any(nbrs[v][atoms[u]]):
            return False, f"sep({u},{v}) violated"
    return True, "OK"

def build_cliques(U):
    m = len(U)
    c_coords = (COORDS[U][:, None, :] - BITS5[None, :, :]) % 7
    cube_ids = (c_coords * POW7[None, None, :]).sum(axis=2)
    cubes = {}
    for i in range(m):
        row = cube_ids[i]
        for b in range(32):
            cid = int(row[b])
            lst = cubes.get(cid)
            if lst is None:
                cubes[cid] = [i]
            else:
                lst.append(i)
    return {tuple(lst) for lst in cubes.values() if len(lst) >= 2}

def harvest_swaps_worker(args):
    bi, I1, seed = args
    rng = np.random.default_rng(seed)
    M = len(I1)
    s_arr = np.asarray(I1, dtype=np.int32)
    in_I1 = np.zeros(N, dtype=np.bool_)
    in_I1[s_arr] = True
    base_blk = np.zeros(N, dtype=np.int16)
    for v in I1:
        base_blk[closed_nbrs(v)] += 1

    found = []
    seen = {tuple(sorted(I1))}
    windows = [(c, r0) for c in range(D) for r0 in range(7)]
    rng.shuffle(windows)
    for (c, r0) in windows[:16]:
        win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
        old_w = [int(v) for v in win if in_I1[v]]
        blk = base_blk.copy()
        for v in old_w:
            blk[closed_nbrs(v)] -= 1
        U = win[blk[win] == 0]
        m = len(U)
        k_old = len(old_w)
        oset = set(old_w)
        old_idx = [i for i, u in enumerate(U) if int(u) in oset]
        if len(old_idx) != k_old:
            continue
        clqs = build_cliques(U)

        for (h_lo, h_hi) in ((5, 7), (6, 9), (8, 12)):
            model = cp_model.CpModel()
            x = [model.NewBoolVar(f"x{i}") for i in range(m)]
            for clq in clqs:
                if len(clq) == 2:
                    model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
                else:
                    model.AddAtMostOne([x[i] for i in clq])
            model.Add(sum(x) >= k_old)
            kept_old = sum(x[i] for i in old_idx)
            model.Add(kept_old <= k_old - h_lo)
            model.Add(kept_old >= k_old - h_hi)

            anchor = COORDS[old_w[int(rng.integers(0, k_old))]]
            ud = np.abs(COORDS[U] - anchor[None, :])
            ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
            coeffs = [100000 + (int(ul1[i]) * 6 if int(u) in oset else -int(ul1[i]) * 4 + int(rng.integers(0, 10)))
                      for i, u in enumerate(U)]
            model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = 0.55
            solver.parameters.num_search_workers = 1
            solver.parameters.random_seed = int(rng.integers(1, 1000000))
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
                I2 = sorted((set(I1) - oset) | set(chosen))
                key = tuple(I2)
                if key not in seen and len(I2) == M and verify_indep(I2):
                    seen.add(key)
                    H = sorted(set(I1) - set(I2))
                    V = sorted(set(I2) - set(I1))
                    nH = closed_nbrs_set(H, COORDS, OFFS, POW7)
                    nV = closed_nbrs_set(V, COORDS, OFFS, POW7)
                    found.append((len(H), int((nH & nV).sum()), int((nH | nV).sum()), I2))
    return bi, found

def coupled_elastic_worker(args):
    wid, pid, h_min, I1, I2_init, I3_init, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    M = len(I1)
    I1_set = set(I1)
    in_I1 = np.zeros(N, dtype=np.bool_)
    in_I1[I1] = True

    # State for I2 and I3 (BOTH stay at EXACT size M = 367 at every step!)
    I2 = list(I2_init)
    in_I2 = np.zeros(N, dtype=np.bool_)
    blk2 = np.zeros(N, dtype=np.int16)
    pen2 = np.zeros(N, dtype=np.int32)
    for v in I2:
        in_I2[v] = True
        blk2[closed_nbrs(v)] += 1

    I3 = list(I3_init)
    in_I3 = np.zeros(N, dtype=np.bool_)
    blk3 = np.zeros(N, dtype=np.int16)
    pen3 = np.zeros(N, dtype=np.int32)
    for v in I3:
        in_I3[v] = True
        blk3[closed_nbrs(v)] += 1

    def add2(vs):
        for v in vs:
            in_I2[v] = True; I2.append(v); blk2[closed_nbrs(v)] += 1
    def rem2(vs):
        vset = set(vs)
        for v in vs:
            in_I2[v] = False; blk2[closed_nbrs(v)] -= 1
        I2[:] = [u for u in I2 if u not in vset]
    def add3(vs):
        for v in vs:
            in_I3[v] = True; I3.append(v); blk3[closed_nbrs(v)] += 1
    def rem3(vs):
        vset = set(vs)
        for v in vs:
            in_I3[v] = False; blk3[closed_nbrs(v)] -= 1
        I3[:] = [u for u in I3 if u not in vset]

    def get_metrics():
        s2 = set(I2)
        B = sorted(I1_set & s2)
        H = sorted(I1_set - s2)
        V = sorted(s2 - I1_set)
        nH = closed_nbrs_set(H, COORDS, OFFS, POW7)
        nV = closed_nbrs_set(V, COORDS, OFFS, POW7)
        F_h6 = nH & nV
        U_any = nH | nV
        hit_vs = [z for z in I3 if F_h6[z]]
        N_s = [z for z in I3 if not U_any[z]]
        A_s = [z for z in I3 if nV[z] and not nH[z]]
        D_s = [z for z in I3 if nH[z] and not nV[z]]
        w6 = [len(B), len(N_s), len(A_s), len(D_s), len(H), len(V)]
        return w6, hit_vs, B, H, V, nH, nV, F_h6, U_any

    w6, hit_vs, B, H, V, nH, nV, F_h6, U_any = get_metrics()
    best_hits = len(hit_vs)
    best_th = float(M)
    best_s2a = float(M) ** 0.2
    best_snapshot = (list(I2), list(I3), list(w6), best_hits)
    iters = 0
    stag = 0

    def evaluate_and_log(tag):
        nonlocal best_hits, best_th, best_s2a, best_snapshot, stag
        w6_n, hvs, B_n, H_n, V_n, nH_n, nV_n, F_n, U_n = get_metrics()
        nhits = len(hvs)
        th_h6, _, _ = evaluate_h6_baseline(B_n, [(H_n, V_n)], I3, COORDS, OFFS, POW7) if H_n else (float(M), w6_n, nhits)
        r_h6 = th_h6 ** 0.2
        s2a_r = float(M) ** 0.2
        if nhits == 0 and len(H_n) >= 2:
            s2a_info = project_h6_s2a_concrete_lower_bound(w6_n, d_base=5, max_k=68)
            s2a_r = float(s2a_info["best_rate"])

        improved = False
        if nhits < best_hits:
            best_hits = nhits
            improved = True
        if th_h6 > best_th + 1e-6 or s2a_r > best_s2a + 1e-8:
            best_th = max(best_th, th_h6)
            best_s2a = max(best_s2a, s2a_r)
            best_snapshot = (list(I2), list(I3), list(w6_n), nhits)
            improved = True
        elif nhits == best_hits and best_hits > 0 and (w6_n[1] > best_snapshot[2][1]):
            best_snapshot = (list(I2), list(I3), list(w6_n), nhits)

        if improved:
            stag = 0
            el = time.time() - t0
            flag = ""
            if s2a_r > 3.258840066218353:
                flag = " 🔥🔥🔥 WORLD RECORD BREAK (s2a > 3.2588400662)!! 🔥🔥🔥"
            elif r_h6 > 3.260:
                flag = " *** PIERCES 3.260!! ***"
            elif r_h6 > 3.259317:
                flag = " *** PIERCES baseR5 3.259317!! ***"
            print(f"  [{el:5.1f}s] W{wid:02d}(P{pid} {tag}) hits={nhits:2d} w6={w6_n} | "
                  f"th={th_h6:.6f}(r={r_h6:.6f}) | s2a={s2a_r:.8f}{flag}", flush=True)
        else:
            stag += 1
        return w6_n, hvs, F_n, U_n

    while time.time() - t0 < duration_sec:
        iters += 1
        w6, hit_vs, B, H, V, nH, nV, F_h6, U_any = get_metrics()
        nhits = len(hit_vs)

        # 65% Half-Step B (Elastic I_3 slide targeting hits or U_any at CONSTANT |I_3|=367!)
        # 35% Half-Step A (Elastic I_2 slide dodging I_3 hits at CONSTANT |I_2|=367 and h >= h_min!)
        do_I3 = (rng.random() < 0.68)

        if do_I3:
            # Anchor window directly onto a hit vertex (if hits > 0) or a U_any vertex (if hits == 0)!
            if nhits > 0 and rng.random() < 0.80:
                anchor = hit_vs[int(rng.integers(0, nhits))]
            else:
                u_vs = [z for z in I3 if U_any[z]]
                anchor = u_vs[int(rng.integers(0, len(u_vs)))] if (u_vs and rng.random() < 0.75) else I3[int(rng.integers(0, M))]

            r_w = rng.random()
            if r_w < 0.58:
                # 2-slice hyperplane covering anchor!
                c = int(rng.integers(0, D))
                r0 = (int(COORDS[anchor, c]) - int(rng.integers(0, 2))) % 7
                win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
                old_w = [int(v) for v in win if in_I3[v]]
                rem3(old_w)
                U = win[blk3[win] == 0]
                tlim = 0.55
            elif r_w < 0.85:
                # 5D spherical ball around anchor!
                c0 = COORDS[anchor]
                s_arr = np.asarray(I3, dtype=np.int32)
                diff = np.abs(COORDS[s_arr] - c0[None, :])
                l1 = np.minimum(diff, 7 - diff).sum(axis=1) * 3 + np.minimum(diff, 7 - diff).max(axis=1) * 2
                k_drop = min(M - 1, int(rng.integers(32, 52)))
                idx_drop = np.argpartition(l1, k_drop)[:k_drop]
                old_w = [int(s_arr[i]) for i in idx_drop]
                rem3(old_w)
                U = np.where(blk3 == 0)[0].astype(np.int32)
                if len(U) > 540:
                    ud = np.abs(COORDS[U] - c0[None, :])
                    ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
                    U = U[np.argpartition(ul1, 540)[:540]]
                    U = np.unique(np.concatenate([U, np.asarray(old_w, dtype=np.int32)]))
                tlim = 0.55
            else:
                # 3-slice deep hyperplane covering anchor!
                c = int(rng.integers(0, D))
                r0 = (int(COORDS[anchor, c]) - 1) % 7
                win = np.concatenate([SLICE_VERTS[c][(r0 + k) % 7] for k in range(3)])
                old_w = [int(v) for v in win if in_I3[v]]
                rem3(old_w)
                U = win[blk3[win] == 0]
                tlim = 0.95

            m = len(U)
            k_old = len(old_w)
            clqs = build_cliques(U)
            model = cp_model.CpModel()
            x = [model.NewBoolVar(f"x{i}") for i in range(m)]
            for clq in clqs:
                if len(clq) == 2:
                    model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
                else:
                    model.AddAtMostOne([x[i] for i in clq])
            model.Add(sum(x) >= k_old)

            oset = set(old_w)
            for i, u in enumerate(U):
                model.AddHint(x[i], 1 if int(u) in oset else 0)

            # Soft-penalty elastic objective: NEVER lose 1 vertex (1,000,000), CRUSH F_h6 hits (-25,000), CRUSH U_any (-150)!
            # Add gentle breakout pen3 so plateau sliding keeps moving across the torus!
            pen_scale = 8 if nhits > 0 else 4
            coeffs = [
                1000000
                - (25000 if F_h6[u] else 0)
                - (150 if U_any[u] else 0)
                - min(int(pen3[u]), 40) * pen_scale
                - int(rng.integers(0, 12))
                for u in U
            ]
            model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = float(tlim)
            solver.parameters.num_search_workers = 1
            solver.parameters.random_seed = int(rng.integers(1, 1000000))
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
                if len(chosen) == k_old:
                    old_h = sum(1 for v in old_w if F_h6[v])
                    new_h = sum(1 for v in chosen if F_h6[v])
                    # Never let hits increase once <= 2 (or allow +1 only if stuck for > 18 steps!)
                    if new_h <= old_h or (nhits > 0 and stag >= 18 and new_h <= old_h + 1):
                        add3(chosen)
                        evaluate_and_log("I3")
                    else:
                        add3(old_w)
                        stag += 1
                else:
                    add3(old_w)
                    stag += 1
            else:
                add3(old_w)
                stag += 1

            for u in I3:
                pen3[u] += 1
            if pen3.max() > 40:
                pen3 >>= 1

        else:
            # Half-Step A: Elastic I_2 slide (fixed I_1, I_3), preserving |I_2| = 367 and h >= h_min!
            # Anchor window near hit_vs (or near H/V)!
            if nhits > 0:
                anchor = hit_vs[int(rng.integers(0, nhits))]
            else:
                anchor = H[int(rng.integers(0, len(H)))] if H else I1[0]

            c = int(rng.integers(0, D))
            r0 = (int(COORDS[anchor, c]) - int(rng.integers(0, 2))) % 7
            win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
            old_w = [int(v) for v in win if in_I2[v]]
            rem2(old_w)
            U = win[blk2[win] == 0]
            m = len(U)
            k_old = len(old_w)
            if m == 0:
                add2(old_w)
                continue

            # Precompute z_of_u ONLY for current I_3!
            U_mask = np.zeros(N, dtype=np.bool_)
            U_mask[U] = True
            H_out = [v for v in I1 if (not in_I2[v]) and (not U_mask[v])]
            V_out = [v for v in I2 if not in_I1[v]]
            nH_out = closed_nbrs_set(H_out, COORDS, OFFS, POW7)
            nV_out = closed_nbrs_set(V_out, COORDS, OFFS, POW7)

            # Map vertices of U to conflicting z_idx in I_3
            # Fast: for each z in I_3, check closed_nbrs(z) cap U!
            u_to_i = {int(u): i for i, u in enumerate(U)}
            H_vars = {}
            V_vars = {}
            for zi, z in enumerate(I3):
                for nb in closed_nbrs(z):
                    idx = u_to_i.get(int(nb))
                    if idx is not None:
                        if in_I1[int(nb)]:
                            H_vars.setdefault(zi, []).append(idx)
                        else:
                            V_vars.setdefault(zi, []).append(idx)

            clqs = build_cliques(U)
            model = cp_model.CpModel()
            x = [model.NewBoolVar(f"x{i}") for i in range(m)]
            for clq in clqs:
                if len(clq) == 2:
                    model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
                else:
                    model.AddAtMostOne([x[i] for i in clq])

            model.Add(sum(x) >= k_old)
            # Maintain h = |V_out| + sum_{v in U \ I1} x_v >= h_min!
            v_in_u = [i for i, u in enumerate(U) if not in_I1[int(u)]]
            need_v = max(0, h_min - len(V_out))
            if need_v > 0:
                model.Add(sum(x[i] for i in v_in_u) >= need_v)

            # Soft hit variables hit_z = (dz AND az), penalized by -25,000!
            hit_vars = []
            ad_vars = []
            active_zs = set(H_vars.keys()) | set(V_vars.keys())
            for zi in active_zs:
                z = I3[zi]
                ho = bool(nH_out[z])
                vo = bool(nV_out[z])
                hv = H_vars.get(zi, [])
                vv = V_vars.get(zi, [])
                if ho and vo:
                    continue  # already a fixed hit outside U
                elif ho:
                    # Already in N[H_out]: any v in vv triggers a hit!
                    if vv:
                        hz = model.NewBoolVar(f"hz{zi}")
                        for i in vv:
                            model.Add(hz >= x[i])
                        hit_vars.append(hz)
                elif vo:
                    # Already in N[V_out]: dropping any u in hv triggers a hit!
                    if hv:
                        hz = model.NewBoolVar(f"hz{zi}")
                        for i in hv:
                            model.Add(hz >= 1 - x[i])
                        hit_vars.append(hz)
                else:
                    dz = None
                    az = None
                    if hv:
                        dz = model.NewBoolVar(f"d{zi}")
                        for i in hv:
                            model.Add(dz >= 1 - x[i])
                        ad_vars.append(dz)
                    if vv:
                        az = model.NewBoolVar(f"a{zi}")
                        for i in vv:
                            model.Add(az >= x[i])
                        ad_vars.append(az)
                    if dz is not None and az is not None:
                        if nhits == 0:
                            # Lock hits == 0 strictly once achieved!
                            model.Add(dz + az <= 1)
                        else:
                            hz = model.NewBoolVar(f"hz{zi}")
                            model.Add(hz >= dz + az - 1)
                            hit_vars.append(hz)

            oset = set(old_w)
            for i, u in enumerate(U):
                model.AddHint(x[i], 1 if int(u) in oset else 0)

            obj_v = list(x) + hit_vars + ad_vars
            obj_c = [1000000 + (320 if not in_I1[int(u)] else 0) - min(int(pen2[u]), 30) * 4 - int(rng.integers(0, 8)) for u in U]
            obj_c += [-25000] * len(hit_vars)
            obj_c += [-110] * len(ad_vars)
            model.Maximize(cp_model.LinearExpr.WeightedSum(obj_v, obj_c))

            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = 0.65
            solver.parameters.num_search_workers = 1
            solver.parameters.random_seed = int(rng.integers(1, 1000000))
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
                if len(chosen) == k_old:
                    add2(chosen)
                    w6_tmp, hvs_tmp, *_ = get_metrics()
                    if len(hvs_tmp) <= nhits or (nhits > 0 and stag >= 18 and len(hvs_tmp) <= nhits + 1):
                        evaluate_and_log("I2")
                    else:
                        rem2(chosen); add2(old_w); stag += 1
                else:
                    add2(old_w); stag += 1
            else:
                add2(old_w); stag += 1

            for u in I2:
                pen2[u] += 1
            if pen2.max() > 40:
                pen2 >>= 1

    # Restore best_snapshot and do full zero-trust verification!
    bI2, bI3, bw6, bhits = best_snapshot
    assert verify_indep(I1) and verify_indep(bI2) and verify_indep(bI3)
    B_p, pockets = connected_swap_pockets(I1, bI2, COORDS)
    H_f = sorted(v for Hi, _ in pockets for v in Hi)
    V_f = sorted(v for _, Vi in pockets for v in Vi)
    th_h6, w6_f, hits_f = evaluate_h6_baseline(B_p, pockets, bI3, COORDS, OFFS, POW7)
    nH_f = closed_nbrs_set(H_f, COORDS, OFFS, POW7)
    nV_f = closed_nbrs_set(V_f, COORDS, OFFS, POW7)
    N_f = [z for z in bI3 if not nH_f[z] and not nV_f[z]]
    A_f = [z for z in bI3 if nV_f[z] and not nH_f[z]]
    D_f = [z for z in bI3 if nH_f[z] and not nV_f[z]]
    ok_h6, msg_h6 = verify_h6_strict(B_p, N_f, A_f, D_f, H_f, V_f)
    assert ok_h6, f"W{wid} strict H6 check failed: {msg_h6}"

    s2a_info = project_h6_s2a_concrete_lower_bound(w6_f, d_base=5, max_k=68)
    n_g, names, edges, weights, atoms = build_exact_venn_graph(B_p, pockets, bI3, COORDS, OFFS, POW7, merge_cap=16) if pockets else (1, ["B"], [], [M], [("B", B_p)])
    th_v = lovasz_theta_weighted(n_g, edges, weights) if pockets else float(M)

    return {
        "worker": int(wid), "pair_id": int(pid), "h_min": int(h_min), "iters": int(iters),
        "h": int(len(H_f)), "r_pockets": int(len(pockets)),
        "pocket_sizes": [int(len(pk[0])) for pk in pockets],
        "h6_weights": [int(x) for x in w6_f], "h6_hits": int(hits_f),
        "h6_vartheta_w": float(th_h6), "h6_rate": float(th_h6 ** 0.2),
        "s2a_rate": float(s2a_info["best_rate"]),
        "s2a_breaks_world_record": bool(s2a_info["breaks_certified_Theta_C7_record"]),
        "s2a_best_d": int(s2a_info.get("best_d", 0)),
        "venn_nv": int(n_g), "venn_vartheta_w": float(th_v), "venn_rate": float(th_v ** 0.2),
        "atom_names": names, "atom_weights": [int(x) for x in weights],
        "edges": [[int(u), int(v)] for u, v in edges],
        "h6_atoms": {"B": B_p, "N": N_f, "A": A_f, "D": D_f, "H": H_f, "V": V_f},
        "venn_atoms": {nm: [int(v) for v in vs] for nm, vs in atoms},
        "I1": [int(v) for v in sorted(I1)],
        "I2": [int(v) for v in sorted(bI2)],
        "I3": [int(v) for v in sorted(bI3)],
    }

def main():
    in_json = sys.argv[1]
    out_json = sys.argv[2]
    duration = float(sys.argv[3]) if len(sys.argv) > 3 else 85.0
    t0 = time.time()
    rng = np.random.default_rng(20263333)

    data = json.load(open(in_json))
    non_b5 = [w for w in data["witnesses"] if not w.get("is_baseR5", False)]
    M_max = max(w["size"] for w in non_b5)
    base_sets = [sorted(w["vertices"]) for w in non_b5 if w["size"] == M_max]
    print(f"[d5_coupled_elastic_h6] Phase 1: Harvesting compact h=5..12 swaps on {len(base_sets)} non-baseR5 M={M_max} sets...", flush=True)

    with mp.Pool(processes=min(12, len(base_sets))) as pool:
        h_res = pool.map(harvest_swaps_worker, [(bi, base_sets[bi], 44001 + bi * 1301) for bi in range(len(base_sets))])

    swaps = []
    for bi, lst in h_res:
        for h, fh6, uany, I2 in lst:
            swaps.append((fh6 / h, -h, fh6, uany, bi, base_sets[bi], I2))
    swaps.sort()
    print(f"  Harvested {len(swaps)} swaps in {time.time()-t0:.1f}s! Selecting 4 diverse targets (h=5, 6..7, 8, 8..12)...", flush=True)

    # Pick 4 targets: 1 at h=5 (tiny |F|=603 -> easiest hits->0!), 1 at h=6..7, 2 at h=8..12!
    chosen = []
    used = set()
    for lo, hi, want in ((5, 5, 1), (6, 7, 1), (8, 9, 2), (10, 14, 1)):
        for s in swaps:
            if len(chosen) >= 4:
                break
            if lo <= -s[1] <= hi:
                k = (-s[1], s[2], s[4])
                if k not in used:
                    used.add(k)
                    chosen.append(s)
                    want -= 1
                    if want == 0:
                        break
    for s in swaps:
        if len(chosen) >= 4:
            break
        k = (-s[1], s[2], s[4])
        if k not in used:
            used.add(k)
            chosen.append(s)

    # Phase 2: 400-orientation 5D FFT warm-start for I_3 (6.7M shifts!) skipping trivial identity overlaps!
    i3_cands = list(base_sets)
    for bi in range(len(base_sets)):
        c0 = COORDS[np.asarray(base_sets[bi], dtype=np.int32)]
        for _ in range(65):
            perm = rng.permutation(D)
            signs = rng.choice([-1, 1], size=D)
            cc = (c0[:, perm] * signs[None, :]) % 7
            i3_cands.append(sorted(int(v) for v in (cc * POW7[None, :]).sum(axis=1)))
    i3_ffts = [np.conj(np.fft.fftn(np.isin(np.arange(N), vs).astype(np.float64).reshape((7,)*D))) for vs in i3_cands]

    jobs = []
    wid = 0
    for pid, (rat, nh, fh6, uany, bi, I1, I2) in enumerate(chosen):
        h = -nh
        s1, s2 = set(I1), set(I2)
        H = sorted(s1 - s2); V = sorted(s2 - s1)
        nH = closed_nbrs_set(H, COORDS, OFFS, POW7)
        nV = closed_nbrs_set(V, COORDS, OFFS, POW7)
        F_h6 = nH & nV; U_any = nH | nV
        cost = np.zeros(N, dtype=np.float64); cost[U_any] = 1.0; cost[F_h6] = 1000.0
        F_cost = np.fft.fftn(cost.reshape((7,)*D))

        shifts = []
        for ic, F_ic in enumerate(i3_ffts):
            corr = np.rint(np.fft.ifftn(F_cost * F_ic).real).astype(np.int64).ravel()
            tmin = int(np.argmin(corr))
            shifts.append((int(corr[tmin]), ic, tmin))
        shifts.sort()

        picked = []
        for sc, ic, tmin in shifts:
            tc = COORDS[tmin]
            I3_sh = [int(v) for v in (((COORDS[i3_cands[ic]] + tc) % 7) * POW7).sum(axis=1)]
            # Skip near-identical copies of I1/I2 (want |I1 cap I3| <= 120 so I3 is a genuine distinct crystal!)
            if len(s1 & set(I3_sh)) > 120 or len(s2 & set(I3_sh)) > 120:
                continue
            picked.append((sc // 1000, sc % 1000, I3_sh))
            if len(picked) >= 3:
                break

        print(f"  Pair P{pid} (base[{bi}], h={h:2d}, |F_H6|={fh6:4d}): top-3 distinct-crystal FFT starts hits={[p[0] for p in picked]}, U_any={[p[1] for p in picked]}", flush=True)
        for hits0, u0, I3_sh in picked:
            jobs.append((wid, pid, h, I1, I2, I3_sh, duration, 66001 + wid * 7907))
            wid += 1

    print(f"\n[d5_coupled_elastic_h6] Phase 3: Launching {len(jobs)} Coupled Elastic-Crystal Constant-367 workers ({duration:.0f}s)...", flush=True)
    with mp.Pool(processes=min(12, len(jobs))) as pool:
        results = pool.map(coupled_elastic_worker, jobs)

    results.sort(key=lambda r: (-r["s2a_rate"], -r["h6_vartheta_w"], r["h6_hits"]))
    print(f"\n=== [d5_coupled_elastic_h6] FINAL RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in results:
        flag = ""
        if r["s2a_breaks_world_record"]:
            flag = " 🔥🔥🔥 WORLD RECORD BREAK!! 🔥🔥🔥"
        elif r["h6_rate"] > 3.260:
            flag = " *** > 3.260!! ***"
        elif r["h6_rate"] > 3.259317:
            flag = " *** > baseR5 3.259317!! ***"
        print(f"  W{r['worker']:02d}(P{r['pair_id']} h={r['h']:2d}): hits={r['h6_hits']:2d} w6={r['h6_weights']} | "
              f"H6_th={r['h6_vartheta_w']:.6f}(r={r['h6_rate']:.6f}) | V_{r['r_pockets']}_r={r['venn_rate']:.6f} | "
              f"s2a={r['s2a_rate']:.8f} (it={r['iters']}){flag}", flush=True)

    best_h6 = max(results, key=lambda r: r["h6_vartheta_w"])
    best_s2a = max(results, key=lambda r: r["s2a_rate"])
    best_venn = max(results, key=lambda r: r["venn_vartheta_w"])

    out = {
        "d": 5, "elapsed_sec": round(time.time() - t0, 2),
        "best_h6": best_h6, "best_s2a": best_s2a, "best_venn": best_venn,
        "summary": [{k: v for k, v in r.items() if k not in ("h6_atoms", "venn_atoms", "I1", "I2", "I3", "edges")} for r in results],
    }
    with open(out_json, "w") as f:
        json.dump(out, f)

    if best_s2a["s2a_breaks_world_record"]:
        wr_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_h6_WORLD_RECORD_WITNESS.json"
        with open(wr_path, "w") as wf:
            json.dump(best_s2a, wf)
        print(f"\n🔥🔥🔥 CERTIFIED WORLD RECORD WITNESS SAVED TO {wr_path}!! 🔥🔥🔥", flush=True)

if __name__ == "__main__":
    main()
