#!/usr/bin/env python3
"""
d5_adiabatic_3body_h6.py
3-BODY ADIABATIC ELASTIC-CRYSTAL H_6 RECORD-BREAKER FOR C_7^5!

Upgrades over 2-body coupled_elastic_h6:
  1. FULL 3-BODY ELASTICITY: ALL THREE M=367 crystals (I_1, I_2, AND I_3) move elastically
     via exact 2-slice / 3-slice / 5D-ball CP-SAT at constant |I_1| = |I_2| = |I_3| = 367!
     (Moving I_1 is completely symmetric to moving I_2 via swapping I_1 <-> I_2!)
  2. WARM-START FROM W00 (h=5, hits=1, [362, 344, 14, 8, 5, 5], r=3.258497, V_4 r=3.258606!)
     AND W03 (h=6, hits=4) AND fresh low-hit h=3..6 non-baseR5 triples!
  3. LASER-FOCUSED HIT TARGETING + TABU ESCAPE: when hits > 0, 90% of windows center directly
     on hit vertices z* (or their causal H/V blockers u*, v*) using 2-slice, 3-slice, and 5D balls!
  4. ADIABATIC PORT INFLATION: once hits == 0, polishes A+D down (crushing excess!) AND then
     adiabatically inflates h_min -> h_min + 1 (5 -> 6 -> 7 -> 8 -> 9 -> 10) while keeping
     hits -> 0 and immediately saving every world-record / > 3.259317 witness to disk!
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

class CrystalState:
    def __init__(self, verts):
        self.S = list(verts)
        self.in_S = np.zeros(N, dtype=np.bool_)
        self.blk = np.zeros(N, dtype=np.int16)
        self.pen = np.zeros(N, dtype=np.int32)
        for v in self.S:
            self.in_S[v] = True
            self.blk[closed_nbrs(v)] += 1

    def add(self, vs):
        for v in vs:
            self.in_S[v] = True
            self.S.append(v)
            self.blk[closed_nbrs(v)] += 1

    def rem(self, vs):
        vset = set(vs)
        for v in vs:
            self.in_S[v] = False
            self.blk[closed_nbrs(v)] -= 1
        self.S[:] = [u for u in self.S if u not in vset]

    def bump_pen(self):
        for u in self.S:
            self.pen[u] += 1
        if self.pen.max() > 45:
            self.pen >>= 1

def choose_window(cs, anchor, rng, allow_3slice=True):
    r_w = rng.random()
    M = len(cs.S)
    if r_w < 0.52:
        c = int(rng.integers(0, D))
        r0 = (int(COORDS[anchor, c]) - int(rng.integers(0, 2))) % 7
        win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
        old_w = [int(v) for v in win if cs.in_S[v]]
        cs.rem(old_w)
        U = win[cs.blk[win] == 0]
        return U, old_w, 0.70, "s2"
    elif r_w < 0.80 or not allow_3slice:
        c0 = COORDS[anchor]
        s_arr = np.asarray(cs.S, dtype=np.int32)
        diff = np.abs(COORDS[s_arr] - c0[None, :])
        dist = np.minimum(diff, 7 - diff)
        l1 = dist.sum(axis=1) * 3 + dist.max(axis=1) * 2
        k_drop = min(M - 1, int(rng.integers(36, 58)))
        idx_drop = np.argpartition(l1, k_drop)[:k_drop]
        old_w = [int(s_arr[i]) for i in idx_drop]
        cs.rem(old_w)
        U = np.where(cs.blk == 0)[0].astype(np.int32)
        if len(U) > 580:
            ud = np.abs(COORDS[U] - c0[None, :])
            ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
            U = U[np.argpartition(ul1, 580)[:580]]
            U = np.unique(np.concatenate([U, np.asarray(old_w, dtype=np.int32)]))
        return U, old_w, 0.75, "ball"
    else:
        c = int(rng.integers(0, D))
        r0 = (int(COORDS[anchor, c]) - 1) % 7
        win = np.concatenate([SLICE_VERTS[c][(r0 + k) % 7] for k in range(3)])
        old_w = [int(v) for v in win if cs.in_S[v]]
        cs.rem(old_w)
        U = win[cs.blk[win] == 0]
        return U, old_w, 1.30, "s3"

def elastic_move_I1_or_I2(cs_move, cs_other, cs_I3, h_min, nhits, lock_zero_hits, w_h, w_ad, anchor, stag, rng):
    """
    Symmetrically slide cs_move (either I_2 relative to I_1, or I_1 relative to I_2!)
    at constant |cs_move| = 367, preserving h >= h_min, minimizing hits (-30,000) and A+D (-w_ad),
    and rewarding swap growth (+w_h)!
    """
    U, old_w, tlim, wtag = choose_window(cs_move, anchor, rng, allow_3slice=(nhits <= 2))
    m = len(U)
    k_old = len(old_w)
    if m == 0:
        cs_move.add(old_w)
        return False

    U_mask = np.zeros(N, dtype=np.bool_)
    U_mask[U] = True
    # H_out = cs_other vertices NOT in cs_move_fixed and NOT in U
    # V_out = cs_move_fixed vertices NOT in cs_other
    H_out = [v for v in cs_other.S if (not cs_move.in_S[v]) and (not U_mask[v])]
    V_out = [v for v in cs_move.S if not cs_other.in_S[v]]
    nH_out = closed_nbrs_set(H_out, COORDS, OFFS, POW7)
    nV_out = closed_nbrs_set(V_out, COORDS, OFFS, POW7)

    u_to_i = {int(u): i for i, u in enumerate(U)}
    H_vars = {}
    V_vars = {}
    for zi, z in enumerate(cs_I3.S):
        for nb in closed_nbrs(z):
            idx = u_to_i.get(int(nb))
            if idx is not None:
                if cs_other.in_S[int(nb)]:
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
    v_in_u = [i for i, u in enumerate(U) if not cs_other.in_S[int(u)]]
    need_v = max(0, h_min - len(V_out))
    if need_v > 0:
        if len(v_in_u) < need_v:
            cs_move.add(old_w)
            return False
        model.Add(sum(x[i] for i in v_in_u) >= need_v)

    hit_vars = []
    ad_vars = []
    active_zs = set(H_vars.keys()) | set(V_vars.keys())
    for zi in active_zs:
        z = cs_I3.S[zi]
        ho = bool(nH_out[z])
        vo = bool(nV_out[z])
        hv = H_vars.get(zi, [])
        vv = V_vars.get(zi, [])
        if ho and vo:
            continue
        elif ho:
            if vv:
                if lock_zero_hits:
                    for i in vv:
                        model.Add(x[i] == 0)
                else:
                    hz = model.NewBoolVar(f"hz{zi}")
                    for i in vv:
                        model.Add(hz >= x[i])
                    hit_vars.append(hz)
        elif vo:
            if hv:
                if lock_zero_hits:
                    for i in hv:
                        model.Add(x[i] == 1)
                else:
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
                if lock_zero_hits:
                    model.Add(dz + az <= 1)
                else:
                    hz = model.NewBoolVar(f"hz{zi}")
                    model.Add(hz >= dz + az - 1)
                    hit_vars.append(hz)

    oset = set(old_w)
    for i, u in enumerate(U):
        model.AddHint(x[i], 1 if int(u) in oset else 0)

    pen_sc = 12 if stag >= 10 else 5
    obj_v = list(x) + hit_vars + ad_vars
    obj_c = [
        1000000
        + (int(w_h) if not cs_other.in_S[int(u)] else 0)
        - min(int(cs_move.pen[u]), 40) * pen_sc
        - int(rng.integers(0, 12))
        for u in U
    ]
    obj_c += [-30000] * len(hit_vars)
    obj_c += [-int(w_ad)] * len(ad_vars)
    model.Maximize(cp_model.LinearExpr.WeightedSum(obj_v, obj_c))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(tlim)
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = int(rng.integers(1, 1000000))
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
        if len(chosen) >= k_old:
            if len(chosen) > k_old:
                print(f"  🔥🔥🔥 BONUS DIRECT M={len(cs_move.S)+len(chosen)} RECORD!! 🔥🔥🔥", flush=True)
                cs_move.add(chosen)
                with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_record_368_plus.json", "w") as bf:
                    json.dump({"d": 5, "size": len(cs_move.S), "vertices": sorted(cs_move.S)}, bf)
                cs_move.rem(chosen)
                cs_move.add(old_w)
                return False
            cs_move.add(chosen)
            return True
    cs_move.add(old_w)
    return False

def adiabatic_worker(args):
    wid, seed_tag, h_start, inflate_goal, I1_init, I2_init, I3_init, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    M = len(I1_init)

    cs1 = CrystalState(I1_init)
    cs2 = CrystalState(I2_init)
    cs3 = CrystalState(I3_init)

    def eval_full():
        s1, s2 = set(cs1.S), set(cs2.S)
        B = sorted(s1 & s2)
        H = sorted(s1 - s2)
        V = sorted(s2 - s1)
        nH = closed_nbrs_set(H, COORDS, OFFS, POW7)
        nV = closed_nbrs_set(V, COORDS, OFFS, POW7)
        F_h6 = nH & nV
        U_any = nH | nV
        hit_vs = [z for z in cs3.S if F_h6[z]]
        N_s = [z for z in cs3.S if not U_any[z]]
        A_s = [z for z in cs3.S if nV[z] and not nH[z]]
        D_s = [z for z in cs3.S if nH[z] and not nV[z]]
        w6 = [len(B), len(N_s), len(A_s), len(D_s), len(H), len(V)]
        return w6, hit_vs, B, H, V, nH, nV, F_h6, U_any

    w6, hit_vs, B, H, V, nH, nV, F_h6, U_any = eval_full()
    h_min = max(h_start, len(H))
    best_hits = len(hit_vs)
    best_th = float(M)
    best_s2a = float(M) ** 0.2
    best_zero_snap = None
    best_overall_snap = (list(cs1.S), list(cs2.S), list(cs3.S), list(w6), best_hits)
    zero_polish_steps = 0
    iters = 0
    stag = 0

    def check_progress(move_tag):
        nonlocal best_hits, best_th, best_s2a, best_zero_snap, best_overall_snap, stag, zero_polish_steps, h_min
        w6_n, hvs, B_n, H_n, V_n, nH_n, nV_n, F_n, U_n = eval_full()
        nh = len(hvs)
        th_h6, _, _ = evaluate_h6_baseline(B_n, [(H_n, V_n)], cs3.S, COORDS, OFFS, POW7) if H_n else (float(M), w6_n, nh)
        r_h6 = th_h6 ** 0.2
        s2a_r = float(M) ** 0.2
        s2a_br = False
        if len(H_n) >= 2 and (nh == 0 or sum(w6_n[1:4]) >= M - 2):
            s2i = project_h6_s2a_concrete_lower_bound(w6_n, d_base=5, max_k=68)
            s2a_r = float(s2i["best_rate"])
            s2a_br = bool(s2i["breaks_certified_Theta_C7_record"])

        is_new = False
        if nh < best_hits:
            best_hits = nh
            is_new = True
        if th_h6 > best_th + 1e-6 or s2a_r > best_s2a + 1e-8:
            best_th = max(best_th, th_h6)
            best_s2a = max(best_s2a, s2a_r)
            best_overall_snap = (list(cs1.S), list(cs2.S), list(cs3.S), list(w6_n), nh)
            if nh == 0:
                best_zero_snap = best_overall_snap
            is_new = True
        elif nh == 0 and best_zero_snap is None:
            best_zero_snap = (list(cs1.S), list(cs2.S), list(cs3.S), list(w6_n), 0)
            is_new = True

        if is_new:
            stag = 0
            el = time.time() - t0
            flag = ""
            if s2a_br:
                flag = " 🔥🔥🔥 WORLD RECORD BREAK (s2a > 3.2588400662)!! 🔥🔥🔥"
            elif r_h6 > 3.260:
                flag = " *** PIERCES 3.260!! ***"
            elif r_h6 > 3.259317:
                flag = " *** PIERCES baseR5 3.259317!! ***"
            print(f"  [{el:5.1f}s] W{wid:02d}({seed_tag} {move_tag} hmin={h_min}) hits={nh} w6={w6_n} | "
                  f"th={th_h6:.6f}(r={r_h6:.6f}) | s2a={s2a_r:.8f}{flag}", flush=True)

            # Immediately save certified zero-hit witness if it pierces 3.259317 or breaks WR!
            if nh == 0 and (r_h6 > 3.259317 or s2a_br):
                N_s = [z for z in cs3.S if not U_n[z]]
                A_s = [z for z in cs3.S if nV_n[z] and not nH_n[z]]
                D_s = [z for z in cs3.S if nH_n[z] and not nV_n[z]]
                ok_s, _ = verify_h6_strict(B_n, N_s, A_s, D_s, H_n, V_n)
                if ok_s:
                    fname = "d5_h6_WORLD_RECORD_LIVE.json" if s2a_br else f"d5_h6_PIERCE_32593_w{wid}.json"
                    with open(f"/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/{fname}", "w") as wf:
                        json.dump({
                            "worker": wid, "seed_tag": seed_tag, "h6_weights": w6_n, "hits": 0,
                            "h6_vartheta_w": th_h6, "h6_rate": r_h6, "s2a_rate": s2a_r,
                            "breaks_WR": s2a_br,
                            "h6_atoms": {"B": B_n, "N": N_s, "A": A_s, "D": D_s, "H": H_n, "V": V_n},
                            "I1": sorted(cs1.S), "I2": sorted(cs2.S), "I3": sorted(cs3.S),
                        }, wf)
        else:
            stag += 1

        # Adiabatic Port Inflation! Once we stay at hits==0 for 12 polish steps, inflate h_min -> h_min + 1!
        if nh == 0:
            zero_polish_steps += 1
            if zero_polish_steps >= 14 and h_min < inflate_goal:
                h_min += 1
                zero_polish_steps = 0
                stag = 0
                el = time.time() - t0
                print(f"  [{el:5.1f}s] W{wid:02d} >>> ADIABATIC INFLATE h_min -> {h_min} (best_th={best_th:.5f}, s2a={best_s2a:.7f})!", flush=True)
        return nh

    while time.time() - t0 < duration_sec:
        iters += 1
        w6, hit_vs, B, H, V, nH, nV, F_h6, U_any = eval_full()
        nhits = len(hit_vs)

        # Decide which body moves: 46% I_3, 27% I_2, 27% I_1!
        # If len(H) < h_min (just inflated!), move I_1 or I_2 immediately to inflate h!
        need_inflate = (len(H) < h_min)
        r_body = rng.random()
        if (not need_inflate) and r_body < 0.46:
            # Elastic I_3 slide!
            if nhits > 0 and rng.random() < 0.88:
                anchor = hit_vs[int(rng.integers(0, nhits))]
            else:
                u_vs = [z for z in cs3.S if U_any[z]]
                anchor = u_vs[int(rng.integers(0, len(u_vs)))] if (u_vs and rng.random() < 0.80) else cs3.S[int(rng.integers(0, M))]

            U, old_w, tlim, wtag = choose_window(cs3, anchor, rng, allow_3slice=True)
            m = len(U); k_old = len(old_w)
            if m == 0:
                cs3.add(old_w); continue
            clqs = build_cliques(U)
            model = cp_model.CpModel()
            x = [model.NewBoolVar(f"x{i}") for i in range(m)]
            for clq in clqs:
                if len(clq) == 2:
                    model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
                else:
                    model.AddAtMostOne([x[i] for i in clq])
            model.Add(sum(x) >= k_old)
            if nhits == 0:
                # Strictly lock hits == 0 while polishing I_3!
                for i, u in enumerate(U):
                    if F_h6[u]:
                        model.Add(x[i] == 0)

            oset = set(old_w)
            for i, u in enumerate(U):
                model.AddHint(x[i], 1 if int(u) in oset else 0)

            pen_sc = 16 if stag >= 10 else 6
            coeffs = [
                1000000
                - (35000 if F_h6[u] else 0)
                - (200 if U_any[u] else 0)
                - min(int(cs3.pen[u]), 45) * pen_sc
                - int(rng.integers(0, 14))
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
                    # Allow 1-step tabu escape (+1 hit) if stuck at hits > 0 for >= 15 steps!
                    if new_h <= old_h or (nhits > 0 and stag >= 15 and new_h <= old_h + 1):
                        cs3.add(chosen)
                        check_progress(f"I3/{wtag}")
                    else:
                        cs3.add(old_w); stag += 1
                else:
                    cs3.add(old_w); stag += 1
            else:
                cs3.add(old_w); stag += 1
            cs3.bump_pen()

        else:
            # Elastic I_2 or I_1 slide (completely symmetric!)
            move_I2 = (rng.random() < 0.5)
            cs_m = cs2 if move_I2 else cs1
            cs_o = cs1 if move_I2 else cs2
            mtag = "I2" if move_I2 else "I1"

            # Anchor right onto a hit vertex z* (or a vertex of V/H conflicting with z*!)
            if nhits > 0 and rng.random() < 0.85:
                z_star = hit_vs[int(rng.integers(0, nhits))]
                # Pick a causal blocker in V (if moving I2) or H (if moving I1) or z_star itself!
                target_port = V if move_I2 else H
                if target_port and rng.random() < 0.6:
                    c_z = COORDS[z_star]
                    p_arr = np.asarray(target_port, dtype=np.int32)
                    diff = np.abs(COORDS[p_arr] - c_z[None, :])
                    close = np.all(np.minimum(diff, 7 - diff) <= 1, axis=1)
                    caus = p_arr[close]
                    anchor = int(caus[int(rng.integers(0, len(caus)))]) if len(caus) > 0 else z_star
                else:
                    anchor = z_star
            else:
                # Near existing swap pocket or random (to inflate / polish!)
                target_port = V if move_I2 else H
                if target_port and rng.random() < 0.55:
                    anchor = target_port[int(rng.integers(0, len(target_port)))]
                else:
                    anchor = cs_m.S[int(rng.integers(0, M))]

            prev_S = list(cs_m.S)
            # When inflating (len(H) < h_min), unlock zero hits briefly so h can jump +1 (and then relax hits -> 0)!
            lock_z = (nhits == 0 and not need_inflate and zero_polish_steps < 12)
            # Strong w_h reward so h grows cleanly whenever excess is low!
            w_h = 650 if (need_inflate or nhits == 0) else 320
            w_ad = 115
            ok_m = elastic_move_I1_or_I2(cs_m, cs_o, cs3, h_min, nhits, lock_z, w_h, w_ad, anchor, stag, rng)
            if ok_m:
                _, hvs_after, *_ = eval_full()
                new_nh = len(hvs_after)
                accept = (new_nh <= nhits) or (need_inflate and new_nh <= 2) or (nhits > 0 and stag >= 15 and new_nh <= nhits + 1)
                if accept:
                    check_progress(mtag)
                else:
                    # Revert
                    cs_m.rem(list(cs_m.S))
                    cs_m.add(prev_S)
                    stag += 1
            else:
                stag += 1
            cs_m.bump_pen()

    # Final strict verification on best snapshot (preferring best_zero_snap if any!)
    snap = best_zero_snap if best_zero_snap is not None else best_overall_snap
    bI1, bI2, bI3, _, _ = snap
    assert verify_indep(bI1) and verify_indep(bI2) and verify_indep(bI3)
    B_p, pockets = connected_swap_pockets(bI1, bI2, COORDS)
    H_f = sorted(v for Hi, _ in pockets for v in Hi)
    V_f = sorted(v for _, Vi in pockets for v in Vi)
    th_h6, w6_f, hits_f = evaluate_h6_baseline(B_p, pockets, bI3, COORDS, OFFS, POW7)
    nH_f = closed_nbrs_set(H_f, COORDS, OFFS, POW7)
    nV_f = closed_nbrs_set(V_f, COORDS, OFFS, POW7)
    N_f = [z for z in bI3 if not nH_f[z] and not nV_f[z]]
    A_f = [z for z in bI3 if nV_f[z] and not nH_f[z]]
    D_f = [z for z in bI3 if nH_f[z] and not nV_f[z]]
    ok_h6, msg_h6 = verify_h6_strict(B_p, N_f, A_f, D_f, H_f, V_f)
    assert ok_h6, f"W{wid} verify failed: {msg_h6}"

    s2a_info = project_h6_s2a_concrete_lower_bound(w6_f, d_base=5, max_k=68)
    n_g, names, edges, weights, atoms = build_exact_venn_graph(B_p, pockets, bI3, COORDS, OFFS, POW7, merge_cap=16) if pockets else (1, ["B"], [], [M], [("B", B_p)])
    th_v = lovasz_theta_weighted(n_g, edges, weights) if pockets else float(M)

    return {
        "worker": int(wid), "seed_tag": seed_tag, "iters": int(iters),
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
        "I1": [int(v) for v in sorted(bI1)],
        "I2": [int(v) for v in sorted(bI2)],
        "I3": [int(v) for v in sorted(bI3)],
    }

def main():
    prev_json = sys.argv[1]
    pool_json = sys.argv[2]
    out_json = sys.argv[3]
    duration = float(sys.argv[4]) if len(sys.argv) > 4 else 115.0
    t0 = time.time()
    rng = np.random.default_rng(20269999)

    prev = json.load(open(prev_json))
    w00 = prev["best_h6"]
    I1_w00, I2_w00, I3_w00 = w00["I1"], w00["I2"], w00["I3"]

    pool_d = json.load(open(pool_json))
    non_b5 = [w for w in pool_d["witnesses"] if not w.get("is_baseR5", False) and w["size"] == 367]
    base_sets = [sorted(w["vertices"]) for w in non_b5]
    print(f"[d5_adiabatic_3body_h6] Loaded W00 (w6={w00['h6_weights']}, hits={w00['h6_hits']}) + {len(base_sets)} non-baseR5 367-sets!", flush=True)

    # Also find 4 fresh tiny-hit h=3..4 swaps via 1-second local swaps on base_sets so we test
    # adiabatic inflation from h=3 -> 4 -> 5 -> 6 -> 7 -> 8 in parallel with W00!
    fresh_seeds = []
    for bi in range(min(4, len(base_sets))):
        I1 = base_sets[bi]
        # Find a clean h=3..4 swap in a 2-slice window
        in_I1 = np.zeros(N, dtype=np.bool_); in_I1[I1] = True
        blk = np.zeros(N, dtype=np.int16)
        for v in I1: blk[closed_nbrs(v)] += 1
        I2_found = None
        for _ in range(12):
            c = int(rng.integers(0, D)); r0 = int(rng.integers(0, 7))
            win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
            old_w = [int(v) for v in win if in_I1[v]]
            b2 = blk.copy()
            for v in old_w: b2[closed_nbrs(v)] -= 1
            U = win[b2[win] == 0]
            oset = set(old_w); old_idx = [i for i, u in enumerate(U) if int(u) in oset]
            clqs = build_cliques(U)
            model = cp_model.CpModel()
            x = [model.NewBoolVar(f"x{i}") for i in range(len(U))]
            for clq in clqs:
                if len(clq) == 2: model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
                else: model.AddAtMostOne([x[i] for i in clq])
            model.Add(sum(x) >= len(old_w))
            model.Add(sum(x[i] for i in old_idx) <= len(old_w) - 3)
            model.Add(sum(x[i] for i in old_idx) >= len(old_w) - 5)
            model.Maximize(sum(x))
            solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = 0.4; solver.parameters.num_search_workers = 1
            if solver.Solve(model) in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                ch = [int(U[i]) for i in range(len(U)) if solver.Value(x[i]) == 1]
                if len(ch) == len(old_w):
                    I2_found = sorted((set(I1) - oset) | set(ch))
                    break
        if I2_found is not None:
            # Find best rotated+shifted I_3 via quick 40-orientation 5D FFT!
            s1, s2 = set(I1), set(I2_found)
            H = sorted(s1 - s2); V = sorted(s2 - s1)
            nH = closed_nbrs_set(H, COORDS, OFFS, POW7); nV = closed_nbrs_set(V, COORDS, OFFS, POW7)
            cost = np.zeros(N); cost[nH | nV] = 1.0; cost[nH & nV] = 1000.0
            F_cost = np.fft.fftn(cost.reshape((7,)*D))
            best_I3 = None; best_sc = 10**9
            c3 = COORDS[np.asarray(base_sets[(bi + 1) % len(base_sets)], dtype=np.int32)]
            for _ in range(45):
                perm = rng.permutation(D); signs = rng.choice([-1, 1], size=D)
                cc = (c3[:, perm] * signs[None, :]) % 7
                vs = [int(v) for v in (cc * POW7[None, :]).sum(axis=1)]
                ind = np.zeros(N); ind[vs] = 1.0
                corr = np.rint(np.fft.ifftn(F_cost * np.conj(np.fft.fftn(ind.reshape((7,)*D)))).real).astype(np.int64).ravel()
                tm = int(np.argmin(corr)); sc = int(corr[tm])
                if sc < best_sc:
                    tc = COORDS[tm]
                    cand = sorted(int(v) for v in (((COORDS[vs] + tc) % 7) * POW7).sum(axis=1))
                    if len(s1 & set(cand)) < 120 and len(s2 & set(cand)) < 120:
                        best_sc = sc; best_I3 = cand
            if best_I3 is not None:
                fresh_seeds.append((f"b{bi}_h{len(H)}", len(H), I1, I2_found, best_I3, best_sc // 1000))
                print(f"  Fresh adiabatic seed b{bi}: h={len(H)}, init_hits={best_sc // 1000}", flush=True)

    # Build 12 worker jobs:
    # - W00..W05: Directly attack W00 (h=5, hits=1) with inflate goals 6, 7, 8, 8, 9, 10!
    # - W06..W07: Attack W00 with h_start=6 directly (pushing straight into h=6!)
    # - W08..W11: Fresh adiabatic seeds starting from h=3..5 (hits ~ 0..2) inflating up to 8..10!
    jobs = []
    goals_w00 = [6, 7, 8, 8, 9, 10]
    for w in range(6):
        jobs.append((w, f"W00_g{goals_w00[w]}", 5, goals_w00[w], I1_w00, I2_w00, I3_w00, duration, 88001 + w * 9137))
    for w in range(6, 8):
        jobs.append((w, f"W00_h6", 6, 9, I1_w00, I2_w00, I3_w00, duration, 88001 + w * 9137))
    for idx_f in range(4):
        w = 8 + idx_f
        if idx_f < len(fresh_seeds):
            tag, hs, a1, a2, a3, h0 = fresh_seeds[idx_f]
            jobs.append((w, tag, hs, 9, a1, a2, a3, duration, 88001 + w * 9137))
        else:
            jobs.append((w, "W00_alt", 5, 8, I1_w00, I2_w00, I3_w00, duration, 88001 + w * 9137))

    print(f"\n[d5_adiabatic_3body_h6] Launching 12 3-Body Adiabatic Elastic workers ({duration:.0f}s)...", flush=True)
    with mp.Pool(processes=12) as pool:
        results = pool.map(adiabatic_worker, jobs)

    results.sort(key=lambda r: (-r["s2a_rate"], -r["h6_vartheta_w"], r["h6_hits"]))
    print(f"\n=== [d5_adiabatic_3body_h6] FINAL RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in results:
        flag = ""
        if r["s2a_breaks_world_record"]:
            flag = " 🔥🔥🔥 WORLD RECORD BREAK!! 🔥🔥🔥"
        elif r["h6_rate"] > 3.260:
            flag = " *** > 3.260!! ***"
        elif r["h6_rate"] > 3.259317:
            flag = " *** > baseR5 3.259317!! ***"
        print(f"  W{r['worker']:02d}({r['seed_tag']:8s} h={r['h']:2d}): hits={r['h6_hits']} w6={r['h6_weights']} | "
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
