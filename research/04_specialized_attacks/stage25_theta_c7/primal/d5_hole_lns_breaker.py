#!/usr/bin/env python3
"""
d5_hole_lns_breaker.py
Direct 12-Worker Full-Torus C_7^5 \ F_H6 LNS + Stage-2 N-Maximization Record-Breaker!

Takes our 6 certified NON-baseR5 M=367 full-torus sets (from d5_unfrozen_pool.json):
  Phase 1: Harvests compact minimal-|F_H6| swaps (I_1, I_2) with h in [6..14] across all 6 sets
           (combining 2-slice/3-slice/ball exact-h CP-SAT + disjoint local pocket unions!).
  Phase 2: Runs 600-orientation 5D FFT (10M shifts!) to warm-start I_3 inside C_7^5 \ F_H6
           at size ~362..365 (only 2..5 vertices short of 367!).
  Phase 3: Launches 12 parallel single-thread CP-SAT LNS workers (3 workers x top 4 swaps)
           strictly inside C_7^5 \ F_H6!
           - Climbs |I_3| -> 367 (with hits = 0!)
           - Once |I_3| == 367, switches into aggressive N-Maximization Polish (minimizing
             |I_3 cap (N[H] union N[V])| while preserving |I_3| = 367 & hits = 0!) to crush
             excess (a-h, d-h) toward the Balanced-Swap optimum!
           - Evaluates BOTH exact CLARABEL SDP vartheta_w(H_6) & vartheta_w(V_r) AND exact
             concrete big-int s2a substitution rate (target: Theta(C_7) > 3.258840066218353!).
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

def harvest_swaps_for_set(args):
    """Harvest diverse compact low-|F_H6| swaps of size M=367 with h in [5..14] from one base set."""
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

    # 1. Try 2-slice windows across ALL 5 coords x 7 starts (35 windows, fast 0.6s each!)
    windows = [(c, r0) for c in range(D) for r0 in range(7)]
    rng.shuffle(windows)
    for idx_w, (c, r0) in enumerate(windows[:18]):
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

        # Try two target swap bands per window: [5..9] and [8..14]
        for (h_lo, h_hi) in ((5, 9), (8, 14)):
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

            # Spatial compactness + diagonal L1 bonus (shrinking |F_H6|!)
            anchor = COORDS[old_w[int(rng.integers(0, k_old))]]
            ud = np.abs(COORDS[U] - anchor[None, :])
            ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
            coeffs = []
            for i, u in enumerate(U):
                if int(u) in oset:
                    coeffs.append(100000 + int(ul1[i]) * 6)
                else:
                    # Check min L1 distance to old_w (reward higher L1 = diagonal swap = smaller F_H6!)
                    coeffs.append(100000 - int(ul1[i]) * 4 + int(rng.integers(0, 10)))
            model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = 0.65
            solver.parameters.num_search_workers = 1
            solver.parameters.random_seed = int(rng.integers(1, 1000000))
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
                I2 = sorted((set(I1) - oset) | set(chosen))
                key = tuple(I2)
                if key not in seen and verify_indep(I2):
                    seen.add(key)
                    h = len(set(I1) - set(I2))
                    if len(I2) > M:
                        found.append(("RECORD", len(I2), h, 0, 0, I2))
                    elif h >= 5:
                        H = sorted(set(I1) - set(I2))
                        V = sorted(set(I2) - set(I1))
                        nH = closed_nbrs_set(H, COORDS, OFFS, POW7)
                        nV = closed_nbrs_set(V, COORDS, OFFS, POW7)
                        fh6 = int((nH & nV).sum())
                        uany = int((nH | nV).sum())
                        found.append(("SWAP", len(I2), h, fh6, uany, I2))
    return bi, found

def hole_lns_worker(args):
    """
    Single-threaded CP-SAT LNS worker strictly inside C_7^5 \ F_forbid!
    Climbs |I_3| -> M_target (367), then aggressively polishes I_3 to minimize |I_3 cap U_any|
    (maximizing N) while preserving |I_3| = 367 and hits = 0!
    """
    wid, pair_id, M_target, B, H, V, pockets, F_forbid_idx, U_any_idx, I3_init, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    F_forbid = np.zeros(N, dtype=np.bool_)
    F_forbid[F_forbid_idx] = True
    U_any = np.zeros(N, dtype=np.bool_)
    U_any[U_any_idx] = True
    nH_m = closed_nbrs_set(H, COORDS, OFFS, POW7)
    nV_m = closed_nbrs_set(V, COORDS, OFFS, POW7)

    # Start from I3_init with all F_forbid vertices stripped
    cur = [int(v) for v in I3_init if not F_forbid[v]]
    in_S = np.zeros(N, dtype=np.bool_)
    blk = np.zeros(N, dtype=np.int16)
    pen = np.zeros(N, dtype=np.int32)
    for v in cur:
        in_S[v] = True
        blk[closed_nbrs(v)] += 1

    # Greedy refill of any immediately free non-forbidden spots
    free0 = np.where((blk == 0) & (~F_forbid))[0]
    rng.shuffle(free0)
    for v in free0:
        v = int(v)
        if blk[v] == 0:
            in_S[v] = True
            cur.append(v)
            blk[closed_nbrs(v)] += 1

    def add_vs(vs):
        for v in vs:
            in_S[v] = True
            cur.append(v)
            blk[closed_nbrs(v)] += 1

    def rem_vs(vs):
        vset = set(vs)
        for v in vs:
            in_S[v] = False
            blk[closed_nbrs(v)] -= 1
        cur[:] = [u for u in cur if u not in vset]

    def eval_cur():
        sz = len(cur)
        u_cnt = sum(1 for v in cur if U_any[v])
        n_cnt = sz - u_cnt
        a_cnt = sum(1 for v in cur if nV_m[v] and not nH_m[v])
        d_cnt = sum(1 for v in cur if nH_m[v] and not nV_m[v])
        return sz, n_cnt, a_cnt, d_cnt

    best_sz, best_N, best_A, best_D = eval_cur()
    best_I3 = sorted(cur)
    iters = 0
    stag = 0
    best_s2a = 0.0
    best_th = 0.0

    def check_and_report(force=False):
        nonlocal best_s2a, best_th
        sz, nc, ac, dc = eval_cur()
        if sz >= M_target - 1 or force:
            w6 = [len(B), nc, ac, dc, len(H), len(V)]
            th_h6, _, hits_h6 = evaluate_h6_baseline(B, pockets, cur, COORDS, OFFS, POW7)
            r_h6 = th_h6 ** 0.2
            s2a_r = 0.0
            if hits_h6 == 0 and sz >= M_target - 1:
                res = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
                s2a_r = float(res["best_rate"])
            if th_h6 > best_th or s2a_r > best_s2a:
                best_th = max(best_th, th_h6)
                best_s2a = max(best_s2a, s2a_r)
                el = time.time() - t0
                flag = ""
                if s2a_r > 3.258840066218353:
                    flag = " 🔥🔥🔥 BREAKS WORLD RECORD 3.2588400662!! 🔥🔥🔥"
                elif r_h6 > 3.260:
                    flag = " *** PIERCES 3.260!! ***"
                elif r_h6 > 3.259317:
                    flag = " *** PIERCES baseR5 3.259317!! ***"
                print(f"  [{el:5.1f}s] W{wid:02d}(P{pair_id} h={len(H):2d}) |I3|={sz} w6={w6} | "
                      f"th={th_h6:.5f} (r={r_h6:.6f}) | s2a={s2a_r:.7f}{flag}", flush=True)

    while time.time() - t0 < duration_sec:
        iters += 1
        polish_mode = (len(cur) >= M_target)
        r_m = rng.random()

        # Choose window: once at M_target, bias heavily toward windows touching U_any vertices to maximize N!
        if polish_mode and r_m < 0.65:
            u_verts = [v for v in cur if U_any[v]]
            anchor_v = u_verts[int(rng.integers(0, len(u_verts)))] if u_verts else cur[int(rng.integers(0, len(cur)))]
            if rng.random() < 0.55:
                c = int(rng.integers(0, D))
                r0 = (int(COORDS[anchor_v, c]) - int(rng.integers(0, 2))) % 7
                win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
                old_w = [int(v) for v in win if in_S[v]]
                rem_vs(old_w)
                U = win[(blk[win] == 0) & (~F_forbid[win])]
                tlim = 0.50
            else:
                c0 = COORDS[anchor_v]
                s_arr = np.asarray(cur, dtype=np.int32)
                diff = np.abs(COORDS[s_arr] - c0[None, :])
                l1 = np.minimum(diff, 7 - diff).sum(axis=1)
                k_drop = min(len(cur) - 1, int(rng.integers(28, 46)))
                idx_drop = np.argpartition(l1, k_drop)[:k_drop]
                old_w = [int(s_arr[i]) for i in idx_drop]
                rem_vs(old_w)
                U = np.where((blk == 0) & (~F_forbid))[0].astype(np.int32)
                if len(U) > 540:
                    ud = np.abs(COORDS[U] - c0[None, :])
                    ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
                    U = U[np.argpartition(ul1, 540)[:540]]
                tlim = 0.50
        elif r_m < 0.72:
            # Standard 2-slice hyperplane window in C_7^5 \ F_forbid
            c = int(rng.integers(0, D))
            r0 = int(rng.integers(0, 7))
            win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
            old_w = [int(v) for v in win if in_S[v]]
            rem_vs(old_w)
            U = win[(blk[win] == 0) & (~F_forbid[win])]
            tlim = 0.45
        elif r_m < 0.88:
            # 5D spherical ball window in C_7^5 \ F_forbid
            c0 = COORDS[int(rng.integers(0, N))]
            s_arr = np.asarray(cur, dtype=np.int32)
            diff = np.abs(COORDS[s_arr] - c0[None, :])
            l1 = np.minimum(diff, 7 - diff).sum(axis=1) * 3 + np.minimum(diff, 7 - diff).max(axis=1) * 2
            k_drop = min(len(cur) - 1, int(rng.integers(26, 44)))
            idx_drop = np.argpartition(l1, k_drop)[:k_drop]
            old_w = [int(s_arr[i]) for i in idx_drop]
            rem_vs(old_w)
            U = np.where((blk == 0) & (~F_forbid))[0].astype(np.int32)
            if len(U) > 520:
                ud = np.abs(COORDS[U] - c0[None, :])
                ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
                U = U[np.argpartition(ul1, 520)[:520]]
            tlim = 0.45
        else:
            # 3-slice deep hyperplane window!
            c = int(rng.integers(0, D))
            r0 = int(rng.integers(0, 7))
            win = np.concatenate([SLICE_VERTS[c][(r0 + k) % 7] for k in range(3)])
            old_w = [int(v) for v in win if in_S[v]]
            rem_vs(old_w)
            U = win[(blk[win] == 0) & (~F_forbid[win])]
            tlim = 0.75

        m = len(U)
        if m == 0:
            add_vs(old_w)
            continue

        clqs = build_cliques(U)
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in clqs:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])
        oset = set(old_w)
        for i, u in enumerate(U):
            model.AddHint(x[i], 1 if int(u) in oset else 0)

        # Objective: 100000 per vertex ALWAYS dominates!
        # In polish_mode (|cur| >= 367), strongly penalize U_any (350 per vertex!) so N skyrockets!
        # While climbing (|cur| < 367), gentle U_any penalty (25) + breakout pen!
        u_pen = 350 if polish_mode else 25
        coeffs = [100000 - (u_pen if U_any[u] else 0) - min(int(pen[u]), 40) * 3 - int(rng.integers(0, 10)) for u in U]
        model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = float(tlim)
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 1000000))
        st = solver.Solve(model)

        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
            old_u = sum(1 for v in old_w if U_any[v])
            new_u = sum(1 for v in chosen if U_any[v])
            if len(chosen) > len(old_w):
                add_vs(chosen)
                stag = 0
            elif len(chosen) == len(old_w):
                # In polish mode, only accept if U_any doesn't worsen by > 1 (allows plateau tunneling!)
                if (not polish_mode) or (new_u <= old_u + (1 if stag > 8 else 0)):
                    add_vs(chosen)
                    stag = 0 if (polish_mode and new_u < old_u) else stag + 1
                else:
                    add_vs(old_w)
                    stag += 1
            else:
                add_vs(old_w)
                stag += 1
        else:
            add_vs(old_w)
            stag += 1

        for u in cur:
            pen[u] += 1
        if pen.max() > 40:
            pen >>= 1

        sz, nc, ac, dc = eval_cur()
        improved_best = (sz > best_sz) or (sz == best_sz and nc > best_N)
        if improved_best:
            best_sz, best_N, best_A, best_D = sz, nc, ac, dc
            best_I3 = sorted(cur)
            check_and_report()

        # Escape stagnation when climbing
        if not polish_mode and stag >= 28:
            stag = 0
            pen[:] //= 3
            c0 = COORDS[int(rng.integers(0, N))]
            s_arr = np.asarray(cur, dtype=np.int32)
            diff = np.abs(COORDS[s_arr] - c0[None, :])
            l1 = np.minimum(diff, 7 - diff).sum(axis=1)
            k_drop = min(len(cur) - 1, 18)
            idx_drop = np.argpartition(l1, k_drop)[:k_drop]
            rem_vs([int(s_arr[i]) for i in idx_drop])
            free_k = np.where((blk == 0) & (~F_forbid))[0]
            rng.shuffle(free_k)
            for v in free_k:
                v = int(v)
                if blk[v] == 0:
                    add_vs([v])

    assert verify_indep(best_I3)
    assert not any(F_forbid[v] for v in best_I3), "F_forbid violation!"
    return wid, pair_id, best_sz, best_N, best_A, best_D, best_I3, iters

def main():
    in_json = sys.argv[1]
    out_json = sys.argv[2]
    duration_sec = float(sys.argv[3]) if len(sys.argv) > 3 else 95.0
    t0 = time.time()
    rng = np.random.default_rng(20260999)

    data = json.load(open(in_json))
    non_b5 = [w for w in data["witnesses"] if not w.get("is_baseR5", False)]
    M_max = max(w["size"] for w in non_b5)
    base_sets = [sorted(w["vertices"]) for w in non_b5 if w["size"] == M_max]
    print(f"[d5_hole_lns_breaker] Phase 1: Parallel compact swap harvest on {len(base_sets)} CERTIFIED non-baseR5 M={M_max} sets...", flush=True)

    # Phase 1: Harvest swaps across all 6 sets in parallel (6 workers <= 12)
    h_jobs = [(bi, base_sets[bi], 77001 + bi * 1009) for bi in range(len(base_sets))]
    with mp.Pool(processes=min(12, len(h_jobs))) as pool:
        h_results = pool.map(harvest_swaps_for_set, h_jobs)

    all_swaps = []
    for bi, found in h_results:
        for tag, sz, h, fh6, uany, I2 in found:
            if tag == "RECORD":
                print(f"  🔥🔥🔥 DIRECT RECORD |S|={sz} FOUND IN PHASE 1!! 🔥🔥🔥", flush=True)
                with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_record_368_plus.json", "w") as bf:
                    json.dump({"d": 5, "size": sz, "vertices": I2}, bf)
            else:
                all_swaps.append((fh6 / max(h, 1), -h, fh6, uany, bi, base_sets[bi], I2))

    print(f"  Harvested {len(all_swaps)} compact non-baseR5 M={M_max} swaps in {time.time()-t0:.1f}s!", flush=True)
    # Sort by best (fh6 / h) ratio AND select 4 diverse target swaps across h in {6..12}!
    all_swaps.sort()
    for i, (rat, nh, fh6, uany, bi, _, _) in enumerate(all_swaps[:15]):
        print(f"    swap #{i:02d}: base[{bi}] h={-nh:2d} | |F_H6|={fh6:4d} ({rat:.1f}/h) | |U_any|={uany:4d}", flush=True)

    # Pick 4 best distinct swaps covering h >= 6 (e.g. best h=6..7, best h=8..9, best h=10..11, best h>=12 or next best!)
    chosen_pairs = []
    used_keys = set()
    for lo, hi in ((6, 7), (8, 9), (10, 11), (12, 16)):
        cands = [s for s in all_swaps if lo <= -s[1] <= hi]
        if cands:
            s = cands[0]
            k = (-s[1], s[2], s[4])
            if k not in used_keys:
                used_keys.add(k)
                chosen_pairs.append(s)
    # Fill up to 4 pairs if any bucket empty
    for s in all_swaps:
        if len(chosen_pairs) >= 4:
            break
        k = (-s[1], s[2], s[4])
        if k not in used_keys and -s[1] >= 6:
            used_keys.add(k)
            chosen_pairs.append(s)
    if not chosen_pairs:
        chosen_pairs = all_swaps[:4]

    # Phase 2: Precompute 5D FFT for 360 oriented non-baseR5 M=367 sets (6M shifts per pair!)
    print(f"\n[d5_hole_lns_breaker] Phase 2: 360-orientation 5D FFT warm-start for {len(chosen_pairs)} top swaps...", flush=True)
    i3_cands = list(base_sets)
    for bi in range(len(base_sets)):
        c0 = COORDS[np.asarray(base_sets[bi], dtype=np.int32)]
        for _ in range(59):
            perm = rng.permutation(D)
            signs = rng.choice([-1, 1], size=D)
            cc = (c0[:, perm] * signs[None, :]) % 7
            i3_cands.append(sorted(int(v) for v in (cc * POW7[None, :]).sum(axis=1)))

    i3_ffts = []
    for vs in i3_cands:
        ind = np.zeros(N, dtype=np.float64)
        ind[vs] = 1.0
        i3_ffts.append(np.conj(np.fft.fftn(ind.reshape((7,) * D))))

    # Build 12 worker jobs (3 distinct top-FFT warm-starts per swap!)
    w_jobs = []
    pair_meta = []
    wid = 0
    for pid, (rat, nh, fh6, uany, bi, I1, I2) in enumerate(chosen_pairs):
        B, pockets = connected_swap_pockets(I1, I2, COORDS)
        H = sorted(v for Hi, _ in pockets for v in Hi)
        V = sorted(v for _, Vi in pockets for v in Vi)
        nH = closed_nbrs_set(H, COORDS, OFFS, POW7)
        nV = closed_nbrs_set(V, COORDS, OFFS, POW7)
        F_h6 = nH & nV
        U_any = nH | nV

        cost = np.zeros(N, dtype=np.float64)
        cost[U_any] = 1.0
        cost[F_h6] = 1000.0
        F_cost = np.fft.fftn(cost.reshape((7,) * D))

        # Find top distinct shifts (skip trivial identity shift where I_3 == I_1 or I_2!)
        shifts = []
        s1, s2 = set(I1), set(I2)
        for ic, F_ic in enumerate(i3_ffts):
            corr = np.rint(np.fft.ifftn(F_cost * F_ic).real).astype(np.int64).ravel()
            tmin = int(np.argmin(corr))
            sc = int(corr[tmin])
            shifts.append((sc, ic, tmin))
        shifts.sort()

        picked_i3 = []
        for sc, ic, tmin in shifts:
            tc = COORDS[tmin]
            I3_sh = [int(v) for v in (((COORDS[i3_cands[ic]] + tc) % 7) * POW7).sum(axis=1)]
            if set(I3_sh) == s1 or set(I3_sh) == s2:
                continue
            picked_i3.append((sc // 1000, sc % 1000, I3_sh))
            if len(picked_i3) >= 3:
                break

        print(f"  Pair P{pid} (base[{bi}], h={len(H)}, r={len(pockets)}, |F_H6|={fh6}): "
              f"top-3 FFT starts hits={[p[0] for p in picked_i3]}, U_any={[p[1] for p in picked_i3]}", flush=True)
        pair_meta.append((pid, bi, B, H, V, pockets, F_h6, U_any))

        F_idx = np.where(F_h6)[0].astype(np.int32)
        U_idx = np.where(U_any)[0].astype(np.int32)
        for k_w, (hits0, u0, I3_sh) in enumerate(picked_i3):
            w_jobs.append((wid, pid, M_max, B, H, V, pockets, F_idx, U_idx, I3_sh, duration_sec, 90001 + wid * 6151))
            wid += 1

    print(f"\n[d5_hole_lns_breaker] Phase 3: Launching {len(w_jobs)} parallel C_7^5 \\ F_H6 LNS+Polish workers ({duration_sec:.0f}s)...", flush=True)
    with mp.Pool(processes=min(12, len(w_jobs))) as pool:
        results = pool.map(hole_lns_worker, w_jobs)

    # Audit and save ALL champions!
    best_h6_rec = None
    best_s2a_rec = None
    best_venn_rec = None
    all_summaries = []

    for wid, pid, bsz, bN, bA, bD, bI3, iters in results:
        _, bi, B, H, V, pockets, F_h6, U_any = pair_meta[pid]
        th_h6, w6, hits_h6 = evaluate_h6_baseline(B, pockets, bI3, COORDS, OFFS, POW7)
        assert hits_h6 == 0, "Expected zero F_H6 hits!"
        r_h6 = th_h6 ** 0.2
        s2a_info = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
        s2a_r = float(s2a_info["best_rate"])

        n_g, names, edges, weights, atoms = build_exact_venn_graph(B, pockets, bI3, COORDS, OFFS, POW7, merge_cap=16)
        th_v = lovasz_theta_weighted(n_g, edges, weights)
        r_v = th_v ** 0.2

        rec = {
            "worker": int(wid), "pair_id": int(pid), "base_idx": int(bi),
            "h": int(len(H)), "r_pockets": int(len(pockets)),
            "pocket_sizes": [int(len(pk[0])) for pk in pockets],
            "i3_size": int(bsz), "h6_weights": [int(x) for x in w6], "h6_hits": int(hits_h6),
            "h6_vartheta_w": float(th_h6), "h6_rate": float(r_h6),
            "s2a_rate": float(s2a_r),
            "s2a_breaks_world_record": bool(s2a_info["breaks_certified_Theta_C7_record"]),
            "s2a_best_d": int(s2a_info.get("best_d", 0)),
            "venn_nv": int(n_g), "venn_vartheta_w": float(th_v), "venn_rate": float(r_v),
            "atom_names": names, "atom_weights": [int(x) for x in weights],
            "edges": [[int(u), int(v)] for u, v in edges],
            "iters": int(iters),
        }
        all_summaries.append(rec)
        print(f"  FINAL W{wid:02d}(P{pid} h={len(H):2d}): w6={w6} | H6_th={th_h6:.5f}(r={r_h6:.6f}) | "
              f"V_{len(pockets)}_r={r_v:.6f} | s2a={s2a_r:.8f} (it={iters})", flush=True)

        nH_m = closed_nbrs_set(H, COORDS, OFFS, POW7)
        nV_m = closed_nbrs_set(V, COORDS, OFFS, POW7)
        full_rec = dict(rec)
        full_rec["h6_atoms"] = {
            "B": [int(v) for v in B],
            "N": [int(x) for x in bI3 if not nH_m[x] and not nV_m[x]],
            "A": [int(x) for x in bI3 if nV_m[x] and not nH_m[x]],
            "D": [int(x) for x in bI3 if nH_m[x] and not nV_m[x]],
            "H": [int(v) for v in H],
            "V": [int(v) for v in V],
        }
        full_rec["venn_atoms"] = {nm: [int(v) for v in vs] for nm, vs in atoms}

        if best_h6_rec is None or th_h6 > best_h6_rec["h6_vartheta_w"]:
            best_h6_rec = full_rec
        if best_s2a_rec is None or s2a_r > best_s2a_rec["s2a_rate"]:
            best_s2a_rec = full_rec
        if best_venn_rec is None or th_v > best_venn_rec["venn_vartheta_w"]:
            best_venn_rec = full_rec

    out = {
        "d": 5, "elapsed_sec": round(time.time() - t0, 2),
        "best_h6": best_h6_rec,
        "best_s2a": best_s2a_rec,
        "best_venn": best_venn_rec,
        "workers": all_summaries,
    }
    with open(out_json, "w") as f:
        json.dump(out, f)

    print(f"\n=== [d5_hole_lns_breaker] DONE in {time.time()-t0:.1f}s ===", flush=True)
    if best_h6_rec:
        print(f"  BEST H_6  : w6={best_h6_rec['h6_weights']} | th={best_h6_rec['h6_vartheta_w']:.6f} | r={best_h6_rec['h6_rate']:.6f} (vs baseR5 3.259317)", flush=True)
    if best_s2a_rec:
        print(f"  BEST s2a  : w6={best_s2a_rec['h6_weights']} | s2a={best_s2a_rec['s2a_rate']:.9f} (vs world record 3.258840066, breaks={best_s2a_rec['s2a_breaks_world_record']})", flush=True)
    if best_venn_rec:
        print(f"  BEST VENN : V_{best_venn_rec['r_pockets']} (nv={best_venn_rec['venn_nv']}) | th={best_venn_rec['venn_vartheta_w']:.6f} | r={best_venn_rec['venn_rate']:.6f}", flush=True)

if __name__ == "__main__":
    main()
