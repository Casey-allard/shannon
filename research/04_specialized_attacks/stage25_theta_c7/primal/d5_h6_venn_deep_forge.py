#!/usr/bin/env python3
"""
d5_h6_venn_deep_forge.py
Deep Non-baseR5 d=5 Balanced-Swap H_6 & Multi-Pocket Split-Port Venn (V_r) Record-Breaker!

Key breakthroughs:
  1. Exact swap-size constrained CP-SAT (h in [h_lo, h_hi]) inside compact 5D balls & 2-slice slabs
     -> generates compact (I_1, I_2) pairs with h = 5..16 directly on ALL 6 non-baseR5 367-sets!
  2. Also combines disjoint (1,1) / small-pocket swaps into r-pocket V_r pairs.
  3. 150-orientation 5D FFT scan (2.5M shifted I_3 candidates per pair!) minimizing
     1000 * |I_3 cap F| + |I_3 cap (N[H] union N[V])|.
  4. Iterative multi-window CP-SAT repair on C_7^5 \ F driving hits -> 0 while preserving |I_3| = 367.
  5. Stage-2 N-Maximization Polish on C_7^5 \ F: actively pushes I_3 vertices OUT of N[H] union N[V]
     into N, collapsing excess (a-h, d-h) toward the Exact Balanced-Swap optimum!
  6. Evaluates BOTH exact CLARABEL SDP vartheta_w (target > 3.259317 -> 3.260+) AND exact
     big-int concrete s2a finite-power rate (target Theta(C_7) > 3.258840066218353!).
"""
import json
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
    exact_strong_product_alpha,
    build_exact_venn_graph,
    evaluate_h6_baseline,
)

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound

D = 5
N, POW7, COORDS, OFFS, BITS5 = make_space(D)
SLICE_VERTS = [[np.where(COORDS[:, c] == r)[0].astype(np.int32) for r in range(7)] for c in range(D)]

def verify_indep(vs):
    if len(set(vs)) != len(vs):
        return False
    arr = COORDS[vs]
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    cl = np.all(dist <= 1, axis=2)
    np.fill_diagonal(cl, False)
    return not np.any(cl)

def build_hypercube_cliques(U):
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

def generate_exact_h_swaps(I1, rng, targets=((4, 7), (6, 10), (8, 13), (10, 16)), trials_per_target=5):
    """
    Use exact swap-size constrained CP-SAT inside 2-slice hyperplanes and 5D balls to find
    compact M-vertex (or >M!) independent sets I2 differing from I1 in h in [h_lo, h_hi] vertices!
    """
    M = len(I1)
    s_arr = np.asarray(I1, dtype=np.int32)
    in_I1 = np.zeros(N, dtype=np.bool_)
    in_I1[s_arr] = True
    base_blk = np.zeros(N, dtype=np.int16)
    for v in I1:
        nb = (((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)
        base_blk[nb] += 1

    swaps = []
    seen = {tuple(sorted(I1))}
    for (h_lo, h_hi) in targets:
        for t in range(trials_per_target):
            # Alternate 5D balls (k=25..50) and 2-slice slabs (~105 vertices)
            if t % 2 == 0:
                center = COORDS[int(s_arr[rng.integers(0, M)])]
                diff = np.abs(COORDS[s_arr] - center[None, :])
                dist = np.minimum(diff, 7 - diff)
                l1 = dist.sum(axis=1) * 3 + dist.max(axis=1) * 2
                k_drop = min(M - 1, max(h_hi + 22, int(rng.integers(32, 52))))
                idx_drop = np.argpartition(l1, k_drop)[:k_drop]
                old_in_win = [int(s_arr[i]) for i in idx_drop]
                blk = base_blk.copy()
                for v in old_in_win:
                    blk[(((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)] -= 1
                U = np.where(blk == 0)[0].astype(np.int32)
                if len(U) > 520:
                    ud = np.abs(COORDS[U] - center[None, :])
                    ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
                    U = U[np.argpartition(ul1, 520)[:520]]
            else:
                c = int(rng.integers(0, D))
                r0 = int(rng.integers(0, 7))
                win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
                old_in_win = [int(v) for v in win if in_I1[v]]
                blk = base_blk.copy()
                for v in old_in_win:
                    blk[(((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)] -= 1
                U = win[blk[win] == 0]

            m = len(U)
            k_old = len(old_in_win)
            if m < k_old + h_lo:
                continue
            old_set = set(old_in_win)
            old_idx = [i for i, u in enumerate(U) if int(u) in old_set]
            if len(old_idx) != k_old:
                continue

            uniq_clq = build_hypercube_cliques(U)
            model = cp_model.CpModel()
            x = [model.NewBoolVar(f"x{i}") for i in range(m)]
            for clq in uniq_clq:
                if len(clq) == 2:
                    model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
                else:
                    model.AddAtMostOne([x[i] for i in clq])

            # Must keep at least k_old vertices AND swap out between h_lo and h_hi old vertices!
            model.Add(sum(x) >= k_old)
            kept_old = sum(x[i] for i in old_idx)
            model.Add(kept_old <= k_old - h_lo)
            model.Add(kept_old >= k_old - h_hi)

            # Objective: prefer size > k_old first (bonus 368 check!), then spatial compactness around center!
            # Favor swapping vertices that are spatially close to a random anchor vertex!
            anchor = COORDS[old_in_win[int(rng.integers(0, k_old))]]
            ud = np.abs(COORDS[U] - anchor[None, :])
            ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
            coeffs = []
            for i, u in enumerate(U):
                if int(u) in old_set:
                    # Prefer keeping far vertices (so swapped-out H is compact near anchor!)
                    coeffs.append(100000 + int(ul1[i]) * 5)
                else:
                    # Prefer picking new V vertices close to anchor (compact V!)
                    coeffs.append(100000 - int(ul1[i]) * 5 + int(rng.integers(0, 8)))
            model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = 0.50
            solver.parameters.num_search_workers = 4
            solver.parameters.random_seed = int(rng.integers(1, 1000000))
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
                I2 = sorted((set(I1) - old_set) | set(chosen))
                key = tuple(I2)
                if key not in seen and verify_indep(I2):
                    seen.add(key)
                    if len(I2) > M:
                        print(f"  🔥🔥🔥 BONUS DIRECT d=5 RECORD BREAK: |I2| = {len(I2)} > {M}!! 🔥🔥🔥", flush=True)
                        with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_record_368_plus.json", "w") as bf:
                            json.dump({"d": 5, "size": len(I2), "vertices": I2}, bf)
                    swaps.append(I2)
    return swaps

def iterative_repair_and_polish_i3(I3_init, F_forbid, U_any, M_target, rng, max_repair_rounds=6, polish_rounds=6):
    """
    Stage 1: Drive |I_3 cap F_forbid| -> 0 while preserving |I_3| = M_target via multi-window CP-SAT!
    Stage 2: Once hits == 0 and |I_3| == M_target, run N-Maximization Polish on C_7^5 \ F_forbid
             minimizing |I_3 cap U_any| to crush excess (a-h, d-h) toward the Balanced-Swap optimum!
    """
    cur = sorted(I3_init)
    # Remove any initial forbidden vertices immediately, then try to regrow back to M_target!
    hits = [v for v in cur if F_forbid[v]]
    if len(hits) > 12:
        return None

    in_S = np.zeros(N, dtype=np.bool_)
    blk = np.zeros(N, dtype=np.int16)
    cur = [v for v in cur if not F_forbid[v]]
    for v in cur:
        in_S[v] = True
        blk[(((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)] += 1

    def add_vs(vs):
        for v in vs:
            in_S[v] = True
            cur.append(v)
            blk[(((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)] += 1

    def rem_vs(vs):
        vset = set(vs)
        for v in vs:
            in_S[v] = False
            blk[(((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)] -= 1
        cur[:] = [u for u in cur if u not in vset]

    def solve_sub(U, old_in_win, tlim, u_any_pen):
        U = U[~F_forbid[U]]
        m = len(U)
        if m == 0:
            return list(old_in_win)
        uniq_clq = build_hypercube_cliques(U)
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in uniq_clq:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])
        oset = set(old_in_win)
        for i, u in enumerate(U):
            model.AddHint(x[i], 1 if int(u) in oset else 0)
        coeffs = [100000 - (u_any_pen if U_any[u] else 0) - int(rng.integers(0, 4)) for u in U]
        model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = float(tlim)
        solver.parameters.num_search_workers = 4
        solver.parameters.random_seed = int(rng.integers(1, 1000000))
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
        return list(old_in_win)

    # Stage 1: Repair back up to M_target inside C_7^5 \ F_forbid!
    anchors = hits if hits else [cur[0]]
    for rd in range(max_repair_rounds):
        if len(cur) >= M_target:
            break
        if rd % 2 == 0:
            # 5D ball around the removed hit locations!
            ac = COORDS[anchors]
            s_arr = np.asarray(cur, dtype=np.int32)
            diff = np.abs(COORDS[s_arr][:, None, :] - ac[None, :, :])
            min_l1 = np.minimum(diff, 7 - diff).sum(axis=2).min(axis=1)
            k_drop = min(len(cur) - 1, 30 + rd * 5)
            idx_drop = np.argpartition(min_l1, k_drop)[:k_drop]
            old_w = [int(s_arr[i]) for i in idx_drop]
            rem_vs(old_w)
            U = np.where((blk == 0) & (~F_forbid))[0].astype(np.int32)
            if len(U) > 580:
                ud = np.abs(COORDS[U][:, None, :] - ac[None, :, :])
                ul1 = np.minimum(ud, 7 - ud).sum(axis=2).min(axis=1)
                U = U[np.argpartition(ul1, 580)[:580]]
            chosen = solve_sub(U, old_w, 0.55, u_any_pen=40)
            if len(chosen) >= len(old_w):
                add_vs(chosen)
            else:
                add_vs(old_w)
        else:
            # 2-slice hyperplane covering one of the hit coordinates!
            c = int(rng.integers(0, D))
            h0 = anchors[int(rng.integers(0, len(anchors)))]
            r0 = int(COORDS[h0, c])
            if rng.random() < 0.5:
                r0 = (r0 - 1) % 7
            win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
            old_w = [int(v) for v in win if in_S[v]]
            rem_vs(old_w)
            U = win[(blk[win] == 0) & (~F_forbid[win])]
            chosen = solve_sub(U, old_w, 0.60, u_any_pen=40)
            if len(chosen) >= len(old_w):
                add_vs(chosen)
            else:
                add_vs(old_w)

    if len(cur) < M_target - 1:
        return None

    # Stage 2: N-Maximization Polish! Strictly preserve |cur|, crush |cur cap U_any|!
    for pr in range(polish_rounds):
        u_hits = [v for v in cur if U_any[v]]
        if not u_hits:
            break
        # Focus ball or 2-slice window right onto vertices currently in I_3 cap U_any!
        h0 = u_hits[int(rng.integers(0, len(u_hits)))]
        if pr % 2 == 0:
            c0 = COORDS[h0]
            s_arr = np.asarray(cur, dtype=np.int32)
            diff = np.abs(COORDS[s_arr] - c0[None, :])
            l1 = np.minimum(diff, 7 - diff).sum(axis=1)
            k_drop = min(len(cur) - 1, 34)
            idx_drop = np.argpartition(l1, k_drop)[:k_drop]
            old_w = [int(s_arr[i]) for i in idx_drop]
            old_u_cnt = sum(1 for v in old_w if U_any[v])
            rem_vs(old_w)
            U = np.where((blk == 0) & (~F_forbid))[0].astype(np.int32)
            if len(U) > 540:
                ud = np.abs(COORDS[U] - c0[None, :])
                ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
                U = U[np.argpartition(ul1, 540)[:540]]
            chosen = solve_sub(U, old_w, 0.45, u_any_pen=120)
            new_u_cnt = sum(1 for v in chosen if U_any[v])
            if len(chosen) > len(old_w) or (len(chosen) == len(old_w) and new_u_cnt <= old_u_cnt):
                add_vs(chosen)
            else:
                add_vs(old_w)
        else:
            c = int(rng.integers(0, D))
            r0 = int(COORDS[h0, c])
            win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
            old_w = [int(v) for v in win if in_S[v]]
            old_u_cnt = sum(1 for v in old_w if U_any[v])
            rem_vs(old_w)
            U = win[(blk[win] == 0) & (~F_forbid[win])]
            chosen = solve_sub(U, old_w, 0.50, u_any_pen=120)
            new_u_cnt = sum(1 for v in chosen if U_any[v])
            if len(chosen) > len(old_w) or (len(chosen) == len(old_w) and new_u_cnt <= old_u_cnt):
                add_vs(chosen)
            else:
                add_vs(old_w)

    return sorted(cur)

def main():
    in_json = sys.argv[1]
    out_json = sys.argv[2]
    t0 = time.time()
    rng = np.random.default_rng(20260777)

    data = json.load(open(in_json))
    non_b5 = [w for w in data["witnesses"] if not w.get("is_baseR5", False)]
    M_max = max(w["size"] for w in non_b5)
    base_sets = [sorted(w["vertices"]) for w in non_b5 if w["size"] == M_max]
    print(f"[d5_h6_venn_deep_forge] Loaded {len(base_sets)} CERTIFIED non-baseR5 M={M_max} sets", flush=True)

    # 1. Generate compact h = 4..16 swaps directly on ALL 6 non-baseR5 M=367 sets!
    all_pairs = []
    seen_p = set()
    for bi, I1 in enumerate(base_sets):
        swaps = generate_exact_h_swaps(
            I1, rng, targets=((4, 6), (6, 9), (8, 12), (10, 15)), trials_per_target=4
        )
        s1 = set(I1)
        hs = [len(s1 - set(I2)) for I2 in swaps if len(I2) == M_max]
        print(f"  base[{bi}] (max_inv={non_b5[bi]['max_inv']}): {len(swaps)} exact compact swaps, h_dist={sorted(hs)}", flush=True)
        for I2 in swaps:
            if len(I2) != M_max:
                continue
            B, pockets = connected_swap_pockets(I1, I2, COORDS)
            if not pockets:
                continue
            h_tot = sum(len(pk[0]) for pk in pockets)
            key = (len(B), tuple(sorted(len(pk[0]) for pk in pockets)), tuple(pockets[0][0][:2]))
            if key not in seen_p:
                seen_p.add(key)
                all_pairs.append((bi, I1, I2, B, pockets))

    # 2. Precompute 5D FFT for 150 diverse D_7 wr S_5 orientations of our non-baseR5 M=367 sets!
    i3_cands = list(base_sets)
    for bi in range(len(base_sets)):
        c0 = COORDS[np.asarray(base_sets[bi], dtype=np.int32)]
        for _ in range(24):
            perm = rng.permutation(D)
            signs = rng.choice([-1, 1], size=D)
            cc = (c0[:, perm] * signs[None, :]) % 7
            vs = sorted(int(v) for v in (cc * POW7[None, :]).sum(axis=1))
            i3_cands.append(vs)

    print(f"  Precomputing 5D FFT for {len(i3_cands)} oriented non-baseR5 M={M_max} candidates ({len(i3_cands)*N/1e6:.2f}M shifts/pair)...", flush=True)
    i3_ffts = []
    for vs in i3_cands:
        ind = np.zeros(N, dtype=np.float64)
        ind[vs] = 1.0
        i3_ffts.append(np.conj(np.fft.fftn(ind.reshape((7,) * D))))

    # 3. Score pairs by (h_tot, small |F_h6|, small |F_split|, small |U_any|)
    scored = []
    for bi, I1, I2, B, pockets in all_pairs:
        h_tot = sum(len(pk[0]) for pk in pockets)
        H_all = [v for Hi, _ in pockets for v in Hi]
        V_all = [v for _, Vi in pockets for v in Vi]
        nH_all = closed_nbrs_set(H_all, COORDS, OFFS, POW7)
        nV_all = closed_nbrs_set(V_all, COORDS, OFFS, POW7)
        F_h6 = nH_all & nV_all
        U_any = nH_all | nV_all
        F_split = np.zeros(N, dtype=np.bool_)
        for Hi, Vi in pockets:
            F_split |= (closed_nbrs_set(Hi, COORDS, OFFS, POW7) & closed_nbrs_set(Vi, COORDS, OFFS, POW7))
        scored.append((h_tot, len(pockets), int(F_h6.sum()), int(F_split.sum()), int(U_any.sum()),
                       bi, I1, I2, B, pockets, F_h6, F_split, U_any))

    # Pick top pairs across ALL h >= 4 (prioritizing compact |F_h6| & |F_split|!)
    by_h = {}
    for sp in scored:
        by_h.setdefault(sp[0], []).append(sp)
    selected = []
    for hv in sorted(by_h.keys(), reverse=True):
        lst = sorted(by_h[hv], key=lambda x: (x[2], x[3], x[4]))
        selected.extend(lst[:4])
    # Sort selected so h in [6..12] (sweet spot for piercing 3.260 & breaking s2a!) run FIRST!
    selected.sort(key=lambda x: (0 if 6 <= x[0] <= 12 else 1, x[2]))
    selected = selected[:36]
    print(f"  Selected {len(selected)} compact swap pairs across h in {sorted(by_h.keys())}; running FFT + Repair + N-Polish!", flush=True)

    best_h6_th = 0.0
    best_h6_rec = None
    best_venn_th = 0.0
    best_venn_rec = None
    best_s2a_r = 0.0
    best_s2a_rec = None
    all_recs = []

    for idx_p, (h_tot, r, fh6_v, fsp_v, u_v, bi, I1, I2, B, pockets, F_h6, F_split, U_any) in enumerate(selected):
        # 5D FFT search minimizing 1000 * |I_3 cap F_h6| + |I_3 cap U_any|
        cost = np.zeros(N, dtype=np.float64)
        cost[U_any] = 1.0
        cost[F_h6] = 1000.0
        F_cost = np.fft.fftn(cost.reshape((7,) * D))

        shifts_h6 = []
        for ic, F_ic in enumerate(i3_ffts):
            corr = np.rint(np.fft.ifftn(F_cost * F_ic).real).astype(np.int64).ravel()
            tmin = int(np.argmin(corr))
            shifts_h6.append((int(corr[tmin]), ic, tmin))
        shifts_h6.sort()

        best_sc, best_ic, best_t = shifts_h6[0]
        raw_hits = best_sc // 1000
        raw_u = best_sc % 1000

        # Build candidate I_3 sets to evaluate: raw best shift + iteratively repaired & N-polished!
        eval_i3s = []
        for sc, ic, tm in shifts_h6[:2]:
            tc = COORDS[tm]
            I3_sh = [int(v) for v in (((COORDS[i3_cands[ic]] + tc) % 7) * POW7).sum(axis=1)]
            eval_i3s.append(("fft_h6", I3_sh))
            # ALWAYS run repair + N-polish if hits <= 10!
            if (sc // 1000) <= 10:
                I3_pol = iterative_repair_and_polish_i3(
                    I3_sh, F_h6, U_any, M_max, rng, max_repair_rounds=7, polish_rounds=6
                )
                if I3_pol is not None:
                    eval_i3s.append(("pol_FH6", I3_pol))

        # If multi-pocket r >= 2 and F_split < F_h6, also search & polish on C_7^5 \ F_split!
        if r >= 2 and fsp_v < fh6_v:
            cost_sp = np.zeros(N, dtype=np.float64)
            cost_sp[U_any] = 1.0
            cost_sp[F_split] = 1000.0
            F_cost_sp = np.fft.fftn(cost_sp.reshape((7,) * D))
            best_sp = min(
                ((int(c[int(np.argmin(c))]), ic, int(np.argmin(c)))
                 for ic, F_ic in enumerate(i3_ffts)
                 for c in [np.rint(np.fft.ifftn(F_cost_sp * F_ic).real).astype(np.int64).ravel()]),
                key=lambda z: z[0],
            )
            sc_sp, ic_sp, tm_sp = best_sp
            tc_sp = COORDS[tm_sp]
            I3_sp = [int(v) for v in (((COORDS[i3_cands[ic_sp]] + tc_sp) % 7) * POW7).sum(axis=1)]
            eval_i3s.append(("fft_sp", I3_sp))
            if (sc_sp // 1000) <= 10:
                I3_sp_pol = iterative_repair_and_polish_i3(
                    I3_sp, F_split, U_any, M_max, rng, max_repair_rounds=6, polish_rounds=5
                )
                if I3_sp_pol is not None:
                    eval_i3s.append(("pol_Fsp", I3_sp_pol))

        H_all = sorted(v for Hi, _ in pockets for v in Hi)
        V_all = sorted(v for _, Vi in pockets for v in Vi)
        nH_m = closed_nbrs_set(H_all, COORDS, OFFS, POW7)
        nV_m = closed_nbrs_set(V_all, COORDS, OFFS, POW7)

        for tag, I3 in eval_i3s:
            if not verify_indep(I3):
                continue
            th_h6, w_h6, hits_h6 = evaluate_h6_baseline(B, pockets, I3, COORDS, OFFS, POW7)
            r_h6 = th_h6 ** 0.2
            s2a_r = 0.0
            s2a_info = {}
            if sum(w_h6[1:4]) >= M_max - 2 and w_h6[4] >= 2:
                s2a_info = project_h6_s2a_concrete_lower_bound(w_h6, d_base=5, max_k=68)
                s2a_r = float(s2a_info["best_rate"])

            n_g, names, edges, weights, atoms = build_exact_venn_graph(B, pockets, I3, COORDS, OFFS, POW7, merge_cap=16)
            th_v = lovasz_theta_weighted(n_g, edges, weights)
            r_v = th_v ** 0.2

            rec = {
                "base_idx": int(bi), "M": int(M_max), "h": int(h_tot), "r_pockets": int(r),
                "pocket_sizes": [int(len(pk[0])) for pk in pockets],
                "tag": tag, "i3_size": int(len(I3)),
                "f_h6_vol": int(fh6_v), "f_split_vol": int(fsp_v),
                "h6_weights": [int(x) for x in w_h6], "h6_hits": int(hits_h6),
                "h6_vartheta_w": float(th_h6), "h6_rate": float(r_h6),
                "h6_s2a_rate": float(s2a_r),
                "venn_nv": int(n_g), "venn_vartheta_w": float(th_v), "venn_rate": float(r_v),
                "atom_names": names, "atom_weights": [int(x) for x in weights],
                "edges": [[int(u), int(v)] for u, v in edges],
            }
            all_recs.append(rec)

            def attach_h6_atoms(d_rec):
                d_rec["h6_atoms"] = {
                    "B": [int(v) for v in B],
                    "N": [int(x) for x in I3 if not nH_m[x] and not nV_m[x]],
                    "A": [int(x) for x in I3 if nV_m[x] and not nH_m[x]],
                    "D": [int(x) for x in I3 if nH_m[x] and not nV_m[x]],
                    "H": [int(v) for v in H_all],
                    "V": [int(v) for v in V_all],
                }

            if th_h6 > best_h6_th:
                best_h6_th = th_h6
                best_h6_rec = dict(rec)
                attach_h6_atoms(best_h6_rec)
                flag = " *** PIERCES baseR5 3.259317!! ***" if r_h6 > 3.259317 else ""
                print(f"  [p{idx_p:02d} h={h_tot:2d} {tag:7s}] NEW BEST H_6: w={w_h6} (hits={hits_h6}) "
                      f"th={th_h6:.6f} r={r_h6:.6f} s2a={s2a_r:.6f}{flag}", flush=True)

            if th_v > best_venn_th:
                best_venn_th = th_v
                best_venn_rec = dict(rec)
                best_venn_rec["atoms"] = {nm: [int(v) for v in vs] for nm, vs in atoms}
                flag = " *** PIERCES baseR5 3.259317!! ***" if r_v > 3.259317 else ""
                print(f"  [p{idx_p:02d} h={h_tot:2d} {tag:7s}] NEW BEST V_{r}(nv={n_g}): "
                      f"th={th_v:.6f} r={r_v:.6f} (vs H6={th_h6:.4f}){flag}", flush=True)

            if s2a_r > best_s2a_r:
                best_s2a_r = s2a_r
                best_s2a_rec = dict(rec)
                best_s2a_rec["s2a_detail"] = {k: v for k, v in s2a_info.items() if k != "trajectory"}
                attach_h6_atoms(best_s2a_rec)
                if s2a_r > 3.258840066218353:
                    print(f"  🔥🔥🔥 WORLD RECORD BREAK VIA CONCRETE s2a: {s2a_r:.9f} > 3.258840066218353 !! w={w_h6} 🔥🔥🔥", flush=True)
                    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_h6_WORLD_RECORD_WITNESS.json", "w") as wf:
                        json.dump(best_s2a_rec, wf)

        if idx_p % 6 == 5:
            print(f"  [progress {idx_p+1}/{len(selected)}, {time.time()-t0:.1f}s] best_H6={best_h6_th**0.2:.6f} | best_V={best_venn_th**0.2:.6f} | best_s2a={best_s2a_r:.6f}", flush=True)

    # Exact V_r^2 on champion Venn
    if best_venn_rec is not None:
        sq_val, sq_sup, is_opt = exact_strong_product_alpha(
            best_venn_rec["venn_nv"],
            [tuple(e) for e in best_venn_rec["edges"]],
            best_venn_rec["atom_weights"],
            best_venn_rec["venn_nv"],
            [tuple(e) for e in best_venn_rec["edges"]],
            best_venn_rec["atom_weights"],
            time_limit=10.0,
        )
        best_venn_rec["alpha_w_square"] = int(sq_val)
        best_venn_rec["alpha_w_square_rate"] = float(sq_val ** 0.1)
        best_venn_rec["alpha_w_square_opt"] = bool(is_opt)

    print(f"\n=== [d5_h6_venn_deep_forge] FINAL SUMMARY ({time.time()-t0:.1f}s) ===", flush=True)
    if best_h6_rec:
        print(f"  BEST H_6  : w={best_h6_rec['h6_weights']} | th={best_h6_th:.6f} | r={best_h6_th**0.2:.6f} | s2a={best_h6_rec['h6_s2a_rate']:.6f}", flush=True)
    if best_venn_rec:
        print(f"  BEST V_r  : V_{best_venn_rec['r_pockets']} (nv={best_venn_rec['venn_nv']}, h={best_venn_rec['h']}) | th={best_venn_th:.6f} | r={best_venn_th**0.2:.6f} | G^2={best_venn_rec.get('alpha_w_square',0)}", flush=True)
    if best_s2a_rec:
        print(f"  BEST s2a  : w={best_s2a_rec['h6_weights']} | s2a_rate={best_s2a_r:.9f} (vs world record 3.258840066)", flush=True)

    out = {
        "d": 5, "M_max": int(M_max), "elapsed_sec": round(time.time() - t0, 2),
        "best_h6": best_h6_rec,
        "best_venn": best_venn_rec,
        "best_s2a": best_s2a_rec,
        "top20": sorted(all_recs, key=lambda r: -max(r["venn_vartheta_w"], r["h6_vartheta_w"]))[:20],
    }
    with open(out_json, "w") as f:
        json.dump(out, f)

if __name__ == "__main__":
    main()
