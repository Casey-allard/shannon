#!/usr/bin/env python3
"""
c5_global_hyperplane_h6_breaker.py
Cycle 4 Strike B1:
  Global 1-Slice (x_a = r_a, |U| ~ 510) + 2x3 Torus Tube + Adiabatic h-Pump / Exact I_3-Healing
  on the C_5 ⊠ C_7^5 <-> Zero-Hit H_6(5) Bijection!

Goal: Jump our certified non-baseR5 h=4 champion ([363, 348, 9, 10, 4, 4], s2a = 3.258398)
      by +1..+2 pockets to h >= 5 (N >= 353 -> 3.258845 > 3.258840) or h >= 6 (N >= 345 -> 3.258841),
      AND automatically evaluate BOTH exact s2a AND Split-Port Venn V_r (and Vec4/S3b when available)!
"""
import itertools
import json
import multiprocessing as mp
import os
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from c5_c7_5_Q_gradient_lns import (
    MODS, STRIDES, POW7, N_TOT, BITS6, OFFS6,
    exact_Q, verify_c5_c7_5, build_baseR5_c5_seed, build_cliques_fast
)
from audit_suite import project_h6_s2a_concrete_lower_bound

OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
N5 = 7 ** 5
H6_EDGES = [(0, 1), (0, 2), (0, 3), (2, 5), (3, 4), (4, 5)]


def eval_c5_as_h6(arr):
    """Extract exact zero-hit H_6 [B, N, A, D, H, V] (canonical edge convention: (A,V)=(2,5), (H,D)=(4,3)) + exact s2a!"""
    slices = [arr[arr[:, 0] == t][:, 1:] for t in range(5)]
    cnts = [len(s) for s in slices]
    _, u = exact_Q(cnts)
    B = slices[u]
    H = slices[(u + 1) % 5]
    V = slices[(u + 4) % 5]
    I3 = np.vstack([slices[(u + 2) % 5], slices[(u + 3) % 5]]) if (
        len(slices[(u + 2) % 5]) + len(slices[(u + 3) % 5]) > 0
    ) else np.zeros((0, 5), dtype=np.int8)

    nbH = np.zeros(N5, dtype=np.bool_)
    for row in H:
        nb = (((row[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        nbH[nb] = True
    nbV = np.zeros(N5, dtype=np.bool_)
    for row in V:
        nb = (((row[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        nbV[nb] = True

    i3_ids = (I3.astype(np.int64) * POW7[None, :]).sum(axis=1) if len(I3) else np.zeros(0, dtype=np.int64)
    hits = int(np.count_nonzero(nbH[i3_ids] & nbV[i3_ids]))
    assert hits == 0, f"hits={hits}!"
    N_mask = (~nbH[i3_ids]) & (~nbV[i3_ids])
    A_mask = (~nbH[i3_ids]) & nbV[i3_ids]  # separated from H, conflicts with V!
    D_mask = nbH[i3_ids] & (~nbV[i3_ids])  # separated from V, conflicts with H!
    w6 = [len(B), int(N_mask.sum()), int(A_mask.sum()), int(D_mask.sum()), len(H), len(V)]
    s2a = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
    atoms = {
        "B": B.tolist(), "N": I3[N_mask].tolist(), "A": I3[A_mask].tolist(),
        "D": I3[D_mask].tolist(), "H": H.tolist(), "V": V.tolist(),
    }
    return w6, float(s2a["best_rate"]), bool(s2a["breaks_certified_Theta_C7_record"]), atoms


def h6_json_to_c5(path):
    d = json.load(open(path))
    at = {k: np.array(v, dtype=np.int8) for k, v in d["atoms"].items()}
    # Canonical H_6: (A,V) edge -> A sep H -> S2 = N u A; (D,H) edge -> D sep V -> S3 = D!
    S2 = np.vstack([at["N"], at["A"]]) if len(at["A"]) > 0 else at["N"]
    S3 = at["D"]
    pts = []
    for t, arr in [(0, at["B"]), (1, at["H"]), (2, S2), (3, S3), (4, at["V"])]:
        for row in arr:
            pts.append([t] + row.tolist())
    if not verify_c5_c7_5(pts):
        # Fallback if A/D swapped in legacy file
        S2 = np.vstack([at["N"], at["D"]]) if len(at["D"]) > 0 else at["N"]
        S3 = at["A"]
        pts = [[t] + row.tolist() for t, arr in [(0, at["B"]), (1, at["H"]), (2, S2), (3, S3), (4, at["V"])] for row in arr]
    assert verify_c5_c7_5(pts), f"Failed to embed {path} into C_5 x C_7^5!"
    return pts


def worker_b1(args):
    wid, tag, init_coords, strategy, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    blk = np.zeros(N_TOT, dtype=np.int16)
    in_S = np.zeros(N_TOT, dtype=np.bool_)
    pen = np.zeros(N_TOT, dtype=np.int16)
    c5_cnt = np.zeros(5, dtype=np.int32)
    blk_s1 = np.zeros(N5, dtype=np.int16)
    blk_s4 = np.zeros(N5, dtype=np.int16)

    def ids_of(coords):
        return (coords.astype(np.int64) * STRIDES[None, :]).sum(axis=1)

    def nb_of(c_vec):
        return (((c_vec[None, :] + OFFS6) % MODS[None, :]).astype(np.int64) * STRIDES[None, :]).sum(axis=1)

    def nb5_of(c5):
        return (((c5[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)

    def add_one(c_vec):
        vid = int((c_vec.astype(np.int64) * STRIDES).sum())
        in_S[vid] = True
        blk[nb_of(c_vec)] += 1
        t = int(c_vec[0])
        c5_cnt[t] += 1
        if t == 1:
            blk_s1[nb5_of(c_vec[1:])] += 1
        elif t == 4:
            blk_s4[nb5_of(c_vec[1:])] += 1

    def rem_one_fast(c_vec):
        vid = int((c_vec.astype(np.int64) * STRIDES).sum())
        in_S[vid] = False
        nb = nb_of(c_vec)
        blk[nb] -= 1
        t = int(c_vec[0])
        c5_cnt[t] -= 1
        if t == 1:
            blk_s1[nb5_of(c_vec[1:])] -= 1
        elif t == 4:
            blk_s4[nb5_of(c_vec[1:])] -= 1
        return nb[blk[nb] == 0]

    def to_coords_batch(vids):
        out = np.zeros((len(vids), 6), dtype=np.int8)
        x = vids.copy()
        for c in range(6):
            out[:, c] = x // STRIDES[c]
            x %= STRIDES[c]
        return out

    S_list = []
    for row in np.array(init_coords, dtype=np.int8):
        vid = int((row.astype(np.int64) * STRIDES).sum())
        if blk[vid] == 0:
            add_one(row)
            S_list.append(row.copy())
    S_arr = np.array(S_list, dtype=np.int8)

    w6_0, best_s2a, best_brk, best_atoms = eval_c5_as_h6(S_arr)
    best_w6 = w6_0
    best_Q, _ = exact_Q(c5_cnt)
    best_arr = S_arr.copy()
    print(f"  [W{wid:02d} {tag:14s} {strategy:12s}] init w6={w6_0} Q={best_Q} s2a={best_s2a:.8f}", flush=True)

    # Adiabatic state machine for pump_heal workers!
    phase = "pump" if strategy == "pump_heal" else "direct"
    phase_steps = 0
    pump_target_h = min(int(c5_cnt[1]), int(c5_cnt[4])) + 1
    pump_slack = 4 if (wid % 2 == 0) else 6  # allow I_3 down to 367 - pump_slack during pump!
    max_h_pumped = min(int(c5_cnt[1]), int(c5_cnt[4]))

    iters = 0
    opt_cnt = 0
    stag = 0
    while time.time() - t0 < duration_sec:
        iters += 1
        phase_steps += 1
        M = len(S_arr)
        cur_Q, _ = exact_Q(c5_cnt)
        cur_h = min(int(c5_cnt[1]), int(c5_cnt[4]))
        cur_i3 = int(c5_cnt[2] + c5_cnt[3])

        # Select global or semi-global cavity across ALL 5 slices of C_5!
        rm = rng.random()
        if rm < 0.52:
            # Op 1: COMPLETE GLOBAL 1-SLICE HYPERPLANE x_a = r_a (|U| ~ 374..681, ZERO truncation!)
            ax = int(rng.integers(1, 6))
            val = int(rng.integers(0, 7))
            drop_mask = (S_arr[:, ax] == val)
            dropped_idx = np.flatnonzero(drop_mask)
        elif rm < 0.78:
            # Op 2: 2x3 TORUS TUBE (x_a in {v, v+1} AND x_b in {w, w+1, w+2})!
            a, b = rng.choice([1, 2, 3, 4, 5], size=2, replace=False)
            v, w = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            m_a = (S_arr[:, a] == v) | (S_arr[:, a] == (v + 1) % 7)
            m_b = (S_arr[:, b] == w) | (S_arr[:, b] == (w + 1) % 7) | (S_arr[:, b] == (w + 2) % 7)
            dropped_idx = np.flatnonzero(m_a & m_b)
        else:
            # Op 3: Port/Boundary-Anchored 5-Slice Fiber Column Ball!
            if rng.random() < 0.5:
                p_idx = np.flatnonzero((S_arr[:, 0] == 1) | (S_arr[:, 0] == 4))
                center = S_arr[int(rng.choice(p_idx))] if len(p_idx) > 0 else S_arr[int(rng.integers(0, M))]
            else:
                center = S_arr[int(rng.integers(0, M))]
            diff = np.abs(S_arr.astype(np.int16) - center[None, :].astype(np.int16))
            dist = np.minimum(diff, MODS[None, :] - diff)
            sc = dist[:, 1:].sum(axis=1) * 5 + dist[:, 1:].max(axis=1) * 3 + rng.random(M) * 0.45
            kd = int(rng.integers(75, 115))
            dropped_idx = np.argpartition(sc, min(kd, M - 1))[:min(kd, M - 1)]

        if len(dropped_idx) < 12:
            continue

        drop_mask = np.zeros(M, dtype=np.bool_)
        drop_mask[dropped_idx] = True
        dropped_coords = S_arr[dropped_idx]
        kept_coords = S_arr[~drop_mask]
        k_drop = len(dropped_coords)

        freed_chunks = []
        for row in dropped_coords:
            z = rem_one_fast(row)
            if len(z) > 0:
                freed_chunks.append(z)
        kept_cnts = c5_cnt.copy()
        U = np.concatenate(freed_chunks) if freed_chunks else np.zeros(0, dtype=np.int64)

        # Keep ALL freed vertices up to 780 (99% of global 1-slices are <= 681 -> ZERO truncation!)
        if len(U) > 780:
            drop_ids = ids_of(dropped_coords)
            drop_set_tmp = set(int(z) for z in drop_ids)
            uc_all = to_coords_batch(U)
            is_port = (uc_all[:, 0] == 1) | (uc_all[:, 0] == 4)
            must_keep = np.array([int(u) for i, u in enumerate(U) if (int(u) in drop_set_tmp) or is_port[i]], dtype=np.int64)
            must_set = set(int(z) for z in must_keep)
            extras = np.array([int(u) for u in U if int(u) not in must_set], dtype=np.int64)
            keep_n = max(10, 780 - len(must_keep))
            if len(extras) > keep_n:
                extras = rng.choice(extras, size=keep_n, replace=False)
            U = np.concatenate([must_keep, extras])

        m = len(U)
        if m <= k_drop:
            for row in dropped_coords:
                add_one(row)
            continue

        u_coords = to_coords_batch(U)
        uniq_clq = build_cliques_fast(u_coords)

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in uniq_clq:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        u_by_slice = [[] for _ in range(5)]
        for i in range(m):
            u_by_slice[int(u_coords[i, 0])].append(x[i])
        s_vars = []
        for t in range(5):
            lo = int(kept_cnts[t])
            sv = model.NewIntVar(lo, lo + len(u_by_slice[t]), f"s{t}")
            model.Add(sv == lo + sum(u_by_slice[t]))
            s_vars.append(sv)

        sum14 = model.NewIntVar(0, 900, "s14")
        sum23 = model.NewIntVar(0, 900, "s23")
        model.Add(sum14 == s_vars[1] + s_vars[4])
        model.Add(sum23 == s_vars[2] + s_vars[3])
        h_min = model.NewIntVar(0, 200, "h_min")
        model.Add(h_min <= s_vars[1])
        model.Add(h_min <= s_vars[4])

        # Exact N-membership indicator for S2 u S3 vertices not blocked by kept S1 u S4!
        drop_id_set = set(int(z) for z in ids_of(dropped_coords))
        n_bonus_terms = []
        tie_terms = []
        for i, u in enumerate(U):
            t = int(u_coords[i, 0])
            if t in (2, 3):
                v5 = int((u_coords[i, 1:].astype(np.int64) * POW7).sum())
                if blk_s1[v5] == 0 and blk_s4[v5] == 0:
                    n_bonus_terms.append(x[i])
            tie_terms.append(((0 if int(u) in drop_id_set else 4) - (1 if int(pen[int(u)]) > 20 else 0)) * x[i])

        if strategy == "pump_heal":
            # Always keep I_1 = S0+S1 == 367 and I_2 = S0+S4 == 367 (or >= 367)!
            model.Add(s_vars[0] + s_vars[1] >= 367)
            model.Add(s_vars[0] + s_vars[4] >= 367)
            if phase == "pump":
                # Allow I_3 down to 367 - pump_slack, aggressively pump h_min up!
                model.Add(sum23 >= 367 - pump_slack)
                model.Add(h_min >= cur_h)
                model.Maximize(h_min * 40000 + sum23 * 3500 + sum(n_bonus_terms) * 250 + sum(tie_terms))
            else:  # heal phase: lock h_min >= cur_h, heal I_3 -> 367 and boost N!
                model.Add(h_min >= cur_h)
                model.Add(sum23 >= cur_i3)
                model.Maximize(sum23 * 60000 + h_min * 15000 + sum(n_bonus_terms) * 600 + sum(tie_terms))
        else:
            # Direct exact Q(S) + h_min + N maximization at full M=367!
            sq0 = model.NewIntVar(0, 450 * 450, "sq0")
            p1423 = model.NewIntVar(0, 900 * 900, "p1423")
            model.AddMultiplicationEquality(sq0, [s_vars[0], s_vars[0]])
            model.AddMultiplicationEquality(p1423, [sum14, sum23])
            Q_var = model.NewIntVar(0, 300000, "Q_var")
            model.Add(Q_var == sq0 + p1423)
            model.Add(Q_var >= cur_Q)
            if strategy == "direct_h":
                model.Maximize(Q_var * 1000 + h_min * 5000 + sum(n_bonus_terms) * 250 + sum(tie_terms))
            else:  # direct_N
                model.Maximize(Q_var * 2000 + sum(n_bonus_terms) * 800 + sum(tie_terms))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.65
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 2000000))
        st = solver.Solve(model)

        accepted = False
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen_idx = [i for i in range(m) if solver.Value(x[i]) == 1]
            chosen_coords = u_coords[chosen_idx]
            for row in chosen_coords:
                add_one(row)
            S_arr = np.vstack([kept_coords, chosen_coords])
            accepted = True

            new_h = min(int(c5_cnt[1]), int(c5_cnt[4]))
            new_i3 = int(c5_cnt[2] + c5_cnt[3])
            new_Q, _ = exact_Q(c5_cnt)
            if new_h > max_h_pumped:
                max_h_pumped = new_h
                print(f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({tag:14s} {phase:6s}) PUMPED h={new_h} "
                      f"(cnts={c5_cnt.tolist()}, I3={new_i3}, Q={new_Q}, it={iters}, OPT={opt_cnt})", flush=True)

            # Evaluate exact H_6 s2a whenever I3 >= 365 or Q improves!
            if new_i3 >= 365 and (new_Q > best_Q or new_h > min(best_w6[4], best_w6[5]) or iters % 8 == 0):
                w6, s2r, brk, atoms = eval_c5_as_h6(S_arr)
                if s2r > best_s2a + 1e-8:
                    best_s2a = s2r
                    best_brk = brk
                    best_w6 = w6
                    best_atoms = atoms
                    best_arr = S_arr.copy()
                    if new_Q > best_Q:
                        best_Q = new_Q
                    tag_b = " *** WORLD RECORD BREAK > 3.2588400662!! ***" if brk else ""
                    print(f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({tag:14s} {strategy:9s}) *** NEW BEST s2a={best_s2a:.8f} "
                          f"| w6={w6} | Q={new_Q} | it={iters} OPT={opt_cnt} ***{tag_b}", flush=True)
                    if brk:
                        with open(f"/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/WORLD_RECORD_C4_W{wid}.json", "w") as f:
                            json.dump({"d": 5, "w6": w6, "s2a": s2r, "atoms": atoms}, f)

            # Adiabatic phase transitions!
            if strategy == "pump_heal":
                if phase == "pump" and (new_h >= pump_target_h or phase_steps >= 14):
                    phase = "heal"
                    phase_steps = 0
                elif phase == "heal":
                    if new_i3 >= 367:
                        # Healed at new higher h! Pump even higher!
                        pump_target_h = new_h + 1
                        phase = "pump"
                        phase_steps = 0
                    elif phase_steps >= 22:
                        # Couldn't heal back to 367: reset from best_arr and try a new pump trajectory!
                        for row in S_arr:
                            rem_one_fast(row)
                        for row in best_arr:
                            add_one(row)
                        S_arr = best_arr.copy()
                        pump_target_h = min(int(c5_cnt[1]), int(c5_cnt[4])) + 1
                        phase = "pump"
                        phase_steps = 0
        else:
            for row in dropped_coords:
                add_one(row)
            stag += 1

        pen[ids_of(S_arr)] += 1
        if pen.max() > 45:
            pen >>= 1

    assert verify_c5_c7_5(best_arr), f"W{wid} verify failed!"
    X = cp.Variable((6, 6), symmetric=True)
    sqw = np.sqrt(np.asarray(best_w6, dtype=np.float64))
    cons = [X >> 0, cp.trace(X) == 1] + [X[u, v] == 0 for u, v in H6_EDGES]
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(sqw, sqw), X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    th = float(prob.value)
    return {
        "wid": wid, "tag": tag, "strategy": strategy, "w6": best_w6, "Q": best_Q,
        "max_h_pumped": max_h_pumped, "vartheta_w": th, "theta_rate": th ** 0.2,
        "s2a_rate": best_s2a, "breaks_record": best_brk, "iters": iters, "opt_cnt": opt_cnt,
        "atoms": best_atoms, "c5_vertices": best_arr.tolist(),
    }


def main():
    dur = float(sys.argv[1]) if len(sys.argv) > 1 else 150.0
    extra_seed_json = sys.argv[2] if len(sys.argv) > 2 else None
    t0 = time.time()
    P = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
    print(f"=== CYCLE 4 STRIKE B1: GLOBAL 1-SLICE + ADIABATIC h-PUMP ON C_5 ⊠ C_7^5 (12T x {dur:.0f}s) ===", flush=True)

    s_c3_h4 = h6_json_to_c5(f"{P}/h6_d5_cycle3_nonbase_champion.json")
    s_c2_h3 = h6_json_to_c5(f"{P}/h6_d5_nonbase_champion.json")
    s_b5 = build_baseR5_c5_seed()

    seeds = [("c3_nb_h4", s_c3_h4), ("c2_nb_h3", s_c2_h3)]
    # Add any fresh Strike B2 non-det=382 367 crystals if supplied!
    if extra_seed_json and os.path.exists(extra_seed_json):
        ed = json.load(open(extra_seed_json))
        rng_e = np.random.default_rng(999)
        for idx, w in enumerate(ed.get("witnesses", [])[:3]):
            if w["size"] == 367 and not w.get("is_baseR5", False):
                c1 = np.array(w["vertices"], dtype=np.int8)
                perm = rng_e.permutation(5); sgn = rng_e.choice([-1, 1], size=5); sh = rng_e.integers(0, 7, size=5)
                c2 = ((c1[:, perm] * sgn[None, :]) + sh[None, :]) % 7
                pts = [[0] + r.tolist() for r in c1] + [[2] + r.tolist() for r in c2]
                if verify_c5_c7_5(pts):
                    seeds.append((f"b2_det{w['det']}_#{idx}", pts))

    # 10 workers on non-baseR5 (6 adiabatic pump_heal + 2 direct_h + 2 direct_N), 2 workers on baseR5 global 1-slice (<90s)!
    jobs = []
    for w in range(10):
        tag, pts = seeds[w % len(seeds)]
        strat = "pump_heal" if w < 6 else ("direct_h" if w < 8 else "direct_N")
        jobs.append((w, tag, pts, strat, dur, 20265100 + w * 7919))
    jobs.append((10, "baseR5_1sl_N", s_b5, "direct_N", min(dur, 90.0), 20265100 + 10 * 7919))
    jobs.append((11, "baseR5_1sl_p", s_b5, "pump_heal", min(dur, 90.0), 20265100 + 11 * 7919))

    with mp.Pool(processes=12) as pool:
        res = pool.map(worker_b1, jobs)

    res.sort(key=lambda r: -r["s2a_rate"])
    print(f"\n=== STRIKE B1 GLOBAL 1-SLICE + ADIABATIC h-PUMP RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in res:
        print(f"  W{r['wid']:02d} ({r['tag']:14s} {r['strategy']:9s}): w6={str(r['w6']):26s} | th^(1/5)={r['theta_rate']:.6f} | "
              f"s2a={r['s2a_rate']:.8f} | BRK={r['breaks_record']} | maxH_p={r['max_h_pumped']} | it={r['iters']} OPT={r['opt_cnt']}",
              flush=True)

    nb_res = [r for r in res if not r["tag"].startswith("baseR5")]
    nb_top = nb_res[0]
    out_path = f"{P}/h6_d5_cycle4_nonbase_champion.json"
    with open(out_path, "w") as f:
        json.dump({
            "d": 5, "tag": nb_top["tag"], "weights": nb_top["w6"], "Q": nb_top["Q"],
            "vartheta_w": nb_top["vartheta_w"], "rate": nb_top["theta_rate"],
            "s2a_rate": nb_top["s2a_rate"], "breaks_record": nb_top["breaks_record"],
            "is_baseR5": False, "atoms": nb_top["atoms"],
            "summary": [{k: v for k, v in r.items() if k not in ("atoms", "c5_vertices")} for r in res],
        }, f)
    print(f"[Strike B1] DONE in {time.time()-t0:.1f}s | Best non-baseR5 s2a={nb_top['s2a_rate']:.8f} (w6={nb_top['w6']}) -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
