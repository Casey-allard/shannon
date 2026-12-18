#!/usr/bin/env python3
"""
c5_h6_coevolution.py
Exploits the EXACT bijection discovered in Cycle 3:
  EVERY independent set S = (S_0, S_1, S_2, S_3, S_4) in C_5 ⊠ C_7^5 (84,035v) is AUTOMATICALLY a
  ZERO-HIT H_6 realization in C_7^5 (B = S_0, H = S_1, V = S_4, I_3 = S_2 u S_3, hits == 0 by C_5 edges!),
  with Q(S) = 367^2 + h^2 when |S_0|+|S_1| = |S_0|+|S_4| = |S_2|+|S_3| = 367!

Targets concrete s2a > 3.258840066218353 (e.g., non-baseR5 h=5, N>=353 -> 3.258845; h=6, N>=345 -> 3.258841;
or baseR5 joint deformation h=8, N>=326 -> 3.258877 / h=9, N>=322 -> 3.259026) via exact-Q + N-guided
2^6-box-clique CP-SAT LNS across 12 workers x 105s!
"""
import itertools
import json
import multiprocessing as mp
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from c5_c7_5_Q_gradient_lns import (
    MODS, STRIDES, POW7, N_TOT, BITS6, OFFS6,
    exact_Q, verify_c5_c7_5, build_baseR5_c5_seed, build_nonbase_h6_c5_seed, build_cliques_fast
)
from audit_suite import project_h6_s2a_concrete_lower_bound

OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
N5 = 7 ** 5
H6_EDGES = [(0, 1), (0, 2), (0, 3), (2, 5), (4, 5), (4, 3)]


def eval_c5_as_h6(arr):
    """Extract exact zero-hit H_6 [B, N, A, D, H, V] and exact s2a from a valid C_5 x C_7^5 independent set!"""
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
    assert hits == 0, f"C_5 geometry violated: hits={hits}!"
    N_mask = (~nbH[i3_ids]) & (~nbV[i3_ids])
    A_mask = (~nbH[i3_ids]) & nbV[i3_ids]  # H_6 edge (A, V)=(2,5); separated from H!
    D_mask = nbH[i3_ids] & (~nbV[i3_ids])  # H_6 edge (H, D)=(4,3); separated from V!
    w6 = [len(B), int(N_mask.sum()), int(A_mask.sum()), int(D_mask.sum()), len(H), len(V)]
    s2a = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
    atoms = {
        "B": B.tolist(), "N": I3[N_mask].tolist(), "A": I3[A_mask].tolist(),
        "D": I3[D_mask].tolist(), "H": H.tolist(), "V": V.tolist(),
    }
    return w6, float(s2a["best_rate"]), bool(s2a["breaks_certified_Theta_C7_record"]), atoms


def build_rattle_nonbase_seeds():
    """Build C_5 x C_7^5 seeds from Cycle-2 non-baseR5 H_6 & V_3 zero-hit champions + shifted 367 sisters!"""
    seeds = []
    # 1. Cycle-2 non-baseR5 H_6 [364, 353, 8, 6, 3, 3]
    seeds.append(("nb_h3_364", build_nonbase_h6_c5_seed()))
    # 2. Cycle-2 V_3 zero-hit champion's underlying H_6 (from d5_rattle_all14_champions.json)
    r14 = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_rattle_all14_champions.json"))
    h6_r = r14["best_h6"]
    if h6_r and "h6_atoms" in h6_r:
        at = h6_r["h6_atoms"]
        def dec(vs):
            if not vs: return np.zeros((0, 5), dtype=np.int8)
            if isinstance(vs[0], (list, tuple)): return np.array(vs, dtype=np.int8)
            out = np.zeros((len(vs), 5), dtype=np.int8)
            for i, v in enumerate(vs):
                x = int(v)
                for c in range(5): out[i, c] = x // POW7[c]; x %= POW7[c]
            return out
        B, N, A, D, H, V = [dec(at[k]) for k in ["B", "N", "A", "D", "H", "V"]]
        # Check hits
        pts = []
        for t, arr in [(0, B), (1, H), (2, np.vstack([N, D]) if len(N)+len(D) else N), (3, A), (4, V)]:
            for row in arr:
                pts.append([t] + row.tolist())
        if verify_c5_c7_5(pts):
            seeds.append(("nb_rattle_h", pts))
        else:
            pts2 = []
            for t, arr in [(0, B), (1, H), (2, np.vstack([N, A]) if len(N)+len(A) else N), (3, D), (4, V)]:
                for row in arr:
                    pts2.append([t] + row.tolist())
            if verify_c5_c7_5(pts2):
                seeds.append(("nb_rattle_h", pts2))

    # 3. Direct non-baseR5 367 sisters paired with a B_5-shifted copy (h=0 -> lets CP-SAT grow h=1..7 freely!)
    pool = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_unfrozen_pool.json"))["witnesses"]
    sisters = [w for w in pool if (not w.get("is_baseR5", False)) and w["size"] == 367]
    rng = np.random.default_rng(31415)
    for idx in range(min(4, len(sisters))):
        vs = sisters[idx]["vertices"]
        if isinstance(vs[0], (list, tuple)):
            c1 = np.array(vs, dtype=np.int8)
        else:
            c1 = np.zeros((len(vs), 5), dtype=np.int8)
            for i, v in enumerate(vs):
                x = int(v)
                for c in range(5): c1[i, c] = x // POW7[c]; x %= POW7[c]
        # Shift copy for S_2 (independent of S_0 in C_5!)
        perm = rng.permutation(5)
        sgn = rng.choice([-1, 1], size=5)
        sh = rng.integers(0, 7, size=5)
        c2 = ((c1[:, perm] * sgn[None, :]) + sh[None, :]) % 7
        pts = [[0] + r.tolist() for r in c1] + [[2] + r.tolist() for r in c2]
        assert verify_c5_c7_5(pts)
        seeds.append((f"nb_sister{idx}_h0", pts))
    return seeds


def coev_worker(args):
    wid, tag, init_coords, mode, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    blk = np.zeros(N_TOT, dtype=np.int16)
    in_S = np.zeros(N_TOT, dtype=np.bool_)
    pen = np.zeros(N_TOT, dtype=np.int16)
    c5_cnt = np.zeros(5, dtype=np.int32)
    # Also track per-slice 5D blocked count for slices 1 and 4 so we know EXACT N-status of S_2 u S_3 in O(1)!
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
    best_Q, _ = exact_Q(c5_cnt)
    best_w6 = w6_0
    best_arr = S_arr.copy()
    print(f"  [W{wid:02d} {tag:14s} {mode:10s}] init w6={w6_0} Q={best_Q} s2a={best_s2a:.8f}", flush=True)

    iters = 0
    opt_cnt = 0
    stag = 0
    while time.time() - t0 < duration_sec:
        iters += 1
        M = len(S_arr)
        cur_Q, _ = exact_Q(c5_cnt)
        # Anchor cavity: 35% on a port (S1/S4) or A/D boundary vertex, 65% random S vertex
        if rng.random() < 0.40:
            p_idx = np.flatnonzero((S_arr[:, 0] == 1) | (S_arr[:, 0] == 4))
            center = S_arr[int(rng.choice(p_idx))] if len(p_idx) > 0 else S_arr[int(rng.integers(0, M))]
        else:
            center = S_arr[int(rng.integers(0, M))]

        diff = np.abs(S_arr.astype(np.int16) - center[None, :].astype(np.int16))
        dist = np.minimum(diff, MODS[None, :] - diff)
        if rng.random() < 0.78:
            # 5-slice fiber column across all 5 slices of C_5!
            score = dist[:, 1:].sum(axis=1) * 5 + dist[:, 1:].max(axis=1) * 3
        else:
            ax = int(rng.integers(1, 6))
            rest = [c for c in range(1, 6) if c != ax]
            score = dist[:, ax] * 0.5 + dist[:, rest].sum(axis=1) * 6 + dist[:, rest].max(axis=1) * 4

        score_j = score.astype(np.float64) + rng.random(M) * 0.45
        max_drop = 90
        pool_k = min(max_drop + 10, M - 1)
        cand_order = np.argpartition(score_j, pool_k)[:pool_k]
        cand_order = cand_order[np.argsort(score_j[cand_order])]

        target_U = int(rng.integers(320, 580))
        dropped_idx = []
        freed_chunks = []
        cur_u = 0
        for pos in range(min(max_drop, len(cand_order))):
            idx = int(cand_order[pos])
            dropped_idx.append(idx)
            z = rem_one_fast(S_arr[idx])
            if len(z) > 0:
                freed_chunks.append(z)
                cur_u += len(z)
            if len(dropped_idx) >= 8 and cur_u >= target_U:
                break

        k_drop = len(dropped_idx)
        drop_mask = np.zeros(M, dtype=np.bool_)
        drop_mask[dropped_idx] = True
        dropped_coords = S_arr[dropped_idx]
        kept_coords = S_arr[~drop_mask]
        kept_cnts = c5_cnt.copy()
        U = np.concatenate(freed_chunks) if freed_chunks else np.zeros(0, dtype=np.int64)

        if len(U) > 700:
            drop_ids = ids_of(dropped_coords)
            drop_set_tmp = set(int(z) for z in drop_ids)
            uc_all = to_coords_batch(U)
            is_port = (uc_all[:, 0] == 1) | (uc_all[:, 0] == 4)
            must_keep = np.array([int(u) for i, u in enumerate(U) if (int(u) in drop_set_tmp) or is_port[i]], dtype=np.int64)
            must_set = set(int(z) for z in must_keep)
            extras = np.array([int(u) for u in U if int(u) not in must_set], dtype=np.int64)
            keep_n = max(10, 700 - len(must_keep))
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

        # Exact Q_var = s0^2 + (s1 + s4) * (s2 + s3)
        sum14 = model.NewIntVar(0, 900, "s14")
        sum23 = model.NewIntVar(0, 900, "s23")
        model.Add(sum14 == s_vars[1] + s_vars[4])
        model.Add(sum23 == s_vars[2] + s_vars[3])
        sq0 = model.NewIntVar(0, 450 * 450, "sq0")
        p1423 = model.NewIntVar(0, 900 * 900, "p1423")
        model.AddMultiplicationEquality(sq0, [s_vars[0], s_vars[0]])
        model.AddMultiplicationEquality(p1423, [sum14, sum23])
        Q_var = model.NewIntVar(0, 300000, "Q_var")
        model.Add(Q_var == sq0 + p1423)

        # Exact N-bonus on S_2 u S_3 candidates: reward vertices in S_2 u S_3 NOT blocked by kept S_1 u S_4!
        drop_id_set = set(int(z) for z in ids_of(dropped_coords))
        n_bonus_terms = []
        tie_terms = []
        for i, u in enumerate(U):
            t = int(u_coords[i, 0])
            if t in (2, 3):
                v5 = int((u_coords[i, 1:].astype(np.int64) * POW7).sum())
                if blk_s1[v5] == 0 and blk_s4[v5] == 0:
                    n_bonus_terms.append(x[i])
            tie_terms.append(((0 if int(u) in drop_id_set else 3) - (1 if int(pen[int(u)]) > 20 else 0)) * x[i])

        if mode == "boost_N":
            # Keep Q >= cur_Q (preserving h>=8 on baseR5!) and MAXIMIZE N + Q!
            model.Add(Q_var >= cur_Q)
            model.Maximize(Q_var * 2000 + sum(n_bonus_terms) * 600 + sum(tie_terms))
        elif mode == "grow_h":
            # Keep M = 367 on S0+S1, S0+S4, S2+S3 (via Q >= cur_Q) and push h up while rewarding N!
            model.Add(Q_var >= cur_Q)
            # Small bonus for balanced s1 == s4 (h = min(s1, s4))!
            h_min = model.NewIntVar(0, 200, "h_min")
            model.Add(h_min <= s_vars[1])
            model.Add(h_min <= s_vars[4])
            model.Maximize(Q_var * 1000 + h_min * 4000 + sum(n_bonus_terms) * 180 + sum(tie_terms))
        else:  # free_Q_N
            # Allow tiny -10 Q wiggle to discover cleaner N or leap h -> h+1!
            model.Add(Q_var >= cur_Q - (12 if stag >= 15 else 0))
            model.Maximize(Q_var * 1000 + sum(n_bonus_terms) * 250 + sum(tie_terms))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.0
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 2000000))
        st = solver.Solve(model)

        accepted = False
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen_idx = [i for i in range(m) if solver.Value(x[i]) == 1]
            chosen_coords = u_coords[chosen_idx]
            new_cnts = kept_cnts.copy()
            for row in chosen_coords:
                new_cnts[int(row[0])] += 1
            new_Q, _ = exact_Q(new_cnts)
            if new_Q >= cur_Q - (12 if mode == "free_Q_N" and stag >= 15 else 0):
                for row in chosen_coords:
                    add_one(row)
                S_arr = np.vstack([kept_coords, chosen_coords])
                accepted = True
                if new_Q > cur_Q:
                    stag = 0
                else:
                    stag += 1
                # Periodically or on Q/h jump, evaluate EXACT H_6 s2a!
                if new_Q > best_Q or (iters % 15 == 0) or (new_Q == best_Q and len(n_bonus_terms) > 0 and iters % 5 == 0):
                    w6, s2r, brk, atoms = eval_c5_as_h6(S_arr)
                    if s2r > best_s2a + 1e-8 or new_Q > best_Q:
                        if new_Q > best_Q:
                            best_Q = new_Q
                        if s2r > best_s2a + 1e-8:
                            best_s2a = s2r
                            best_brk = brk
                            best_w6 = w6
                            best_atoms = atoms
                            best_arr = S_arr.copy()
                            tag_b = " *** WORLD RECORD BREAK > 3.2588400662!! ***" if brk else ""
                            print(f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({tag:14s} {mode:7s}) NEW BEST s2a={best_s2a:.8f} "
                                  f"| w6={w6} | Q={new_Q} | it={iters} OPT={opt_cnt}{tag_b}", flush=True)
        if not accepted:
            for row in dropped_coords:
                add_one(row)
            stag += 1

        pen[ids_of(S_arr)] += 1
        if pen.max() > 45:
            pen >>= 1
        if stag >= 28:
            stag = 0
            pen[:] //= 3

    assert verify_c5_c7_5(best_arr), f"W{wid} verify failed!"
    # Final exact H_6 SDP vartheta_w!
    X = cp.Variable((6, 6), symmetric=True)
    sqw = np.sqrt(np.asarray(best_w6, dtype=np.float64))
    cons = [X >> 0, cp.trace(X) == 1] + [X[u, v] == 0 for u, v in H6_EDGES]
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(sqw, sqw), X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    th = float(prob.value)
    return {
        "wid": wid, "tag": tag, "mode": mode, "w6": best_w6, "Q": best_Q,
        "vartheta_w": th, "theta_rate": th ** 0.2, "s2a_rate": best_s2a,
        "breaks_record": best_brk, "iters": iters, "opt_cnt": opt_cnt,
        "atoms": best_atoms, "c5_vertices": best_arr.tolist(),
    }


def main():
    dur = float(sys.argv[1]) if len(sys.argv) > 1 else 100.0
    t0 = time.time()
    print(f"=== C_5 ⊠ C_7^5 ZERO-HIT H_6 CO-EVOLUTION (12T x {dur:.0f}s) ===", flush=True)
    nb_seeds = build_rattle_nonbase_seeds()
    b5_seed = build_baseR5_c5_seed()

    # 10 workers on genuinely NON-baseR5 basins (growing h=3->4->5->6+ & N), 2 workers on baseR5 boost_N (<100s)!
    jobs = []
    for w in range(10):
        tag, pts = nb_seeds[w % len(nb_seeds)]
        mode = "grow_h" if (w % 2 == 0) else "free_Q_N"
        jobs.append((w, tag, pts, mode, dur, 20267100 + w * 7919))
    jobs.append((10, "baseR5_N", b5_seed, "boost_N", min(dur, 90.0), 20267100 + 10 * 7919))
    jobs.append((11, "baseR5_growh", b5_seed, "grow_h", min(dur, 90.0), 20267100 + 11 * 7919))

    with mp.Pool(processes=12) as pool:
        res = pool.map(coev_worker, jobs)

    res.sort(key=lambda r: -r["s2a_rate"])
    print(f"\n=== C_5 ⊠ C_7^5 ZERO-HIT H_6 CO-EVOLUTION RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in res:
        print(f"  W{r['wid']:02d} ({r['tag']:14s} {r['mode']:8s}): w6={str(r['w6']):26s} | th^(1/5)={r['theta_rate']:.6f} | "
              f"s2a={r['s2a_rate']:.8f} | BRK={r['breaks_record']} | Q={r['Q']} | it={r['iters']} OPT={r['opt_cnt']}",
              flush=True)

    # Save best non-baseR5 H_6 champion AND overall best!
    nb_res = [r for r in res if not r["tag"].startswith("baseR5")]
    nb_top = nb_res[0]
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d5_cycle3_nonbase_champion.json", "w") as f:
        json.dump({
            "d": 5, "tag": nb_top["tag"], "weights": nb_top["w6"], "Q": nb_top["Q"],
            "vartheta_w": nb_top["vartheta_w"], "rate": nb_top["theta_rate"],
            "s2a_rate": nb_top["s2a_rate"], "breaks_record": nb_top["breaks_record"],
            "is_baseR5": False, "atoms": nb_top["atoms"],
        }, f)
    if res[0]["breaks_record"]:
        with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/WORLD_RECORD_H6_CHAMPION.json", "w") as f:
            json.dump(res[0], f)
        print("  *** SAVED WORLD_RECORD_H6_CHAMPION.json!! ***", flush=True)
    print(f"[c5_h6_coevolution] DONE in {time.time()-t0:.1f}s | Best non-baseR5 s2a={nb_top['s2a_rate']:.8f} (w6={nb_top['w6']})", flush=True)


if __name__ == "__main__":
    main()
