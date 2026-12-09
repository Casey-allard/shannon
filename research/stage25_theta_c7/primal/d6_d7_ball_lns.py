#!/usr/bin/env python3
"""
d6_d7_ball_lns.py
Full-Torus Spherical-Ball Exact 2^d-Hypercube Clique CP-SAT LNS for C_7^6 (117,649v) and C_7^7 (823,543v)!
Never constructs the full graph: maintains incremental closed-neighborhood counts only in active ball
or directly via fast vectorized numpy distance queries against the M (~1100 or ~3600) vertices of S!

Each LNS move drops k = 22..45 spatially clustered vertices of S around a random center in C_7^d,
identifies ALL newly freed vertices in the local torus neighborhood (|U| ~ 200..450), encodes EVERY
conflict via exact 2^d-hypercube cliques, and solves with CP-SAT!
Target: Push d=6 past > 1,109 (from 1,095 & Bragg crystals) and d=7 past > 3,686 (from 3,570 & Bragg crystals)!
"""
import itertools
import json
import multiprocessing as mp
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

def verify_indep_coords(arr):
    m = len(arr)
    # Check duplicates
    d = arr.shape[1]
    pow7 = np.array([7 ** (d - 1 - c) for c in range(d)], dtype=np.int64)
    ids = (arr.astype(np.int64) * pow7[None, :]).sum(axis=1)
    if len(np.unique(ids)) != m:
        return False
    for i in range(0, m, 256):
        ch = arr[i:i+256]
        diff = np.abs(ch[:, None, :] - arr[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        cl = np.all(dist <= 1, axis=2)
        for r in range(len(ch)):
            cl[r, i + r] = False
        if np.any(cl):
            return False
    return True

def ball_lns_worker(args):
    wid, d, init_coords, mode, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    pow7 = np.array([7 ** (d - 1 - c) for c in range(d)], dtype=np.int64)
    bits_d = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int8)
    offs_3 = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int8)

    # Current independent set as (M, d) int8 array and set of ids
    S_coords = np.array(init_coords, dtype=np.int8)
    # For d=6 (N=117,649), full blocked array is only 235 KB (fits in L2!).
    # For d=7 (N=823,543), full blocked array is only 1.6 MB (fits in L3!).
    N = 7 ** d
    blk = np.zeros(N, dtype=np.int16)
    in_S = np.zeros(N, dtype=np.bool_)
    pen = np.zeros(N, dtype=np.int16)

    def ids_of(coords):
        return (coords.astype(np.int64) * pow7[None, :]).sum(axis=1)

    def add_one(c_vec):
        vid = int((c_vec.astype(np.int64) * pow7).sum())
        in_S[vid] = True
        nb = (((c_vec[None, :] + offs_3) % 7).astype(np.int64) * pow7[None, :]).sum(axis=1)
        blk[nb] += 1
        return vid

    def rem_one(c_vec):
        vid = int((c_vec.astype(np.int64) * pow7).sum())
        in_S[vid] = False
        nb = (((c_vec[None, :] + offs_3) % 7).astype(np.int64) * pow7[None, :]).sum(axis=1)
        blk[nb] -= 1
        return vid

    S_list = []  # list of (vid, c_vec_tuple)
    # Build initial state
    for row in S_coords:
        vid = int((row.astype(np.int64) * pow7).sum())
        if mode == "strict_chiral":
            neg_c = (7 - row) % 7
            nvid = int((neg_c.astype(np.int64) * pow7).sum())
            if nvid == vid or in_S[nvid]:
                continue
        if blk[vid] == 0:
            add_one(row)
            S_list.append(row.copy())

    S_arr = np.array(S_list, dtype=np.int8)
    best_arr = S_arr.copy()
    best_sz = len(S_arr)
    iters = 0
    stag = 0
    opt_cnt = 0

    def to_coords_batch(vids):
        out = np.zeros((len(vids), d), dtype=np.int8)
        x = vids.copy()
        for c in range(d):
            out[:, c] = x // pow7[c]
            x %= pow7[c]
        return out

    while time.time() - t0 < duration_sec:
        iters += 1
        M = len(S_arr)
        # Pick random center near one of current S vertices (or uniform on torus)
        if rng.random() < 0.7:
            center = S_arr[int(rng.integers(0, M))]
        else:
            center = rng.integers(0, 7, size=d, dtype=np.int8)

        diff = np.abs(S_arr.astype(np.int16) - center[None, :].astype(np.int16))
        dist = np.minimum(diff, 7 - diff)
        # Alternate 50% Anisotropic Fiber-Cutting Column Ball (wide on first d-5 coords, tight on last 5 coords!)
        # and 50% Isotropic Spherical Ball!
        if rng.random() < 0.55 and d >= 6:
            k_base = d - 5
            score_d = dist[:, :k_base].sum(axis=1) * 1 + dist[:, k_base:].sum(axis=1) * 5 + dist[:, k_base:].max(axis=1) * 3
        else:
            score_d = dist.sum(axis=1) * 3 + dist.max(axis=1) * 2
        if d == 6:
            k_drop = int(rng.integers(40, 85))
        elif d == 7:
            k_drop = int(rng.integers(50, 105))
        else:
            k_drop = int(rng.integers(40, 85))
        k_drop = min(k_drop, M - 1)
        idx_drop = np.argpartition(score_d, k_drop)[:k_drop]
        drop_mask = np.zeros(M, dtype=np.bool_)
        drop_mask[idx_drop] = True
        dropped_coords = S_arr[idx_drop]
        kept_coords = S_arr[~drop_mask]

        # Remove dropped_coords and collect ALL newly freed vertices in their union of closed neighborhoods!
        # Wait: EVERY newly freed vertex MUST lie in union_{v in dropped} N[v]! (Since before removal,
        # S was maximal or near-maximal, and only vertices in N[dropped] had blk decremented!)
        cand_set = []
        for row in dropped_coords:
            rem_one(row)
            nb = (((row[None, :] + offs_3) % 7).astype(np.int64) * pow7[None, :]).sum(axis=1)
            cand_set.append(nb)
        cand_ids = np.unique(np.concatenate(cand_set))
        U = cand_ids[blk[cand_ids] == 0]

        if mode == "strict_chiral" and len(U) > 0:
            uc = to_coords_batch(U)
            neg_u = (((7 - uc) % 7).astype(np.int64) * pow7[None, :]).sum(axis=1)
            keep_m = (neg_u != U) & (~in_S[neg_u])
            U = U[keep_m]

        if len(U) > (540 if d == 6 else (460 if d == 7 else 360)):
            cap = 540 if d == 6 else (460 if d == 7 else 360)
            uc = to_coords_batch(U)
            ud = np.abs(uc.astype(np.int16) - center[None, :].astype(np.int16))
            ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
            U = U[np.argpartition(ul1, cap)[:cap]]
            # Ensure dropped_coords themselves are included in U so old solution is always feasible!
            drop_ids = ids_of(dropped_coords)
            U = np.unique(np.concatenate([U, drop_ids]))

        m = len(U)
        if m <= k_drop:
            for row in dropped_coords:
                add_one(row)
            continue

        u_coords = to_coords_batch(U)
        # Exact 2^d-hypercube cliques covering ALL conflicts in C_7^d[U]!
        c_coords = (u_coords[:, None, :] - bits_d[None, :, :]) % 7
        cube_ids = (c_coords.astype(np.int64) * pow7[None, None, :]).sum(axis=2)
        cubes = {}
        for i in range(m):
            row = cube_ids[i]
            for b in range(len(bits_d)):
                cid = int(row[b])
                lst = cubes.get(cid)
                if lst is None:
                    cubes[cid] = [i]
                else:
                    lst.append(i)
        uniq_clq = {tuple(lst) for lst in cubes.values() if len(lst) >= 2}

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in uniq_clq:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        if mode == "strict_chiral":
            u_to_i = {int(u): i for i, u in enumerate(U)}
            neg_u = (((7 - u_coords) % 7).astype(np.int64) * pow7[None, :]).sum(axis=1)
            seen_p = set()
            for i, nu in enumerate(neg_u):
                j = u_to_i.get(int(nu))
                if j is not None and i < j and (i, j) not in seen_p:
                    seen_p.add((i, j))
                    model.AddBoolOr([x[i].Not(), x[j].Not()])

        drop_id_set = set(int(z) for z in ids_of(dropped_coords))
        for i, u in enumerate(U):
            model.AddHint(x[i], 1 if int(u) in drop_id_set else 0)

        coeffs = [100000 - min(int(pen[u]), 40) * 5 - int(rng.integers(0, 12)) for u in U]
        model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 0.55 if d == 6 else (0.65 if d == 7 else 0.75)
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 1000000))
        st = solver.Solve(model)

        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen_idx = [i for i in range(m) if solver.Value(x[i]) == 1]
            if len(chosen_idx) >= k_drop:
                chosen_coords = u_coords[chosen_idx]
                for row in chosen_coords:
                    add_one(row)
                S_arr = np.vstack([kept_coords, chosen_coords])
                if len(chosen_idx) > k_drop:
                    stag = 0
                else:
                    stag += 1
            else:
                for row in dropped_coords:
                    add_one(row)
                stag += 1
        else:
            for row in dropped_coords:
                add_one(row)
            stag += 1

        # Penalty bump on active ball / S
        s_ids = ids_of(S_arr)
        pen[s_ids] += 1
        if pen.max() > 45:
            pen >>= 1

        if len(S_arr) > best_sz:
            best_sz = len(S_arr)
            best_arr = S_arr.copy()
            el = time.time() - t0
            print(f"  [{el:5.1f}s] d={d} W{wid:02d} ({mode:13s}) NEW BEST |S|={best_sz} (r={best_sz**(1.0/d):.6f}, it={iters}, |U|={m}, OPT={opt_cnt})", flush=True)

        if stag >= 40:
            stag = 0
            pen[:] //= 3

    assert verify_indep_coords(best_arr), f"d={d} W{wid} verify failed!"
    min1d = min(int(np.sum(best_arr[:, c] == r)) for c in range(d) for r in range(7))
    # Raw chirality check
    s_set = set(tuple(int(x) for x in row) for row in best_arr)
    raw_inv = sum(1 for row in best_arr if tuple((7 - int(x)) % 7 for x in row) in s_set)
    return wid, mode, best_sz, min1d, raw_inv, best_arr.tolist(), iters, opt_cnt

def load_coords(path, d):
    data = json.load(open(path))
    vs = data["vertices"]
    if isinstance(vs[0], int):
        pow7 = [7 ** (d - 1 - c) for c in range(d)]
        out = []
        for v in vs:
            x = int(v); row = []
            for c in range(d): row.append(x // pow7[c]); x %= pow7[c]
            out.append(row)
        return out
    return vs

def main():
    d = int(sys.argv[1])
    seed_paths = sys.argv[2].split(",")
    out_json = sys.argv[3]
    duration = float(sys.argv[4]) if len(sys.argv) > 4 else 60.0

    seeds = [load_coords(p, d) for p in seed_paths]
    print(f"[d6_d7_ball_lns] d={d}, loaded {len(seeds)} seeds (sizes={[len(s) for s in seeds]}), 12 workers x {duration:.0f}s -> {out_json}", flush=True)
    modes = ["unconstrained"] * 8 + ["strict_chiral"] * 4
    jobs = [(w, d, seeds[w % len(seeds)], modes[w], duration, 20266700 + d * 1000 + w * 7919) for w in range(12)]

    t0 = time.time()
    with mp.Pool(processes=12) as pool:
        results = pool.map(ball_lns_worker, jobs)

    results.sort(key=lambda r: (-r[2], r[4]))
    best = results[0]
    best_chiral = max((r for r in results if r[1] == "strict_chiral"), key=lambda r: r[2])
    print(f"\n[d6_d7_ball_lns] d={d} DONE in {time.time()-t0:.1f}s:", flush=True)
    for r in results:
        print(f"  W{r[0]:02d} ({r[1]:13s}): |S|={r[2]} (r={r[2]**(1.0/d):.6f}) | min1d={r[3]} | raw_inv={r[4]} | it={r[6]} (OPT={r[7]})", flush=True)

    out = {
        "d": d, "size": best[2], "rate": best[2] ** (1.0 / d),
        "mode": best[1], "min_1d_slice": best[3], "raw_inv": best[4],
        "vertices": best[5],
        "best_chiral": {
            "size": best_chiral[2], "rate": best_chiral[2] ** (1.0 / d),
            "min_1d_slice": best_chiral[3], "raw_inv": best_chiral[4],
            "vertices": best_chiral[5],
        },
    }
    with open(out_json, "w") as f:
        json.dump(out, f)

if __name__ == "__main__":
    main()
