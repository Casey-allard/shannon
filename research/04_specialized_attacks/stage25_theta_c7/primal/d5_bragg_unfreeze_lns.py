#!/usr/bin/env python3
"""
d5_bragg_unfreeze_lns.py
Full-Torus Unfreezing Forge for Non-baseR5 d=5 Reciprocal-Bragg Crystals!
Starts from diverse non-baseR5 Bragg-peeled crystals (|S| ~ 356..365+, ZERO baseR5 seeds!)
and melts/unfreezes them completely on the full torus C_7^5 using:
  - Orthogonal 2-Slice Hyperplane CP-SAT (exact 2^5-hypercube cliques, |U| ~ 220..360)
  - 3-Slice Hyperplane CP-SAT (for deep >= 363 climbing)
  - 5D Spherical Torus-Ball LNS CP-SAT (frees 35..55 closest cubes across ALL 5 axes!)
  - Diversity modes: unconstrained, chiral-penalized (low max_inv), and strictly chiral (|S cap -S|=0)
Saves a rich pool of ALL distinct |S| >= 363 sets (including multi-pocket swap neighbors!)
with exact non-baseR5 orbit certification!
"""
import json
import multiprocessing as mp
import os
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

D = 5
N = 7 ** D
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)

COORDS = np.zeros((N, D), dtype=np.int8)
for v in range(N):
    x = v
    for c in range(D):
        COORDS[v, c] = x // POW7[c]
        x %= POW7[c]

NEG_V = np.zeros(N, dtype=np.int32)
for v in range(N):
    nv = 0
    for c in range(D):
        nv += ((7 - int(COORDS[v, c])) % 7) * int(POW7[c])
    NEG_V[v] = nv

BITS5 = np.array([[((m >> c) & 1) for c in range(D)] for m in range(32)], dtype=np.int8)
OFFS_243 = np.array(
    [[d0, d1, d2, d3, d4]
     for d0 in (-1, 0, 1) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)
     for d3 in (-1, 0, 1) for d4 in (-1, 0, 1)],
    dtype=np.int8,
)
SLICE_VERTS = [[np.where(COORDS[:, c] == r)[0].astype(np.int32) for r in range(7)] for c in range(D)]

BASER5_MAX_INVS = {342, 346}
BASER5_SLICES_BH = [[50, 50, 51, 52, 54, 55, 55], [50, 50, 52, 52, 53, 55, 55],
                    [50, 51, 51, 52, 54, 54, 55], [50, 51, 51, 52, 54, 54, 55],
                    [50, 51, 52, 52, 53, 54, 55]]
BASER5_SLICES_BV = [[50, 51, 51, 52, 54, 54, 55]] * 5

def closed_nbrs(v):
    return (((COORDS[v] + OFFS_243) % 7) * POW7).sum(axis=1)

def verify_set(verts, strict_chiral=False):
    s = sorted(set(int(v) for v in verts))
    if len(s) != len(verts):
        return False, "dup"
    arr = COORDS[s]
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    cl = np.all(dist <= 1, axis=2)
    np.fill_diagonal(cl, False)
    if np.any(cl):
        return False, "conflict"
    if strict_chiral:
        ss = set(s)
        for v in s:
            if int(NEG_V[v]) in ss:
                return False, "not_chiral"
    return True, "ok"

def orbit_fingerprint(verts):
    arr = COORDS[verts]
    sl = sorted([sorted([int(np.sum(arr[:, j] == r)) for r in range(7)]) for j in range(D)])
    ind = np.zeros((7,) * D, dtype=np.float64)
    for c in arr:
        ind[tuple(c)] = 1.0
    F = np.fft.fftn(ind)
    inv_cnt = np.rint(np.fft.ifftn(F * F).real).astype(np.int64)
    P = np.abs(F) ** 2
    sh = [0.0] * (D + 1)
    for idx in np.ndindex((7,) * D):
        sh[sum(1 for x in idx if x != 0)] += float(P[idx])
    sh = [round(x / N, 3) for x in sh]
    max_inv = int(inv_cnt.max())
    min_inv = int(inv_cnt.min())
    is_b5 = (len(verts) == 367 and max_inv in BASER5_MAX_INVS and (sl == BASER5_SLICES_BH or sl == BASER5_SLICES_BV))
    return max_inv, min_inv, min(min(r) for r in sl), sl, sh, is_b5

def solve_window_cpsat(U, old_in_U, pen, mode, fixed_S, time_limit, rng):
    if len(U) == 0:
        return [], "EMPTY"
    chiral_forbid = None
    if mode == "strict_chiral":
        chiral_forbid = np.zeros(N, dtype=np.bool_)
        for u in fixed_S:
            chiral_forbid[NEG_V[u]] = True
        U = [int(u) for u in U if not chiral_forbid[u] and int(NEG_V[u]) != u]
        if len(U) == 0:
            return [], "EMPTY"
    elif mode == "anti_inv":
        chiral_forbid = np.zeros(N, dtype=np.bool_)
        for u in fixed_S:
            chiral_forbid[NEG_V[u]] = True

    u_arr = np.asarray(U, dtype=np.int32)
    m = len(u_arr)
    u_to_idx = {int(u): i for i, u in enumerate(u_arr)}

    c_coords = (COORDS[u_arr][:, None, :] - BITS5[None, :, :]) % 7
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

    uniq_cliques = set()
    for lst in cubes.values():
        if len(lst) >= 2:
            uniq_cliques.add(tuple(lst))

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(m)]
    for clq in uniq_cliques:
        if len(clq) == 2:
            model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
        else:
            model.AddAtMostOne([x[i] for i in clq])

    if mode == "strict_chiral":
        seen_p = set()
        for i, u in enumerate(u_arr):
            j = u_to_idx.get(int(NEG_V[u]))
            if j is not None and i < j and (i, j) not in seen_p:
                seen_p.add((i, j))
                model.AddBoolOr([x[i].Not(), x[j].Not()])

    old_set = set(old_in_U)
    for i, u in enumerate(u_arr):
        model.AddHint(x[i], 1 if int(u) in old_set else 0)

    # Objective: 100000 per vertex (strictly dominates tie-break penalty!)
    # In anti_inv mode, penalize -u matches by 200 (never sacrifices 1 vertex, strongly breaks inversion symmetry!)
    coeffs = []
    for u in u_arr:
        p = min(int(pen[u]), 60)
        anti = 200 if (mode == "anti_inv" and chiral_forbid[u]) else 0
        noise = int(rng.integers(0, 15))
        coeffs.append(100000 - p * 4 - anti - noise)
    model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(time_limit)
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = int(rng.integers(1, 1000000))
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen = [int(u_arr[i]) for i in range(m) if solver.Value(x[i]) == 1]
        return chosen, ("OPT" if st == cp_model.OPTIMAL else "FEAS")
    return list(old_in_U), "FAIL"

def worker_main(args):
    wid, seed_verts, seed_tag, mode, duration_sec, rng_seed = args
    rng = np.random.default_rng(rng_seed)
    t0 = time.time()

    blocked = np.zeros(N, dtype=np.int16)
    in_S = np.zeros(N, dtype=np.bool_)
    pen = np.zeros(N, dtype=np.int32)
    S = []

    def add_vs(vs):
        for v in vs:
            in_S[v] = True
            S.append(v)
            blocked[closed_nbrs(v)] += 1

    def rem_vs(vs):
        vset = set(vs)
        for v in vs:
            in_S[v] = False
            blocked[closed_nbrs(v)] -= 1
        S[:] = [u for u in S if u not in vset]

    # Load seed (if strict_chiral, peel inversion pairs first!)
    init_vs = list(seed_verts)
    if mode == "strict_chiral":
        # Shift seed to minimum raw_inv first? Just drop one of each inversion pair greedily
        kept = []
        used = set()
        rng.shuffle(init_vs)
        for v in init_vs:
            nv = int(NEG_V[v])
            if nv != v and nv not in used:
                kept.append(v)
                used.add(v)
        init_vs = kept
    add_vs(init_vs)

    best_S = list(S)
    best_sz = len(S)
    # Save diverse snapshots at high size (for multi-pocket H_6 / V_r extraction!)
    snapshots = [(best_sz, sorted(best_S))]
    seen_snaps = {tuple(sorted(best_S))}
    iters = 0
    stag = 0
    opt_cnt = 0

    while time.time() - t0 < duration_sec:
        iters += 1
        r_mode = rng.random()

        if r_mode < 0.20:
            # 1-slice exact window (super fast OPT!)
            c = int(rng.integers(0, D))
            r0 = int(rng.integers(0, 7))
            win_verts = SLICE_VERTS[c][r0]
            tlim = 0.25
            wtag = "s1"
        elif r_mode < 0.72:
            # 2-slice orthogonal hyperplane window (~105 cubes!)
            c = int(rng.integers(0, D))
            r0 = int(rng.integers(0, 7))
            win_verts = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
            tlim = 0.50 if len(S) >= 362 else 0.35
            wtag = "s2"
        elif r_mode < 0.88:
            # 5D spherical torus ball window (drop k = 28..45 closest vertices of S!)
            center = COORDS[int(rng.integers(0, N))]
            s_arr = np.asarray(S, dtype=np.int32)
            diff = np.abs(COORDS[s_arr] - center[None, :])
            dist = np.minimum(diff, 7 - diff)
            l1 = dist.sum(axis=1) * 3 + dist.max(axis=1) * 2
            k_drop = int(rng.integers(26, 46))
            idx_drop = np.argpartition(l1, min(k_drop, len(s_arr) - 1))[:k_drop]
            old_in_win = [int(s_arr[i]) for i in idx_drop]
            rem_vs(old_in_win)
            U = np.where(blocked == 0)[0].astype(np.int32)
            if len(U) > 550:
                # Cap U to closest 550 free vertices to center
                ud = np.abs(COORDS[U] - center[None, :])
                ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
                U = U[np.argpartition(ul1, 550)[:550]]
            chosen, st = solve_window_cpsat(U, old_in_win, pen, mode, S, 0.55, rng)
            if st == "OPT":
                opt_cnt += 1
            if len(chosen) >= len(old_in_win):
                add_vs(chosen)
                stag = 0 if len(chosen) > len(old_in_win) else stag + 1
            else:
                add_vs(old_in_win)
                stag += 1
            win_verts = None
            wtag = "ball"
        else:
            # 3-slice deep hyperplane window!
            c = int(rng.integers(0, D))
            r0 = int(rng.integers(0, 7))
            win_verts = np.concatenate([SLICE_VERTS[c][(r0 + k) % 7] for k in range(3)])
            tlim = 0.80
            wtag = "s3"

        if win_verts is not None:
            old_in_win = [int(v) for v in win_verts if in_S[v]]
            rem_vs(old_in_win)
            U = win_verts[blocked[win_verts] == 0]
            chosen, st = solve_window_cpsat(U, old_in_win, pen, mode, S, tlim, rng)
            if st == "OPT":
                opt_cnt += 1
            if len(chosen) >= len(old_in_win):
                add_vs(chosen)
                stag = 0 if len(chosen) > len(old_in_win) else stag + 1
            else:
                add_vs(old_in_win)
                stag += 1

        for u in S:
            pen[u] += 1
        if pen.max() > 50:
            pen >>= 1

        if len(S) > best_sz:
            best_sz = len(S)
            best_S = list(S)
            el = time.time() - t0
            print(f"  [{el:5.1f}s] W{wid:02d} ({mode:13s} {seed_tag:10s}) NEW BEST |S|={best_sz} (it={iters}, {wtag}, |U|={len(U)}, {st})", flush=True)

        if len(S) >= max(362, best_sz - 1) and len(snapshots) < 16:
            key = tuple(sorted(S))
            if key not in seen_snaps:
                seen_snaps.add(key)
                snapshots.append((len(S), list(key)))

        # If stuck for 30 iterations, do a mild localized kick (-1..-2 allowed via dropping 12 local vertices)
        if stag >= 32:
            stag = 0
            pen[:] //= 3
            center = COORDS[int(rng.integers(0, N))]
            s_arr = np.asarray(S, dtype=np.int32)
            diff = np.abs(COORDS[s_arr] - center[None, :])
            l1 = np.minimum(diff, 7 - diff).sum(axis=1)
            k_drop = int(rng.integers(14, 24))
            idx_drop = np.argpartition(l1, min(k_drop, len(s_arr) - 1))[:k_drop]
            rem_vs([int(s_arr[i]) for i in idx_drop])
            # Immediately re-solve free vertices with pure random weights (escape local minimum!)
            U = np.where(blocked == 0)[0].astype(np.int32)
            if len(U) <= 500:
                chosen, _ = solve_window_cpsat(U, [], np.zeros(N, dtype=np.int32), mode, S, 0.35, rng)
                add_vs(chosen)
            else:
                rng.shuffle(U)
                for v in U:
                    v = int(v)
                    if blocked[v] == 0:
                        if mode == "strict_chiral" and (NEG_V[v] == v or in_S[NEG_V[v]]):
                            continue
                        add_vs([v])

    ok, msg = verify_set(best_S, strict_chiral=(mode == "strict_chiral"))
    assert ok, f"Worker {wid} failed verify: {msg}"
    return wid, mode, seed_tag, best_sz, sorted(best_S), iters, opt_cnt, snapshots

def main():
    in_json = sys.argv[1]
    out_json = sys.argv[2]
    duration = float(sys.argv[3]) if len(sys.argv) > 3 else 75.0

    data = json.load(open(in_json))
    raw_w = data["witnesses"]
    # Pick diverse seeds: prioritize asym, Euler-sheared (eps > 0), low max_inv, AND top sizes!
    asym_w = [w for w in raw_w if w["family"] == "asym"]
    sheared_w = [w for w in raw_w if w["euler_eps"] > 0]
    all_sorted = sorted(raw_w, key=lambda w: (-w["size"], w["max_inv"]))

    seeds = []
    used_idx = set()
    def pick(lst, max_k):
        cnt = 0
        for w in lst:
            k = (w["size"], w["max_inv"], w["family"], w["euler_eps"])
            if k not in used_idx:
                used_idx.add(k)
                seeds.append(w)
                cnt += 1
                if cnt >= max_k:
                    break
    pick(asym_w, 5)
    pick(sheared_w, 3)
    pick(all_sorted, 12)

    modes = [
        "unconstrained", "unconstrained", "unconstrained", "unconstrained",
        "anti_inv", "anti_inv", "anti_inv", "anti_inv",
        "strict_chiral", "strict_chiral", "strict_chiral", "strict_chiral",
    ]
    n_workers = 12
    jobs = []
    for wid in range(n_workers):
        sw = seeds[wid % len(seeds)]
        tag = f"{sw['family']}_{sw['size']}_e{int(sw['euler_eps']*100)}"
        jobs.append((wid, sw["vertices"], tag, modes[wid], duration, 20262599 + wid * 7919))

    print(f"[d5_bragg_unfreeze_lns] Launching {n_workers} workers ({duration:.1f}s) from {len(seeds)} non-baseR5 Bragg seeds...", flush=True)
    t0 = time.time()
    with mp.Pool(processes=n_workers) as pool:
        results = pool.map(worker_main, jobs)

    el = time.time() - t0
    witnesses = []
    seen_vs = set()
    for wid, mode, stag, bsz, bS, iters, opt_cnt, snaps in results:
        max_inv, min_inv, min1d, sl, sh, is_b5 = orbit_fingerprint(bS)
        print(f"  W{wid:02d} ({mode:13s} {stag:12s}): best={bsz} | max_inv={max_inv:3d} | min1d={min1d:2d} | is_baseR5={is_b5} | it={iters} (OPT={opt_cnt}) | snaps={len(snaps)}", flush=True)
        for sz, vs in [(bsz, bS)] + snaps:
            t_vs = tuple(vs)
            if t_vs in seen_vs:
                continue
            seen_vs.add(t_vs)
            ok, _ = verify_set(vs, strict_chiral=(mode == "strict_chiral"))
            if not ok:
                continue
            mi, mni, m1, sl2, sh2, ib5 = orbit_fingerprint(vs)
            witnesses.append({
                "size": int(sz), "worker": int(wid), "mode": mode, "seed_tag": stag,
                "max_inv": int(mi), "min_inv": int(mni), "min_1d_slice": int(m1),
                "is_baseR5": bool(ib5), "slices": sl2, "shells": sh2,
                "vertices": [int(v) for v in vs],
            })

    witnesses.sort(key=lambda w: (-w["size"], w["is_baseR5"], w["max_inv"]))
    out = {
        "d": 5, "elapsed_sec": round(el, 2),
        "best_size": int(witnesses[0]["size"]) if witnesses else 0,
        "best_non_baseR5": max((w["size"] for w in witnesses if not w["is_baseR5"]), default=0),
        "best_strict_chiral": max((w["size"] for w in witnesses if w["mode"] == "strict_chiral"), default=0),
        "witnesses": witnesses[:80],
    }
    with open(out_json, "w") as f:
        json.dump(out, f)
    print(f"[d5_bragg_unfreeze_lns] Done in {el:.1f}s | best={out['best_size']} | best_non_baseR5={out['best_non_baseR5']} | best_chiral={out['best_strict_chiral']} | saved={len(out['witnesses'])}", flush=True)

if __name__ == "__main__":
    main()
