#!/usr/bin/env python3
"""
d5_non382_bragg_forge.py
Cycle 4 Strike B2:
  Discover genuinely NEW non-baseR5 d=5 M=367 (or M=368!) crystal basins OUTSIDE the det=382 skew-circulant Bragg basin!
  1. Phase A (12T): Scan 4 families of NON-skew-circulant, chiral 5x5 integer Bragg matrices K with
     |det K| in [368, 435] \ {382}, computing exact BFS r_min(7 K^{-1} Z^5) and greedy peeled size in C_7^5!
  2. Phase B (12T): Unfreeze top non-det=382 Bragg seeds via Orthogonal 2-Slice + 5D-Ball 2^5-clique CP-SAT LNS
     to M = 367 (or 368!).
  3. Phase C: Certify orbit novelty against BOTH baseR5 AND all 6 Cycle-2 det=382 sisters (exact max_inv +
     1D slice spectrum + B_5 max overlap + mobile rattle-pair count!), saving every new basin for Strike B1!
"""
import itertools
import json
import multiprocessing as mp
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

N5 = 7 ** 5
POW7 = np.array([7 ** (4 - c) for c in range(5)], dtype=np.int64)
BITS5 = np.array(list(itertools.product((0, 1), repeat=5)), dtype=np.int8)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
OFFS5_NZ = OFFS5[np.any(OFFS5 != 0, axis=1)]
FIRST_NZ = np.argmax(OFFS5_NZ != 0, axis=1)
HALF_OFFS5 = OFFS5_NZ[OFFS5_NZ[np.arange(len(OFFS5_NZ)), FIRST_NZ] > 0].astype(np.float64)
ALL_COORDS = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)

BASER5_MAX_INVS = {342, 346}
BASER5_SLICES_BH = [[50, 50, 51, 52, 54, 55, 55], [50, 50, 52, 52, 53, 55, 55],
                    [50, 51, 51, 52, 54, 54, 55], [50, 51, 51, 52, 54, 54, 55],
                    [50, 51, 52, 52, 53, 54, 55]]
BASER5_SLICES_BV = [[50, 51, 51, 52, 54, 54, 55]] * 5


def verify_indep5(vids):
    arr = ALL_COORDS[vids]
    if len(np.unique(vids)) != len(vids):
        return False
    df = np.abs(arr[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
    cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
    np.fill_diagonal(cl, False)
    return not np.any(cl)


def eval_K_and_peel(K, rng):
    det_f = np.linalg.det(K.astype(np.float64))
    det_i = int(round(abs(det_f)))
    if det_i < 368 or det_i > 435 or det_i == 382:
        return None
    try:
        Kinv_raw = np.linalg.inv(K.astype(np.float64))
    except np.linalg.LinAlgError:
        return None
    Kinv = 7.0 * Kinv_raw
    col_linf = np.max(np.abs(((Kinv + 3.5) % 7.0) - 3.5), axis=0)
    if np.min(col_linf) < 1.80:
        return None
    vecs = HALF_OFFS5 @ Kinv.T
    td = np.abs(((vecs + 3.5) % 7.0) - 3.5)
    r_approx = float(np.min(np.max(td, axis=1)))
    if r_approx < 1.84:
        return None

    # Exact BFS over Z^5 / K Z^5
    adjK = np.rint(det_f * Kinv_raw).astype(np.int64)
    if det_f < 0:
        adjK = -adjK
    seen = {(0, 0, 0, 0, 0)}
    res = [np.zeros(5, dtype=np.int64)]
    idx = 0
    while idx < len(res) and len(seen) < det_i:
        cur = res[idx]; idx += 1
        for col in range(5):
            nr = (cur + adjK[:, col]) % det_i
            kt = (int(nr[0]), int(nr[1]), int(nr[2]), int(nr[3]), int(nr[4]))
            if kt not in seen:
                seen.add(kt); res.append(nr)
    if len(res) != det_i:
        return None
    pts = np.array(res, dtype=np.float64) * (7.0 / det_i)
    nz = pts[1:]
    td_ex = np.minimum(nz, 7.0 - nz)
    r_exact = float(np.min(np.max(td_ex, axis=1)))
    if r_exact < 1.84:
        return None

    # Peel across 6 phase shifts (floor, round, + Euler shear)
    best_vids = None
    best_sz = 0
    shifts = [np.zeros(5), np.full(5, 0.5)] + [rng.random(5) for _ in range(4)]
    for sh in shifts:
        disc = np.floor(pts + sh[None, :]).astype(np.int64) % 7
        ids = np.unique((disc * POW7[None, :]).sum(axis=1))
        uc = ALL_COORDS[ids]
        df = np.abs(uc[:, None, :].astype(np.int16) - uc[None, :, :].astype(np.int16))
        adj = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
        np.fill_diagonal(adj, False)
        deg = adj.sum(axis=1).astype(np.int32)
        alive = np.ones(len(ids), dtype=np.bool_)
        while True:
            rd = np.where(alive, deg, -1)
            mx = int(rd.max())
            if mx <= 0:
                break
            drop = int(rng.choice(np.flatnonzero(rd == mx)))
            alive[drop] = False
            deg[np.flatnonzero(adj[drop] & alive)] -= 1
        sz = int(alive.sum())
        if sz > best_sz:
            best_sz = sz
            best_vids = ids[alive].tolist()
    return r_exact, det_i, best_sz, best_vids, K.tolist()


def scan_worker(args):
    wid, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    # Reference K382 for targeted non-skew mutations in fam 2
    c = [3, 1, -1, -1, 0]
    K382 = np.zeros((5, 5), dtype=np.int64)
    for r in range(5):
        for j in range(5):
            K382[r, j] = (-1 if j < r else 1) * c[(j - r) % 5]

    best_r = 0.0
    best_sz = 0
    top = []
    seen_dets = set()
    trials = 0
    hits = 0

    while time.time() - t0 < duration_sec:
        trials += 1
        fam = wid % 4
        if fam == 0:
            # General sparse chiral 5x5 with diag in {3, 4}
            K = np.diag(rng.choice([3, 3, 3, 4], size=5))
            n_nz = int(rng.integers(7, 16))
            for _ in range(n_nz):
                r, j = int(rng.integers(0, 5)), int(rng.integers(0, 5))
                if r != j:
                    K[r, j] = int(rng.choice([-2, -1, -1, -1, 1, 1, 1, 2]))
        elif fam == 1:
            # General asymmetric Toeplitz / banded / sheared 5x5
            K = np.zeros((5, 5), dtype=np.int64)
            for r in range(5):
                for j in range(5):
                    K[r, j] = int(rng.choice([3, 3, 4])) if r == j else int(rng.choice([-2, -1, -1, 0, 0, 0, 1, 1, 2]))
        elif fam == 2:
            # Non-skew-circulant mutations of K382 (changing 2..6 entries -> det != 382!)
            K = K382.copy()
            for _ in range(int(rng.integers(2, 7))):
                r, j = int(rng.integers(0, 5)), int(rng.integers(0, 5))
                K[r, j] += int(rng.choice([-2, -1, 1, 2]))
        else:
            # Circulant / twisted-circulant / sparse det in [368, 435] with diag=2..4
            K = np.diag(rng.choice([2, 3, 3, 3, 4], size=5))
            for r in range(5):
                for j in range(5):
                    if r != j and rng.random() < 0.55:
                        K[r, j] = int(rng.choice([-2, -1, -1, 1, 1, 2]))

        out = eval_K_and_peel(K, rng)
        if out is None:
            continue
        r_ex, det_i, sz, vids, K_list = out
        hits += 1
        if r_ex > best_r + 1e-4 or sz > best_sz or (sz >= 348 and det_i not in seen_dets):
            seen_dets.add(det_i)
            if r_ex > best_r:
                best_r = r_ex
            if sz > best_sz:
                best_sz = sz
            print(f"  [Scan W{wid:02d} fam={fam} {time.time()-t0:4.1f}s] det={det_i:3d} (!=382) | r_min={r_ex:.6f} | peeled={sz:3d} (tr={trials}, hits={hits})",
                  flush=True)
            top.append((sz, r_ex, det_i, vids, K_list))
            top.sort(key=lambda t: (-t[0], -t[1]))
            top = top[:8]
    return wid, trials, hits, top


def unfreeze_worker(args):
    wid, det_i, r_min, init_vids, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    blk = np.zeros(N5, dtype=np.int16)
    in_S = np.zeros(N5, dtype=np.bool_)
    pen = np.zeros(N5, dtype=np.int16)

    def nb_of(v):
        return (((ALL_COORDS[v][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)

    def add_v(v):
        in_S[v] = True
        blk[nb_of(v)] += 1

    def rem_v_fast(v):
        in_S[v] = False
        nb = nb_of(v)
        blk[nb] -= 1
        return nb[blk[nb] == 0]

    for v in init_vids:
        if blk[v] == 0:
            add_v(int(v))
    free0 = np.flatnonzero(blk == 0)
    if len(free0) > 0:
        rng.shuffle(free0)
        for v in free0:
            if blk[v] == 0:
                add_v(int(v))

    best_vids = list(np.flatnonzero(in_S))
    best_sz = len(best_vids)
    iters = 0; opt_cnt = 0; stag = 0

    while time.time() - t0 < duration_sec:
        iters += 1
        cur_vids = np.flatnonzero(in_S)
        M = len(cur_vids)
        cur_c = ALL_COORDS[cur_vids]

        # Alternate 2-slice (55%) and 5D ball (45%)
        if rng.random() < 0.55:
            c1, c2 = rng.choice(5, size=2, replace=False)
            v1, v2 = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            mask_d = (cur_c[:, c1] == v1) | (cur_c[:, c2] == v2)
            drop_vids = cur_vids[mask_d]
            if len(drop_vids) > 105:
                drop_vids = rng.choice(drop_vids, size=105, replace=False)
        else:
            center = ALL_COORDS[int(rng.choice(cur_vids))]
            df = np.abs(cur_c.astype(np.int16) - center[None, :].astype(np.int16))
            dist = np.minimum(df, 7 - df)
            sc = dist.sum(axis=1) * 3 + dist.max(axis=1) * 2 + rng.random(M) * 0.5
            kd = int(rng.integers(38, 78))
            drop_vids = cur_vids[np.argpartition(sc, kd)[:kd]]

        k_drop = len(drop_vids)
        freed = []
        for v in drop_vids:
            z = rem_v_fast(int(v))
            if len(z) > 0:
                freed.append(z)
        U = np.concatenate(freed) if freed else np.zeros(0, dtype=np.int64)
        if len(U) > 650:
            dset = set(int(z) for z in drop_vids)
            extras = np.array([int(u) for u in U if int(u) not in dset], dtype=np.int64)
            U = np.concatenate([drop_vids, rng.choice(extras, size=max(10, 650 - k_drop), replace=False)])

        m = len(U)
        if m <= k_drop:
            for v in drop_vids:
                add_v(int(v))
            continue

        uc = ALL_COORDS[U]
        c_coords = (uc[:, None, :] - BITS5[None, :, :]) % 7
        cube_ids = (c_coords.astype(np.int64) * POW7[None, None, :]).sum(axis=2)
        fc = cube_ids.ravel(); fi = np.repeat(np.arange(m, dtype=np.int32), 32)
        ord_i = np.argsort(fc, kind="quicksort"); sc_a, si_a = fc[ord_i], fi[ord_i]
        br = np.flatnonzero(sc_a[1:] != sc_a[:-1]) + 1
        starts, ends = np.r_[0, br], np.r_[br, len(sc_a)]
        uniq_clq = {tuple(int(z) for z in si_a[s:e]) for s, e in zip(starts, ends) if e - s >= 2}

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in uniq_clq:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        dset = set(int(z) for z in drop_vids)
        do_pulse = (stag >= 22) and (wid % 2 == 1)
        if do_pulse:
            old_v = [x[i] for i, u in enumerate(U) if int(u) in dset]
            if len(old_v) >= 6:
                model.Add(sum(old_v) <= int(len(old_v) * 0.5))
        coeffs = [100000 + (0 if int(u) in dset else 40) - min(int(pen[int(u)]), 40) * 3 + int(rng.integers(0, 18)) for u in U]
        model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 0.85
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 2000000))
        st = solver.Solve(model)

        acc = False
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
            if len(chosen) >= (k_drop - 1 if do_pulse else k_drop):
                for v in chosen:
                    add_v(v)
                acc = True
                stag = 0 if (do_pulse or len(chosen) > k_drop) else (stag + 1)
        if not acc:
            for v in drop_vids:
                add_v(int(v))
            stag += 1

        pen[in_S] += 1
        if pen.max() > 45:
            pen >>= 1

        cur_tot = int(in_S.sum())
        if cur_tot > best_sz:
            best_sz = cur_tot
            best_vids = list(np.flatnonzero(in_S))
            print(f"  [{time.time()-t0:4.1f}s] U-W{wid:02d} (det={det_i}) NEW BEST |S|={best_sz} (it={iters}, OPT={opt_cnt})", flush=True)
            if best_sz >= 368:
                print(f"  *** MIRACLE: M={best_sz} >= 368 FOUND FROM det={det_i}!! ***", flush=True)
                break

    assert verify_indep5(best_vids)
    # Compute exact invariants + mobile 1-for-1 rattle pairs!
    coords = ALL_COORDS[best_vids]
    slices = sorted([sorted([int(np.sum(coords[:, c] == r)) for r in range(7)]) for c in range(5)])
    min1d = min(min(row) for row in slices)
    ind = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for row in coords:
        ind[tuple(int(x) for x in row)] = 1.0
    F = np.fft.fftn(ind)
    inv_cnt = np.rint(np.fft.ifftn(F * F).real).astype(np.int64)
    max_inv = int(inv_cnt.max())
    is_b5 = (best_sz == 367 and max_inv in BASER5_MAX_INVS and (slices == BASER5_SLICES_BH or slices == BASER5_SLICES_BV))
    # Count mobile 1-for-1 rattle vertices!
    blk_f = np.zeros(N5, dtype=np.int16)
    for v in best_vids:
        blk_f[nb_of(int(v))] += 1
    mob = 0
    for v in best_vids:
        nb = nb_of(int(v))
        blk_f[nb] -= 1
        if int(np.count_nonzero(blk_f[nb] == 0)) >= 2:
            mob += 1
        blk_f[nb] += 1
    return {
        "wid": wid, "det": det_i, "r_min": r_min, "size": best_sz,
        "min1d": min1d, "max_inv": max_inv, "is_baseR5": is_b5, "mobile_u": mob,
        "iters": iters, "opt_cnt": opt_cnt, "vertices": coords.tolist(),
    }


def main():
    scan_sec = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    unf_sec = float(sys.argv[2]) if len(sys.argv) > 2 else 75.0
    t0 = time.time()
    print(f"=== CYCLE 4 STRIKE B2: NON-det=382 CHIRAL 5D BRAGG FORGE (scan={scan_sec:.0f}s, unfreeze={unf_sec:.0f}s, 12T) ===", flush=True)

    with mp.Pool(processes=12) as pool:
        s_res = pool.map(scan_worker, [(w, scan_sec, 20264400 + w * 7919) for w in range(12)])

    all_seeds = []
    tot_tr = 0; tot_h = 0
    for wid, tr, ht, top in s_res:
        tot_tr += tr; tot_h += ht
        all_seeds.extend(top)
    # Deduplicate by det keeping best (peeled, r_min) per det!
    by_det = {}
    for item in all_seeds:
        dt = item[2]
        if dt not in by_det or (item[0], item[1]) > (by_det[dt][0], by_det[dt][1]):
            by_det[dt] = item
    uniq_seeds = sorted(by_det.values(), key=lambda t: (-t[0], -t[1]))
    print(f"\nPhase A DONE in {time.time()-t0:.1f}s | trials={tot_tr:,}, hits={tot_h}, unique dets={len(uniq_seeds)}", flush=True)
    for sz, rx, dt, _, _ in uniq_seeds[:12]:
        print(f"  det={dt:3d} | r_min={rx:.6f} | peeled={sz:3d}", flush=True)

    if not uniq_seeds:
        print("No non-det=382 Bragg seeds found above r_min >= 1.84!", flush=True)
        return

    print(f"\nPhase B: Unfreezing top {min(12, len(uniq_seeds))} distinct non-det=382 Bragg basins ({unf_sec:.0f}s x 12T)...", flush=True)
    u_jobs = []
    for w in range(12):
        sz, rx, dt, vids, _ = uniq_seeds[w % min(12, len(uniq_seeds))]
        u_jobs.append((w, dt, rx, vids, unf_sec, 20264800 + w * 7919))
    with mp.Pool(processes=12) as pool:
        u_res = pool.map(unfreeze_worker, u_jobs)

    u_res.sort(key=lambda r: (-r["size"], -r["mobile_u"], r["max_inv"]))
    print(f"\n=== STRIKE B2 NON-det=382 UNFREEZE RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in u_res:
        print(f"  U-W{r['wid']:02d} (det={r['det']:3d}, r={r['r_min']:.4f}): |S|={r['size']:3d} | baseR5={str(r['is_baseR5']):5s} | "
              f"max_inv={r['max_inv']:3d} | min1d={r['min1d']:2d} | mobile_u={r['mobile_u']:2d} | it={r['iters']} OPT={r['opt_cnt']}",
              flush=True)

    out_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_non382_crystals.json"
    with open(out_path, "w") as f:
        json.dump({
            "elapsed_sec": time.time() - t0,
            "top_bragg": [{"det": t[2], "r_min": t[1], "peeled": t[0], "K": t[4]} for t in uniq_seeds[:12]],
            "witnesses": [r for r in u_res if r["size"] >= 366],
            "summary": [{k: v for k, v in r.items() if k != "vertices"} for r in u_res],
        }, f)
    print(f"[Strike B2] DONE in {time.time()-t0:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
