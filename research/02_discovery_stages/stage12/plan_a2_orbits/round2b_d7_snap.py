#!/usr/bin/env python3
"""
Round 2b d=7 Cloud Forensics:
1) Circular-phase MLE + coordinate-descent snapping across all 13 A1 d=7 clouds
2) Exact OR-Tools CP-SAT maximum independent core extraction (S_core)
3) Full |k| <= 3 exact DFT scan on key non-k7 clouds (a2k1_spec, a2k2_spec, a2_5p2_spec, cold_spec)
4) Tight-ball Snap-LNS CP-SAT push on top S_core candidates (k7_void, a2k1_spec, a2k2_spec)
"""
import glob
import itertools
import os
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits")
from snap_cloud_anyd import lee_inf_stats, optimize_shift_anyd, extract_core_anyd
from verify_witness import verify_points, save_witness

RES = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results"


def full_k3_dft(pts_f, label, top_n=12):
    t0 = time.time()
    M, d = pts_f.shape
    assert d == 7
    # Build half-space of nonzero k in {-3..3}^7 (first nonzero > 0) to halve work
    ks_all = np.array(list(itertools.product((-3, -2, -1, 0, 1, 2, 3), repeat=7)), dtype=np.float32)
    # Keep nonzero with first nonzero entry > 0
    nz_mask = np.any(ks_all != 0, axis=1)
    ks_nz = ks_all[nz_mask]
    # Vectorized first nonzero > 0 via sign of first nonzero
    first_nz = np.argmax(ks_nz != 0, axis=1)
    pos_mask = ks_nz[np.arange(len(ks_nz)), first_nz] > 0
    ks = ks_nz[pos_mask]  # 411,771 x 7
    pts32 = (pts_f * (2.0 * np.pi / 7.0)).astype(np.float32)

    top_heap = []
    chunk = 2048
    for s in range(0, len(ks), chunk):
        kb = ks[s:s + chunk]
        ang = pts32 @ kb.T  # M x chunk
        re = np.cos(ang).sum(axis=0)
        im = np.sin(ang).sum(axis=0)
        mag = np.sqrt(re * re + im * im) / M
        idx = np.argpartition(mag, -top_n)[-top_n:]
        for j in idx:
            top_heap.append((float(mag[j]), kb[j].astype(int).tolist()))
    top_heap.sort(reverse=True)
    print(f"  [{label}] Full |k|<=3 DFT ({len(ks)} pairs) in {time.time()-t0:.2f}s:")
    for val, k in top_heap[:top_n]:
        l2sq = sum(x * x for x in k)
        print(f"    |F(k)|/M = {val:.5f}  ||k||^2={l2sq:2d}  k = {k}")


def tight_ball_lns_d7(core_pts, peeled_pts, label, n_rounds=16, k_unf=120):
    d = 7
    N = 7**d
    pow7 = np.array([7**i for i in range(d)], dtype=np.int64)
    deltas = np.array(list(itertools.product((0, 1, 6), repeat=d)), dtype=np.int32)
    nz_deltas = deltas[np.any(deltas != 0, axis=1)]

    best_pts = list(map(tuple, core_pts.tolist()))
    rng = np.random.default_rng(7777)

    # Check initial void first
    blocked = np.zeros(N, dtype=np.uint8)
    cur_arr = np.array(best_pts, dtype=np.int32)
    chunk = 500
    for s in range(0, len(cur_arr), chunk):
        e = min(len(cur_arr), s + chunk)
        zs = ((cur_arr[s:e, None, :] + deltas[None, :, :]) % 7) @ pow7
        blocked[zs.ravel()] = 1
    void_idxs = np.where(blocked == 0)[0]
    print(f"  [{label}] initial void_U={len(void_idxs)}")
    if 0 < len(void_idxs) <= 8000:
        nu = len(void_idxs)
        u_arr = np.zeros((nu, d), dtype=np.int32)
        tmp = void_idxs.copy()
        for k in range(d):
            u_arr[:, k] = tmp % 7
            tmp //= 7
        pos_u = np.full(N, -1, dtype=np.int32)
        pos_u[void_idxs] = np.arange(nu, dtype=np.int32)
        m = cp_model.CpModel()
        xu = [m.NewBoolVar(f"v_{i}") for i in range(nu)]
        for s in range(0, nu, chunk):
            e = min(nu, s + chunk)
            hits = pos_u[((u_arr[s:e, None, :] + nz_deltas[None, :, :]) % 7) @ pow7]
            for r in range(e - s):
                i = s + r
                for j in hits[r][hits[r] > i]:
                    m.AddBoolOr([xu[i].Not(), xu[int(j)].Not()])
        m.Maximize(sum(xu))
        sv = cp_model.CpSolver()
        sv.parameters.num_search_workers = 10
        sv.parameters.max_time_in_seconds = 5.0
        st = sv.Solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            added = [tuple(int(z) for z in u_arr[i]) for i in range(nu) if sv.Value(xu[i]) == 1]
            if added:
                best_pts.extend(added)
                print(f"  [{label}] void fill +{len(added)} -> M={len(best_pts)}")

    for rnd in range(n_rounds):
        cur_arr = np.array(best_pts, dtype=np.int32)
        n_cur = len(cur_arr)
        if peeled_pts is not None and len(peeled_pts) > 0 and rnd % 2 == 0:
            center = peeled_pts[rng.integers(len(peeled_pts))]
        else:
            center = cur_arr[rng.integers(n_cur)]
        diff = np.abs(cur_arr - center[None, :])
        diff = np.minimum(diff, 7 - diff)
        # Tight Euclidean-weighted L_inf distance so void |U| stays compact!
        dist = diff.max(axis=1) + 0.05 * (diff * diff).sum(axis=1) + rng.uniform(0, 0.05, size=n_cur)
        unf_idx = np.argsort(dist)[:min(k_unf, n_cur)]
        unf_mask = np.zeros(n_cur, dtype=bool)
        unf_mask[unf_idx] = True
        fixed_arr = cur_arr[~unf_mask]

        blocked.fill(0)
        for s in range(0, len(fixed_arr), chunk):
            e = min(len(fixed_arr), s + chunk)
            zs = ((fixed_arr[s:e, None, :] + deltas[None, :, :]) % 7) @ pow7
            blocked[zs.ravel()] = 1
        U_idxs = np.where(blocked == 0)[0]
        nu = len(U_idxs)
        if nu == 0 or nu > 12000:
            continue
        u_arr = np.zeros((nu, d), dtype=np.int32)
        tmp = U_idxs.copy()
        for k in range(d):
            u_arr[:, k] = tmp % 7
            tmp //= 7
        pos_u = np.full(N, -1, dtype=np.int32)
        pos_u[U_idxs] = np.arange(nu, dtype=np.int32)

        m = cp_model.CpModel()
        xu = [m.NewBoolVar(f"u_{i}") for i in range(nu)]
        ec = 0
        for s in range(0, nu, chunk):
            e = min(nu, s + chunk)
            hits = pos_u[((u_arr[s:e, None, :] + nz_deltas[None, :, :]) % 7) @ pow7]
            for r in range(e - s):
                i = s + r
                for j in hits[r][hits[r] > i]:
                    m.AddBoolOr([xu[i].Not(), xu[int(j)].Not()])
                    ec += 1
        m.Maximize(sum(xu))
        sv = cp_model.CpSolver()
        sv.parameters.num_search_workers = 10
        sv.parameters.max_time_in_seconds = 6.0
        st = sv.Solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            chosen = [tuple(int(z) for z in u_arr[i]) for i in range(nu) if sv.Value(xu[i]) == 1]
            if len(fixed_arr) + len(chosen) > len(best_pts):
                best_pts = [tuple(int(z) for z in pt) for pt in fixed_arr] + chosen
                print(f"  [{label} rnd={rnd:2d} IMPROVED] |U|={nu} e={ec} {sv.StatusName(st)} -> M={len(best_pts)}")
    _, nv, ev = verify_points(best_pts, d=7)
    assert ev == 0
    print(f"  [{label}] FINAL verified M={nv}, edges={ev}")
    return best_pts


def main():
    files = sorted(glob.glob("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/runs/d7_*_best*.txt"))
    print(f"Found {len(files)} A1 d=7 clouds.")
    results = {}
    for fp in files:
        bn = os.path.basename(fp)
        pts_f = np.loadtxt(fp)
        md, nlt2, nlt15 = lee_inf_stats(pts_f)
        sc, sh, u_pts, uniq_idxs = optimize_shift_anyd(pts_f, n_rand=40, n_sweeps=2)
        core_pts, st = extract_core_anyd(u_pts, uniq_idxs, 7, time_limit=15.0)
        _, cn, ce = verify_points(core_pts.tolist(), d=7)
        assert ce == 0
        # Find peeled points (in u_pts but not in core_pts)
        pow7 = np.array([7**i for i in range(7)], dtype=np.int64)
        core_set = set((core_pts @ pow7).tolist())
        peel_mask = np.array([int(idx) not in core_set for idx in uniq_idxs])
        peeled_pts = u_pts[peel_mask]
        results[bn] = (pts_f, core_pts, peeled_pts, sc)
        print(f"  {bn:36s}: N={len(pts_f)} min_d={md:.5f} lt2={nlt2:6d} lt1.5={nlt15:3d} | snap dups={sc[2]:2d} edges={sc[1]:4d} | S_core={cn} ({st})")
        # Print slice range summary
        rngs = [f"{int(np.bincount(core_pts[:,c], minlength=7).min())}..{int(np.bincount(core_pts[:,c], minlength=7).max())}" for c in range(7)]
        print(f"    core slice min..max per axis: {rngs}")

    # Full |k|<=3 DFT on top non-k7 clouds
    for bn in ["d7_3700_a2k1_spec_best_cloud.txt", "d7_3700_a2k2_spec_best_cloud.txt",
               "d7_3700_a2_5p2_spec_best_cloud.txt", "d7_3700_cold_spec_best_cloud.txt"]:
        if bn in results:
            full_k3_dft(results[bn][0], bn, top_n=12)

    # Tight-ball Snap-LNS on key cores
    for bn, k_unf in [("d7_3700_k7_void_best_cloud.txt", 110),
                      ("d7_3700_k7_void_bestE_cloud.txt", 110),
                      ("d7_3800_k7_void_best_cloud.txt", 110),
                      ("d7_3700_a2k1_spec_best_cloud.txt", 120),
                      ("d7_3700_a2k2_spec_best_cloud.txt", 120)]:
        if bn in results:
            _, core_pts, peeled_pts, _ = results[bn]
            pushed = tight_ball_lns_d7(core_pts, peeled_pts, bn.replace("_cloud.txt", ""), n_rounds=12, k_unf=k_unf)
            tag = bn.replace("_cloud.txt", "")
            if len(pushed) >= 3686 or "a2k" in bn:
                save_witness(pushed, 7, os.path.join(RES, f"decoded_r2b_{tag}_M{len(pushed)}"), {"source": bn, "M": len(pushed)})


if __name__ == "__main__":
    main()
