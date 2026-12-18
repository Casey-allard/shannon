#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 6c (`wc_s23_p6c_prime_beatty_and_cpsat_heal.py`)

PRIME-MODULUS BEATTY QUASI-LATTICES, NONLINEAR BIN-THRESHOLD WARPING, & CP-SAT CAVITY HEALING!

Key Number-Theoretic Insight from Probe 6b:
  Composite moduli (e.g. 368 = 16*23, 1110 = 2*3*5*37) have short subgroups collapsing coordinates,
  whereas PRIME moduli (107, 109, 367, 373, 1109, 1117, 3691, 3907) have ZERO proper subgroups:
    - d=4 M=109 (PRIME!) already hit cont_d = 1.9266 with ONLY 5 conflicts out of 109 (> 108!)
    - d=6 M=1109 (PRIME!) already hit cont_d = 1.9504, pruned >= 1,012 cold from 6 integers!

This probe runs:
  1. Exhaustive d=3 Beatty check (M=31, 32, 33) + nonlinear 7-bin threshold tuning Q_theta!
  2. Deep Prime-modulus Beatty search on d=4 (107, 109, 113), d=5 (353, 359, 367, 373, 379),
     d=6 (1109, 1117, 1123), d=7 (3691, 3907) with direct discrete-conflict coordinate refinement!
  3. Exact CP-SAT LNS Cavity Healing around our best d=4 M=109 (5-conflict) & M=108 Beatty crystals
     in full C_7^4 (2,401v, <= 8 threads!) testing if local re-packing around the 5 conflicts
     produces alpha(C_7^4) >= 109!
  4. Nonlinear 7-bin threshold optimization & quadratic-phase Beatty maps on d=4, 5, 6!
"""
import json
import math
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from wc_s23_p6_beatty_korobov_nonlinear_primal import verify_is_exact, discrete_beatty_conflicts
from wc_s23_p6b_beatty_maxdist_and_nonlinear_warp import score_cyclic_batch, optimize_beatty_dim

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


def beatty_conflicts_general_bins(M, w, phi, bins_per_axis):
    r"""Evaluate exact discrete conflicts for NONLINEAR unequal-width quantization:
      x_j(t) = searchsorted(bins_per_axis[j], (t * w_j + phi_j) % M) in 0..6
    where bins_per_axis[j] has 6 sorted thresholds 0 < b1 < b2 < ... < b6 < M!"""
    d = len(w)
    t = np.arange(M, dtype=np.int64)
    pts = np.empty((M, d), dtype=np.int8)
    for j in range(d):
        u = (t * int(w[j]) + int(phi[j])) % M
        pts[:, j] = np.searchsorted(bins_per_axis[j], u, side="right").astype(np.int8)
    # Fast conflict check (when w[0] == 1, window is max gap between 2 bins in coord 0!)
    b0 = np.concatenate([[0], bins_per_axis[0], [M]])
    # Max width of 2 adjacent bins in coord 0 (mod M)
    widths = np.diff(b0)
    win = int(max(widths[i] + widths[(i + 1) % 7] for i in range(7))) + 2
    confl = 0
    for delta in range(1, min(win + 1, (M // 2) + 1)):
        shifted = np.roll(pts, -delta, axis=0)
        diff = np.abs(pts.astype(np.int16) - shifted.astype(np.int16))
        lee = np.minimum(diff, 7 - diff)
        c = int(np.sum(np.all(lee <= 1, axis=1)))
        if M % 2 == 0 and delta == M // 2:
            c //= 2
        confl += c
    return confl, pts


def tune_nonlinear_bins(M, w, phi, n_iters=600, seed=0):
    r"""Coordinate hill-climb over the 6*d bin thresholds b_{j,1}..b_{j,6} in [1, M-1]
    to minimize exact discrete conflicts (starting from uniform floor(k*M/7))!"""
    rng = np.random.default_rng(seed + M)
    d = len(w)
    bins = [np.array([(k * M + 6) // 7 for k in range(1, 7)], dtype=np.int64) for _ in range(d)]
    # Check uniform match: floor(7*u/M) == k <=> u in [ceil(kM/7), ceil((k+1)M/7) - 1]!
    # With side="right", searchsorted([b1..b6], u) gives 0 if u < b1, 1 if b1 <= u < b2, ...
    # Wait: ceil(kM/7) = (k*M + 6)//7, so u >= b_k iff 7*u >= k*M iff floor(7*u/M) >= k! EXACT!
    best_c, best_pts = beatty_conflicts_general_bins(M, w, phi, bins)
    if best_c == 0:
        return 0, bins, best_pts
    cur_bins = [b.copy() for b in bins]
    cur_c = best_c
    for it in range(n_iters):
        j = int(rng.integers(0, d))
        k = int(rng.integers(0, 6))
        delta = int(rng.choice([-3, -2, -1, 1, 2, 3]))
        old = cur_bins[j][k]
        lo = 1 if k == 0 else int(cur_bins[j][k - 1]) + 1
        hi = M - 1 if k == 5 else int(cur_bins[j][k + 1]) - 1
        nv = min(hi, max(lo, int(old) + delta))
        if nv == old:
            continue
        cur_bins[j][k] = nv
        c_try, pts_try = beatty_conflicts_general_bins(M, w, phi, cur_bins)
        if c_try <= cur_c:
            cur_c = c_try
            if c_try < best_c:
                best_c = c_try
                bins = [b.copy() for b in cur_bins]
                best_pts = pts_try
                if best_c == 0:
                    return 0, bins, best_pts
        else:
            cur_bins[j][k] = old
    return best_c, bins, best_pts


def exhaustive_d3_beatty():
    print("\n=== EXHAUSTIVE d = 3 CYCLIC BEATTY CHECK (M = 30, 31, 32, 33) ===", flush=True)
    res = []
    for M in [30, 31, 32, 33]:
        t0 = time.time()
        half = M // 2
        ws = [[1, a, b] for a in range(1, half + 1) for b in range(a, half + 1)]
        W = np.array(ws, dtype=np.int64)
        md, ds, nv, thr = score_cyclic_batch(M, W)
        # Check top 30 by (ds, -md) on exact discrete conflicts + nonlinear bin tuning!
        top = np.lexsort((-md, ds))[:30]
        best_c = 999
        best_w = None
        best_md = int(md.max())
        best_ds = int(ds.min())
        for idx in top:
            c, _ = discrete_beatty_conflicts(M, W[idx])
            if c < best_c:
                best_c = c; best_w = W[idx].tolist()
            if c == 0:
                break
        # Also try nonlinear bin tuning on best_w!
        nb_c, _, nb_pts = tune_nonlinear_bins(M, best_w, [0, 0, 0], n_iters=400)
        if nb_c == 0:
            ok, cc = verify_is_exact(nb_pts, 3)
            assert ok and cc == 0
        print(f"  [d=3 M={M}] EXHAUSTIVE ({len(ws)} w's): max_cont_d={7.0*best_md/M:.4f} (min_ds={best_ds}), "
              f"uniform_confl={best_c}, nonlin_bin_confl={nb_c} | w={best_w} [{time.time()-t0:.2f}s]", flush=True)
        res.append({"M": M, "max_cont_d": 7.0 * best_md / M, "min_ds": best_ds,
                    "uniform_confl": best_c, "nonlin_bin_confl": nb_c, "w": best_w})
    return res


def cpsat_cavity_heal_c7_4(seed_pts, target_size=109, keep_fracs=(0.75, 0.60, 0.45), time_limit=15.0):
    r"""Given a near-IS crystal `seed_pts` of size ~109 in C_7^4 (with ~5 conflicts!),
    delete ALL conflicting vertices + a radius/random cavity around them, freeze the
    remaining non-conflicting crystal core, and solve EXACT CP-SAT on the free cavity
    of C_7^4 (2,401 vertices, <= 8 threads!) to test if it heals to >= 109!!"""
    print(f"\n=== CP-SAT CAVITY HEALING ON C_7^4 (seed M={len(seed_pts)}, target >= {target_size}) ===", flush=True)
    # Build C_7^4 adjacency cleanly
    N = 7 ** 4
    pts_all = np.array(list(np.ndindex((7, 7, 7, 7))), dtype=np.int8)
    # Map tuple -> idx
    def to_id(p):
        return int(p[0]) * 343 + int(p[1]) * 49 + int(p[2]) * 7 + int(p[3])

    seed_ids = [to_id(p) for p in seed_pts]
    # Remove duplicates if any
    seed_ids = list(dict.fromkeys(seed_ids))

    # Build neighbor list of C_7^4 (each vertex has 3^4 - 1 = 80 neighbors!)
    nbrs = [[] for _ in range(N)]
    offs = [o for o in np.ndindex((3, 3, 3, 3)) if o != (1, 1, 1, 1)]
    offs = [(o[0]-1, o[1]-1, o[2]-1, o[3]-1) for o in offs]
    for i in range(N):
        p = pts_all[i]
        a, b, c, d_ = int(p[0]), int(p[1]), int(p[2]), int(p[3])
        nb = []
        for da, db, dc, dd in offs:
            nb.append(((a + da) % 7) * 343 + ((b + db) % 7) * 49 + ((c + dc) % 7) * 7 + ((d_ + dd) % 7))
        nbrs[i] = nb

    # Identify conflicting vertices in seed_ids!
    seed_set = set(seed_ids)
    bad = set()
    for u in seed_ids:
        for v in nbrs[u]:
            if v in seed_set:
                bad.add(u); bad.add(v)
    good_core = [u for u in seed_ids if u not in bad]
    print(f"  Seed unique={len(seed_ids)}, bad_verts={len(bad)}, clean_core={len(good_core)}", flush=True)

    rng = np.random.default_rng(123)
    best_M = 0
    best_sol = None
    for kf in keep_fracs:
        for trial in range(3):
            # Freeze a subset of good_core!
            n_keep = int(round(kf * len(good_core)))
            keep = set(rng.choice(good_core, size=n_keep, replace=False).tolist())
            # Blocked vertices = keep union N(keep)
            blocked = set(keep)
            for u in keep:
                blocked.update(nbrs[u])
            free = [v for v in range(N) if v not in blocked]
            # Solve exact CP-SAT on free subgraph!
            model = cp_model.CpModel()
            xv = {v: model.NewBoolVar(f"x{v}") for v in free}
            free_set = set(free)
            for v in free:
                for u in nbrs[v]:
                    if u > v and u in free_set:
                        model.Add(xv[v] + xv[u] <= 1)
            # Also add 2^4-clique cuts inside free!
            for c0 in range(7):
                for c1 in range(7):
                    for c2 in range(7):
                        for c3 in range(7):
                            clq = []
                            for da in (0, 1):
                                for db in (0, 1):
                                    for dc in (0, 1):
                                        for dd in (0, 1):
                                            vid = ((c0+da)%7)*343 + ((c1+db)%7)*49 + ((c2+dc)%7)*7 + ((c3+dd)%7)
                                            if vid in free_set:
                                                clq.append(xv[vid])
                            if len(clq) >= 3:
                                model.Add(sum(clq) <= 1)
            model.Maximize(sum(xv.values()))
            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = time_limit
            solver.parameters.num_search_workers = 8
            status = solver.Solve(model)
            tot = len(keep) + int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
            st_name = solver.StatusName(status)
            print(f"    [keep={len(keep):2d}/{len(good_core)} | free={len(free):4d}] -> M={tot:3d} ({st_name}, {solver.WallTime():.2f}s)", flush=True)
            if tot > best_M:
                best_M = tot
                sol_ids = list(keep) + [v for v in free if solver.Value(xv[v])]
                best_sol = pts_all[sol_ids]
            if best_M >= target_size:
                ok, cc = verify_is_exact(best_sol, 4)
                assert ok and cc == 0
                wpath = os.path.join(OUT_DIR, f"BREAKTHROUGH_c7_4_M{best_M}.txt")
                np.savetxt(wpath, best_sol, fmt="%d")
                print(f"  !!! BREAKTHROUGH alpha(C_7^4) >= {best_M} VERIFIED & SAVED: {wpath} !!!", flush=True)
                return best_M, best_sol
    return best_M, best_sol


def main():
    t0 = time.time()
    out = {}
    out["d3_exhaustive"] = exhaustive_d3_beatty()

    print("\n=== DEEP PRIME-MODULUS BEATTY LADDER + NONLINEAR BIN TUNING ===", flush=True)
    prime_targets = [
        (4, 107, 150000),
        (4, 109, 250000),
        (4, 113, 150000),
        (5, 353, 150000),
        (5, 359, 150000),
        (5, 367, 250000),
        (5, 373, 250000),
        (5, 379, 200000),
        (6, 1109, 200000),
        (6, 1117, 200000),
        (6, 1123, 200000),
        (7, 3691, 80000),
        (7, 3907, 80000),
    ]
    p_res = []
    d4_109_best = None
    for (d, M, ns) in prime_targets:
        rec = optimize_beatty_dim(d, M, n_samples=ns, n_climb_seeds=16, seed=99)
        # Try nonlinear bin tuning on the winner if conflicts <= 120!
        if 0 < rec["discrete_confl"] <= 120 and d <= 6:
            nb_c, nb_bins, nb_pts = tune_nonlinear_bins(M, rec["w"], rec["phi"], n_iters=500)
            rec["nonlin_bin_confl"] = nb_c
            print(f"      -> nonlinear 7-bin warp on d={d} M={M}: confl {rec['discrete_confl']} -> {nb_c}!", flush=True)
            if nb_c == 0:
                ok, cc = verify_is_exact(nb_pts, d)
                assert ok and cc == 0
                wpath = os.path.join(OUT_DIR, f"witness_nonlin_beatty_d{d}_M{M}.txt")
                np.savetxt(wpath, nb_pts, fmt="%d")
                print(f"      *** SAVED 0-CONFLICT NONLINEAR-BIN BEATTY WITNESS: {wpath} ***", flush=True)
            if d == 4 and M == 109:
                d4_109_best = nb_pts
        elif d == 4 and M == 109:
            _, d4_109_best = discrete_beatty_conflicts(M, rec["w"], rec["phi"])
        rec.pop("pts", None)
        p_res.append(rec)
    out["prime_beatty"] = p_res

    # Run CP-SAT cavity healing on our best d=4 M=109 crystal!
    if d4_109_best is not None:
        best_m4, _ = cpsat_cavity_heal_c7_4(d4_109_best, target_size=109, keep_fracs=(0.75, 0.55, 0.35), time_limit=12.0)
        out["d4_109_cpsat_heal_best"] = best_m4

    out_path = os.path.join(OUT_DIR, "wc_s23_p6c_prime_beatty_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
