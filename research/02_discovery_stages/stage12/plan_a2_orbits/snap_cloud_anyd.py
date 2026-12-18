#!/usr/bin/env python3
"""
Dimension-agnostic (d=5,6,7) circular-phase MLE + coordinate-descent snapper,
exact OR-Tools CP-SAT S_core extractor, and sparse-array Snap-LNS.
"""
import itertools
import os
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits")
from verify_witness import verify_points, save_witness


def lee_inf_stats(pts_f):
    n, d = pts_f.shape
    min_d = 7.0
    n_lt2 = 0
    n_lt15 = 0
    for i in range(n):
        diff = np.abs(pts_f[i + 1:] - pts_f[i])
        diff = np.minimum(diff, 7.0 - diff)
        linf = diff.max(axis=1)
        if len(linf):
            md = float(linf.min())
            if md < min_d:
                min_d = md
            n_lt2 += int((linf < 2.0 - 1e-6).sum())
            n_lt15 += int((linf < 1.5 - 1e-6).sum())
    return min_d, n_lt2, n_lt15


def fast_snap_score_anyd(pts_f, sh):
    u = np.mod(np.round(pts_f + sh).astype(np.int8), 7)
    n, d = u.shape
    # Bucket by axis-0 value (0..6) to avoid n x n matrix allocation for d=7 (n~3904)
    pow7 = np.array([7**k for k in range(d)], dtype=np.int64)
    buckets = [np.where(u[:, 0] == r)[0] for r in range(7)]
    ii_list, jj_list, eq0_list = [], [], []
    for r in range(7):
        idx_r = buckets[r]
        if len(idx_r) == 0:
            continue
        # Same value r (i < j)
        if len(idx_r) >= 2:
            a, b = np.triu_indices(len(idx_r), k=1)
            ii_list.append(idx_r[a])
            jj_list.append(idx_r[b])
            eq0_list.append(np.ones(len(a), dtype=bool))
        # Adjacent value (r + 1) mod 7
        idx_n = buckets[(r + 1) % 7]
        if len(idx_n) > 0:
            aa = np.repeat(idx_r, len(idx_n))
            bb = np.tile(idx_n, len(idx_r))
            swap = aa > bb
            ii_s = np.where(swap, bb, aa)
            jj_s = np.where(swap, aa, bb)
            ii_list.append(ii_s)
            jj_list.append(jj_s)
            eq0_list.append(np.zeros(len(ii_s), dtype=bool))
    if not ii_list:
        return (0, 0, 0), u
    ii = np.concatenate(ii_list)
    jj = np.concatenate(jj_list)
    eq = np.concatenate(eq0_list)
    for c in range(1, d):
        dc = np.abs(u[ii, c] - u[jj, c])
        keep = (dc <= 1) | (dc == 6)
        ii, jj, eq = ii[keep], jj[keep], eq[keep] & (dc[keep] == 0)
        if len(ii) == 0:
            return (0, 0, 0), u

    idxs = u.astype(np.int64) @ pow7
    uniq_cnt = len(np.unique(idxs))
    dups = n - uniq_cnt
    if dups == 0:
        edges = int(len(ii))
    else:
        seen_edge = set()
        for a, b, is_eq in zip(idxs[ii], idxs[jj], eq):
            if not is_eq:
                x, y = (int(a), int(b)) if a < b else (int(b), int(a))
                seen_edge.add((x, y))
        edges = len(seen_edge)
    return (edges + dups, edges, dups), u


def optimize_shift_anyd(pts_f, n_rand=60, n_sweeps=2):
    n, d = pts_f.shape
    z = np.exp(2j * np.pi * pts_f).mean(axis=0)
    sh0 = np.mod(-np.angle(z) / (2.0 * np.pi), 1.0)
    sh_hist = np.zeros(d)
    for c in range(d):
        frac = np.mod(pts_f[:, c], 1.0)
        best_r, best_s = 9e9, 0.0
        for b in range(25):
            s = b / 25.0
            r = np.abs(np.mod(frac + s + 0.5, 1.0) - 0.5).mean()
            if r < best_r:
                best_r, best_s = r, s
        sh_hist[c] = best_s

    rng = np.random.default_rng(12345)
    candidates = [np.zeros(d), np.full(d, 0.5), sh0, sh_hist]
    for _ in range(n_rand):
        candidates.append(rng.uniform(0.0, 1.0, size=d))

    best_sc = (10**9, 10**9, 10**9)
    best_sh = np.zeros(d)
    best_u = None
    for sh in candidates:
        sc, u = fast_snap_score_anyd(pts_f, sh)
        if sc < best_sc:
            best_sc, best_sh, best_u = sc, sh.copy(), u
            if best_sc[0] == 0:
                break

    if best_sc[0] > 0:
        for _ in range(n_sweeps):
            improved = False
            for c in range(d):
                u = best_u
                axes = [k for k in range(d) if k != c]
                # Bucket on axes[0]
                b0 = [np.where(u[:, axes[0]] == r)[0] for r in range(7)]
                ii_l, jj_l = [], []
                for r in range(7):
                    ir = b0[r]
                    if len(ir) >= 2:
                        a, b = np.triu_indices(len(ir), k=1)
                        ii_l.append(ir[a])
                        jj_l.append(ir[b])
                    inext = b0[(r + 1) % 7]
                    if len(ir) > 0 and len(inext) > 0:
                        aa = np.repeat(ir, len(inext))
                        bb = np.tile(inext, len(ir))
                        ii_l.append(np.minimum(aa, bb))
                        jj_l.append(np.maximum(aa, bb))
                if not ii_l:
                    continue
                ii = np.concatenate(ii_l)
                jj = np.concatenate(jj_l)
                for k in axes[1:]:
                    dk = np.abs(u[ii, k] - u[jj, k])
                    keep = (dk <= 1) | (dk == 6)
                    ii, jj = ii[keep], jj[keep]
                    if len(ii) == 0:
                        break
                if len(ii) == 0:
                    continue
                fc_i, fc_j = pts_f[ii, c], pts_f[jj, c]
                grid = np.linspace(0.0, 1.0, 30, endpoint=False)
                best_c_raw = 10**9
                for val in grid:
                    ui = np.mod(np.round(fc_i + val).astype(np.int8), 7)
                    uj = np.mod(np.round(fc_j + val).astype(np.int8), 7)
                    dc = np.abs(ui - uj)
                    raw = int(((dc <= 1) | (dc == 6)).sum())
                    if raw <= best_c_raw:
                        sh_try = best_sh.copy()
                        sh_try[c] = val
                        sc, u_try = fast_snap_score_anyd(pts_f, sh_try)
                        if sc < best_sc:
                            best_sc, best_sh, best_u = sc, sh_try, u_try
                            best_c_raw = raw
                            improved = True
            if not improved or best_sc[0] == 0:
                break

    pow7 = np.array([7**k for k in range(d)], dtype=np.int64)
    idxs = best_u.astype(np.int64) @ pow7
    uniq_idxs, first_idx = np.unique(idxs, return_index=True)
    u_pts = best_u[first_idx].astype(np.int32)
    return best_sc, best_sh, u_pts, uniq_idxs


def extract_core_anyd(u_pts, uniq_idxs, d, time_limit=10.0):
    N = 7**d
    pow7 = np.array([7**k for k in range(d)], dtype=np.int64)
    deltas = np.array(list(itertools.product((0, 1, 6), repeat=d)), dtype=np.int32)
    nz_deltas = deltas[np.any(deltas != 0, axis=1)]

    nu_s = len(uniq_idxs)
    pos_map = np.full(N, -1, dtype=np.int32)
    pos_map[uniq_idxs] = np.arange(nu_s, dtype=np.int32)

    m_core = cp_model.CpModel()
    xc = [m_core.NewBoolVar(f"c_{i}") for i in range(nu_s)]
    # Chunk nbr lookup to bound peak memory even at d=7 (3904 x 2186 = 8.5M)
    chunk = 500
    for s in range(0, nu_s, chunk):
        e = min(nu_s, s + chunk)
        nbr_pts = (u_pts[s:e, None, :] + nz_deltas[None, :, :]) % 7
        nbr_idxs = nbr_pts @ pow7
        hits = pos_map[nbr_idxs]
        for row_idx in range(e - s):
            i = s + row_idx
            h = hits[row_idx]
            for j in h[h > i]:
                m_core.AddBoolOr([xc[i].Not(), xc[int(j)].Not()])
    m_core.Maximize(sum(xc))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 10
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(m_core)
    core_idx = [i for i in range(nu_s) if solver.Value(xc[i]) == 1]
    return u_pts[core_idx], solver.StatusName(st)


def snap_lns_anyd(core_pts, d, n_rounds=15, k_unf=220, label="cloud"):
    N = 7**d
    pow7 = np.array([7**k for k in range(d)], dtype=np.int64)
    deltas = np.array(list(itertools.product((0, 1, 6), repeat=d)), dtype=np.int32)
    nz_deltas = deltas[np.any(deltas != 0, axis=1)]
    best_pts = list(map(tuple, core_pts.tolist()))
    rng = np.random.default_rng(777)

    for rnd in range(n_rounds):
        cur_arr = np.array(best_pts, dtype=np.int32)
        n_cur = len(cur_arr)
        mode = rnd % 2
        if mode == 0:
            center = cur_arr[rng.integers(n_cur)]
            diff = np.abs(cur_arr - center[None, :])
            diff = np.minimum(diff, 7 - diff)
            linf = diff.max(axis=1)
            order = np.argsort(linf + rng.uniform(0, 0.25, size=n_cur))
            unf_idx = order[:min(k_unf, n_cur)]
        else:
            unf_idx = rng.choice(n_cur, size=min(k_unf, n_cur), replace=False)

        unf_mask = np.zeros(n_cur, dtype=bool)
        unf_mask[unf_idx] = True
        fixed_arr = cur_arr[~unf_mask]

        blocked = np.zeros(N, dtype=np.uint8)
        chunk = 500
        for s in range(0, len(fixed_arr), chunk):
            e = min(len(fixed_arr), s + chunk)
            zs = ((fixed_arr[s:e, None, :] + deltas[None, :, :]) % 7) @ pow7
            blocked[zs.ravel()] = 1
        U_idxs = np.where(blocked == 0)[0]
        nu = len(U_idxs)
        if nu == 0 or nu > 15000:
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
            nbr_u = ((u_arr[s:e, None, :] + nz_deltas[None, :, :]) % 7) @ pow7
            hits = pos_u[nbr_u]
            for r in range(e - s):
                i = s + r
                h = hits[r]
                for j in h[h > i]:
                    m.AddBoolOr([xu[i].Not(), xu[int(j)].Not()])
                    ec += 1
        m.Maximize(sum(xu))
        sv = cp_model.CpSolver()
        sv.parameters.num_search_workers = 10
        sv.parameters.max_time_in_seconds = 5.0
        st = sv.Solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            chosen = [tuple(int(z) for z in u_arr[i]) for i in range(nu) if sv.Value(xu[i]) == 1]
            if len(fixed_arr) + len(chosen) > len(best_pts):
                best_pts = [tuple(int(z) for z in pt) for pt in fixed_arr] + chosen
                print(f"  [{label} rnd={rnd:2d} IMPROVED] |U|={nu} e={ec} {sv.StatusName(st)} -> M={len(best_pts)}")
    return best_pts


def process_cloud(fp, out_dir=None, lns_rounds=15):
    t0 = time.time()
    pts_f = np.loadtxt(fp)
    n, d = pts_f.shape
    md, nlt2, nlt15 = lee_inf_stats(pts_f)
    sc, sh, u_pts, uniq_idxs = optimize_shift_anyd(pts_f, n_rand=40 if d >= 7 else 100, n_sweeps=2)
    print(f"{os.path.basename(fp)}: d={d} N={n} min_d={md:.5f} lt2={nlt2} lt1.5={nlt15} | snap dups={sc[2]} edges={sc[1]} ({time.time()-t0:.2f}s)")
    if sc[0] <= 500:
        core_pts, st = extract_core_anyd(u_pts, uniq_idxs, d, time_limit=12.0)
        print(f"  S_core={len(core_pts)} ({st})")
        pushed = snap_lns_anyd(core_pts, d, n_rounds=lns_rounds, k_unf=220 if d == 6 else 180, label=os.path.basename(fp)[:16])
        _, nv, ev = verify_points(pushed, d=d)
        assert ev == 0
        print(f"  Verified final M={nv}, edges={ev}")
        if out_dir:
            pref = os.path.join(out_dir, f"decoded_snap_d{d}_M{nv}")
            save_witness(pushed, d, pref, {"source": fp, "M": nv})
        return nv
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1:
        for arg in sys.argv[1:]:
            process_cloud(arg, out_dir="/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results")
    else:
        # Quick self-test on jittered d=7 M=3479
        pts = np.loadtxt("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k2_M3479.txt")
        rng = np.random.default_rng(42)
        jit = np.mod(pts + np.array([0.37, 2.81, 5.19, 1.44, 6.02, 0.77, 4.13]) + rng.uniform(-0.18, 0.18, size=pts.shape), 7.0)
        sc, sh, u_pts, uniq_idxs = optimize_shift_anyd(jit, n_rand=30, n_sweeps=2)
        print(f"Self-test d=7 shifted+jittered M=3479 -> dups={sc[2]} edges={sc[1]} uniq={len(uniq_idxs)}")
        core, st = extract_core_anyd(u_pts, uniq_idxs, 7, time_limit=5.0)
        print(f"Self-test d=7 S_core={len(core)} ({st})")
