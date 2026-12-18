#!/usr/bin/env python3
"""
Fast circular-phase MLE + coordinate-descent snapper + CP-SAT S_core + Snap-LNS
for all A1 d=6 clouds in plan_a1_cont_md/runs/.
"""
import glob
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


def fast_snap_score(pts_f, sh):
    u = np.mod(np.round(pts_f + sh).astype(np.int8), 7)
    n, d = u.shape
    # Axis 0 sparse pairs i < j
    u0 = u[:, 0]
    d0 = np.abs(u0[:, None] - u0[None, :])
    ii, jj = np.where(np.triu((d0 <= 1) | (d0 == 6), k=1))
    eq = (u[ii, 0] == u[jj, 0])
    for c in range(1, d):
        dc = np.abs(u[ii, c] - u[jj, c])
        keep = (dc <= 1) | (dc == 6)
        ii, jj, eq = ii[keep], jj[keep], eq[keep] & (dc[keep] == 0)
        if len(ii) == 0:
            return (0, 0, 0), u
    dups_pair = int(eq.sum())
    edges_raw = int(len(ii) - dups_pair)
    # Exact unique vertex count and deduplicated edge count:
    # Usually dups_pair <= 10, so exact score is quick via unique tuples
    pow7 = np.array([7**k for k in range(d)], dtype=np.int32)
    idxs = u.astype(np.int32) @ pow7
    uniq_cnt = len(np.unique(idxs))
    dups = n - uniq_cnt
    if dups == 0:
        edges = edges_raw
    else:
        # Remove duplicate indices from (ii, jj)
        seen_edge = set()
        for a, b, is_eq in zip(idxs[ii], idxs[jj], eq):
            if not is_eq:
                x, y = (int(a), int(b)) if a < b else (int(b), int(a))
                seen_edge.add((x, y))
        edges = len(seen_edge)
    return (edges + dups, edges, dups), u


def optimize_shift(pts_f):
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
    for _ in range(150):
        candidates.append(rng.uniform(0.0, 1.0, size=d))

    best_sc = (10**9, 10**9, 10**9)
    best_sh = np.zeros(d)
    best_u = None
    for sh in candidates:
        sc, u = fast_snap_score(pts_f, sh)
        if sc < best_sc:
            best_sc, best_sh, best_u = sc, sh.copy(), u

    # Coordinate descent on [0, 1) per axis using O(pairs) speedup!
    for sweep in range(3):
        improved = False
        for c in range(d):
            # Pre-filter pairs adjacent or equal on all axes != c
            u = best_u
            axes = [k for k in range(d) if k != c]
            ua = u[:, axes[0]]
            da = np.abs(ua[:, None] - ua[None, :])
            ii, jj = np.where(np.triu((da <= 1) | (da == 6), k=1))
            for k in axes[1:]:
                dk = np.abs(u[ii, k] - u[jj, k])
                keep = (dk <= 1) | (dk == 6)
                ii, jj = ii[keep], jj[keep]
                if len(ii) == 0:
                    break
            if len(ii) == 0:
                continue
            eq_other = np.ones(len(ii), dtype=bool)
            for k in axes:
                eq_other &= (u[ii, k] == u[jj, k])
            fc_i = pts_f[ii, c]
            fc_j = pts_f[jj, c]
            grid = np.linspace(0.0, 1.0, 40, endpoint=False)
            best_c_val = best_sh[c]
            best_c_raw = 10**9
            for val in grid:
                ui = np.mod(np.round(fc_i + val).astype(np.int8), 7)
                uj = np.mod(np.round(fc_j + val).astype(np.int8), 7)
                dc = np.abs(ui - uj)
                hit = (dc <= 1) | (dc == 6)
                raw = int(hit.sum())
                if raw <= best_c_raw:
                    # Exact verify with fast_snap_score on full array
                    sh_try = best_sh.copy()
                    sh_try[c] = val
                    sc, u_try = fast_snap_score(pts_f, sh_try)
                    if sc < best_sc:
                        best_sc, best_sh, best_u = sc, sh_try, u_try
                        best_c_raw = raw
                        improved = True
        if not improved:
            break

    pow7 = np.array([7**k for k in range(d)], dtype=np.int32)
    idxs = best_u.astype(np.int32) @ pow7
    uniq_idxs, first_idx = np.unique(idxs, return_index=True)
    u_pts = best_u[first_idx].astype(np.int32)
    return best_sc, best_sh, u_pts, uniq_idxs


def extract_core_cpsat(u_pts, uniq_idxs, time_limit=10.0):
    d = 6
    N = 7**d
    pow7 = np.array([7**k for k in range(d)], dtype=np.int32)
    deltas = np.array(list(itertools.product((0, 1, 6), repeat=d)), dtype=np.int32)
    nz_deltas = deltas[np.any(deltas != 0, axis=1)]

    nu_s = len(uniq_idxs)
    pos_map = np.full(N, -1, dtype=np.int32)
    pos_map[uniq_idxs] = np.arange(nu_s, dtype=np.int32)
    nbr_pts = (u_pts[:, None, :] + nz_deltas[None, :, :]) % 7
    nbr_idxs = nbr_pts @ pow7

    m_core = cp_model.CpModel()
    xc = [m_core.NewBoolVar(f"c_{i}") for i in range(nu_s)]
    for i in range(nu_s):
        hit = pos_map[nbr_idxs[i]]
        for j in hit[hit > i]:
            m_core.AddBoolOr([xc[i].Not(), xc[int(j)].Not()])
    m_core.Maximize(sum(xc))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 10
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(m_core)
    core_idx = [i for i in range(nu_s) if solver.Value(xc[i]) == 1]
    return u_pts[core_idx], solver.StatusName(st)


def main():
    t0 = time.time()
    files = sorted(glob.glob("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/runs/d6_*_best*.txt"))
    print(f"Found {len(files)} A1 d=6 clouds.")
    best_overall = (0, None, None)
    for fp in files:
        pts_f = np.loadtxt(fp)
        if pts_f.ndim != 2 or pts_f.shape[1] != 6:
            continue
        md, nlt2, nlt15 = lee_inf_stats(pts_f)
        sc, sh, u_pts, uniq_idxs = optimize_shift(pts_f)
        core_sz = "-"
        st_name = "-"
        if sc[0] <= 250:
            core_pts, st_name = extract_core_cpsat(u_pts, uniq_idxs, time_limit=8.0)
            core_sz = len(core_pts)
            _, _, ce = verify_points(core_pts.tolist(), d=6)
            assert ce == 0
            if core_sz > best_overall[0]:
                best_overall = (core_sz, fp, core_pts)
        bn = os.path.basename(fp)
        print(f"  {bn:38s}: N={len(pts_f)} min_d={md:.5f} lt2={nlt2:5d} lt1.5={nlt15:3d} | snap uniq={len(uniq_idxs)} dups={sc[2]:3d} edges={sc[1]:4d} | S_core={core_sz} ({st_name})")

    print(f"Total elapsed: {time.time() - t0:.2f}s")
    if best_overall[0] > 0:
        core_sz, fp, core_pts = best_overall
        out_pref = f"/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2b_batch_core_M{core_sz}"
        save_witness(core_pts.tolist(), 6, out_pref, {"source": fp, "M": core_sz})
        print(f"Best snapped S_core across batch: M={core_sz} from {os.path.basename(fp)} -> {out_pref}.txt")


if __name__ == "__main__":
    main()
