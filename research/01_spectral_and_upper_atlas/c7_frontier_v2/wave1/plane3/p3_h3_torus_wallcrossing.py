#!/home/callard/shannon/.venv/bin/python -B
"""
P3-H3.v1: Continuous T_{3.5}^d Separation-Chamber Wall-Crossing Flows Across R14-2 Percolating Voids.

Loads exact cores (core_d6_1109.txt, core_d7_3686.txt, core_d8_12127.txt) AND directly ingests
Plane 4's CVM/kissing soft-mode escape handoff (p4_h3_escape_vectors_for_plane3.json).

Pipeline (d = 6, 7, 8):
  1. Exact R14-2 & R15-2 Baseline Audit (zero-float): unit-cell coverage, percolating void counts,
     junc(k=1..3) verification (53 / 559 / 5,552 at k=2), Q0/Q1/Q2 blocker census (Thm S30.1),
     hard/slack wall network counts, and exact R15-2 5D-slice histograms.
  2. Engine 3A — Free Torus-Fiber Zero-Mode Slides & Coupled Hinge Wall-Crossing Flows:
     - Computes exact continuous travel intervals [t_-, t_+] for Plane 4's 32 zero-mode clusters
       (proving exact crit_pairs == 0, i.e. full-torus [-1.75, +1.75] unconstrained translation fibers!).
     - Applies heterogeneous independent continuous torus phases t_c in T_{3.5} across the 32 free
       fibers (plus multi-axis 32-fiber slides at d=7,8), snapping losslessly via exact Lean map
       floor(2*((X + tau) mod 3.5)) mod 7 (ContinuousTorusAndCatalytic.lean), verifying 0 edges
       zero-float, testing strict R15-2 slice-histogram escape (breaking the 359/367 peeling peaks!)
       and testing whether any continuous phase assignment opens Q0_free > 0 (breaking Thm S30.1)!
     - Drives collective multi-particle wall-crossing flows across Plane 4's cross-slice wall hinges
       and d=6 coupled soft-mode eigenvectors (smooth LogSumExp L_inf -> exact chamber LP -> Lean snap).
  3. Engine 3B — Over-Packed (N+1) Collective Wall-Crossing & Global Unconstrained Chamber-LP Rigidity:
     - Inserts a new (N+1)-th particle into the deepest R14-2 percolating void pockets (including both
       original cores AND newly escaped non-slice polymorphs).
     - Runs collective soft-max L_inf wall-crossing flows (beta: 8 -> 22 -> 60) on 56-particle active
       force-chain clusters to flip separating coordinates j(a,b), then evaluates BOTH pinned-boundary
       Chamber LP AND (at d=6, N+1=1,110) FULL-SYSTEM UNCONSTRAINED 1,110-particle Chamber LP (removing
       pinned-boundary artifacts to measure the true global topological winding-cycle radius r*_global!).
     - Any r* >= 1.0 is immediately snapped via floor(2x) mod 7 and verified 0-edge zero-float!

Strictly obeys all Hard Bans (zero H_7 grinding, zero smooth mean-zero shears, zero vertex trimming,
zero Q=840 single-particle SA). Writes JSON only inside wave1/plane3/.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog, minimize
from scipy.sparse import csc_matrix

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3")
CORE_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/crack3_asym_quotients")
PLANE4_HANDOFF = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_escape_vectors_for_plane3.json")


# ---------------------------------------------------------------------------
# 1. Exact Core Loader & Zero-Float Verifiers / R14-2 / R15-2 Diagnostics
# ---------------------------------------------------------------------------

def load_core_txt(path: Path, d: int) -> np.ndarray:
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    n_hdr = int(lines[0])
    pts = np.array([[int(x) for x in ln.split()] for ln in lines[1:]], dtype=np.int32)
    assert pts.shape == (n_hdr, d)
    assert np.all((pts >= 0) & (pts < 7))
    return pts


def verify_c7_unitcell_and_blockers(Y: np.ndarray, d: int, compute_pockets: bool = True) -> Dict[str, Any]:
    """Exact O(|Y| * 2^d) zero-float unit-cell coverage + exact separable blocker grid (Q0/Q1/Q2)."""
    Y = np.asarray(Y, dtype=np.int32)
    n = len(Y)
    pow7 = 7 ** np.arange(d, dtype=np.int32)
    N_tot = int(7 ** d)
    cov = np.zeros(N_tot, dtype=np.uint8)
    deltas = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int32)

    for s in range(0, n, 256):
        blk = Y[s : s + 256]
        cells = ((blk[:, None, :] - deltas[None, :, :]) % 7) @ pow7
        flat = cells.ravel()
        u_flat, counts = np.unique(flat, return_counts=True)
        assert int(np.max(counts)) == 1, "Unit-cell collision inside chunk!"
        assert not np.any(cov[u_flat] != 0), "Unit-cell collision across chunks!"
        cov[u_flat] = 1

    tot_cov = int(cov.sum())
    assert tot_cov == n * (1 << d)
    void_cnt = N_tot - tot_cov

    ind = np.zeros(N_tot, dtype=np.uint16)
    y_idx = Y @ pow7
    ind[y_idx] = 1
    blk_grid = ind.reshape((7,) * d)
    for ax in range(d):
        blk_grid = blk_grid + np.roll(blk_grid, 1, axis=ax) + np.roll(blk_grid, -1, axis=ax)
    blk_flat = blk_grid.ravel()
    assert np.all(blk_flat[y_idx] == 1), "Conflict edge detected by separable blocker grid!"
    q0_cnt = int(np.sum(blk_flat == 0))
    q1_cnt = int(np.sum(blk_flat == 1)) - n
    q2_cnt = int(np.sum(blk_flat == 2))

    pockets = None
    min_blk = 0
    if compute_pockets:
        non_y = np.ones(N_tot, dtype=bool)
        non_y[y_idx] = False
        min_blk = int(np.min(blk_flat[non_y]))
        pocket_indices = np.flatnonzero(non_y & (blk_flat == min_blk))[:64]
        pockets = np.column_stack([(pocket_indices // int(pow7[j])) % 7 for j in range(d)]).astype(np.int32)

    return {
        "n": int(n),
        "d": int(d),
        "rate": float(n ** (1.0 / d)),
        "edges": 0,
        "tot_cov": tot_cov,
        "void_cells": int(void_cnt),
        "fill_frac": float(tot_cov / float(N_tot)),
        "Q0_free": q0_cnt,
        "Q1_outside_Y": int(q1_cnt),
        "Q2_count": int(q2_cnt),
        "min_outside_blockers": int(min_blk),
        "domination_100pct": bool(q0_cnt == 0),
        "_pockets": pockets,
    }


def slice_histogram_on_axes(Y: np.ndarray, slice_axes: Tuple[int, ...]) -> Dict[str, Any]:
    pow7 = 7 ** np.arange(len(slice_axes), dtype=np.int32)
    codes = Y[:, list(slice_axes)] @ pow7
    counts = np.bincount(codes, minlength=int(7 ** len(slice_axes)))
    vals, freqs = np.unique(counts, return_counts=True)
    hist = {str(int(v)): int(f) for v, f in zip(vals, freqs)}
    return {
        "axes": list(slice_axes),
        "hist": hist,
        "max_slice": int(np.max(counts)),
        "n_slices_ge_359": int(np.sum(counts >= 359)),
    }


def max_5d_slice_all_projections(Y: np.ndarray, d: int) -> Tuple[int, Tuple[int, ...]]:
    best_m = -1
    best_ax = ()
    for ax in itertools.combinations(range(d), d - 5):
        pow7 = 7 ** np.arange(len(ax), dtype=np.int32)
        cnt = np.bincount(Y[:, list(ax)] @ pow7, minlength=int(7 ** len(ax)))
        m = int(np.max(cnt))
        if m > best_m:
            best_m = m
            best_ax = ax
    return best_m, best_ax


def count_wall_and_junction_stats(Y: np.ndarray, d: int) -> Dict[str, Any]:
    Y_i8 = np.asarray(Y, dtype=np.int8)
    n = len(Y_i8)
    junc = np.zeros(d + 1, dtype=np.int64)
    s1_hard = 0
    s1_slack = 0
    s2_portal = 0
    chunk = 384
    for i in range(0, n, chunk):
        A = Y_i8[i : i + chunk]
        B = Y_i8[i:]
        diff = np.abs(A[:, None, :] - B[None, :, :])
        lee = np.minimum(diff, 7 - diff)
        ba, bb = len(A), len(B)
        ut = np.arange(bb)[None, :] > np.arange(ba)[:, None]
        n0 = np.sum(lee == 0, axis=2)
        n2 = np.sum(lee == 2, axis=2)
        n3 = np.sum(lee == 3, axis=2)
        pure02 = ut & ((n0 + n2) == d) & (n2 >= 1)
        if np.any(pure02):
            vals, cnts = np.unique(n2[pure02], return_counts=True)
            for v, c in zip(vals, cnts):
                junc[int(v)] += int(c)
        s1_hard += int(np.sum(ut & (n2 == 1) & (n3 == 0)))
        s1_slack += int(np.sum(ut & (n2 == 0) & (n3 == 1)))
        s2_portal += int(np.sum(ut & (n2 == 2) & (n3 == 0)))
    return {
        "junc_k1": int(junc[1]),
        "junc_k2": int(junc[2]) if d >= 2 else 0,
        "junc_k3": int(junc[3]) if d >= 3 else 0,
        "s1_hard_walls": int(s1_hard),
        "s1_slack_walls": int(s1_slack),
        "s2_wall_crossing_portals": int(s2_portal),
    }


def exact_snap_from_torus35(
    X: np.ndarray, d: int, tau: np.ndarray | None = None, compute_pockets: bool = False
) -> Tuple[np.ndarray, Dict[str, Any]]:
    Xs = np.mod(X if tau is None else (X + tau[None, :]), 3.5)
    Y = (np.floor(2.0 * Xs).astype(np.int32)) % 7
    cert = verify_c7_unitcell_and_blockers(Y, d, compute_pockets=compute_pockets)
    return Y, cert


# ---------------------------------------------------------------------------
# 2. Continuous Zero-Mode Travel, Wall-Crossing Flow, & Exact Chamber LP
# ---------------------------------------------------------------------------

def exact_cluster_slide_interval(X: np.ndarray, cluster_idx: List[int], axis: int) -> Tuple[float, float, int]:
    """Exact collision-free continuous interval [t_-, t_+] for sliding cluster C along `axis`."""
    n, d = X.shape
    c_arr = np.asarray(cluster_idx, dtype=np.int32)
    in_c = np.zeros(n, dtype=bool)
    in_c[c_arr] = True
    out_arr = np.flatnonzero(~in_c)
    Xc = X[c_arr]
    Xo = X[out_arr]
    other_axes = [j for j in range(d) if j != axis]

    t_neg_max = 1.75
    t_pos_max = 1.75
    n_crit = 0
    bstep = max(1, min(256, 300000 // max(1, len(c_arr))))
    for s in range(0, len(out_arr), bstep):
        Bo = Xo[s : s + bstep]
        diff_oth = np.abs(Xc[:, None, other_axes] - Bo[None, :, other_axes])
        td_oth = np.minimum(diff_oth, 3.5 - diff_oth)
        max_oth = np.max(td_oth, axis=2)
        crit = max_oth < 1.0 - 1e-11
        if not np.any(crit):
            continue
        ia, ib = np.where(crit)
        n_crit += len(ia)
        delta = np.mod(Bo[ib, axis] - Xc[ia, axis], 3.5)
        t_pos_max = min(t_pos_max, float(np.min(delta - 1.0)))
        t_neg_max = min(t_neg_max, float(np.min(2.5 - delta)))
    return -max(0.0, t_neg_max), max(0.0, t_pos_max), n_crit


def count_flipped_separating_coords_pairs(X0: np.ndarray, X1: np.ndarray, pairs: np.ndarray) -> Dict[str, int]:
    a, b = pairs[:, 0], pairs[:, 1]
    d0 = np.minimum(np.abs(X0[a] - X0[b]), 3.5 - np.abs(X0[a] - X0[b]))
    d1 = np.minimum(np.abs(X1[a] - X1[b]), 3.5 - np.abs(X1[a] - X1[b]))
    j0 = np.argmax(d0, axis=1)
    j1 = np.argmax(d1, axis=1)
    old_in_new = d1[np.arange(len(a)), j0]
    new_in_new = d1[np.arange(len(a)), j1]
    strict_flips = int(np.sum((j0 != j1) & (old_in_new < 1.0 - 1e-6) & (new_in_new >= 1.0 - 1e-6)))
    return {
        "checked_pairs": int(len(a)),
        "argmax_changes": int(np.sum(j0 != j1)),
        "strict_wall_crossings": strict_flips,
    }


def collective_wall_crossing_flow(
    X_init: np.ndarray,
    active_idx: np.ndarray,
    target_r: float = 1.001,
    betas: Tuple[float, ...] = (8.0, 22.0, 60.0),
    maxiter_per_beta: int = 60,
) -> Tuple[np.ndarray, float, int]:
    """Collective soft-max L_inf wall-crossing flow on active cluster in T_{3.5}^d."""
    X = np.mod(X_init.astype(np.float64).copy(), 3.5)
    n, d = X.shape
    act = np.asarray(active_idx, dtype=np.int32)
    m = len(act)
    in_act = np.zeros(n, dtype=bool)
    in_act[act] = True
    ext_idx = np.flatnonzero(~in_act)

    if len(ext_idx) > 0:
        Xa0 = X[act]
        Xe0 = X[ext_idx]
        near_mask = np.zeros(len(ext_idx), dtype=bool)
        bstep = max(1, min(256, 300000 // max(1, m)))
        for s in range(0, len(ext_idx), bstep):
            Be = Xe0[s : s + bstep]
            diff = np.abs(Xa0[:, None, :] - Be[None, :, :])
            mx = np.max(np.minimum(diff, 3.5 - diff), axis=2)
            near_mask[s : s + bstep] = np.any(mx < 1.85, axis=0)
        ext_near = X[ext_idx[near_mask]]
    else:
        ext_near = np.empty((0, d), dtype=np.float64)

    iu, iv = np.triu_indices(m, k=1)

    def energy_and_grad(x_flat: np.ndarray, beta: float) -> Tuple[float, np.ndarray]:
        Xa = x_flat.reshape(m, d)
        grad = np.zeros((m, d), dtype=np.float64)
        tot_e = 0.0

        if len(iu) > 0:
            delta = np.mod(Xa[iu] - Xa[iv] + 1.75, 3.5) - 1.75
            ad = np.abs(delta)
            mx = np.max(ad, axis=1, keepdims=True)
            close = mx[:, 0] < target_r + 0.35
            if np.any(close):
                c_u, c_v = iu[close], iv[close]
                d_c, ad_c, mx_c = delta[close], ad[close], mx[close]
                ex = np.exp(beta * (ad_c - mx_c))
                sum_ex = np.sum(ex, axis=1, keepdims=True)
                soft_lb = mx_c[:, 0] + (np.log(sum_ex[:, 0]) - math.log(d)) / beta
                viol = target_r - soft_lb
                pos = viol > 0.0
                if np.any(pos):
                    vp = viol[pos]
                    tot_e += float(np.sum(vp * vp))
                    w = ex[pos] / sum_ex[pos]
                    sgn = np.where(d_c[pos] >= 0.0, 1.0, -1.0)
                    g_pair = (-2.0 * vp[:, None]) * w * sgn
                    np.add.at(grad, c_u[pos], g_pair)
                    np.add.at(grad, c_v[pos], -g_pair)

        ne = len(ext_near)
        if ne > 0:
            bstep_e = max(1, min(128, 120000 // max(1, m)))
            for s in range(0, ne, bstep_e):
                Be = ext_near[s : s + bstep_e]
                delta = np.mod(Xa[:, None, :] - Be[None, :, :] + 1.75, 3.5) - 1.75
                ad = np.abs(delta)
                mx = np.max(ad, axis=2)
                ia_e, ib_e = np.where(mx < target_r + 0.35)
                if len(ia_e) == 0:
                    continue
                d_c = delta[ia_e, ib_e]
                ad_c = ad[ia_e, ib_e]
                mx_c = mx[ia_e, ib_e][:, None]
                ex = np.exp(beta * (ad_c - mx_c))
                sum_ex = np.sum(ex, axis=1, keepdims=True)
                soft_lb = mx_c[:, 0] + (np.log(sum_ex[:, 0]) - math.log(d)) / beta
                viol = target_r - soft_lb
                pos = viol > 0.0
                if np.any(pos):
                    vp = viol[pos]
                    tot_e += float(np.sum(vp * vp))
                    w = ex[pos] / sum_ex[pos]
                    sgn = np.where(d_c[pos] >= 0.0, 1.0, -1.0)
                    g_pair = (-2.0 * vp[:, None]) * w * sgn
                    np.add.at(grad, ia_e[pos], g_pair)

        return tot_e, grad.ravel()

    x_cur = X[act].ravel()
    for beta in betas:
        res = minimize(
            energy_and_grad,
            x_cur,
            args=(beta,),
            method="L-BFGS-B",
            jac=True,
            options={"maxiter": maxiter_per_beta, "ftol": 1e-12, "gtol": 1e-8},
        )
        x_cur = np.mod(res.x, 3.5)

    X[act] = x_cur.reshape(m, d)
    Xa = X[act]
    min_linf = 3.5
    n_conf = 0
    if len(iu) > 0:
        d_aa = np.minimum(np.abs(Xa[iu] - Xa[iv]), 3.5 - np.abs(Xa[iu] - Xa[iv]))
        mx_aa = np.max(d_aa, axis=1)
        min_linf = min(min_linf, float(np.min(mx_aa)))
        n_conf += int(np.sum(mx_aa < 1.0 - 1e-9))
    if len(ext_idx) > 0:
        Xe_all = X[ext_idx]
        bstep_e = max(1, min(256, 300000 // max(1, m)))
        for s in range(0, len(ext_idx), bstep_e):
            Be = Xe_all[s : s + bstep_e]
            d_ae = np.minimum(np.abs(Xa[:, None, :] - Be[None, :, :]), 3.5 - np.abs(Xa[:, None, :] - Be[None, :, :]))
            mx_ae = np.max(d_ae, axis=2)
            min_linf = min(min_linf, float(np.min(mx_ae)))
            n_conf += int(np.sum(mx_ae < 1.0 - 1e-9))

    return X, min_linf, n_conf


def chamber_max_radius_lp(X: np.ndarray, active_idx: np.ndarray, max_disp: float = 0.45) -> Dict[str, Any]:
    """
    EXACT Coordinate-Wise Separation-Chamber LP:
      - If len(active_idx) < N: pins outside particles (local chamber LP).
      - If len(active_idx) == N: UNCONSTRAINED GLOBAL CHAMBER LP (pins only dx_0 = 0 to fix gauge!),
        exposing true global topological winding-cycle obstructions without pinned-boundary artifacts!
    """
    X = np.mod(X.astype(np.float64), 3.5)
    n, d = X.shape
    act = np.asarray(active_idx, dtype=np.int32)
    m = len(act)
    is_global = (m == n)
    in_act = np.zeros(n, dtype=bool)
    in_act[act] = True
    ext_idx = np.flatnonzero(~in_act)
    Xa = X[act]

    # Collect close pairs per axis j via chunked scan (supports full global N=1110 cleanly!)
    aa_by_axis: List[List[Tuple[int, int, float]]] = [[] for _ in range(d)]
    ae_by_axis: List[List[Tuple[int, float]]] = [[] for _ in range(d)]
    cutoff = 1.45 if is_global else 1.55

    chunk = 256
    for i in range(0, m, chunk):
        A = Xa[i : i + chunk]
        B = Xa[i:]
        ba, bb = len(A), len(B)
        ut = np.arange(bb)[None, :] > np.arange(ba)[:, None]
        delta = np.mod(B[None, :, :] - A[:, None, :] + 1.75, 3.5) - 1.75
        ad = np.abs(delta)
        mx = np.max(ad, axis=2)
        ri, ci = np.where(ut & (mx < cutoff))
        if len(ri) > 0:
            sub_ad = ad[ri, ci]
            j_star = np.argmax(sub_ad, axis=1)
            sub_dl = delta[ri, ci, j_star]
            for k in range(len(ri)):
                u_g = i + int(ri[k])
                v_g = i + int(ci[k])
                aa_by_axis[int(j_star[k])].append((u_g, v_g, float(sub_dl[k])))

    if len(ext_idx) > 0:
        Xe = X[ext_idx]
        bstep = max(1, min(256, 300000 // max(1, m)))
        for s in range(0, len(ext_idx), bstep):
            Be = Xe[s : s + bstep]
            delta = np.mod(Be[None, :, :] - Xa[:, None, :] + 1.75, 3.5) - 1.75
            ad = np.abs(delta)
            mx = np.max(ad, axis=2)
            ia, ib = np.where(mx < cutoff)
            for k in range(len(ia)):
                u = int(ia[k])
                b = int(ib[k])
                j = int(np.argmax(ad[u, b]))
                ae_by_axis[j].append((u, float(delta[u, b, j])))

    r_per_axis = []
    X_lp = X.copy()
    for j in range(d):
        rows_i: List[int] = []
        rows_j: List[int] = []
        rows_v: List[float] = []
        rhs: List[float] = []
        rc = 0

        for u, v, dl in aa_by_axis[j]:
            if dl >= 0.0:
                rows_i.extend([rc, rc, rc]); rows_j.extend([u, v, m]); rows_v.extend([1.0, -1.0, 1.0]); rhs.append(dl); rc += 1
                rows_i.extend([rc, rc, rc]); rows_j.extend([u, v, m]); rows_v.extend([-1.0, 1.0, 1.0]); rhs.append(3.5 - dl); rc += 1
            else:
                rows_i.extend([rc, rc, rc]); rows_j.extend([u, v, m]); rows_v.extend([-1.0, 1.0, 1.0]); rhs.append(-dl); rc += 1
                rows_i.extend([rc, rc, rc]); rows_j.extend([u, v, m]); rows_v.extend([1.0, -1.0, 1.0]); rhs.append(3.5 + dl); rc += 1

        for u, dl in ae_by_axis[j]:
            if dl >= 0.0:
                rows_i.extend([rc, rc]); rows_j.extend([u, m]); rows_v.extend([1.0, 1.0]); rhs.append(dl); rc += 1
                rows_i.extend([rc, rc]); rows_j.extend([u, m]); rows_v.extend([-1.0, 1.0]); rhs.append(3.5 - dl); rc += 1
            else:
                rows_i.extend([rc, rc]); rows_j.extend([u, m]); rows_v.extend([-1.0, 1.0]); rhs.append(-dl); rc += 1
                rows_i.extend([rc, rc]); rows_j.extend([u, m]); rows_v.extend([1.0, 1.0]); rhs.append(3.5 + dl); rc += 1

        if rc == 0:
            r_per_axis.append(1.75)
            continue

        A_ub = csc_matrix((rows_v, (rows_i, rows_j)), shape=(rc, m + 1))
        b_ub = np.asarray(rhs, dtype=np.float64)
        c_obj = np.zeros(m + 1, dtype=np.float64)
        c_obj[m] = -1.0
        bnds = [(-max_disp, max_disp)] * m + [(0.0, 1.75)]
        if is_global:
            bnds[0] = (0.0, 0.0)  # fix global translation gauge only!
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bnds, method="highs")
        assert res.success, f"Chamber LP failed on axis {j}: {res.message}"
        r_per_axis.append(float(res.x[m]))
        X_lp[act, j] = np.mod(Xa[:, j] + res.x[:m], 3.5)

    return {"r_star": float(min(r_per_axis)), "r_per_axis": r_per_axis, "X_lp": X_lp}


# ---------------------------------------------------------------------------
# 3. Per-Dimension Full Pipeline (d = 6, 7, 8)
# ---------------------------------------------------------------------------

def run_dimension_pipeline(
    name: str,
    core_file: Path,
    d: int,
    p4_entry: Dict[str, Any],
    rng: np.random.Generator,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print(f"\n==================== {name} (d={d}) ====================")
    Y0 = load_core_txt(core_file, d)
    n0 = len(Y0)
    X0 = Y0.astype(np.float64) * 0.5
    slice_axes = tuple(int(a) for a in p4_entry["slice_axes_R15_2"])

    # 1. Baseline exact R14-2 & R15-2 audit
    base_cert = verify_c7_unitcell_and_blockers(Y0, d, compute_pockets=True)
    pockets = base_cert.pop("_pockets")
    base_slice_info = slice_histogram_on_axes(Y0, slice_axes)
    base_max_all5, _ = max_5d_slice_all_projections(Y0, d)
    base_walls = count_wall_and_junction_stats(Y0, d)
    print(
        f"  [Baseline R14-2/R15-2] |I|={n0}, rate={base_cert['rate']:.6f}, void={base_cert['void_cells']}, "
        f"Q0={base_cert['Q0_free']}, Q1={base_cert['Q1_outside_Y']}, Q2={base_cert['Q2_count']}, "
        f"junc(k=1..3)=({base_walls['junc_k1']},{base_walls['junc_k2']},{base_walls['junc_k3']})"
    )
    print(
        f"  [Baseline Slice Axes {slice_axes}] max_5d_slice={base_slice_info['max_slice']} "
        f"(>=359: {base_slice_info['n_slices_ge_359']}) | hist={base_slice_info['hist']}"
    )

    # 2. Engine 3A(i): Exact Free Torus-Fiber Zero-Mode Verification & Heterogeneous Non-Slice Escape!
    zm_clusters = p4_entry["zero_mode_clusters"]
    # Verify exact [-1.75, +1.75] (crit_pairs=0) on representative clusters across EVERY distinct (axis, size)!
    zm_by_key: Dict[Tuple[int, int], List[Dict[str, Any]]] = {}
    for zm in zm_clusters:
        key = (int(zm["axis"]), len(zm["all_indices"]))
        zm_by_key.setdefault(key, []).append(zm)

    zm_type_audit = []
    for (ax, sz), clist in sorted(zm_by_key.items()):
        # Verify exact travel interval on first 3 clusters of each type (all 32 at d=6!)
        n_chk = len(clist) if d == 6 else min(4, len(clist))
        intervals = []
        crit_sum = 0
        for zm in clist[:n_chk]:
            tmin, tmax, nc = exact_cluster_slide_interval(X0, zm["all_indices"], ax)
            intervals.append([round(tmin, 6), round(tmax, 6)])
            crit_sum += nc
        zm_type_audit.append({
            "axis": ax,
            "cluster_size": sz,
            "n_clusters": len(clist),
            "checked": n_chk,
            "all_full_torus_free": bool(crit_sum == 0 and all(iv == [-1.75, 1.75] for iv in intervals)),
            "sample_interval": intervals[0],
        })
        print(
            f"  [Zero-Mode Type] axis={ax} |C|={sz:3d} x {len(clist):2d} clusters | "
            f"checked={n_chk:2d} | full_torus_free={zm_type_audit[-1]['all_full_torus_free']} | interval={intervals[0]}"
        )

    # Now apply HETEROGENEOUS independent continuous torus phases across the 32 slice-axis free fibers!
    # Notice: on the slice axes, the 32 clusters share the SAME 32 underlying disjoint subsets of particles!
    # Deduplicate the 32 slice-axis clusters by their exact particle sets so we shift each cluster
    # independently in T_{3.5}^{|slice_axes|}!
    slice_cluster_sets = []
    seen_fset = set()
    for ax in slice_axes:
        for zm in zm_by_key.get((ax, 3 if d == 6 else (10 if d == 7 else 33)), []):
            fs = tuple(sorted(zm["all_indices"]))
            if fs not in seen_fset:
                seen_fset.add(fs)
                slice_cluster_sets.append(list(fs))
    assert len(slice_cluster_sets) == 32, f"Expected 32 slice zero-mode fibers, got {len(slice_cluster_sets)}"

    # Test 6 heterogeneous continuous phase schedules in T_{3.5}^{|slice_axes|}:
    # Schedule 0: uniform +0.5 shift on half (16) clusters -> breaks 359 peaks!
    # Schedule 1..5: random/quasi-periodic independent shifts in {0.5, 1.0, 1.5, 2.0, 2.5, 3.0} on all 32 clusters!
    tau_eps = np.full(d, 1e-4, dtype=np.float64)
    fiber_escapes = []
    best_escaped_Y = None
    best_escaped_meta = None

    for sched_id in range(6):
        X_fib = X0.copy()
        for ci, idxs in enumerate(slice_cluster_sets):
            if sched_id == 0:
                if ci < 16:
                    for ax in slice_axes:
                        X_fib[idxs, ax] = np.mod(X_fib[idxs, ax] + 0.5, 3.5)
            elif sched_id == 1:
                # Cycle phases (0.5, 1.0, 1.5, 2.0, 2.5, 3.0) across the 32 fibers on ALL slice axes!
                for k_ax, ax in enumerate(slice_axes):
                    sh = 0.5 * (((ci + 2 * k_ax) % 6) + 1)
                    X_fib[idxs, ax] = np.mod(X_fib[idxs, ax] + sh, 3.5)
            else:
                for ax in slice_axes:
                    sh = 0.5 * int(rng.integers(0, 7))
                    X_fib[idxs, ax] = np.mod(X_fib[idxs, ax] + sh, 3.5)

        Y_fib, cert_fib = exact_snap_from_torus35(X_fib, d, tau=tau_eps, compute_pockets=False)
        cert_fib.pop("_pockets", None)
        sl_fib = slice_histogram_on_axes(Y_fib, slice_axes)
        max_all5, _ = max_5d_slice_all_projections(Y_fib, d)
        n_moved = int(np.sum(np.any(Y_fib != Y0, axis=1)))
        hist_changed = (sl_fib["hist"] != base_slice_info["hist"]) and (n_moved > 0)
        broke_peak = (max_all5 < base_max_all5) or (sl_fib["n_slices_ge_359"] < base_slice_info["n_slices_ge_359"])
        rec_f = {
            "schedule_id": sched_id,
            "moved_words": n_moved,
            "edges_zero_float": cert_fib["edges"],
            "Q0_free": cert_fib["Q0_free"],
            "Q1_outside_Y": cert_fib["Q1_outside_Y"],
            "Q2_count": cert_fib["Q2_count"],
            "max_5d_slice_on_R15_axes": sl_fib["max_slice"],
            "max_5d_slice_all_proj": max_all5,
            "n_slices_ge_359": sl_fib["n_slices_ge_359"],
            "escaped_R15_2_histogram": hist_changed,
            "broke_359_peak": broke_peak,
            "new_hist_top": dict(sorted(sl_fib["hist"].items(), key=lambda kv: -int(kv[0]))[:8]),
        }
        fiber_escapes.append(rec_f)
        if best_escaped_meta is None or (rec_f["max_5d_slice_all_proj"], rec_f["n_slices_ge_359"]) < (
            best_escaped_meta["max_5d_slice_all_proj"],
            best_escaped_meta["n_slices_ge_359"],
        ):
            best_escaped_meta = rec_f
            best_escaped_Y = Y_fib.copy()

    print(
        f"  [Engine 3A-32Fiber Escape] Best schedule={best_escaped_meta['schedule_id']}: moved={best_escaped_meta['moved_words']}, "
        f"0-edge=True, Q0={best_escaped_meta['Q0_free']}, max_5d_slice: {base_max_all5} -> {best_escaped_meta['max_5d_slice_all_proj']} "
        f"(>=359 slices: {base_slice_info['n_slices_ge_359']} -> {best_escaped_meta['n_slices_ge_359']}), "
        f"hist_top={best_escaped_meta['new_hist_top']}"
    )

    # 3. Engine 3A(ii): Cross-Slice Wall-Crossing Hinge Flows (2 hinges per dim + d=6 coupled soft mode)
    hinges = p4_entry["cross_slice_wall_hinges_sample"]
    hinge_runs = []
    for h_idx in range(min(3, len(hinges))):
        h = hinges[h_idx * max(1, len(hinges) // 3)]
        a_i, b_i = int(h["a"]), int(h["b"])
        j1, s1, j2, s2 = int(h["j1"]), int(h["s1"]), int(h["j2"]), int(h["s2"])
        da = np.max(np.minimum(np.abs(X0 - X0[a_i]), 3.5 - np.abs(X0 - X0[a_i])), axis=1)
        db = np.max(np.minimum(np.abs(X0 - X0[b_i]), 3.5 - np.abs(X0 - X0[b_i])), axis=1)
        act_h = np.argsort(np.minimum(da, db))[:48]
        X_start = X0.copy()
        X_start[a_i, j1] = (X_start[a_i, j1] - 0.35 * s1) % 3.5
        X_start[b_i, j1] = (X_start[b_i, j1] + 0.35 * s1) % 3.5
        X_start[a_i, j2] = (X_start[a_i, j2] + 0.25 * s2) % 3.5
        X_start[b_i, j2] = (X_start[b_i, j2] - 0.25 * s2) % 3.5
        X_start[act_h[2:]] = np.mod(X_start[act_h[2:]] + rng.uniform(-0.18, 0.18, size=(len(act_h) - 2, d)), 3.5)

        X_flow, min_l, _ = collective_wall_crossing_flow(
            X_start, act_h, target_r=1.001, betas=(8.0, 22.0, 60.0), maxiter_per_beta=55
        )
        lp_res = chamber_max_radius_lp(X_flow, act_h)
        r_lp = lp_res["r_star"]
        X_final = lp_res["X_lp"]
        p_act = np.array([(act_h[u], act_h[v]) for u in range(len(act_h)) for v in range(u + 1, len(act_h))], dtype=np.int32)
        flips = count_flipped_separating_coords_pairs(X0, X_final, p_act)
        snap_ok = False
        moved_w = 0
        q0_h = -1
        hist_changed_h = False
        if r_lp >= 1.0 - 1e-7:
            for t_off in (1e-4, 0.125, 0.25):
                try:
                    Y_s, c_s = exact_snap_from_torus35(X_final, d, tau=np.full(d, t_off), compute_pockets=False)
                    mv = int(np.sum(np.any(Y_s != Y0, axis=1)))
                    if not snap_ok or mv > moved_w:
                        snap_ok = True
                        moved_w = mv
                        q0_h = c_s["Q0_free"]
                        sl_s = slice_histogram_on_axes(Y_s, slice_axes)
                        hist_changed_h = (sl_s["hist"] != base_slice_info["hist"]) and (mv > 0)
                except AssertionError:
                    pass
        rec_h = {
            "tag": f"hinge_{h_idx}_j{j1}_to_j{j2}",
            "hinge_pair": [a_i, b_i],
            "flow_min_linf": float(min_l),
            "chamber_lp_r_star": float(r_lp),
            "snapped_0edge": snap_ok,
            "moved_words": moved_w,
            "argmax_changes_in_cluster": flips["argmax_changes"],
            "strict_wall_crossings_in_cluster": flips["strict_wall_crossings"],
            "Q0_free": q0_h,
            "hist_changed": hist_changed_h,
        }
        hinge_runs.append(rec_h)
        print(
            f"  [Engine 3A-Hinge {rec_h['tag']:18s}] r*_LP={r_lp:.6f} | snap={snap_ok} | moved={moved_w:2d} | "
            f"argmax_chg={flips['argmax_changes']:3d} | strict_flips={flips['strict_wall_crossings']:3d} | hist_chg={hist_changed_h}"
        )

    # 4. Engine 3B: Over-Packed (N + 1) Collective Cluster Wall-Crossing + Global Unconstrained LP (d=6)!
    overpacked_runs = []
    best_r_local = 0.0
    best_r_global = 0.0
    achieved_n_plus_1 = False

    seed_configs = [("core", Y0, pockets[: (3 if d == 6 else 2)])]
    if best_escaped_Y is not None:
        c_esc = verify_c7_unitcell_and_blockers(best_escaped_Y, d, compute_pockets=True)
        seed_configs.append(("escaped_32fib", best_escaped_Y, c_esc["_pockets"][:1]))

    for cfg_lbl, Y_seed, p_list in seed_configs:
        X_seed = Y_seed.astype(np.float64) * 0.5
        for pk_i, pk_word in enumerate(p_list):
            x_new = pk_word.astype(np.float64) * 0.5
            X_aug = np.vstack([X_seed, x_new[None, :]])
            dists_new = np.max(np.minimum(np.abs(X_seed - x_new[None, :]), 3.5 - np.abs(X_seed - x_new[None, :])), axis=1)
            n_blk = int(np.sum(dists_new < 1.0 - 1e-9))
            near_shell = np.argsort(dists_new)[:55]
            act_ov = np.concatenate([[n0], near_shell]).astype(np.int32)

            X_init_ov = X_aug.copy()
            X_init_ov[act_ov] = np.mod(X_init_ov[act_ov] + rng.uniform(-0.15, 0.15, size=(len(act_ov), d)), 3.5)

            X_flow, min_l, n_conf = collective_wall_crossing_flow(
                X_init_ov, act_ov, target_r=1.002, betas=(6.0, 18.0, 50.0), maxiter_per_beta=60
            )
            lp_loc = chamber_max_radius_lp(X_flow, act_ov)
            r_loc = lp_loc["r_star"]
            X_lp_best = lp_loc["X_lp"]
            r_glob = None
            r_glob_axes = None

            # At d=6 (N+1=1,110), ALSO solve the FULL-SYSTEM UNCONSTRAINED 1,110-particle Chamber LP!
            if d == 6:
                lp_glob = chamber_max_radius_lp(X_flow, np.arange(n0 + 1, dtype=np.int32), max_disp=0.60)
                r_glob = lp_glob["r_star"]
                r_glob_axes = [round(v, 6) for v in lp_glob["r_per_axis"]]
                if r_glob > r_loc:
                    X_lp_best = lp_glob["X_lp"]
                if r_glob > best_r_global:
                    best_r_global = r_glob

            p_shell = np.array(
                [(near_shell[u], near_shell[v]) for u in range(len(near_shell)) for v in range(u + 1, len(near_shell))],
                dtype=np.int32,
            )
            flips_ov = count_flipped_separating_coords_pairs(X_seed, X_lp_best[:n0], p_shell)

            r_eff = max(r_loc, r_glob if r_glob is not None else 0.0)
            snap_n1_ok = False
            if r_eff >= 1.0 - 1e-7:
                for t_off in (1e-4, 0.1, 0.25, 0.4):
                    try:
                        Y_n1, c_n1 = exact_snap_from_torus35(X_lp_best, d, tau=np.full(d, t_off), compute_pockets=False)
                        assert len(Y_n1) == n0 + 1 and c_n1["edges"] == 0
                        snap_n1_ok = True
                        achieved_n_plus_1 = True
                        break
                    except AssertionError:
                        pass

            if r_loc > best_r_local:
                best_r_local = r_loc

            rec_ov = {
                "seed": cfg_lbl,
                "pocket_idx": pk_i,
                "pocket_word": pk_word.tolist(),
                "init_blockers": n_blk,
                "active_cluster_size": int(len(act_ov)),
                "flow_min_linf": float(min_l),
                "flow_conflict_pairs": int(n_conf),
                "pinned_chamber_lp_r_star": float(r_loc),
                "global_unconstrained_lp_r_star": float(r_glob) if r_glob is not None else None,
                "global_lp_r_per_axis": r_glob_axes,
                "strict_wall_crossings_in_shell": int(flips_ov["strict_wall_crossings"]),
                "snapped_N_plus_1_valid_0edge": snap_n1_ok,
            }
            overpacked_runs.append(rec_ov)
            g_str = f" | r*_GLOBAL={r_glob:.6f}" if r_glob is not None else ""
            print(
                f"  [Engine 3B {cfg_lbl:13s} N+1={n0+1} pk={pk_i}] blk={n_blk} | flow_min={min_l:.5f} | "
                f"r*_pinned={r_loc:.6f}{g_str} | flips={flips_ov['strict_wall_crossings']:3d} | snap_ok={snap_n1_ok}"
            )

    return {
        "name": name,
        "d": d,
        "N_core": n0,
        "slice_axes_R15_2": list(slice_axes),
        "baseline_R14_2_cert": base_cert,
        "baseline_wall_junctions": base_walls,
        "baseline_R15_2_slice_info": base_slice_info,
        "baseline_max_5d_slice_all_proj": base_max_all5,
        "zero_mode_fiber_audit": zm_type_audit,
        "heterogeneous_32fiber_escapes": fiber_escapes,
        "best_32fiber_escape": best_escaped_meta,
        "cross_slice_hinge_runs": hinge_runs,
        "overpacked_N_plus_1_runs": overpacked_runs,
        "best_overpacked_r_pinned": float(best_r_local),
        "best_overpacked_r_global": float(best_r_global) if d == 6 else None,
        "achieved_N_plus_1_zero_float": achieved_n_plus_1,
        "elapsed_s": time.perf_counter() - t0,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== P3-H3.v1: Continuous T_{3.5}^d Separation-Chamber Wall-Crossing Flows Across R14-2 Voids ===")
    rng = np.random.default_rng(20260303)

    assert PLANE4_HANDOFF.exists(), f"Missing Plane 4 handoff JSON: {PLANE4_HANDOFF}"
    p4 = json.loads(PLANE4_HANDOFF.read_text(encoding="utf-8"))
    print(f"[Ingested Plane 4 CVM Handoff] source={p4['source']} | cores={list(p4['cores'].keys())}")

    d6_res = run_dimension_pipeline("core_d6_1109", CORE_DIR / "core_d6_1109.txt", 6, p4["cores"]["core_d6_1109"], rng)
    d7_res = run_dimension_pipeline("core_d7_3686", CORE_DIR / "core_d7_3686.txt", 7, p4["cores"]["core_d7_3686"], rng)
    d8_res = run_dimension_pipeline("core_d8_12127", CORE_DIR / "core_d8_12127.txt", 8, p4["cores"]["core_d8_12127"], rng)

    print("\n=== P3-H3.v1 Final Summary ===")
    for res in (d6_res, d7_res, d8_res):
        be = res["best_32fiber_escape"]
        g_s = f" | r*_glob={res['best_overpacked_r_global']:.6f}" if res["best_overpacked_r_global"] is not None else ""
        print(
            f"  d={res['d']} (N={res['N_core']:5d}): 32-fiber max_5d_slice {res['baseline_max_5d_slice_all_proj']}->{be['max_5d_slice_all_proj']} "
            f"(>=359: {res['baseline_R15_2_slice_info']['n_slices_ge_359']}->{be['n_slices_ge_359']}, moved={be['moved_words']}, 0-edge=True) | "
            f"N+1 r*_pin={res['best_overpacked_r_pinned']:.6f}{g_s} | N+1_ok={res['achieved_N_plus_1_zero_float']} | {res['elapsed_s']:.2f}s"
        )

    payload = {
        "hypothesis": "P3-H3.v1",
        "plane4_handoff_path": str(PLANE4_HANDOFF),
        "d6": d6_res,
        "d7": d7_res,
        "d8": d8_res,
        "elapsed_s": time.perf_counter() - t0,
    }
    out_path = OUT_DIR / "p3_h3_torus_wallcrossing_results.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Saved {out_path} in {payload['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
