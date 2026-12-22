#!/usr/bin/env python3
"""Alpha-Anatomy (Team Alpha-Anatomy):
Task A3: Dual-certified cl=True 3-point Terwilliger SDP solves on P_4(vartheta)
         and P_4(3.30) using CLARABEL + 10-iter symmetric Ruiz congruence.
Task A4: Forensic anatomy of the P_4(3.30) saturator M* vs real codes:
         - d=4 M=108 (canonical seeds/d4_M108.txt, 0 conflicts)
         - d=4 M=103 flat-spectrum witness (M103_grown_min_max, 0 conflicts)
         - C_5^4 nonlinear keyed-flat M=25 (calibration null control)
         Plus cutting-plane test adding violated clq3 / physical 3-pt RLT /
         cube-variable (y) 3-pt RLT constraints to P_4(3.30).
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse

REPO_ROOT = Path(__file__).resolve().parents[5]
W18_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round2_agy/pod3_globald/r2_p3_w18"
)
SCRIPTS_DIR = REPO_ROOT / "scripts"
M108_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
    / "seeds/d4_M108.txt"
)
M103_JSON_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round1/pod4_witness/p4_w01/probe_m103_106_witnesses.json"
)
OUT_DIR = Path(__file__).resolve().parent
CACHE_PATH = OUT_DIR / "m_star_cache.npz"
RESULTS_PATH = OUT_DIR / "results.json"

for _p in (str(W18_DIR), str(SCRIPTS_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import calibration_suite as cs  # noqa: E402
import run_d4_terwilliger as w18_run  # noqa: E402
import terwilliger_sdp as ts  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Symmetric Ruiz Congruence Scaling for CLARABEL (Nonnegative + PSD Cones)
# ---------------------------------------------------------------------------
def compute_symmetric_ruiz_congruence(
    q_obj: np.ndarray,
    A: sparse.csc_matrix,
    b: np.ndarray,
    m_lin: int,
    block_slices: list[tuple[str, int, int, int]],
    n_iters: int = 10,
    clamp_lo: float = 1e-6,
    clamp_hi: float = 1e6,
) -> tuple[np.ndarray, sparse.csc_matrix, np.ndarray, np.ndarray, np.ndarray, list[np.ndarray], dict[str, Any]]:
    """Apply `n_iters` iterations of symmetric Ruiz congruence equilibration to:
        min q^T x  s.t.  A x + s = b,  s in R_+^{m_lin} x prod_k S_+^{m_k}.

    Column scaling: x = D_x x_t  (D_x > 0 diagonal).
    Linear row scaling: s_lin = D_r^{-1} s_lin_t.
    PSD congruence scaling: for each PSD block k of size m_k,
        S_k = D_k^{-1} S_k_t D_k^{-1},  Z_k = D_k Z_k_t D_k,
      which preserves PSDTriangleConeT(m_k) identically!

    Returns scaled (q_t, A_t, b_t) and accumulators (D_x, D_r_lin, D_blks, stats).
    """
    n_vars = A.shape[1]
    n_rows = A.shape[0]
    Dx = np.ones(n_vars, dtype=float)
    Dr_lin = np.ones(m_lin, dtype=float)
    D_blks = [np.ones(m_b, dtype=float) for _, m_b, _, _ in block_slices]

    # Precompute svec index mappings per block
    blk_maps = []
    for kind, m_b, i0, i1 in block_slices:
        sr, sc, s_sc = w18_run.svec_col_major_indices(m_b)
        blk_maps.append((m_b, i0, i1, sr, sc, s_sc))

    A_work = A.tocoo()
    ar = A_work.row.astype(np.int32)
    ac = A_work.col.astype(np.int32)
    av = A_work.data.astype(float).copy()
    qw = q_obj.astype(float).copy()
    bw = b.astype(float).copy()

    # Precompute row -> (blk_idx, local_r, local_c, inv_scale) for fast congruence norm
    # Note: for true matrix entry magnitude |M_{ij}|, divide off-diagonal svec entry by sqrt(2).
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    row_to_blk = np.full(n_rows, -1, dtype=np.int32)
    row_lr = np.zeros(n_rows, dtype=np.int32)
    row_lc = np.zeros(n_rows, dtype=np.int32)
    row_inv_sc = np.ones(n_rows, dtype=float)
    for bi, (m_b, i0, i1, sr, sc, s_sc) in enumerate(blk_maps):
        row_to_blk[i0:i1] = bi
        row_lr[i0:i1] = sr
        row_lc[i0:i1] = sc
        row_inv_sc[i0:i1] = np.where(sr == sc, 1.0, inv_sqrt2)

    def data_range() -> float:
        nz = np.abs(av)
        nz = nz[nz > 0.0]
        if len(nz) == 0:
            return 1.0
        return float(nz.max() / nz.min())

    init_range = data_range()

    for _it in range(n_iters):
        # 1. Row infinity norms (linear rows + PSD matrix row/col norms)
        r_abs = np.abs(bw) * row_inv_sc
        # Scatter max of |av[e]| * row_inv_sc[ar[e]] into rows
        a_scaled_abs = np.abs(av) * row_inv_sc[ar]
        row_inf = r_abs.copy()
        np.maximum.at(row_inf, ar, a_scaled_abs)

        # Linear row scaling
        dr_lin_step = np.ones(m_lin, dtype=float)
        nz_lin = row_inf[:m_lin] > 1e-30
        dr_lin_step[nz_lin] = np.clip(1.0 / np.sqrt(row_inf[:m_lin][nz_lin]), clamp_lo, clamp_hi)
        Dr_lin *= dr_lin_step

        # PSD block congruence scaling: d_i = 1 / sqrt(max_j |M_{ij}|)
        dr_full = np.ones(n_rows, dtype=float)
        dr_full[:m_lin] = dr_lin_step
        for bi, (m_b, i0, i1, sr, sc, _s_sc) in enumerate(blk_maps):
            ri = row_inf[i0:i1]
            mat_inf = np.zeros(m_b, dtype=float)
            np.maximum.at(mat_inf, sr, ri)
            np.maximum.at(mat_inf, sc, ri)
            db = np.ones(m_b, dtype=float)
            nz_b = mat_inf > 1e-30
            db[nz_b] = np.clip(1.0 / np.sqrt(mat_inf[nz_b]), clamp_lo, clamp_hi)
            D_blks[bi] *= db
            dr_full[i0:i1] = db[sr] * db[sc]

        # 2. Column infinity norms (using row-scaled A and q)
        av *= dr_full[ar]
        bw *= dr_full
        col_inf = np.abs(qw)
        np.maximum.at(col_inf, ac, np.abs(av))
        dx_step = np.ones(n_vars, dtype=float)
        nz_c = col_inf > 1e-30
        dx_step[nz_c] = np.clip(1.0 / np.sqrt(col_inf[nz_c]), clamp_lo, clamp_hi)
        Dx *= dx_step

        av *= dx_step[ac]
        qw *= dx_step

    A_scaled = sparse.csc_matrix((av, (ar, ac)), shape=A.shape)
    stats = {
        "n_iters": n_iters,
        "init_A_range": init_range,
        "final_A_range": data_range(),
        "Dx_range": float(Dx.max() / max(Dx.min(), 1e-30)),
        "Dr_lin_range": float(Dr_lin.max() / max(Dr_lin.min(), 1e-30)),
        "D_blk_max_range": float(max(db.max() / max(db.min(), 1e-30) for db in D_blks)) if D_blks else 1.0,
    }
    return qw, A_scaled, bw, Dx, Dr_lin, D_blks, stats


def solve_clarabel_ruiz(
    data: dict[str, Any],
    objective: str = "min_E_edge",
    extra_A_ub: np.ndarray | sparse.spmatrix | None = None,
    extra_b_ub: np.ndarray | None = None,
    ruiz_iters: int = 10,
    tol: float = 1e-9,
    max_iter: int = 200,
    equilibrate_internal: bool = True,
    verbose: bool = False,
) -> dict[str, Any]:
    """Solve `data` via CLARABEL + `ruiz_iters` symmetric Ruiz congruence, then
    audit ALL primal/dual eigenvalues, stationarity, feasibility, and gap in the
    UNSCALED ORIGINAL coordinates.
    """
    t0 = time.perf_counter()
    lin = data["lin"]
    n_vars = data["n_vars"]

    if objective == "min_E_edge":
        q_obj = lin["ee_c"].copy()
        obj_const = float(lin["ee_const"])
        sign = 1.0
    elif objective == "max_Phi":
        q_obj = -lin["phi_c"].copy()
        obj_const = float(lin["phi_const"])
        sign = -1.0
    elif objective == "max_Psi":
        q_obj = -lin["psi_c"].copy()
        obj_const = float(lin["psi_const"])
        sign = -1.0
    else:
        raise ValueError(f"Unknown objective: {objective}")

    A_ub_sp = sparse.csc_matrix(lin["A_ub_2pt"])
    b_ub = lin["b_ub_2pt"].astype(float).copy()
    if extra_A_ub is not None and extra_b_ub is not None and len(extra_b_ub) > 0:
        ex_sp = sparse.csc_matrix(extra_A_ub)
        A_ub_sp = sparse.vstack([A_ub_sp, ex_sp], format="csc")
        b_ub = np.concatenate([b_ub, np.asarray(extra_b_ub, dtype=float)])
    m_lin = len(b_ub)

    A_parts = [A_ub_sp]
    b_parts = [b_ub]
    cones = [clarabel.NonnegativeConeT(m_lin)]
    block_slices: list[tuple[str, int, int, int]] = []
    offset = m_lin
    for bd in data["blocks"]:
        ns = bd["n_svec"]
        A_parts.append((-bd["A_m0"]).tocsc())
        b_parts.append(bd["c_m0"].astype(float))
        cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        block_slices.append(("m0", bd["size"], offset, offset + ns))
        offset += ns

        A_parts.append((-bd["A_m1"]).tocsc())
        b_parts.append(bd["c_m1"].astype(float))
        cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        block_slices.append(("m1", bd["size"], offset, offset + ns))
        offset += ns

    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)

    if ruiz_iters > 0:
        q_s, A_s, b_s, Dx, Dr_lin, D_blks, ruiz_stats = compute_symmetric_ruiz_congruence(
            q_obj, A_full, b_full, m_lin, block_slices, n_iters=ruiz_iters
        )
    else:
        q_s, A_s, b_s = q_obj, A_full, b_full
        Dx = np.ones(n_vars, dtype=float)
        Dr_lin = np.ones(m_lin, dtype=float)
        D_blks = [np.ones(m_b, dtype=float) for _, m_b, _, _ in block_slices]
        ruiz_stats = {"n_iters": 0}

    P_zero = sparse.csc_matrix((n_vars, n_vars))
    settings = clarabel.DefaultSettings()
    settings.verbose = verbose
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = max_iter
    settings.equilibrate_enable = equilibrate_internal

    t_solve0 = time.perf_counter()
    solver = clarabel.DefaultSolver(P_zero, q_s, A_s, b_s, cones, settings)
    sol = solver.solve()
    dt_solve = time.perf_counter() - t_solve0

    status_str = str(sol.status)
    if "AlmostSolved" in status_str:
        status_norm = "optimal_inaccurate"
    elif "Solved" in status_str:
        status_norm = "optimal"
    else:
        return {
            "status": status_str.lower(),
            "raw_status": status_str,
            "iterations": int(getattr(sol, "iterations", -1)),
            "solve_time_s": dt_solve,
            "total_time_s": time.perf_counter() - t0,
            "ruiz_stats": ruiz_stats,
        }

    # Unscale back to ORIGINAL coordinates
    x_t = np.asarray(sol.x, dtype=float)
    y_t = np.asarray(sol.z, dtype=float)
    s_t = np.asarray(sol.s, dtype=float)

    x = Dx * x_t
    Dr_full = np.ones(A_full.shape[0], dtype=float)
    Dr_full[:m_lin] = Dr_lin
    for bi, (_kind, m_b, i0, i1) in enumerate(block_slices):
        sr, sc, _ = w18_run.svec_col_major_indices(m_b)
        db = D_blks[bi]
        Dr_full[i0:i1] = db[sr] * db[sc]
    y = Dr_full * y_t
    s = s_t / Dr_full

    # Independent audit in ORIGINAL coordinates
    primal_res = float(np.max(np.abs(A_full @ x + s - b_full)))
    stat_res = float(np.max(np.abs(A_full.T @ y + q_obj)))
    max_eq_res = max(primal_res, stat_res)

    min_lin_s = float(np.min(s[:m_lin]))
    min_lin_y = float(np.min(y[:m_lin]))
    min_primal_psd = float("inf")
    min_dual_psd = float("inf")
    m0_min_eigs = []
    m1_min_eigs = []
    for kind, m_b, i0, i1 in block_slices:
        Mp = w18_run.smat_from_svec_col(s[i0:i1], m_b)
        Zd = w18_run.smat_from_svec_col(y[i0:i1], m_b)
        ep = float(np.linalg.eigvalsh(Mp)[0])
        ed = float(np.linalg.eigvalsh(Zd)[0])
        min_primal_psd = min(min_primal_psd, ep)
        min_dual_psd = min(min_dual_psd, ed)
        if kind == "m0":
            m0_min_eigs.append(ep)
        else:
            m1_min_eigs.append(ep)
    min_primal_eig = min(min_lin_s, min_primal_psd)
    min_dual_eig = min(min_lin_y, min_dual_psd)

    p_raw = float(q_obj @ x)
    d_raw = float(-(b_full @ y))
    gap = abs(p_raw - d_raw)
    primal_val = sign * p_raw + obj_const
    dual_val = sign * d_raw + obj_const

    phi_val = float(lin["phi_c"] @ x + lin["phi_const"])
    psi_val = float(lin["psi_c"] @ x + lin["psi_const"])
    ee_val = float(lin["ee_c"] @ x + lin["ee_const"])
    p_phys = lin["P_inv"] @ x + lin["p_inv_const"]

    return {
        "status": status_norm,
        "raw_status": status_str,
        "iterations": int(sol.iterations),
        "objective": objective,
        "primal_value": primal_val,
        "dual_value": dual_val,
        "Phi": phi_val,
        "Psi": psi_val,
        "E_edge": ee_val,
        "min_p_phys": float(p_phys.min()),
        "max_p_phys": float(p_phys.max()),
        "p_phys": p_phys,
        "solve_time_s": dt_solve,
        "total_time_s": time.perf_counter() - t0,
        "n_rows_total": int(A_full.shape[0]),
        "n_lin_rows": int(m_lin),
        "n_nnz_total": int(A_full.nnz),
        "min_primal_eig": min_primal_eig,
        "min_primal_psd_eig": min_primal_psd,
        "min_primal_lin": min_lin_s,
        "min_dual_eig": min_dual_eig,
        "min_dual_psd_eig": min_dual_psd,
        "min_dual_lin": min_lin_y,
        "primal_residual": primal_res,
        "dual_stationarity_residual": stat_res,
        "max_eq_residual": max_eq_res,
        "duality_gap": gap,
        "ruiz_stats": ruiz_stats,
        "m0_min_eigs": m0_min_eigs,
        "m1_min_eigs": m1_min_eigs,
        "solver_receipt": {
            "solver": "CLARABEL",
            "ruiz_iters": ruiz_iters,
            "equilibrate_internal": equilibrate_internal,
            "status": status_norm,
            "raw_status": status_str,
            "iterations": int(sol.iterations),
            "min_dual_eig": min_dual_eig,
            "min_primal_eig": min_primal_eig,
            "max_eq_residual": max_eq_res,
            "duality_gap": gap,
        },
        "x": x,
    }


# ---------------------------------------------------------------------------
# 2. Fast Fourier <-> Physical 2-pt & 3-pt Moment Maps (Exact via 8D FFT)
# ---------------------------------------------------------------------------
def build_canon_ft_helper(q: int, d: int):
    """Exact S_3 x B_d canonicalizer matching w18_run.build_fast_terwilliger_data."""
    q2 = q * q
    neg_1d = [(q - x) % q for x in range(q)]
    canon_col = [0] * q2
    for x in range(q):
        nx = neg_1d[x]
        for y in range(q):
            z = (q - x - y) % q
            ny = neg_1d[y]
            nz = neg_1d[z]
            c1 = x * q2 + y * q + z
            c2 = nx * q2 + ny * q + nz
            canon_col[x * q + y] = c1 if c1 <= c2 else c2

    def canon_ft_tuple(xi1: tuple[int, ...], xi2: tuple[int, ...]) -> tuple[int, ...]:
        cols0 = [0] * d
        cols1 = [0] * d
        cols2 = [0] * d
        cols3 = [0] * d
        cols4 = [0] * d
        cols5 = [0] * d
        for j in range(d):
            x = xi1[j]
            y = xi2[j]
            z = (q - x - y) % q
            cols0[j] = canon_col[x * q + y]
            cols1[j] = canon_col[x * q + z]
            cols2[j] = canon_col[y * q + x]
            cols3[j] = canon_col[y * q + z]
            cols4[j] = canon_col[z * q + x]
            cols5[j] = canon_col[z * q + y]
        cols0.sort()
        best = tuple(cols0)
        for lst in (cols1, cols2, cols3, cols4, cols5):
            lst.sort()
            t = tuple(lst)
            if t < best:
                best = t
        return best

    return canon_ft_tuple


def build_fourier_triple_vid_map(data: dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
    """Return (vid_grid, p_hat_vid) where vid_grid has shape (N, N) mapping
    (xi1_idx, xi2_idx) -> variable index in data['x'] (-1 for constant sigma,
    -2 for zeroed B_0 entry if eff_only).
    Uses exact S_3 x B_d canonicalization cached by orbit pair for speed.
    """
    q = data["q"]
    d = data["d"]
    N = data["N"]
    info = data["info"]
    V = info["V"]
    half = info["half"]
    v_orb2 = info["v_orb2"]
    v_to_idx = info["v_to_idx"]
    p_var_idx = data["p_var_idx"]
    n_p_vars = data["n_p_vars"]
    t_orb_id = {o: i for i, o in enumerate(data["t_orbs"])}
    eff_only = data["eff_only"]

    canon_ft = build_canon_ft_helper(q, d)

    # Precompute xi1_idx -> xi2_idx -> neg_sum_idx via numpy
    V_arr = np.asarray(V, dtype=np.int32)
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    v_is_eff = np.array([v == (0,) * d or any(x in (half, q - half) for x in v) for v in V], dtype=bool)

    vid_grid = np.full((N, N), -2, dtype=np.int32)
    # Build p_hat_vid: idx -> var id (-1 for 0, -2 for inactive)
    p_hat_vid = np.full(N, -2, dtype=np.int32)
    p_hat_vid[0] = -1
    for i in range(1, N):
        io = int(v_orb2[i])
        if io in p_var_idx:
            p_hat_vid[i] = p_var_idx[io]

    # Exploit B_d invariance of xi1: compute full row for each 2-pt orbit rep u,
    # then scatter to all xi1 in orbit(u)!
    orb2_list = info["orb2_list"]
    orb2_reps = info["orb2_reps"]
    rep_row_cache: dict[int, np.ndarray] = {}

    # Precompute orbit representatives' row over all xi2
    for io, o in enumerate(orb2_list):
        if eff_only and not (o == (0,) * d or any(x in (half, q - half) for x in o)):
            continue
        u = orb2_reps[o]
        u_idx = v_to_idx[u]
        row = np.full(N, -2, dtype=np.int32)
        if u_idx == 0:
            row[:] = p_hat_vid
        else:
            u_pvid = int(p_hat_vid[u_idx])
            for i2 in range(N):
                if eff_only and not v_is_eff[i2]:
                    continue
                if i2 == 0:
                    row[i2] = u_pvid
                    continue
                v = V[i2]
                w = tuple((q - a - b) % q for a, b in zip(u, v))
                if w == (0,) * d:
                    row[i2] = u_pvid
                    continue
                if eff_only and not (any(x in (half, q - half) for x in w)):
                    continue
                row[i2] = n_p_vars + t_orb_id[canon_ft(u, v)]
        rep_row_cache[io] = row

    # Map every xi1 to its orbit rep via a single B_d element g (perm + sign flips)
    # Build (g_perm, g_signs) mapping u -> xi1
    for i1 in range(N):
        io = int(v_orb2[i1])
        if io not in rep_row_cache:
            continue
        if i1 == 0:
            vid_grid[0, :] = rep_row_cache[0]
            continue
        # Find B_d map sending orb2_reps[o] -> V[i1]
        u = orb2_reps[orb2_list[io]]
        x = V[i1]
        # Match abs values
        used = [False] * d
        perm = [0] * d
        signs = [1] * d
        for j in range(d):
            xj = x[j]
            ax = xj if xj <= half else q - xj
            for k in range(d):
                if not used[k] and u[k] == ax:
                    used[k] = True
                    perm[j] = k
                    signs[j] = 1 if (xj == ax) else -1
                    break
        # Transform all V_arr by g: xi2' = g(xi2), i.e., new_coord[j] = (signs[j] * V[i2, perm[j]]) % q
        mapped = np.empty_like(V_arr)
        for j in range(d):
            if signs[j] == 1:
                mapped[:, j] = V_arr[:, perm[j]]
            else:
                mapped[:, j] = (q - V_arr[:, perm[j]]) % q
        mapped_idx = mapped @ pows
        # vid_grid[i1, mapped_idx[i2]] = rep_row_cache[io][i2]
        vid_grid[i1, mapped_idx] = rep_row_cache[io]

    return vid_grid, p_hat_vid


def z_to_physical_moments(
    z: np.ndarray,
    data: dict[str, Any],
    vid_grid: np.ndarray,
    p_hat_vid: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Given Fourier moment vector z (shape n_vars), return EXACT physical:
      - p_phys_full: shape (N,)  = E[x_0 x_u] / c
      - s_phys_full: shape (N, N) = E[x_0 x_u x_v] / c   (note s[0, u] == p[u])
      - p_hat_full: shape (N,)   = E[|x_hat(xi)|^2] / sigma
    Computed via exact (2d)-dimensional numpy FFT in < 0.5s at d=4!
    """
    q = data["q"]
    d = data["d"]
    N = data["N"]
    sigma = data["sigma"]

    vals = np.empty(len(z) + 2, dtype=float)
    vals[: len(z)] = z
    vals[len(z)] = sigma  # index -1 -> -1 mod len
    vals[len(z) + 1] = 0.0  # index -2 -> zero
    # Remap -1 -> len(z), -2 -> len(z)+1
    lut_p = np.where(p_hat_vid >= 0, p_hat_vid, np.where(p_hat_vid == -1, len(z), len(z) + 1))
    p_hat_full = vals[lut_p]

    # p_phys(u) = (1/N) sum_xi p_hat(xi) exp(+2pi i xi.u / q) = ifftn(p_hat) * 1.0
    p_phys_full = np.fft.ifftn(p_hat_full.reshape((q,) * d)).real.reshape(N)

    # t_hat(xi1, xi2) -> s(0, u, v) = (sigma / N^2) sum_{xi1, xi2} t_hat(xi1, xi2) exp(+2pi i (xi1.u + xi2.v)/q)
    # Note numpy ifftn divides by N^2 automatically! So s = sigma * ifftn(t_hat).real!
    lut_t = np.where(vid_grid >= 0, vid_grid, np.where(vid_grid == -1, len(z), len(z) + 1))
    t_hat_full = vals[lut_t]
    s_phys_full = (sigma * np.fft.ifftn(t_hat_full.reshape((q,) * (2 * d))).real).reshape((N, N))
    return p_phys_full, s_phys_full, p_hat_full


def physical_s_from_code(pts: list[tuple[int, ...]], q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact translation-averaged physical moments (p_phys, s_phys, p_hat, t_hat_diag)
    for a real 0-1 code C subset Z_q^d of size M.
      - p_phys(u) = E[x_0 x_u] / c = (1/M) sum_a x_a x_{a+u}
      - s_phys(u, v) = E[x_0 x_u x_v] / c = (1/M) sum_a x_a x_{a+u} x_{a+v}
      - p_hat(xi) = (1/M) |x_hat(xi)|^2
      - xhat_norm(xi) = |x_hat(xi)| / M
    Also returns the exact B_d-symmetrized Fourier moment vector? See separate helper.
    """
    N = q ** d
    M = len(pts)
    x = np.zeros((q,) * d, dtype=float)
    for p in pts:
        x[p] = 1.0
    xhat = np.fft.fftn(x)  # xhat(xi) = sum_a x_a exp(-2pi i xi.a / q)
    p_hat = (np.abs(xhat) ** 2) / M
    p_phys = np.fft.ifftn(p_hat).real.reshape(N)
    x_flat = x.reshape(N)
    # Exact s_phys(u, v) = (1/M) sum_{a in C} x_{a+u} x_{a+v}
    pows = [q ** (d - 1 - j) for j in range(d)]
    pts_idx = [sum(p[j] * pows[j] for j in range(d)) for p in pts]
    # Build shifted matrix X_shift of shape (M, N) where X_shift[m, u] = x_{pts[m] + u}
    V = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.int32)
    pts_arr = np.array(pts, dtype=np.int32)
    X_shift = np.zeros((M, N), dtype=float)
    for m in range(M):
        shifted = (pts_arr[m] + V) % q
        # x is 1 at pts_arr[k] -> shifted coords u = (pts_arr[k] - pts_arr[m]) % q
        u_coords = (pts_arr - pts_arr[m]) % q
        u_idx = u_coords @ np.array(pows, dtype=np.int32)
        X_shift[m, u_idx] = 1.0
    s_phys = (X_shift.T @ X_shift) / M
    xhat_abs_over_M = (np.abs(xhat) / M).reshape(N)
    return p_phys, s_phys, p_hat.reshape(N), xhat_abs_over_M


def code_to_bd_fourier_vector(pts: list[tuple[int, ...]], data: dict[str, Any]) -> np.ndarray:
    """Compute the exact B_d-symmetrized Fourier moment vector z_code matching `data`!
    This allows plugging real codes (M=108, M=103) directly into the SDP constraint
    matrices A_m0, A_m1, A_ub_2pt to verify algebraic correctness and compare PSD spectra!
    """
    q = data["q"]
    d = data["d"]
    N = data["N"]
    M = len(pts)
    x = np.zeros((q,) * d, dtype=float)
    for p in pts:
        x[p] = 1.0
    xhat = np.fft.fftn(x).reshape(N)
    p_hat = (np.abs(xhat) ** 2) / M

    info = data["info"]
    V = info["V"]
    v_to_idx = info["v_to_idx"]
    orb2_list = info["orb2_list"]
    orb2_reps = info["orb2_reps"]
    p_var_idx = data["p_var_idx"]
    n_p_vars = data["n_p_vars"]
    n_vars = data["n_vars"]

    # Average over all B_d elements (2^d * d!)
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((1, -1), repeat=d))
    bd_elems = [(p, s) for p in perms for s in signs]
    n_bd = len(bd_elems)

    z = np.zeros(n_vars, dtype=float)
    # 2-pt entries
    for io, o in enumerate(orb2_list):
        if io == 0 or io not in p_var_idx:
            continue
        vid = p_var_idx[io]
        u = orb2_reps[o]
        acc = 0.0
        for perm, sgn in bd_elems:
            gu = tuple((sgn[j] * u[perm[j]]) % q for j in range(d))
            acc += p_hat[v_to_idx[gu]]
        z[vid] = acc / n_bd

    # 3-pt entries: pick one representative (xi1, xi2) per t_orb and average over B_d
    # (S_3 is already automatic for real x since xi1+xi2+xi3=0 and x_hat(-xi) = conj(x_hat(xi))!)
    t_orb_id = {o: i for i, o in enumerate(data["t_orbs"])}
    canon_ft = build_canon_ft_helper(q, d)
    # Build inverse map from t_orb -> one (xi1, xi2) pair
    rep_pair: list[tuple[tuple[int, ...], tuple[int, ...]] | None] = [None] * len(data["t_orbs"])
    remaining = len(data["t_orbs"])
    for o in orb2_list:
        if remaining == 0:
            break
        if o == (0,) * d:
            continue
        u = orb2_reps[o]
        for v in V:
            if v == (0,) * d:
                continue
            w = tuple((q - a - b) % q for a, b in zip(u, v))
            if w == (0,) * d:
                continue
            key = canon_ft(u, v)
            ti = t_orb_id.get(key)
            if ti is not None and rep_pair[ti] is None:
                rep_pair[ti] = (u, v)
                remaining -= 1
                if remaining == 0:
                    break
    assert remaining == 0, f"Missing {remaining} t_orb reps!"

    # Precompute complex arrays for fast B_d averaging
    V_arr = np.asarray(V, dtype=np.int32)
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    inv_M2 = 1.0 / (M * M)
    for ti, pair in enumerate(rep_pair):
        assert pair is not None
        u, v = pair
        w = tuple((q - a - b) % q for a, b in zip(u, v))
        acc = 0.0
        for perm, sgn in bd_elems:
            i1 = sum(((sgn[j] * u[perm[j]]) % q) * pows[j] for j in range(d))
            i2 = sum(((sgn[j] * v[perm[j]]) % q) * pows[j] for j in range(d))
            i3 = sum(((sgn[j] * w[perm[j]]) % q) * pows[j] for j in range(d))
            acc += (xhat[i1] * xhat[i2] * xhat[i3]).real
        z[n_p_vars + ti] = (acc / n_bd) * inv_M2

    return z


# ---------------------------------------------------------------------------
# 3. Comprehensive Forensic Anatomy Engine (M* vs M=108 vs M=103 vs C_5^4)
# ---------------------------------------------------------------------------
def build_cube_indices(q: int, d: int) -> tuple[np.ndarray, np.ndarray, list[tuple[int, ...]]]:
    """Return (cube_idx, neg_cube_idx, V) for Q_0 = {0,1}^d and -Q_0 = {0,-1}^d."""
    V = list(itertools.product(range(q), repeat=d))
    pows = [q ** (d - 1 - j) for j in range(d)]
    cube_pts = list(itertools.product((0, 1), repeat=d))
    cube_idx = np.array([sum(c[j] * pows[j] for j in range(d)) for c in cube_pts], dtype=np.int32)
    neg_cube_idx = np.array([sum(((-c[j]) % q) * pows[j] for j in range(d)) for c in cube_pts], dtype=np.int32)
    return cube_idx, neg_cube_idx, V


def analyze_moments_forensic(
    label: str,
    q: int,
    d: int,
    sigma: float,
    p_phys: np.ndarray,
    s_phys: np.ndarray,
    p_hat: np.ndarray,
    xhat_abs_over_M: np.ndarray | None = None,
    sdp_block_eigs: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Full forensic anatomy of a (p_phys, s_phys, p_hat) pseudo-moment or real code."""
    N = q ** d
    cval = sigma / N
    inv_c = 1.0 / cval
    half = q // 2
    cube_idx, neg_cube_idx, V = build_cube_indices(q, d)
    V_arr = np.asarray(V, dtype=np.int32)
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    v_to_idx = {v: i for i, v in enumerate(V)}
    cube_set = set(int(i) for i in cube_idx)
    # Edges from 0: all delta in {-1, 0, 1}^d \ {0}
    edge_mask = np.all(np.minimum(V_arr, q - V_arr) <= 1, axis=1)
    edge_mask[0] = False
    edge_idxs = np.flatnonzero(edge_mask)

    # Precompute addition/subtraction index tables: shift_plus[a, b] = idx(a+b), shift_minus[a, b] = idx(a-b)
    # Shape (N, N) int32 is 23 MB at d=4 — super fast!
    # Build via broadcasting per coordinate
    shift_minus = np.zeros((N, N), dtype=np.int32)
    shift_plus = np.zeros((N, N), dtype=np.int32)
    for j in range(d):
        vj = V_arr[:, j]
        pw = int(pows[j])
        shift_minus += ((vj[:, None] - vj[None, :]) % q) * pw
        shift_plus += ((vj[:, None] + vj[None, :]) % q) * pw

    # 1. Exact 2-point orbit profile p(d_1..d_d)
    orb_map: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for i, v in enumerate(V):
        orb = tuple(sorted(min(x, q - x) for x in v))
        orb_map[orb].append(i)
    orb_list = sorted(orb_map.keys())
    orbit_profile = {}
    for o in orb_list:
        idxs = orb_map[o]
        vals = p_phys[idxs]
        orbit_profile[str(o)] = {
            "count": len(idxs),
            "p_mean": float(vals.mean()),
            "p_min": float(vals.min()),
            "p_max": float(vals.max()),
            "is_edge": (max(o) <= 1 and any(o)),
            "linf": max(o),
            "l1": sum(o),
            "hamming": sum(1 for x in o if x > 0),
        }

    # Global scalar invariants
    Phi = float(p_phys[0])
    E_edge_sum = float(p_phys[edge_idxs].sum())
    # Psi_d = sum_{a in Z_q^d} E[y_a^2] / (2^d sigma) = (1/2^d) sum_{s,t in {0,1}^d} p(s-t)
    # Note: p(0) appears 2^d times, edge delta appears multiplicity prod_j (2 - |delta_j|)
    Psi = float(p_phys[shift_minus[np.ix_(cube_idx, cube_idx)]].sum() / (2 ** d))
    E_edge = Psi - Phi

    # 2. Cube-variable (y_v = sum_{s in {0,1}^d} x_{v-s}) exact moments!
    # E[y_0] = 2^d * c
    Ey = float((2 ** d) * cval)
    # E[y_0^2] = c * sum_{s, t in {0,1}^d} p(s - t) = Ey * Psi
    Ey2 = float(cval * p_phys[shift_minus[np.ix_(cube_idx, cube_idx)]].sum())
    # E[y_0 y_v] = c * sum_{s, t in {0,1}^d} p(v - t + s)
    # Build matrix Y2_mat[v] = E[y_0 y_v] / c = sum_{s, t} p(v + (s - t))
    diff_counts: dict[int, int] = defaultdict(int)
    for s in neg_cube_idx:
        for t in neg_cube_idx:
            diff_counts[int(shift_minus[t, s])] += 1
    d_idxs = np.array(list(diff_counts.keys()), dtype=np.int32)
    d_wts = np.array(list(diff_counts.values()), dtype=float)
    # E[y_0 y_v] = c * sum_d w_d p(v + d)
    Eyy_over_c = (p_phys[shift_plus[:, d_idxs]] * d_wts[None, :]).sum(axis=1)
    Eyy = cval * Eyy_over_c
    # E[y_0^3] = c * sum_{a, b, c in -Q_0} s_phys(b - a, c - a)
    # Wait: y_0 = sum_{a in neg_cube_idx} x_a
    # => E[y_0^3] = sum_{a,b,c in neg_cube_idx} E[x_a x_b x_c] = c * sum_{a,b,c in neg_cube_idx} s_phys(b-a, c-a)
    Ey3 = 0.0
    for a in neg_cube_idx:
        ba = shift_minus[neg_cube_idx, a]
        ca = shift_minus[neg_cube_idx, a]
        Ey3 += float(s_phys[np.ix_(ba, ca)].sum())
    Ey3 *= cval
    var_y = Ey2 - Ey * Ey
    mu3_y = Ey3 - 3.0 * Ey * Ey2 + 2.0 * (Ey ** 3)
    skew_y = mu3_y / (max(var_y, 1e-30) ** 1.5)
    # Implied Pr[y=0] = 1 - E[y] (exact when y in {0,1})
    Pr_y0 = 1.0 - Ey
    # Booleanity defects of y:
    y_bool_def2 = Ey2 - Ey  # = 0 iff y in {0,1} (for y >= 0, E_edge=0, Phi=1)
    y_bool_def3 = Ey3 - Ey  # = 0 iff y in {0,1}
    # Cross-correlation orbit profile for E[y_0 y_v]
    Eyy_orbits = {}
    for o in orb_list:
        vals = Eyy[orb_map[o]]
        Eyy_orbits[str(o)] = {
            "count": len(orb_map[o]),
            "Eyy_mean": float(vals.mean()),
            "Eyy_over_Ey2": float(vals.mean() / max(Ey * Ey, 1e-30)),
            "corr": float((vals.mean() - Ey * Ey) / max(var_y, 1e-30)),
        }
    # Check 2-pt cube RLT: E[y_0 y_v] >= 0, E[y_0 (1-y_v)] >= 0, E[(1-y_0)(1-y_v)] >= 0
    yy_min = float(Eyy.min())
    y_1my_min = float((Ey - Eyy).min())
    y1m_1my_min = float((1.0 - 2.0 * Ey + Eyy).min())

    # 3. 3-point conditional densities & physical 3-pt RLT violations
    # s_phys[u, v] = E[x_0 x_u x_v] / c.
    # For non-trivial triples (u != 0, v != 0, u != v):
    nontriv_mask = np.ones((N, N), dtype=bool)
    nontriv_mask[0, :] = False
    nontriv_mask[:, 0] = False
    np.fill_diagonal(nontriv_mask, False)

    # Edge-pair triple defect: any of (u, v, v-u) is an edge!
    is_edge_v = edge_mask
    forbidden_3pt = is_edge_v[:, None] | is_edge_v[None, :] | is_edge_v[shift_minus]
    # Also exclude trivial 0=u or 0=v or u=v
    forb_nontriv = forbidden_3pt & nontriv_mask
    forb_vals = s_phys[forb_nontriv]
    # Split: (a) u or v is edge (directly adjacent to 0) vs (b) u, v non-edge but v-u IS edge!
    forb_adj0 = (is_edge_v[:, None] | is_edge_v[None, :]) & nontriv_mask
    forb_adj_uv_only = (~is_edge_v[:, None]) & (~is_edge_v[None, :]) & is_edge_v[shift_minus] & nontriv_mask
    forb_adj0_vals = s_phys[forb_adj0]
    forb_uv_vals = s_phys[forb_adj_uv_only]

    # Exact physical 3-pt RLT inequalities (ALL normalized by / c unless noted!)
    # (a) t_ge_0: s(0,u,v) >= 0
    min_s = float(s_phys.min())
    s_neg_mask = s_phys < -1e-9
    n_s_neg = int(s_neg_mask.sum())
    # (b) t_le_p: p(u) - s(0,u,v) >= 0 (by S3 covers p(v), p(v-u) too)
    pu_minus_s = p_phys[:, None] - s_phys
    min_t_le_p = float(pu_minus_s.min())
    puv_minus_s = p_phys[shift_minus] - s_phys
    min_t_le_puv = float(puv_minus_s.min())
    # (c) rlt_11x: E[(1-x_0)(1-x_u) x_v] / c = 1 - p(v) - p(v-u) + s(0,u,v) >= 0
    rlt_11x = 1.0 - p_phys[None, :] - p_phys[shift_minus] + s_phys
    min_rlt_11x = float(rlt_11x.min())
    # (d) rlt_111: E[(1-x_0)(1-x_u)(1-x_v)] / c = (1/c - 3) + p(u) + p(v) + p(v-u) - s(0,u,v) >= 0
    rlt_111 = (inv_c - 3.0) + p_phys[:, None] + p_phys[None, :] + p_phys[shift_minus] - s_phys
    min_rlt_111 = float(rlt_111.min())
    # Same in raw probability units (* c) for honest cross-rho comparison
    worst_viol_s_raw = float(min(0.0, min_s) * cval)
    worst_viol_11x_raw = float(min(0.0, min_rlt_11x) * cval)
    worst_viol_111_raw = float(min(0.0, min_rlt_111) * cval)
    worst_viol_t_le_p_raw = float(min(0.0, min(min_t_le_p, min_t_le_puv)) * cval)

    # Find exact argmin (u, v) witnesses for top physical 3-pt violations!
    def find_argmin_uv(mat: np.ndarray, mask: np.ndarray | None = None, top_k: int = 5):
        arr = mat.copy()
        if mask is not None:
            arr[~mask] = np.inf
        flat_idx = np.argpartition(arr.ravel(), min(top_k, arr.size - 1))[:top_k]
        flat_idx = flat_idx[np.argsort(arr.ravel()[flat_idx])]
        out = []
        for fi in flat_idx:
            u, v = divmod(int(fi), N)
            val = float(mat[u, v])
            if not np.isfinite(val):
                continue
            out.append({
                "u": list(V[u]),
                "v": list(V[v]),
                "v_minus_u": list(V[int(shift_minus[v, u])]),
                "val_over_c": val,
                "val_prob": float(val * cval),
                "p_u": float(p_phys[u]),
                "p_v": float(p_phys[v]),
                "p_vu": float(p_phys[int(shift_minus[v, u])]),
                "s_0uv": float(s_phys[u, v]),
            })
        return out

    # 4. Exact clq3 violations: x_0 x_v y_w <= x_0 x_v  and  (1-x_0) x_v y_w <= (1-x_0) x_v
    #    AND x_0 x_v y_w >= 0!
    #    y_w = sum_{c in {0,1}^d} x_{w-c} = sum_{a in neg_cube_idx} x_{w + a}.
    #    For each orbit rep v (35 orbits at d=4) and ALL w in Z_q^d (2401 cliques):
    #      S_y(v, w) = sum_{a in neg_cube_idx} s_phys(v, w + a) = E[x_0 x_v y_w] / c
    #      P_y(v, w) = sum_{a in neg_cube_idx} p_phys(w + a - v) = E[x_v y_w] / c
    #    Check:
    #      clq3_pos:  p(v) - S_y(v, w) >= 0         (i.e. E[x_0 x_v (1 - y_w)] / c >= 0)
    #      clq3_neg:  (1 - p(v)) - (P_y(v, w) - S_y(v, w)) >= 0  (i.e. E[(1-x_0) x_v (1 - y_w)] / c >= 0)
    #      clq3_lo:   S_y(v, w) >= 0                (i.e. E[x_0 x_v y_w] / c >= 0)
    #      clq3_11y:  E[(1-x_0)(1-x_v) y_w] / c = Ey/c - P_y(0, w) - P_y(v, w) + S_y(v, w) >= 0
    #      clq3_111y: E[(1-x_0)(1-x_v)(1-y_w)] / c = (1/c - 2 - Ey/c) + p(v) + P_y(0, w) + P_y(v, w) - S_y(v, w) >= 0
    orb_reps = [orb_map[o][0] for o in orb_list]
    # Precompute P_y0[w] = E[x_0 y_w] / c = sum_{a in neg_cube_idx} p_phys(w + a)
    P_y0 = p_phys[shift_plus[:, neg_cube_idx]].sum(axis=1)  # shape (N,)
    clq3_pos_min = float("inf")
    clq3_neg_min = float("inf")
    clq3_lo_min = float("inf")
    clq3_11y_min = float("inf")
    clq3_111y_min = float("inf")
    clq3_counts = {"pos": 0, "neg": 0, "lo": 0, "11y": 0, "111y": 0}
    worst_clq3 = {"pos": None, "neg": None, "lo": None, "11y": None, "111y": None}
    n_clq3_pos_list = []
    n_clq3_neg_list = []

    for v_idx in orb_reps:
        # S_y[w] = sum_{a in neg_cube_idx} s_phys[v_idx, shift_plus[w, a]]
        Sy = s_phys[v_idx, shift_plus[:, neg_cube_idx]].sum(axis=1)  # shape (N,)
        # P_y(v, w) = P_y0[w - v]
        Py = P_y0[shift_minus[:, v_idx]]
        pv = float(p_phys[v_idx])

        r_pos = pv - Sy
        r_neg = (1.0 - pv) - (Py - Sy)
        r_lo = Sy
        r_11y = (Ey / cval) - P_y0 - Py + Sy
        r_111y = (inv_c - 2.0 - Ey / cval) + pv + P_y0 + Py - Sy

        for name, vec in (("pos", r_pos), ("neg", r_neg), ("lo", r_lo), ("11y", r_11y), ("111y", r_111y)):
            clq3_counts[name] += int((vec < -1e-9).sum())
            wi = int(np.argmin(vec))
            wv = float(vec[wi])
            if (name == "pos" and wv < clq3_pos_min) or (
                name == "neg" and wv < clq3_neg_min
            ) or (name == "lo" and wv < clq3_lo_min) or (
                name == "11y" and wv < clq3_11y_min
            ) or (name == "111y" and wv < clq3_111y_min):
                if name == "pos":
                    clq3_pos_min = wv
                elif name == "neg":
                    clq3_neg_min = wv
                elif name == "lo":
                    clq3_lo_min = wv
                elif name == "11y":
                    clq3_11y_min = wv
                elif name == "111y":
                    clq3_111y_min = wv
                worst_clq3[name] = {
                    "v": list(V[v_idx]),
                    "w": list(V[wi]),
                    "w_minus_v": list(V[int(shift_minus[wi, v_idx])]),
                    "val_over_c": wv,
                    "val_prob": float(wv * cval),
                    "p_v": pv,
                    "Sy_vw": float(Sy[wi]),
                    "Py_vw": float(Py[wi]),
                    "Py_0w": float(P_y0[wi]),
                }
        if r_pos.min() < -1e-9:
            n_clq3_pos_list.append((float(r_pos.min()), v_idx, int(np.argmin(r_pos))))
        if r_neg.min() < -1e-9:
            n_clq3_neg_list.append((float(r_neg.min()), v_idx, int(np.argmin(r_neg))))

    # 5. Exact cube-variable 3-point RLT: y_0, y_u, y_v in {0, 1}!
    #    E[x_0 y_u y_v] / c = sum_{a, b in neg_cube_idx} s_phys(u+a, v+b)
    #    (and by translation, E[y_0 y_u y_v] = sum_{s in neg_cube_idx} E[x_s y_u y_v]
    #      = sum_{s in neg_cube_idx} E[x_0 y_{u-s} y_{v-s}]!).
    #    First compute H(u, v) = E[x_0 y_u y_v] / c using separable 1D cube-window sum!
    #    WAIT: a separable cumulative / pair sum over {0, -1}^d along each axis takes 1 ms!
    def cube_sum_axis_x(arr_2d: np.ndarray, axes_first: bool = True) -> np.ndarray:
        """For arr of shape (N, N) = ((q,)*d, (q,)*d), compute sum_{a in {0,-1}^d} arr(u + a, v)."""
        shape_full = (q,) * (2 * d)
        A = arr_2d.reshape(shape_full)
        if axes_first:
            for ax in range(d):
                A = A + np.roll(A, shift=1, axis=ax)  # index u_ax + (-1) = roll +1
        else:
            for ax in range(d, 2 * d):
                A = A + np.roll(A, shift=1, axis=ax)
        return A.reshape((N, N))

    # H(u, v) = E[x_0 y_u y_v] / c = cube_sum_v(cube_sum_u(s_phys))
    H_xyy = cube_sum_axis_x(cube_sum_axis_x(s_phys, axes_first=True), axes_first=False)
    # Check identity: H_xyy[0, 0] = E[x_0 y_0^2] / c = 1 (for a real code)!
    H_xyy_00 = float(H_xyy[0, 0])
    # Exact x_0 y_u y_v RLT:
    #   x0_yy >= 0:          H_xyy >= 0
    #   x0_y_1my >= 0:       P_y0[u] - H_xyy[u, v] >= 0
    #   x0_1my_1my >= 0:     1 - P_y0[u] - P_y0[v] + H_xyy[u, v] >= 0
    x0_yy_min = float(H_xyy.min())
    x0_y_1my_min = float((P_y0[:, None] - H_xyy).min())
    x0_1my_1my_min = float((1.0 - P_y0[:, None] - P_y0[None, :] + H_xyy).min())

    # Exact E[y_0 y_u y_v] / c = sum_{s in {0,-1}^d} E[x_0 y_{u-s} y_{v-s}] / c
    #                          = sum_{s in {0,-1}^d} H_xyy(u - s, v - s)
    # Wait: u_ax - (-1) = u_ax + 1 => roll -1 simultaneously along (ax, ax+d)!
    H_t = H_xyy.reshape((q,) * (2 * d))
    for ax in range(d):
        H_t = H_t + np.roll(H_t, shift=-1, axis=(ax, ax + d))
    T_yyy = H_t.reshape((N, N))  # E[y_0 y_u y_v] / c!
    # Sanity check: T_yyy[0, 0] * c == Ey3!
    yyy_check_err = abs(float(T_yyy[0, 0] * cval) - Ey3)
    # Exact y-Boolean 3-point RLT (valid because y_v in {0, 1} for ANY real independent set!):
    #   yyy >= 0:          T_yyy >= 0
    #   yy(1-y) >= 0:      Eyy_over_c[u] - T_yyy[u, v] >= 0
    #   y(1-y)(1-y) >= 0:  Ey/c - Eyy_over_c[u] - Eyy_over_c[v] + T_yyy[u, v] >= 0
    #   (1-y)^3 >= 0:      (1/c - 3*Ey/c) + Eyy_over_c[u] + Eyy_over_c[v] + Eyy_over_c[v-u] - T_yyy[u, v] >= 0
    y3_000_min = float(T_yyy.min())
    y3_110_min = float((Eyy_over_c[:, None] - T_yyy).min())
    y3_100_min = float((Ey / cval - Eyy_over_c[:, None] - Eyy_over_c[None, :] + T_yyy).min())
    y3_111_min = float(
        (
            (inv_c - 3.0 * Ey / cval)
            + Eyy_over_c[:, None]
            + Eyy_over_c[None, :]
            + Eyy_over_c[shift_minus]
            - T_yyy
        ).min()
    )

    # 6. Fourier shell energies b = 0..d (excluding xi = 0) & max|xhat|/M
    b_shells = np.sum((V_arr == half) | (V_arr == (q - half)), axis=1)
    p_hat_nz = p_hat.copy()
    p_hat_nz[0] = 0.0
    total_phat_nz = float(p_hat_nz.sum())
    shell_energies = {}
    for b in range(d + 1):
        mask_b = (b_shells == b)
        mask_b_nz = mask_b.copy()
        mask_b_nz[0] = False
        e_nz = float(p_hat[mask_b_nz].sum())
        max_ph = float(p_hat[mask_b_nz].max()) if mask_b_nz.any() else 0.0
        shell_energies[f"b{b}"] = {
            "n_modes_nz": int(mask_b_nz.sum()),
            "sum_p_hat_nz": e_nz,
            "frac_of_nz": float(e_nz / max(total_phat_nz, 1e-30)),
            "frac_of_N": float(e_nz / N),
            "max_p_hat_nz": max_ph,
            "max_eff_xhat_over_M": float(math.sqrt(max(0.0, max_ph) / sigma)),
            "min_p_hat_nz": float(p_hat[mask_b_nz].min()) if mask_b_nz.any() else 0.0,
        }
    max_phat_nz = float(p_hat_nz.max())
    max_eff_xhat_over_M = float(math.sqrt(max(0.0, max_phat_nz) / sigma))
    if xhat_abs_over_M is not None:
        assert abs(max_eff_xhat_over_M - float(xhat_abs_over_M[1:].max())) < 1e-10
    # Additive energy proxy: E_add / M^3 = (1/sigma) * sum_u p(u)^2 = (1/(sigma*N)) * sum_xi p_hat(xi)^2
    E_add_over_M3 = float(np.sum(p_phys ** 2) / sigma)
    E_add_nz_over_M3 = float(np.sum(p_hat_nz ** 2) / (sigma * N))
    # 2-pt neighbor shell averages (Hamming weight of min(v, q-v))
    ham_shells = np.sum(V_arr != 0, axis=1)
    linf_shells = np.max(np.minimum(V_arr, q - V_arr), axis=1)
    p_by_linf = {}
    for l_val in range(half + 1):
        mk = linf_shells == l_val
        p_by_linf[f"linf_{l_val}"] = {
            "count": int(mk.sum()),
            "p_mean": float(p_phys[mk].mean()),
            "p_sum": float(p_phys[mk].sum()),
        }

    # 7. Conditional 3-point neighborhood densities (collinear/AP, edge-adjacent, cube-shell, etc.)
    #    Condition on x_0 = 1: s(0, u, v) = E[x_u x_v | x_0 = 1]
    #    Collinear AP3 triples (0, u, -u):
    ap3_vals = np.array([s_phys[i, int(shift_minus[0, i])] for i in range(1, N)], dtype=float)
    ap3_nonedge = ap3_vals[~edge_mask[1:]]
    # Conditional on x_0 = 1 AND x_u = 1 (for p(u) > 1e-6):
    #   Sum over v of s(0, u, v) = sigma * p(u)
    cond_ratio_max = 0.0
    cond_ratio_ap3_mean = 0.0
    valid_ap3 = []
    for i in range(1, N):
        if p_phys[i] > 1e-6 and not edge_mask[i]:
            valid_ap3.append(float(s_phys[i, int(shift_minus[0, i])] / p_phys[i]))
            row_max = float(s_phys[i, [j for j in range(1, N) if j != i]].max() / p_phys[i])
            cond_ratio_max = max(cond_ratio_max, row_max)
    if valid_ap3:
        cond_ratio_ap3_mean = float(np.mean(valid_ap3))

    # Distribution of s(0, u, v) over non-edge triples (u, v, v-u all non-edge)
    valid_3pt = nontriv_mask & (~forbidden_3pt)
    s_valid = s_phys[valid_3pt]
    # Summary of E[x_0 x_u x_v] conditioned on (u, v) being in each (Linf(u), Linf(v), Linf(v-u))
    # For compact output, check exact non-edge triples with 2-pt dist=2 vs dist=3
    linf_vec = np.max(np.minimum(V_arr, q - V_arr), axis=1)
    cond_by_linf = {}
    if half == 3:
        for t_key in ((2, 2, 2), (2, 2, 3), (2, 3, 3), (3, 3, 3)):
            a, b, cc = t_key
            # Match sorted triple (linf(u), linf(v), linf(v-u))
            lu = linf_vec[:, None]
            lv = linf_vec[None, :]
            lw = linf_vec[shift_minus]
            mk = (
                valid_3pt
                & (
                    ((lu == a) & (lv == b) & (lw == cc))
                    | ((lu == a) & (lv == cc) & (lw == b))
                    | ((lu == b) & (lv == a) & (lw == cc))
                    | ((lu == b) & (lv == cc) & (lw == a))
                    | ((lu == cc) & (lv == a) & (lw == b))
                    | ((lu == cc) & (lv == b) & (lw == a))
                )
            )
            vals = s_phys[mk]
            cond_by_linf[f"{a}{b}{cc}"] = {
                "count": int(mk.sum()),
                "mean_s": float(vals.mean()) if vals.size else 0.0,
                "min_s": float(vals.min()) if vals.size else 0.0,
                "max_s": float(vals.max()) if vals.size else 0.0,
                "frac_neg": float((vals < -1e-9).mean()) if vals.size else 0.0,
            }

    # Check 3-point sum rule: sum_v s(0, u, v) == sigma * p(u)
    row_sums = s_phys.sum(axis=1)
    sum_rule_err = float(np.max(np.abs(row_sums - sigma * p_phys)))

    # 8. Package crisp summary
    out = {
        "label": label,
        "q": q,
        "d": d,
        "N": N,
        "sigma": float(sigma),
        "rho": float(sigma ** (1.0 / d)),
        "c": float(cval),
        "Phi": Phi,
        "Psi": Psi,
        "E_edge": E_edge,
        "E_edge_orbit_sum": E_edge_sum,
        "sum_rule_err": sum_rule_err,
        "yyy_check_err": yyy_check_err,
        "p_by_linf": p_by_linf,
        "p_min": float(p_phys.min()),
        "p_max": float(p_phys.max()),
        "p_l2_sq": float(np.sum(p_phys ** 2)),
        "s_l2_sq": float(np.sum(s_phys ** 2)),
        "E_add_over_M3": E_add_over_M3,
        "E_add_nz_over_M3": E_add_nz_over_M3,
        "orbit_profile": orbit_profile,
        "fourier": {
            "max_p_hat_nz": max_phat_nz,
            "min_p_hat_nz": float(p_hat_nz.min()),
            "total_p_hat_nz": total_phat_nz,
            "max_eff_xhat_over_M": max_eff_xhat_over_M,
            "shells": shell_energies,
        },
        "cube_marginals": {
            "Ey": Ey,
            "Ey2": Ey2,
            "Ey3": Ey3,
            "var_y": var_y,
            "skew_y": skew_y,
            "Pr_y0_implied": Pr_y0,
            "y_bool_defect_2": y_bool_def2,
            "y_bool_defect_3": y_bool_def3,
            "H_xyy_00": H_xyy_00,
            "yy_min": yy_min,
            "y_1my_min": y_1my_min,
            "1my_1my_min": y1m_1my_min,
            "Eyy_orbits": Eyy_orbits,
        },
        "forbidden_edge_3pt_defects": {
            "max_abs_forb_all": float(np.max(np.abs(forb_vals))) if forb_vals.size else 0.0,
            "sum_abs_forb_all": float(np.sum(np.abs(forb_vals))) if forb_vals.size else 0.0,
            "min_forb_all": float(forb_vals.min()) if forb_vals.size else 0.0,
            "max_forb_all": float(forb_vals.max()) if forb_vals.size else 0.0,
            "n_forb_nonzero_1e7": int((np.abs(forb_vals) > 1e-7).sum()),
            "max_abs_adj0": float(np.max(np.abs(forb_adj0_vals))) if forb_adj0_vals.size else 0.0,
            "max_abs_adj_uv_only": float(np.max(np.abs(forb_uv_vals))) if forb_uv_vals.size else 0.0,
            "n_adj_uv_nonzero_1e7": int((np.abs(forb_uv_vals) > 1e-7).sum()),
            "worst_adj_uv": find_argmin_uv(-np.abs(s_phys), forb_adj_uv_only, top_k=3),
        },
        "cond_3pt_densities": {
            "ap3_nonedge_mean_s": float(ap3_nonedge.mean()),
            "ap3_nonedge_min_s": float(ap3_nonedge.min()),
            "ap3_nonedge_max_s": float(ap3_nonedge.max()),
            "ap3_mean_s_over_p": cond_ratio_ap3_mean,
            "max_cond_s_over_p": cond_ratio_max,
            "valid_3pt_mean_s": float(s_valid.mean()),
            "valid_3pt_min_s": float(s_valid.min()),
            "valid_3pt_max_s": float(s_valid.max()),
            "valid_3pt_frac_neg": float((s_valid < -1e-9).mean()),
            "by_linf_triple": cond_by_linf,
        },
        "violations_phys_3pt_rlt": {
            "t_ge_0_min_over_c": min_s,
            "t_ge_0_min_prob": worst_viol_s_raw,
            "n_t_neg": n_s_neg,
            "t_le_p_min_over_c": min(min_t_le_p, min_t_le_puv),
            "t_le_p_min_prob": worst_viol_t_le_p_raw,
            "rlt_11x_min_over_c": min_rlt_11x,
            "rlt_11x_min_prob": worst_viol_11x_raw,
            "rlt_111_min_over_c": min_rlt_111,
            "rlt_111_min_prob": worst_viol_111_raw,
            "worst_t_ge_0": find_argmin_uv(s_phys, nontriv_mask, top_k=5),
            "worst_t_le_p": find_argmin_uv(pu_minus_s, nontriv_mask, top_k=5),
            "worst_rlt_11x": find_argmin_uv(rlt_11x, nontriv_mask, top_k=5),
            "worst_rlt_111": find_argmin_uv(rlt_111, nontriv_mask, top_k=5),
        },
        "violations_clq3": {
            "clq3_pos_min_over_c": clq3_pos_min,
            "clq3_pos_min_prob": float(clq3_pos_min * cval),
            "clq3_neg_min_over_c": clq3_neg_min,
            "clq3_neg_min_prob": float(clq3_neg_min * cval),
            "clq3_lo_min_over_c": clq3_lo_min,
            "clq3_lo_min_prob": float(clq3_lo_min * cval),
            "clq3_11y_min_over_c": clq3_11y_min,
            "clq3_11y_min_prob": float(clq3_11y_min * cval),
            "clq3_111y_min_over_c": clq3_111y_min,
            "clq3_111y_min_prob": float(clq3_111y_min * cval),
            "counts": clq3_counts,
            "n_orbits_viol_pos": len(n_clq3_pos_list),
            "n_orbits_viol_neg": len(n_clq3_neg_list),
            "worst": worst_clq3,
        },
        "violations_cube_3pt_rlt": {
            "x0_yy_min_over_c": x0_yy_min,
            "x0_y_1my_min_over_c": x0_y_1my_min,
            "x0_1my_1my_min_over_c": x0_1my_1my_min,
            "y3_000_min_over_c": y3_000_min,
            "y3_000_min_prob": float(y3_000_min * cval),
            "y3_110_min_over_c": y3_110_min,
            "y3_110_min_prob": float(y3_110_min * cval),
            "y3_100_min_over_c": y3_100_min,
            "y3_100_min_prob": float(y3_100_min * cval),
            "y3_111_min_over_c": y3_111_min,
            "y3_111_min_prob": float(y3_111_min * cval),
            "worst_x0_yy": find_argmin_uv(H_xyy, top_k=5),
            "worst_x0_1my_1my": find_argmin_uv(1.0 - P_y0[:, None] - P_y0[None, :] + H_xyy, top_k=5),
            "worst_y3_000": find_argmin_uv(T_yyy, top_k=5),
            "worst_y3_110": find_argmin_uv(Eyy_over_c[:, None] - T_yyy, top_k=5),
            "worst_y3_100": find_argmin_uv(Ey / cval - Eyy_over_c[:, None] - Eyy_over_c[None, :] + T_yyy, top_k=5),
            "worst_y3_111": find_argmin_uv(
                (inv_c - 3.0 * Ey / cval) + Eyy_over_c[:, None] + Eyy_over_c[None, :] + Eyy_over_c[shift_minus] - T_yyy,
                top_k=5,
            ),
        },
    }
    if sdp_block_eigs is not None:
        out["sdp_block_eigs"] = sdp_block_eigs
    return out


def compute_sdp_block_eigs_for_z(z: np.ndarray, data: dict[str, Any]) -> dict[str, Any]:
    """Compute exact eigenvalues of L(x_0), L(1-y_0), AND L(1-x_0) across all B_d blocks."""
    l0_mins, l0_maxs, l0_ranks = [], [], []
    ly_mins, ly_maxs, ly_ranks = [], [], []
    lx_mins, lx_maxs, lx_ranks = [], [], []
    for bd in data["blocks"]:
        m_b = bd["size"]
        v0 = bd["A_m0"] @ z + bd["c_m0"]
        v1 = bd["A_m1"] @ z + bd["c_m1"]
        vx = bd["A_x"] @ z + bd["cx_vec"] - v0  # L(1 - x_0) = X - L(x_0)
        e0 = np.linalg.eigvalsh(w18_run.smat_from_svec_col(v0, m_b))
        e1 = np.linalg.eigvalsh(w18_run.smat_from_svec_col(v1, m_b))
        ex = np.linalg.eigvalsh(w18_run.smat_from_svec_col(vx, m_b))
        l0_mins.append(float(e0[0])); l0_maxs.append(float(e0[-1])); l0_ranks.append(int((e0 > 1e-6).sum()))
        ly_mins.append(float(e1[0])); ly_maxs.append(float(e1[-1])); ly_ranks.append(int((e1 > 1e-6).sum()))
        lx_mins.append(float(ex[0])); lx_maxs.append(float(ex[-1])); lx_ranks.append(int((ex > 1e-6).sum()))
    return {
        "n_blocks": len(data["blocks"]),
        "total_dim": sum(bd["size"] for bd in data["blocks"]),
        "L_x0_min_eig": min(l0_mins),
        "L_x0_max_eig": max(l0_maxs),
        "L_x0_num_rank_1e6": sum(l0_ranks),
        "L_x0_block_ranks": l0_ranks,
        "L_1my0_min_eig": min(ly_mins),
        "L_1my0_max_eig": max(ly_maxs),
        "L_1my0_num_rank_1e6": sum(ly_ranks),
        "L_1my0_block_ranks": ly_ranks,
        "L_1mx0_min_eig": min(lx_mins),
        "L_1mx0_max_eig": max(lx_maxs),
        "L_1mx0_num_rank_1e6": sum(lx_ranks),
        "L_1mx0_block_ranks": lx_ranks,
    }


# ---------------------------------------------------------------------------
# 4. Exact Fourier-Space Cut Rows for Violated Phys 3-pt / clq3 / Cube-3pt RLT
# ---------------------------------------------------------------------------
def build_fourier_cut_row_s(
    u_vec: tuple[int, ...],
    v_vec: tuple[int, ...],
    data: dict[str, Any],
    vid_grid: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Build exact linear row (a_row, c_const) such that:
        s_phys(0, u, v) = a_row @ z + c_const.
    Computed via exact B_d-symmetrized cosine transform:
        s(0, u, v) = (sigma / N^2) sum_{xi1, xi2} cos(2pi (xi1.u + xi2.v)/q) t_hat(xi1, xi2).
    """
    q = data["q"]
    d = data["d"]
    N = data["N"]
    sigma = data["sigma"]
    n_vars = data["n_vars"]
    V_arr = np.asarray(data["info"]["V"], dtype=np.int32)
    # e^{2pi i (xi1.u + xi2.v)/q} = eu[xi1] * ev[xi2]
    u_a = np.asarray(u_vec, dtype=np.int32)
    v_a = np.asarray(v_vec, dtype=np.int32)
    eu = np.exp(2j * np.pi * (V_arr @ u_a) / q)
    ev = np.exp(2j * np.pi * (V_arr @ v_a) / q)
    # Exact outer product real part: Re(eu[i1] * ev[i2]) = cu[i1]cv[i2] - su[i1]sv[i2]
    cu, su = eu.real, eu.imag
    cv, sv = ev.real, ev.imag
    scale = sigma / (N * N)

    # bincount over vid_grid! (SUPER FAST: ~5 ms for 5.76M entries!)
    v_remap = np.where(vid_grid >= 0, vid_grid, np.where(vid_grid == -1, n_vars, n_vars + 1)).ravel()
    w = (np.outer(cu, cv) - np.outer(su, sv)).ravel() * scale
    acc = np.bincount(v_remap, weights=w, minlength=n_vars + 2)
    return acc[:n_vars], float(acc[n_vars]) * sigma


def build_fourier_cut_row_sum_s(
    u_vec: tuple[int, ...],
    v_weights: list[tuple[tuple[int, ...], float]],
    data: dict[str, Any],
    vid_grid: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Exact row for sum_k w_k * s_phys(0, u_vec, v_k) = a_row @ z + c_const."""
    q = data["q"]
    N = data["N"]
    sigma = data["sigma"]
    n_vars = data["n_vars"]
    V_arr = np.asarray(data["info"]["V"], dtype=np.int32)
    eu = np.exp(2j * np.pi * (V_arr @ np.asarray(u_vec, dtype=np.int32)) / q)
    ev_sum = np.zeros(N, dtype=np.complex128)
    for v_k, wt in v_weights:
        ev_sum += wt * np.exp(2j * np.pi * (V_arr @ np.asarray(v_k, dtype=np.int32)) / q)
    scale = sigma / (N * N)
    v_remap = np.where(vid_grid >= 0, vid_grid, np.where(vid_grid == -1, n_vars, n_vars + 1)).ravel()
    w = (np.outer(eu.real, ev_sum.real) - np.outer(eu.imag, ev_sum.imag)).ravel() * scale
    acc = np.bincount(v_remap, weights=w, minlength=n_vars + 2)
    return acc[:n_vars], float(acc[n_vars]) * sigma


def build_fourier_cut_row_yyy(
    u_vec: tuple[int, ...],
    v_vec: tuple[int, ...],
    data: dict[str, Any],
    vid_grid: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Exact row for E[y_0 y_u y_v] / c = a_row @ z + c_const!
    Uses exact cube Fourier filter:
        f_cube(xi) = prod_j (1 + exp(-2pi i xi_j / q))   (since y_v = sum_{s in {0,1}^d} x_{v-s})
        E[y_0 y_u y_v] / c = (sigma / N^2) sum_{xi1, xi2} f_cube(-xi1-xi2) f_cube(xi1) f_cube(xi2)
                                           * e^{2pi i (xi1.u + xi2.v)/q} t_hat(xi1, xi2)!
    Let's verify sign:
        y_a = sum_{s in {0,1}^d} x_{a - s} => y_hat(xi) = x_hat(xi) * prod_j (1 + e^{-2pi i xi_j/q})!
        Wait: x_{a-s} -> sum_a x_{a-s} e^{-2pi i xi.a/q} = e^{-2pi i xi.s/q} x_hat(xi).
        So f_cube(xi) = prod_j (1 + e^{-2pi i xi_j/q}).
        And E[y_0 y_u y_v]/c = (1/N^2 sigma) sum_{xi1,xi2} y_hat(-xi1-xi2) y_hat(xi1) y_hat(xi2) e^{2pi i (xi1.u+xi2.v)/q}!
        Since (-xi1-xi2) + xi1 + xi2 = 0, the phase factor is purely real-cos? No, f_cube(-xi1-xi2)f_cube(xi1)f_cube(xi2) =
            prod_j [ (1+e^{i(a+b)}) (1+e^{-ia}) (1+e^{-ib}) ] = prod_j [ 8 cos((a+b)/2) cos(a/2) cos(b/2) ]!
        EXACTLY REAL (phases cancel identically)! Let's double check against T_yyy!
    """
    q = data["q"]
    d = data["d"]
    N = data["N"]
    sigma = data["sigma"]
    n_vars = data["n_vars"]
    V_arr = np.asarray(data["info"]["V"], dtype=np.int32)
    # 1D exact multiplier g(x1, x2) = 8 cos(pi (x1+x2)/q) cos(pi x1/q) cos(pi x2/q)
    # Wait: check e^{i(t1+t2)} e^{-it1} e^{-it2} = 1!
    #   (1 + e^{i(a+b)}) = 2 cos((a+b)/2) e^{i(a+b)/2}
    #   (1 + e^{-ia})    = 2 cos(a/2) e^{-ia/2}
    #   (1 + e^{-ib})    = 2 cos(b/2) e^{-ib/2}
    #   Product = 8 cos((a+b)/2) cos(a/2) cos(b/2) with ZERO phase!
    #   Note: cos((a+b)/2) uses raw a = 2pi x1 / q in [0, 2pi), so (a+b)/2 = pi (x1+x2) / q!
    #   Check: if x1 + x2 >= q, pi (x1+x2)/q differs from pi ((x1+x2)%q)/q by pi (sign flip!).
    #   So we MUST use the exact complex formula (1 + e^{+i 2pi (x1+x2)/q})(1 + e^{-i 2pi x1/q})(1 + e^{-i 2pi x2/q})!
    angles_1d = 2.0 * math.pi * np.arange(q) / q
    f1 = 1.0 + np.exp(-1j * angles_1d)
    f1_conj = np.conj(f1)
    # 1D real symmetric kernel (q, q)
    idx = np.arange(q)
    K1 = np.real(f1_conj[(idx[:, None] + idx[None, :]) % q] * f1[:, None] * f1[None, :])
    # Verify K1 is purely real (imag ~ 0)
    # Tensor product K(xi1, xi2) = prod_j K1[xi1_j, xi2_j]
    K_mat = np.ones((N, N), dtype=float)
    for j in range(d):
        K_mat *= K1[V_arr[:, j][:, None], V_arr[:, j][None, :]]
    eu = np.exp(2j * np.pi * (V_arr @ np.asarray(u_vec, dtype=np.int32)) / q)
    ev = np.exp(2j * np.pi * (V_arr @ np.asarray(v_vec, dtype=np.int32)) / q)
    phase_re = np.outer(eu.real, ev.real) - np.outer(eu.imag, ev.imag)
    scale = sigma / (N * N)
    v_remap = np.where(vid_grid >= 0, vid_grid, np.where(vid_grid == -1, n_vars, n_vars + 1)).ravel()
    w = (K_mat * phase_re).ravel() * scale
    acc = np.bincount(v_remap, weights=w, minlength=n_vars + 2)
    return acc[:n_vars], float(acc[n_vars]) * sigma


# ---------------------------------------------------------------------------
# 5. Witnesses Loader + Exact Zero-Conflict Verification
# ---------------------------------------------------------------------------
def load_witnesses() -> dict[str, tuple[int, int, list[tuple[int, ...]]]]:
    with open(M108_PATH, "r", encoding="utf-8") as f:
        pts108 = [tuple(map(int, line.split())) for line in f if line.strip()]
    with open(M103_JSON_PATH, "r", encoding="utf-8") as f:
        dw = json.load(f)
    pts103 = [tuple(int(x) for x in p) for p in dw["M103_grown_min_max"]]
    pts108_rig = [tuple(int(x) for x in p) for p in dw["M108_rigidity_min_max"]]
    pts_c5 = cs.c5_nonlinear_keyed_flat_4d()

    for name, q, pts in (
        ("M108", 7, pts108),
        ("M103", 7, pts103),
        ("M108_rig", 7, pts108_rig),
        ("C5_4_kf", 5, pts_c5),
    ):
        arr = np.asarray(pts, dtype=np.int32)
        diff = (arr[:, None, :] - arr[None, :, :]) % q
        dist = np.minimum(diff, q - diff)
        adj = np.all(dist <= 1, axis=2)
        np.fill_diagonal(adj, False)
        n_conf = int(adj.sum() // 2)
        assert n_conf == 0, f"{name} has {n_conf} conflicts!"
        assert len(set(pts)) == len(pts), f"{name} has duplicate vertices!"

    return {
        "M108": (7, 4, pts108),
        "M103": (7, 4, pts103),
        "M108_rig": (7, 4, pts108_rig),
        "C5_4_kf": (5, 4, pts_c5),
    }


def make_cutting_plane_batch(
    z: np.ndarray,
    data: dict[str, Any],
    vid_grid: np.ndarray,
    p_phys: np.ndarray,
    s_phys: np.ndarray,
    max_per_family: int = 80,
    tol_viol: float = 1e-4,
) -> tuple[list[np.ndarray], list[float], list[str], dict[str, int]]:
    """Select the most-violated physical 3-pt RLT, clq3, and cube-3pt (y) RLT
    inequalities from the current pseudo-moment `z` and return exact linear rows
    A_row @ z <= b_rhs in Fourier coordinates!
    """
    q = data["q"]
    d = data["d"]
    N = data["N"]
    sigma = data["sigma"]
    cval = sigma / N
    inv_c = 1.0 / cval
    lin = data["lin"]
    P_inv = lin["P_inv"]
    p_inv_const = lin["p_inv_const"]
    V = data["info"]["V"]
    V_arr = np.asarray(V, dtype=np.int32)
    orb2_id = data["info"]["orb2_id"]
    half = data["info"]["half"]
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    cube_idx, neg_cube_idx, _ = build_cube_indices(q, d)
    shift_minus = np.zeros((N, N), dtype=np.int32)
    shift_plus = np.zeros((N, N), dtype=np.int32)
    for j in range(d):
        vj = V_arr[:, j]
        pw = int(pows[j])
        shift_minus += ((vj[:, None] - vj[None, :]) % q) * pw
        shift_plus += ((vj[:, None] + vj[None, :]) % q) * pw

    def get_o2(idx: int) -> int:
        v = V[idx]
        return orb2_id[tuple(sorted(x if x <= half else q - x for x in v))]

    # Helper for P_row[v] = row giving p_phys(v)
    def p_row(idx: int) -> tuple[np.ndarray, float]:
        io = get_o2(idx)
        return P_inv[io], float(p_inv_const[io])

    # Helper for P_y0_row[w] = row giving E[x_0 y_w] / c = sum_{a in neg_cube_idx} p_phys(w + a)
    def py0_row(w_idx: int) -> tuple[np.ndarray, float]:
        r = np.zeros(data["n_vars"], dtype=float)
        c0 = 0.0
        for a in neg_cube_idx:
            ri, ci = p_row(int(shift_plus[w_idx, a]))
            r += ri
            c0 += ci
        return r, c0

    # Helper for Eyy_row[u] = row giving E[y_0 y_u] / c = sum_{s,t in neg_cube_idx} p_phys(u + s - t)
    diff_counts: dict[int, int] = defaultdict(int)
    for s in neg_cube_idx:
        for t in neg_cube_idx:
            diff_counts[int(shift_minus[t, s])] += 1

    def eyy_row(u_idx: int) -> tuple[np.ndarray, float]:
        r = np.zeros(data["n_vars"], dtype=float)
        c0 = 0.0
        for di, wt in diff_counts.items():
            ri, ci = p_row(int(shift_plus[u_idx, di]))
            r += wt * ri
            c0 += wt * ci
        return r, c0

    Ey_over_c = float(2 ** d)

    # Deduplicate by canonical S_3 x B_d physical pair signature
    def canon_phys_pair(u_idx: int, v_idx: int) -> tuple[int, int, int]:
        w_idx = int(shift_minus[v_idx, u_idx])
        return tuple(sorted((get_o2(u_idx), get_o2(v_idx), get_o2(w_idx))))

    A_rows: list[np.ndarray] = []
    b_rows: list[float] = []
    tags: list[str] = []
    counts = defaultdict(int)

    # 1. t_ge_0: s(0, u, v) >= 0  <=>  -a_s @ z <= c_s
    nontriv = np.ones((N, N), dtype=bool)
    nontriv[0, :] = False; nontriv[:, 0] = False; np.fill_diagonal(nontriv, False)
    seen_s = set()
    cand_s = np.argwhere((s_phys < -tol_viol) & nontriv)
    if len(cand_s) > 0:
        order = np.argsort(s_phys[cand_s[:, 0], cand_s[:, 1]])
        for k in order:
            u_i, v_i = int(cand_s[k, 0]), int(cand_s[k, 1])
            sig = canon_phys_pair(u_i, v_i)
            if sig in seen_s:
                continue
            seen_s.add(sig)
            a_s, c_s = build_fourier_cut_row_s(V[u_i], V[v_i], data, vid_grid)
            # sanity check
            assert abs(float(a_s @ z + c_s) - float(s_phys[u_i, v_i])) < 1e-6
            A_rows.append(-a_s)
            b_rows.append(c_s)
            tags.append("t_ge_0")
            counts["t_ge_0"] += 1
            if counts["t_ge_0"] >= max_per_family:
                break

    # 2. rlt_11x: 1 - p(v) - p(v-u) + s(0,u,v) >= 0  <=>  a_pv + a_pvu - a_s <= 1 - c_pv - c_pvu + c_s
    rlt_11x = 1.0 - p_phys[None, :] - p_phys[shift_minus] + s_phys
    seen_11x = set()
    cand_11x = np.argwhere((rlt_11x < -tol_viol) & nontriv)
    if len(cand_11x) > 0:
        order = np.argsort(rlt_11x[cand_11x[:, 0], cand_11x[:, 1]])
        for k in order:
            u_i, v_i = int(cand_11x[k, 0]), int(cand_11x[k, 1])
            w_i = int(shift_minus[v_i, u_i])
            sig = (get_o2(u_i), tuple(sorted((get_o2(v_i), get_o2(w_i)))))
            if sig in seen_11x:
                continue
            seen_11x.add(sig)
            a_s, c_s = build_fourier_cut_row_s(V[u_i], V[v_i], data, vid_grid)
            a_pv, c_pv = p_row(v_i)
            a_pw, c_pw = p_row(w_i)
            A_rows.append(a_pv + a_pw - a_s)
            b_rows.append(1.0 - c_pv - c_pw + c_s)
            tags.append("rlt_11x")
            counts["rlt_11x"] += 1
            if counts["rlt_11x"] >= max_per_family:
                break

    # 3. t_le_p: p(u) - s(0,u,v) >= 0  <=>  a_s - a_pu <= c_pu - c_s
    pu_minus_s = p_phys[:, None] - s_phys
    seen_tp = set()
    cand_tp = np.argwhere((pu_minus_s < -tol_viol) & nontriv)
    if len(cand_tp) > 0:
        order = np.argsort(pu_minus_s[cand_tp[:, 0], cand_tp[:, 1]])
        for k in order:
            u_i, v_i = int(cand_tp[k, 0]), int(cand_tp[k, 1])
            w_i = int(shift_minus[v_i, u_i])
            sig = (get_o2(u_i), tuple(sorted((get_o2(v_i), get_o2(w_i)))))
            if sig in seen_tp:
                continue
            seen_tp.add(sig)
            a_s, c_s = build_fourier_cut_row_s(V[u_i], V[v_i], data, vid_grid)
            a_pu, c_pu = p_row(u_i)
            A_rows.append(a_s - a_pu)
            b_rows.append(c_pu - c_s)
            tags.append("t_le_p")
            counts["t_le_p"] += 1
            if counts["t_le_p"] >= max_per_family:
                break

    # 4. clq3_pos & clq3_neg & clq3_lo (over 35 orbit reps v and all cliques w)
    orb_map: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for i, v in enumerate(V):
        orb_map[tuple(sorted(min(x, q - x) for x in v))].append(i)
    orb_reps = [orb_map[o][0] for o in sorted(orb_map.keys())]
    P_y0 = p_phys[shift_plus[:, neg_cube_idx]].sum(axis=1)

    cands_pos, cands_neg, cands_lo = [], [], []
    for v_i in orb_reps:
        Sy = s_phys[v_i, shift_plus[:, neg_cube_idx]].sum(axis=1)
        Py = P_y0[shift_minus[:, v_i]]
        pv = float(p_phys[v_i])
        r_pos = pv - Sy
        r_neg = (1.0 - pv) - (Py - Sy)
        r_lo = Sy
        if r_pos.min() < -tol_viol:
            for w_i in np.argsort(r_pos)[:10]:
                if r_pos[w_i] < -tol_viol:
                    cands_pos.append((float(r_pos[w_i]), v_i, int(w_i)))
        if r_neg.min() < -tol_viol:
            for w_i in np.argsort(r_neg)[:10]:
                if r_neg[w_i] < -tol_viol:
                    cands_neg.append((float(r_neg[w_i]), v_i, int(w_i)))
        if r_lo.min() < -tol_viol:
            for w_i in np.argsort(r_lo)[:10]:
                if r_lo[w_i] < -tol_viol:
                    cands_lo.append((float(r_lo[w_i]), v_i, int(w_i)))

    for name, cands in (("clq3_pos", cands_pos), ("clq3_neg", cands_neg), ("clq3_lo", cands_lo)):
        cands.sort(key=lambda t: t[0])
        seen_c = set()
        for val, v_i, w_i in cands:
            key = (v_i, tuple(sorted(get_o2(int(shift_plus[w_i, a])) for a in neg_cube_idx)))
            if key in seen_c:
                continue
            seen_c.add(key)
            vw = [(V[int(shift_plus[w_i, a])], 1.0) for a in neg_cube_idx]
            a_sy, c_sy = build_fourier_cut_row_sum_s(V[v_i], vw, data, vid_grid)
            a_pv, c_pv = p_row(v_i)
            if name == "clq3_pos":
                # p(v) - Sy >= 0  <=>  a_sy - a_pv <= c_pv - c_sy
                A_rows.append(a_sy - a_pv)
                b_rows.append(c_pv - c_sy)
            elif name == "clq3_neg":
                # (1 - p(v)) - (Py - Sy) >= 0  <=>  a_py - a_sy - a_pv <= 1 - c_pv - c_py + c_sy
                a_py, c_py = py0_row(int(shift_minus[w_i, v_i]))
                A_rows.append(a_py - a_sy - a_pv)
                b_rows.append(1.0 - c_pv - c_py + c_sy)
            else:
                # Sy >= 0  <=>  -a_sy <= c_sy
                A_rows.append(-a_sy)
                b_rows.append(c_sy)
            tags.append(name)
            counts[name] += 1
            if counts[name] >= max_per_family:
                break

    # 5. Cube 3-pt RLT (y_0 y_u y_v >= 0, y_0 y_u (1-y_v) >= 0, y_0 (1-y_u)(1-y_v) >= 0)
    def cube_sum_2d(arr: np.ndarray, first: bool) -> np.ndarray:
        A = arr.reshape((q,) * (2 * d))
        rng = range(d) if first else range(d, 2 * d)
        for ax in rng:
            A = A + np.roll(A, shift=1, axis=ax)
        return A.reshape((N, N))

    H_xyy = cube_sum_2d(cube_sum_2d(s_phys, True), False)
    H_t = H_xyy.reshape((q,) * (2 * d))
    for ax in range(d):
        H_t = H_t + np.roll(H_t, shift=-1, axis=(ax, ax + d))
    T_yyy = H_t.reshape((N, N))
    Eyy_over_c = (p_phys[shift_plus[:, list(diff_counts.keys())]] * np.array(list(diff_counts.values()), dtype=float)[None, :]).sum(axis=1)

    for name, mat in (
        ("y3_000", T_yyy),
        ("y3_110", Eyy_over_c[:, None] - T_yyy),
        ("y3_100", Ey_over_c - Eyy_over_c[:, None] - Eyy_over_c[None, :] + T_yyy),
        ("y3_111", (inv_c - 3.0 * Ey_over_c) + Eyy_over_c[:, None] + Eyy_over_c[None, :] + Eyy_over_c[shift_minus] - T_yyy),
    ):
        cand = np.argwhere(mat < -tol_viol)
        if len(cand) == 0:
            continue
        order = np.argsort(mat[cand[:, 0], cand[:, 1]])
        seen_y = set()
        for k in order:
            u_i, v_i = int(cand[k, 0]), int(cand[k, 1])
            sig = canon_phys_pair(u_i, v_i)
            if sig in seen_y:
                continue
            seen_y.add(sig)
            a_ty, c_ty = build_fourier_cut_row_yyy(V[u_i], V[v_i], data, vid_grid)
            assert abs(float(a_ty @ z + c_ty) - float(T_yyy[u_i, v_i])) < 1e-5, (
                f"yyy cut mismatch: {float(a_ty @ z + c_ty)} vs {float(T_yyy[u_i, v_i])}"
            )
            if name == "y3_000":
                A_rows.append(-a_ty)
                b_rows.append(c_ty)
            elif name == "y3_110":
                a_eu, c_eu = eyy_row(u_i)
                A_rows.append(a_ty - a_eu)
                b_rows.append(c_eu - c_ty)
            elif name == "y3_100":
                a_eu, c_eu = eyy_row(u_i)
                a_ev, c_ev = eyy_row(v_i)
                A_rows.append(a_eu + a_ev - a_ty)
                b_rows.append(Ey_over_c - c_eu - c_ev + c_ty)
            else:
                a_eu, c_eu = eyy_row(u_i)
                a_ev, c_ev = eyy_row(v_i)
                a_ew, c_ew = eyy_row(int(shift_minus[v_i, u_i]))
                A_rows.append(a_ty - a_eu - a_ev - a_ew)
                b_rows.append((inv_c - 3.0 * Ey_over_c) + c_eu + c_ev + c_ew - c_ty)
            tags.append(name)
            counts[name] += 1
            if counts[name] >= max_per_family:
                break

    # 5b. x0_y1my & x0_1my1my (exact E[x_0 y_u (1-y_v)] / c >= 0 and E[x_0 (1-y_u)(1-y_v)] / c >= 0)
    def build_fourier_cut_row_xyy(u_vec: tuple[int, ...], v_vec: tuple[int, ...]) -> tuple[np.ndarray, float]:
        angles_1d = 2.0 * math.pi * np.arange(q) / q
        f1 = 1.0 + np.exp(-1j * angles_1d)
        K_u = np.ones(N, dtype=np.complex128)
        K_v = np.ones(N, dtype=np.complex128)
        for j in range(d):
            K_u *= f1[V_arr[:, j]]
            K_v *= f1[V_arr[:, j]]
        eu = K_u * np.exp(2j * np.pi * (V_arr @ np.asarray(u_vec, dtype=np.int32)) / q)
        ev = K_v * np.exp(2j * np.pi * (V_arr @ np.asarray(v_vec, dtype=np.int32)) / q)
        scale = sigma / (N * N)
        v_remap = np.where(vid_grid >= 0, vid_grid, np.where(vid_grid == -1, data["n_vars"], data["n_vars"] + 1)).ravel()
        w = (np.outer(eu.real, ev.real) - np.outer(eu.imag, ev.imag)).ravel() * scale
        acc = np.bincount(v_remap, weights=w, minlength=data["n_vars"] + 2)
        return acc[: data["n_vars"]], float(acc[data["n_vars"]]) * sigma

    for name, mat in (
        ("x0_y1my", P_y0[:, None] - H_xyy),
        ("x0_1my1my", 1.0 - P_y0[:, None] - P_y0[None, :] + H_xyy),
    ):
        cand = np.argwhere(mat < -tol_viol)
        if len(cand) == 0:
            continue
        order = np.argsort(mat[cand[:, 0], cand[:, 1]])
        seen_xy = set()
        for k in order:
            u_i, v_i = int(cand[k, 0]), int(cand[k, 1])
            sig = (get_o2(u_i), get_o2(v_i), get_o2(int(shift_minus[v_i, u_i])))
            if sig in seen_xy:
                continue
            seen_xy.add(sig)
            a_h, c_h = build_fourier_cut_row_xyy(V[u_i], V[v_i])
            assert abs(float(a_h @ z + c_h) - float(H_xyy[u_i, v_i])) < 1e-5, (
                f"xyy cut mismatch: {float(a_h @ z + c_h)} vs {float(H_xyy[u_i, v_i])}"
            )
            if name == "x0_y1my":
                # P_y0[u] - H_xyy[u, v] >= 0  <=>  a_h - a_pu <= c_pu - c_h
                a_pu, c_pu = py0_row(u_i)
                A_rows.append(a_h - a_pu)
                b_rows.append(c_pu - c_h)
            else:
                # 1 - P_y0[u] - P_y0[v] + H_xyy[u, v] >= 0  <=>  a_pu + a_pv - a_h <= 1 - c_pu - c_pv + c_h
                a_pu, c_pu = py0_row(u_i)
                a_pv, c_pv = py0_row(v_i)
                A_rows.append(a_pu + a_pv - a_h)
                b_rows.append(1.0 - c_pu - c_pv + c_h)
            tags.append(name)
            counts[name] += 1
            if counts[name] >= max_per_family:
                break

    return A_rows, b_rows, tags, dict(counts)


# ---------------------------------------------------------------------------
# 6. Quick Self-Test & Validation Phase
# ---------------------------------------------------------------------------
def run_quick_selftest() -> dict[str, Any]:
    print("=== QUICK SELFTEST: Ruiz congruence, 2d-FFT, cut rows, real-code embedding ===", flush=True)
    theta7 = ts.vartheta_cycle(7)
    # 1. Test d=2 Ruiz congruence vs plain CLARABEL on C_7^2(vartheta) and C_7^2(3.30)
    d2_checks = {}
    for rho, eff, tag in ((theta7, True, "C7_d2_th"), (3.30, False, "C7_d2_3p30")):
        d2 = w18_run.build_fast_terwilliger_data(7, 2, rho, eff_only=eff, use_clique_localizer=True)
        r_plain = solve_clarabel_ruiz(d2, "min_E_edge", ruiz_iters=0, equilibrate_internal=True)
        r_ruiz = solve_clarabel_ruiz(d2, "min_E_edge", ruiz_iters=10, equilibrate_internal=True)
        r_ruiz_noeq = solve_clarabel_ruiz(d2, "min_E_edge", ruiz_iters=10, equilibrate_internal=False)
        diff = abs(r_plain["E_edge"] - r_ruiz["E_edge"])
        print(
            f"  {tag}: plain={r_plain['E_edge']:.8f} ({r_plain['iterations']}it, eq={r_plain['max_eq_residual']:.1e}) | "
            f"ruiz10+eq={r_ruiz['E_edge']:.8f} ({r_ruiz['iterations']}it, eq={r_ruiz['max_eq_residual']:.1e}) | "
            f"ruiz10_noeq={r_ruiz_noeq['E_edge']:.8f} ({r_ruiz_noeq['iterations']}it, eq={r_ruiz_noeq['max_eq_residual']:.1e}) | diff={diff:.2e}",
            flush=True,
        )
        assert diff < 1e-7

        # Verify 2d-FFT + yyy cut row formula on the solution!
        vg, phv = build_fourier_triple_vid_map(d2)
        p_phys, s_phys, p_hat = z_to_physical_moments(r_ruiz["x"], d2, vg, phv)
        # Check p_phys matches lin['P_inv'] @ x + p_inv_const
        rep0 = [d2["info"]["v_to_idx"][d2["info"]["orb2_reps"][o]] for o in d2["info"]["orb2_list"]]
        p_err = float(np.max(np.abs(p_phys[rep0] - r_ruiz["p_phys"])))
        assert p_err < 1e-10, f"p_phys mismatch {p_err}"
        an = analyze_moments_forensic(tag, 7, 2, d2["sigma"], p_phys, s_phys, p_hat)
        # Verify cut row formula for s and yyy!
        A_c, b_c, tg_c, cnt_c = make_cutting_plane_batch(r_ruiz["x"], d2, vg, p_phys, s_phys, max_per_family=20)
        print(
            f"    p_err={p_err:.1e} sum_err={an['sum_rule_err']:.1e} yyy_err={an['yyy_check_err']:.1e} | "
            f"min_s={an['violations_phys_3pt_rlt']['t_ge_0_min_over_c']:.4f} "
            f"clq3_pos={an['violations_clq3']['clq3_pos_min_over_c']:.4f} "
            f"y3_000={an['violations_cube_3pt_rlt']['y3_000_min_over_c']:.4f} | cuts={cnt_c}",
            flush=True,
        )
        if A_c:
            r_cut = solve_clarabel_ruiz(d2, "min_E_edge", extra_A_ub=np.asarray(A_c), extra_b_ub=np.asarray(b_c), ruiz_iters=10)
            print(
                f"    +cuts ({len(A_c)} rows): minE {r_ruiz['E_edge']:.6f} -> {r_cut['E_edge']:.6f} "
                f"(status={r_cut['status']}, gap={r_cut['duality_gap']:.1e}, deig={r_cut['min_dual_eig']:.1e})",
                flush=True,
            )
            assert r_cut["E_edge"] >= r_ruiz["E_edge"] - 1e-7
        d2_checks[tag] = {"minE_ruiz": r_ruiz["E_edge"], "p_err": p_err, "cuts": cnt_c}

    # 2. Verify witness loading and physical forensic sanity (ALL violations MUST be >= -1e-9!)
    wits = load_witnesses()
    wit_checks = {}
    for name, (q, d, pts) in wits.items():
        if name == "M108_rig":
            continue
        t0 = time.perf_counter()
        p_p, s_p, p_h, xhm = physical_s_from_code(pts, q, d)
        an = analyze_moments_forensic(name, q, d, float(len(pts)), p_p, s_p, p_h, xhat_abs_over_M=xhm)
        dt = time.perf_counter() - t0
        v3 = an["violations_phys_3pt_rlt"]
        vc = an["violations_clq3"]
        vy = an["violations_cube_3pt_rlt"]
        print(
            f"  Witness {name} (M={len(pts)}, q={q}, d={d}) [{dt:.2f}s]: "
            f"Phi={an['Phi']:.6f} E={an['E_edge']:.6f} sum_err={an['sum_rule_err']:.1e} "
            f"y_def2={an['cube_marginals']['y_bool_defect_2']:.1e} y_def3={an['cube_marginals']['y_bool_defect_3']:.1e} | "
            f"min_s={v3['t_ge_0_min_over_c']:.1e} clq3_pos={vc['clq3_pos_min_over_c']:.1e} "
            f"clq3_neg={vc['clq3_neg_min_over_c']:.1e} y3_min={min(vy['y3_000_min_over_c'], vy['y3_110_min_over_c'], vy['y3_100_min_over_c'], vy['y3_111_min_over_c']):.1e} "
            f"max|xhat|/M={an['fourier']['max_eff_xhat_over_M']:.6f}",
            flush=True,
        )
        assert v3["t_ge_0_min_over_c"] >= -1e-9
        assert v3["t_le_p_min_over_c"] >= -1e-9
        assert v3["rlt_11x_min_over_c"] >= -1e-9
        assert v3["rlt_111_min_over_c"] >= -1e-9
        assert vc["clq3_pos_min_over_c"] >= -1e-9
        assert vc["clq3_neg_min_over_c"] >= -1e-9
        assert vc["clq3_lo_min_over_c"] >= -1e-9
        assert vy["y3_000_min_over_c"] >= -1e-9
        assert vy["y3_110_min_over_c"] >= -1e-9
        assert vy["y3_100_min_over_c"] >= -1e-9
        assert vy["y3_111_min_over_c"] >= -1e-9
        assert abs(an["cube_marginals"]["y_bool_defect_2"]) < 1e-10
        assert abs(an["cube_marginals"]["y_bool_defect_3"]) < 1e-10
        wit_checks[name] = "PASS"

    print("ALL QUICK SELFTESTS PASSED!", flush=True)
    return {"d2_checks": d2_checks, "wit_checks": wit_checks}


# ---------------------------------------------------------------------------
# 7. Main Tasks A3 + A4 + Cutting-Plane Tightening
# ---------------------------------------------------------------------------
def strip_arrays(d: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in d.items() if k not in ("x", "p_phys")}


def run_full_pipeline(
    do_a3_th: bool = True,
    do_a3_330: bool = True,
    do_a4: bool = True,
    do_cut: bool = True,
    ruiz_iters: int = 10,
    cut_rounds: int = 2,
    cut_max_per_fam: int = 60,
) -> dict[str, Any]:
    t_global = time.perf_counter()
    theta7 = ts.vartheta_cycle(7)
    results: dict[str, Any] = {}
    if RESULTS_PATH.exists():
        with open(RESULTS_PATH, "r", encoding="utf-8") as f:
            try:
                results = json.load(f)
            except json.JSONDecodeError:
                results = {}

    cached: dict[str, np.ndarray] = {}
    if CACHE_PATH.exists():
        with np.load(CACHE_PATH) as zf:
            for k in zf.files:
                cached[k] = zf[k].copy()

    # ----- Task A3a: P_4(vartheta), cl=True -----
    if do_a3_th:
        print("\n=== TASK A3a: Building P_4(vartheta) cl=True (eff=True) ===", flush=True)
        d4_th = w18_run.build_fast_terwilliger_data(7, 4, theta7, eff_only=True, use_clique_localizer=True, verbose=True)
        print(f"  Built P_4(vartheta) in {d4_th['build_time_s']:.2f}s (vars={d4_th['n_vars']}, blocks={len(d4_th['blocks'])})", flush=True)

        print("  Solving P_4(vartheta) cl=True max_Phi (CLARABEL + Ruiz-10)...", flush=True)
        r_th_phi = solve_clarabel_ruiz(d4_th, "max_Phi", ruiz_iters=ruiz_iters, tol=1e-9, max_iter=200)
        print(
            f"  [DONE] max_Phi(th) = {r_th_phi['Phi']:.10f} | E={r_th_phi['E_edge']:.10f} | "
            f"status={r_th_phi['status']} ({r_th_phi['iterations']}it, {r_th_phi['solve_time_s']:.1f}s) | "
            f"deig={r_th_phi['min_dual_eig']:.2e} eq={r_th_phi['max_eq_residual']:.2e} gap={r_th_phi['duality_gap']:.2e}",
            flush=True,
        )

        print("  Solving P_4(vartheta) cl=True min_E_edge (CLARABEL + Ruiz-10)...", flush=True)
        r_th_e = solve_clarabel_ruiz(d4_th, "min_E_edge", ruiz_iters=ruiz_iters, tol=1e-9, max_iter=200)
        print(
            f"  [DONE] min_E_edge(th) = {r_th_e['E_edge']:.10f} | Phi={r_th_e['Phi']:.10f} | "
            f"status={r_th_e['status']} ({r_th_e['iterations']}it, {r_th_e['solve_time_s']:.1f}s) | "
            f"deig={r_th_e['min_dual_eig']:.2e} eq={r_th_e['max_eq_residual']:.2e} gap={r_th_e['duality_gap']:.2e}",
            flush=True,
        )

        cached["z_th_maxPhi"] = r_th_phi["x"]
        cached["z_th_minE"] = r_th_e["x"]
        np.savez_compressed(CACHE_PATH, **cached)

        results["task_A3_vartheta"] = {
            "n_vars": d4_th["n_vars"],
            "n_p_vars": d4_th["n_p_vars"],
            "n_t_vars": d4_th["n_t_vars"],
            "n_blocks": len(d4_th["blocks"]),
            "block_sizes": [b["size"] for b in d4_th["blocks"]],
            "sum_svec": sum(b["n_svec"] for b in d4_th["blocks"]),
            "build_time_s": d4_th["build_time_s"],
            "max_Phi": strip_arrays(r_th_phi),
            "min_E_edge": strip_arrays(r_th_e),
            "matches_w18_max_Phi_diff": abs(r_th_phi["Phi"] - 0.9418443019),
            "matches_w18_min_E_diff": abs(r_th_e["E_edge"] - 0.0422701089),
        }
        with open(RESULTS_PATH, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2)

    # ----- Task A3b: P_4(3.30), cl=True -----
    d4_330 = None
    if do_a3_330 or do_a4 or do_cut:
        print("\n=== Building P_4(3.30) cl=True (eff=False) ===", flush=True)
        d4_330 = w18_run.build_fast_terwilliger_data(7, 4, 3.30, eff_only=False, use_clique_localizer=True, verbose=True)
        print(f"  Built P_4(3.30) in {d4_330['build_time_s']:.2f}s (vars={d4_330['n_vars']}, blocks={len(d4_330['blocks'])})", flush=True)

    if do_a3_330:
        assert d4_330 is not None
        print("  Solving P_4(3.30) cl=True max_Phi (CLARABEL + Ruiz-10)...", flush=True)
        r_330_phi = solve_clarabel_ruiz(d4_330, "max_Phi", ruiz_iters=ruiz_iters, tol=1e-9, max_iter=200)
        print(
            f"  [DONE] max_Phi(3.30) = {r_330_phi['Phi']:.10f} | E={r_330_phi['E_edge']:.10f} | "
            f"status={r_330_phi['status']} ({r_330_phi['iterations']}it, {r_330_phi['solve_time_s']:.1f}s) | "
            f"deig={r_330_phi['min_dual_eig']:.2e} eq={r_330_phi['max_eq_residual']:.2e} gap={r_330_phi['duality_gap']:.2e}",
            flush=True,
        )
        cached["z_330_maxPhi"] = r_330_phi["x"]
        np.savez_compressed(CACHE_PATH, **cached)

        print("  Solving P_4(3.30) cl=True min_E_edge (CLARABEL + Ruiz-10)...", flush=True)
        r_330_e = solve_clarabel_ruiz(d4_330, "min_E_edge", ruiz_iters=ruiz_iters, tol=1e-9, max_iter=200)
        print(
            f"  [DONE] min_E_edge(3.30) = {r_330_e['E_edge']:.10f} | Phi={r_330_e['Phi']:.10f} | "
            f"status={r_330_e['status']} ({r_330_e['iterations']}it, {r_330_e['solve_time_s']:.1f}s) | "
            f"deig={r_330_e['min_dual_eig']:.2e} eq={r_330_e['max_eq_residual']:.2e} gap={r_330_e['duality_gap']:.2e}",
            flush=True,
        )
        cached["z_330_minE"] = r_330_e["x"]
        np.savez_compressed(CACHE_PATH, **cached)

        results["task_A3_3p30"] = {
            "n_vars": d4_330["n_vars"],
            "n_p_vars": d4_330["n_p_vars"],
            "n_t_vars": d4_330["n_t_vars"],
            "n_blocks": len(d4_330["blocks"]),
            "block_sizes": [b["size"] for b in d4_330["blocks"]],
            "sum_svec": sum(b["n_svec"] for b in d4_330["blocks"]),
            "build_time_s": d4_330["build_time_s"],
            "max_Phi": strip_arrays(r_330_phi),
            "min_E_edge": strip_arrays(r_330_e),
        }
        with open(RESULTS_PATH, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2)

    # ----- Task A4: Forensic Anatomy of M* vs M=108, M=103, C_5^4 -----
    vg_330 = None
    phv_330 = None
    if do_a4 or do_cut:
        assert d4_330 is not None
        t_vg = time.perf_counter()
        vg_330, phv_330 = build_fourier_triple_vid_map(d4_330)
        print(f"\n  Built Fourier triple vid_grid (2401x2401) in {time.perf_counter() - t_vg:.2f}s", flush=True)

    if do_a4:
        assert d4_330 is not None and vg_330 is not None and phv_330 is not None
        print("\n=== TASK A4: Forensic Anatomy of M* vs Real Codes ===", flush=True)
        forensics: dict[str, Any] = {}

        # Extract M* from z_330_maxPhi (Phi=1, E_edge=0) and z_330_minE
        for z_key, label in (("z_330_maxPhi", "M_star_3p30_maxPhi"), ("z_330_minE", "M_star_3p30_minE")):
            if z_key not in cached:
                continue
            z = cached[z_key]
            p_p, s_p, p_h = z_to_physical_moments(z, d4_330, vg_330, phv_330)
            blk_eigs = compute_sdp_block_eigs_for_z(z, d4_330)
            an = analyze_moments_forensic(label, 7, 4, d4_330["sigma"], p_p, s_p, p_h, sdp_block_eigs=blk_eigs)
            forensics[label] = an
            v3 = an["violations_phys_3pt_rlt"]
            vc = an["violations_clq3"]
            vy = an["violations_cube_3pt_rlt"]
            fd = an["forbidden_edge_3pt_defects"]
            print(
                f"  {label}: Phi={an['Phi']:.8f} Psi={an['Psi']:.8f} E={an['E_edge']:.2e} | "
                f"s_min={v3['t_ge_0_min_over_c']:.6f} (n_neg={v3['n_t_neg']}) "
                f"t_le_p={v3['t_le_p_min_over_c']:.6f} 11x={v3['rlt_11x_min_over_c']:.6f} 111={v3['rlt_111_min_over_c']:.6f} | "
                f"clq3(pos={vc['clq3_pos_min_over_c']:.6f}, neg={vc['clq3_neg_min_over_c']:.6f}, lo={vc['clq3_lo_min_over_c']:.6f}, 11y={vc['clq3_11y_min_over_c']:.6f}) | "
                f"y3(000={vy['y3_000_min_over_c']:.6f}, 110={vy['y3_110_min_over_c']:.6f}, 100={vy['y3_100_min_over_c']:.6f}) | "
                f"forb_max={fd['max_abs_forb_all']:.6f} (uv_only={fd['max_abs_adj_uv_only']:.6f}) | "
                f"y_def3={an['cube_marginals']['y_bool_defect_3']:.6f} max|xhat|/M={an['fourier']['max_eff_xhat_over_M']:.6f}",
                flush=True,
            )

        # Real witnesses + calibration null control + verify SDP embedding of M108 & M103!
        wits = load_witnesses()
        embedding_checks = {}
        for name, (q, d, pts) in wits.items():
            p_p, s_p, p_h, xhm = physical_s_from_code(pts, q, d)
            sdp_eigs = None
            if name in ("M108", "M103"):
                # Embed directly into the exact B_4 SDP structure at rho = M^{1/4}
                rho_w = float(len(pts)) ** 0.25
                d4_w = w18_run.build_fast_terwilliger_data(7, 4, rho_w, eff_only=False, use_clique_localizer=True)
                z_w = code_to_bd_fourier_vector(pts, d4_w)
                sdp_eigs = compute_sdp_block_eigs_for_z(z_w, d4_w)
                ub_slack = float((d4_w["lin"]["b_ub_2pt"] - d4_w["lin"]["A_ub_2pt"] @ z_w).min())
                embedding_checks[name] = {
                    "rho": rho_w,
                    "min_linear_2pt_slack": ub_slack,
                    "L_x0_min_eig": sdp_eigs["L_x0_min_eig"],
                    "L_1my0_min_eig": sdp_eigs["L_1my0_min_eig"],
                    "L_1mx0_min_eig": sdp_eigs["L_1mx0_min_eig"],
                    "L_x0_num_rank": sdp_eigs["L_x0_num_rank_1e6"],
                    "L_1my0_num_rank": sdp_eigs["L_1my0_num_rank_1e6"],
                }
                print(
                    f"  SDP embed check {name} (rho={rho_w:.6f}): lin_slack={ub_slack:.2e} "
                    f"L(x0)_min={sdp_eigs['L_x0_min_eig']:.2e} L(1-y0)_min={sdp_eigs['L_1my0_min_eig']:.2e} "
                    f"ranks=({sdp_eigs['L_x0_num_rank_1e6']},{sdp_eigs['L_1my0_num_rank_1e6']})/{sdp_eigs['total_dim']}",
                    flush=True,
                )
            an = analyze_moments_forensic(name, q, d, float(len(pts)), p_p, s_p, p_h, xhat_abs_over_M=xhm, sdp_block_eigs=sdp_eigs)
            forensics[name] = an
            print(
                f"  Real {name} (M={len(pts)}): Phi={an['Phi']:.6f} E={an['E_edge']:.6f} "
                f"Ey={an['cube_marginals']['Ey']:.6f} var_y={an['cube_marginals']['var_y']:.6f} "
                f"skew_y={an['cube_marginals']['skew_y']:.6f} max|xhat|/M={an['fourier']['max_eff_xhat_over_M']:.6f} "
                f"E_add/M3={an['E_add_over_M3']:.6f}",
                flush=True,
            )

        results["task_A4_forensics"] = forensics
        results["real_code_sdp_embeddings"] = embedding_checks
        with open(RESULTS_PATH, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2)

    # ----- Cutting-plane tightening test on P_4(3.30) -----
    if do_cut and "z_330_maxPhi" in cached:
        assert d4_330 is not None and vg_330 is not None and phv_330 is not None
        print(f"\n=== CUTTING-PLANE TEST: Adding violated clq3 / phys 3-pt / cube 3-pt RLT to P_4(3.30) ===", flush=True)
        cut_history = []
        z_cur = cached["z_330_maxPhi"].copy()
        A_acc: list[np.ndarray] = []
        b_acc: list[float] = []
        tags_acc: list[str] = []

        for rnd in range(1, cut_rounds + 1):
            p_p, s_p, p_h = z_to_physical_moments(z_cur, d4_330, vg_330, phv_330)
            A_new, b_new, t_new, cnt_new = make_cutting_plane_batch(
                z_cur, d4_330, vg_330, p_p, s_p, max_per_family=cut_max_per_fam, tol_viol=1e-4
            )
            print(f"  Round {rnd}: adding {len(A_new)} exact cuts {cnt_new}", flush=True)
            if not A_new:
                print("  No violated cuts > 1e-4 remaining!", flush=True)
                break
            A_acc.extend(A_new)
            b_acc.extend(b_new)
            tags_acc.extend(t_new)
            A_ex = np.asarray(A_acc, dtype=float)
            b_ex = np.asarray(b_acc, dtype=float)
            r_cut = solve_clarabel_ruiz(
                d4_330,
                "max_Phi",
                extra_A_ub=A_ex,
                extra_b_ub=b_ex,
                ruiz_iters=ruiz_iters,
                tol=1e-8,
                max_iter=200,
            )
            print(
                f"  [Round {rnd} DONE] max_Phi(3.30 + {len(A_acc)} cuts) = {r_cut.get('Phi', None)} | "
                f"E={r_cut.get('E_edge', None)} | status={r_cut['status']} ({r_cut['iterations']}it, {r_cut['solve_time_s']:.1f}s) | "
                f"deig={r_cut.get('min_dual_eig', None)} eq={r_cut.get('max_eq_residual', None)} gap={r_cut.get('duality_gap', None)}",
                flush=True,
            )
            rec = {"round": rnd, "added_counts": cnt_new, "total_cuts": len(A_acc)}
            if "x" in r_cut:
                rec.update(strip_arrays(r_cut))
                z_cur = r_cut["x"].copy()
                cached[f"z_330_cut_r{rnd}"] = z_cur
                np.savez_compressed(CACHE_PATH, **cached)
            else:
                rec.update(r_cut)
            cut_history.append(rec)
            results["cutting_plane_3p30"] = cut_history
            with open(RESULTS_PATH, "w", encoding="utf-8") as f:
                json.dump(results, f, indent=2)
            if "x" not in r_cut:
                break

    # ----- Discrepancy summary + explicit verdicts -----
    if "task_A4_forensics" in results:
        fm = results["task_A4_forensics"]
        ms = fm.get("M_star_3p30_maxPhi")
        if ms is not None:
            v3 = ms["violations_phys_3pt_rlt"]
            vc = ms["violations_clq3"]
            vy = ms["violations_cube_3pt_rlt"]
            results["verdicts"] = {
                "A3_vartheta_matches_w18": (
                    results.get("task_A3_vartheta", {}).get("matches_w18_max_Phi_diff", 1.0) < 1e-6
                    and results.get("task_A3_vartheta", {}).get("matches_w18_min_E_diff", 1.0) < 1e-6
                ),
                "A3_3p30_saturates": (
                    results.get("task_A3_3p30", {}).get("max_Phi", {}).get("Phi", 0.0) > 1.0 - 1e-6
                    and abs(results.get("task_A3_3p30", {}).get("min_E_edge", {}).get("E_edge", 1.0)) < 1e-6
                ),
                "M_star_violates_phys_3pt_rlt": (
                    min(v3["t_ge_0_min_over_c"], v3["t_le_p_min_over_c"], v3["rlt_11x_min_over_c"], v3["rlt_111_min_over_c"]) < -1e-4
                ),
                "M_star_violates_clq3": (
                    min(vc["clq3_pos_min_over_c"], vc["clq3_neg_min_over_c"], vc["clq3_lo_min_over_c"]) < -1e-4
                ),
                "M_star_violates_cube_3pt_rlt": (
                    min(vy["y3_000_min_over_c"], vy["y3_110_min_over_c"], vy["y3_100_min_over_c"], vy["y3_111_min_over_c"]) < -1e-4
                ),
                "cut_breaks_saturation_below_1": any(
                    r.get("Phi", 1.0) < 1.0 - 1e-4 for r in results.get("cutting_plane_3p30", [])
                ),
            }

    results["total_runtime_s"] = time.perf_counter() - t_global
    with open(RESULTS_PATH, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {RESULTS_PATH} (total runtime {results['total_runtime_s']:.1f}s)", flush=True)
    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Alpha-Anatomy P4 Saturator Forensic Script")
    ap.add_argument(
        "--phase",
        choices=("quick", "a3_th", "a3_330", "a4", "cut", "all"),
        default="all",
    )
    ap.add_argument("--ruiz-iters", type=int, default=10)
    ap.add_argument("--cut-rounds", type=int, default=2)
    ap.add_argument("--cut-max-per-fam", type=int, default=60)
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if args.phase == "quick":
        run_quick_selftest()
    elif args.phase == "a3_th":
        run_full_pipeline(do_a3_th=True, do_a3_330=False, do_a4=False, do_cut=False, ruiz_iters=args.ruiz_iters)
    elif args.phase == "a3_330":
        run_full_pipeline(do_a3_th=False, do_a3_330=True, do_a4=False, do_cut=False, ruiz_iters=args.ruiz_iters)
    elif args.phase == "a4":
        run_full_pipeline(do_a3_th=False, do_a3_330=False, do_a4=True, do_cut=False, ruiz_iters=args.ruiz_iters)
    elif args.phase == "cut":
        run_full_pipeline(
            do_a3_th=False, do_a3_330=False, do_a4=False, do_cut=True,
            ruiz_iters=args.ruiz_iters, cut_rounds=args.cut_rounds, cut_max_per_fam=args.cut_max_per_fam,
        )
    else:
        run_full_pipeline(
            do_a3_th=True, do_a3_330=True, do_a4=True, do_cut=True,
            ruiz_iters=args.ruiz_iters, cut_rounds=args.cut_rounds, cut_max_per_fam=args.cut_max_per_fam,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
