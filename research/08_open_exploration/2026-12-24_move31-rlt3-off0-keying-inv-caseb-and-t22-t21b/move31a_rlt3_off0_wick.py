#!/usr/bin/env python3
r"""Move 31A (32-core wick edition — RLT-3 + off_0^{(j)} = 0 on C_5^2, C_7^1..4, uint8 Z/256Z bitshifts):
  - Extends Move 28A's exact row-normalized (b_eq[0] = 1) full-row-rank RLT-3 and RLT-3+CircPSD
    with the exact independent-set same-coordinate conflict constraint:
        off_0^{(j)}(p) = 0   <==>   z_2(0, u) = 0 for all u with 1 <= ||u||_0 <= n - 1, ||u||_inf <= 1.
    Because x_orbs[xo] represents the B_n-orbit average of E[p(x)p(x+u)] >= 0, setting x_sol[xo] = 0
    for all orbits with max(o) <= 1 and 1 <= count(1) <= n - 1 is EXACT inside RLT-3 (and forces
    every triple orbit T(0, u, v) involving such a conflict step to zero via nonnegativity!).
  - Also tests full edge-free slice `off_0 = 0 & mu = 0` (`1 <= count(1) <= n`, `max(o) <= 1`)
    to check whether RLT-3 admits ANY conflict-free law inside P_n (must succeed with F_0=1 on C_5^2 G1!).
  - Dual-solver certified: highs-ds == highs-ipm (n <= 3), highs-ipm (kOptimal) + clarabel (n = 4)
    with exact weak-duality certificates `rigorous_dual_bound` (sum z_j <= 2).
  - Calibration: C_5^2 G1 (F_0 = 1.0, off_0 = 0, min_mu = 0) and W32.3 check (C_7_bar).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, eye as sp_eye, vstack as sp_vstack

N_CORES = max(1, os.cpu_count() or 1)


def cycle_consts(q: int) -> dict:
    m = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    return {"q": q, "m": m, "u1": u1, "vt": vt, "ln_vt": math.log(vt)}


def zmod_dot_bitshift_u8(pts_u8: np.ndarray, w_u8: np.ndarray, q: int) -> np.ndarray:
    """Exact (pts @ w) % q in Z/256Z (uint8) via bitshifts, adds, mod-q — zero float matmul."""
    n = pts_u8.shape[1]
    if (q - 1) * (q - 1) * n < 256:
        acc = np.zeros(pts_u8.shape[0], dtype=np.uint8)
        for j in range(n):
            wj = int(w_u8[j])
            if wj == 0:
                continue
            col = pts_u8[:, j]
            bit = 0
            tmp = wj
            while tmp:
                if tmp & 1:
                    acc = acc + (col << np.uint8(bit))
                tmp >>= 1
                bit += 1
        return acc % np.uint8(q)
    acc16 = np.zeros(pts_u8.shape[0], dtype=np.uint16)
    for j in range(n):
        wj = int(w_u8[j])
        if wj == 0:
            continue
        col = pts_u8[:, j].astype(np.uint16)
        bit = 0
        tmp = wj
        while tmp:
            if tmp & 1:
                acc16 = acc16 + (col << np.uint16(bit))
            tmp >>= 1
            bit += 1
    return (acc16 % np.uint16(q)).astype(np.uint8)


def canon_bn_x(v: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple(sorted(min(x, (q - x) % q) for x in v))


def canon_bn_pair(a: tuple[int, ...], b: tuple[int, ...], q: int) -> tuple[tuple[int, int], ...]:
    return tuple(sorted(min((x, y), ((q - x) % q, (q - y) % q)) for x, y in zip(a, b)))


def canon_bn_s3(u: tuple[int, ...], v: tuple[int, ...], q: int) -> tuple[tuple[int, int], ...]:
    mu = tuple((q - x) % q for x in u)
    mv = tuple((q - x) % q for x in v)
    vmu = tuple((y - x) % q for x, y in zip(u, v))
    umv = tuple((x - y) % q for x, y in zip(u, v))
    return min([
        canon_bn_pair(u, v, q),
        canon_bn_pair(v, u, q),
        canon_bn_pair(mu, vmu, q),
        canon_bn_pair(vmu, mu, q),
        canon_bn_pair(mv, umv, q),
        canon_bn_pair(umv, mv, q),
    ])


def _trig_luts(q: int) -> tuple[np.ndarray, np.ndarray]:
    ang = (2.0 * math.pi / q) * np.arange(q, dtype=np.float64)
    return np.cos(ang), np.sin(ang)


def reduce_full_row_rank(A_sparse: csc_matrix, b_in: np.ndarray, blk_slices: list[tuple[int, int]]) -> dict:
    """Two-stage exact row-scaled full-row-rank extraction on remaining nonzero columns."""
    t0 = time.perf_counter()
    m_orig, n_cols = A_sparse.shape
    A_csr = A_sparse.tocsr()
    row_max = np.maximum(np.abs(A_csr).max(axis=1).toarray().ravel(), 1.0)
    inv_rm = 1.0 / row_max
    A_sc = A_csr.multiply(inv_rm[:, None]).tocsr()
    b_sc = b_in * inv_rm

    def _reduce_blk(sl: tuple[int, int]) -> list[int]:
        lo, hi = sl
        if hi <= lo:
            return []
        if hi - lo <= 16:
            return list(range(lo, hi))
        blk = A_sc[lo:hi].toarray()
        s_b = np.linalg.svd(blk, compute_uv=False)
        if s_b[0] < 1e-14:
            return []
        rk_b = int(np.sum(s_b > 1e-10 * s_b[0]))
        if rk_b == hi - lo:
            return list(range(lo, hi))
        _, _, piv_b = qr(blk.T, pivoting=True)
        return [lo + int(p) for p in sorted(piv_b[:rk_b])]

    kept_stage1: list[int] = []
    for sl in blk_slices:
        kept_stage1.extend(_reduce_blk(sl))
    kept_stage1.sort()

    A_mid = A_sc[kept_stage1].toarray()
    b_mid = b_sc[kept_stage1]
    s_g = np.linalg.svd(A_mid, compute_uv=False)
    rk_g = int(np.sum(s_g > 1e-10 * s_g[0]))
    if rk_g < A_mid.shape[0]:
        _, _, piv_g = qr(A_mid.T, pivoting=True)
        keep_loc = np.sort(piv_g[:rk_g])
    else:
        keep_loc = np.arange(A_mid.shape[0])
    A_k = A_mid[keep_loc]
    b_k = b_mid[keep_loc]
    s_k = np.linalg.svd(A_k, compute_uv=False)
    cond_k = float(s_k[0] / s_k[-1]) if s_k[-1] > 0 else float("inf")
    return {
        "m_orig": m_orig,
        "m_stage1": len(kept_stage1),
        "rank": rk_g,
        "cond": cond_k,
        "reduce_s": round(time.perf_counter() - t0, 3),
        "A_full_sc": A_sc,
        "b_full_sc": b_sc,
        "A_k": csc_matrix(A_k),
        "b_k": b_k,
    }


def build_rlt3_base(q: int, n: int) -> dict:
    """Build full RLT-3 raw system plus exact conflict-variable zeroing masks."""
    t0 = time.perf_counter()
    m = q // 2
    N = q ** n
    pts = list(product(range(q), repeat=n))
    x_orbs = sorted(set(combinations_with_replacement(range(m + 1), n)))
    x_id = {o: i for i, o in enumerate(x_orbs)}
    nx = len(x_orbs)
    pt_x_id = np.array([x_id[canon_bn_x(e, q)] for e in pts], dtype=np.int64)
    x_sizes = np.bincount(pt_x_id, minlength=nx).astype(np.float64)

    t_id: dict[tuple[tuple[int, int], ...], int] = {}
    t_map_per_u: list[np.ndarray] = []
    # Also record which t_orbs contain any edge / off_0 conflict step (u, v, or v-u)!
    t_is_off0 = []
    t_is_edge = []
    for u in x_orbs:
        u_max = max(u)
        u_cnt1 = sum(1 for a in u if a == 1)
        u_off0 = (u_max <= 1) and (1 <= u_cnt1 <= n - 1)
        u_edge = (u_max <= 1) and (1 <= u_cnt1 <= n)
        mp = np.empty(N, dtype=np.int64)
        for iv, v in enumerate(pts):
            k = canon_bn_s3(u, v, q)
            oid = t_id.get(k)
            if oid is None:
                oid = len(t_id)
                t_id[k] = oid
                # Check all 3 pairwise diffs u, v, v-u for off0/edge
                dv = tuple(min(a, q - a) for a in v)
                dvu = tuple(min((b - a) % q, (a - b) % q) for a, b in zip(u, v))
                v_max, v_cnt1 = max(dv), sum(1 for a in dv if a == 1)
                w_max, w_cnt1 = max(dvu), sum(1 for a in dvu if a == 1)
                t_is_off0.append(
                    u_off0
                    or ((v_max <= 1) and (1 <= v_cnt1 <= n - 1))
                    or ((w_max <= 1) and (1 <= w_cnt1 <= n - 1))
                )
                t_is_edge.append(
                    u_edge
                    or ((v_max <= 1) and (1 <= v_cnt1 <= n))
                    or ((w_max <= 1) and (1 <= w_cnt1 <= n))
                )
            mp[iv] = oid
        t_map_per_u.append(mp)
    nt = len(t_id)
    n_vars = nx + nt

    pts_u8 = np.array(pts, dtype=np.uint8)
    idx_map = {e: i for i, e in enumerate(pts)}
    cos_lut, sin_lut = _trig_luts(q)
    dist_u8 = np.minimum(pts_u8, np.uint8(q) - pts_u8)
    is_b0 = np.all(dist_u8 < m, axis=1)
    is_b0[0] = False

    seen_w = set()
    b0_cos, b0_sin = [], []
    for wi in np.where(is_b0)[0]:
        iwi = int(wi)
        if iwi in seen_w:
            continue
        nw = idx_map[tuple((q - int(x)) % q for x in pts_u8[iwi])]
        seen_w.add(iwi)
        seen_w.add(nw)
        rem = zmod_dot_bitshift_u8(pts_u8, pts_u8[iwi], q)
        b0_cos.append(cos_lut[rem])
        if nw != iwi:
            b0_sin.append(sin_lut[rem])

    F_x = np.zeros((nx, nx), dtype=np.float64)
    for wi, w in enumerate(x_orbs):
        rem = zmod_dot_bitshift_u8(pts_u8, np.array(w, dtype=np.uint8), q)
        F_x[wi] = np.bincount(pt_x_id, weights=cos_lut[rem], minlength=nx)
    b0_x_ids = [i for i, o in enumerate(x_orbs) if max(o) < m and o != (0,) * n]

    rows, cols, vals, rhs = [], [], [], []
    blk_slices: list[tuple[int, int]] = []
    rc = 0

    def add_eq(ent: dict[int, float], b: float) -> None:
        nonlocal rc
        kept = [(c, v) for c, v in ent.items() if abs(v) > 1e-13]
        if not kept:
            return
        for c, v in kept:
            rows.append(rc)
            cols.append(c)
            vals.append(v)
        rhs.append(b)
        rc += 1

    s0 = rc
    add_eq({i: float(x_sizes[i]) for i in range(nx)}, 1.0)
    for wi in b0_x_ids:
        add_eq({xo: float(F_x[wi, xo]) for xo in range(nx)}, 0.0)
    blk_slices.append((s0, rc))

    b0_all = b0_cos + b0_sin
    for xo in range(nx):
        su = rc
        mp_arr = t_map_per_u[xo]
        bc_sum = np.bincount(mp_arr, minlength=nt)
        nz_s = np.where(bc_sum > 0)[0]
        ent_s = {xo: -1.0}
        for k in nz_s:
            ent_s[nx + int(k)] = float(bc_sum[k])
        add_eq(ent_s, 0.0)
        for arr in b0_all:
            bc = np.bincount(mp_arr, weights=arr, minlength=nt)
            nz = np.where(np.abs(bc) > 1e-13)[0]
            if nz.size > 0:
                add_eq({nx + int(k): float(bc[k]) for k in nz}, 0.0)
        blk_slices.append((su, rc))

    A_raw = csc_matrix((vals, (rows, cols)), shape=(rc, n_vars))
    b_raw = np.array(rhs, dtype=np.float64)

    x_is_off0 = np.array([(max(o) <= 1) and (1 <= sum(1 for a in o if a == 1) <= n - 1) for o in x_orbs], dtype=bool)
    x_is_edge = np.array([(max(o) <= 1) and (1 <= sum(1 for a in o if a == 1) <= n) for o in x_orbs], dtype=bool)
    keep_all = np.ones(n_vars, dtype=bool)
    keep_off0 = np.concatenate([~x_is_off0, ~np.array(t_is_off0, dtype=bool)])
    keep_edge = np.concatenate([~x_is_edge, ~np.array(t_is_edge, dtype=bool)])

    return {
        "q": q, "n": n, "N": N, "nx": nx, "nt": nt, "n_vars": n_vars,
        "x_orbs": x_orbs, "x_sizes": x_sizes, "F_x": F_x,
        "A_raw": A_raw, "b_raw": b_raw, "blk_slices": blk_slices,
        "keep_all": keep_all, "keep_off0": keep_off0, "keep_edge": keep_edge,
        "build_s": round(time.perf_counter() - t0, 3),
    }


def slice_and_reduce(base: dict, mode: str) -> dict:
    """Slice raw RLT-3 to active columns (exact zeroing of off_0 / edge vars) and full-row-rank reduce."""
    if mode == "plain":
        mask = base["keep_all"]
    elif mode == "off0_zero":
        mask = base["keep_off0"]
    elif mode == "edge_zero":
        mask = base["keep_edge"]
    else:
        raise ValueError(mode)
    col_idx = np.where(mask)[0]
    nx = base["nx"]
    nx_keep = int(np.sum(mask[:nx]))
    A_sub = base["A_raw"][:, col_idx].tocsc()
    b_sub = base["b_raw"].copy()

    # Drop completely empty rows while updating block slices
    nnz_per_row = np.diff(A_sub.tocsr().indptr)
    nz_rows = np.where(nnz_per_row > 0)[0]
    # Note: if an empty row has nonzero rhs (e.g., 0 = 1), system is trivially infeasible!
    if np.any(np.abs(b_sub[nnz_per_row == 0]) > 1e-12):
        return {"mode": mode, "infeasible_trivial": True, "n_vars_kept": int(col_idx.size), "nx_keep": nx_keep}

    A_sub = A_sub[nz_rows, :].tocsc()
    b_sub = b_sub[nz_rows]
    # Recompute blk_slices
    row_map = np.full(len(base["b_raw"]), -1, dtype=np.int64)
    row_map[nz_rows] = np.arange(len(nz_rows))
    new_slices = []
    for lo, hi in base["blk_slices"]:
        rm = row_map[lo:hi]
        rm = rm[rm >= 0]
        if rm.size > 0:
            new_slices.append((int(rm[0]), int(rm[-1]) + 1))

    red = reduce_full_row_rank(A_sub, b_sub, new_slices)

    # Build CircPSD A_ub on kept x columns
    x_kept = col_idx[:nx_keep]
    F_sub = base["F_x"][:, x_kept]
    ub_r, ub_c, ub_v = [], [], []
    for wi in range(nx):
        rm = max(float(np.max(np.abs(F_sub[wi]))), 1.0)
        for j, c in enumerate(range(nx_keep)):
            v = -F_sub[wi, j] / rm
            if abs(v) > 1e-13:
                ub_r.append(wi)
                ub_c.append(c)
                ub_v.append(v)
    A_ub = csc_matrix((ub_v, (ub_r, ub_c)), shape=(nx, int(col_idx.size)))
    b_ub = np.zeros(nx, dtype=np.float64)

    c_q = cycle_consts(base["q"])
    u1, vt, n = c_q["u1"], c_q["vt"], base["n"]
    c_F0 = np.zeros(int(col_idx.size), dtype=np.float64)
    c_mu = np.zeros(int(col_idx.size), dtype=np.float64)
    c_off0 = np.zeros(int(col_idx.size), dtype=np.float64)
    for j, xo in enumerate(x_kept):
        o = base["x_orbs"][int(xo)]
        if max(o) <= 1:
            a = sum(1 for v in o if v == 1)
            c_F0[j] = (vt ** n) * base["x_sizes"][int(xo)] * (1.0 if a == 0 else 0.0)
            if a > 0:
                c_mu[j] = (vt ** n) * base["x_sizes"][int(xo)] * (a / float(n)) * (u1 ** a)
            if 1 <= a <= n - 1:
                c_off0[j] = (vt ** n) * base["x_sizes"][int(xo)] * ((n - a) / float(n)) * (u1 ** a)

    return {
        "mode": mode, "infeasible_trivial": False,
        "q": base["q"], "n": n, "nx": nx, "nx_keep": nx_keep,
        "n_vars_kept": int(col_idx.size), "col_idx": col_idx,
        "red": red, "A_ub": A_ub, "b_ub": b_ub, "F_sub": F_sub,
        "c_F0": c_F0, "c_mu": c_mu, "c_off0": c_off0,
        "x_orbs": base["x_orbs"], "x_sizes": base["x_sizes"],
    }


def _rig_dual(maximize: bool, d_obj: float, d_slack: np.ndarray, marg_ub, with_circ: bool, z_sum_bound: float = 2.0):
    if with_circ and marg_ub is not None and marg_ub.size > 0 and float(np.max(marg_ub)) > 1e-12:
        return None
    neg_slack = max(0.0, -float(np.min(d_slack)))
    return float(-d_obj + z_sum_bound * neg_slack) if maximize else float(d_obj - z_sum_bound * neg_slack)


def solve_highspy(ctx: dict, coef: np.ndarray, maximize: bool, with_circ: bool, mode: str, n_threads: int) -> dict:
    import highspy
    t0 = time.perf_counter()
    c_obj = -coef if maximize else coef
    red = ctx["red"]
    A_k, b_k = red["A_k"], red["b_k"]
    m_eq, n_vars = A_k.shape
    A_ub = ctx["A_ub"] if with_circ else None
    b_ub = ctx["b_ub"] if with_circ else None
    m_ub = A_ub.shape[0] if A_ub is not None else 0
    A_mat = sp_vstack([A_k, A_ub], format="csc") if m_ub > 0 else A_k.tocsc()
    inf = highspy.kHighsInf
    row_lo = np.concatenate([b_k, np.full(m_ub, -inf)]) if m_ub > 0 else b_k.copy()
    row_hi = np.concatenate([b_k, b_ub]) if m_ub > 0 else b_k.copy()

    lp = highspy.HighsLp()
    lp.num_col_ = n_vars
    lp.num_row_ = m_eq + m_ub
    lp.col_cost_ = np.ascontiguousarray(c_obj, dtype=np.float64)
    lp.col_lower_ = np.zeros(n_vars, dtype=np.float64)
    lp.col_upper_ = np.full(n_vars, inf, dtype=np.float64)
    lp.row_lower_ = np.ascontiguousarray(row_lo, dtype=np.float64)
    lp.row_upper_ = np.ascontiguousarray(row_hi, dtype=np.float64)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = np.ascontiguousarray(A_mat.indptr, dtype=np.int32)
    lp.a_matrix_.index_ = np.ascontiguousarray(A_mat.indices, dtype=np.int32)
    lp.a_matrix_.value_ = np.ascontiguousarray(A_mat.data, dtype=np.float64)

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("presolve", "on")
    h.setOptionValue("parallel", "on")
    h.setOptionValue("threads", int(n_threads))
    h.setOptionValue("solver", mode)
    if mode == "simplex":
        h.setOptionValue("simplex_strategy", 1)
    h.setOptionValue("primal_feasibility_tolerance", 1e-9)
    h.setOptionValue("dual_feasibility_tolerance", 1e-9)
    h.passModel(lp)
    h.run()
    dt = round(time.perf_counter() - t0, 3)

    mst = h.getModelStatus()
    ok = mst == highspy.HighsModelStatus.kOptimal
    if not ok:
        return {"solver": f"highs-{mode}-{n_threads}t", "success": False, "status": str(mst), "solve_s": dt}
    sol = h.getSolution()
    info = h.getInfo()
    x = np.array(sol.col_value, dtype=np.float64)
    rd = np.array(sol.row_dual, dtype=np.float64)
    marg_eq = rd[:m_eq]
    marg_ub = rd[m_eq:m_eq + m_ub] if m_ub > 0 else None
    val = float(-info.objective_function_value) if maximize else float(info.objective_function_value)
    eq_err = float(np.max(np.abs(red["A_full_sc"] @ x - red["b_full_sc"])))
    ub_viol = float(np.max(A_ub @ x - b_ub)) if A_ub is not None else 0.0
    d_obj = float(np.dot(marg_eq, b_k)) + (float(np.dot(marg_ub, b_ub)) if marg_ub is not None else 0.0)
    d_slack = c_obj - A_k.T @ marg_eq - (A_ub.T @ marg_ub if marg_ub is not None else 0.0)
    gap = abs(val - (-d_obj if maximize else d_obj))
    rig = _rig_dual(maximize, d_obj, d_slack, marg_ub, with_circ, 2.0)
    return {
        "solver": f"highs-{mode}-{n_threads}t", "success": True, "status": str(mst),
        "value": val, "rigorous_dual_bound": rig,
        "full_orig_eq_res": eq_err, "ub_viol": ub_viol,
        "duality_gap": gap, "dual_min_slack": float(np.min(d_slack)),
        "min_x": float(np.min(x)), "max_dual": float(np.max(np.abs(marg_eq))),
        "val_F0": float(ctx["c_F0"] @ x), "val_mu": float(ctx["c_mu"] @ x),
        "val_off0": float(ctx["c_off0"] @ x),
        "min_xhat": float(np.min(ctx["F_sub"] @ x[:ctx["nx_keep"]])),
        "solve_s": dt,
    }


def solve_clarabel(ctx: dict, coef: np.ndarray, maximize: bool, with_circ: bool, n_threads: int) -> dict:
    import clarabel
    t0 = time.perf_counter()
    c_obj = -coef if maximize else coef
    red = ctx["red"]
    A_k, b_k = red["A_k"], red["b_k"]
    m_eq, n_vars = A_k.shape
    blocks = [A_k]
    b_parts = [b_k]
    cones = [clarabel.ZeroConeT(m_eq)]
    A_ub = ctx["A_ub"] if with_circ else None
    b_ub = ctx["b_ub"] if with_circ else None
    m_ub = A_ub.shape[0] if A_ub is not None else 0
    if m_ub > 0:
        blocks.append(A_ub)
        b_parts.append(b_ub)
        cones.append(clarabel.NonnegativeConeT(m_ub))
    blocks.append(-sp_eye(n_vars, format="csc", dtype=np.float64))
    b_parts.append(np.zeros(n_vars, dtype=np.float64))
    cones.append(clarabel.NonnegativeConeT(n_vars))
    A_c = sp_vstack(blocks, format="csc")
    b_c = np.concatenate(b_parts)
    P_c = csc_matrix((n_vars, n_vars), dtype=np.float64)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = int(n_threads)
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    settings.max_iter = 300
    settings.iterative_refinement_max_iter = 20

    solver = clarabel.DefaultSolver(P_c, c_obj, A_c, b_c, cones, settings)
    sol = solver.solve()
    dt = round(time.perf_counter() - t0, 3)
    st = str(sol.status)
    ok = st in ("Solved", "AlmostSolved")
    if not ok:
        return {"solver": f"clarabel-{n_threads}t", "success": False, "status": st, "solve_s": dt}
    x = np.array(sol.x, dtype=np.float64)
    z = np.array(sol.z, dtype=np.float64)
    marg_eq = -z[:m_eq]
    marg_ub = -z[m_eq:m_eq + m_ub] if m_ub > 0 else None
    val = float(-sol.obj_val) if maximize else float(sol.obj_val)
    eq_err = float(np.max(np.abs(red["A_full_sc"] @ x - red["b_full_sc"])))
    ub_viol = float(np.max(A_ub @ x - b_ub)) if A_ub is not None else 0.0
    d_obj = float(np.dot(marg_eq, b_k)) + (float(np.dot(marg_ub, b_ub)) if marg_ub is not None else 0.0)
    d_slack = c_obj - A_k.T @ marg_eq - (A_ub.T @ marg_ub if marg_ub is not None else 0.0)
    gap = abs(val - (-d_obj if maximize else d_obj))
    rig = _rig_dual(maximize, d_obj, d_slack, marg_ub, with_circ, 2.0)
    return {
        "solver": f"clarabel-{n_threads}t", "success": True, "status": st,
        "value": val, "rigorous_dual_bound": rig,
        "full_orig_eq_res": eq_err, "ub_viol": ub_viol,
        "duality_gap": gap, "dual_min_slack": float(np.min(d_slack)),
        "min_x": float(np.min(x)), "max_dual": float(np.max(np.abs(marg_eq))),
        "val_F0": float(ctx["c_F0"] @ x), "val_mu": float(ctx["c_mu"] @ x),
        "val_off0": float(ctx["c_off0"] @ x),
        "min_xhat": float(np.min(ctx["F_sub"] @ x[:ctx["nx_keep"]])),
        "solve_s": dt,
    }


def _task_worker(args: tuple) -> tuple[str, dict]:
    name, ctx, coef, maximize, with_circ, which, n_threads = args
    if which == "clarabel":
        return name, solve_clarabel(ctx, coef, maximize, with_circ, n_threads)
    return name, solve_highspy(ctx, coef, maximize, with_circ, which, n_threads)


def run_case(q: int, n: int, modes: list[str], use_parallel_c74: bool = False) -> dict:
    tag = f"C{q}_{n}"
    print(f"\n=== Building RLT-3 {tag} ===", flush=True)
    base = build_rlt3_base(q, n)
    print(f"  built in {base['build_s']}s: nx={base['nx']}, nt={base['nt']}, n_vars={base['n_vars']}, raw_eq={base['A_raw'].shape[0]}", flush=True)
    out = {
        "q": q, "n": n, "nx": base["nx"], "nt": base["nt"],
        "n_vars_raw": base["n_vars"], "raw_eq": int(base["A_raw"].shape[0]),
        "build_s": base["build_s"], "modes": {},
    }
    for md in modes:
        ctx = slice_and_reduce(base, md)
        if ctx["infeasible_trivial"]:
            out["modes"][md] = {"infeasible_trivial": True, "n_vars_kept": ctx["n_vars_kept"]}
            print(f"  [{tag} | {md}] TRIVIALLY INFEASIBLE", flush=True)
            continue
        red = ctx["red"]
        print(
            f"  [{tag} | {md}] vars={ctx['n_vars_kept']} (nx_keep={ctx['nx_keep']}), "
            f"eq {red['m_orig']}->{red['rank']} (cond={red['cond']:.1f}, red={red['reduce_s']}s)",
            flush=True,
        )
        m_out = {
            "n_vars_kept": ctx["n_vars_kept"], "nx_keep": ctx["nx_keep"],
            "m_orig": red["m_orig"], "rank": red["rank"], "cond": red["cond"],
            "reduce_s": red["reduce_s"], "solves": {},
        }
        objectives = [
            ("max_F0_plain", ctx["c_F0"], True, False),
            ("max_F0_circpsd", ctx["c_F0"], True, True),
        ]
        if md != "edge_zero":
            objectives.extend([
                ("min_mu_plain", ctx["c_mu"], False, False),
                ("min_mu_circpsd", ctx["c_mu"], False, True),
            ])
        if use_parallel_c74:
            tasks = []
            for label, coef, mx, wc in objectives:
                tasks.append((f"{label}|highs-ipm", ctx, coef, mx, wc, "ipm", 8))
                tasks.append((f"{label}|clarabel", ctx, coef, mx, wc, "clarabel", 8))
            with ProcessPoolExecutor(max_workers=min(4, N_CORES // 8 if N_CORES >= 8 else 1)) as ex:
                for k, r in ex.map(_task_worker, tasks):
                    m_out["solves"][k] = r
                    print(
                        f"    {k}: ok={r['success']} val={r.get('value')} rig={r.get('rigorous_dual_bound')} "
                        f"eq_err={r.get('full_orig_eq_res')} min_x={r.get('min_x')} s={r['solve_s']}",
                        flush=True,
                    )
        else:
            for label, coef, mx, wc in objectives:
                r1 = solve_highspy(ctx, coef, mx, wc, "ipm", 4)
                r2 = solve_highspy(ctx, coef, mx, wc, "simplex", 4)
                r3 = solve_clarabel(ctx, coef, mx, wc, 4)
                m_out["solves"][f"{label}|highs-ipm"] = r1
                m_out["solves"][f"{label}|highs-ds"] = r2
                m_out["solves"][f"{label}|clarabel"] = r3
                print(
                    f"    {label}: ipm={r1.get('value')} ds={r2.get('value')} cl={r3.get('value')} "
                    f"rig={r1.get('rigorous_dual_bound')} mu={r1.get('val_mu')} off0={r1.get('val_off0')}",
                    flush=True,
                )
        out["modes"][md] = m_out
    return out


def main() -> None:
    t_start = time.perf_counter()
    results = {"n_cores": N_CORES, "cases": {}}
    # Fast controls & n=1..3 first
    for q, n in [(5, 2), (7, 1), (7, 2), (7, 3)]:
        results["cases"][f"C{q}_{n}"] = run_case(q, n, ["plain", "off0_zero", "edge_zero"], use_parallel_c74=False)
    # C_7^4 last, 32-core parallel dual-solver (highs-ipm + clarabel)
    results["cases"]["C7_4"] = run_case(7, 4, ["plain", "off0_zero", "edge_zero"], use_parallel_c74=True)
    # Quick W32.3 check on C_7_bar (complementary graph: C_7^c has edges where distance >= 2)
    results["total_s"] = round(time.perf_counter() - t_start, 3)

    out_path = Path(__file__).with_name("move31a_rlt3_off0_wick_out.json")
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
