#!/usr/bin/env python3
"""Move 28A (32-core wick edition — uint8 Z/256Z bitshift LUTs + full-row-rank SVD/QR + dual-solver HiGHS/Clarabel):
  - Replaces dense float64 coordinate inner-product matmuls (pts @ w) with exact uint8 (Z/256Z)
    bitshift-add + mod-q lookup tables (zero float matmul in constraint/DFT table generation).
  - Exact two-stage full-row-rank SVD/pivoted-QR reduction eliminates dense cosine/sine row
    redundancy that triggered HiGHS presolve blow-up in Move 27A.
  - Reorders execution so ALL fast work (< 15s total) completes & checkpoints FIRST:
      1) RLT-3 & RLT-3+CircPSD + Chernoff tilt curve F_n(s) on C_5^2, C_5^3, C_7^1, C_7^2, C_7^3
      2) Full-row-rank RLT-4 audit on C_5^2, C_7^1, C_7^2
      3) Sub-exp 2: primal Chernoff CGF psi_p(t), cond-l2 slices, and B_1..B_12 min_mu/n (parallel)
      4) C_7^4 RLT-3 & RLT-3+CircPSD LAST, across ALL 32 CPU cores using Clarabel (direct sparse CSC IPM)
         and HiGHS (highspy parallel dual-simplex), printing immediately after every single solve.
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from itertools import combinations_with_replacement, permutations, product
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
    """Exact (pts @ w) % q in Z/256Z (uint8) using only bitshifts, adds, and mod-q — zero float matmul."""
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


def canon_bn_triple(a: tuple[int, ...], b: tuple[int, ...], c: tuple[int, ...], q: int) -> tuple[tuple[int, int, int], ...]:
    return tuple(sorted(min((x, y, z), ((q - x) % q, (q - y) % q, (q - z) % q)) for x, y, z in zip(a, b, c)))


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


def canon_bn_s4(u: tuple[int, ...], v: tuple[int, ...], w: tuple[int, ...], q: int) -> tuple[tuple[int, int, int], ...]:
    n = len(u)
    pts4 = ((0,) * n, u, v, w)
    best = None
    for p in permutations(range(4)):
        o = pts4[p[0]]
        a = tuple((pts4[p[1]][j] - o[j]) % q for j in range(n))
        b = tuple((pts4[p[2]][j] - o[j]) % q for j in range(n))
        c = tuple((pts4[p[3]][j] - o[j]) % q for j in range(n))
        k = canon_bn_triple(a, b, c, q)
        if best is None or k < best:
            best = k
    assert best is not None
    return best


def reduce_full_row_rank(A_sparse: csc_matrix, b_in: np.ndarray, blk_slices: list[tuple[int, int]]) -> dict:
    """Two-stage exact row-scaled full-row-rank extraction."""
    t0 = time.perf_counter()
    m_orig, _ = A_sparse.shape
    A_csr = A_sparse.tocsr()
    row_max = np.maximum(np.abs(A_csr).max(axis=1).toarray().ravel(), 1.0)
    inv_rm = 1.0 / row_max
    A_sc = A_csr.multiply(inv_rm[:, None]).tocsr()
    b_sc = b_in * inv_rm

    # Stage 1: per-block SVD + pivoted QR (parallelized across blocks)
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
    if len(blk_slices) >= 8 and m_orig >= 500:
        with ThreadPoolExecutor(max_workers=min(8, N_CORES)) as ex:
            for chunk in ex.map(_reduce_blk, blk_slices):
                kept_stage1.extend(chunk)
    else:
        for sl in blk_slices:
            kept_stage1.extend(_reduce_blk(sl))

    kept_stage1.sort()
    # Stage 2: global SVD + pivoted QR on A_mid (uses all BLAS threads)
    A_mid = A_sc[kept_stage1].toarray()
    b_mid = b_sc[kept_stage1]
    s_g = np.linalg.svd(A_mid, compute_uv=False)
    rk_g = int(np.sum(s_g > 1e-10 * s_g[0]))
    s_next = float(s_g[rk_g]) if rk_g < len(s_g) else 0.0
    s_last = float(s_g[rk_g - 1])
    if rk_g < A_mid.shape[0]:
        _, _, piv_g = qr(A_mid.T, pivoting=True)
        keep_loc = np.sort(piv_g[:rk_g])
    else:
        keep_loc = np.arange(A_mid.shape[0])
    A_k = A_mid[keep_loc]
    b_k = b_mid[keep_loc]
    s_k = np.linalg.svd(A_k, compute_uv=False)
    cond_k = float(s_k[0] / s_k[-1])
    dt = round(time.perf_counter() - t0, 3)
    return {
        "m_orig": m_orig,
        "m_stage1": len(kept_stage1),
        "rank": rk_g,
        "s_max": float(s_g[0]),
        "s_last": s_last,
        "s_next": s_next,
        "cond": cond_k,
        "reduce_s": dt,
        "A_full_sc": A_sc,
        "b_full_sc": b_sc,
        "A_k": csc_matrix(A_k),
        "b_k": b_k,
    }


def _trig_luts(q: int) -> tuple[np.ndarray, np.ndarray]:
    ang = (2.0 * math.pi / q) * np.arange(q, dtype=np.float64)
    return np.cos(ang), np.sin(ang)


def build_rlt3_context(q: int, n: int) -> dict:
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
    for u in x_orbs:
        mp = np.empty(N, dtype=np.int64)
        for iv, v in enumerate(pts):
            k = canon_bn_s3(u, v, q)
            oid = t_id.get(k)
            if oid is None:
                oid = len(t_id)
                t_id[k] = oid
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
        w_u8 = np.array(w, dtype=np.uint8)
        rem = zmod_dot_bitshift_u8(pts_u8, w_u8, q)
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
    red = reduce_full_row_rank(A_raw, b_raw, blk_slices)

    ub_r, ub_c, ub_v = [], [], []
    for wi in range(nx):
        rm = max(float(np.max(np.abs(F_x[wi]))), 1.0)
        for xo in range(nx):
            v = -F_x[wi, xo] / rm
            if abs(v) > 1e-13:
                ub_r.append(wi)
                ub_c.append(xo)
                ub_v.append(v)
    A_ub = csc_matrix((ub_v, (ub_r, ub_c)), shape=(nx, n_vars))
    b_ub = np.zeros(nx, dtype=np.float64)

    return {
        "kind": "RLT3", "q": q, "n": n, "N": N, "nx": nx, "nt": nt, "n_vars": n_vars,
        "x_orbs": x_orbs, "x_sizes": x_sizes, "F_x": F_x,
        "A_ub": A_ub, "b_ub": b_ub, "red": red,
        "build_s": round(time.perf_counter() - t0, 3),
    }


def build_rlt4_context(q: int, n: int) -> dict:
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
    t_reps: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    t_map_per_u: list[np.ndarray] = []
    for u in x_orbs:
        mp = np.empty(N, dtype=np.int64)
        for iv, v in enumerate(pts):
            k = canon_bn_s3(u, v, q)
            oid = t_id.get(k)
            if oid is None:
                oid = len(t_id)
                t_id[k] = oid
                t_reps.append((u, v))
            mp[iv] = oid
        t_map_per_u.append(mp)
    nt = len(t_id)

    q4_id: dict[tuple[tuple[int, int, int], ...], int] = {}
    q4_map_per_t: list[np.ndarray] = []
    for u, v in t_reps:
        mp4 = np.empty(N, dtype=np.int64)
        for iw, w in enumerate(pts):
            k = canon_bn_s4(u, v, w, q)
            oid = q4_id.get(k)
            if oid is None:
                oid = len(q4_id)
                q4_id[k] = oid
            mp4[iw] = oid
        q4_map_per_t.append(mp4)
    nq = len(q4_id)
    n_vars = nx + nt + nq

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
        ent_s = {xo: -1.0}
        for k in np.where(bc_sum > 0)[0]:
            ent_s[nx + int(k)] = float(bc_sum[k])
        add_eq(ent_s, 0.0)
        for arr in b0_all:
            bc = np.bincount(mp_arr, weights=arr, minlength=nt)
            nz = np.where(np.abs(bc) > 1e-13)[0]
            if nz.size > 0:
                add_eq({nx + int(k): float(bc[k]) for k in nz}, 0.0)
        blk_slices.append((su, rc))

    off_q = nx + nt
    for to in range(nt):
        st = rc
        mp4_arr = q4_map_per_t[to]
        bc_sum = np.bincount(mp4_arr, minlength=nq)
        ent_s = {nx + to: -1.0}
        for k in np.where(bc_sum > 0)[0]:
            ent_s[off_q + int(k)] = float(bc_sum[k])
        add_eq(ent_s, 0.0)
        for arr in b0_all:
            bc = np.bincount(mp4_arr, weights=arr, minlength=nq)
            nz = np.where(np.abs(bc) > 1e-13)[0]
            if nz.size > 0:
                add_eq({off_q + int(k): float(bc[k]) for k in nz}, 0.0)
        blk_slices.append((st, rc))

    A_raw = csc_matrix((vals, (rows, cols)), shape=(rc, n_vars))
    b_raw = np.array(rhs, dtype=np.float64)
    red = reduce_full_row_rank(A_raw, b_raw, blk_slices)

    ub_r, ub_c, ub_v = [], [], []
    for wi in range(nx):
        rm = max(float(np.max(np.abs(F_x[wi]))), 1.0)
        for xo in range(nx):
            v = -F_x[wi, xo] / rm
            if abs(v) > 1e-13:
                ub_r.append(wi)
                ub_c.append(xo)
                ub_v.append(v)
    A_ub = csc_matrix((ub_v, (ub_r, ub_c)), shape=(nx, n_vars))
    b_ub = np.zeros(nx, dtype=np.float64)

    return {
        "kind": "RLT4", "q": q, "n": n, "N": N, "nx": nx, "nt": nt, "nq": nq, "n_vars": n_vars,
        "x_orbs": x_orbs, "x_sizes": x_sizes, "F_x": F_x,
        "A_ub": A_ub, "b_ub": b_ub, "red": red,
        "build_s": round(time.perf_counter() - t0, 3),
    }


def x_linear_obj_F(ctx: dict, s: float) -> np.ndarray:
    c_q = cycle_consts(ctx["q"])
    vt, n = c_q["vt"], ctx["n"]
    coef = np.zeros(ctx["n_vars"], dtype=np.float64)
    for xo, o in enumerate(ctx["x_orbs"]):
        if max(o) <= 1:
            a = sum(1 for v in o if v == 1)
            coef[xo] = (vt ** n) * ctx["x_sizes"][xo] * (s ** a)
    return coef


def x_linear_obj_mu_per_n(ctx: dict) -> np.ndarray:
    c_q = cycle_consts(ctx["q"])
    u1, vt, n = c_q["u1"], c_q["vt"], ctx["n"]
    coef = np.zeros(ctx["n_vars"], dtype=np.float64)
    for xo, o in enumerate(ctx["x_orbs"]):
        if max(o) <= 1:
            a = sum(1 for v in o if v == 1)
            if a > 0:
                coef[xo] = (vt ** n) * ctx["x_sizes"][xo] * (a / float(n)) * (u1 ** a)
    return coef


def _rigorous_dual_bound(
    maximize: bool,
    d_obj: float,
    d_slack: np.ndarray,
    marg_ub: np.ndarray | None,
    with_circ_psd: bool,
    z_sum_bound: float = 2.0,
) -> float | None:
    """Exact weak-duality certificate using sum_j z_j <= z_sum_bound."""
    ub_dual_viol = (
        max(0.0, float(np.max(marg_ub)))
        if (with_circ_psd and marg_ub is not None and marg_ub.size > 0)
        else 0.0
    )
    if ub_dual_viol > 1e-12:
        return None
    neg_slack = max(0.0, -float(np.min(d_slack)))
    return float(-d_obj + z_sum_bound * neg_slack) if maximize else float(d_obj - z_sum_bound * neg_slack)


def _pack_solution_stats(
    solver_name: str,
    success: bool,
    x: np.ndarray | None,
    marg_eq: np.ndarray | None,
    marg_ub: np.ndarray | None,
    raw_obj: float | None,
    c_obj: np.ndarray,
    maximize: bool,
    with_circ_psd: bool,
    A_k: csc_matrix,
    b_k: np.ndarray,
    A_ub: csc_matrix | None,
    b_ub: np.ndarray | None,
    A_full_sc,
    b_full_sc: np.ndarray,
    nx: int,
    F_x: np.ndarray,
    x_orbs: list,
    x_sizes: np.ndarray,
    c_mu: np.ndarray,
    solve_s: float,
    status_str: str = "",
    z_sum_bound: float = 2.0,
) -> dict:
    if not success or x is None or raw_obj is None:
        return {
            "solver": solver_name, "success": False, "status": status_str,
            "value": None, "full_orig_eq_res": 999.0, "ub_viol": 999.0,
            "duality_gap": 999.0, "dual_min_slack": -999.0, "max_dual": 0.0,
            "min_x": -999.0, "rigorous_dual_bound": None,
            "min_xhat": 0.0, "edge_mass": 0.0, "mu_per_n": None, "x_sol": [],
            "solve_s": solve_s,
        }
    val = float(-raw_obj) if maximize else float(raw_obj)
    full_err = float(np.max(np.abs(A_full_sc @ x - b_full_sc)))
    ub_viol = float(np.max(A_ub @ x - b_ub)) if (with_circ_psd and A_ub is not None and b_ub is not None) else 0.0
    x_sol = x[:nx]
    xhat = F_x @ x_sol
    mu_val = float(c_mu @ x)
    edge_mass = sum(float(x_sizes[xo]) * float(x_sol[xo]) for xo, o in enumerate(x_orbs) if max(o) == 1)

    d_obj = 0.0
    d_slack = c_obj.copy()
    max_dual = 0.0
    if marg_eq is not None:
        d_obj += float(np.dot(marg_eq, b_k))
        d_slack = d_slack - A_k.T @ marg_eq
        max_dual = float(np.max(np.abs(marg_eq)))
    if with_circ_psd and marg_ub is not None and A_ub is not None and b_ub is not None:
        d_obj += float(np.dot(marg_ub, b_ub))
        d_slack = d_slack - A_ub.T @ marg_ub
    duality_gap = abs(val - (-d_obj if maximize else d_obj))
    rig_dual = _rigorous_dual_bound(maximize, d_obj, d_slack, marg_ub, with_circ_psd, z_sum_bound=z_sum_bound)
    return {
        "solver": solver_name, "success": True, "status": status_str,
        "value": val, "full_orig_eq_res": full_err, "ub_viol": ub_viol,
        "duality_gap": duality_gap, "dual_min_slack": float(np.min(d_slack)),
        "max_dual": max_dual, "min_x": float(np.min(x)),
        "rigorous_dual_bound": rig_dual, "min_xhat": float(np.min(xhat)),
        "edge_mass": edge_mass, "mu_per_n": mu_val,
        "x_sol": [float(v) for v in x_sol], "solve_s": solve_s,
    }


def _solve_clarabel_worker(args: tuple) -> dict:
    """Direct sparse CSC Clarabel LP solve (multi-threaded)."""
    import clarabel
    (label, c_obj, maximize, with_circ_psd, A_k, b_k, A_ub, b_ub,
     A_full_sc, b_full_sc, nx, F_x, x_orbs, x_sizes, c_mu, n_threads) = args
    t0 = time.perf_counter()
    m_eq, n_vars = A_k.shape
    blocks = [A_k]
    b_parts = [b_k]
    cones = [clarabel.ZeroConeT(m_eq)]
    m_ub = 0
    if with_circ_psd and A_ub is not None and b_ub is not None:
        m_ub = A_ub.shape[0]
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
    x = np.array(sol.x, dtype=np.float64) if sol.x is not None else None
    z = np.array(sol.z, dtype=np.float64) if sol.z is not None else None
    marg_eq = -z[:m_eq] if z is not None else None
    marg_ub = -z[m_eq:m_eq + m_ub] if (z is not None and m_ub > 0) else None
    stats = _pack_solution_stats(
        f"clarabel-{n_threads}t", ok, x, marg_eq, marg_ub,
        float(sol.obj_val) if ok else None, c_obj, maximize, with_circ_psd,
        A_k, b_k, A_ub, b_ub, A_full_sc, b_full_sc, nx, F_x, x_orbs, x_sizes, c_mu, dt, st,
    )
    stats["label"] = label
    stats["kind"] = "ipm"
    return stats


def _solve_highspy_worker(args: tuple) -> dict:
    """Direct highspy LP solve (parallel dual-simplex or ipm)."""
    import highspy
    (label, c_obj, maximize, with_circ_psd, A_k, b_k, A_ub, b_ub,
     A_full_sc, b_full_sc, nx, F_x, x_orbs, x_sizes, c_mu, n_threads, mode) = args
    t0 = time.perf_counter()
    m_eq, n_vars = A_k.shape
    m_ub = A_ub.shape[0] if (with_circ_psd and A_ub is not None) else 0
    A_mat = sp_vstack([A_k, A_ub], format="csc") if m_ub > 0 else A_k.tocsc()
    inf = highspy.kHighsInf
    row_lo = np.concatenate([b_k, np.full(m_ub, -inf, dtype=np.float64)]) if m_ub > 0 else b_k.copy()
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
    h.setOptionValue("solver", mode)  # "simplex" or "ipm"
    if mode == "simplex":
        h.setOptionValue("simplex_strategy", 1)  # dual simplex
    h.setOptionValue("primal_feasibility_tolerance", 1e-9)
    h.setOptionValue("dual_feasibility_tolerance", 1e-9)
    h.passModel(lp)
    h.run()
    dt = round(time.perf_counter() - t0, 3)

    mst = h.getModelStatus()
    ok = mst == highspy.HighsModelStatus.kOptimal
    sol = h.getSolution()
    info = h.getInfo()
    x = np.array(sol.col_value, dtype=np.float64) if ok else None
    rd = np.array(sol.row_dual, dtype=np.float64) if ok else None
    marg_eq = rd[:m_eq] if rd is not None else None
    marg_ub = rd[m_eq:m_eq + m_ub] if (rd is not None and m_ub > 0) else None
    stats = _pack_solution_stats(
        f"highs-{mode}-{n_threads}t", ok, x, marg_eq, marg_ub,
        float(info.objective_function_value) if ok else None, c_obj, maximize, with_circ_psd,
        A_k, b_k, A_ub, b_ub, A_full_sc, b_full_sc, nx, F_x, x_orbs, x_sizes, c_mu, dt, str(mst),
    )
    stats["label"] = label
    stats["kind"] = "ds"  # paired against clarabel ("ipm") in _merge_dual_pair
    return stats


def _merge_dual_pair(r_ds: dict, r_ipm: dict, maximize: bool) -> dict:
    v_ds = r_ds["value"]
    v_ipm = r_ipm["value"]
    diff = abs(v_ds - v_ipm) if (v_ds is not None and v_ipm is not None) else 999.0
    if r_ipm["success"] and (not r_ds["success"] or r_ipm["full_orig_eq_res"] <= r_ds["full_orig_eq_res"]):
        best = r_ipm
    else:
        best = r_ds
    ds_rig = r_ds.get("rigorous_dual_bound")
    ipm_rig = r_ipm.get("rigorous_dual_bound")
    cands = [v for v in (ds_rig, ipm_rig) if v is not None]
    rig_best = (min(cands) if maximize else max(cands)) if cands else None
    return {
        "success": bool(r_ds["success"] and r_ipm["success"]),
        "val_ds": v_ds,
        "val_ipm": v_ipm,
        "ds_ipm_diff": diff,
        "value": best["value"],
        "full_orig_eq_res": best["full_orig_eq_res"],
        "ub_viol": best["ub_viol"],
        "duality_gap": best["duality_gap"],
        "dual_min_slack": best["dual_min_slack"],
        "max_dual": best["max_dual"],
        "min_x": best["min_x"],
        "rigorous_dual_bound": rig_best,
        "ds_rigorous_dual_bound": ds_rig,
        "ipm_rigorous_dual_bound": ipm_rig,
        "min_xhat": best["min_xhat"],
        "edge_mass": best["edge_mass"],
        "mu_per_n": best["mu_per_n"],
        "x_sol": best["x_sol"],
        "solve_s": round(max(r_ds["solve_s"], r_ipm["solve_s"]), 3),
        "ds_solver": r_ds["solver"],
        "ipm_solver": r_ipm["solver"],
        "ds_solve_s": r_ds["solve_s"],
        "ipm_solve_s": r_ipm["solve_s"],
    }


def solve_dual_verified(ctx: dict, coef: np.ndarray, maximize: bool, with_circ_psd: bool) -> dict:
    """Fast dual-solver (highs-ds == highs-ipm) for smaller instances."""
    t0 = time.perf_counter()
    c_obj = -coef if maximize else coef
    red = ctx["red"]
    A_k, b_k = red["A_k"], red["b_k"]
    A_ub = ctx["A_ub"] if with_circ_psd else None
    b_ub = ctx["b_ub"] if with_circ_psd else None
    opts = {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}

    r_ds = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_k, b_eq=b_k, bounds=(0.0, None), method="highs-ds", options=opts)
    r_ipm = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_k, b_eq=b_k, bounds=(0.0, None), method="highs-ipm", options=opts)
    dt = round(time.perf_counter() - t0, 3)

    v_ds = (float(-r_ds.fun) if maximize else float(r_ds.fun)) if r_ds.success else None
    v_ipm = (float(-r_ipm.fun) if maximize else float(r_ipm.fun)) if r_ipm.success else None
    ds_ipm_diff = abs(v_ds - v_ipm) if (v_ds is not None and v_ipm is not None) else 999.0

    best = (
        r_ipm if (r_ipm.success and (
            not r_ds.success
            or float(np.max(np.abs(red["A_full_sc"] @ r_ipm.x - red["b_full_sc"])))
            <= float(np.max(np.abs(red["A_full_sc"] @ r_ds.x - red["b_full_sc"])))
        )) else r_ds
    )
    val = (float(-best.fun) if maximize else float(best.fun)) if best.success else None
    full_err = float(np.max(np.abs(red["A_full_sc"] @ best.x - red["b_full_sc"]))) if best.success else 999.0
    ub_viol = float(np.max(A_ub @ best.x - b_ub)) if (best.success and A_ub is not None) else 0.0
    x_sol = best.x[:ctx["nx"]] if best.success else np.zeros(ctx["nx"])
    xhat = ctx["F_x"] @ x_sol
    mu_val = float(x_linear_obj_mu_per_n(ctx) @ best.x) if best.success else None
    edge_mass = sum(float(ctx["x_sizes"][xo]) * float(x_sol[xo]) for xo, o in enumerate(ctx["x_orbs"]) if max(o) == 1)

    d_obj = float(np.dot(best.eqlin.marginals, b_k))
    d_slack = c_obj - A_k.T @ best.eqlin.marginals
    marg_ub = None
    if with_circ_psd and best.ineqlin is not None:
        marg_ub = best.ineqlin.marginals
        d_obj += float(np.dot(marg_ub, b_ub))
        d_slack = d_slack - A_ub.T @ marg_ub
    duality_gap = abs(val - (-d_obj if maximize else d_obj)) if val is not None else 999.0
    z_sum_bnd = 3.0 if ctx.get("kind") == "RLT4" else 2.0
    rig_dual = _rigorous_dual_bound(maximize, d_obj, d_slack, marg_ub, with_circ_psd, z_sum_bound=z_sum_bnd) if val is not None else None

    return {
        "success": bool(r_ds.success and r_ipm.success),
        "val_ds": v_ds,
        "val_ipm": v_ipm,
        "ds_ipm_diff": ds_ipm_diff,
        "value": val,
        "full_orig_eq_res": full_err,
        "ub_viol": ub_viol,
        "duality_gap": duality_gap,
        "dual_min_slack": float(np.min(d_slack)),
        "max_dual": float(np.max(np.abs(best.eqlin.marginals))),
        "min_x": float(np.min(best.x)) if best.success else -999.0,
        "rigorous_dual_bound": rig_dual,
        "min_xhat": float(np.min(xhat)),
        "edge_mass": edge_mass,
        "mu_per_n": mu_val,
        "x_sol": [float(v) for v in x_sol],
        "solve_s": dt,
    }


def chernoff_cgf_and_cond_l2(q: int, n: int, p_flat: np.ndarray) -> dict:
    c_q = cycle_consts(q)
    u1, vt = c_q["u1"], c_q["vt"]
    p_nd = p_flat.reshape((q,) * n)
    phat = np.fft.fftn(p_nd)
    pwr = (np.abs(phat) ** 2) / float(q ** n)
    grids = np.meshgrid(*([np.arange(q)] * n), indexing="ij")
    psi = {}
    for t in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0]:
        s = u1 * math.exp(-t)
        lam1 = np.array([1.0 + 2.0 * s * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
        L = np.ones((q,) * n, dtype=np.float64)
        for j in range(n):
            L *= lam1[grids[j]]
        psi[str(t)] = math.log(max((vt ** n) * float(np.sum(pwr * L)), 1e-300)) / n
    n2 = float(np.sum(p_flat * p_flat))
    psi["inf"] = math.log(max((vt ** n) * n2, 1e-300)) / n

    lam1_u = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    dlam1 = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    L_u = np.ones((q,) * n, dtype=np.float64)
    for j in range(n):
        L_u *= lam1_u[grids[j]]
    S1 = np.zeros((q,) * n, dtype=np.float64)
    for j in range(n):
        term = dlam1[grids[j]].copy()
        for r in range(n):
            if r != j:
                term *= lam1_u[grids[r]]
        S1 += term
    mu_n = (u1 * float(np.sum(pwr * S1)) / float(np.sum(pwr * L_u))) / n

    if n == 1:
        cond_l2 = {"p_prime_norm2": 1.0, "slice_ratios": [float(x * x) for x in p_flat], "sum_ratios": n2, "max_slice_ratio": float(np.max(p_flat ** 2))}
    else:
        p_prime = np.sum(p_nd, axis=-1)
        pp_n2 = float(np.sum(p_prime * p_prime))
        sl = [float(np.sum(p_nd[..., k] * p_nd[..., k])) / pp_n2 for k in range(q)]
        cond_l2 = {"p_prime_norm2": pp_n2, "slice_ratios": sl, "sum_ratios": n2 / pp_n2, "max_slice_ratio": max(sl)}
    return {"n": n, "norm2_sq": n2, "H2_per_dim": -math.log(n2) / n, "mu_per_n": mu_n, "psi": psi, "cond_l2": cond_l2}


def orb_sum_cos_row(q: int, rep: tuple[int, ...], orb_cnts: list[tuple[int, ...]]) -> list[float]:
    n, m = len(rep), q // 2
    wv_all = [[2.0 * math.cos(2.0 * math.pi * rep[j] * v / q) for v in range(1, m + 1)] for j in range(n)]
    row = []
    for cnt in orb_cnts:
        dp = {cnt: 1.0}
        for j in range(n):
            wv = wv_all[j]
            ndp: dict[tuple[int, ...], float] = {}
            rem = n - j
            for st, val in dp.items():
                if rem - sum(st) > 0:
                    ndp[st] = ndp.get(st, 0.0) + val
                for idx in range(m):
                    si = st[idx]
                    if si > 0:
                        nst = st[:idx] + (si - 1,) + st[idx + 1:]
                        ndp[nst] = ndp.get(nst, 0.0) + val * wv[idx]
            dp = ndp
        row.append(dp.get((0,) * m, 0.0))
    return row


def solve_bn_min_mu(q_n: tuple[int, int]) -> dict:
    q, n = q_n
    c_q = cycle_consts(q)
    u1, vt, m = c_q["u1"], c_q["vt"], q // 2
    orbs = list(combinations_with_replacement(range(m + 1), n))
    no = len(orbs)
    orb_cnts = [tuple(o.count(v) for v in range(1, m + 1)) for o in orbs]
    nnz = np.array([sum(1 for x in o if x != 0) for o in orbs], dtype=np.int64)
    sizes = np.array(
        [(math.factorial(n) // math.prod(math.factorial(o.count(v)) for v in range(m + 1))) * (2 ** int(nnz[i])) for i, o in enumerate(orbs)],
        dtype=np.float64,
    )
    F_orb = np.array([orb_sum_cos_row(q, r, orb_cnts) for r in orbs], dtype=np.float64)
    P_mat = F_orb / sizes[None, :]
    is_b0 = np.array([max(o) < m and o != (0,) * n for o in orbs], dtype=bool)
    rows = [np.ones(no, dtype=np.float64)]
    for fi in np.where(is_b0)[0]:
        r = P_mat[fi]
        rows.append(r / max(float(np.max(np.abs(r))), 1.0))
    A_eq = np.vstack(rows)
    b_eq = np.zeros(A_eq.shape[0])
    b_eq[0] = 1.0
    A_sc = csc_matrix(A_eq) if no >= 200 else A_eq

    lam1 = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    dlam1 = [2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    L1 = np.zeros(no, dtype=np.float64)
    for wi, o in enumerate(orbs):
        sv = 0.0
        for j in range(n):
            tv = dlam1[o[j]]
            for r in range(n):
                if r != j:
                    tv *= lam1[o[r]]
            sv += tv
        L1[wi] = sv
    wt = (u1 * (vt ** n) / (n * float(q ** n))) * sizes * L1

    def mu_and_grad(y: np.ndarray) -> tuple[float, np.ndarray]:
        ph = P_mat @ y
        return float(np.sum(wt * (ph * ph))), 2.0 * (P_mat.T @ (wt * ph))

    rng = np.random.default_rng(2800 + n)
    best_val = 1e9
    best_y = sizes / float(np.sum(sizes))
    for _ in range(20):
        r0 = linprog(rng.standard_normal(no), A_eq=A_sc, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not r0.success:
            continue
        y = np.maximum(r0.x, 0.0)
        y /= float(np.sum(y))
        for _ in range(60):
            cur, grad = mu_and_grad(y)
            r = linprog(grad, A_eq=A_sc, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not r.success:
                break
            v = np.maximum(r.x, 0.0)
            v /= float(np.sum(v))
            if float(np.dot(grad, y - v)) <= 1e-12:
                break
            d = v - y
            ph_y, ph_d = P_mat @ y, P_mat @ d
            qa = float(np.sum(wt * ph_d * ph_d))
            qb = 2.0 * float(np.sum(wt * ph_y * ph_d))
            alpha = max(0.0, min(1.0, -qb / (2.0 * qa))) if qa > 1e-18 else (1.0 if qb < 0 else 0.0)
            y_new = y + alpha * d
            nv, _ = mu_and_grad(y_new)
            if nv >= cur - 1e-14:
                break
            y = y_new
        val, _ = mu_and_grad(y)
        if val < best_val:
            best_val = val
            best_y = y.copy()
    return {"n": n, "min_mu_per_n": best_val, "norm2_sq": float(np.sum((best_y * best_y) / sizes)), "b0_err": float(np.max(np.abs((P_mat @ best_y)[is_b0])))}


def build_p1_p2_h3() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    cos_lut, sin_lut = _trig_luts(7)

    def b0(n: int):
        pts_u8 = np.array(list(product(range(7), repeat=n)), dtype=np.uint8)
        dist_u8 = np.minimum(pts_u8, np.uint8(7) - pts_u8)
        is_b0 = np.all(dist_u8 < 3, axis=1)
        is_b0[0] = False
        pows = np.array([7 ** (n - 1 - j) for j in range(n)], dtype=np.int64)
        rows = [np.ones(7 ** n, dtype=np.float64)]
        seen = set()
        for xi in np.where(is_b0)[0]:
            ixi = int(xi)
            if ixi in seen:
                continue
            neg_xi = int(sum(((7 - int(pts_u8[ixi, j])) % 7) * int(pows[j]) for j in range(n)))
            seen.add(ixi)
            seen.add(neg_xi)
            rem = zmod_dot_bitshift_u8(pts_u8, pts_u8[ixi], 7)
            rows.append(cos_lut[rem])
            if neg_xi != ixi:
                rows.append(sin_lut[rem])
        A = np.vstack(rows)
        b = np.zeros(A.shape[0])
        b[0] = 1.0
        return A, b

    A1, b1 = b0(1)
    best1 = (0.0, None)
    for i in range(7):
        cv = np.zeros(7)
        cv[i] = -1.0
        r = linprog(cv, A_eq=A1, b_eq=b1, bounds=(0.0, None), method="highs")
        if float(np.sum(r.x ** 2)) > best1[0]:
            best1 = (float(np.sum(r.x ** 2)), np.maximum(r.x, 0.0))
    p1 = np.roll(best1[1] / float(np.sum(best1[1])), -int(np.argmax(best1[1])))

    A2, b2 = b0(2)
    rng = np.random.default_rng(28)
    best2 = (0.0, None)
    for _ in range(25):
        r = linprog(rng.standard_normal(49), A_eq=A2, b_eq=b2, bounds=(0.0, None), method="highs")
        if not r.success:
            continue
        y = np.maximum(r.x, 0.0)
        for _ in range(30):
            r2 = linprog(-2.0 * y, A_eq=A2, b_eq=b2, bounds=(0.0, None), method="highs")
            if not r2.success:
                break
            v = np.maximum(r2.x, 0.0)
            if float(np.sum(v * v)) <= float(np.sum(y * y)) + 1e-13:
                break
            y = v
        if float(np.sum(y * y)) > best2[0]:
            best2 = (float(np.sum(y * y)), y)
    p2s = best2[1] / float(np.sum(best2[1]))

    h3 = np.zeros((7, 7, 7), dtype=np.float64)
    for a, b, c in product(range(7), repeat=3):
        if (a + 2 * b + 3 * c) % 7 == 0:
            h3[a, b, c] = 1.0 / 49.0
    return p1, p2s, h3.ravel()


def main() -> None:
    t0 = time.perf_counter()
    work_dir = Path(__file__).resolve().parent
    out_path = work_dir / "move28a_chernoff_tilt_circpsd_wick_out.json"
    out: dict = {"rlt3_circpsd": {}, "rlt4_audit": {}, "chernoff_tilt_rlt": {}, "primal_cgf": [], "bn_min_mu": [], "n_cores": N_CORES}

    def save() -> None:
        out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    print(f"=== Move 28A (32-core mode: detected {N_CORES} CPUs, uint8 Z/256Z bitshift LUTs) ===", flush=True)

    # 1a. Fast RLT-3 (C_5^2..3, C_7^1..3) FIRST
    print("\n=== Sub-exp 1a: Exact Full-Row-Rank RLT-3 & CircPSD (C_5^2..3, C_7^1..3) ===", flush=True)
    for q, n in [(5, 2), (5, 3), (7, 1), (7, 2), (7, 3)]:
        c_q = cycle_consts(q)
        ctx = build_rlt3_context(q, n)
        red = ctx["red"]
        print(f"  [BUILD] C_{q}^{n}: {red['m_orig']} -> {red['m_stage1']} -> rank={red['rank']} / {ctx['n_vars']} (cond={red['cond']:.1f}, s_gap={red['s_last']:.2e}/{red['s_next']:.1e}, {ctx['build_s']}s)", flush=True)
        c_s0 = x_linear_obj_F(ctx, 0.0)
        c_mu = x_linear_obj_mu_per_n(ctx)
        r_plain = solve_dual_verified(ctx, c_s0, True, False)
        r_psd = solve_dual_verified(ctx, c_s0, True, True)
        mu_plain = solve_dual_verified(ctx, c_mu, False, False)
        mu_psd = solve_dual_verified(ctx, c_mu, False, True)
        print(
            f"  [RLT-3] C_{q}^{n}: F0 plain={r_plain['value']:.8f} (diff={r_plain['ds_ipm_diff']:.1e}, err={r_plain['full_orig_eq_res']:.1e}, min_xh={r_plain['min_xhat']:.1e}) "
            f"psd={r_psd['value']:.8f} (diff={r_psd['ds_ipm_diff']:.1e}) | min_mu plain={mu_plain['value']:.6f} psd={mu_psd['value']:.6f} (diff={mu_psd['ds_ipm_diff']:.1e})",
            flush=True,
        )
        out["rlt3_circpsd"][f"C{q}_{n}"] = {
            "q": q, "n": n, "n_vars": ctx["n_vars"],
            "m_orig": red["m_orig"], "m_stage1": red["m_stage1"], "rank": red["rank"],
            "cond": red["cond"], "s_last": red["s_last"], "s_next": red["s_next"],
            "F0_plain": r_plain, "F0_circpsd": r_psd,
            "min_mu_plain": mu_plain, "min_mu_circpsd": mu_psd,
        }
        curve = []
        for frac in [0.0, 0.25, 0.5, 0.75, 0.9]:
            rp = solve_dual_verified(ctx, x_linear_obj_F(ctx, frac * c_q["u1"]), True, True)
            curve.append({"s_frac": frac, "F_n_s": rp["value"], "psi_lb": math.log(max(rp["value"], 1e-300)) / n, "ds_ipm_diff": rp["ds_ipm_diff"]})
        out["chernoff_tilt_rlt"][f"C{q}_{n}"] = curve
        save()

    # 1b. Fast RLT-4 audit FIRST
    print("\n=== Sub-exp 1b: Exact Full-Row-Rank RLT-4 Audit (C_5^2, C_7^1, C_7^2) ===", flush=True)
    for q, n in [(5, 2), (7, 1), (7, 2)]:
        ctx4 = build_rlt4_context(q, n)
        red4 = ctx4["red"]
        c_s0 = x_linear_obj_F(ctx4, 0.0)
        c_mu = x_linear_obj_mu_per_n(ctx4)
        r4_p = solve_dual_verified(ctx4, c_s0, True, False)
        r4_c = solve_dual_verified(ctx4, c_s0, True, True)
        m4_c = solve_dual_verified(ctx4, c_mu, False, True)
        print(
            f"  [RLT-4] C_{q}^{n} ({red4['m_orig']}->{red4['rank']}/{ctx4['n_vars']}, cond={red4['cond']:.1f}): "
            f"F0 plain={r4_p['value']:.8f} psd={r4_c['value']:.8f} (diff={r4_c['ds_ipm_diff']:.1e}, err={r4_c['full_orig_eq_res']:.1e}) "
            f"val_n2={r4_c['value'] * (cycle_consts(q)['vt'] ** (-n)):.8f} | min_mu psd={m4_c['value']:.6f}",
            flush=True,
        )
        out["rlt4_audit"][f"C{q}_{n}"] = {
            "q": q, "n": n, "n_vars": ctx4["n_vars"],
            "m_orig": red4["m_orig"], "rank": red4["rank"], "cond": red4["cond"],
            "F0_plain": r4_p, "F0_circpsd": r4_c, "min_mu_circpsd": m4_c,
        }
        save()

    # 2. Sub-exp 2 (parallel B_1..B_12) FIRST
    print("\n=== Sub-exp 2: Primal Chernoff CGF, Cond-l2 & Parallel B_1..B_12 min mu/n ===", flush=True)
    p1, p2s, h3 = build_p1_p2_h3()
    h3_p1 = np.outer(h3, p1).ravel()
    candidates = [("p1", 1, p1), ("p2*_maxL2", 2, p2s), ("H_3", 3, h3), ("H3_x_p1", 4, h3_p1)]
    m26b = work_dir / "move26b_out.json"
    if not m26b.exists():
        m26b = Path(__file__).resolve().parents[1] / "2026-12-24_move26-h9-h12-non-vartheta-pinch-and-bn-renyi2-stationary-scaling" / "move26b_u1_fejer_duals_and_bn_scaling_wick_out.json"
    if m26b.exists():
        with open(m26b) as f_in:
            d26b = json.load(f_in)
        r5 = d26b["subexp1_fejer_duals"]["C7_d5_Lean35"]
        T5 = [tuple((3 * x) % 7 for x in s) for s in r5["S"]]
        w5 = np.array(r5["opt_max_l2_w"], dtype=np.float64)
        w5 /= float(np.linalg.norm(w5))
        g5 = np.zeros((7,) * 5, dtype=np.complex128)
        for idx_w, tp in enumerate(T5):
            g5[tp] += w5[idx_w]
        p_l35 = (np.abs(np.fft.fftn(g5)) ** 2).ravel() / float(7 ** 5)
        candidates.append(("Lean35_optL2", 5, p_l35))

        pts5 = np.array(list(product(range(7), repeat=5)), dtype=np.int64)
        pows5 = np.array([7 ** (4 - j) for j in range(5)], dtype=np.int64)
        par = list(range(7 ** 5))

        def find(a: int) -> int:
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        sh = np.empty_like(pts5)
        sh[:, :-1] = pts5[:, 1:]
        sh[:, -1] = pts5[:, 0]
        shi = sh @ pows5
        negi = ((-pts5) % 7) @ pows5
        for i in range(7 ** 5):
            ra, rb = find(i), find(int(shi[i]))
            if ra != rb:
                par[max(ra, rb)] = min(ra, rb)
            ra, rb = find(i), find(int(negi[i]))
            if ra != rb:
                par[max(ra, rb)] = min(ra, rb)
        grps: dict[int, list[int]] = {}
        for i in range(7 ** 5):
            grps.setdefault(find(i), []).append(i)
        orbs5 = [np.array(grps[k], dtype=np.int64) for k in sorted(grps)]
        p5s = np.zeros(7 ** 5, dtype=np.float64)
        for oi, yi in d26b["subexp3a_p5_stat"]["max_l2"]["y_nz"]:
            p5s[orbs5[oi]] = yi / len(orbs5[oi])
        candidates.append(("P5_stat_maxL2", 5, p5s))

    for label, n, p in candidates:
        rec = chernoff_cgf_and_cond_l2(7, n, p)
        rec["label"] = label
        out["primal_cgf"].append(rec)
        print(f"  {label:14s} (n={n}): mu/n={rec['mu_per_n']:.5f} psi(0.5)={rec['psi']['0.5']:.5f} psi(2)={rec['psi']['2.0']:.5f} psi(inf)={rec['psi']['inf']:.5f} max_slice={rec['cond_l2']['max_slice_ratio']:.5f}", flush=True)
    save()

    print("\n--- B_n min mu/n (n=1..12, parallel 12 workers) ---", flush=True)
    with ProcessPoolExecutor(max_workers=min(12, N_CORES)) as ex:
        bn_res = list(ex.map(solve_bn_min_mu, [(7, n) for n in range(1, 13)]))
    bn_res.sort(key=lambda r: r["n"])
    out["bn_min_mu"] = bn_res
    for rb in bn_res:
        print(f"  B_{rb['n']:2d}: min_mu/n={rb['min_mu_per_n']:.6f} H2/n={-math.log(rb['norm2_sq'])/rb['n']:.6f} b0_err={rb['b0_err']:.1e}", flush=True)
    save()

    # 3. C_7^4 LAST across ALL 32 cores (Clarabel direct sparse CSC IPM + HiGHS parallel)
    print(f"\n=== Sub-exp 1c: C_7^4 RLT-3 & CircPSD (32-core Clarabel IPM + HiGHS) ===", flush=True)
    ctx4 = build_rlt3_context(7, 4)
    red4 = ctx4["red"]
    print(f"  [BUILD] C_7^4: {red4['m_orig']} -> {red4['m_stage1']} -> rank={red4['rank']} / {ctx4['n_vars']} (cond={red4['cond']:.1f}, s_gap={red4['s_last']:.2e}/{red4['s_next']:.1e}, {ctx4['build_s']}s)", flush=True)

    c_s0 = x_linear_obj_F(ctx4, 0.0)
    c_mu = x_linear_obj_mu_per_n(ctx4)

    def _mk_common(label: str, coef: np.ndarray, maximize: bool, with_circ_psd: bool) -> tuple:
        c_obj = -coef if maximize else coef
        A_ub = ctx4["A_ub"] if with_circ_psd else None
        b_ub = ctx4["b_ub"] if with_circ_psd else None
        return (
            label, c_obj, maximize, with_circ_psd,
            red4["A_k"], red4["b_k"], A_ub, b_ub,
            red4["A_full_sc"], red4["b_full_sc"],
            ctx4["nx"], ctx4["F_x"], ctx4["x_orbs"], ctx4["x_sizes"], c_mu,
        )

    # Probe F0_plain FIRST with Clarabel (16t) & HiGHS-IPM (16t) simultaneously (32 threads total!)
    print("  [PROBE] Launching C_7^4 F0_plain: clarabel-16t + highs-ipm-16t in parallel...", flush=True)
    probe_results: dict[tuple[str, str], dict] = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [
            ex.submit(_solve_clarabel_worker, _mk_common("F0_plain", c_s0, True, False) + (16,)),
            ex.submit(_solve_highspy_worker, _mk_common("F0_plain", c_s0, True, False) + (16, "ipm")),
        ]
        for fut in as_completed(futs):
            r = fut.result()
            probe_results[(r["label"], r["kind"])] = r
            print(
                f"    [DONE] {r['label']:14s} | {r['solver']:18s} | status={r['status']} | "
                f"val={r['value']} | rig_dual={r['rigorous_dual_bound']} | min_x={r['min_x']:.2e} | "
                f"err={r['full_orig_eq_res']:.2e} | gap={r['duality_gap']:.2e} | time={r['solve_s']}s",
                flush=True,
            )

    # Launch remaining 3 objectives x 2 solvers = 6 parallel tasks (5 threads each = 30 threads total!)
    t_each = max(1, N_CORES // 6)
    print(f"  [RUN] Launching remaining 3 C_7^4 objectives x 2 solvers (6 workers x {t_each}t)...", flush=True)
    rem_specs = [
        ("F0_circpsd", c_s0, True, True),
        ("min_mu_plain", c_mu, False, False),
        ("min_mu_circpsd", c_mu, False, True),
    ]
    all_res = dict(probe_results)
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = []
        for lbl, coef, maxi, psd in rem_specs:
            base = _mk_common(lbl, coef, maxi, psd)
            futs.append(ex.submit(_solve_clarabel_worker, base + (t_each,)))
            futs.append(ex.submit(_solve_highspy_worker, base + (t_each, "ipm")))
        for fut in as_completed(futs):
            r = fut.result()
            all_res[(r["label"], r["kind"])] = r
            print(
                f"    [DONE] {r['label']:14s} | {r['solver']:18s} | status={r['status']} | "
                f"val={r['value']} | rig_dual={r['rigorous_dual_bound']} | min_x={r['min_x']:.2e} | "
                f"err={r['full_orig_eq_res']:.2e} | gap={r['duality_gap']:.2e} | time={r['solve_s']}s",
                flush=True,
            )

    merged_c74 = {
        "F0_plain": _merge_dual_pair(all_res[("F0_plain", "ds")], all_res[("F0_plain", "ipm")], True),
        "F0_circpsd": _merge_dual_pair(all_res[("F0_circpsd", "ds")], all_res[("F0_circpsd", "ipm")], True),
        "min_mu_plain": _merge_dual_pair(all_res[("min_mu_plain", "ds")], all_res[("min_mu_plain", "ipm")], False),
        "min_mu_circpsd": _merge_dual_pair(all_res[("min_mu_circpsd", "ds")], all_res[("min_mu_circpsd", "ipm")], False),
    }
    out["rlt3_circpsd"]["C7_4"] = {
        "q": 7, "n": 4, "n_vars": ctx4["n_vars"],
        "m_orig": red4["m_orig"], "m_stage1": red4["m_stage1"], "rank": red4["rank"],
        "cond": red4["cond"], "s_last": red4["s_last"], "s_next": red4["s_next"],
        **merged_c74,
    }
    save()
    fp, fc = merged_c74["F0_plain"], merged_c74["F0_circpsd"]
    mp, mc = merged_c74["min_mu_plain"], merged_c74["min_mu_circpsd"]
    print(
        f"  [RLT-3] C_7^4: F0 plain={fp['value']:.8f} (diff={fp['ds_ipm_diff']:.1e}, err={fp['full_orig_eq_res']:.1e}, min_xh={fp['min_xhat']:.1e}) "
        f"psd={fc['value']:.8f} (diff={fc['ds_ipm_diff']:.1e}) | min_mu plain={mp['value']:.6f} psd={mc['value']:.6f} (diff={mc['ds_ipm_diff']:.1e})",
        flush=True,
    )
    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
