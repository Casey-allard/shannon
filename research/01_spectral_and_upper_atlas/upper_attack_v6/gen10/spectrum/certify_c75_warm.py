#!/usr/bin/env python3
"""Warm-started chained SCS certifier for C_7^{x 5} (16,807 verts) Chebyshev-slack max t."""
from __future__ import annotations

import ctypes
import itertools
import json
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import scs

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/spectrum")
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum")
from verify_gen9_spectrum import THETA7, COS7, pack_svec, unpack_svec
from verify_gen10_spectrum import build_sparse_perm_irrep_bases_5, load_c75_lib


def build_c75_cheby(k_list: list[int], c_weight: float, target_val: float | None = None):
    t0 = time.perf_counter()
    n = 5; th5 = (THETA7 ** 5) if target_val is None else float(target_val)
    pts = list(itertools.product(range(7), repeat=n))
    def canon_bn(v): return tuple(sorted(min(c, 7 - c) for c in v))
    types_all = sorted({canon_bn(p) for p in pts})
    ne_types = [t for t in types_all if t != (0,) * n and not all(c <= 1 for c in t)]
    nt_idx = {t: i for i, t in enumerate(ne_types)}; n_ne = len(ne_types)
    F = np.array(types_all, dtype=np.int64)
    E_mat = np.zeros((len(types_all), n_ne)); osz_ne = np.zeros(n_ne)
    for j, t in enumerate(ne_types):
        vt = [p for p in pts if canon_bn(p) == t]; osz_ne[j] = len(vt)
        E_mat[:, j] = np.sum(COS7[(F @ np.array(vt, dtype=np.int64).T) % 7], axis=1)
    rep_to_nt = np.full(1024, -1, dtype=np.int32)
    for t, idx in nt_idx.items():
        rep_to_nt[(((t[0] * 4 + t[1]) * 4 + t[2]) * 4 + t[3]) * 4 + t[4]] = idx
    orb_reps = [r for r in itertools.product(range(4), repeat=n) if any(r) and not all(c <= 1 for c in r)]

    lib = load_c75_lib()
    lib.reset_c75_state(); sdp_sizes = []; bnames = []; row_off_c = ctypes.c_int64(0)
    for k in k_list:
        s = (1,) * (n - k) + (-1,) * k
        sec_reps = [rep for rep in orb_reps if not any(rep[r] == 0 and s[r] == -1 for r in range(n))]
        has_orig = (k == 0); d_sec = len(sec_reps) + (1 if has_orig else 0)
        blks = build_sparse_perm_irrep_bases_5(sec_reps, has_orig, n - k, k)
        flat_reps = np.empty((d_sec, 5), dtype=np.int32)
        if has_orig:
            flat_reps[0, :] = -1; flat_reps[1:, :] = np.array(sec_reps, dtype=np.int32)
        else:
            flat_reps[:, :] = np.array(sec_reps, dtype=np.int32)
        n_blks = len(blks); blk_rks = np.array([Q.shape[1] for _, _, Q in blks], dtype=np.int32)
        sdp_sizes.extend(blk_rks.tolist()); bnames.extend([f"k{k}_{nm}" for nm, _, _ in blks])
        row_offs = np.empty(n_blks * (d_sec + 1), dtype=np.int32)
        cols_list, vals_list = [], []; nnz_acc = 0
        for bi, (_, _, Q) in enumerate(blks):
            row_offs[bi * (d_sec + 1):(bi + 1) * (d_sec + 1)] = Q.indptr + nnz_acc
            cols_list.append(Q.indices.astype(np.int32))
            vals_list.append(Q.data.astype(np.float64))
            nnz_acc += Q.nnz
        lib.build_sector_c75(
            k, 1, n_ne, d_sec,
            flat_reps.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            rep_to_nt.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            n_blks, blk_rks.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            row_offs.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            np.concatenate(cols_list).ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            np.concatenate(vals_list).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(row_off_c),
        )
    n_tri = lib.get_n_tri(); nnz_sdp = lib.get_nnz(); b_sdp_len = lib.get_b_len()
    n_x = n_ne + n_tri; n_vars = n_x + 1; t_col = n_x; n_eig = len(types_all)
    sat_row_idx = n_x + n_eig; n_lin = n_x + n_eig + 2

    sdp_rows = np.ctypeslib.as_array(lib.get_rows_ptr(), shape=(nnz_sdp,)).astype(np.int64) + n_lin
    sdp_cols = np.ctypeslib.as_array(lib.get_cols_ptr(), shape=(nnz_sdp,)).astype(np.int64)
    sdp_vals = np.ctypeslib.as_array(lib.get_vals_ptr(), shape=(nnz_sdp,)).copy()
    b_sdp = np.ctypeslib.as_array(lib.get_b_ptr(), shape=(b_sdp_len,)).copy()
    lin_r1 = np.arange(n_x, dtype=np.int64); lin_c1 = np.arange(n_x, dtype=np.int64); lin_v1 = np.full(n_x, -1.0)
    ei, ej = np.nonzero(np.abs(E_mat) > 1e-13)
    sat_r = np.full(n_ne, sat_row_idx, dtype=np.int64); sat_c = np.arange(n_ne, dtype=np.int64); sat_v = -osz_ne / 400.0
    cap_r = np.array([n_x + n_eig + 1], dtype=np.int64); cap_c = np.array([t_col], dtype=np.int64); cap_v = np.array([1.0])
    t_rows_list = []; off = n_lin
    for rk in sdp_sizes:
        t_rows_list.extend([off + j * (2 * rk - j + 1) // 2 for j in range(rk)])
        off += rk * (rk + 1) // 2
    A_csc = sp.csc_matrix(
        (np.concatenate([lin_v1, -E_mat[ei, ej], sat_v, cap_v, sdp_vals, np.ones(len(t_rows_list))]),
         (np.concatenate([lin_r1, n_x + ei.astype(np.int64), sat_r, cap_r, sdp_rows, np.array(t_rows_list, dtype=np.int64)]),
          np.concatenate([lin_c1, ej.astype(np.int64), sat_c, cap_c, sdp_cols, np.full(len(t_rows_list), t_col, dtype=np.int64)]))),
        shape=(n_lin + int(b_sdp_len), n_vars),
    )
    b_vec = np.concatenate([np.zeros(n_x), np.ones(n_eig), np.array([-(th5 - 1.0) / 400.0, 1.0]), b_sdp])
    c_vec = np.zeros(n_vars); c_vec[t_col] = -c_weight
    print(f"Built k={k_list} in {time.perf_counter()-t0:.2f}s (vars={n_x:,}, blks={len(sdp_sizes)}, nnz={A_csc.nnz:,})", flush=True)
    return A_csc, b_vec, c_vec, n_lin, sdp_sizes, bnames, n_x, n_ne, sat_row_idx, E_mat, osz_ne


def project_exact_lovasz_face(x_ne_raw: np.ndarray, E_mat: np.ndarray, osz_ne: np.ndarray, th5: float) -> np.ndarray:
    """Exact L1 projection of x_ne onto {x>=0, 1 + E x >= 0, 1 + osz.x == th5} via HiGHS (1e-15)."""
    n_ne = len(x_ne_raw)
    # Variables: [x_ne (n_ne), d (n_ne)] minimizing sum(d) s.t. -d <= x_ne - x_raw <= d
    c = np.concatenate([np.zeros(n_ne), np.ones(n_ne)])
    A_ub = np.vstack([
        np.hstack([-E_mat, np.zeros((E_mat.shape[0], n_ne))]),
        np.hstack([np.eye(n_ne), -np.eye(n_ne)]),
        np.hstack([-np.eye(n_ne), -np.eye(n_ne)]),
    ])
    b_ub = np.concatenate([np.ones(E_mat.shape[0]), x_ne_raw, -x_ne_raw])
    A_eq = np.hstack([osz_ne[None, :], np.zeros((1, n_ne))])
    b_eq = np.array([th5 - 1.0])
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs",
                  options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10})
    assert res.success, res.message
    return np.maximum(res.x[:n_ne], 0.0)


def main():
    cfg = json.loads(sys.argv[1])
    k_list = cfg["k_list"]
    c_weight = cfg["c_weight"]
    scale = cfg["scale"]
    time_limit = cfg["time_limit"]
    state_path = cfg["state_path"]
    lookback = cfg.get("lookback", 10)
    th5 = cfg.get("target_val", THETA7 ** 5)

    A_csc, b_vec, c_vec, n_lin, sdp_sizes, bnames, n_x, n_ne, sat_row_idx, E_mat, osz_ne = build_c75_cheby(k_list, c_weight, th5)

    kwargs = dict(
        scale=scale, adaptive_scale=False, acceleration_lookback=lookback,
        eps_abs=1e-7, eps_rel=1e-7, max_iters=5000, time_limit_secs=time_limit, verbose=True,
    )
    solver = scs.SCS({"A": A_csc, "b": b_vec, "c": c_vec}, {"l": n_lin, "s": sdp_sizes}, **kwargs)
    st = np.load(state_path) if os.path.exists(state_path) else None
    if st is not None:
        print(f"Warm-starting from {state_path}!", flush=True)
        sol = solver.solve(warm_start=True, x=st["x"], y=st["y"], s=st["s"])
    else:
        sol = solver.solve()
    del solver
    np.savez(state_path, x=sol["x"], y=sol["y"], s=sol["s"])

    x_sol = sol["x"][:n_x]; t_val = float(sol["x"][n_x]); y_raw = sol["y"]
    # 1. Strict Primal Check (exact HiGHS projection of x_ne onto Lovasz face + clip x_tri >= 0):
    x_ne_ex = project_exact_lovasz_face(x_sol[:n_ne], E_mat, osz_ne, th5)
    x_clean = np.concatenate([x_ne_ex, np.maximum(x_sol[n_ne:], 0.0)])
    val_clean = 1.0 + float(np.dot(osz_ne, x_clean[:n_ne]))
    min_2pt = float(np.min(1.0 + E_mat @ x_clean[:n_ne]))
    s_sdp = (b_vec - A_csc @ np.append(x_clean, 0.0))[n_lin:]
    off = 0; worst_eig = 1e9; worst_bn = ""
    for bn, rk in zip(bnames, sdp_sizes):
        dim_s = rk * (rk + 1) // 2
        ev = float(np.linalg.eigvalsh(unpack_svec(s_sdp[off:off + dim_s], rk))[0])
        if ev < worst_eig:
            worst_eig = ev; worst_bn = bn
        off += dim_s

    # 2. Strict Projected Dual Check:
    y_proj = np.zeros_like(y_raw); y_proj[:n_lin] = np.maximum(y_raw[:n_lin], 0.0)
    off = n_lin
    for rk in sdp_sizes:
        dim_s = rk * (rk + 1) // 2
        Z = unpack_svec(y_raw[off:off + dim_s], rk); w, V = np.linalg.eigh(Z)
        y_proj[off:off + dim_s] = pack_svec((V * np.maximum(w, 0.0)) @ V.T)
        off += dim_s
    r_all = A_csc.T @ y_proj
    pen_x = float(np.sum(np.maximum(-r_all[:n_x], 0.0)))
    b_dot_y = float(np.dot(b_vec, y_proj))
    cert_t_ub = b_dot_y + pen_x
    gamma = float(y_proj[sat_row_idx])

    print(f"\n=== AUDIT k={k_list} (t*={t_val:+.6e}) ===", flush=True)
    print(f"  STRICT PRIMAL: val={val_clean:.10f} (err={val_clean-th5:+.2e}), min_x={np.min(x_clean):.1e}, "
          f"min_2pt={min_2pt:+.2e}, min_3pt_ALL={worst_eig:+.6e} ({worst_bn})", flush=True)
    print(f"  STRICT DUAL:   b.y={b_dot_y:+.6e}, pen_x={pen_x:.2e}, CERT_t_UB={cert_t_ub:+.6e}, gamma={gamma:.6e}", flush=True)
    if worst_eig >= 0.0:
        print(f"  *** 100% CERTIFIED PRIMAL SATURATION ON k={k_list} (min_3pt_ALL={worst_eig:+.3e} >= 0)!! ***", flush=True)
    if cert_t_ub < 0.0 and gamma > 1e-12:
        ub = th5 + (400.0 / gamma) * cert_t_ub
        print(f"  *** 100% CERTIFIED BREAK ON k={k_list}: UB={ub:.6f} < {th5:.6f}!! ***", flush=True)


if __name__ == "__main__":
    main()
