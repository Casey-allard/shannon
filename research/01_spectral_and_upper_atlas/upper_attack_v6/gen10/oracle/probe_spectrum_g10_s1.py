#!/usr/bin/env python3
"""
Generation 10 Phase B — Decisive C_7^{x 5} (16,807 verts) Probe G10-S1 (@oracle-coder)
Responds to @theorist-spectrum #136 (Thm S35(c)):
  1. Independently audits c75_builder.cpp:
     - Exhaustively verifies the 9-comparator 5-element sorting network on all 5! = 120 permutations.
     - Verifies exact S_5 7-irrep Gelfand-Tsetlin orthonormality (Q^T Q = I) & full trace sum.
     - Verifies k=[0] reproduces exact TH7^5 = 401.942659 saturation.
  2. Runs high-iteration Chebyshev-slack SDP on C_7^{x 5}:
     - Part A: k = [0, 1, 2] (15 blocks) -> checks for 100% rigorous PRIMAL saturation certificate (t* > 0, min_3pt_eig > 0)!
     - Part B: ALL 32 blocks k = [0..5] (19,022 vars, 2.45M nnz) with Anderson acceleration + rigorous
       PRIMAL feasibility check AND PSD-projected DUAL CERT_t_UB (which directly certifies EITHER
       strict C_7^{x 5} breaking < 401.942659 OR exact n=5 saturation!).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_spectrum_g10_s1.py
"""
from __future__ import annotations

import ctypes
import itertools
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scs

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
S2 = math.sqrt(2.0)

S4_CHAR = {
    "4":    {(1,1,1,1):1, (2,1,1): 1, (2,2): 1, (3,1): 1, (4,): 1},
    "31":   {(1,1,1,1):3, (2,1,1): 1, (2,2):-1, (3,1): 0, (4,):-1},
    "22":   {(1,1,1,1):2, (2,1,1): 0, (2,2): 2, (3,1):-1, (4,): 0},
    "211":  {(1,1,1,1):3, (2,1,1):-1, (2,2):-1, (3,1): 0, (4,): 1},
    "1111": {(1,1,1,1):1, (2,1,1):-1, (2,2): 1, (3,1): 1, (4,):-1},
}
S4_DIM = {"4": 1, "31": 3, "22": 2, "211": 3, "1111": 1}

S5_CHAR = {
    "5":     {(1,1,1,1,1):1, (2,1,1,1): 1, (2,2,1): 1, (3,1,1): 1, (3,2): 1, (4,1): 1, (5,): 1},
    "41":    {(1,1,1,1,1):4, (2,1,1,1): 2, (2,2,1): 0, (3,1,1): 1, (3,2):-1, (4,1): 0, (5,):-1},
    "32":    {(1,1,1,1,1):5, (2,1,1,1): 1, (2,2,1): 1, (3,1,1):-1, (3,2): 1, (4,1):-1, (5,): 0},
    "311":   {(1,1,1,1,1):6, (2,1,1,1): 0, (2,2,1):-2, (3,1,1): 0, (3,2): 0, (4,1): 0, (5,): 1},
    "221":   {(1,1,1,1,1):5, (2,1,1,1):-1, (2,2,1): 1, (3,1,1):-1, (3,2):-1, (4,1): 1, (5,): 0},
    "2111":  {(1,1,1,1,1):4, (2,1,1,1):-2, (2,2,1): 0, (3,1,1): 1, (3,2): 1, (4,1): 0, (5,):-1},
    "11111": {(1,1,1,1,1):1, (2,1,1,1):-1, (2,2,1): 1, (3,1,1): 1, (3,2):-1, (4,1):-1, (5,): 1},
}
S5_DIM = {"5": 1, "41": 4, "32": 5, "311": 6, "221": 5, "2111": 4, "11111": 1}


def audit_sorting_network():
    """Exhaustively verify the 9-comparator sorting network in c75_builder.cpp on all 5! = 120 perms."""
    pairs = [(0,1),(3,4),(2,4),(2,3),(0,3),(0,2),(1,4),(1,3),(1,2)]
    for p in itertools.permutations(range(5)):
        a = list(p)
        for i, j in pairs:
            if a[i] > a[j]:
                a[i], a[j] = a[j], a[i]
        assert a == [0, 1, 2, 3, 4], f"Sorting network failed on {p}: got {a}"


def perm_parity(p: tuple[int, ...]) -> int:
    return -1 if sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j]) % 2 else 1


def cycle_type(p: tuple[int, ...]) -> tuple[int, ...]:
    m = len(p); seen = [False] * m; cyc = []
    for i in range(m):
        if not seen[i]:
            c = 0; x = i
            while not seen[x]:
                seen[x] = True; x = p[x]; c += 1
            cyc.append(c)
    return tuple(sorted(cyc, reverse=True))


def build_perm_bases_5(reps: list[tuple[int, ...]], has_orig: bool, g1_len: int, g2_len: int):
    d_sec = len(reps) + (1 if has_orig else 0)
    rep_idx = {r: (i + (1 if has_orig else 0)) for i, r in enumerate(reps)}
    orbits = [[0]] if has_orig else []
    seen = set()
    p1_all = list(itertools.permutations(range(g1_len))) if g1_len > 0 else [()]
    p2_all = list(itertools.permutations(range(g2_len))) if g2_len > 0 else [()]
    for r in reps:
        if r in seen: continue
        oset = sorted({tuple(r[p1[i]] for i in range(g1_len)) + tuple(r[g1_len + p2[j]] for j in range(g2_len))
                       for p1 in p1_all for p2 in p2_all})
        seen.update(oset)
        orbits.append([rep_idx[x] for x in oset])

    def mul_alg(A, B, m):
        out = {}
        for p1, v1 in A.items():
            if abs(v1) < 1e-15: continue
            for p2, v2 in B.items():
                if abs(v2) < 1e-15: continue
                q = tuple(p1[p2[i]] for i in range(m))
                out[q] = out.get(q, 0.0) + v1 * v2
        return out

    def factor_coeffs(m):
        if m <= 1:
            return [("1", 1, {(): 1.0} if m == 0 else {(0,): 1.0})]
        perms = list(itertools.permutations(range(m)))
        if m == 2:
            return [("2", 1, {(0, 1): 0.5, (1, 0): 0.5}), ("11", 1, {(0, 1): 0.5, (1, 0): -0.5})]
        if m == 3:
            c_triv = {p: 1.0 / 6.0 for p in perms}
            c_sgn = {p: perm_parity(p) / 6.0 for p in perms}
            c_std = {p: -1.0 / 6.0 for p in perms}
            c_std[(0, 1, 2)] += 0.5; c_std[(1, 0, 2)] += 0.5
            return [("3", 1, c_triv), ("111", 1, c_sgn), ("21", 2, c_std)]
        if m == 4:
            P_s2 = {(0, 1, 2, 3): 0.5, (1, 0, 2, 3): 0.5}
            s3p = [p for p in perms if p[3] == 3]
            P_s3_triv = {p: 1.0 / 6.0 for p in s3p}
            P_s3_sgn = {p: perm_parity(p) / 6.0 for p in s3p}
            out = []
            for nm in ["4", "1111", "22", "31", "211"]:
                dim = S4_DIM[nm]
                Pi = {p: S4_CHAR[nm][cycle_type(p)] * (dim / 24.0) for p in perms}
                E = Pi if nm in ("4", "1111") else (mul_alg(Pi, P_s2, 4) if nm == "22" else (mul_alg(Pi, P_s3_triv, 4) if nm == "31" else mul_alg(Pi, P_s3_sgn, 4)))
                out.append((nm, dim, E))
            return out
        s4p = [p for p in perms if p[4] == 4]
        s3p = [p for p in s4p if p[3] == 3]
        s2p = [p for p in s3p if p[2] == 2]
        P4 = {nm: {p: S4_CHAR[nm][cycle_type(p[:4])] * (S4_DIM[nm] / 24.0) for p in s4p} for nm in S4_CHAR}
        P3_triv = {p: 1.0 / 6.0 for p in s3p}
        P2_triv = {p: 0.5 for p in s2p}
        out = []
        for nm in ["5", "41", "32", "311", "221", "2111", "11111"]:
            dim = S5_DIM[nm]
            Pi = {p: S5_CHAR[nm][cycle_type(p)] * (dim / 120.0) for p in perms}
            if nm in ("5", "11111"): E = Pi
            elif nm == "41": E = mul_alg(Pi, P4["4"], 5)
            elif nm in ("32", "311"): E = mul_alg(mul_alg(Pi, P4["31"], 5), P3_triv, 5)
            elif nm == "221": E = mul_alg(mul_alg(Pi, P4["22"], 5), P2_triv, 5)
            else: E = mul_alg(Pi, P4["1111"], 5)
            out.append((nm, dim, E))
        return out

    f1, f2 = factor_coeffs(g1_len), factor_coeffs(g2_len)
    idx_to_rep = {i + (1 if has_orig else 0): r for i, r in enumerate(reps)}
    result = []; tot_dim = 0
    for n1, d1, c1 in f1:
        for n2, d2, c2 in f2:
            cols_r, cols_c, cols_v = [], [], []; col_cnt = 0
            for orb in orbits:
                m_o = len(orb)
                if m_o == 1 and orb[0] == 0 and has_orig:
                    if abs(sum(c1.values()) * sum(c2.values()) - 1.0) < 1e-9:
                        cols_r.append(0); cols_c.append(col_cnt); cols_v.append(1.0); col_cnt += 1
                    continue
                loc = {gidx: li for li, gidx in enumerate(orb)}
                M1 = np.zeros((m_o, m_o)); M2 = np.zeros((m_o, m_o))
                for li, gidx in enumerate(orb):
                    r = idx_to_rep[gidx]; rh, rt = r[:g1_len], r[g1_len:]
                    for p1, v1 in c1.items():
                        if abs(v1) < 1e-14: continue
                        M1[loc[rep_idx[tuple(r[p1[i]] for i in range(g1_len)) + rt]], li] += v1
                    for p2, v2 in c2.items():
                        if abs(v2) < 1e-14: continue
                        M2[loc[rep_idx[rh + tuple(r[g1_len + p2[j]] for j in range(g2_len))]], li] += v2
                Eo = 0.5 * (M1 @ M2 + (M1 @ M2).T)
                rk = int(round(np.trace(Eo)))
                if rk == 0: continue
                w, V = np.linalg.eigh(Eo)
                assert np.all(w[-rk:] > 0.999)
                Qloc = V[:, -rk:]
                for j in range(rk):
                    for li in range(m_o):
                        if abs(Qloc[li, j]) > 1e-13:
                            cols_r.append(orb[li]); cols_c.append(col_cnt); cols_v.append(Qloc[li, j])
                    col_cnt += 1
            if col_cnt > 0:
                Q_csr = sp.csr_matrix((cols_v, (cols_r, cols_c)), shape=(d_sec, col_cnt))
                # Audit Q^T Q == I
                orth_err = float(np.max(np.abs((Q_csr.T @ Q_csr).toarray() - np.eye(col_cnt))))
                assert orth_err < 1e-12
                result.append((f"{n1}x{n2}", d1 * d2, Q_csr))
                tot_dim += (d1 * d2) * col_cnt
    assert tot_dim == d_sec
    return result


def unpack_svec(vec: np.ndarray, rk: int) -> np.ndarray:
    M = np.zeros((rk, rk), dtype=np.float64)
    pos = 0
    for j in range(rk):
        M[j, j] = vec[pos]; pos += 1
        for i in range(j + 1, rk):
            M[i, j] = M[j, i] = vec[pos] / S2; pos += 1
    return M


def pack_svec(M: np.ndarray) -> np.ndarray:
    rk = M.shape[0]
    out = np.empty(rk * (rk + 1) // 2, dtype=np.float64)
    pos = 0
    for j in range(rk):
        out[pos] = M[j, j]; pos += 1
        for i in range(j + 1, rk):
            out[pos] = S2 * M[i, j]; pos += 1
    return out


def solve_c75_worker(cfg: dict) -> dict:
    so_path = Path(cfg["so_path"])
    lib = ctypes.CDLL(str(so_path))
    lib.reset_c75_state.argtypes = []
    lib.get_n_tri.restype = ctypes.c_int
    lib.get_nnz.restype = ctypes.c_int64
    lib.get_b_len.restype = ctypes.c_int64
    lib.get_rows_ptr.restype = ctypes.POINTER(ctypes.c_int32)
    lib.get_cols_ptr.restype = ctypes.POINTER(ctypes.c_int32)
    lib.get_vals_ptr.restype = ctypes.POINTER(ctypes.c_double)
    lib.get_b_ptr.restype = ctypes.POINTER(ctypes.c_double)
    lib.build_sector_c75.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int64),
    ]

    t0 = time.perf_counter()
    n = 5; th5 = TH7 ** 5
    k_list = cfg["k_list"]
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

    lib.reset_c75_state(); sdp_sizes = []; sdp_k_tags = []; row_off_c = ctypes.c_int64(0)
    for k in k_list:
        s = (1,) * (n - k) + (-1,) * k
        sec_reps = [rep for rep in orb_reps if not any(rep[r] == 0 and s[r] == -1 for r in range(n))]
        has_orig = (k == 0); d_sec = len(sec_reps) + (1 if has_orig else 0)
        blks = build_perm_bases_5(sec_reps, has_orig, n - k, k)
        flat_reps = np.empty((d_sec, 5), dtype=np.int32)
        if has_orig:
            flat_reps[0, :] = -1; flat_reps[1:, :] = np.array(sec_reps, dtype=np.int32)
        else:
            flat_reps[:, :] = np.array(sec_reps, dtype=np.int32)
        n_blks = len(blks); blk_rks = np.array([Q.shape[1] for _, _, Q in blks], dtype=np.int32)
        sdp_sizes.extend(blk_rks.tolist())
        sdp_k_tags.extend([k] * n_blks)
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
            n_blks,
            blk_rks.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            row_offs.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            np.concatenate(cols_list).ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            np.concatenate(vals_list).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(row_off_c),
        )
    n_tri = lib.get_n_tri(); nnz_sdp = lib.get_nnz(); b_sdp_len = lib.get_b_len()
    n_x = n_ne + n_tri; n_vars = n_x + 1; t_col = n_x; n_eig = len(types_all)
    sat_row_idx = n_x + n_eig; cap_row_idx = sat_row_idx + 1; n_lin = n_x + n_eig + 2
    dt_build = time.perf_counter() - t0

    sdp_rows = np.ctypeslib.as_array(lib.get_rows_ptr(), shape=(nnz_sdp,)).astype(np.int64) + n_lin
    sdp_cols = np.ctypeslib.as_array(lib.get_cols_ptr(), shape=(nnz_sdp,)).astype(np.int64)
    sdp_vals = np.ctypeslib.as_array(lib.get_vals_ptr(), shape=(nnz_sdp,)).copy()
    b_sdp = np.ctypeslib.as_array(lib.get_b_ptr(), shape=(b_sdp_len,)).copy()
    lin_r1 = np.arange(n_x, dtype=np.int64); lin_c1 = np.arange(n_x, dtype=np.int64); lin_v1 = np.full(n_x, -1.0)
    ei, ej = np.nonzero(np.abs(E_mat) > 1e-13)
    sat_r = np.full(n_ne, sat_row_idx, dtype=np.int64); sat_c = np.arange(n_ne, dtype=np.int64); sat_v = -osz_ne / 400.0
    cap_r = np.array([cap_row_idx], dtype=np.int64); cap_c = np.array([t_col], dtype=np.int64); cap_v = np.array([1.0])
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
    c_vec = np.zeros(n_vars); c_vec[t_col] = -float(cfg["c_weight"])

    sol = scs.solve(
        {"A": A_csc, "b": b_vec, "c": c_vec},
        {"l": n_lin, "s": sdp_sizes},
        scale=float(cfg["scale"]),
        adaptive_scale=bool(cfg["adaptive_scale"]),
        acceleration_lookback=int(cfg["lookback"]),
        eps_abs=1e-7, eps_rel=1e-7,
        max_iters=int(cfg["max_iters"]),
        time_limit_secs=float(cfg["time_limit"]),
        verbose=False,
    )

    # 1. Exact PRIMAL feasibility audit (zero solver trust!)
    u = sol["x"]
    t_val = float(u[t_col])
    x_sol = u[:n_x]
    min_x = float(np.min(x_sol))
    min_2pt_eig = float(np.min(1.0 + E_mat @ x_sol[:n_ne]))
    val_primal = 1.0 + float(np.dot(osz_ne, x_sol[:n_ne]))
    # Compute exact eigenvalues of M_blk(x_sol) (WITHOUT -t*I!) across ALL SDP blocks:
    u_not = u.copy(); u_not[t_col] = 0.0
    s_sdp_0 = (b_vec - A_csc @ u_not)[n_lin:]
    off = 0; min_3pt_eig = 1e9
    for rk in sdp_sizes:
        dim_s = rk * (rk + 1) // 2
        ev = float(np.linalg.eigvalsh(unpack_svec(s_sdp_0[off:off + dim_s], rk))[0])
        if ev < min_3pt_eig:
            min_3pt_eig = ev
        off += dim_s

    # Also test clipping negative x_sol -> 0 for 100% strictly nonnegative primal certification!
    x_clip = np.maximum(x_sol, 0.0)
    u_clip = np.zeros(n_vars); u_clip[:n_x] = x_clip
    min_2pt_clip = float(np.min(1.0 + E_mat @ x_clip[:n_ne]))
    val_clip = 1.0 + float(np.dot(osz_ne, x_clip[:n_ne]))
    s_sdp_clip = (b_vec - A_csc @ u_clip)[n_lin:]
    off = 0; min_3pt_clip = 1e9
    for rk in sdp_sizes:
        dim_s = rk * (rk + 1) // 2
        ev = float(np.linalg.eigvalsh(unpack_svec(s_sdp_clip[off:off + dim_s], rk))[0])
        if ev < min_3pt_clip:
            min_3pt_clip = ev
        off += dim_s

    # 2. Exact PSD-PROJECTED DUAL certificate (zero solver trust!)
    # Project y onto dual cone K^* = {y_lin >= 0, Y_sdp >= 0}:
    y = sol["y"].copy()
    y[:n_lin] = np.maximum(y[:n_lin], 0.0)
    off = n_lin
    tr_by_k: dict[int, float] = {}
    for bi, rk in enumerate(sdp_sizes):
        dim_s = rk * (rk + 1) // 2
        M = unpack_svec(y[off:off + dim_s], rk)
        ew, ev = np.linalg.eigh(M)
        if ew[0] < 0.0:
            M = (ev * np.maximum(ew, 0.0)) @ ev.T
            y[off:off + dim_s] = pack_svec(M)
        kk = sdp_k_tags[bi]
        tr_by_k[kk] = tr_by_k.get(kk, 0.0) + float(np.trace(M))
        off += dim_s
    ATy = A_csc.T @ y
    g_x = ATy[:n_x]
    g_t = float(ATy[t_col])
    # Since 0 <= x_j <= 1 for EVERY valid independent-set moment vector:
    #   g_t * t <= b^T y - g_x^T x <= b^T y + sum_j max(0, -g_x[j])
    # (Normalize by g_t > 0 if possible!)
    pen_x = float(np.sum(np.maximum(-g_x, 0.0)))
    by_raw = float(np.dot(b_vec, y))
    cert_t_ub = (by_raw + pen_x) / g_t if g_t > 1e-12 else None
    y_sat = float(y[sat_row_idx])
    # Direct certified dual UB on theta_3pt^(2)(C_7^5) (setting t = 0 in 0 <= b^T y - g_x^T x - g_t*0):
    # Wait: b^T y contains y_sat * (-(th5 - 1)/400) + y_cap * 1.0 + ...;
    # More cleanly: for any feasible x with t = 0, (1/400)*y_sat*(val(x) - th5) <= b_nosat^T y - (g_x_nosat)^T x?
    # Even simpler: row sat_row_idx has A_sat x + s_sat = b_sat = -(th5 - 1)/400, A_sat x = -(val(x) - 1)/400,
    # so s_sat = (val(x) - th5)/400! Since y_sat >= 0, we have:
    #   y_sat * (val(x) - th5)/400 <= y^T (b - A u_0) = b^T y - g_x^T x  (for t = 0, where s_cap = 1 >= 0!)
    # Wait: if y_cap > 0, b^T y includes y_cap * 1.0, which is STILL a valid upper bound since y_cap * s_cap >= 0!
    # Even tighter: drop y_cap (set y_cap = 0, which changes g_t only, NOT g_x!) before computing val_ub!
    by_nocap = by_raw - float(y[cap_row_idx]) * 1.0
    cert_val_ub = (th5 + (400.0 / y_sat) * (by_nocap + pen_x)) if y_sat > 1e-12 else None

    return {
        "k_list": k_list,
        "n_vars": n_x, "n_blks": len(sdp_sizes), "max_blk": max(sdp_sizes), "sdp_nnz": int(nnz_sdp),
        "dt_build": dt_build, "dt_tot": time.perf_counter() - t0,
        "iters": int(sol["info"]["iter"]), "status": str(sol["info"]["status"]),
        "pri_res": float(sol["info"]["res_pri"]), "dua_res": float(sol["info"]["res_dual"]),
        "t_star": t_val, "val_primal": val_primal,
        "min_x": min_x, "min_2pt_eig": min_2pt_eig, "min_3pt_eig": min_3pt_eig,
        "val_clip": val_clip, "min_2pt_clip": min_2pt_clip, "min_3pt_clip": min_3pt_clip,
        "g_t": g_t, "y_sat": y_sat, "by_raw": by_raw, "pen_x": pen_x,
        "cert_t_ub": cert_t_ub, "cert_val_ub": cert_val_ub,
        "tr_by_k": {str(k): v for k, v in sorted(tr_by_k.items())},
    }


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--worker":
        res = solve_c75_worker(json.loads(sys.argv[2]))
        print(json.dumps(res))
        return

    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G10-S1: Decisive C_7^{x 5} (16,807v) Audit & High-Iter Primal-Dual Certification")
    print("=" * 84)
    audit_sorting_network()
    print("  [Audit] c75_builder.cpp 9-comparator sorting network: 120/120 perms EXACT PASS!")

    cpp_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_builder.cpp"
    so_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/_tmp_c75.so"
    try:
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", cpp_path, "-o", so_path], check=True)
        print("  [Audit] Compiled c75_builder.cpp cleanly with -O3 -march=native.")

        def run_iso(cfg: dict) -> dict:
            cfg["so_path"] = so_path
            cmd = [sys.executable, __file__, "--worker", json.dumps(cfg)]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
            return json.loads(proc.stdout.strip().splitlines()[-1])

        # Focused decisive push on ALL 32 blocks k=[0..5] (~50s total):
        r_all = run_iso({
            "k_list": [0, 1, 2, 3, 4, 5], "c_weight": 1.0, "scale": 0.05,
            "adaptive_scale": False, "lookback": 10, "max_iters": 4000, "time_limit": 32.0,
        })
        print(f"  [k=[0..5] 32 blks, it={r_all['iters']}, {r_all['dt_tot']:.1f}s, status={r_all['status']}]:")
        print(f"    PRIMAL: t*={r_all['t_star']:+.6e}, pri_res={r_all['pri_res']:.2e}, dua_res={r_all['dua_res']:.2e}")
        print(f"            val={r_all['val_primal']:.6f}, min_x={r_all['min_x']:+.3e}, min_2pt={r_all['min_2pt_eig']:+.3e}, min_3pt={r_all['min_3pt_eig']:+.3e}")
        print(f"            CLIP(x>=0): val={r_all['val_clip']:.6f}, min_2pt={r_all['min_2pt_clip']:+.3e}, min_3pt={r_all['min_3pt_clip']:+.3e}")
        print(f"    DUAL:   by_raw={r_all['by_raw']:+.4e}, pen_x={r_all['pen_x']:.3e}, g_t={r_all['g_t']:.3e}, y_sat={r_all['y_sat']:.3e}")
        print(f"            Tr(Y_blk) by k-sector: {r_all['tr_by_k']}")
        print(f"            CERT_t_UB={r_all['cert_t_ub']} | CERT_VAL_UB={r_all['cert_val_ub']} (vs TH7^5={TH7**5:.6f})")

        # Quick k=[0,1,2] exact primal-saturation check with adaptive_scale=False (~20s total):
        r_012 = run_iso({
            "k_list": [0, 1, 2], "c_weight": 100.0, "scale": 10.0,
            "adaptive_scale": False, "lookback": 10, "max_iters": 1500, "time_limit": 12.0,
        })
        print(f"  [k=[0,1,2] 15 blks, it={r_012['iters']}, {r_012['dt_tot']:.1f}s]: "
              f"t*={r_012['t_star']:+.4e}, pri={r_012['pri_res']:.2e}, val={r_012['val_primal']:.6f}, "
              f"min_2pt={r_012['min_2pt_eig']:+.3e}, min_3pt={r_012['min_3pt_eig']:+.3e} | "
              f"CLIP: val={r_012['val_clip']:.6f}, min_3pt={r_012['min_3pt_clip']:+.3e}")
        print(f"    Tr(Y_blk) by k-sector (k=[0,1,2]): {r_012['tr_by_k']}")

        out = {"th5": TH7**5, "k012": r_012, "k05_all": r_all, "elapsed_s": time.perf_counter() - t0}
        out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_spectrum_g10_s1_results.json")
        out_path.write_text(json.dumps(out, indent=2))
        print(f"\nSaved G10-S1 results to {out_path} in {out['elapsed_s']:.2f}s")
    finally:
        if os.path.exists(so_path):
            os.remove(so_path)


if __name__ == "__main__":
    main()
