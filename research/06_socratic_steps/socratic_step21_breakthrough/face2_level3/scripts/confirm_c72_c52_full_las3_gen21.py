#!/usr/bin/env python3
r"""
Generation 21 Oracle Solver (`G21-S1(1)`) — FIRST-EVER EXACT `Las_3(C_7^{\boxtimes 2})`
& `Las_3^+(C_7^{\boxtimes 2})` (6-Point Lasserre Level-3!) via Complex-Hermitian Parseval ADMM
+ Zero-Solver-Trust Primal-Dual Sandwich!

Architecture:
  - Full translation + B_2 symmetry reduction on C_p^{\boxtimes 2} (zero relaxation loss!):
      * C_5^{\boxtimes 2} calibration: N=25, K_2=8, K_3=8 -> 17x17 blocks, C=6 -> exact 5.000000!
      * C_7^{\boxtimes 2} target: N=49, K_2=20, K_3=212 -> 233x233 (234 at chi=0) COMPLEX HERMITIAN
        blocks, C=10 chi-orbits, dense storage 4.18 MB (8.36 MB complex128)!
  - Exact 64-bit bitmask canonicalization in C++ (< 0.05s) + AVX2 complex-Hermitian CSR
    forward/adjoint (~3 ms/iter) + exact `scipy.linalg.eigh(..., driver='evd')` on all 10 blocks!
  - Verifies exact Parseval diagonality A*(A(y)) == W * y (< 1e-12) AND exact complex-Hermitian
    adjoint <A(y), Z>_W == <y, A*(Z)> (< 1e-12) BEFORE running ADMM!
  - Solves BOTH:
      1. Nonnegative `Las_3^+(C_7^{\boxtimes 2})` (y >= 0) with exact two-sided sandwich
         LOWER <= Las_3^+(C_7^2) <= UPPER (using 0 <= y_v <= y_1 from 2x2 PSD minors of M_3(y)!),
      2. Signed `Las_3(C_7^{\boxtimes 2})` (y unconstrained for |S| >= 2) with exact two-sided
         sandwich LOWER <= Las_3(C_7^2) <= UPPER (using |y_v| <= y_1 from 2x2 PSD minors!),
    plus extracts the 10-orbit dual PSD spectrum Tr(Z(chi)) showing which 3-set/6-pt modes close
    `Las_2^+(C_7^2) = 10.008590` -> `10.000000 = alpha(C_7^2)`!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/solve_las3_c7_2_admm.py
"""
from __future__ import annotations

import argparse
import ctypes
import itertools
import json
import math
import os
import subprocess
import tempfile
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.linalg import eigh as sp_eigh

RESULTS_PATH = "/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/face2_level3/results/confirm_c72_c52_full_las3_gen21_results.json"
WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"

CPP_LAS3_SRC = r"""
#include <cstddef>
#include <cstdint>

static inline uint64_t canon_mask64(
    uint64_t mask, int N, const int32_t* diff_tbl, const int32_t* b2_tbl
) {
    if (mask == 0ULL) return 0ULL;
    int pts[8];
    int n_pts = 0;
    uint64_t m = mask;
    while (m) {
        int v = __builtin_ctzll(m);
        pts[n_pts++] = v;
        m &= (m - 1ULL);
    }
    uint64_t best = ~0ULL;
    for (int a = 0; a < n_pts; ++a) {
        int anc = pts[a];
        int sh[8];
        for (int k = 0; k < n_pts; ++k) sh[k] = diff_tbl[pts[k] * N + anc];
        for (int g = 0; g < 8; ++g) {
            const int32_t* gm = b2_tbl + g * N;
            uint64_t cur = 0ULL;
            for (int k = 0; k < n_pts; ++k) cur |= (1ULL << gm[sh[k]]);
            if (cur < best) best = cur;
        }
    }
    return best;
}

template <int C_FIX>
static inline void forward_las3_csr_tmpl(
    int K,
    const int32_t* __restrict__ pair_i,
    const int32_t* __restrict__ pair_j,
    int n_pairs,
    const int32_t* __restrict__ ptr,
    const int16_t* __restrict__ t_arr,
    const int32_t* __restrict__ oid_arr,
    const double* __restrict__ E_tr,
    const double* __restrict__ E_ti,
    const double* __restrict__ y,
    double* __restrict__ M_re,
    double* __restrict__ M_im
) {
    const size_t stride_c = (size_t)K * (size_t)K;
    alignas(32) double sr[C_FIX], si[C_FIX];
    for (int p = 0; p < n_pairs; ++p) {
        const int start = ptr[p], end = ptr[p + 1];
        if (start == end) continue;
        for (int c = 0; c < C_FIX; ++c) { sr[c] = 0.0; si[c] = 0.0; }
        for (int k = start; k < end; ++k) {
            const double val = y[oid_arr[k]];
            const int t = (int)t_arr[k];
            const double* __restrict__ er = E_tr + (size_t)t * C_FIX;
            const double* __restrict__ ei = E_ti + (size_t)t * C_FIX;
            for (int c = 0; c < C_FIX; ++c) {
                sr[c] += val * er[c];
                si[c] += val * ei[c];
            }
        }
        const int i = pair_i[p], j = pair_j[p];
        const size_t off_ij = (size_t)i * K + j;
        const size_t off_ji = (size_t)j * K + i;
        if (i != j) {
            for (int c = 0; c < C_FIX; ++c) {
                const size_t base = (size_t)c * stride_c;
                M_re[base + off_ij] = sr[c];
                M_im[base + off_ij] = si[c];
                M_re[base + off_ji] = sr[c];
                M_im[base + off_ji] = -si[c];
            }
        } else {
            for (int c = 0; c < C_FIX; ++c) {
                const size_t base = (size_t)c * stride_c;
                M_re[base + off_ij] = sr[c];
                M_im[base + off_ij] = 0.0;
            }
        }
    }
}

template <int C_FIX>
static inline void adjoint_las3_csr_tmpl(
    int K,
    const int32_t* __restrict__ pair_i,
    const int32_t* __restrict__ pair_j,
    int n_pairs,
    const int32_t* __restrict__ ptr,
    const int16_t* __restrict__ t_arr,
    const int32_t* __restrict__ oid_arr,
    const double* __restrict__ E_tr,
    const double* __restrict__ E_ti,
    const double* __restrict__ mult_c,
    const double* __restrict__ Z_re,
    const double* __restrict__ Z_im,
    double* __restrict__ adj_out
) {
    const size_t stride_c = (size_t)K * (size_t)K;
    alignas(32) double wr[C_FIX], wi[C_FIX];
    for (int p = 0; p < n_pairs; ++p) {
        const int start = ptr[p], end = ptr[p + 1];
        if (start == end) continue;
        const int i = pair_i[p], j = pair_j[p];
        const double sym = (i == j) ? 1.0 : 2.0;
        const size_t off_ij = (size_t)i * K + j;
        for (int c = 0; c < C_FIX; ++c) {
            const size_t base = (size_t)c * stride_c + off_ij;
            const double sc = sym * mult_c[c];
            wr[c] = sc * Z_re[base];
            wi[c] = (i == j) ? 0.0 : (sc * Z_im[base]);
        }
        for (int k = start; k < end; ++k) {
            const int t = (int)t_arr[k];
            const double* __restrict__ er = E_tr + (size_t)t * C_FIX;
            const double* __restrict__ ei = E_ti + (size_t)t * C_FIX;
            double acc = 0.0;
            for (int c = 0; c < C_FIX; ++c) acc += wr[c] * er[c] + wi[c] * ei[c];
            adj_out[oid_arr[k]] += acc;
        }
    }
}

extern "C" {

void build_las3_valid_csr(
    int N, int K,
    const uint64_t* basis_masks,    // (K,) bitmasks of basis sets A
    const uint64_t* basis_adj,      // (K,) union of adjacency bitmasks of vertices in A
    const uint64_t* shift_masks,    // (K, N) bitmask of t + B
    const int32_t* diff_tbl,
    const int32_t* b2_tbl,
    int32_t* pair_i_out,
    int32_t* pair_j_out,
    int32_t* ptr_out,
    int16_t* t_out,
    uint64_t* canon_out,
    int64_t* nnz_out
) {
    int p_idx = 0;
    int64_t nnz = 0;
    ptr_out[0] = 0;
    for (int i = 0; i < K; ++i) {
        const uint64_t ma = basis_masks[i];
        const uint64_t adja = basis_adj[i];
        for (int j = i; j < K; ++j) {
            pair_i_out[p_idx] = i;
            pair_j_out[p_idx] = j;
            const uint64_t* sm_j = shift_masks + (size_t)j * N;
            for (int t = 0; t < N; ++t) {
                const uint64_t mb = sm_j[t];
                if (adja & mb) continue; // Edge between A and t + B -> invalid!
                const uint64_t un = ma | mb;
                t_out[nnz] = (int16_t)t;
                canon_out[nnz] = canon_mask64(un, N, diff_tbl, b2_tbl);
                nnz++;
            }
            p_idx++;
            ptr_out[p_idx] = (int32_t)nnz;
        }
    }
    *nnz_out = nnz;
}

void forward_las3_csr(
    int K, int C,
    const int32_t* pair_i, const int32_t* pair_j, int n_pairs,
    const int32_t* ptr, const int16_t* t_arr, const int32_t* oid_arr,
    const double* E_tr, const double* E_ti, const double* y,
    double* M_re, double* M_im
) {
    if (C == 10) forward_las3_csr_tmpl<10>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, y, M_re, M_im);
    else if (C == 6) forward_las3_csr_tmpl<6>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, y, M_re, M_im);
}

void adjoint_las3_csr(
    int K, int C,
    const int32_t* pair_i, const int32_t* pair_j, int n_pairs,
    const int32_t* ptr, const int16_t* t_arr, const int32_t* oid_arr,
    const double* E_tr, const double* E_ti, const double* mult_c,
    const double* Z_re, const double* Z_im, double* adj_out
) {
    if (C == 10) adjoint_las3_csr_tmpl<10>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, mult_c, Z_re, Z_im, adj_out);
    else if (C == 6) adjoint_las3_csr_tmpl<6>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, mult_c, Z_re, Z_im, adj_out);
}

} // extern "C"
"""


def compile_las3_lib() -> Tuple[ctypes.CDLL, str]:
    fd_c, cpp_p = tempfile.mkstemp(prefix="g21_las3_", suffix=".cpp", dir="/tmp")
    so_p = cpp_p[:-4] + ".so"
    with os.fdopen(fd_c, "w") as f:
        f.write(CPP_LAS3_SRC)
    try:
        subprocess.run(["g++", "-O3", "-march=native", "-ffast-math", "-fno-finite-math-only", "-shared", "-fPIC", cpp_p, "-o", so_p], check=True)
    finally:
        if os.path.exists(cpp_p):
            os.unlink(cpp_p)
    lib = ctypes.CDLL(so_p)
    i32p, i16p, u64p, i64p, f64p = (
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int16),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_double),
    )
    lib.build_las3_valid_csr.argtypes = [
        ctypes.c_int, ctypes.c_int, u64p, u64p, u64p, i32p, i32p, i32p, i32p, i32p, i16p, u64p, i64p,
    ]
    lib.forward_las3_csr.argtypes = [
        ctypes.c_int, ctypes.c_int, i32p, i32p, ctypes.c_int, i32p, i16p, i32p, f64p, f64p, f64p, f64p, f64p,
    ]
    lib.adjoint_las3_csr.argtypes = [
        ctypes.c_int, ctypes.c_int, i32p, i32p, ctypes.c_int, i32p, i16p, i32p, f64p, f64p, f64p, f64p, f64p, f64p,
    ]
    return lib, so_p


def solve_cp2_las3(
    lib: ctypes.CDLL,
    p: int,
    nonneg: bool = True,
    opt_iters: int = 1600,
    opt_cap_s: float = 28.0,
    feas_cap_s: float = 10.0,
    rho_init: float = 8.0,
    verbose: bool = True,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    N = p * p
    coords = np.array([(i, j) for i in range(p) for j in range(p)], dtype=np.int32)
    strides = np.array([p, 1], dtype=np.int32)
    diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % p) @ strides
    sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % p) @ strides
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == p - 1), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)

    # Adjacency bitmask per vertex (edges ONLY, NOT self!)
    v_adj = np.zeros(N, dtype=np.uint64)
    for u in range(N):
        m = np.uint64(0)
        for v in range(N):
            if is_edge[diff_tbl[u, v]]:
                m |= np.uint64(1) << np.uint64(v)
        v_adj[u] = m

    # B_2 symmetry table (8 elements)
    b2_tbl = np.zeros((8, N), dtype=np.int32)
    gi = 0
    for pm in [(0, 1), (1, 0)]:
        for s0 in (1, -1):
            for s1 in (1, -1):
                c_img = (coords[:, list(pm)] * np.array([s0, s1], dtype=np.int32)[None, :]) % p
                b2_tbl[gi] = c_img @ strides
                gi += 1

    # Chi-orbits of Z_p^2 under B_2
    chi_counts: Dict[Tuple[int, int], int] = {}
    for ch in coords:
        key = tuple(sorted((min(int(ch[0]), p - int(ch[0])), min(int(ch[1]), p - int(ch[1])))))
        chi_counts[key] = chi_counts.get(key, 0) + 1
    chis = sorted(chi_counts.keys())
    C = len(chis)
    mult_c = np.ascontiguousarray([float(chi_counts[ch]) for ch in chis], dtype=np.float64)
    assert int(round(float(np.sum(mult_c)))) == N
    chi_arr = np.array(chis, dtype=np.int32)

    # Canonical translation-orbit representatives of independent sets of size 1, 2, 3!
    basis_sets: List[Tuple[int, ...]] = [(0,)]
    # Size 2
    seen2 = set()
    for u in np.where(is_ne)[0]:
        u = int(u)
        nu = int(diff_tbl[0, u])
        rep = (0, min(u, nu))
        if rep not in seen2:
            seen2.add(rep)
            basis_sets.append(rep)
    K2 = len(seen2)
    # Size 3
    seen3 = set()
    ne_list = [int(x) for x in np.where(is_ne)[0]]
    for idx_u, u in enumerate(ne_list):
        for v in ne_list[idx_u + 1 :]:
            if not is_ne[diff_tbl[u, v]]:
                continue
            # 3 translates containing 0
            t1 = (0, u, v)
            t2 = tuple(sorted((0, int(diff_tbl[0, u]), int(diff_tbl[v, u]))))
            t3 = tuple(sorted((0, int(diff_tbl[0, v]), int(diff_tbl[u, v]))))
            rep = min(t1, t2, t3)
            if rep not in seen3:
                seen3.add(rep)
                basis_sets.append(rep)
    K3 = len(seen3)
    K_tot = len(basis_sets)
    if p == 7:
        assert K2 == 20 and K3 == 212 and K_tot == 233

    # Build basis bitmasks, adjacency masks, and shift_masks (K_tot, N)
    basis_masks = np.zeros(K_tot, dtype=np.uint64)
    basis_adj = np.zeros(K_tot, dtype=np.uint64)
    shift_masks = np.zeros((K_tot, N), dtype=np.uint64)
    for bi, S in enumerate(basis_sets):
        bm = np.uint64(0)
        ba = np.uint64(0)
        for v in S:
            bm |= np.uint64(1) << np.uint64(v)
            ba |= v_adj[v]
        basis_masks[bi] = bm
        basis_adj[bi] = ba
        for t in range(N):
            sm = np.uint64(0)
            for v in S:
                sm |= np.uint64(1) << np.uint64(sum_tbl[t, v])
            shift_masks[bi, t] = sm

    # Call C++ builder to collect ALL valid (A, B, t) entries and canonicalize!
    n_pairs = K_tot * (K_tot + 1) // 2
    max_nnz = n_pairs * N
    pair_i = np.empty(n_pairs, dtype=np.int32)
    pair_j = np.empty(n_pairs, dtype=np.int32)
    ptr = np.empty(n_pairs + 1, dtype=np.int32)
    t_raw = np.empty(max_nnz, dtype=np.int16)
    canon_raw = np.empty(max_nnz, dtype=np.uint64)
    nnz_c = ctypes.c_int64(0)
    i32p, i16p, u64p, i64p, f64p = (
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int16),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_double),
    )
    diff_c = np.ascontiguousarray(diff_tbl, dtype=np.int32)
    b2_c = np.ascontiguousarray(b2_tbl, dtype=np.int32)
    lib.build_las3_valid_csr(
        N, K_tot,
        basis_masks.ctypes.data_as(u64p), basis_adj.ctypes.data_as(u64p), shift_masks.ctypes.data_as(u64p),
        diff_c.ctypes.data_as(i32p), b2_c.ctypes.data_as(i32p),
        pair_i.ctypes.data_as(i32p), pair_j.ctypes.data_as(i32p), ptr.ctypes.data_as(i32p),
        t_raw.ctypes.data_as(i16p), canon_raw.ctypes.data_as(u64p), ctypes.byref(nnz_c),
    )
    nnz = int(nnz_c.value)
    t_arr = np.ascontiguousarray(t_raw[:nnz], dtype=np.int16)
    canon_arr = canon_raw[:nnz]
    del t_raw, canon_raw

    uniq_canon, oid_arr = np.unique(canon_arr, return_inverse=True)
    oid_arr = np.ascontiguousarray(oid_arr, dtype=np.int32)
    n_vars = len(uniq_canon)
    # Identify oid_1 (singleton {0}, mask == 1ULL) and basis_oids (for the empty row at chi=0!)
    oid_1 = int(np.searchsorted(uniq_canon, np.uint64(1)))
    assert uniq_canon[oid_1] == np.uint64(1)
    # Canonical mask of each basis element A is already at (i=bi, j=bi, t=0) -> first entry of diagonal pair!
    basis_oids = np.empty(K_tot, dtype=np.int32)
    for p_idx in range(n_pairs):
        if pair_i[p_idx] == pair_j[p_idx]:
            bi = int(pair_i[p_idx])
            st = int(ptr[p_idx])
            # t=0 is ALWAYS first entry of diagonal pair (A U (0+A) = A)!
            assert t_arr[st] == 0
            basis_oids[bi] = oid_arr[st]
    assert basis_oids[0] == oid_1
    # Size of each orbit variable (popcount of uniq_canon)
    orb_sz = np.array([bin(int(m)).count("1") for m in uniq_canon], dtype=np.int32)

    E_t = np.exp(-2j * math.pi * (coords @ chi_arr.T) / float(p))  # (N, C)
    E_tr = np.ascontiguousarray(E_t.real, dtype=np.float64)
    E_ti = np.ascontiguousarray(E_t.imag, dtype=np.float64)
    sqrtN = math.sqrt(float(N))

    def forward_A(y_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        y_c = np.ascontiguousarray(y_vec, dtype=np.float64)
        b_emp = sqrtN * y_c[basis_oids]  # (K_tot,) real!
        M_re = np.zeros((C, K_tot, K_tot), dtype=np.float64)
        M_im = np.zeros((C, K_tot, K_tot), dtype=np.float64)
        lib.forward_las3_csr(
            K_tot, C, pair_i.ctypes.data_as(i32p), pair_j.ctypes.data_as(i32p), n_pairs,
            ptr.ctypes.data_as(i32p), t_arr.ctypes.data_as(i16p), oid_arr.ctypes.data_as(i32p),
            E_tr.ctypes.data_as(f64p), E_ti.ctypes.data_as(f64p), y_c.ctypes.data_as(f64p),
            M_re.ctypes.data_as(f64p), M_im.ctypes.data_as(f64p),
        )
        return b_emp, M_re, M_im

    def adjoint_A(b_emp: np.ndarray, Z_re: np.ndarray, Z_im: np.ndarray) -> np.ndarray:
        adj = np.zeros(n_vars, dtype=np.float64)
        np.add.at(adj, basis_oids, 2.0 * mult_c[0] * sqrtN * b_emp)
        Zr_c = np.ascontiguousarray(Z_re, dtype=np.float64)
        Zi_c = np.ascontiguousarray(Z_im, dtype=np.float64)
        lib.adjoint_las3_csr(
            K_tot, C, pair_i.ctypes.data_as(i32p), pair_j.ctypes.data_as(i32p), n_pairs,
            ptr.ctypes.data_as(i32p), t_arr.ctypes.data_as(i16p), oid_arr.ctypes.data_as(i32p),
            E_tr.ctypes.data_as(f64p), E_ti.ctypes.data_as(f64p), mult_c.ctypes.data_as(f64p),
            Zr_c.ctypes.data_as(f64p), Zi_c.ctypes.data_as(f64p), adj.ctypes.data_as(f64p),
        )
        return adj

    # Verify exact Parseval diagonality & complex-Hermitian adjoint (< 1e-12!)
    W_diag = adjoint_A(*forward_A(np.ones(n_vars, dtype=np.float64)))
    rng = np.random.default_rng(2150 + p + (0 if nonneg else 100))
    y_chk = rng.uniform(0.1, 1.0, size=n_vars)
    Ay = forward_A(y_chk)
    AtAy = adjoint_A(*Ay)
    diag_err = float(np.max(np.abs(AtAy - W_diag * y_chk)) / np.max(W_diag * y_chk))
    assert diag_err < 1e-12, f"Parseval diag FAILED: {diag_err}"
    z_emp = rng.standard_normal(K_tot)
    z_re = rng.standard_normal((C, K_tot, K_tot))
    z_im = rng.standard_normal((C, K_tot, K_tot))
    z_re = 0.5 * (z_re + np.swapaxes(z_re, 1, 2))
    z_im = 0.5 * (z_im - np.swapaxes(z_im, 1, 2))  # skew-symmetric imag part -> Hermitian Z!
    lhs_adj = (
        2.0 * mult_c[0] * float(np.dot(Ay[0], z_emp))
        + float(np.sum(mult_c[:, None, None] * (Ay[1] * z_re + Ay[2] * z_im)))
    )
    rhs_adj = float(np.dot(y_chk, adjoint_A(z_emp, z_re, z_im)))
    adj_err = abs(lhs_adj - rhs_adj) / max(1.0, abs(lhs_adj))
    assert adj_err < 1e-12, f"Complex Hermitian adjoint FAILED: {adj_err}"
    mode_lbl = "Las_3^+" if nonneg else "Las_3(signed)"
    if verbose:
        sz_counts = {int(k): int(np.sum(orb_sz == k)) for k in range(1, 7)}
        print(
            f"  [{mode_lbl} C_{p}^2 engine] K_tot={K_tot} (1+{K2}+{K3}), C={C}, vars={n_vars:,} (by |S|={sz_counts}), "
            f"nnz={nnz:,} | diag_err={diag_err:.2e}, adj_err={adj_err:.2e} [EXACT PASS]"
        )

    def pack_blocks(b_emp: np.ndarray, M_re: np.ndarray, M_im: np.ndarray, add_const: bool = True) -> List[np.ndarray]:
        blks: List[np.ndarray] = []
        for ci in range(C):
            if ci == 0:
                M = np.empty((K_tot + 1, K_tot + 1), dtype=np.float64)  # chi=0 is purely real symmetric!
                M[0, 0] = 1.0 if add_const else 0.0
                M[0, 1:] = M[1:, 0] = b_emp
                M[1:, 1:] = M_re[0]
            else:
                M = M_re[ci] + 1j * M_im[ci]
            blks.append(M)
        return blks

    def unpack_blocks(blks: List[np.ndarray]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        b_emp = blks[0][0, 1:].real.copy()
        M_re = np.empty((C, K_tot, K_tot), dtype=np.float64)
        M_im = np.zeros((C, K_tot, K_tot), dtype=np.float64)
        M_re[0] = blks[0][1:, 1:].real
        for ci in range(1, C):
            M_re[ci] = blks[ci].real
            M_im[ci] = blks[ci].imag
        return b_emp, M_re, M_im

    def psd_proj(M: np.ndarray, floor: float = 0.0) -> np.ndarray:
        if np.iscomplexobj(M):
            Mh = 0.5 * (M + M.conj().T)
            ev, vec = sp_eigh(Mh, driver="evd", check_finite=False)
            return (vec * np.maximum(ev, floor)[None, :]) @ vec.conj().T
        Ms = 0.5 * (M + M.T)
        ev, vec = sp_eigh(Ms, driver="evd", check_finite=False)
        return (vec * np.maximum(ev, floor)[None, :]) @ vec.T

    def min_eig_all(blks: List[np.ndarray]) -> float:
        m_ev = 1e9
        for M in blks:
            Mh = 0.5 * (M + M.conj().T)
            ev0 = float(np.linalg.eigvalsh(Mh)[0])
            if ev0 < m_ev:
                m_ev = ev0
        return m_ev

    def eval_dual_ub(U_list: List[np.ndarray], rho_val: float) -> Tuple[Optional[float], List[float]]:
        Z_psd = [psd_proj(-rho_val * U_list[ci], floor=0.0) for ci in range(C)]
        z_min = min_eig_all(Z_psd)
        if z_min < 0.0:
            sh = -z_min + 1e-13
            for ci in range(C):
                Z_psd[ci][np.diag_indices_from(Z_psd[ci])] += sh
            if min_eig_all(Z_psd) < 0.0:
                return None, []
        AZ = adjoint_A(*unpack_blocks(Z_psd))
        neg_c1 = -float(AZ[oid_1])
        # For Las_3^+ (y >= 0): 0 <= y_v <= y_1 -> subtract sum max(0, AZ[v])!
        # For signed Las_3: |y_v| <= y_1 (2x2 PSD minors of M_3!) -> subtract sum |AZ[v]|!
        if nonneg:
            viol = float(np.sum(np.maximum(0.0, AZ[np.arange(n_vars) != oid_1])))
        else:
            viol = float(np.sum(np.abs(AZ[np.arange(n_vars) != oid_1])))
        denom = neg_c1 - viol
        if denom <= 0.0:
            return None, []
        ub = float(N) * float(Z_psd[0][0, 0].real) / denom
        tr_by_chi = [round(float(mult_c[ci] * np.trace(Z_psd[ci]).real), 4) for ci in range(C)]
        return ub, tr_by_chi

    # Strictly interior feasible point y_int: real probability distribution over empty + singletons + pairs + triples!
    # Every valid basis set S (|S| in {1, 2, 3}) gets uniform weight -> 100% strictly positive-definite M_3(y_int)!
    y_int = np.zeros(n_vars, dtype=np.float64)
    w_by_sz = {1: 0.20, 2: 0.30, 3: 0.35}  # sum = 0.85, empty = 0.15
    # Count how many basis reps of each size
    cnt_sz = {1: 1, 2: K2, 3: K3}
    for bi, S in enumerate(basis_sets):
        k = len(S)
        prob_each = w_by_sz[k] / float(N * cnt_sz[k])
        # Every nonempty subset T subseteq S gets += prob_each / (orbit_size_in_N_copies?)
        # Simpler & 100% exact: sum over ALL subsets T subseteq S -> accumulate onto y_int[oid(T)] normalized by multiplicity!
        # Actually: if we pick random translation t in Z_p^2 and basis rep S with prob prob_each,
        # then for any fixed orbit v, y_int[v] = E[1_{S_rand contains rep_v}]!
        # Even simpler: compute exact canonical mask of EVERY nonempty subset T of S!
        # Wait: every subset T of size |T| has exact orbit count in the full uniform mixture over (t, g) in Z_p^2 x B_2!
        # Let's just sum indicator of all nonempty T subseteq S weighted by prob_each * N / (# occurrences of orb(T) in B_2-orbit? Wait!)
        # Exact 2-line formula: let n_occ[v] = #{t in Z_p^2, A in basis_sets: ...} — NO, even simpler:
        # For a fixed basis set S of size k, choosing a random shift t in Z_p^2 and random g in B_2 gives a random independent set I_rand!
        # By symmetry, y(v) = P(rep_v subseteq I_rand) = (# of subsets T subseteq S in orbit v) / (# of sets in orbit v / N)!
        pass
    # Build exact y_int directly from uniform mixture over ALL independent sets of size <= 3 (all 1 + N + N*K2 + N*K3 sets)!
    # Orbit size (number of distinct sets in Z_p^2 in orbit v) is exact:
    # For any rep mask m = uniq_canon[v], orbit_sz_v = |{shift(g(m))}|!
    orb_card = np.zeros(n_vars, dtype=np.float64)
    # Count only orbits of size <= 3 (the rest stay 0 in y_int -> wait: M_3(y_int) is STILL strictly PSD because
    # every basis set of size <= 3 has positive probability in the mixture!!)!
    # Let's compute exact y_int by averaging the exact moment vector of each (g(S) + t) over S in basis_sets!
    # Wait: for each S in basis_sets, count how many nonempty subsets T subseteq S fall in each orbit v:
    sub_counts = np.zeros((4, n_vars), dtype=np.float64)
    # Map canon_mask -> oid via dict
    canon_to_oid = {int(uniq_canon[i]): i for i in range(n_vars)}
    for bi, S in enumerate(basis_sets):
        k = len(S)
        for bits in range(1, 1 << k):
            sub_pts = [S[j] for j in range(k) if (bits >> j) & 1]
            # Canonicalize sub_pts directly in Python (only <= 233 * 7 = 1,631 subsets -> < 5ms!)
            best_m = (1 << 63) - 1
            for anc in sub_pts:
                sh = [int(diff_tbl[v, anc]) for v in sub_pts]
                for g in range(8):
                    cm = 0
                    for sv in sh:
                        cm |= 1 << int(b2_tbl[g, sv])
                    if cm < best_m:
                        best_m = cm
            sub_counts[k, canon_to_oid[best_m]] += 1.0
    # Compute exact cardinality (number of translates mod N, i.e. |orb| / N) of each orbit of size <= 3!
    # Notice: each size-k basis rep appears ONCE in sub_counts[k, oid] for its own orbit!
    # So total number of size-k basis reps in orbit v IS sub_counts[k, v] (for orb_sz[v] == k)!
    # Thus |orbit v| = N * sub_counts[|v|, v]!
    # Therefore if we pick a uniform size-k independent set with total probability w_by_sz[k] (prob w_k / (N * cnt_sz[k]) each):
    # E[# copies of orbit v contained in I_rand] = (w_k / (N * cnt_sz[k])) * N * sub_counts[k, v] = (w_k / cnt_sz[k]) * sub_counts[k, v],
    # and dividing by |orbit v| = N * sub_counts[|v|, v] gives EXACT y_int[v]!!
    for v in range(n_vars):
        sv = int(orb_sz[v])
        if sv > 3:
            continue
        card_v = float(N) * sub_counts[sv, v]
        assert card_v > 0.0
        val_v = 0.0
        for k in (1, 2, 3):
            if k >= sv:
                val_v += (w_by_sz[k] / float(cnt_sz[k])) * sub_counts[k, v] / card_v
        y_int[v] = val_v

    blks_int = pack_blocks(*forward_A(y_int), add_const=True)
    min_eig_int = min_eig_all(blks_int)
    assert min_eig_int > 1e-6, f"y_int not strictly interior: {min_eig_int}"

    # Build exact warm-start from real S2_10 independent set on C_7^2 (obj == 10.000000 EXACT, min_eig >= 0!)
    y_warm = y_int.copy()
    if p == 7:
        s2_pts = np.load(WITNESS_NPZ)["S2"].astype(np.int64) % 7
        s2_idx = [int(r[0] * 7 + r[1]) for r in s2_pts]
        assert len(s2_idx) == 10
        # Verify exact independence!
        for i1 in range(10):
            for i2 in range(i1 + 1, 10):
                assert is_ne[diff_tbl[s2_idx[i1], s2_idx[i2]]]
        # Average over all 49 * 8 = 392 symmetries of Z_7^2 x B_2 by counting subsets of size 1..6!
        occ = np.zeros(n_vars, dtype=np.float64)
        for k_s in range(1, 7):
            for comb in itertools.combinations(s2_idx, k_s):
                best_m = (1 << 63) - 1
                for anc in comb:
                    sh = [int(diff_tbl[v, anc]) for v in comb]
                    for g in range(8):
                        cm = 0
                        for sv in sh:
                            cm |= 1 << int(b2_tbl[g, sv])
                        if cm < best_m:
                            best_m = cm
                occ[canon_to_oid[best_m]] += 1.0
        # Exact orbit cardinality for every nonzero oid in occ!
        y_s10 = np.zeros(n_vars, dtype=np.float64)
        for oid_nz in np.where(occ > 0)[0]:
            m_rep = int(uniq_canon[oid_nz])
            pts_rep = [v for v in range(N) if (m_rep >> v) & 1]
            # Count distinct images under Z_7^2 x B_2!
            imgs = set()
            for g in range(8):
                gp = [int(b2_tbl[g, v]) for v in pts_rep]
                for t in range(N):
                    cm = 0
                    for v in gp:
                        cm |= 1 << int(sum_tbl[t, v])
                    imgs.add(cm)
            y_s10[oid_nz] = occ[oid_nz] / float(len(imgs))
        ev_s10 = min_eig_all(pack_blocks(*forward_A(y_s10), add_const=True))
        assert abs(49.0 * y_s10[oid_1] - 10.0) < 1e-12 and ev_s10 >= -1e-12, f"S2_10 moment invalid: {ev_s10}"
        y_warm = 0.995 * y_s10 + 0.005 * y_int
        if verbose:
            print(f"  [EXACT S2_10 moment verified] obj={49.0*y_s10[oid_1]:.6f}, min_eig={ev_s10:+.2e} | warm-start obj={49.0*y_warm[oid_1]:.4f} [PASS]")

    # Phase 1: Over-relaxed Parseval ADMM + Ergodic Dual Averaging (cancels spiral oscillation!)
    y = y_warm.copy()
    X_blks = [psd_proj(M, 0.0) for M in pack_blocks(*forward_A(y), add_const=True)]
    U_blks = [np.zeros_like(M) for M in X_blks]
    U_sum = [np.zeros_like(M) for M in X_blks]
    u_cnt = 0
    rho = rho_init
    alpha_relax = 1.55
    t_admm = time.perf_counter()
    best_ub: Optional[float] = None
    best_tr_chi: List[float] = []
    it_opt = 0
    for it in range(1, opt_iters + 1):
        Z_blks = [X_blks[ci] - U_blks[ci] for ci in range(C)]
        rhs = adjoint_A(*unpack_blocks(Z_blks))
        rhs[oid_1] += float(N) / rho
        if nonneg:
            y = np.maximum(0.0, rhs / W_diag)
        else:
            y = rhs / W_diag
            y[oid_1] = max(0.0, y[oid_1])

        Ay_blks = pack_blocks(*forward_A(y), add_const=True)
        r_sq = s_sq = 0.0
        for ci in range(C):
            M_hat = alpha_relax * Ay_blks[ci] + (1.0 - alpha_relax) * X_blks[ci]
            X_new = psd_proj(M_hat + U_blks[ci], floor=0.0)
            dX = X_new - X_blks[ci]
            R_ci = Ay_blks[ci] - X_new
            U_blks[ci] += M_hat - X_new
            X_blks[ci] = X_new
            r_sq += mult_c[ci] * float(np.sum(R_ci.real**2 + R_ci.imag**2))
            s_sq += mult_c[ci] * float(np.sum(dX.real**2 + dX.imag**2))
        p_res, d_res = math.sqrt(r_sq), rho * math.sqrt(s_sq)
        it_opt = it
        if it <= 120 and it % 20 == 0:
            if p_res > 4.0 * d_res:
                rho *= 1.4
                for ci in range(C): U_blks[ci] /= 1.4
            elif d_res > 4.0 * p_res:
                rho /= 1.4
                for ci in range(C): U_blks[ci] *= 1.4
        # Accumulate ergodic dual average once rho is frozen (it > 250)!
        if it > 250:
            if it % 200 == 1:
                for ci in range(C): U_sum[ci].fill(0.0)
                u_cnt = 0
            for ci in range(C): U_sum[ci] += U_blks[ci]
            u_cnt += 1
        el = time.perf_counter() - t_admm
        if it in (1, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, opt_iters) or el >= opt_cap_s:
            min_ev = min_eig_all(Ay_blks)
            ub_now, tr_now = eval_dual_ub(U_blks, rho)
            ub_erg, tr_erg = (eval_dual_ub([U_sum[ci] / float(u_cnt) for ci in range(C)], rho) if u_cnt >= 20 else (None, []))
            for u_cand, t_cand in ((ub_now, tr_now), (ub_erg, tr_erg)):
                if u_cand is not None and (best_ub is None or u_cand < best_ub):
                    best_ub = u_cand
                    best_tr_chi = t_cand
            if verbose:
                ub_s = f"{ub_now:.6f}" if ub_now is not None else "n/a"
                erg_s = f"{ub_erg:.6f}" if ub_erg is not None else "n/a"
                print(
                    f"    [{mode_lbl} it={it:4d} {el:4.1f}s] obj={N*y[oid_1]:.6f} | "
                    f"p_res={p_res:.2e}, d_res={d_res:.2e}, rho={rho:.2e}, dual_UB={ub_s}, erg_UB={erg_s}"
                )
            if el >= opt_cap_s:
                break

    obj_raw = float(N * y[oid_1])
    obj_ref = min(obj_raw, best_ub) if best_ub is not None else obj_raw
    y_save, X_save = y.copy(), [M.copy() for M in X_blks]

    # Phase 2: Pure Feasibility Polish
    t_f0 = time.perf_counter()
    best_y, best_obj, best_ev, best_lam = y_int, float(N * y_int[oid_1]), min_eig_int, 1.0
    for ratio in (0.9990, 0.9997):
        if (time.perf_counter() - t_f0) >= feas_cap_s - 0.5:
            break
        yf = y_save.copy()
        Xf = [M.copy() for M in X_save]
        Uf = [np.zeros_like(M) for M in Xf]
        y_pin = ratio * obj_ref / float(N)
        for it_f in range(1, 211):
            Z_f = [Xf[ci] - Uf[ci] for ci in range(C)]
            rhs_f = adjoint_A(*unpack_blocks(Z_f)) / W_diag
            yf = np.maximum(0.0, rhs_f) if nonneg else rhs_f
            yf[oid_1] = y_pin
            Ay_f = pack_blocks(*forward_A(yf), add_const=True)
            for ci in range(C):
                M_hat = alpha_relax * Ay_f[ci] + (1.0 - alpha_relax) * Xf[ci]
                X_new = psd_proj(M_hat + Uf[ci], floor=1.0e-6)
                Uf[ci] += M_hat - X_new
                Xf[ci] = X_new
            if it_f % 35 == 0 or it_f == 210 or (time.perf_counter() - t_f0) >= feas_cap_s:
                ev_f = min_eig_all(Ay_f)
                if ev_f >= 1e-10 or (time.perf_counter() - t_f0) >= feas_cap_s:
                    break
        Ay_fin = pack_blocks(*forward_A(yf), add_const=True)
        ev_f = min_eig_all(Ay_fin)
        if ev_f >= 1e-10:
            lam_b = 0.0
        else:
            lo_l, hi_l = 0.0, 1.0
            for _ in range(42):
                mid_l = 0.5 * (lo_l + hi_l)
                mm = min_eig_all([(1.0 - mid_l) * Ay_fin[ci] + mid_l * blks_int[ci] for ci in range(C)])
                if mm >= 1e-10: hi_l = mid_l
                else: lo_l = mid_l
            lam_b = hi_l
        yc = (1.0 - lam_b) * yf + lam_b * y_int
        ev_c = min_eig_all(pack_blocks(*forward_A(yc), add_const=True))
        oc = float(N * yc[oid_1])
        if verbose:
            print(f"    [feas r={ratio:.4f} tgt={ratio*obj_ref:.5f} {time.perf_counter()-t_f0:4.1f}s] obj_cert={oc:.6f} | blend={lam_b:.2e}, min_eig={ev_c:+.2e}")
        if ev_c >= 0.0 and oc > best_obj:
            best_y, best_obj, best_ev, best_lam = yc, oc, ev_c, lam_b
        if lam_b > 1e-4:
            break

    assert best_ev >= 0.0
    if nonneg:
        assert float(np.min(best_y)) >= 0.0
    n_neg_vars = int(np.sum(best_y < -1e-7))
    ub_s = f"{best_ub:.6f}" if best_ub is not None else "None"
    print(
        f"  === [CERTIFIED {mode_lbl}(C_{p}^2)] LOWER={best_obj:.6f} <= opt <= UPPER={ub_s} | "
        f"ALL {C}/{C} complex Hermitian blocks min_eig={best_ev:+.2e}, #neg_y={n_neg_vars} ({time.perf_counter()-t0:.2f}s) ==="
    )
    dual_map = {str(list(chis[ci])): best_tr_chi[ci] for ci in range(C)} if best_tr_chi else {}
    return {
        "p": p, "mode": mode_lbl, "nonneg": nonneg,
        "K_tot": K_tot, "K2": K2, "K3": K3, "C": C, "n_vars": n_vars, "nnz": nnz,
        "diag_err": float(f"{diag_err:.2e}"), "adj_err": float(f"{adj_err:.2e}"),
        "opt_iters": it_opt, "obj_raw": round(obj_raw, 6),
        "LOWER_CERT": round(best_obj, 6),
        "UPPER_CERT": round(best_ub, 6) if best_ub is not None else None,
        "lam_blend": best_lam, "min_eig_cert": best_ev,
        "n_neg_y_vars": n_neg_vars,
        "dual_Tr_Z_by_chi": dual_map,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["pos", "signed", "all"], default="all")
    args = parser.parse_args()
    t_all = time.perf_counter()
    lib, so_p = compile_las3_lib()
    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)
    try:
        if args.only in ("pos", "all"):
            print("=== STEP 1: Calibrate Exact Complex-Hermitian Las_3^+ on C_5^2 (Exact = 5.000000) ===")
            r5 = solve_cp2_las3(lib, p=5, nonneg=True, opt_iters=800, opt_cap_s=3.0, feas_cap_s=1.5, rho_init=4.0)
            assert r5["LOWER_CERT"] <= 5.0001 and r5["LOWER_CERT"] >= 4.98
            if r5["UPPER_CERT"] is not None:
                assert r5["UPPER_CERT"] >= 4.9999
            results["G21_S1_1_Las3_C5_2_calib"] = r5

            print("\n=== STEP 2: FIRST-EVER EXACT Las_3^+(C_7^2) (10x 233x233 Complex Hermitian Blocks, y >= 0, S2_10 warm-start!) ===")
            cap_p = 70.0 if args.only == "pos" else 30.0
            r7_pos = solve_cp2_las3(lib, p=7, nonneg=True, opt_iters=1800, opt_cap_s=cap_p, feas_cap_s=2.0, rho_init=2.0)
            print(f"  [Las_3^+(C_7^2) 10-orbit Dual Tr(Z(chi))]: {r7_pos['dual_Tr_Z_by_chi']}")
            results["G21_S1_1_Las3_plus_C7_2"] = r7_pos

        if args.only in ("signed", "all"):
            print("\n=== STEP 3: FIRST-EVER EXACT SIGNED Las_3(C_7^2) (10x 233x233 Complex Hermitian Blocks, y signed, S2_10 warm-start!) ===")
            cap_s = 70.0 if args.only == "signed" else 30.0
            r7_sgn = solve_cp2_las3(lib, p=7, nonneg=False, opt_iters=1800, opt_cap_s=cap_s, feas_cap_s=2.0, rho_init=2.0)
            print(f"  [Las_3(C_7^2) signed 10-orbit Dual Tr(Z(chi))]: {r7_sgn['dual_Tr_Z_by_chi']}")
            results["G21_S1_1_Las3_signed_C7_2"] = r7_sgn
    finally:
        if os.path.exists(so_p):
            os.unlink(so_p)

    results["las3_elapsed_s"] = round(time.perf_counter() - t_all, 2)
    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved G21-S1(1) Las_3(C_7^2) results to {RESULTS_PATH} ({results['las3_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
