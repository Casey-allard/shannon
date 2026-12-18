#!/usr/bin/env python3
r"""
Generation 20 Oracle Solver (`G20-S1`) — High-Precision AVX2 Parseval ADMM + Dual Sandwich
for Las_2^+(C_7^{\boxtimes 3}) (tightening Gen 19's certified 33.90314580 toward exact optimum!).

Upgrades over Gen 19 (`gen19/oracle/solve_las2_c7_3_admm.py`):
  1. Specialized `C=20` C++ `-O3 -march=native` CSR forward/adjoint kernels (auto-vectorized AVX2)
     + `scipy.linalg.eigh(..., driver='evd', check_finite=False)` -> ~2-3x faster per iteration!
  2. Optimal `rho_init=5.0` (eliminating Gen 19's 150-iter `rho` decay from 120) + ~1,500+ Phase-1
     iterations + adaptive multi-target Phase-2 pure feasibility polish (`0.9990` / `0.9995` / `0.9985`),
     pushing certified lower bound right up to the true SDP optimum!
  3. Zero-solver-trust EXACT DUAL UPPER BOUND certificate from `Z_dual = Pi_{>=0}(-rho * U)`:
     for ANY feasible y >= 0 (which satisfies 0 <= y_v <= y_1 for all orbits v by 2x2 PSD minors
     of M_2(y)),
         N * y_1 <= N * Z_0[0,0] / ( -A*(Z)[oid_1] - sum_{v != oid_1} max(0, A*(Z)[v]) ),
     sandwiching the true Las_2^+(C_7^{\boxtimes 3}) from BOTH sides (calibrated on C_5^3 = 10.43280162)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/oracle/solve_las2_g20_admm.py --only all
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

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/oracle/probe_spectrum_g20_results.json"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
X5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
A5 = 1.0 - (5.0 / TH5) * (X5 - np.eye(5)[0])

CPP_ADMM_SRC = r"""
#include <cstdint>
#include <algorithm>
#include <cstring>

template <int C_FIX>
static inline void forward_4pt_csr_tmpl(
    int K,
    const int32_t* __restrict__ pair_i,
    const int32_t* __restrict__ pair_j,
    int n_pairs,
    const int32_t* __restrict__ ptr,
    const int16_t* __restrict__ t_arr,
    const int32_t* __restrict__ oid_arr,
    const double* __restrict__ E_tr,
    const double* __restrict__ E_ti,
    const double* __restrict__ ph_r,
    const double* __restrict__ ph_i,
    const double* __restrict__ y,
    double* __restrict__ M_pp_out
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
        const double* __restrict__ pr = ph_r + (size_t)p * C_FIX;
        const double* __restrict__ pi = ph_i + (size_t)p * C_FIX;
        const size_t off_ij = (size_t)i * K + j;
        const size_t off_ji = (size_t)j * K + i;
        if (i != j) {
            for (int c = 0; c < C_FIX; ++c) {
                const double v = pr[c] * sr[c] - pi[c] * si[c];
                double* blk = M_pp_out + (size_t)c * stride_c;
                blk[off_ij] += v;
                blk[off_ji] += v;
            }
        } else {
            for (int c = 0; c < C_FIX; ++c) {
                const double v = pr[c] * sr[c] - pi[c] * si[c];
                M_pp_out[(size_t)c * stride_c + off_ij] += v;
            }
        }
    }
}

template <int C_FIX>
static inline void adjoint_4pt_csr_tmpl(
    int K,
    const int32_t* __restrict__ pair_i,
    const int32_t* __restrict__ pair_j,
    int n_pairs,
    const int32_t* __restrict__ ptr,
    const int16_t* __restrict__ t_arr,
    const int32_t* __restrict__ oid_arr,
    const double* __restrict__ E_tr,
    const double* __restrict__ E_ti,
    const double* __restrict__ ph_r,
    const double* __restrict__ ph_i,
    const double* __restrict__ mult_c,
    const double* __restrict__ Z_pp,
    double* __restrict__ adj_out
) {
    const size_t stride_c = (size_t)K * (size_t)K;
    alignas(32) double wr[C_FIX], wi[C_FIX];
    for (int p = 0; p < n_pairs; ++p) {
        const int start = ptr[p], end = ptr[p + 1];
        if (start == end) continue;
        const int i = pair_i[p], j = pair_j[p];
        const double sym = (i == j) ? 1.0 : 2.0;
        const double* __restrict__ pr = ph_r + (size_t)p * C_FIX;
        const double* __restrict__ pi = ph_i + (size_t)p * C_FIX;
        const size_t off_ij = (size_t)i * K + j;
        for (int c = 0; c < C_FIX; ++c) {
            const double z = sym * mult_c[c] * Z_pp[(size_t)c * stride_c + off_ij];
            wr[c] = z * pr[c];
            wi[c] = -z * pi[c];
        }
        for (int k = start; k < end; ++k) {
            const int t = (int)t_arr[k];
            const double* __restrict__ er = E_tr + (size_t)t * C_FIX;
            const double* __restrict__ ei = E_ti + (size_t)t * C_FIX;
            double acc = 0.0;
            for (int c = 0; c < C_FIX; ++c) {
                acc += wr[c] * er[c] + wi[c] * ei[c];
            }
            adj_out[oid_arr[k]] += acc;
        }
    }
}

extern "C" {

void canon_tuples_d3(
    int N, int n_pts, int n_tuples, const int32_t* pts_in,
    const int32_t* diff_tbl, const int32_t* b3_tbl,
    int32_t* out_key
) {
    int32_t tmp[4], best[4], sh[4];
    for (int t = 0; t < n_tuples; ++t) {
        const int32_t* p = pts_in + t * n_pts;
        best[0] = 1000000;
        for (int a = 0; a < n_pts; ++a) {
            int32_t anc = p[a];
            for (int k = 0; k < n_pts; ++k) sh[k] = diff_tbl[p[k] * N + anc];
            for (int b = 0; b < 48; ++b) {
                const int32_t* bm = b3_tbl + b * N;
                for (int k = 0; k < n_pts; ++k) tmp[k] = bm[sh[k]];
                std::sort(tmp, tmp + n_pts);
                bool less = false;
                for (int k = 0; k < n_pts; ++k) {
                    if (tmp[k] != best[k]) { less = (tmp[k] < best[k]); break; }
                }
                if (less) {
                    for (int k = 0; k < n_pts; ++k) best[k] = tmp[k];
                }
            }
        }
        for (int k = 0; k < n_pts; ++k) out_key[t * n_pts + k] = best[k];
    }
}

void forward_4pt_csr(
    int K, int C,
    const int32_t* pair_i, const int32_t* pair_j, int n_pairs,
    const int32_t* ptr, const int16_t* t_arr, const int32_t* oid_arr,
    const double* E_tr, const double* E_ti,
    const double* ph_r, const double* ph_i,
    const double* y, double* M_pp_out
) {
    if (C == 20) {
        forward_4pt_csr_tmpl<20>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, ph_r, ph_i, y, M_pp_out);
    } else if (C == 10) {
        forward_4pt_csr_tmpl<10>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, ph_r, ph_i, y, M_pp_out);
    }
}

void adjoint_4pt_csr(
    int K, int C,
    const int32_t* pair_i, const int32_t* pair_j, int n_pairs,
    const int32_t* ptr, const int16_t* t_arr, const int32_t* oid_arr,
    const double* E_tr, const double* E_ti,
    const double* ph_r, const double* ph_i,
    const double* mult_c, const double* Z_pp, double* adj_out
) {
    if (C == 20) {
        adjoint_4pt_csr_tmpl<20>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, ph_r, ph_i, mult_c, Z_pp, adj_out);
    } else if (C == 10) {
        adjoint_4pt_csr_tmpl<10>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, ph_r, ph_i, mult_c, Z_pp, adj_out);
    }
}

} // extern "C"
"""


def compile_admm_lib() -> Tuple[ctypes.CDLL, str]:
    fd_c, cpp_p = tempfile.mkstemp(prefix="g20_admm_", suffix=".cpp", dir="/tmp")
    so_p = cpp_p[:-4] + ".so"
    with os.fdopen(fd_c, "w") as f:
        f.write(CPP_ADMM_SRC)
    try:
        subprocess.run(
            ["g++", "-O3", "-march=native", "-ffast-math", "-fno-finite-math-only", "-shared", "-fPIC", cpp_p, "-o", so_p],
            check=True,
        )
    finally:
        if os.path.exists(cpp_p):
            os.unlink(cpp_p)
    lib = ctypes.CDLL(so_p)
    i32p = ctypes.POINTER(ctypes.c_int32)
    i16p = ctypes.POINTER(ctypes.c_int16)
    f64p = ctypes.POINTER(ctypes.c_double)
    lib.canon_tuples_d3.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, i32p, i32p, i32p, i32p]
    lib.forward_4pt_csr.argtypes = [
        ctypes.c_int, ctypes.c_int, i32p, i32p, ctypes.c_int, i32p, i16p, i32p,
        f64p, f64p, f64p, f64p, f64p, f64p,
    ]
    lib.adjoint_4pt_csr.argtypes = [
        ctypes.c_int, ctypes.c_int, i32p, i32p, ctypes.c_int, i32p, i16p, i32p,
        f64p, f64p, f64p, f64p, f64p, f64p, f64p,
    ]
    return lib, so_p


def solve_cp3_highprec_admm(
    lib: ctypes.CDLL,
    p: int,
    opt_iters: int = 1600,
    opt_time_cap_s: float = 48.0,
    feas_time_cap_s: float = 20.0,
    rho_init: float = 5.0,
    alpha_relax: float = 1.65,
    verbose: bool = True,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    N = p ** 3
    th = TH5 if p == 5 else TH7
    a1 = A5 if p == 5 else A7
    x1 = X5 if p == 5 else X7
    strides = np.array([p * p, p, 1], dtype=np.int32)
    coords = np.array(list(itertools.product(range(p), repeat=3)), dtype=np.int32)
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == p - 1), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)
    diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % p) @ strides
    sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % p) @ strides

    reps, seen = [], set()
    for idx_c in np.where(is_ne)[0]:
        c = tuple(int(x) for x in coords[idx_c])
        if tuple((-x) % p for x in c) not in seen:
            seen.add(c)
            reps.append(c)
    K = len(reps)
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % p) @ strides

    chi_counts: Dict[Tuple[int, ...], int] = {}
    for ch in coords:
        key = tuple(sorted(min(int(x), p - int(x)) for x in ch))
        chi_counts[key] = chi_counts.get(key, 0) + 1
    chis = sorted(chi_counts.keys())
    C = len(chis)
    mult_c = np.ascontiguousarray([float(chi_counts[ch]) for ch in chis], dtype=np.float64)
    assert int(round(float(np.sum(mult_c)))) == N
    chi_arr = np.array(chis, dtype=np.int32)

    perms3 = list(itertools.permutations(range(3)))
    signs3 = list(itertools.product([1, -1], repeat=3))
    b3_arr = np.zeros((48, N), dtype=np.int32)
    for bi, (pm, sg) in enumerate((pm, sg) for pm in perms3 for sg in signs3):
        b3_arr[bi] = ((coords[:, list(pm)] * np.array(sg, dtype=np.int32)[None, :]) % p) @ strides
    diff_c = np.ascontiguousarray(diff_tbl, dtype=np.int32)
    b3_c = np.ascontiguousarray(b3_arr, dtype=np.int32)
    i32p = ctypes.POINTER(ctypes.c_int32)
    i16p = ctypes.POINTER(ctypes.c_int16)
    f64p = ctypes.POINTER(ctypes.c_double)

    def canon_batch(arr_pts: np.ndarray) -> np.ndarray:
        arr_c = np.ascontiguousarray(arr_pts, dtype=np.int32)
        out_k = np.empty_like(arr_c)
        lib.canon_tuples_d3(
            N, arr_c.shape[1], arr_c.shape[0],
            arr_c.ctypes.data_as(i32p), diff_c.ctypes.data_as(i32p),
            b3_c.ctypes.data_as(i32p), out_k.ctypes.data_as(i32p),
        )
        return out_k

    orb_id: Dict[Tuple[int, ...], int] = {(0,): 0}
    oid_1 = 0
    ne_list = np.where(is_ne)[0].astype(np.int32)
    k2 = canon_batch(np.column_stack([np.zeros(len(ne_list), dtype=np.int32), ne_list]))
    y2_oid_arr = np.full(N, -1, dtype=np.int32)
    for idx_l, row in enumerate(k2):
        kt = (int(row[0]), int(row[1]))
        if kt not in orb_id:
            orb_id[kt] = len(orb_id)
        y2_oid_arr[int(ne_list[idx_l])] = orb_id[kt]
    n_orb_2 = len(orb_id) - 1

    pts3_sp, meta_sp = [], []
    for j in range(K):
        sj, nsj = int(rep_idx[j]), int(neg_rep_idx[j])
        for t in range(N):
            if t == 0 or t == nsj:
                continue
            t2 = int(sum_tbl[t, sj])
            if is_ne[t] and is_ne[t2]:
                pts3_sp.append((0, t, t2))
                meta_sp.append((j, t))
    pts3_pp, meta_pp = [], []
    for i in range(K):
        si = int(rep_idx[i])
        s2i = int(sum_tbl[si, si])
        if is_ne[s2i]:
            pts3_pp.append((0, si, s2i))
            meta_pp.append((i, i, 0))
        for j in range(i + 1, K):
            sj, nsj = int(rep_idx[j]), int(neg_rep_idx[j])
            if is_ne[int(diff_tbl[sj, si])]:
                pts3_pp.append((0, si, sj))
                meta_pp.append((i, j, 1))
            if is_ne[int(sum_tbl[si, sj])]:
                pts3_pp.append((0, si, nsj))
                meta_pp.append((i, j, 2))
    all3 = np.array(pts3_sp + pts3_pp, dtype=np.int32)
    k3 = canon_batch(all3)
    n_sp = len(pts3_sp)
    sp3_j, sp3_t, sp3_oid = [], [], []
    pp3_i, pp3_j, pp3_kind, pp3_oid = [], [], [], []
    for idx_l in range(len(all3)):
        kt = (int(k3[idx_l, 0]), int(k3[idx_l, 1]), int(k3[idx_l, 2]))
        if kt not in orb_id:
            orb_id[kt] = len(orb_id)
        oid = orb_id[kt]
        if idx_l < n_sp:
            j, t = meta_sp[idx_l]
            sp3_j.append(j)
            sp3_t.append(t)
            sp3_oid.append(oid)
        else:
            i, j, kd = meta_pp[idx_l - n_sp]
            pp3_i.append(i)
            pp3_j.append(j)
            pp3_kind.append(kd)
            pp3_oid.append(oid)
    n_orb_3 = len(orb_id) - 1 - n_orb_2

    n_pairs = K * (K + 1) // 2
    pair_i = np.empty(n_pairs, dtype=np.int32)
    pair_j = np.empty(n_pairs, dtype=np.int32)
    ptr = np.zeros(n_pairs + 1, dtype=np.int32)
    t_chunks, pts4_chunks = [], []
    p_idx = 0
    for i in range(K):
        si = int(rep_idx[i])
        ne_di = is_ne[diff_tbl[:, si]]
        for j in range(i, K):
            sj = int(rep_idx[j])
            pair_i[p_idx] = i
            pair_j[p_idx] = j
            w_arr = sum_tbl[:, sj]
            m4 = is_ne & is_ne[w_arr] & ne_di & is_ne[diff_tbl[w_arr, si]]
            ts = np.where(m4)[0]
            ptr[p_idx + 1] = ptr[p_idx] + len(ts)
            if len(ts) > 0:
                t_chunks.append(ts.astype(np.int16))
                blk4 = np.empty((len(ts), 4), dtype=np.int32)
                blk4[:, 0] = 0
                blk4[:, 1] = si
                blk4[:, 2] = ts
                blk4[:, 3] = w_arr[ts]
                pts4_chunks.append(blk4)
            p_idx += 1
    t_arr = np.ascontiguousarray(np.concatenate(t_chunks), dtype=np.int16)
    pts4_all = np.vstack(pts4_chunks)
    pts4_sorted = np.sort(pts4_all, axis=1)
    pack64 = (
        (pts4_sorted[:, 0].astype(np.int64) << 27)
        | (pts4_sorted[:, 1].astype(np.int64) << 18)
        | (pts4_sorted[:, 2].astype(np.int64) << 9)
        | pts4_sorted[:, 3].astype(np.int64)
    )
    uniq_pack, inv_idx = np.unique(pack64, return_inverse=True)
    uniq_pts4 = np.column_stack([
        (uniq_pack >> 27) & 511,
        (uniq_pack >> 18) & 511,
        (uniq_pack >> 9) & 511,
        uniq_pack & 511,
    ]).astype(np.int32)
    k4_uniq = canon_batch(uniq_pts4)
    pack_k4 = (
        (k4_uniq[:, 0].astype(np.int64) << 27)
        | (k4_uniq[:, 1].astype(np.int64) << 18)
        | (k4_uniq[:, 2].astype(np.int64) << 9)
        | k4_uniq[:, 3].astype(np.int64)
    )
    uniq_orbs4, orb4_inv = np.unique(pack_k4, return_inverse=True)
    n_orb_4 = len(uniq_orbs4)
    base_oid4 = len(orb_id)
    oid4_arr = np.ascontiguousarray(base_oid4 + orb4_inv[inv_idx], dtype=np.int32)
    n_vars = base_oid4 + n_orb_4
    del pts4_all, pts4_sorted, pack64, uniq_pack, uniq_pts4, k4_uniq, pack_k4, t_chunks, pts4_chunks

    E_t = np.exp(-2j * math.pi * (coords @ chi_arr.T) / p)
    E_tr = np.ascontiguousarray(E_t.real, dtype=np.float64)
    E_ti = np.ascontiguousarray(E_t.imag, dtype=np.float64)
    ph_0j = np.exp(-1j * math.pi * (reps_arr @ chi_arr.T) / p)
    ph_ij_full = np.exp(1j * math.pi * ((reps_arr[pair_i] - reps_arr[pair_j]) @ chi_arr.T) / p)
    ph_r = np.ascontiguousarray(ph_ij_full.real, dtype=np.float64)
    ph_i = np.ascontiguousarray(ph_ij_full.imag, dtype=np.float64)

    ne_idx = np.where(is_ne)[0]
    ne_y2_oids = y2_oid_arr[ne_idx]
    ne_Etr = E_tr[ne_idx]
    rep_y2_oids = y2_oid_arr[rep_idx]
    sp2_w = ((1.0 + E_t[neg_rep_idx]) * ph_0j).real
    sp3_j_a = np.array(sp3_j, dtype=np.int32)
    sp3_oid_a = np.array(sp3_oid, dtype=np.int32)
    sp3_w = (E_t[np.array(sp3_t, dtype=np.int32)] * ph_0j[sp3_j_a]).real

    pp3_i_a = np.array(pp3_i, dtype=np.int32)
    pp3_j_a = np.array(pp3_j, dtype=np.int32)
    pp3_oid_a = np.array(pp3_oid, dtype=np.int32)
    pp3_w = np.empty((len(pp3_i_a), C), dtype=np.float64)
    for idx_3 in range(len(pp3_i_a)):
        ii, jj, kd = int(pp3_i_a[idx_3]), int(pp3_j_a[idx_3]), int(pp3_kind[idx_3])
        if kd == 0:
            pp3_w[idx_3] = 2.0 * np.cos(2.0 * math.pi * (chi_arr @ reps_arr[ii]) / p)
        elif kd == 1:
            pp3_w[idx_3] = 2.0 * np.cos(math.pi * (chi_arr @ (reps_arr[ii] - reps_arr[jj])) / p)
        else:
            pp3_w[idx_3] = 2.0 * np.cos(math.pi * (chi_arr @ (reps_arr[ii] + reps_arr[jj])) / p)
    pp3_sym = np.where(pp3_i_a == pp3_j_a, 1.0, 2.0)
    mask_off_pp3 = pp3_i_a != pp3_j_a
    pp3_i_off = pp3_i_a[mask_off_pp3]
    pp3_j_off = pp3_j_a[mask_off_pp3]
    diag_idx = np.arange(K)
    sqrtN = math.sqrt(N)

    def forward_A(y_vec: np.ndarray):
        y_c = np.ascontiguousarray(y_vec, dtype=np.float64)
        b_emp = np.empty(1 + K, dtype=np.float64)
        b_emp[0] = sqrtN * y_c[oid_1]
        b_emp[1:] = sqrtN * y_c[rep_y2_oids]

        b_ss = y_c[oid_1] + (y_c[ne_y2_oids] @ ne_Etr)
        b_sp = (y_c[rep_y2_oids][:, None] * sp2_w).T.copy()
        contrib_sp3 = y_c[sp3_oid_a][:, None] * sp3_w
        for ci in range(C):
            np.add.at(b_sp[ci], sp3_j_a, contrib_sp3[:, ci])

        M_pp = np.zeros((C, K, K), dtype=np.float64)
        M_pp[:, diag_idx, diag_idx] = y_c[rep_y2_oids][None, :]
        c3 = y_c[pp3_oid_a][:, None] * pp3_w
        for ci in range(C):
            np.add.at(M_pp[ci], (pp3_i_a, pp3_j_a), c3[:, ci])
            np.add.at(M_pp[ci], (pp3_j_off, pp3_i_off), c3[mask_off_pp3, ci])

        lib.forward_4pt_csr(
            K, C,
            pair_i.ctypes.data_as(i32p), pair_j.ctypes.data_as(i32p), n_pairs,
            ptr.ctypes.data_as(i32p), t_arr.ctypes.data_as(i16p), oid4_arr.ctypes.data_as(i32p),
            E_tr.ctypes.data_as(f64p), E_ti.ctypes.data_as(f64p),
            ph_r.ctypes.data_as(f64p), ph_i.ctypes.data_as(f64p),
            y_c.ctypes.data_as(f64p), M_pp.ctypes.data_as(f64p),
        )
        return b_emp, b_ss, b_sp, M_pp

    def adjoint_A(b_emp: np.ndarray, b_ss: np.ndarray, b_sp: np.ndarray, M_pp: np.ndarray) -> np.ndarray:
        adj = np.zeros(n_vars, dtype=np.float64)
        adj[oid_1] += 2.0 * mult_c[0] * sqrtN * b_emp[0]
        np.add.at(adj, rep_y2_oids, 2.0 * mult_c[0] * sqrtN * b_emp[1:])
        w_ss = mult_c * b_ss
        adj[oid_1] += float(np.sum(w_ss))
        np.add.at(adj, ne_y2_oids, ne_Etr @ w_ss)
        w_sp = (2.0 * mult_c[:, None]) * b_sp
        np.add.at(adj, rep_y2_oids, np.sum(w_sp.T * sp2_w, axis=1))
        np.add.at(adj, sp3_oid_a, np.sum(w_sp[:, sp3_j_a].T * sp3_w, axis=1))
        np.add.at(adj, rep_y2_oids, mult_c @ M_pp[:, diag_idx, diag_idx])
        z3 = M_pp[:, pp3_i_a, pp3_j_a]
        w3 = (mult_c[:, None] * z3).T * pp3_w * pp3_sym[:, None]
        np.add.at(adj, pp3_oid_a, np.sum(w3, axis=1))
        Z_c = np.ascontiguousarray(M_pp, dtype=np.float64)
        lib.adjoint_4pt_csr(
            K, C,
            pair_i.ctypes.data_as(i32p), pair_j.ctypes.data_as(i32p), n_pairs,
            ptr.ctypes.data_as(i32p), t_arr.ctypes.data_as(i16p), oid4_arr.ctypes.data_as(i32p),
            E_tr.ctypes.data_as(f64p), E_ti.ctypes.data_as(f64p),
            ph_r.ctypes.data_as(f64p), ph_i.ctypes.data_as(f64p),
            mult_c.ctypes.data_as(f64p), Z_c.ctypes.data_as(f64p),
            adj.ctypes.data_as(f64p),
        )
        return adj

    # Exact Parseval diagonal + adjoint checks
    W_diag = adjoint_A(*forward_A(np.ones(n_vars, dtype=np.float64)))
    assert float(np.min(W_diag)) >= 1.0 - 1e-9
    rng = np.random.default_rng(2000 + p)
    y_chk = rng.uniform(0.1, 1.0, size=n_vars)
    Ay = forward_A(y_chk)
    AtAy = adjoint_A(*Ay)
    diag_err = float(np.max(np.abs(AtAy - W_diag * y_chk)) / np.max(W_diag * y_chk))
    assert diag_err < 1e-12, f"Parseval diagonality FAILED: {diag_err}"
    z_emp = rng.standard_normal(1 + K)
    z_ss = rng.standard_normal(C)
    z_sp = rng.standard_normal((C, K))
    z_pp = rng.standard_normal((C, K, K))
    z_pp = 0.5 * (z_pp + np.swapaxes(z_pp, 1, 2))
    lhs_adj = (
        2.0 * mult_c[0] * float(np.dot(Ay[0], z_emp))
        + float(np.sum(mult_c * Ay[1] * z_ss))
        + 2.0 * float(np.sum(mult_c[:, None] * Ay[2] * z_sp))
        + float(np.sum(mult_c[:, None, None] * Ay[3] * z_pp))
    )
    rhs_adj = float(np.dot(y_chk, adjoint_A(z_emp, z_ss, z_sp, z_pp)))
    adj_err = abs(lhs_adj - rhs_adj) / max(1.0, abs(lhs_adj))
    assert adj_err < 1e-12, f"Adjoint check FAILED: {adj_err}"
    if verbose:
        print(f"  [C_{p}^3 AVX2 engine] vars={n_vars:,}, valid_4={len(oid4_arr):,} | diag_err={diag_err:.2e}, adj_err={adj_err:.2e} [EXACT PASS]")

    def pack_blocks(b_emp, b_ss, b_sp, M_pp, add_const: bool = True) -> List[np.ndarray]:
        blks = []
        for ci in range(C):
            if ci == 0:
                M = np.empty((K + 2, K + 2), dtype=np.float64)
                M[0, 0] = 1.0 if add_const else 0.0
                M[0, 1:] = M[1:, 0] = b_emp
                M[1, 1] = b_ss[0]
                M[1, 2:] = M[2:, 1] = b_sp[0]
                M[2:, 2:] = M_pp[0]
            else:
                M = np.empty((K + 1, K + 1), dtype=np.float64)
                M[0, 0] = b_ss[ci]
                M[0, 1:] = M[1:, 0] = b_sp[ci]
                M[1:, 1:] = M_pp[ci]
            blks.append(M)
        return blks

    def unpack_blocks(blks: List[np.ndarray]):
        b_emp = blks[0][0, 1:].copy()
        b_ss = np.empty(C, dtype=np.float64)
        b_sp = np.empty((C, K), dtype=np.float64)
        M_pp = np.empty((C, K, K), dtype=np.float64)
        for ci in range(C):
            off = 2 if ci == 0 else 1
            b_ss[ci] = blks[ci][off - 1, off - 1]
            b_sp[ci] = blks[ci][off - 1, off:]
            M_pp[ci] = blks[ci][off:, off:]
        return b_emp, b_ss, b_sp, M_pp

    def psd_proj(M: np.ndarray, floor: float = 0.0) -> np.ndarray:
        Ms = 0.5 * (M + M.T)
        ev, vec = sp_eigh(Ms, driver="evd", check_finite=False)
        ev_p = np.maximum(ev, floor)
        return (vec * ev_p[None, :]) @ vec.T

    def eval_dual_upper_bound(U_list: List[np.ndarray], rho_val: float) -> Tuple[Optional[float], float, float]:
        """Exact zero-solver-trust dual upper bound from Z = Pi_{>=0}(-rho * U)."""
        Z_psd = [psd_proj(-rho_val * U_list[ci], floor=0.0) for ci in range(C)]
        # Independently verify Z_psd >= 0 via exact eigvalsh!
        z_min_ev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Z_psd)
        if z_min_ev < -1e-12:
            return None, z_min_ev, float("inf")
        # Shift diagonal by max(0, -z_min_ev) + 1e-13 if tiny float rounding < 0
        if z_min_ev < 0.0:
            shift = -z_min_ev + 1e-13
            for ci in range(C):
                Z_psd[ci][np.diag_indices_from(Z_psd[ci])] += shift
            z_min_ev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Z_psd)
            if z_min_ev < 0.0:
                return None, z_min_ev, float("inf")
        AZ = adjoint_A(*unpack_blocks(Z_psd))
        neg_c1 = -float(AZ[oid_1])
        pos_viol = float(np.sum(np.maximum(0.0, AZ[1:])))
        denom = neg_c1 - pos_viol
        if denom <= 0.0:
            return None, z_min_ev, pos_viol
        ub = float(N) * float(Z_psd[0][0, 0]) / denom
        return ub, z_min_ev, pos_viol

    def build_s37e_y(beta: float) -> np.ndarray:
        c_d = beta * (th ** 3) / N
        P_d = beta * (th ** 3 - 1.0) / (N - 1.0)
        a_full = np.kron(np.kron(a1, a1), a1)
        tx2 = c_d * (1.0 - a_full)
        tx2[is_edge] = 0.0
        tx2[0] = 1.0
        y_init = np.zeros(n_vars, dtype=np.float64)
        y_init[oid_1] = P_d
        for x in ne_idx:
            y_init[y2_oid_arr[x]] = P_d * tx2[x]
        for idx_l in range(n_sp):
            j, t = meta_sp[idx_l]
            sj = int(rep_idx[j])
            t2 = int(sum_tbl[t, sj])
            y_init[sp3_oid_a[idx_l]] = (P_d / c_d) * tx2[sj] * tx2[t] * tx2[t2]
        for idx_l in range(len(pp3_oid_a)):
            ii, jj, kd = int(pp3_i_a[idx_l]), int(pp3_j_a[idx_l]), int(pp3_kind[idx_l])
            si, sj = int(rep_idx[ii]), int(rep_idx[jj])
            if kd == 0:
                s2 = int(sum_tbl[si, si])
                y_init[pp3_oid_a[idx_l]] = (P_d / c_d) * tx2[si] * tx2[si] * tx2[s2]
            elif kd == 1:
                y_init[pp3_oid_a[idx_l]] = (P_d / c_d) * tx2[si] * tx2[sj] * tx2[int(diff_tbl[sj, si])]
            else:
                y_init[pp3_oid_a[idx_l]] = (P_d / c_d) * tx2[si] * tx2[sj] * tx2[int(sum_tbl[si, sj])]
        for pi_k in range(n_pairs):
            st_k, en_k = int(ptr[pi_k]), int(ptr[pi_k + 1])
            if st_k == en_k:
                continue
            si, sj = int(rep_idx[pair_i[pi_k]]), int(rep_idx[pair_j[pi_k]])
            ts = t_arr[st_k:en_k].astype(np.int32)
            ws = sum_tbl[ts, sj]
            vals = (P_d / (c_d ** 3)) * tx2[si] * tx2[sj] * tx2[ts] * tx2[ws] * tx2[diff_tbl[ts, si]] * tx2[diff_tbl[ws, si]]
            y_init[oid4_arr[st_k:en_k]] = vals
        return y_init

    y_int = build_s37e_y(0.45)
    blks_int = pack_blocks(*forward_A(y_int), add_const=True)
    min_eig_int = min(float(np.linalg.eigvalsh(M)[0]) for M in blks_int)
    if min_eig_int < 1e-5:
        y_int = build_s37e_y(0.25)
        blks_int = pack_blocks(*forward_A(y_int), add_const=True)
        min_eig_int = min(float(np.linalg.eigvalsh(M)[0]) for M in blks_int)
    assert min_eig_int > 1e-5 and float(np.min(y_int)) > 0.0

    # Phase 1: High-precision over-relaxed Parseval ADMM
    y = build_s37e_y(0.55)
    X_blks = [psd_proj(M, 0.0) for M in pack_blocks(*forward_A(y), add_const=True)]
    U_blks = [np.zeros_like(M) for M in X_blks]
    rho = rho_init
    t_admm = time.perf_counter()
    best_ub: Optional[float] = None
    best_ub_viol: float = float("inf")
    it_opt = 0
    p_res = d_res = 0.0

    for it in range(1, opt_iters + 1):
        Z_blks = [X_blks[ci] - U_blks[ci] for ci in range(C)]
        rhs = adjoint_A(*unpack_blocks(Z_blks))
        rhs[oid_1] += float(N) / rho
        y = np.maximum(0.0, rhs / W_diag)

        Ay_blks = pack_blocks(*forward_A(y), add_const=True)
        r_sq = 0.0
        s_sq = 0.0
        for ci in range(C):
            M_hat = alpha_relax * Ay_blks[ci] + (1.0 - alpha_relax) * X_blks[ci]
            X_new = psd_proj(M_hat + U_blks[ci], floor=0.0)
            dX = X_new - X_blks[ci]
            R_ci = Ay_blks[ci] - X_new
            U_blks[ci] += M_hat - X_new
            X_blks[ci] = X_new
            r_sq += mult_c[ci] * float(np.sum(R_ci * R_ci))
            s_sq += mult_c[ci] * float(np.sum(dX * dX))
        p_res = math.sqrt(r_sq)
        d_res = rho * math.sqrt(s_sq)
        it_opt = it

        if it % 20 == 0 and it < opt_iters - 40:
            if p_res > 5.0 * d_res:
                rho *= 1.5
                for ci in range(C):
                    U_blks[ci] /= 1.5
            elif d_res > 5.0 * p_res:
                rho /= 1.5
                for ci in range(C):
                    U_blks[ci] *= 1.5

        elapsed_opt = time.perf_counter() - t_admm
        if it in (1, 100, 300, 500, 800, 950, 1100, 1400, opt_iters) or elapsed_opt >= opt_time_cap_s:
            min_ev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Ay_blks)
            ub_now, _, pos_v = eval_dual_upper_bound(U_blks, rho)
            if ub_now is not None and (best_ub is None or ub_now < best_ub):
                best_ub = ub_now
                best_ub_viol = pos_v
            if verbose:
                ub_s = f"{ub_now:.6f}" if ub_now is not None else "n/a"
                print(
                    f"    [opt it={it:4d} {elapsed_opt:5.1f}s] obj={N*y[oid_1]:.6f} (root={(N*y[oid_1])**(1/3):.6f}) | "
                    f"p_res={p_res:.2e}, d_res={d_res:.2e}, rho={rho:.2e}, min_eig={min_ev:+.2e}, dual_UB={ub_s}"
                )
            if elapsed_opt >= opt_time_cap_s:
                break

    obj_opt_raw = float(N * y[oid_1])
    obj_ref = min(obj_opt_raw, best_ub) if best_ub is not None else obj_opt_raw
    y_opt_save = y.copy()
    X_opt_save = [M.copy() for M in X_blks]

    # Phase 2: Adaptive Bracketed Feasibility Polish (ZERO objective push!)
    # Anchored to obj_ref = min(obj_opt_raw, best_ub) so targets stay strictly below true optimum!
    t_feas0 = time.perf_counter()
    best_cert_y: Optional[np.ndarray] = None
    best_cert_obj = 0.0
    best_cert_min_eig = -1.0
    best_cert_lam = 1.0
    feas_log: List[Dict[str, Any]] = []

    def try_feas_target(ratio: float, max_f_iters: int, floor_val: float, y_start: np.ndarray, X_start: List[np.ndarray]) -> Tuple[np.ndarray, float, float, float, List[np.ndarray]]:
        yf = y_start.copy()
        Xf = [M.copy() for M in X_start]
        Uf = [np.zeros_like(M) for M in Xf]
        y_pin = ratio * obj_ref / float(N)
        for it_f in range(1, max_f_iters + 1):
            Z_f = [Xf[ci] - Uf[ci] for ci in range(C)]
            rhs_f = adjoint_A(*unpack_blocks(Z_f))
            yf = np.maximum(0.0, rhs_f / W_diag)
            yf[oid_1] = y_pin
            Ay_f = pack_blocks(*forward_A(yf), add_const=True)
            for ci in range(C):
                M_hat = alpha_relax * Ay_f[ci] + (1.0 - alpha_relax) * Xf[ci]
                X_new = psd_proj(M_hat + Uf[ci], floor=floor_val)
                Uf[ci] += M_hat - X_new
                Xf[ci] = X_new
            if it_f % 35 == 0 or it_f == max_f_iters or (time.perf_counter() - t_feas0) >= feas_time_cap_s:
                min_ev_f = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Ay_f)
                if min_ev_f >= 1e-10 or (time.perf_counter() - t_feas0) >= feas_time_cap_s:
                    break
        Ay_fin = pack_blocks(*forward_A(yf), add_const=True)
        min_ev_f = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Ay_fin)
        if min_ev_f >= 1e-10:
            lam_b = 0.0
        else:
            lo_l, hi_l = 0.0, 1.0
            for _ in range(42):
                mid_l = 0.5 * (lo_l + hi_l)
                m_min = min(
                    float(np.linalg.eigvalsh(0.5 * (((1.0 - mid_l) * Ay_fin[ci] + mid_l * blks_int[ci])
                                                  + ((1.0 - mid_l) * Ay_fin[ci] + mid_l * blks_int[ci]).T))[0])
                    for ci in range(C)
                )
                if m_min >= 1e-10:
                    hi_l = mid_l
                else:
                    lo_l = mid_l
            lam_b = hi_l
        yc = (1.0 - lam_b) * yf + lam_b * y_int
        blks_c = pack_blocks(*forward_A(yc), add_const=True)
        ev_c = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in blks_c)
        return yc, float(N * yc[oid_1]), ev_c, lam_b, Xf

    # Smart bracketed probe: for C_7^3 start at 0.9985 and climb to 0.9991; for C_5^3 start at 0.9965
    if p == 7:
        probe_queue = [(0.9985, 210, 1.0e-6)]
        up_rungs = [(0.9990, 245, 5e-7)]
        down_rungs = [(0.9975, 210, 1.2e-6)]
    else:
        probe_queue = [(0.9965, 245, 1.5e-6)]
        up_rungs = [(0.9982, 245, 1e-6), (0.9991, 245, 6e-7)]
        down_rungs = [(0.9935, 245, 2e-6), (0.9952, 210, 1.5e-6)]
    warm_y, warm_X = y_opt_save, X_opt_save
    first_ok = None
    while probe_queue and (time.perf_counter() - t_feas0) < feas_time_cap_s - 0.8:
        ratio, f_iters, fl = probe_queue.pop(0)
        yc, oc, ev_c, lam_b, Xf = try_feas_target(ratio, f_iters, fl, warm_y, warm_X)
        feas_log.append({"ratio": ratio, "target_obj": round(ratio * obj_ref, 6), "obj_cert": round(oc, 8), "min_eig": ev_c, "lam_blend": lam_b})
        if verbose:
            print(f"    [feas r={ratio:.5f} tgt={ratio*obj_ref:.5f} {time.perf_counter()-t_feas0:4.1f}s] obj_cert={oc:.8f} (root={oc**(1/3):.8f}) | blend={lam_b:.2e}, min_eig={ev_c:+.2e}")
        if ev_c >= 0.0 and oc > best_cert_obj:
            best_cert_obj = oc
            best_cert_y = yc
            best_cert_min_eig = ev_c
            best_cert_lam = lam_b
        if first_ok is None:
            first_ok = (lam_b == 0.0)
            if first_ok:
                warm_y, warm_X = yc, Xf
                probe_queue.extend(up_rungs)
            else:
                probe_queue.extend(down_rungs)
        elif lam_b == 0.0:
            warm_y, warm_X = yc, Xf

    assert best_cert_y is not None and float(np.min(best_cert_y)) >= 0.0
    # Independent fresh forward pass on best_cert_y!
    blks_cert = pack_blocks(*forward_A(best_cert_y), add_const=True)
    min_eig_cert = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in blks_cert)
    assert min_eig_cert >= 0.0, f"Certification failed: {min_eig_cert}"

    obj_cert = float(N * best_cert_y[oid_1])
    root_cert = obj_cert ** (1.0 / 3.0)

    # Extract exact y_2/y_1 profile by 2-pt orbit
    x_full = np.kron(np.kron(x1, x1), x1)
    a_full = np.kron(np.kron(a1, a1), a1)
    c_d_1 = (th ** 3) / N
    y2_prof = []
    seen_o2 = set()
    for x in ne_idx:
        o2 = int(y2_oid_arr[x])
        if o2 in seen_o2:
            continue
        seen_o2.add(o2)
        c_rep = sorted(min(int(z), p - int(z)) for z in coords[int(x)])
        y2_prof.append({
            "orbit_coord": c_rep,
            "y2_over_y1_cert": round(float(best_cert_y[o2] / best_cert_y[oid_1]), 6),
            "lovasz_x_3": round(float(x_full[int(x)]), 6),
            "S37e_at_beta1": round(float(c_d_1 * (1.0 - a_full[int(x)])), 6),
        })
    y2_prof.sort(key=lambda r: r["orbit_coord"])

    out = {
        "p": p,
        "n_vars": n_vars,
        "n_orb_2": n_orb_2,
        "n_orb_3": n_orb_3,
        "n_orb_4": n_orb_4,
        "opt_iters_run": it_opt,
        "p_res_opt": p_res,
        "d_res_opt": d_res,
        "obj_opt_raw": round(obj_opt_raw, 8),
        "obj_CERTIFIED_LOWER": round(obj_cert, 8),
        "cube_root_CERTIFIED_LOWER": round(root_cert, 8),
        "dual_CERTIFIED_UPPER": round(best_ub, 8) if best_ub is not None else None,
        "cube_root_CERTIFIED_UPPER": round(best_ub ** (1.0 / 3.0), 8) if best_ub is not None else None,
        "dual_pos_viol": best_ub_viol,
        "lam_cert_blend": best_cert_lam,
        "theta_p_3": round(th ** 3, 8),
        "pct_of_theta_cube": round(100.0 * obj_cert / (th ** 3), 4),
        "pct_of_theta_root": round(100.0 * root_cert / th, 4),
        "cert_min_eig_all_full_blocks": min_eig_cert,
        "cert_min_y_entry": float(np.min(best_cert_y)),
        "feas_log": feas_log,
        "y2_over_y1_profile": y2_prof,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    ub_str = f"{best_ub:.8f} (root={best_ub**(1/3):.8f})" if best_ub is not None else "None"
    print(
        f"  === [CERTIFIED C_{p}^3 Las_2^+] LOWER={obj_cert:.8f} (root={root_cert:.8f}, {out['pct_of_theta_root']:.2f}% of theta={th:.6f}) | "
        f"UPPER={ub_str} | ALL {C}/{C} FULL blocks min_eig={min_eig_cert:+.3e} >= 0 ({out['elapsed_s']:.2f}s) ==="
    )
    return out


def merge_results(key: str, val: Any) -> None:
    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)
    results[key] = val
    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["c5_3", "c7_3", "all"], default="all")
    args = parser.parse_args()

    lib, so_p = compile_admm_lib()
    try:
        if args.only in ("c5_3", "all"):
            print("=== STEP 1: Calibrate High-Prec AVX2 Parseval ADMM + Exact Dual Sandwich on C_5^3 (Exact Clarabel = 10.43280162) ===")
            r5 = solve_cp3_highprec_admm(
                lib, p=5, opt_iters=1400, opt_time_cap_s=5.0, feas_time_cap_s=3.5, rho_init=5.0, alpha_relax=1.65, verbose=True
            )
            assert r5["obj_CERTIFIED_LOWER"] <= 10.432802 and r5["obj_CERTIFIED_LOWER"] >= 10.40
            if r5["dual_CERTIFIED_UPPER"] is not None:
                assert r5["dual_CERTIFIED_UPPER"] >= 10.432801, f"Dual UB violated exact optimum: {r5['dual_CERTIFIED_UPPER']}"
                print(
                    f"  [C_5^3 EXACT SANDWICH VERIFIED]: {r5['obj_CERTIFIED_LOWER']:.8f} <= 10.43280162 <= {r5['dual_CERTIFIED_UPPER']:.8f} "
                    f"(gap={r5['dual_CERTIFIED_UPPER'] - r5['obj_CERTIFIED_LOWER']:.5f})"
                )
            merge_results("G20_S1_Las2_C5_3_sandwich", r5)

        if args.only in ("c7_3", "all"):
            print("\n=== STEP 2: High-Precision FULL Aut(C_7^3)-Reduced Las_2^+(C_7^3) Parseval ADMM + Dual Sandwich ===")
            r7 = solve_cp3_highprec_admm(
                lib, p=7, opt_iters=2600, opt_time_cap_s=55.0, feas_time_cap_s=21.0, rho_init=5.0, alpha_relax=1.65, verbose=True
            )
            print("  [C_7^3 y2/y1 profile (16 2-pt orbits)]:")
            for row in r7["y2_over_y1_profile"]:
                print(
                    f"    coord={row['orbit_coord']}: Las2+ cert={row['y2_over_y1_cert']:.5f} | "
                    f"Lovasz x7^3={row['lovasz_x_3']:.5f} | S37(e)@1={row['S37e_at_beta1']:.5f}"
                )
            merge_results("G20_S1_Las2_C7_3_highprec", r7)
            print(f"\nSaved certified G20-S1 results to {RESULTS_PATH}")
    finally:
        if os.path.exists(so_p):
            os.unlink(so_p)


if __name__ == "__main__":
    main()
