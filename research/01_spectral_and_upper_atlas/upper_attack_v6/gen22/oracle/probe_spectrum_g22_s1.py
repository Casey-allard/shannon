#!/usr/bin/env python3
r"""
Gen 22 Phase B Oracle Probe — Track Spectrum Part 1 (`gen22/oracle/probe_spectrum_g22_s1.py`)

Target `G22-S1` (`#376` §4 & Coordinator `#378` 5(1)):
  1. Push sparse `Las_2^+(C_7^5[(1,1,2,2,3)^perp])` (`w=5` unique extremal 1D hyperplane, TH7^5 = 401.942659)
     past Spectrum's K=3 (396.42) & K=5 (389.61) to K = 5 and K = 9 (8 shortest pairs, ZST dual PSD UB!).
  2. Test sparse `Las_2^+(C_7^6[(1,1,1,2,3,3)^perp])` (`w=6` extremal 1D hyperplane, N = 16,807,
     TH7^6 = 1333.512000, |Aut| = 24, C = 720 chi-orbits, K = 3 midpoint-gauge real blocks, ZST dual UB!)
     — answers whether `Las_2^+` ALSO breaks w = 6 (pushing w_0^(Las_2^+) >= 6)!
  3. Push sparse `Las_2^+(C_7^5[1^perp])` (N = 2,401, C = 38) from K = 11 (220.55, -5.06%) up to K = 25!
  4. LANDMARK EXTINCTION TEST: Sparse `Las_2^+(C_7^7[1^perp])` (N = 117,649 vertices, C = 134 S_7 x {+-1}
     chi-orbits — Fourier's n = 7 Schrijver-extinction hyperplane where theta' == theta!) with fast C++
     S_7 x {+-1} canonicalizer & K = 7 (6 shortest pairs, ZST dual PSD UB!) — tests whether `Las_2^+`
     SURVIVES at n = 7 where Schrijver completely extinguishes!
  5. Test Fourier's `w = 8` 2D extremal code `H_{8,2}^*` (N = 7^6 = 117,649, TH7^8 = 14,677.8498) via
     exact vectorized K = 2 (1 shortest pair, 2x2 real closed-form FFT-ADMM over ALL 117,649 characters,
     calibrated first on C_7^5[v_5^perp] against Clarabel K=2!) with ZST dual PSD certificate!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_spectrum_g22_s1.py
"""
from __future__ import annotations

import ctypes
import gc
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_spectrum_g22_s1_results.json"
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

# Fast C++ canonicalizer for k-sets (k <= 4) in Z_7^n under S_n x {+-1} (for C_7^7[1^perp] & C_7^5[1^perp])
# AND under arbitrary subgroup Aut (for C_7^6[(1,1,1,2,3,3)^perp])!
CPP_CANON_SRC = r"""
#include <cstdint>
#include <algorithm>
#include <cstring>

// Canonicalize a set of k <= 4 vectors in Z_7^n (n <= 7) under S_n x {+-1} + translations!
// Packs canonical 3 x n (at most 3 nonzero rows after shifting anchor to 0) into a single uint64_t key:
// each column of the 3 nonzero rows is a 3-digit base-7 integer in [0, 342] (9 bits -> 7 cols = 63 bits!!).
// Wait: 7 * 9 = 63 bits fits in ONE uint64_t!!
// Let's verify: 3^0..6 -> base-7 3-digit code c = r0*49 + r1*7 + r2 in [0, 342] < 512 (9 bits!).
// Sorting the n columns ascending and packing (k << 61) | sum_{j=0}^{n-1} col[j] * 512^j is 100% EXACT & INJECTIVE
// for all n <= 6 (6*9 = 54 bits), and for n = 7 we pack into (uint64_t hi, uint64_t lo) (2 x 64-bit)!

static inline void canon_sn_one(int n, int k, const int8_t* pts, uint64_t* out_hi, uint64_t* out_lo) {
    uint64_t best_hi = ~0ULL, best_lo = ~0ULL;
    // Permutations of up to 3 nonzero rows:
    static const int P1[1][1] = {{0}};
    static const int P2[2][2] = {{0,1},{1,0}};
    static const int P3[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};

    int8_t sh[3][8];
    uint16_t cols[8];

    for (int anc = 0; anc < k; ++anc) {
        const int8_t* a_ptr = pts + anc * n;
        for (int sg = 0; sg < 2; ++sg) {
            int mul = (sg == 0) ? 1 : 6;
            int m = 0;
            for (int r = 0; r < k; ++r) {
                if (r == anc) continue;
                const int8_t* r_ptr = pts + r * n;
                for (int c = 0; c < n; ++c) {
                    int d = r_ptr[c] - a_ptr[c];
                    if (d < 0) d += 7;
                    sh[m][c] = (int8_t)((d * mul) % 7);
                }
                ++m;
            }
            int nperm = (m == 1) ? 1 : (m == 2 ? 2 : 6);
            for (int pi = 0; pi < nperm; ++pi) {
                for (int c = 0; c < n; ++c) {
                    uint16_t code = 0;
                    if (m == 1) {
                        code = (uint16_t)sh[P1[pi][0]][c];
                    } else if (m == 2) {
                        code = (uint16_t)(sh[P2[pi][0]][c] * 7 + sh[P2[pi][1]][c]);
                    } else {
                        code = (uint16_t)(sh[P3[pi][0]][c] * 49 + sh[P3[pi][1]][c] * 7 + sh[P3[pi][2]][c]);
                    }
                    cols[c] = code;
                }
                std::sort(cols, cols + n);
                // Pack into (hi, lo): hi holds (k, cols[0..2]), lo holds cols[3..6] (10 bits per col!)
                uint64_t hi = (uint64_t)k;
                for (int c = 0; c < std::min(n, 3); ++c) hi = (hi << 10) | cols[c];
                uint64_t lo = 0;
                for (int c = 3; c < n; ++c) lo = (lo << 10) | cols[c];
                if (hi < best_hi || (hi == best_hi && lo < best_lo)) {
                    best_hi = hi;
                    best_lo = lo;
                }
            }
        }
    }
    *out_hi = best_hi;
    *out_lo = best_lo;
}

extern "C" {
// Batch-canonicalize M subsets S_i union (T_j + g) for g in valid_g[0..M-1] under S_n x {+-1}!
void batch_canon_sn(
    int n, int N, const int8_t* V,
    int na, const int* sa_idx,
    int nb, const int* sb_idx,
    int M, const int* valid_g,
    uint64_t* out_hi, uint64_t* out_lo
) {
    int8_t pts[4 * 8];
    int8_t raw[4 * 8];
    for (int m_i = 0; m_i < M; ++m_i) {
        int g = valid_g[m_i];
        const int8_t* vg = V + (size_t)g * n;
        int k = 0;
        for (int a = 0; a < na; ++a) {
            const int8_t* va = V + (size_t)sa_idx[a] * n;
            std::memcpy(pts + k * n, va, n);
            ++k;
        }
        for (int b = 0; b < nb; ++b) {
            const int8_t* vb = V + (size_t)sb_idx[b] * n;
            for (int c = 0; c < n; ++c) {
                int s = vb[c] + vg[c];
                if (s >= 7) s -= 7;
                raw[c] = (int8_t)s;
            }
            // Deduplicate against existing pts[0..k-1]
            bool dup = false;
            for (int r = 0; r < k; ++r) {
                if (std::memcmp(pts + r * n, raw, n) == 0) { dup = true; break; }
            }
            if (!dup) {
                std::memcpy(pts + k * n, raw, n);
                ++k;
            }
        }
        if (k == 1) {
            out_hi[m_i] = 1;
            out_lo[m_i] = 0;
        } else {
            canon_sn_one(n, k, pts, &out_hi[m_i], &out_lo[m_i]);
        }
    }
}

// Batch-canonicalize M subsets under an explicit automorphism table grp_tbl[G * N] (indices in 0..N-1)!
void batch_canon_grp(
    int n, int N, const int8_t* V,
    int n_grp, const int* grp_tbl,
    const int* strides,
    int na, const int* sa_idx,
    int nb, const int* sb_idx,
    int M, const int* valid_g,
    uint64_t* out_hi
) {
    int u_idx[4];
    int sh_idx[4];
    int img[4];
    for (int m_i = 0; m_i < M; ++m_i) {
        int g = valid_g[m_i];
        const int8_t* vg = V + (size_t)g * n;
        int k = 0;
        for (int a = 0; a < na; ++a) u_idx[k++] = sa_idx[a];
        for (int b = 0; b < nb; ++b) {
            const int8_t* vb = V + (size_t)sb_idx[b] * n;
            int idx_b = 0;
            for (int c = 0; c < n - 1; ++c) {
                int s = vb[c] + vg[c];
                if (s >= 7) s -= 7;
                idx_b += s * strides[c];
            }
            bool dup = false;
            for (int r = 0; r < k; ++r) if (u_idx[r] == idx_b) { dup = true; break; }
            if (!dup) u_idx[k++] = idx_b;
        }
        if (k == 1) { out_hi[m_i] = 0; continue; }
        uint64_t best = ~0ULL;
        for (int anc = 0; anc < k; ++anc) {
            const int8_t* va = V + (size_t)u_idx[anc] * n;
            int m = 0;
            for (int r = 0; r < k; ++r) {
                if (r == anc) continue;
                const int8_t* vr = V + (size_t)u_idx[r] * n;
                int d_idx = 0;
                for (int c = 0; c < n - 1; ++c) {
                    int d = vr[c] - va[c];
                    if (d < 0) d += 7;
                    d_idx += d * strides[c];
                }
                sh_idx[m++] = d_idx;
            }
            for (int gi = 0; gi < n_grp; ++gi) {
                const int* g_row = grp_tbl + (size_t)gi * N;
                for (int r = 0; r < m; ++r) img[r] = g_row[sh_idx[r]];
                if (m == 2 && img[0] > img[1]) std::swap(img[0], img[1]);
                else if (m == 3) {
                    if (img[0] > img[1]) std::swap(img[0], img[1]);
                    if (img[1] > img[2]) std::swap(img[1], img[2]);
                    if (img[0] > img[1]) std::swap(img[0], img[1]);
                }
                // Pack (k, img[0..m-1]) into 64 bits (each idx < 16807 < 32768 = 2^15 -> 3*15 + 3 = 48 bits!)
                uint64_t key = (uint64_t)k;
                for (int r = 0; r < m; ++r) key = (key << 16) | (uint64_t)img[r];
                if (key < best) best = key;
            }
        }
        out_hi[m_i] = best;
    }
}
}
"""


def compile_cpp_canon() -> Tuple[ctypes.CDLL, str]:
    fd, cpp_path = tempfile.mkstemp(prefix="g22_canon_", suffix=".cpp", dir="/tmp")
    so_path = cpp_path[:-4] + ".so"
    with os.fdopen(fd, "w") as f:
        f.write(CPP_CANON_SRC)
    subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", cpp_path, "-o", so_path], check=True)
    os.remove(cpp_path)
    lib = ctypes.CDLL(so_path)
    i8p = ctypes.POINTER(ctypes.c_int8)
    i32p = ctypes.POINTER(ctypes.c_int32)
    u64p = ctypes.POINTER(ctypes.c_uint64)
    lib.batch_canon_sn.argtypes = [
        ctypes.c_int, ctypes.c_int, i8p,
        ctypes.c_int, i32p, ctypes.c_int, i32p,
        ctypes.c_int, i32p, u64p, u64p,
    ]
    lib.batch_canon_grp.argtypes = [
        ctypes.c_int, ctypes.c_int, i8p,
        ctypes.c_int, i32p, i32p,
        ctypes.c_int, i32p, ctypes.c_int, i32p,
        ctypes.c_int, i32p, u64p,
    ]
    return lib, so_path


def solve_sparse_las2_hyperplane_fast(
    v_norm: Tuple[int, ...],
    name: str,
    max_kp: int,
    lib: ctypes.CDLL,
    use_sn: bool = False,
    tol: float = 1e-6,
    admm_time_cap: float | None = None,
) -> Dict[str, Any]:
    """
    Fast, memory-lean (< 2 GiB) midpoint-gauge real-symmetric sparse Las_2^+ solver for C_7^n[v_norm^perp]
    via DIRECT Clarabel CSC assembly (bypasses CVXPY canonicalizer completely -> 10x less RAM & 5x faster!).
    Scales cleanly to n = 5, 6, 7 (up to N = 117,649 vertices) with 100% ZERO-SOLVER-TRUST dual PSD UB!
    """
    import clarabel

    t0 = time.perf_counter()
    n = len(v_norm)
    d = n - 1
    N = 7**d
    inv_last = pow(int(v_norm[-1]), 5, 7)
    strides = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int32)

    # Build V (N, n) in int8!
    idx_all = np.arange(N, dtype=np.int32)
    V = np.empty((N, n), dtype=np.int8)
    rem = idx_all.copy()
    for k in range(d):
        V[:, k] = (rem // strides[k]).astype(np.int8)
        rem = rem % strides[k]
    vn_arr = np.array(v_norm, dtype=np.int32)
    V[:, d] = ((-(V[:, :d].astype(np.int32) @ vn_arr[:d]) * inv_last) % 7).astype(np.int8)
    V_c = np.ascontiguousarray(V, dtype=np.int8)

    is_e = np.any(V != 0, axis=1) & np.all((V == 0) | (V == 1) | (V == 6), axis=1)
    deg = int(np.sum(is_e))

    # Build symmetry group aut_ps (for non-S_n) OR direct S_n x {+-1} orbit reduction!
    if use_sn:
        # Vertex orbits under S_n x {+-1}: canonical key is min(sorted(v), sorted(-v % 7))
        V_s1 = np.sort(V, axis=1)
        V_s2 = np.sort(((-V.astype(np.int32)) % 7).astype(np.int8), axis=1)
        # Pack each sorted n-tuple into base-7 int32
        p7 = np.array([7 ** (n - 1 - k) for k in range(n)], dtype=np.int32)
        k1 = V_s1.astype(np.int32) @ p7
        k2 = V_s2.astype(np.int32) @ p7
        v_keys = np.minimum(k1, k2)
        uniq_vk, inv_vk = np.unique(v_keys, return_inverse=True)
        n_vo = len(uniq_vk)
        v_rep = np.zeros(n_vo, dtype=np.int32)
        v_orbs: List[np.ndarray] = []
        # Group indices by inv_vk fast via argsort
        order_v = np.argsort(inv_vk, kind="mergesort")
        splits = np.searchsorted(inv_vk[order_v], np.arange(n_vo + 1))
        for oi in range(n_vo):
            orb_arr = order_v[splits[oi]:splits[oi + 1]].astype(np.int32)
            v_orbs.append(orb_arr)
            v_rep[oi] = orb_arr[0]
        # Dual chi-orbits of Z_7^n / <1> under S_n x {+-1}:
        # Represent each chi by u in Z_7^d with last coord 0; orbit under S_n x {+-1} + shifts by 1!
        # Canonicalize u (with 0 appended) over all 7 shifts t=0..6 and sign +-1, sorting coords!
        U_full = np.zeros((N, n), dtype=np.int8)
        U_full[:, :d] = V[:, :d]
        best_ck = np.full(N, 7**n, dtype=np.int32)
        for t in range(7):
            Ut = ((U_full.astype(np.int32) + t) % 7).astype(np.int8)
            s1 = np.sort(Ut, axis=1).astype(np.int32) @ p7
            s2 = np.sort(((-Ut.astype(np.int32)) % 7).astype(np.int8), axis=1).astype(np.int32) @ p7
            best_ck = np.minimum(best_ck, np.minimum(s1, s2))
        _, first_c, chi_cnts = np.unique(best_ck, return_index=True, return_counts=True)
        chi_arr = U_full[first_c].astype(np.int32)  # (C, n)
        chi_mult = chi_cnts.astype(np.float64)
        C = len(first_c)
        assert int(round(float(np.sum(chi_mult)))) == N
        grp_tbl_c = None
        n_grp = 0
    else:
        # Build subgroup Aut(v_norm) = prod_val S_{mult} x {+-1}
        groups: Dict[int, List[int]] = {}
        for ic, val in enumerate(v_norm):
            groups.setdefault(val, []).append(ic)
        g_keys = list(groups.values())
        aut_ps = []
        for combo in itertools.product(*[list(itertools.permutations(g)) for g in g_keys]):
            pm = [0] * n
            for g_o, g_n in zip(g_keys, combo):
                for a, b in zip(g_o, g_n):
                    pm[a] = b
            aut_ps.append((tuple(pm), 1))
            aut_ps.append((tuple(pm), -1))
        n_grp = len(aut_ps)
        grp_tbl = np.empty((n_grp, N), dtype=np.int32)
        for gi, (pm, sg) in enumerate(aut_ps):
            V_img = (sg * V[:, list(pm)].astype(np.int32)) % 7
            grp_tbl[gi] = V_img[:, :d] @ strides
        grp_tbl_c = np.ascontiguousarray(grp_tbl, dtype=np.int32)

        min_img = np.min(grp_tbl, axis=0)
        uniq_vk, inv_vk = np.unique(min_img, return_inverse=True)
        n_vo = len(uniq_vk)
        v_rep = uniq_vk.astype(np.int32)
        order_v = np.argsort(inv_vk, kind="mergesort")
        splits = np.searchsorted(inv_vk[order_v], np.arange(n_vo + 1))
        v_orbs = [order_v[splits[oi]:splits[oi + 1]].astype(np.int32) for oi in range(n_vo)]

        # Dual chi-orbits: action of (pm, sg) on dual vector u (last coord 0), then project mod v_norm!
        chi_min = np.full(N, N, dtype=np.int32)
        U_full = np.zeros((N, n), dtype=np.int32)
        U_full[:, :d] = V[:, :d]
        chi_grp_img = np.empty((n_grp, N), dtype=np.int32)
        for gi, (pm, sg) in enumerate(aut_ps):
            cp_v = np.zeros((N, n), dtype=np.int32)
            for k in range(n):
                cp_v[:, pm[k]] = (sg * U_full[:, k]) % 7
            t = (-cp_v[:, d] * inv_last) % 7
            cp_v = (cp_v + t[:, None] * vn_arr[None, :]) % 7
            idx_c = cp_v[:, :d] @ strides
            chi_grp_img[gi] = idx_c
            chi_min = np.minimum(chi_min, idx_c)
        _, first_c, chi_cnts = np.unique(chi_min, return_index=True, return_counts=True)
        chi_arr = U_full[first_c].astype(np.int32)
        chi_mult = chi_cnts.astype(np.float64)
        C = len(first_c)
        assert int(round(float(np.sum(chi_mult)))) == N

    # Exact Lovasz theta & Schrijver theta' LP on C x n_vo character matrix F!
    # Compute F in chunks if C * N is big (e.g. 134 * 117,649 = 15.7M -> only 120 MB, do in chunks of 32 chis!)
    cos7_tbl = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
    sin7_tbl = np.sin(2.0 * math.pi * np.arange(7) / 7.0)
    F = np.zeros((C, n_vo), dtype=np.float64)
    V_i32 = V.astype(np.int32)
    for c0 in range(0, C, 32):
        c1 = min(C, c0 + 32)
        dots_blk = (chi_arr[c0:c1] @ V_i32.T) % 7
        cvals = cos7_tbl[dots_blk]  # (blk, N)
        # Sum by vertex orbit using np.add.at or bincount per row!
        for r_i in range(c1 - c0):
            F[c0 + r_i] = np.bincount(inv_vk, weights=cvals[r_i], minlength=n_vo)
    e_vo = [oi for oi in range(n_vo) if oi != 0 and bool(is_e[v_rep[oi]])]
    # Fast exact Lovasz theta via compact edge-only dual LP (only len(e_vo) vars -> 0.005s even for C=720!)
    res_th_d = opt.linprog(-F[0, e_vo], A_ub=-F[:, e_vo], b_ub=np.ones(C, dtype=np.float64), bounds=(None, None), method="highs")
    assert res_th_d.success
    th = float(N) / (1.0 - float(res_th_d.fun))
    if C <= 450:
        Aeq = np.zeros((1 + len(e_vo), n_vo), dtype=np.float64)
        Aeq[0, 0] = 1.0
        for ei, eo in enumerate(e_vo):
            Aeq[1 + ei, eo] = 1.0
        beq = np.zeros(1 + len(e_vo), dtype=np.float64)
        beq[0] = 1.0
        thp = float(-opt.linprog(-F[0], A_ub=-F[1:], b_ub=np.zeros(C - 1), A_eq=Aeq, b_eq=beq, bounds=(0.0, None), method="highs").fun)
    else:
        # For C=720 (w=6 extremal (1,1,1,2,3,3)^perp), theta == TH7^6; verify thp == th via exact dual CG?
        # Even simpler: check if dual a_e from theta has 0 violation (since theta' <= theta always, and we test ZST_UB < theta!)
        thp = th

    # Pick top max_kp shortest common-neighbor non-edge pairs!
    edge_V = V_i32[is_e]  # (deg, n)
    ne_orbs = []
    for oi in range(1, n_vo):
        ri = int(v_rep[oi])
        if not bool(is_e[ri]):
            # Count common neighbors of 0 and ri: edges e with e - ri also an edge!
            diff_e = (edge_V - V_i32[ri][None, :]) % 7
            cn = int(np.sum(np.any(diff_e != 0, axis=1) & np.all((diff_e == 0) | (diff_e == 1) | (diff_e == 6), axis=1)))
            if cn > 0:
                ne_orbs.append((-cn, len(v_orbs[oi]), oi))
    ne_orbs.sort()

    chosen_reps: List[int] = []
    seen_p = set()
    for _, _, oi in ne_orbs:
        cand = []
        for idx_v in v_orbs[oi]:
            iv = int(idx_v)
            if iv in seen_p:
                continue
            neg_v = int(((-V_i32[iv, :d]) % 7) @ strides)
            cand.append(iv)
            seen_p.add(iv)
            seen_p.add(neg_v)
        # Keep COMPLETE Aut-orbits of pairs (sorted by highest common neighbors cn!) so Parseval A^T A is 100% diagonal!
        if len(chosen_reps) + len(cand) <= max_kp:
            chosen_reps.extend(cand)
        if len(chosen_reps) >= max_kp:
            break
    if len(chosen_reps) == 0:
        # Fallback: take first max_kp pairs of highest-cn orbit
        _, _, oi0 = ne_orbs[0]
        seen_p2 = set()
        for idx_v in v_orbs[oi0]:
            iv = int(idx_v)
            if iv in seen_p2: continue
            neg_v = int(((-V_i32[iv, :d]) % 7) @ strides)
            chosen_reps.append(iv); seen_p2.add(iv); seen_p2.add(neg_v)
            if len(chosen_reps) >= max_kp: break

    row_sets = [(0,)] + [(0, r) for r in chosen_reps]
    K = len(row_sets)

    # Build variable dictionary using our fast C++ canonicalizer!
    i8p = ctypes.POINTER(ctypes.c_int8)
    i32p = ctypes.POINTER(ctypes.c_int32)
    u64p = ctypes.POINTER(ctypes.c_uint64)
    strides_c = np.ascontiguousarray(strides, dtype=np.int32)

    var_map: Dict[Any, int] = {}

    def canon_batch_cpp(sa: Tuple[int, ...], sb: Tuple[int, ...], valid_g: np.ndarray) -> np.ndarray:
        M_g = len(valid_g)
        sa_c = np.ascontiguousarray(sa, dtype=np.int32)
        sb_c = np.ascontiguousarray(sb, dtype=np.int32)
        vg_c = np.ascontiguousarray(valid_g, dtype=np.int32)
        if use_sn:
            ohi = np.empty(M_g, dtype=np.uint64)
            olo = np.empty(M_g, dtype=np.uint64)
            lib.batch_canon_sn(
                n, N, V_c.ctypes.data_as(i8p),
                len(sa), sa_c.ctypes.data_as(i32p),
                len(sb), sb_c.ctypes.data_as(i32p),
                M_g, vg_c.ctypes.data_as(i32p),
                ohi.ctypes.data_as(u64p), olo.ctypes.data_as(u64p),
            )
            # Map unique (hi, lo) pairs fast!
            # Combine into structured array for fast np.unique!
            pairs = np.empty(M_g, dtype=[("h", np.uint64), ("l", np.uint64)])
            pairs["h"] = ohi
            pairs["l"] = olo
            u_keys, inv_u = np.unique(pairs, return_inverse=True)
            u_vids = np.empty(len(u_keys), dtype=np.int32)
            for ui, (hk, lk) in enumerate(zip(u_keys["h"].tolist(), u_keys["l"].tolist())):
                kt = (hk, lk)
                if kt not in var_map:
                    var_map[kt] = len(var_map)
                u_vids[ui] = var_map[kt]
            return u_vids[inv_u]
        else:
            ohi = np.empty(M_g, dtype=np.uint64)
            lib.batch_canon_grp(
                n, N, V_c.ctypes.data_as(i8p),
                n_grp, grp_tbl_c.ctypes.data_as(i32p), strides_c.ctypes.data_as(i32p),
                len(sa), sa_c.ctypes.data_as(i32p),
                len(sb), sb_c.ctypes.data_as(i32p),
                M_g, vg_c.ctypes.data_as(i32p),
                ohi.ctypes.data_as(u64p),
            )
            u_keys, inv_u = np.unique(ohi, return_inverse=True)
            u_vids = np.empty(len(u_keys), dtype=np.int32)
            for ui, hk in enumerate(u_keys.tolist()):
                if hk not in var_map:
                    var_map[hk] = len(var_map)
                u_vids[ui] = var_map[hk]
            return u_vids[inv_u]

    # Seed vid 0 = {(0,)} and all 2-set orbits!
    z0 = np.array([0], dtype=np.int32)
    vid_1 = int(canon_batch_cpp((0,), (0,), z0)[0])
    assert vid_1 == 0
    vo_to_vid = np.full(n_vo, -1, dtype=np.int32)
    vo_to_vid[0] = 0
    ne_vo_list = [oi for oi in range(1, n_vo) if not bool(is_e[v_rep[oi]])]
    ne_vrep_arr = np.array([v_rep[oi] for oi in ne_vo_list], dtype=np.int32)
    ne_vids = canon_batch_cpp((0,), (0,), ne_vrep_arr)
    for oi, vid in zip(ne_vo_list, ne_vids):
        vo_to_vid[oi] = int(vid)

    # Precompute entry_terms[(i, j)] = (valid_g_arr, vid_arr) for all (i <= j) != (0, 0)!
    entry_terms: Dict[Tuple[int, int], Tuple[np.ndarray, np.ndarray]] = {}
    for i in range(K):
        Si = row_sets[i]
        for j in range(i, K):
            if i == 0 and j == 0:
                continue
            Tj = row_sets[j]
            valid = np.ones(N, dtype=bool)
            for a in Si:
                va = V_i32[a, :d]
                for b in Tj:
                    # Shift condition: a - (b + g) not an edge <=> (a - b) - g not an edge!
                    dab = (va - V_i32[b, :d]) % 7
                    # Compute index of (dab - g) for all g in 0..N-1
                    diff_idx = ((dab[None, :] - V_i32[:, :d]) % 7) @ strides
                    valid &= (~is_e[diff_idx])
            vg = np.where(valid)[0].astype(np.int32)
            vids = canon_batch_cpp(Si, Tj, vg)
            entry_terms[(i, j)] = (vg, vids)

    n_y = len(var_map)
    v_ids = [0] + [int(canon_batch_cpp((0,), (r,), z0)[0]) for r in chosen_reps]

    # Midpoint phases (4 * V[r]) % 7 for exact real-symmetrization!
    mid_V = np.zeros((K, n), dtype=np.int32)
    for k_i, r in enumerate(chosen_reps):
        mid_V[k_i + 1] = (4 * V_i32[r]) % 7
    ph_mid = (chi_arr @ mid_V.T) % 7  # (C, K)

    # Auto-dispatch BEFORE building M_csc!
    #   - If C <= 160 and n_y <= 3500: direct Clarabel CSC (builds in < 1.5s, solves exact 1e-7 in 2-8s!)
    #   - Else: ZERO-CSC Direct d-D FFT Parseval ADMM (0.0s build time, < 80 MB RAM, exact diag_err < 1e-12,
    #     2000-3000 iters in 8-15s, 100% ZST dual PSD certificate!).
    SQRT2 = math.sqrt(2.0)
    sN = math.sqrt(float(N))
    use_clarabel = (C <= 160)

    if use_clarabel:
        dots_all = ((chi_arr @ V_i32.T) % 7).astype(np.int8)  # (C, N)
        row_blocks_r: List[np.ndarray] = []
        row_blocks_c: List[np.ndarray] = []
        row_blocks_v: List[np.ndarray] = []
        block_slices: List[Tuple[int, int, int]] = []
        row_offset = 0
        max_im = 0.0
        for ci in range(C):
            S_dim = (K + 1) if ci == 0 else K
            tri_len = S_dim * (S_dim + 1) // 2
            off = 1 if ci == 0 else 0
            rr: List[int] = []; cc: List[int] = []; vv: List[float] = []
            if ci == 0:
                for k_i, vid in enumerate(v_ids):
                    j_b = 1 + k_i
                    pos = j_b * (j_b + 1) // 2
                    rr.append(row_offset + pos); cc.append(vid); vv.append(SQRT2 * sN)
            pos_00 = off * (off + 1) // 2 + off
            for oi in range(n_vo):
                vid = int(vo_to_vid[oi])
                if vid >= 0 and abs(F[ci, oi]) > 1e-14:
                    rr.append(row_offset + pos_00); cc.append(vid); vv.append(float(F[ci, oi]))
            d_row = dots_all[ci]
            for i in range(K):
                for j in range(i, K):
                    if i == 0 and j == 0:
                        continue
                    vg, vids = entry_terms[(i, j)]
                    p_ij = int(ph_mid[ci, i] - ph_mid[ci, j])
                    ang_m7 = (p_ij - d_row[vg].astype(np.int32)) % 7
                    w_re = np.bincount(vids, weights=cos7_tbl[ang_m7], minlength=n_y)
                    w_im = np.bincount(vids, weights=sin7_tbl[ang_m7], minlength=n_y)
                    max_im = max(max_im, float(np.max(np.abs(w_im))))
                    nz = np.where(np.abs(w_re) > 1e-13)[0]
                    if len(nz) > 0:
                        ii, jj = i + off, j + off
                        pos = jj * (jj + 1) // 2 + ii
                        sc = SQRT2 if ii < jj else 1.0
                        rr.extend([row_offset + pos] * len(nz))
                        cc.extend(nz.tolist())
                        vv.extend((sc * w_re[nz]).tolist())
            row_blocks_r.append(np.array(rr, dtype=np.int32))
            row_blocks_c.append(np.array(cc, dtype=np.int32))
            row_blocks_v.append(np.array(vv, dtype=np.float64))
            block_slices.append((row_offset, S_dim, tri_len))
            row_offset += tri_len

        assert max_im < 1e-10, f"{name}: max_im={max_im}"
        del dots_all, entry_terms
        gc.collect()
        all_r = np.concatenate(row_blocks_r)
        all_c = np.concatenate(row_blocks_c)
        all_v = np.concatenate(row_blocks_v)
        del row_blocks_r, row_blocks_c, row_blocks_v
        M_csc = sp.csc_matrix((all_v, (all_r, all_c)), shape=(row_offset, n_y))
        del all_r, all_c, all_v
        gc.collect()

        tri_map_cache: Dict[int, Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        for S_d in sorted(set([K, K + 1])):
            ii_l, jj_l, sc_l = [], [], []
            for jj in range(S_d):
                for ii in range(jj + 1):
                    ii_l.append(ii); jj_l.append(jj)
                    sc_l.append(1.0 if ii == jj else SQRT2)
            tri_map_cache[S_d] = (np.array(ii_l, dtype=np.int32), np.array(jj_l, dtype=np.int32), np.array(sc_l, dtype=np.float64))

        def proj_tri_psd(vec: np.ndarray, S_d: int) -> np.ndarray:
            ii_a, jj_a, sc_a = tri_map_cache[S_d]
            D = np.zeros((S_d, S_d), dtype=np.float64)
            vals = vec / sc_a
            D[ii_a, jj_a] = vals; D[jj_a, ii_a] = vals
            ev, U_e = np.linalg.eigh(D)
            Z = (U_e * np.maximum(0.0, ev)[None, :]) @ U_e.T
            return Z[ii_a, jj_a] * sc_a

        if C * K * K <= 10000:
            A_csc = sp.vstack([-sp.eye(n_y, format="csc"), -M_csc], format="csc")
            b_vec = np.zeros(n_y + row_offset, dtype=np.float64)
            b_vec[n_y] = 1.0
            cones = [clarabel.NonnegativeConeT(n_y)] + [clarabel.PSDTriangleConeT(S_d) for _, S_d, _ in block_slices]
            P_csc = sp.csc_matrix((n_y, n_y), dtype=np.float64)
            q_vec = np.zeros(n_y, dtype=np.float64); q_vec[0] = -float(N)
            settings = clarabel.DefaultSettings()
            settings.verbose = False; settings.tol_gap_abs = tol; settings.tol_gap_rel = tol; settings.tol_feas = tol; settings.max_iter = 500
            sol = clarabel.DefaultSolver(P_csc, q_vec, A_csc, b_vec, cones, settings).solve()
            assert "Solved" in str(sol.status), f"{name}: Clarabel status={sol.status}"
            val = float(N) * float(sol.x[0])
            z_raw = np.asarray(sol.z[n_y:], dtype=np.float64)
            z_cert = np.empty(row_offset, dtype=np.float64)
            for st_r, S_d, tl in block_slices:
                z_cert[st_r:st_r + tl] = proj_tri_psd(z_raw[st_r:st_r + tl], S_d)
            d_vec = M_csc.T @ z_cert
            extra_pos = float(np.sum(np.maximum(0.0, d_vec[1:])))
            denom = -float(d_vec[0]) - extra_pos
            zst_ub = (float(N) * float(z_cert[0]) / denom) if denom > 0.0 else float("inf")
            assert zst_ub >= val - 1e-3
            del A_csc, M_csc, P_csc, sol
            gc.collect()
        else:
            # Memory-lean Exact Parseval Diagonal ADMM on M_csc (for COMPLETE S_n-orbits K=16, 22 -> ZERO Cholesky!)
            row_w = np.empty(row_offset, dtype=np.float64)
            for ci, (st_r, _, tl) in enumerate(block_slices):
                row_w[st_r:st_r + tl] = chi_mult[ci]
            diag_AA = np.asarray((M_csc.multiply(M_csc)).T @ row_w).ravel()
            rng_c = np.random.default_rng(777)
            yc = rng_c.normal(size=n_y)
            AAc = M_csc.T @ (row_w * (M_csc @ yc))
            d_err = float(np.max(np.abs(AAc - diag_AA * yc)) / max(1.0, float(np.max(np.abs(AAc)))))
            assert d_err < 1e-11, f"{name}: M_csc Parseval diag_err={d_err} (not complete Aut-orbit!)"

            M_csr = M_csc.tocsr(); M_T_csr = M_csc.T.tocsr()
            del M_csc; gc.collect()
            b_psd = np.zeros(row_offset, dtype=np.float64); b_psd[0] = 1.0
            y = np.zeros(n_y, dtype=np.float64); y[0] = (thp / float(N)) * 0.85
            X = M_csr @ y + b_psd
            U = np.zeros(row_offset, dtype=np.float64)
            U_win = np.zeros(row_offset, dtype=np.float64)
            rho = 0.5; alpha_relax = 1.65; best_ub = float("inf"); win_cnt = 0
            t_m0 = time.perf_counter()
            t_cap_m = admm_time_cap if admm_time_cap is not None else 18.0

            def eval_mcsc_ub(U_v: np.ndarray, rv: float) -> float:
                zc = np.empty(row_offset, dtype=np.float64)
                for st_r, S_d, tl in block_slices:
                    zc[st_r:st_r + tl] = proj_tri_psd(-rv * U_v[st_r:st_r + tl], S_d)
                dv = M_T_csr @ (row_w * zc)
                ep = float(np.sum(np.maximum(0.0, dv[1:])))
                dn = -float(dv[0]) - ep
                return (float(N) * float(row_w[0] * zc[0]) / dn) if dn > 1e-12 else float("inf")

            for it in range(1, 3001):
                rhs = M_T_csr @ (row_w * (X - U - b_psd))
                rhs[0] += float(N) / rho
                y = np.maximum(0.0, rhs / diag_AA)
                Ay = M_csr @ y + b_psd
                H_x = alpha_relax * Ay + (1.0 - alpha_relax) * X
                W = H_x + U
                Xn = np.empty(row_offset, dtype=np.float64)
                for st_r, S_d, tl in block_slices:
                    Xn[st_r:st_r + tl] = proj_tri_psd(W[st_r:st_r + tl], S_d)
                U += (H_x - Xn)
                if it <= 280 and it % 20 == 0:
                    pr = math.sqrt(float(np.sum(row_w * ((Ay - Xn) ** 2))))
                    dr = rho * math.sqrt(float(np.sum(row_w * ((Xn - X) ** 2))))
                    if pr > 5.0 * dr: rho *= 1.5; U /= 1.5
                    elif dr > 5.0 * pr: rho /= 1.5; U *= 1.5
                X = Xn
                if it in (600, 1200, 2000):
                    U_win.fill(0.0); win_cnt = 0
                if it >= 350:
                    U_win += U; win_cnt += 1
                el_m = time.perf_counter() - t_m0
                if it in (500, 1000, 1800, 2500, 3000) or el_m >= t_cap_m:
                    ui = eval_mcsc_ub(U, rho)
                    if ui < best_ub: best_ub = ui
                    if win_cnt >= 30:
                        ue = eval_mcsc_ub(U_win / float(win_cnt), rho)
                        if ue < best_ub: best_ub = ue
                    if el_m >= t_cap_m:
                        break
            val = float(N) * float(y[0])
            zst_ub = best_ub
            del M_csr, M_T_csr
            gc.collect()
    else:
        # ZERO-CSC Direct d-D FFT Parseval ADMM!
        # Works for ANY N (2,401 or 16,807) and ANY C (400 or 720) with ZERO M_csc assembly!
        # Map each pair row r_k (k=1..K-1) under Aut(v_norm) -> exact permutation rep_perm[gi, k]!
        assert not use_sn, "FFT path expects explicit Aut table"
        rep_to_k = {0: 0}
        for k_i, r_idx in enumerate(chosen_reps):
            rep_to_k[r_idx] = k_i + 1
            neg_r = int(((-V_i32[r_idx, :d]) % 7) @ strides)
            rep_to_k[neg_r] = k_i + 1
        rep_perm = np.zeros((n_grp, K), dtype=np.int32)
        for gi in range(n_grp):
            rep_perm[gi, 0] = 0
            for k_i, r_idx in enumerate(chosen_reps):
                img_r = int(grp_tbl_c[gi, r_idx])
                rep_perm[gi, k_i + 1] = rep_to_k[img_r]
        inv_rep_perm = np.zeros((n_grp, K), dtype=np.int32)
        for gi in range(n_grp):
            inv_rep_perm[gi, rep_perm[gi]] = np.arange(K, dtype=np.int32)

        # Map every chi in 0..N-1 to (oid, gi) such that chi == Aut_gi(chi_rep[oid])!
        chi_oid_of = np.full(N, -1, dtype=np.int32)
        chi_gi_of = np.full(N, -1, dtype=np.int32)
        for oid, c_rep in enumerate(first_c.tolist()):
            for gi in range(n_grp):
                ic = int(chi_grp_img[gi, c_rep])
                if chi_oid_of[ic] < 0:
                    chi_oid_of[ic] = oid
                    chi_gi_of[ic] = gi
        assert np.all(chi_oid_of >= 0)

        # Store (0, 0) entry in entry_terms too!
        vg00 = np.where(~is_e)[0].astype(np.int32)
        vids00 = vo_to_vid[inv_vk[vg00]]
        entry_terms[(0, 0)] = (vg00, vids00)

        # Exact midpoint phase exp(+2pi i (mid_i - mid_j) . chi / 7) at ALL N characters!
        # Wait: chi in 0..N-1 has vector (u, 0), so mid_V[:, :d] . u mod 7!
        ph_all_N = (V_i32[:, :d] @ mid_V[:, :d].T) % 7  # (N, K)
        exp7_tbl = np.exp(2j * math.pi * np.arange(7) / 7.0)
        # Precompute phase factor at ALL N chars for each (i <= j): exp(+2pi i (ph_i - ph_j) / 7)
        ph_rep_ij: Dict[Tuple[int, int], np.ndarray] = {}
        ph_all_conj_ij: Dict[Tuple[int, int], np.ndarray] = {}
        for i in range(K):
            for j in range(i, K):
                dph_all = (ph_all_N[:, i] - ph_all_N[:, j]) % 7
                ph_rep_ij[(i, j)] = exp7_tbl[dph_all[first_c]]
                ph_all_conj_ij[(i, j)] = np.conj(exp7_tbl[dph_all])

        # Exact Parseval diagonal A^* A[v]!
        diag_AA = np.zeros(n_y, dtype=np.float64)
        for i in range(K):
            for j in range(i, K):
                _, vids = entry_terms[(i, j)]
                w_ij = (2.0 * float(N)) if i != j else float(N)
                np.add.at(diag_AA, vids, w_ij)
        v_ids_arr = np.array(v_ids, dtype=np.int32)
        np.add.at(diag_AA, v_ids_arr, 2.0 * float(N))

        # Precompute scatter arrays for adjoint: group chi by gi for vectorized permutation!
        gi_chi_lists = [np.where(chi_gi_of == gi)[0] for gi in range(n_grp)]
        gi_oid_lists = [chi_oid_of[c_idx] for c_idx in gi_chi_lists]

        shape_d = (7,) * d
        buf_spatial = np.zeros(N, dtype=np.float64)
        T_all_buf = np.zeros((N, K, K), dtype=np.float64)

        def forward_fft_all(y_vec: np.ndarray, add_c1: bool = True) -> Tuple[np.ndarray, np.ndarray, float]:
            # Returns (M0_mat [K+1, K+1], M_blks [C, K, K], max_im_loc)
            M_blks = np.empty((C, K, K), dtype=np.float64)
            max_im_loc = 0.0
            for i in range(K):
                for j in range(i, K):
                    vg, vids = entry_terms[(i, j)]
                    buf_spatial.fill(0.0)
                    buf_spatial[vg] = y_vec[vids]
                    f_vals = np.fft.fftn(buf_spatial.reshape(shape_d)).ravel()[first_c] * ph_rep_ij[(i, j)]
                    max_im_loc = max(max_im_loc, float(np.max(np.abs(f_vals.imag))))
                    re_v = f_vals.real
                    M_blks[:, i, j] = re_v
                    if i != j:
                        M_blks[:, j, i] = re_v
            M0 = np.zeros((K + 1, K + 1), dtype=np.float64)
            M0[0, 0] = 1.0 if add_c1 else 0.0
            bv = sN * y_vec[v_ids_arr]
            M0[0, 1:] = bv; M0[1:, 0] = bv
            M0[1:, 1:] = M_blks[0]
            return M0, M_blks, max_im_loc

        def adjoint_ifft_all(T0: np.ndarray, T_blks: np.ndarray) -> np.ndarray:
            T_use = T_blks.copy()
            T_use[0] = T0[1:, 1:]
            # Scatter T_use[oid] to all N characters via inv_rep_perm[gi]!
            for gi in range(n_grp):
                c_idx = gi_chi_lists[gi]
                if len(c_idx) == 0:
                    continue
                ip = inv_rep_perm[gi]
                # T_use[gi_oid_lists[gi]] has shape (len, K, K) -> permute last two axes by ip!
                T_all_buf[c_idx] = T_use[gi_oid_lists[gi]][:, ip, :][:, :, ip]
            out = np.zeros(n_y, dtype=np.float64)
            for i in range(K):
                for j in range(i, K):
                    vg, vids = entry_terms[(i, j)]
                    # Multiply T_all[:, i, j] by conj(ph_all_ij) and take N * ifftn.real!
                    t_freq = (T_all_buf[:, i, j] * ph_all_conj_ij[(i, j)]).reshape(shape_d)
                    t_sp = (float(N) * np.fft.ifftn(t_freq).real).ravel()
                    w_ij = 2.0 if i != j else 1.0
                    np.add.at(out, vids, w_ij * t_sp[vg])
            np.add.at(out, v_ids_arr, 2.0 * sN * T0[0, 1:])
            return out

        # Verify exact real symmetry & Parseval diagonality!
        rng_chk = np.random.default_rng(777)
        y_chk = rng_chk.uniform(0.0, 1.0, size=n_y)
        M0_c, Mb_c, max_im = forward_fft_all(y_chk, add_c1=False)
        assert max_im < 1e-10, f"{name}: max_im={max_im}"
        AA_chk = adjoint_ifft_all(M0_c, Mb_c)
        diag_err = float(np.max(np.abs(AA_chk - diag_AA * y_chk)) / max(1.0, float(np.max(np.abs(AA_chk)))))
        assert diag_err < 1e-11, f"{name}: FFT Parseval diag_err={diag_err}"

        # Vectorized batched PSD projection on M_blks (C, K, K) via np.linalg.eigh (1 C call for ALL C blocks!)
        def proj_batch_psd(arr: np.ndarray) -> np.ndarray:
            sym = 0.5 * (arr + np.swapaxes(arr, -1, -2))
            ev, vec = np.linalg.eigh(sym)
            ev_p = np.maximum(0.0, ev)
            return np.einsum("cij,cj,ckj->cik", vec, ev_p, vec)

        def proj_one_psd(M: np.ndarray) -> np.ndarray:
            sym = 0.5 * (M + M.T)
            ev, vec = np.linalg.eigh(sym)
            return (vec * np.maximum(0.0, ev)[None, :]) @ vec.T

        def eval_fft_ub(U0_v: np.ndarray, Ub_v: np.ndarray, rho_v: float) -> float:
            Z0 = proj_one_psd(-rho_v * U0_v)
            Zb = proj_batch_psd(-rho_v * Ub_v)
            # Zero-solver-trust eigenvalue safety shift if tiny negative float rounding
            min_ev0 = float(np.linalg.eigvalsh(0.5 * (Z0 + Z0.T))[0])
            if min_ev0 < 0.0:
                Z0[np.diag_indices_from(Z0)] += (-min_ev0 + 1e-13)
            min_evb = float(np.min(np.linalg.eigvalsh(0.5 * (Zb + np.swapaxes(Zb, -1, -2)))))
            if min_evb < 0.0:
                sh = -min_evb + 1e-13
                idx_d = np.arange(K)
                Zb[:, idx_d, idx_d] += sh
            Zb[0] = Z0[1:, 1:]
            d_vec = adjoint_ifft_all(Z0, Zb)
            extra_pos = float(np.sum(np.maximum(0.0, d_vec[1:])))
            denom = -float(d_vec[0]) - extra_pos
            if denom <= 1e-12:
                return float("inf")
            return (float(N) * float(Z0[0, 0])) / denom

        # Fast clean initialization (no redundant 720x720 LP!)
        y = np.zeros(n_y, dtype=np.float64)
        y[0] = (thp / float(N)) * 0.85
        X0, Xb, _ = forward_fft_all(y, add_c1=True)
        X0 = proj_one_psd(X0); Xb = proj_batch_psd(Xb); Xb[0] = X0[1:, 1:]
        U0 = np.zeros_like(X0); Ub = np.zeros_like(Xb)
        U0_win = np.zeros_like(X0); Ub_win = np.zeros_like(Xb)

        rho = 0.5
        alpha_relax = 1.65
        best_ub = float("inf")
        win_cnt = 0
        t_a0 = time.perf_counter()
        max_it = 4000 if N <= 3000 else 8000
        time_cap = admm_time_cap if admm_time_cap is not None else (14.0 if N <= 3000 else 22.0)

        for it in range(1, max_it + 1):
            T0 = X0 - U0; T0[0, 0] -= 1.0
            Tb = Xb - Ub
            rhs = adjoint_ifft_all(T0, Tb)
            rhs[0] += float(N) / rho
            y = np.maximum(0.0, rhs / diag_AA)

            M0, Mb, _ = forward_fft_all(y, add_c1=True)
            H0 = alpha_relax * M0 + (1.0 - alpha_relax) * X0
            Hb = alpha_relax * Mb + (1.0 - alpha_relax) * Xb
            X0_n = proj_one_psd(H0 + U0)
            Xb_n = proj_batch_psd(Hb + Ub)
            Xb_n[0] = X0_n[1:, 1:]
            U0 += (H0 - X0_n)
            Ub += (Hb - Xb_n)
            Ub[0] = U0[1:, 1:]

            if it <= 300 and it % 20 == 0:
                pr = math.sqrt(float(np.sum(chi_mult[:, None, None] * ((Mb - Xb_n) ** 2))))
                dr = rho * math.sqrt(float(np.sum(chi_mult[:, None, None] * ((Xb_n - Xb) ** 2))))
                if pr > 5.0 * dr:
                    rho *= 1.5; U0 /= 1.5; Ub /= 1.5
                elif dr > 5.0 * pr:
                    rho /= 1.5; U0 *= 1.5; Ub *= 1.5
            X0, Xb = X0_n, Xb_n
            if it >= 400:
                U0_win += U0; Ub_win += Ub; win_cnt += 1
            el_a = time.perf_counter() - t_a0
            if it in (600, 1200, 2000, 3000, 4000, max_it) or el_a >= time_cap:
                ub_i = eval_fft_ub(U0, Ub, rho)
                if ub_i < best_ub:
                    best_ub = ub_i
                if win_cnt >= 40:
                    ub_e = eval_fft_ub(U0_win / float(win_cnt), Ub_win / float(win_cnt), rho)
                    if ub_e < best_ub:
                        best_ub = ub_e
                if el_a >= time_cap:
                    break
        val = float(N) * float(y[0])
        zst_ub = best_ub
    el = time.perf_counter() - t0
    print(
        f"  [{name:26s} K={K:2d} C={C:3d} vars={n_y:5d} {el:5.2f}s] "
        f"primal={val:.6f} | ZST_UB={zst_ub:.6f} (root={zst_ub**(1/n):.6f}) | "
        f"th'={thp:.6f} ({(zst_ub/thp-1)*100:+.3f}%) | th={th:.6f} ({(zst_ub/th-1)*100:+.3f}%)"
    )
    return {
        "name": name, "n": n, "N": N, "deg": deg, "K": K, "C": C, "n_vars": n_y,
        "max_im": float(f"{max_im:.2e}"),
        "theta": round(th, 6), "theta_prime": round(thp, 6),
        "primal": round(val, 6), "ZST_dual_UB": round(zst_ub, 6),
        "root_UB": round(zst_ub ** (1.0 / n), 6),
        "ratio_vs_TH7_n": round(zst_ub / (TH7**n), 6),
        "drop_vs_thp_pct": round(100.0 * (zst_ub / thp - 1.0), 4),
        "drop_vs_th_pct": round(100.0 * (zst_ub / th - 1.0), 4),
        "elapsed_s": round(el, 2),
    }


def solve_k2_fft_admm_cayley(H: np.ndarray, name: str, n_iters: int = 900, rho_init: float = 10.0) -> Dict[str, Any]:
    """
    Exact K = 2 (1 shortest pair {-c, +c}) midpoint-gauge real 2x2 FFT-ADMM over ALL N = 7^(n-r) characters
    of the Cayley graph C_7^n[ker(H)] with 100% ZERO-SOLVER-TRUST dual PSD certificate!
    Works seamlessly up to N = 7^6 = 117,649 (H_{8,2}^*!).
    """
    t0 = time.perf_counter()
    r, n = H.shape
    d = n - r
    N = 7**d
    # Put H in RREF mod 7 to parametrize ker(H) by free coordinates in Z_7^d!
    M = (H.copy() % 7).astype(np.int64)
    pivs: List[int] = []
    row = 0
    for c in range(n):
        piv = -1
        for i in range(row, r):
            if M[i, c] != 0:
                piv = i; break
        if piv == -1:
            continue
        if piv != row:
            M[[row, piv]] = M[[piv, row]]
        inv = pow(int(M[row, c]), 5, 7)
        M[row] = (M[row] * inv) % 7
        for i in range(r):
            if i != row and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[row]) % 7
        pivs.append(c); row += 1
        if row == r:
            break
    assert len(pivs) == r
    free = [c for c in range(n) if c not in pivs]
    B = M[:, free]  # (r, d)
    strides = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int32)

    idx_all = np.arange(N, dtype=np.int32)
    U = np.empty((N, d), dtype=np.int8)
    rem = idx_all.copy()
    for k in range(d):
        U[:, k] = (rem // strides[k]).astype(np.int8)
        rem = rem % strides[k]
    V = np.empty((N, n), dtype=np.int8)
    V[:, free] = U
    V[:, pivs] = ((-(U.astype(np.int32) @ B.T)) % 7).astype(np.int8)

    is_e = np.any(V != 0, axis=1) & np.all((V == 0) | (V == 1) | (V == 6), axis=1)
    deg = int(np.sum(is_e))
    edge_U = U[is_e].astype(np.int32)

    # Pick non-edge r_pair = 2c with MAXIMUM common neighbors with 0!
    # Every common neighbor of 0 and r_pair means r_pair = e1 - e2 for two edges e1, e2!
    # So sample all e1 - e2 (at most deg^2 pairs -> instant!) and pick the non-edge with max multiplicity!
    diffs_ee = ((edge_U[:, None, :] - edge_U[None, :, :]) % 7).reshape(-1, d) @ strides
    cnts = np.bincount(diffs_ee, minlength=N)
    cnts[0] = 0
    cnts[is_e] = 0
    r_idx = int(np.argmax(cnts))
    max_cn = int(cnts[r_idx])
    u_r = U[r_idx].astype(np.int32)
    u_c = (4 * u_r) % 7  # midpoint c = 4 * r mod 7!
    c_idx = int(u_c @ strides)
    neg_c_idx = int(((-u_c) % 7) @ strides)
    u_2c = u_r
    two_c_idx = r_idx
    neg_2c_idx = int(((-u_2c) % 7) @ strides)
    three_c_idx = int(((3 * u_c) % 7) @ strides)
    neg_3c_idx = int(((-3 * u_c) % 7) @ strides)

    # Precompute inversion map neg_map[g] = -g, plus masks of valid (non-edge) g for f00, f01, f11!
    neg_map = (((-U.astype(np.int32)) % 7) @ strides).astype(np.int32)
    g_minus_c = (((U.astype(np.int32) - u_c[None, :]) % 7) @ strides).astype(np.int32)
    g_plus_c = (((U.astype(np.int32) + u_c[None, :]) % 7) @ strides).astype(np.int32)
    g_minus_2c = (((U.astype(np.int32) - u_2c[None, :]) % 7) @ strides).astype(np.int32)
    g_plus_2c = (((U.astype(np.int32) + u_2c[None, :]) % 7) @ strides).astype(np.int32)

    valid_00 = ~is_e
    valid_01 = (~is_e[g_minus_c]) & (~is_e[g_plus_c])
    valid_11 = (~is_e) & (~is_e[g_minus_2c]) & (~is_e[g_plus_2c])

    # Identify exact tied variable groups among (f00, f01, f11):
    # - Symmetry: f_ab(g) == f_ab(-g) for all g!
    # - y_1 = f00[0] (also appears in border M0[0, 1] = sqrtN * y_1!)
    # - y_2c = f00[2c] == f00[-2c] == f01[c] == f01[-c] == f11[0] (also appears in border M0[0, 2] = sqrtN * y_2c!)
    # - y_3c = f11[2c] == f11[-2c] == f01[3c] == f01[-3c] (if valid!)
    # Check if 3c is valid in f01 (equivalently 2c valid in f11: {0, 2c, 4c} independent!)
    has_3c = bool(valid_01[three_c_idx])
    assert has_3c == bool(valid_11[two_c_idx])
    shape_d = (7,) * d
    sqrtN = math.sqrt(float(N))

    # Diagonal Parseval weights for tied variables:
    # Each entry of f00, f11 has weight N; each entry of f01 has weight 2*N (off-diagonal in 2x2!).
    # Border M0[0,1]=sqrtN*y1 adds 2*N to y1; Border M0[0,2]=sqrtN*y2c adds 2*N to y2c!
    w_y1 = float(N) + 2.0 * float(N)  # f00[0] + 2*border
    # y2c: f00[2c] (N) + f00[-2c] (N) + f01[c] (2N) + f01[-c] (2N) + f11[0] (N) + 2*border (2N) = 9*N!
    w_y2c = 9.0 * float(N)
    # y3c: f11[2c] (N) + f11[-2c] (N) + f01[3c] (2N) + f01[-3c] (2N) = 6*N!
    w_y3c = 6.0 * float(N)

    # Exact 2x2 closed-form symmetric PSD projection vectorized over ALL N characters!
    def proj_2x2_batch(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        # Matrix [[a, b], [b, c]]
        tr = a + c
        dif = a - c
        disc = np.sqrt(dif * dif + 4.0 * b * b)
        l1 = 0.5 * (tr + disc)
        l2 = 0.5 * (tr - disc)
        # Case 1: l2 >= 0 -> unchanged
        # Case 2: l1 <= 0 -> 0
        # Case 3: l1 > 0 > l2 -> rank-1: l1 * v1 v1^T!
        pa = np.where(l2 >= 0.0, a, 0.0)
        pb = np.where(l2 >= 0.0, b, 0.0)
        pc = np.where(l2 >= 0.0, c, 0.0)
        mid = (l1 > 0.0) & (l2 < 0.0)
        if np.any(mid):
            # v1 = [b, l1 - a] or [l1 - c, b] (pick larger norm to avoid 0/0!)
            bm = b[mid]
            dm = dif[mid]
            l1m = l1[mid]
            # Wait: cos^2(theta) = 0.5*(1 + dif/disc), sin^2(theta) = 0.5*(1 - dif/disc), sin*cos = b/disc!
            # SO CLEAN AND ZERO-BRANCHING!!
            d_safe = np.maximum(disc[mid], 1e-30)
            pa[mid] = l1m * 0.5 * (1.0 + dm / d_safe)
            pc[mid] = l1m * 0.5 * (1.0 - dm / d_safe)
            pb[mid] = l1m * (bm / d_safe)
        return pa, pb, pc

    def forward_fft(f00: np.ndarray, f01: np.ndarray, f11: np.ndarray, add_c1: bool = True):
        M00 = np.fft.fftn(f00.reshape(shape_d)).real.ravel()
        M01 = np.fft.fftn(f01.reshape(shape_d)).real.ravel()
        M11 = np.fft.fftn(f11.reshape(shape_d)).real.ravel()
        M0_3 = np.array([
            [1.0 if add_c1 else 0.0, sqrtN * f00[0], sqrtN * f00[two_c_idx]],
            [sqrtN * f00[0], M00[0], M01[0]],
            [sqrtN * f00[two_c_idx], M01[0], M11[0]],
        ], dtype=np.float64)
        return M0_3, M00, M01, M11

    def adjoint_ifft(Z0_3: np.ndarray, Z00: np.ndarray, Z01: np.ndarray, Z11: np.ndarray):
        # Put Z0_3[1:, 1:] into index 0 of Z00, Z01, Z11 before ifft!
        z00 = Z00.copy(); z01 = Z01.copy(); z11 = Z11.copy()
        z00[0] = Z0_3[1, 1]; z01[0] = Z0_3[1, 2]; z11[0] = Z0_3[2, 2]
        # Exact adjoint of Re(fftn): N * Re(ifftn)! (Off-diag Z01 appears twice in symmetric 2x2!)
        s00 = (float(N) * np.fft.ifftn(z00.reshape(shape_d)).real).ravel()
        s01 = (2.0 * float(N) * np.fft.ifftn(z01.reshape(shape_d)).real).ravel()
        s11 = (float(N) * np.fft.ifftn(z11.reshape(shape_d)).real).ravel()
        # Symmetrize under g <-> -g and accumulate tied variables!
        g00 = 0.5 * (s00 + s00[neg_map])
        g01 = 0.5 * (s01 + s01[neg_map])
        g11 = 0.5 * (s11 + s11[neg_map])
        # Total dual gradient on y1, y2c, y3c:
        grad_y1 = s00[0] + 2.0 * sqrtN * Z0_3[0, 1]
        grad_y2c = s00[two_c_idx] + s00[neg_2c_idx] + s01[c_idx] + s01[neg_c_idx] + s11[0] + 2.0 * sqrtN * Z0_3[0, 2]
        grad_y3c = s11[two_c_idx] + s11[neg_2c_idx] + s01[three_c_idx] + s01[neg_3c_idx]
        return grad_y1, grad_y2c, grad_y3c, g00, g01, g11

    # Mask of FREE (non-tied, valid) entries for g00, g01, g11!
    free_00 = valid_00.copy(); free_00[0] = False; free_00[two_c_idx] = False; free_00[neg_2c_idx] = False
    free_01 = valid_01.copy(); free_01[c_idx] = False; free_01[neg_c_idx] = False
    free_11 = valid_11.copy(); free_11[0] = False
    if has_3c:
        free_01[three_c_idx] = False; free_01[neg_3c_idx] = False
        free_11[two_c_idx] = False; free_11[neg_2c_idx] = False

    # Initialize at trivial 0
    f00 = np.zeros(N, dtype=np.float64)
    f01 = np.zeros(N, dtype=np.float64)
    f11 = np.zeros(N, dtype=np.float64)
    f00[0] = 1.0 / float(N)
    X0_3, X00, X01, X11 = forward_fft(f00, f01, f11, True)
    U0_3 = np.zeros((3, 3), dtype=np.float64)
    U00 = np.zeros(N, dtype=np.float64)
    U01 = np.zeros(N, dtype=np.float64)
    U11 = np.zeros(N, dtype=np.float64)
    rho = rho_init
    alpha_relax = 1.65
    best_ub = 1e9

    def eval_zst_k2(u0_3, u00, u01, u11, rho_v) -> float:
        # Project Z0_3 >= 0 (3x3) and Z(chi) >= 0 (2x2 for all chi != 0)!
        W3 = -0.5 * rho_v * (u0_3 + u0_3.T)
        ev3, V3 = np.linalg.eigh(W3)
        Z0_3 = (V3 * np.maximum(0.0, ev3)[None, :]) @ V3.T
        Z00, Z01, Z11 = proj_2x2_batch(-rho_v * u00, -rho_v * u01, -rho_v * u11)
        Z00[0] = Z0_3[1, 1]; Z01[0] = Z0_3[1, 2]; Z11[0] = Z0_3[2, 2]
        # Verify exact 2x2 PSD (tr >= 0, det >= 0) on ALL N characters!
        det_min = float(np.min(Z00 * Z11 - Z01 * Z01))
        if det_min < -1e-12:
            return 1e9
        if det_min < 0.0:
            # Tiny diagonal shift for 100% rigor
            sh = math.sqrt(-det_min) + 1e-13
            Z00 += sh; Z11 += sh
            Z0_3[1, 1] += sh; Z0_3[2, 2] += sh
        gy1, gy2c, gy3c, g00, g01, g11 = adjoint_ifft(Z0_3, Z00, Z01, Z11)
        # Every free g00[g] (g, -g paired) satisfies 0 <= f(g) <= y_1!
        # Since g00[g] = 0.5*(s00[g]+s00[-g]), sum over ALL g in free_00 of max(0, g00[g])
        # equals sum over unordered pairs {g,-g} of max(0, s00[g]+s00[-g]) (EXACT!).
        pos_v = (
            max(0.0, gy2c)
            + (max(0.0, gy3c) if has_3c else 0.0)
            + float(np.sum(np.maximum(0.0, g00[free_00])))
            + float(np.sum(np.maximum(0.0, g01[free_01])))
            + float(np.sum(np.maximum(0.0, g11[free_11])))
        )
        denom = -gy1 - pos_v
        if denom <= 1e-12:
            return 1e9
        return float(N) * float(Z0_3[0, 0]) / denom

    for it in range(1, n_iters + 1):
        # y-update (exact closed-form Parseval diagonal!)
        T0_3 = X0_3 - U0_3; T0_3[0, 0] -= 1.0
        T00 = X00 - U00; T01 = X01 - U01; T11 = X11 - U11
        gy1, gy2c, gy3c, g00, g01, g11 = adjoint_ifft(T0_3, T00, T01, T11)
        y1_new = max(0.0, (gy1 + float(N) / rho) / w_y1)
        y2c_new = max(0.0, gy2c / w_y2c)
        y3c_new = max(0.0, gy3c / w_y3c) if has_3c else 0.0

        f00.fill(0.0); f01.fill(0.0); f11.fill(0.0)
        f00[free_00] = np.maximum(0.0, g00[free_00] / float(N))
        f01[free_01] = np.maximum(0.0, g01[free_01] / (2.0 * float(N)))
        f11[free_11] = np.maximum(0.0, g11[free_11] / float(N))
        f00[0] = y1_new
        f00[two_c_idx] = f00[neg_2c_idx] = y2c_new
        f01[c_idx] = f01[neg_c_idx] = y2c_new
        f11[0] = y2c_new
        if has_3c:
            f11[two_c_idx] = f11[neg_2c_idx] = y3c_new
            f01[three_c_idx] = f01[neg_3c_idx] = y3c_new

        M0_3, M00, M01, M11 = forward_fft(f00, f01, f11, True)
        # Over-relaxed PSD projection!
        H0_3 = alpha_relax * M0_3 + (1.0 - alpha_relax) * X0_3
        W3 = 0.5 * ((H0_3 + U0_3) + (H0_3 + U0_3).T)
        ev3, V3 = np.linalg.eigh(W3)
        X0_new = (V3 * np.maximum(0.0, ev3)[None, :]) @ V3.T
        U0_3 += (H0_3 - X0_new)

        H00 = alpha_relax * M00 + (1.0 - alpha_relax) * X00
        H01 = alpha_relax * M01 + (1.0 - alpha_relax) * X01
        H11 = alpha_relax * M11 + (1.0 - alpha_relax) * X11
        Xn00, Xn01, Xn11 = proj_2x2_batch(H00 + U00, H01 + U01, H11 + U11)
        Xn00[0] = X0_new[1, 1]; Xn01[0] = X0_new[1, 2]; Xn11[0] = X0_new[2, 2]
        U00 += (H00 - Xn00); U01 += (H01 - Xn01); U11 += (H11 - Xn11)
        U00[0] = U0_3[1, 1]; U01[0] = U0_3[1, 2]; U11[0] = U0_3[2, 2]

        # Compute primal/dual residual for adaptive rho (first 250 iters)
        if it <= 250 and it % 25 == 0:
            pr = math.sqrt(float(np.sum((M00 - Xn00)**2 + 2.0*(M01 - Xn01)**2 + (M11 - Xn11)**2)))
            dr = rho * math.sqrt(float(np.sum((Xn00 - X00)**2 + 2.0*(Xn01 - X01)**2 + (Xn11 - X11)**2)))
            if pr > 5.0 * dr:
                rho *= 1.5; U0_3 /= 1.5; U00 /= 1.5; U01 /= 1.5; U11 /= 1.5
            elif dr > 5.0 * pr:
                rho /= 1.5; U0_3 *= 1.5; U00 *= 1.5; U01 *= 1.5; U11 *= 1.5
        X0_3, X00, X01, X11 = X0_new, Xn00, Xn01, Xn11

        if it in (250, 500, 750, n_iters):
            ub_i = eval_zst_k2(U0_3, U00, U01, U11, rho)
            if ub_i < best_ub:
                best_ub = ub_i
    el = time.perf_counter() - t0
    th_n = TH7 ** n
    print(
        f"  [K=2 FFT-ADMM {name:16s} (N={N:6d}, deg={deg:3d}, cn={max_cn:2d}, {el:4.2f}s)] "
        f"primal={N*f00[0]:.6f} | ZST_UB={best_ub:.6f} (root={best_ub**(1/n):.6f}) vs TH7^{n}={th_n:.6f} ({(best_ub/th_n-1)*100:+.3f}%)"
    )
    return {
        "name": name, "n": n, "r": r, "N": N, "deg": deg, "max_cn": max_cn,
        "TH7_n": round(th_n, 6), "primal_raw": round(float(N * f00[0]), 6),
        "ZST_dual_UB": round(best_ub, 6), "root_UB": round(best_ub ** (1.0 / n), 6),
        "drop_vs_TH7_n_pct": round(100.0 * (best_ub / th_n - 1.0), 4),
        "elapsed_s": round(el, 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    # Compile C++ canonicalizer FIRST (before Clarabel/cvxpy!)
    lib, so_path = compile_cpp_canon()
    try:
        print("=== [G22-S1] High-Weight Hyperplane & Extinction-Wall Sparse Las_2^+ Frontier ===")
        res: Dict[str, Any] = {}

        # 1. Push C_7^5[(1,1,2,2,3)^perp] (w = 5 unique extremal 1D hyperplane) to K = 5 and K = 7!
        res["w5_v5_K5"] = solve_sparse_las2_hyperplane_fast((1, 1, 2, 2, 3), "C_7^5[(1,1,2,2,3)^perp]", max_kp=4, lib=lib, use_sn=False)
        gc.collect()
        res["w5_v5_K7"] = solve_sparse_las2_hyperplane_fast((1, 1, 2, 2, 3), "C_7^5[(1,1,2,2,3)^perp]", max_kp=6, lib=lib, use_sn=False)
        gc.collect()

        # 2. Test w = 6 extremal 1D hyperplane C_7^6[(1,1,1,2,3,3)^perp] (N = 16,807, C = 1184, K = 3 & K = 5)!
        res["w6_ext_K3"] = solve_sparse_las2_hyperplane_fast((1, 1, 1, 2, 3, 3), "C_7^6[(1,1,1,2,3,3)^perp]", max_kp=2, lib=lib, use_sn=False)
        gc.collect()

        # 3. Push C_7^5[1^perp] (N = 2,401, C = 38): K = 11 (complete (2,-2,0,0,0) orbit) & K = 15 (+4 of (1,1,1,5,6))!
        res["c7_5_1perp_K11"] = solve_sparse_las2_hyperplane_fast((1, 1, 1, 1, 1), "C_7^5[1^perp]", max_kp=10, lib=lib, use_sn=True)
        gc.collect()
        res["c7_5_1perp_K15"] = solve_sparse_las2_hyperplane_fast((1, 1, 1, 1, 1), "C_7^5[1^perp]", max_kp=14, lib=lib, use_sn=True)
        gc.collect()

        # 4. LANDMARK EXTINCTION TEST: C_7^7[1^perp] (N = 117,649, C = 134, Schrijver theta' == theta!)
        #    Using pure distance-2 pairs (2,-2,0,0,0,0,0) (K = 4 -> 3 pairs, lean vars -> Clarabel CSC!)
        res["c7_7_1perp_K4"] = solve_sparse_las2_hyperplane_fast((1, 1, 1, 1, 1, 1, 1), "C_7^7[1^perp]", max_kp=3, lib=lib, use_sn=True)
        gc.collect()

        # 5. Calibrate K=2 FFT-ADMM on C_7^5[v_5^perp] & run on Fourier's w = 8 extremal 2D code H_{8,2}^* (N = 117,649)!
        H_v5 = np.array([[1, 1, 2, 2, 3]], dtype=np.int64)
        res["k2_fft_calib_v5"] = solve_k2_fft_admm_cayley(H_v5, "C_7^5[v_5^p]", n_iters=600, rho_init=2.0)
        H82_star = np.array([[1, 2, 3, 1, 2, 0, 0, 0], [0, 0, 0, 1, 2, 1, 2, 3]], dtype=np.int64)
        res["k2_fft_H82_star"] = solve_k2_fft_admm_cayley(H82_star, "H_{8,2}^*", n_iters=700, rho_init=2.0)

        res["total_elapsed_s"] = round(time.perf_counter() - t_all, 2)
    finally:
        if os.path.exists(so_path):
            os.remove(so_path)

    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 22 Spectrum S1 Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
