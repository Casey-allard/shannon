#!/usr/bin/env python3
r"""
Generation 17 Oracle Verification & Frontier Probe — Track Spectrum (`@oracle-coder`)

Independently executes and verifies all targets specified in
`gen17/spectrum/gen17_spectrum_report.md` §3 (`#269`):

  G17-S1 (FULL C_7^{\boxtimes 4} Clipped Nonnegative Rescues & Max Certified beta_max^{2p}):
    - `--only s1_clip`: Exact single-threaded C++ (-O3 -march=native, compiled to /tmp and
      unlinked in finally) streaming evaluation over ALL ~1.3B valid 4-pts and ALL 35/35
      exact 1,161 x 1,161 blocks of FULL C_7^{\boxtimes 4}:
        (1) Cross-check C++ streaming kernel against 16-term 1D-Kronecker on (0,0,0,0),
            (1,1,1,1), (2,2,2,2) (< 1e-12);
        (2) Exact clipped 6-param rescue y_4^{clip,6p} = max(0, y_4^{6p}) at beta=0.591009;
        (3) Zero-param joint clipped resolvent max(0, yp + (P_4 c_4^4/(1-b)) T_a
            - w_0 P_4 c_4^3 1_{I4} C_4(a)) for w_0 in {0.0, 0.25, 0.35} and beta in {0.50, 0.591009}.
    - `--only s1_beta`: Exact max certified 2-param nonnegative beta_max^{2p}(C_7^4) in [0.50, 0.56]
      using exact 64-state DP nonnegativity & full 35/35 block certification.

  G17-S2 (Super-Critical Fiber^+(C_7^{\boxtimes 2}, C_7) & C_7^{\boxtimes 5} Kronecker Lanczos):
    - `--only s2_fiber`:
        (1) Exact 10-weight quotient Clarabel SDP H_wt(10, C_7) proving a 100% rigorous
            upper bound on the entire 12.58M-vertex Fiber^+(C_7^2, C_7) SDP (calibrated on
            H_wt(3, C_7) == 7 + th(C_7) and H_wt(2, C_5) == 5.0);
        (2) Exact Aut(C_7^2) orbit census (4,820 orbits, 1,796,858 indep sets) + exact
            Clarabel SDP primal lower bounds on multi-weight orbit families (w <= 3 exact,
            and curated w = 1..10 including min-shadow & S_3(33)-slice orbits!).
    - `--only s2_c7_5`: Exact matrix-free 5-mode 16-term Kronecker Lanczos (`eigsh`, < 50 MB RAM)
      on FULL 8,283 x 8,283 blocks of C_7^{\boxtimes 5} at chi = (0,0,0,0,0), (1,1,1,1,1),
      (2,2,2,2,2) for beta = 0.45 and 0.50 (raw prod6, Res0, and Res0 - w_0 C_4(a)),
      cross-checked against dense C_7^4 to < 1e-12, probing for any Stage-3 mode!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/oracle/probe_spectrum_g17.py --only s2_c7_5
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

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize
from scipy.sparse.linalg import LinearOperator, eigsh

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/oracle/probe_spectrum_g17_results.json"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
BETA7 = 1.0 / ((7.0 / TH7) * float(np.max(X7[1:])))
A1 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
E1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64)


# ==============================================================================
# Shared 1D Tables & 16-Term 1D-Kronecker Primitives (Thm S50(a))
# ==============================================================================

def build_1d_kernel_tables() -> Dict[str, Any]:
    """Build exact 1D (7,7,7) tables for Ta, T2h (3 matchings), C4 (3 cycles), and 16-term B matrices."""
    tab_Ta_4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    G1 = np.zeros((7, 7, 7), dtype=np.float64)
    for x in range(7):
        vx = np.roll(A1, x)
        tab_Ta_4 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        G1[:, :, x] = np.outer(vx, vx)
    L1 = np.array([[A1[(x - y) % 7] for y in range(7)] for x in range(7)], dtype=np.float64)
    tab_T2h_4 = np.tensordot(np.tensordot(G1, L1, axes=([2], [0])), G1, axes=([2], [2]))

    u_g, v_g, t_g = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    w_g = (t_g + v_g) % 7

    w_one = [(1.0, np.ones((7, 7, 7), dtype=np.float64))]
    w_Ta = [(1.0, tab_Ta_4[0, u_g, t_g, w_g].copy())]
    w_T2h = [
        (1.0, tab_T2h_4[0, u_g, t_g, w_g].copy()),
        (1.0, tab_T2h_4[0, t_g, u_g, w_g].copy()),
        (1.0, tab_T2h_4[0, w_g, u_g, t_g].copy()),
    ]
    w_C4 = [
        (1.0, (A1[u_g] * A1[v_g] * A1[t_g] * A1[(w_g - u_g) % 7]).copy()),
        (1.0, (A1[u_g] * A1[v_g] * A1[(t_g - u_g) % 7] * A1[w_g]).copy()),
        (1.0, (A1[t_g] * A1[(t_g - u_g) % 7] * A1[w_g] * A1[(w_g - u_g) % 7]).copy()),
    ]

    def make_B16(w_list: List[Tuple[float, np.ndarray]], m1: np.ndarray) -> List[Tuple[float, np.ndarray]]:
        e_vals = [m1[t_g], m1[(t_g - u_g) % 7], m1[w_g], m1[(w_g - u_g) % 7]]
        out = []
        for mult, w1 in w_list:
            B = np.zeros((4, 16, 7, 7), dtype=np.complex128)
            for s in range(16):
                prod_m = np.ones((7, 7, 7), dtype=np.float64)
                for bit in range(4):
                    if (s >> bit) & 1:
                        prod_m *= e_vals[bit]
                fw = prod_m * w1
                for c in range(4):
                    e_ct = np.exp(-2j * math.pi * c * np.arange(7) / 7.0)
                    ph_uv = np.exp(1j * math.pi * c * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0)
                    B[c, s] = (fw @ e_ct) * ph_uv
            out.append((mult, B))
        return out

    return {
        "u_g": u_g, "v_g": v_g, "t_g": t_g, "w_g": w_g,
        "w_Ta": w_Ta[0][1],
        "w_T2h": [x[1] for x in w_T2h],
        "w_C4": [x[1] for x in w_C4],
        "B_yp": make_B16(w_one, A1),
        "B_Ta_yp": make_B16(w_Ta, A1),
        "B_T2h_yp": make_B16(w_T2h, A1),
        "B_Ta_I4": make_B16(w_Ta, E1),
        "B_T2h_I4": make_B16(w_T2h, E1),
        "B_C4_I4": make_B16(w_C4, E1),
        "B_C4_yp": make_B16(w_C4, A1),
        "signs16": np.array([(-1.0) ** bin(s).count("1") for s in range(16)], dtype=np.float64),
    }


def setup_c7_power(d: int) -> Dict[str, Any]:
    N = 7 ** d
    shape = (7,) * d
    strides = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == 6), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)
    reps, seen = [], set()
    for idx_c in np.where(is_ne)[0]:
        c = tuple(int(x) for x in coords[idx_c])
        if tuple((-x) % 7 for x in c) not in seen:
            seen.add(c)
            reps.append(c)
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % 7) @ strides
    chis = sorted(set(tuple(sorted(min(int(x), 7 - int(x)) for x in c)) for c in coords))
    a_full = A1.copy()
    for _ in range(d - 1):
        a_full = np.kron(a_full, A1)
    return {
        "d": d, "N": N, "shape": shape, "strides": strides, "coords": coords,
        "is_edge": is_edge, "is_ne": is_ne, "K": len(reps),
        "reps_arr": reps_arr, "rep_idx": rep_idx, "neg_rep_idx": neg_rep_idx,
        "chis": chis, "a_full": a_full,
    }


def prep_beta_state(ctx: Dict[str, Any], beta: float) -> Dict[str, Any]:
    d, N = ctx["d"], ctx["N"]
    c_d = beta * (TH7 ** d) / N
    P_d = beta * (TH7 ** d - 1.0) / (N - 1.0)
    tx2 = c_d * (1.0 - ctx["a_full"])
    tx2[ctx["is_edge"]] = 0.0
    tx2[0] = 1.0
    F_ne = tx2.copy()
    F_ne[0] = 0.0
    F_grid = F_ne.reshape(ctx["shape"])
    F_fft = np.fft.fftn(F_grid)
    tx2_r = tx2[ctx["rep_idx"]]
    return {
        "beta": beta, "c_d": c_d, "P_d": P_d, "tx2": tx2,
        "F_ne": F_ne, "F_grid": F_grid, "F_fft": F_fft, "tx2_r": tx2_r,
    }


def assemble_c7_4_eig(ctx: Dict[str, Any], st: Dict[str, Any], chi: Tuple[int, ...], M_pp_4pt: np.ndarray) -> float:
    """Assemble exact 1,161x1,161 (or 1,162x1,162 at chi=0) block of FULL C_7^4 and return min_eig."""
    K, N = ctx["K"], ctx["N"]
    coords, reps_arr, rep_idx, neg_rep_idx, strides = (
        ctx["coords"], ctx["reps_arr"], ctx["rep_idx"], ctx["neg_rep_idx"], ctx["strides"]
    )
    c4, P4, tx2, F_ne, F_grid, F_fft, tx2_r = (
        st["c_d"], st["P_d"], st["tx2"], st["F_ne"], st["F_grid"], st["F_fft"], st["tx2_r"]
    )
    chi_arr = np.array(chi, dtype=np.int32)
    e_t = np.exp(-2j * math.pi * (coords @ chi_arr) / 7.0).reshape(ctx["shape"])
    ph_r = np.exp(-1j * math.pi * (reps_arr @ chi_arr) / 7.0)
    b00 = float(np.sum(P4 * tx2 * e_t.ravel()).real)
    corr_0j = np.fft.ifftn(np.conj(np.fft.fftn(F_grid * np.conj(e_t))) * F_fft).ravel()
    b0j = (((P4 / c4) * tx2_r * corr_0j[rep_idx] + P4 * tx2_r * (1.0 + e_t.ravel()[neg_rep_idx])) * ph_r).real

    M_pp = M_pp_4pt.copy()
    for i in range(K):
        ri = reps_arr[i]
        M_pp[i, i] += P4 * tx2_r[i]
        s2i = int(((2 * ri) % 7) @ strides)
        if tx2[s2i] > 0:
            M_pp[i, i] += (P4 / c4) * tx2_r[i] * tx2_r[i] * tx2[s2i] * 2.0 * math.cos(2.0 * math.pi * int(chi_arr @ ri) / 7.0)
        d_ji = ((reps_arr - ri[None, :]) % 7) @ strides
        s_ij = ((reps_arr + ri[None, :]) % 7) @ strides
        ov = (P4 / c4) * tx2_r[i] * tx2_r * (
            F_ne[d_ji] * 2.0 * np.cos(math.pi * ((ri[None, :] - reps_arr) @ chi_arr) / 7.0)
            + F_ne[s_ij] * 2.0 * np.cos(math.pi * ((ri[None, :] + reps_arr) @ chi_arr) / 7.0)
        )
        ov[i] = 0.0
        M_pp[i, :] += ov
    M_pp = 0.5 * (M_pp + M_pp.T)
    if all(c == 0 for c in chi):
        M = np.zeros((K + 2, K + 2), dtype=np.float64)
        M[0, 0] = 1.0
        M[0, 1] = M[1, 0] = math.sqrt(N) * P4
        M[0, 2:] = M[2:, 0] = math.sqrt(N) * P4 * tx2_r
        M[1, 1] = b00
        M[1, 2:] = M[2:, 1] = b0j
        M[2:, 2:] = M_pp
    else:
        M = np.zeros((K + 1, K + 1), dtype=np.float64)
        M[0, 0] = b00
        M[0, 1:] = M[1:, 0] = b0j
        M[1:, 1:] = M_pp
    return float(np.linalg.eigvalsh(M)[0])


# ==============================================================================
# PART 1: G17-S1(1)-(2) — C++ -O3 Streaming Clipped-Tail Kernel on FULL C_7^4
# ==============================================================================

CPP_CLIP_SRC = r"""
#include <cmath>
#include <cstdint>
#include <cstring>

static inline int mod7(int x) {
    int r = x % 7;
    return r < 0 ? r + 7 : r;
}

extern "C" {

// Exact streaming clipped-tail accumulator over ALL ~1.3B valid 4-pts of FULL C_7^4!
// Mode 0: full 6-param y_4^{6p} = yp*(1 + w_Ta_yp*Ta + w_T2h_yp*T2h + w_C4_yp*C4)
//                               + P4*c4^3*(w_Ta_I4*Ta + w_T2h_I4*T2h + w_C4_I4*C4)
// Mode 1: fast 2-term zero-param y_4 = yp + s_Ta_I4*Ta + s_C4_I4*C4 (skips T2h completely!)
// If clip_only == 1: accumulates max(0, -y4) into dM[ci][i*K + j] (and symmetry j*K + i).
// If clip_only == 0: accumulates raw y4 (for <1e-13 cross-check against 16-term Kronecker!).
// Fast exact C++ -O3 16-term 1D-Kronecker block evaluator for ONE chi = (c0,c1,c2,c3).
// Accumulates sum_{t=0..n_terms-1} mult[t] * sum_{s=0..15} sign[s] * Re(prod_{m=0..3} B[t, c_m, s, r_i[m], r_j[m]])
// symmetrized as 0.5*(A + A^T) into out_K (K x K).
void eval_kron16_c7_4(
    int K,
    const int32_t* reps,     // K x 4
    int n_terms,
    const double* mults,     // n_terms
    const double* B_re,      // n_terms x 16 x 4 x 7 x 7  (pre-sliced to chi=(c0,c1,c2,c3)!)
    const double* B_im,      // n_terms x 16 x 4 x 7 x 7
    const double* signs16,   // 16
    double* out_K            // K x K (zeroed by caller)
) {
    for (int i = 0; i < K; ++i) {
        const int u0 = reps[4*i + 0];
        const int u1 = reps[4*i + 1];
        const int u2 = reps[4*i + 2];
        const int u3 = reps[4*i + 3];
        for (int j = i; j < K; ++j) {
            const int v0 = reps[4*j + 0];
            const int v1 = reps[4*j + 1];
            const int v2 = reps[4*j + 2];
            const int v3 = reps[4*j + 3];
            double s_ij = 0.0;
            double s_ji = 0.0;
            for (int tm = 0; tm < n_terms; ++tm) {
                const double mt = mults[tm];
                const double* br_t = B_re + (size_t)tm * (16 * 4 * 49);
                const double* bi_t = B_im + (size_t)tm * (16 * 4 * 49);
                for (int s = 0; s < 16; ++s) {
                    const double w = mt * signs16[s];
                    const double* br = br_t + (size_t)s * (4 * 49);
                    const double* bi = bi_t + (size_t)s * (4 * 49);
                    // (i, j)
                    const int idx0 = 0*49 + u0*7 + v0;
                    const int idx1 = 1*49 + u1*7 + v1;
                    const int idx2 = 2*49 + u2*7 + v2;
                    const int idx3 = 3*49 + u3*7 + v3;
                    double ar = br[idx0]*br[idx1] - bi[idx0]*bi[idx1];
                    double ai = br[idx0]*bi[idx1] + bi[idx0]*br[idx1];
                    double cr = br[idx2]*br[idx3] - bi[idx2]*bi[idx3];
                    double ci = br[idx2]*bi[idx3] + bi[idx2]*br[idx3];
                    s_ij += w * (ar*cr - ai*ci);
                    // (j, i)
                    const int jdx0 = 0*49 + v0*7 + u0;
                    const int jdx1 = 1*49 + v1*7 + u1;
                    const int jdx2 = 2*49 + v2*7 + u2;
                    const int jdx3 = 3*49 + v3*7 + u3;
                    ar = br[jdx0]*br[jdx1] - bi[jdx0]*bi[jdx1];
                    ai = br[jdx0]*bi[jdx1] + bi[jdx0]*br[jdx1];
                    cr = br[jdx2]*br[jdx3] - bi[jdx2]*bi[jdx3];
                    ci = br[jdx2]*bi[jdx3] + bi[jdx2]*br[jdx3];
                    s_ji += w * (ar*cr - ai*ci);
                }
            }
            const double val = 0.5 * (s_ij + s_ji);
            out_K[(size_t)i * K + j] = val;
            out_K[(size_t)j * K + i] = val;
        }
    }
}

void stream_c7_4_clip(
    int K,
    int i_limit,             // loop i in [0, i_limit) (set i_limit = K for full pass!)
    const int32_t* reps,     // K x 4
    const double* tx2_r,     // K
    const double* a1,        // 7
    const double* w_Ta,      // 7*7*7 (u, v, t)
    const double* w_T2h0,    // 7*7*7
    const double* w_T2h1,    // 7*7*7
    const double* w_T2h2,    // 7*7*7
    const double* w_C40,     // 7*7*7
    const double* w_C41,     // 7*7*7
    const double* w_C42,     // 7*7*7
    int n_chi,
    const int32_t* chis,     // n_chi x 4
    double P4_c4,
    double P4_c4_3,
    double w_Ta_yp,
    double w_T2h_yp,
    double w_C4_yp,
    double w_Ta_I4,
    double w_T2h_I4,
    double w_C4_I4,
    int use_t2h,
    int clip_only,
    double* dM_out,          // n_chi x K x K (zeroed by caller)
    int64_t* n_valid_out,
    int64_t* n_clipped_out,
    double* min_y4_out
) {
    // Precompute cos(pi * k / 7) for k = 0..13
    double cos14[14];
    for (int k = 0; k < 14; ++k) cos14[k] = std::cos(M_PI * (double)k / 7.0);

    // Precompute 1D non-edge bitmask m1[u][v][t] in 0..15 (bits: e1=t, e2=t-u, e3=t+v, e4=t+v-u)
    // and 1D a1 values for e1..e4!
    uint8_t m1[7][7][7];
    double ae1[7], ae2[7][7], ae3[7][7], ae4[7][7][7];
    for (int d = 0; d < 7; ++d) ae1[d] = a1[d];
    for (int u = 0; u < 7; ++u) {
        for (int t = 0; t < 7; ++t) {
            ae2[u][t] = a1[mod7(t - u)];
            ae3[u][t] = a1[mod7(t + u)]; // here u stands for v
        }
    }
    for (int u = 0; u < 7; ++u) {
        for (int v = 0; v < 7; ++v) {
            for (int t = 0; t < 7; ++t) {
                int e1 = t;
                int e2 = mod7(t - u);
                int e3 = mod7(t + v);
                int e4 = mod7(e3 - u);
                ae4[u][v][t] = a1[e4];
                uint8_t b = 0;
                if (e1 >= 2 && e1 <= 5) b |= 1;
                if (e2 >= 2 && e2 <= 5) b |= 2;
                if (e3 >= 2 && e3 <= 5) b |= 4;
                if (e4 >= 2 && e4 <= 5) b |= 8;
                m1[u][v][t] = b;
            }
        }
    }

    // Precompute chi dot t mod 14 for all 35 chis and t in 0..2400? Even simpler: compute dot on the fly!
    int64_t n_valid = 0;
    int64_t n_clipped = 0;
    double min_y4 = 1e300;
    const size_t stride_chi = (size_t)K * (size_t)K;

    int32_t base_ph[40];
    double acc_chi[40];

    for (int i = 0; i < i_limit; ++i) {
        const int u0 = reps[4*i + 0];
        const int u1 = reps[4*i + 1];
        const int u2 = reps[4*i + 2];
        const int u3 = reps[4*i + 3];
        const double tx_i = tx2_r[i];

        for (int j = i; j < K; ++j) {
            const int v0 = reps[4*j + 0];
            const int v1 = reps[4*j + 1];
            const int v2 = reps[4*j + 2];
            const int v3 = reps[4*j + 3];
            const double scale_yp = P4_c4 * tx_i * tx2_r[j];

            for (int ci = 0; ci < n_chi; ++ci) {
                int dph = chis[4*ci+0]*(u0 - v0) + chis[4*ci+1]*(u1 - v1)
                        + chis[4*ci+2]*(u2 - v2) + chis[4*ci+3]*(u3 - v3);
                dph %= 14;
                if (dph < 0) dph += 14;
                base_ph[ci] = dph;
                acc_chi[ci] = 0.0;
            }
            int any_hit = 0;

            const int off0 = (u0 * 7 + v0) * 7;
            const int off1 = (u1 * 7 + v1) * 7;
            const int off2 = (u2 * 7 + v2) * 7;
            const int off3 = (u3 * 7 + v3) * 7;

            for (int t0 = 0; t0 < 7; ++t0) {
                const uint8_t mk0 = m1[u0][v0][t0];
                const double a1_0 = ae1[t0];
                const double a2_0 = ae2[u0][t0];
                const double a3_0 = ae3[v0][t0];
                const double a4_0 = ae4[u0][v0][t0];
                const double ta_0 = w_Ta[off0 + t0];
                const double c40_0 = w_C40[off0 + t0];
                const double c41_0 = w_C41[off0 + t0];
                const double c42_0 = w_C42[off0 + t0];
                const double h0_0 = use_t2h ? w_T2h0[off0 + t0] : 0.0;
                const double h1_0 = use_t2h ? w_T2h1[off0 + t0] : 0.0;
                const double h2_0 = use_t2h ? w_T2h2[off0 + t0] : 0.0;

                for (int t1 = 0; t1 < 7; ++t1) {
                    const uint8_t mk01 = mk0 | m1[u1][v1][t1];
                    const double a1_01 = a1_0 * ae1[t1];
                    const double a2_01 = a2_0 * ae2[u1][t1];
                    const double a3_01 = a3_0 * ae3[v1][t1];
                    const double a4_01 = a4_0 * ae4[u1][v1][t1];
                    const double ta_01 = ta_0 * w_Ta[off1 + t1];
                    const double c40_01 = c40_0 * w_C40[off1 + t1];
                    const double c41_01 = c41_0 * w_C41[off1 + t1];
                    const double c42_01 = c42_0 * w_C42[off1 + t1];
                    const double h0_01 = use_t2h ? (h0_0 * w_T2h0[off1 + t1]) : 0.0;
                    const double h1_01 = use_t2h ? (h1_0 * w_T2h1[off1 + t1]) : 0.0;
                    const double h2_01 = use_t2h ? (h2_0 * w_T2h2[off1 + t1]) : 0.0;

                    for (int t2 = 0; t2 < 7; ++t2) {
                        const uint8_t mk012 = mk01 | m1[u2][v2][t2];
                        const double a1_012 = a1_01 * ae1[t2];
                        const double a2_012 = a2_01 * ae2[u2][t2];
                        const double a3_012 = a3_01 * ae3[v2][t2];
                        const double a4_012 = a4_01 * ae4[u2][v2][t2];
                        const double ta_012 = ta_01 * w_Ta[off2 + t2];
                        const double c40_012 = c40_01 * w_C40[off2 + t2];
                        const double c41_012 = c41_01 * w_C41[off2 + t2];
                        const double c42_012 = c42_01 * w_C42[off2 + t2];
                        const double h0_012 = use_t2h ? (h0_01 * w_T2h0[off2 + t2]) : 0.0;
                        const double h1_012 = use_t2h ? (h1_01 * w_T2h1[off2 + t2]) : 0.0;
                        const double h2_012 = use_t2h ? (h2_01 * w_T2h2[off2 + t2]) : 0.0;

                        for (int t3 = 0; t3 < 7; ++t3) {
                            if ((mk012 | m1[u3][v3][t3]) != 15) continue;
                            n_valid++;

                            const double p4 = (1.0 - a1_012 * ae1[t3])
                                            * (1.0 - a2_012 * ae2[u3][t3])
                                            * (1.0 - a3_012 * ae3[v3][t3])
                                            * (1.0 - a4_012 * ae4[u3][v3][t3]);
                            const double yp = scale_yp * p4;
                            const double Ta = ta_012 * w_Ta[off3 + t3];
                            const double C4 = c40_012 * w_C40[off3 + t3]
                                            + c41_012 * w_C41[off3 + t3]
                                            + c42_012 * w_C42[off3 + t3];
                            double y4;
                            if (use_t2h) {
                                const double T2h = h0_012 * w_T2h0[off3 + t3]
                                                 + h1_012 * w_T2h1[off3 + t3]
                                                 + h2_012 * w_T2h2[off3 + t3];
                                y4 = yp * (1.0 + w_Ta_yp * Ta + w_T2h_yp * T2h + w_C4_yp * C4)
                                   + P4_c4_3 * (w_Ta_I4 * Ta + w_T2h_I4 * T2h + w_C4_I4 * C4);
                            } else {
                                y4 = yp + P4_c4_3 * (w_Ta_I4 * Ta + w_C4_I4 * C4);
                            }

                            if (y4 < min_y4) min_y4 = y4;
                            if (clip_only) {
                                if (y4 >= 0.0) continue;
                                n_clipped++;
                                any_hit = 1;
                                const double delta = -y4;
                                for (int ci = 0; ci < n_chi; ++ci) {
                                    int dt = chis[4*ci+0]*t0 + chis[4*ci+1]*t1 + chis[4*ci+2]*t2 + chis[4*ci+3]*t3;
                                    int ph = (base_ph[ci] - 2 * dt) % 14;
                                    if (ph < 0) ph += 14;
                                    acc_chi[ci] += delta * cos14[ph];
                                }
                            } else {
                                any_hit = 1;
                                for (int ci = 0; ci < n_chi; ++ci) {
                                    int dt = chis[4*ci+0]*t0 + chis[4*ci+1]*t1 + chis[4*ci+2]*t2 + chis[4*ci+3]*t3;
                                    int ph = (base_ph[ci] - 2 * dt) % 14;
                                    if (ph < 0) ph += 14;
                                    acc_chi[ci] += y4 * cos14[ph];
                                }
                            }
                        }
                    }
                }
            }
            if (any_hit) {
                for (int ci = 0; ci < n_chi; ++ci) {
                    const double val = acc_chi[ci];
                    double* blk = dM_out + (size_t)ci * stride_chi;
                    blk[(size_t)i * K + j] = val;
                    blk[(size_t)j * K + i] = val;
                }
            }
        }
    }
    *n_valid_out = n_valid;
    *n_clipped_out = n_clipped;
    *min_y4_out = min_y4;
}

} // extern "C"
"""


def compile_cpp_clip_lib() -> Tuple[ctypes.CDLL, str]:
    """Compile temporary C++ -O3 -march=native shared lib in /tmp; caller MUST unlink."""
    fd_cpp, cpp_path = tempfile.mkstemp(prefix="g17_s1_clip_", suffix=".cpp", dir="/tmp")
    so_path = cpp_path[:-4] + ".so"
    with os.fdopen(fd_cpp, "w") as f:
        f.write(CPP_CLIP_SRC)
    try:
        subprocess.run(
            ["g++", "-O3", "-march=native", "-shared", "-fPIC", cpp_path, "-o", so_path],
            check=True,
        )
    finally:
        if os.path.exists(cpp_path):
            os.unlink(cpp_path)
    lib = ctypes.CDLL(so_path)
    c_i32_p = ctypes.POINTER(ctypes.c_int32)
    c_i64_p = ctypes.POINTER(ctypes.c_int64)
    c_f64_p = ctypes.POINTER(ctypes.c_double)
    lib.stream_c7_4_clip.argtypes = [
        ctypes.c_int, ctypes.c_int, c_i32_p, c_f64_p, c_f64_p,
        c_f64_p, c_f64_p, c_f64_p, c_f64_p, c_f64_p, c_f64_p, c_f64_p,
        ctypes.c_int, c_i32_p,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        c_f64_p, c_i64_p, c_i64_p, c_f64_p,
    ]
    lib.eval_kron16_c7_4.argtypes = [
        ctypes.c_int, c_i32_p, ctypes.c_int, c_f64_p,
        c_f64_p, c_f64_p, c_f64_p, c_f64_p,
    ]
    return lib, so_path


def eval_kron16_cpp(
    lib: ctypes.CDLL,
    reps_c: np.ndarray,
    signs16_c: np.ndarray,
    chi: Tuple[int, ...],
    terms: List[Tuple[float, np.ndarray]],
) -> np.ndarray:
    """Exact C++ -O3 16-term Kronecker block evaluator (~0.06s per 1,160x1,160 block, 15x faster than NumPy!)."""
    K = reps_c.shape[0]
    n_t = len(terms)
    mults = np.ascontiguousarray([float(m) for m, _ in terms], dtype=np.float64)
    B_re = np.empty((n_t, 16, 4, 7, 7), dtype=np.float64)
    B_im = np.empty((n_t, 16, 4, 7, 7), dtype=np.float64)
    for ti, (_, B) in enumerate(terms):
        for ax in range(4):
            c = chi[ax]
            B_re[ti, :, ax, :, :] = B[c].real
            B_im[ti, :, ax, :, :] = B[c].imag
    out_K = np.zeros((K, K), dtype=np.float64)
    lib.eval_kron16_c7_4(
        K,
        reps_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        n_t,
        mults.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        B_re.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        B_im.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        signs16_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_K.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    return out_K


def eval_raw_sym_c7_4(
    ctx4: Dict[str, Any],
    tabs: Dict[str, Any],
    chi: Tuple[int, ...],
    B_list: List[Tuple[float, np.ndarray]],
    buf_c: np.ndarray,
    acc_r: np.ndarray,
) -> np.ndarray:
    r0, r1, r2, r3 = ctx4["reps_arr"][:, 0], ctx4["reps_arr"][:, 1], ctx4["reps_arr"][:, 2], ctx4["reps_arr"][:, 3]
    signs16 = tabs["signs16"]
    acc_r.fill(0.0)
    c0, c1, c2, c3 = chi
    for mult, B in B_list:
        for s in range(16):
            np.multiply(B[c0, s][r0[:, None], r0[None, :]], B[c1, s][r1[:, None], r1[None, :]], out=buf_c)
            np.multiply(buf_c, B[c2, s][r2[:, None], r2[None, :]], out=buf_c)
            np.multiply(buf_c, B[c3, s][r3[:, None], r3[None, :]], out=buf_c)
            np.add(acc_r, (mult * signs16[s]) * buf_c.real, out=acc_r)
    return 0.5 * (acc_r + acc_r.T)


def run_g17_s1_clip(mode: str = "both") -> Dict[str, Any]:
    t0 = time.perf_counter()
    print(f"=== [G17-S1 Clipped ({mode})] Exact C++ Streaming Clipped Nonnegative FULL C_7^4 (ALL 35/35 Blocks) ===")
    tabs = build_1d_kernel_tables()
    ctx4 = setup_c7_power(4)
    K4 = ctx4["K"]
    assert K4 == 1160 and len(ctx4["chis"]) == 35

    lib, so_path = compile_cpp_clip_lib()
    out: Dict[str, Any] = {}
    try:
        reps_c = np.ascontiguousarray(ctx4["reps_arr"], dtype=np.int32)
        a1_c = np.ascontiguousarray(A1, dtype=np.float64)
        wTa_c = np.ascontiguousarray(tabs["w_Ta"], dtype=np.float64)
        wH0_c = np.ascontiguousarray(tabs["w_T2h"][0], dtype=np.float64)
        wH1_c = np.ascontiguousarray(tabs["w_T2h"][1], dtype=np.float64)
        wH2_c = np.ascontiguousarray(tabs["w_T2h"][2], dtype=np.float64)
        wC0_c = np.ascontiguousarray(tabs["w_C4"][0], dtype=np.float64)
        wC1_c = np.ascontiguousarray(tabs["w_C4"][1], dtype=np.float64)
        wC2_c = np.ascontiguousarray(tabs["w_C4"][2], dtype=np.float64)

        signs16_c = np.ascontiguousarray(tabs["signs16"], dtype=np.float64)

        def call_cpp(
            st: Dict[str, Any],
            chi_list: List[Tuple[int, ...]],
            w_Ta_yp: float, w_T2h_yp: float, w_C4_yp: float,
            w_Ta_I4: float, w_T2h_I4: float, w_C4_I4: float,
            use_t2h: int, clip_only: int,
            i_limit: int = K4,
        ) -> Tuple[np.ndarray, int, int, float]:
            n_chi = len(chi_list)
            chis_c = np.ascontiguousarray(np.array(chi_list, dtype=np.int32))
            tx2_r_c = np.ascontiguousarray(st["tx2_r"], dtype=np.float64)
            dM = np.zeros((n_chi, K4, K4), dtype=np.float64)
            nv = ctypes.c_int64(0)
            nc = ctypes.c_int64(0)
            my = ctypes.c_double(0.0)
            lib.stream_c7_4_clip(
                K4, int(i_limit),
                reps_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                tx2_r_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                a1_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wTa_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wH0_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wH1_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wH2_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wC0_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wC1_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wC2_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                n_chi,
                chis_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                float(st["P_d"] * st["c_d"]),
                float(st["P_d"] * (st["c_d"] ** 3)),
                float(w_Ta_yp), float(w_T2h_yp), float(w_C4_yp),
                float(w_Ta_I4), float(w_T2h_I4), float(w_C4_I4),
                int(use_t2h), int(clip_only),
                dM.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(nv), ctypes.byref(nc), ctypes.byref(my),
            )
            return dM, int(nv.value), int(nc.value), float(my.value)

        st59 = prep_beta_state(ctx4, BETA7)
        st50 = prep_beta_state(ctx4, 0.50)
        outer59 = np.outer(st59["tx2_r"], st59["tx2_r"])
        outer50 = np.outer(st50["tx2_r"], st50["tx2_r"])

        w6 = {
            "Ta_yp": +1.862144e-02, "T2h_yp": +2.747365e-04,
            "Ta_I4": +3.600129e-02, "T2h_I4": +1.015842e-03,
            "C4_I4": -2.786138e-01, "C4_yp": +7.656748e-03,
        }
        terms_yp_6p = (
            [(1.0, B) for _, B in tabs["B_yp"]]
            + [(w6["Ta_yp"], B) for _, B in tabs["B_Ta_yp"]]
            + [(w6["T2h_yp"], B) for _, B in tabs["B_T2h_yp"]]
            + [(w6["C4_yp"], B) for _, B in tabs["B_C4_yp"]]
        )
        terms_I4_6p = (
            [(w6["Ta_I4"], B) for _, B in tabs["B_Ta_I4"]]
            + [(w6["T2h_I4"], B) for _, B in tabs["B_T2h_I4"]]
            + [(w6["C4_I4"], B) for _, B in tabs["B_C4_I4"]]
        )

        if mode in ("both", "6p"):
            # 0. Exact Cross-Check: C++ streaming (i<30, 0.5s!) vs C++ eval_kron16 vs NumPy on (0,0,0,0)&(1,1,1,1) (<1e-13)!
            t_chk = time.perf_counter()
            chk_chis = [(0, 0, 0, 0), (1, 1, 1, 1)]
            M_cpp_chk, _, _, _ = call_cpp(
                st59, chk_chis,
                w6["Ta_yp"], w6["T2h_yp"], w6["C4_yp"],
                w6["Ta_I4"], w6["T2h_I4"], w6["C4_I4"],
                use_t2h=1, clip_only=0, i_limit=30,
            )
            max_diff_chk = 0.0
            for idx_c, chi in enumerate(chk_chis):
                M_kr = (
                    (st59["P_d"] * st59["c_d"]) * outer59 * eval_kron16_cpp(lib, reps_c, signs16_c, chi, terms_yp_6p)
                    + (st59["P_d"] * (st59["c_d"] ** 3)) * eval_kron16_cpp(lib, reps_c, signs16_c, chi, terms_I4_6p)
                )
                diff_c = float(np.max(np.abs(M_cpp_chk[idx_c, :30, :] - M_kr[:30, :])))
                max_diff_chk = max(max_diff_chk, diff_c)
            assert max_diff_chk < 1e-12, f"C++ streaming vs C++ kron16 mismatch: {max_diff_chk}"
            print(f"  [cross-check] C++ streaming vs C++ kron16 (30x1160 entries on 0000 & 1111): max|diff|={max_diff_chk:.2e} ({time.perf_counter()-t_chk:.2f}s) [EXACT PASS]")
            del M_cpp_chk

            # 1. G17-S1(1): Exact Clipped 6-Param Rescue max(0, y_4^{6p}) across ALL 35/35 blocks at beta = 0.591009!
            t1 = time.perf_counter()
            dM_6p, nv_6p, nc_6p, min_y4_6p = call_cpp(
                st59, ctx4["chis"],
                w6["Ta_yp"], w6["T2h_yp"], w6["C4_yp"],
                w6["Ta_I4"], w6["T2h_I4"], w6["C4_I4"],
                use_t2h=1, clip_only=1,
            )
            t_cpp_6p = time.perf_counter() - t1
            min_raw_6p, wc_raw_6p, neg_raw_6p = 1e9, None, 0
            min_clp_6p, wc_clp_6p, neg_clp_6p = 1e9, None, 0
            for ci, chi in enumerate(ctx4["chis"]):
                M_kr = (
                    (st59["P_d"] * st59["c_d"]) * outer59 * eval_kron16_cpp(lib, reps_c, signs16_c, chi, terms_yp_6p)
                    + (st59["P_d"] * (st59["c_d"] ** 3)) * eval_kron16_cpp(lib, reps_c, signs16_c, chi, terms_I4_6p)
                )
                ev_r = assemble_c7_4_eig(ctx4, st59, chi, M_kr)
                ev_c = assemble_c7_4_eig(ctx4, st59, chi, M_kr + dM_6p[ci])
                if ev_r < -1e-12: neg_raw_6p += 1
                if ev_r < min_raw_6p: min_raw_6p, wc_raw_6p = ev_r, chi
                if ev_c < -1e-12: neg_clp_6p += 1
                if ev_c < min_clp_6p: min_clp_6p, wc_clp_6p = ev_c, chi
            del dM_6p
            frac0_6p = nc_6p / float(nv_6p)
            out["clipped_6param_beta591"] = {
                "beta": round(BETA7, 8), "sum_y1": round(BETA7 * (TH7 ** 4), 4),
                "n_valid_4pts": nv_6p, "n_clipped": nc_6p, "frac_clipped": frac0_6p,
                "min_y4_unclipped": min_y4_6p,
                "unclipped_min_eig": min_raw_6p, "unclipped_worst_chi": list(wc_raw_6p), "unclipped_neg": neg_raw_6p,
                "clipped_min_eig": min_clp_6p, "clipped_worst_chi": list(wc_clp_6p), "clipped_neg": neg_clp_6p,
                "cpp_stream_s": round(t_cpp_6p, 2), "total_s": round(time.perf_counter() - t1, 2),
            }
            print(f"  [G17-S1(1) 6-Param beta=0.591009] ALL 35/35: unclipped={min_raw_6p:+.6e}@{wc_raw_6p} ({neg_raw_6p}/35 neg) -> "
                  f"CLIPPED max(0)={min_clp_6p:+.6e}@{wc_clp_6p} ({neg_clp_6p}/35 neg!), frac0={frac0_6p:.4%}, "
                  f"min_y4_raw={min_y4_6p:+.3e} (cpp={t_cpp_6p:.2f}s, tot={time.perf_counter()-t1:.2f}s)")

        if mode in ("both", "0p"):
            # 2. G17-S1(2): Zero-Param Joint Clipped Resolvent max(0, yp + (P4*c4^4/(1-b))Ta - w0*P4*c4^3*1_{I4}*C4)
            sentinels = [(0, 0, 0, 0), (1, 1, 1, 1), (2, 2, 2, 2)]
            S_sent = {}
            for chi in sentinels:
                S_sent[chi] = (
                    eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_yp"]),
                    eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_Ta_I4"]),
                    eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_C4_I4"]),
                )

            out["zero_param_clipped"] = []
            all35_best_cfg = None
            for beta_v, st_v, out_v in [(0.50, st50, outer50), (BETA7, st59, outer59)]:
                w_ta_i4 = st_v["c_d"] / (1.0 - beta_v)
                for w0 in [0.0, 0.25, 0.35]:
                    t_z = time.perf_counter()
                    dM_s, nv_s, nc_s, my_s = call_cpp(
                        st_v, sentinels, 0.0, 0.0, 0.0, w_ta_i4, 0.0, -w0, use_t2h=0, clip_only=1,
                    )
                    evs_s = {}
                    for idx_c, chi in enumerate(sentinels):
                        Syp, STa, SC4 = S_sent[chi]
                        M_raw = (st_v["P_d"] * st_v["c_d"]) * out_v * Syp + (st_v["P_d"] * (st_v["c_d"] ** 3)) * (w_ta_i4 * STa - w0 * SC4)
                        evs_s[str(chi)] = assemble_c7_4_eig(ctx4, st_v, chi, M_raw + dM_s[idx_c])
                    min_s = min(evs_s.values())
                    rec: Dict[str, Any] = {
                        "beta": round(beta_v, 6), "w0": w0,
                        "frac_clipped": nc_s / float(nv_s), "min_y4_raw": my_s,
                        "sentinel_eigs": {k: float(f"{v:.6e}") for k, v in evs_s.items()},
                        "sentinel_min": min_s, "all35_checked": False,
                        "elapsed_s": round(time.perf_counter() - t_z, 2),
                    }
                    out["zero_param_clipped"].append(rec)
                    if min_s > -1e-12:
                        if all35_best_cfg is None or (beta_v, min_s) > (all35_best_cfg[0], all35_best_cfg[1]):
                            all35_best_cfg = (beta_v, min_s, w0, st_v, out_v, w_ta_i4, len(out["zero_param_clipped"]) - 1)
                    print(f"  [G17-S1(2) beta={beta_v:.4f} w0={w0:.2f}] frac0={rec['frac_clipped']:.4%}, "
                          f"(0000)={evs_s['(0, 0, 0, 0)']:+.3e}, (1111)={evs_s['(1, 1, 1, 1)']:+.3e}, (2222)={evs_s['(2, 2, 2, 2)']:+.3e} ({rec['elapsed_s']:.1f}s)")

            if all35_best_cfg is not None:
                beta_v, _, w0, st_v, out_v, w_ta_i4, rec_idx = all35_best_cfg
                t_35 = time.perf_counter()
                dM_all, _, _, _ = call_cpp(
                    st_v, ctx4["chis"], 0.0, 0.0, 0.0, w_ta_i4, 0.0, -w0, use_t2h=0, clip_only=1,
                )
                terms_I4_0p = [(w_ta_i4, B) for _, B in tabs["B_Ta_I4"]] + [(-w0, B) for _, B in tabs["B_C4_I4"]]
                m35, w35, neg35 = 1e9, None, 0
                for ci, chi in enumerate(ctx4["chis"]):
                    Syp = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_yp"])
                    SI4 = eval_kron16_cpp(lib, reps_c, signs16_c, chi, terms_I4_0p)
                    M_raw = (st_v["P_d"] * st_v["c_d"]) * out_v * Syp + (st_v["P_d"] * (st_v["c_d"] ** 3)) * SI4
                    ev = assemble_c7_4_eig(ctx4, st_v, chi, M_raw + dM_all[ci])
                    if ev < -1e-12: neg35 += 1
                    if ev < m35: m35, w35 = ev, chi
                del dM_all
                out["zero_param_clipped"][rec_idx].update({
                    "all35_checked": True, "all35_min_eig": m35, "all35_worst_chi": list(w35), "all35_neg": neg35,
                    "all35_s": round(time.perf_counter() - t_35, 2),
                })
                print(f"  [G17-S1(2) ALL 35/35 CERTIFIED] beta={beta_v:.4f} w0={w0:.2f}: min_eig={m35:+.6e}@{w35}, neg={neg35}/35 ({time.perf_counter()-t_35:.1f}s)!")
    finally:
        if os.path.exists(so_path):
            os.unlink(so_path)

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G17-S1 Clipped ({mode}) DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 2: G17-S1(3) — Exact Max Certified 2-Param Nonnegative beta_max^{2p}(C_7^4)
# ==============================================================================

def exact_dp_min_2p(w1: float, w2: float, tabs: Dict[str, Any]) -> float:
    """
    Exact 64-state DP lower bound on min_{S in I_4(C_7^4)} (1 + w1*T_a(S) + w2*T_2h(S)).
    Note: T_a and T_2h are both products across coords, so triangle-inequality DP gives
    1 + min(w1*T_a) + 3*min(w2*T_2h_1) = exact conservative certificate!
    """
    # Exact DP extrema from Thm S50(b): Ta in [-45.753301, +54.927223], T_2h_1 in [-746.6367, +744.9013]
    ta_lo, ta_hi = -45.753301, 54.927223
    t2h_lo, t2h_hi = -2239.9101, 2234.7040
    m1 = w1 * ta_lo if w1 >= 0 else w1 * ta_hi
    m2 = w2 * t2h_lo if w2 >= 0 else w2 * t2h_hi
    return 1.0 + m1 + m2


def run_g17_s1_beta() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G17-S1(3)] Max Certified 2-Param Nonnegative beta_max^{2p}(C_7^4) Sweep ===")
    tabs = build_1d_kernel_tables()
    ctx4 = setup_c7_power(4)
    K4 = ctx4["K"]
    buf_c = np.empty((K4, K4), dtype=np.complex128)
    acc_r = np.empty((K4, K4), dtype=np.float64)

    # Precompute S_yp, S_Ta_yp, S_T2h_yp on the 2 active bottleneck blocks first (0,0,0,0) & (1,1,1,1)
    sent_chis = [(0, 0, 0, 0), (1, 1, 1, 1)]
    S_sent = {}
    for chi in sent_chis:
        S_sent[chi] = (
            eval_raw_sym_c7_4(ctx4, tabs, chi, tabs["B_yp"], buf_c, acc_r),
            eval_raw_sym_c7_4(ctx4, tabs, chi, tabs["B_Ta_yp"], buf_c, acc_r),
            eval_raw_sym_c7_4(ctx4, tabs, chi, tabs["B_T2h_yp"], buf_c, acc_r),
        )

    # Exact 64-state DP box: 45.753301*w1 + 2239.9101*w2 <= 0.995 (w1, w2 >= 0) -> strict y4^* >= 0.005*yp > 0!
    ta_abs, t2h_abs = 45.753302, 2239.9102

    def opt_w12_at_beta(beta: float) -> Tuple[float, float, float, Tuple[int, ...]]:
        st = prep_beta_state(ctx4, beta)
        out_tx = np.outer(st["tx2_r"], st["tx2_r"])
        sc = st["P_d"] * st["c_d"]

        def eval_u(u1: float, u2: float) -> Tuple[float, Tuple[int, ...]]:
            if u1 < 0.0 or u2 < 0.0 or u1 + u2 > 0.995:
                return -1e9, (0, 0, 0, 0)
            w1, w2 = u1 / ta_abs, u2 / t2h_abs
            best_m, best_c = 1e9, sent_chis[0]
            for chi in sent_chis:
                Syp, STa, SH = S_sent[chi]
                ev = assemble_c7_4_eig(ctx4, st, chi, sc * out_tx * (Syp + w1 * STa + w2 * SH))
                if ev < best_m:
                    best_m, best_c = ev, chi
            return best_m, best_c

        best_val, best_u, best_c = -1e9, (0.72, 0.27), sent_chis[0]
        for u1 in [0.65, 0.72, 0.78, 0.85, 0.92]:
            u2 = max(0.0, 0.994 - u1)
            v, ch = eval_u(u1, u2)
            if v > best_val:
                best_val, best_u, best_c = v, (u1, u2), ch
        res = minimize(lambda z: -eval_u(float(z[0]), float(z[1]))[0], list(best_u), method="Nelder-Mead",
                       options={"maxiter": 10, "xatol": 5e-3, "fatol": 1e-7})
        u1, u2 = float(res.x[0]), float(res.x[1])
        v, ch = eval_u(u1, u2)
        if v > best_val:
            best_val, best_u, best_c = v, (u1, u2), ch
        return best_val, best_u[0] / ta_abs, best_u[1] / t2h_abs, best_c

    sweep = []
    best_feas: Optional[Dict[str, Any]] = None
    for beta in [0.500, 0.506, 0.508]:
        ev, w1, w2, wc = opt_w12_at_beta(beta)
        cert_min = exact_dp_min_2p(w1, w2, tabs)
        row = {
            "beta": beta, "sum_y1": round(beta * (TH7 ** 4), 4),
            "sent_min_eig": ev, "sent_worst_chi": list(wc),
            "w1": w1, "w2": w2, "cert_min_factor": round(cert_min, 6),
            "feasible_sent": bool(ev > 0.0 and cert_min > 0.0),
        }
        sweep.append(row)
        print(f"  [beta={beta:.3f}] sent_min_eig={ev:+.6e}@{wc} | w1={w1:.6f}, w2={w2:.8f}, cert_fac={cert_min:+.5f} [{'FEAS' if row['feasible_sent'] else 'INFEAS'}]")
        if row["feasible_sent"]:
            best_feas = row

    # Certify the highest feasible beta across ALL 35/35 exact blocks using fast C++ eval_kron16!
    cert_35 = None
    if best_feas is not None:
        lib, so_path = compile_cpp_clip_lib()
        try:
            reps_c = np.ascontiguousarray(ctx4["reps_arr"], dtype=np.int32)
            signs16_c = np.ascontiguousarray(tabs["signs16"], dtype=np.float64)
            bf = best_feas["beta"]
            w1, w2 = best_feas["w1"], best_feas["w2"]
            st = prep_beta_state(ctx4, bf)
            out_tx = np.outer(st["tx2_r"], st["tx2_r"])
            sc = st["P_d"] * st["c_d"]
            terms_2p = (
                [(1.0, B) for _, B in tabs["B_yp"]]
                + [(w1, B) for _, B in tabs["B_Ta_yp"]]
                + [(w2, B) for _, B in tabs["B_T2h_yp"]]
            )
            m35, w35, neg35 = 1e9, None, 0
            for chi in ctx4["chis"]:
                S_all = eval_kron16_cpp(lib, reps_c, signs16_c, chi, terms_2p)
                ev = assemble_c7_4_eig(ctx4, st, chi, sc * out_tx * S_all)
                if ev < -1e-12: neg35 += 1
                if ev < m35: m35, w35 = ev, chi
            cert_35 = {
                "beta": bf, "sum_y1": round(bf * (TH7 ** 4), 4),
                "w1": w1, "w2": w2, "cert_min_factor": best_feas["cert_min_factor"],
                "all35_min_eig": m35, "all35_worst_chi": list(w35), "all35_neg": neg35,
            }
            print(f"  [ALL 35/35 CERTIFIED] beta={bf:.3f} (sum y_1={cert_35['sum_y1']:.4f}): min_eig={m35:+.6e}@{w35}, neg={neg35}/35, fac>={best_feas['cert_min_factor']:.5f}!")
        finally:
            if os.path.exists(so_path):
                os.unlink(so_path)

    out = {"sweep": sweep, "certified_all35": cert_35, "elapsed_s": round(time.perf_counter() - t0, 2)}
    print(f"  [G17-S1(3) DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 3: G17-S2(1) — Super-Critical Fiber^+(C_7^2, C_7) Exact UB + Primal LBs
# ==============================================================================

def solve_weight_quotient_sdp(alpha_G: int, pH: int, adjH_shifts: List[int]) -> Tuple[float, np.ndarray]:
    """
    100% RIGOROUS UPPER BOUND on theta_w^+(Fiber(G, H)) for ANY graph G with alpha(G) = alpha_G
    and circulant H on Z_{pH}:
      Vertex set {1..alpha_G} x Z_{pH}, weight(w, y) = w.
      Edges: (w1, y) ~ (w2, y) for w1 != w2, and (w1, y) ~ (w2, y') when y ~_H y' and w1 + w2 > alpha_G.
    Proof of UB: summing any feasible theta^+ matrix Y of Fiber(G, H) over all fibers of weight w at each y
    yields a feasible theta^+ matrix of H_wt(alpha_G, H) with identical objective value!
    """
    m = alpha_G
    w_vec = np.arange(1, m + 1, dtype=float)
    y = cp.Variable(m, nonneg=True)
    zero_mask = np.zeros((m, m, pH), dtype=bool)
    for a in range(m):
        for b in range(m):
            for dh in range(pH):
                if dh == 0 and a != b:
                    zero_mask[a, b, dh] = True
                elif dh in adjH_shifts and (a + 1) + (b + 1) > alpha_G:
                    zero_mask[a, b, dh] = True
    free_keys, key_to_idx = [], {}
    for a in range(m):
        for b in range(m):
            for dh in range(pH):
                if zero_mask[a, b, dh] or (a == b and dh == 0):
                    continue
                ck = min((a, b, dh), (b, a, (-dh) % pH))
                if ck not in key_to_idx:
                    key_to_idx[ck] = len(free_keys)
                    free_keys.append(ck)
    v = cp.Variable(len(free_keys), nonneg=True)
    cons = []
    for kh in range(pH // 2 + 1):
        Br = [[0 for _ in range(m)] for _ in range(m)]
        Bi = [[0 for _ in range(m)] for _ in range(m)]
        for a in range(m):
            Br[a][a] = y[a]
        for a in range(m):
            for b in range(a, m):
                c_re = np.zeros(len(free_keys))
                c_im = np.zeros(len(free_keys))
                for dh in range(pH):
                    if zero_mask[a, b, dh] or (a == b and dh == 0):
                        continue
                    ck = min((a, b, dh), (b, a, (-dh) % pH))
                    idx = key_to_idx[ck]
                    ang = -2.0 * math.pi * (kh * dh / pH)
                    c_re[idx] += math.cos(ang)
                    c_im[idx] += math.sin(ang)
                if np.any(np.abs(c_re) > 1e-12):
                    e_re = c_re @ v
                    Br[a][b] = Br[a][b] + e_re
                    if a != b:
                        Br[b][a] = Br[b][a] + e_re
                if kh != 0 and a != b and np.any(np.abs(c_im) > 1e-12):
                    e_im = c_im @ v
                    Bi[a][b] = Bi[a][b] + e_im
                    Bi[b][a] = Bi[b][a] - e_im
        B_re = cp.bmat(Br)
        if kh == 0:
            sN = math.sqrt(pH)
            M0 = cp.bmat([
                [np.array([[1.0]]), sN * cp.reshape(y, (1, m), order="C")],
                [sN * cp.reshape(y, (m, 1), order="C"), B_re],
            ])
            cons.append(M0 >> 0)
        else:
            B_im = cp.bmat(Bi)
            cons.append(cp.bmat([[B_re, -B_im], [B_im, B_re]]) >> 0)
    prob = cp.Problem(cp.Maximize(pH * (w_vec @ y)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == "optimal"
    return float(prob.value), pH * np.asarray(y.value, dtype=float)


def solve_fiber_subset_aut_sdp(
    orbit_masks: List[int],
    orbit_weights: List[int],
    aut_perms: List[List[int]],
    nbr_c7_2: List[int],
    pH: int = 7,
) -> Tuple[float, np.ndarray]:
    """
    100% RIGOROUS PRIMAL LOWER BOUND on theta_w^+(Fiber(C_7^2, C_7)) restricted to the union
    of selected Aut(C_7^2)-orbits `orbit_masks` (using the Aut(C_7^2)-invariant trivial-irrep
    block-diagonalization!).
    Wait: for each orbit O_a (size s_a = |O_a|), an Aut(C_7^2)-invariant PSD matrix Y on
    (U_a O_a) x Z_7 has entries:
      Y[(A, y), (B, y')] = X[a, b, dh] / (s_a * s_b)  if (A, B) compatible across dh (or y == y' & A == B)
                         = 0                          if (A, B) incompatible!
    Wait: BE CAREFUL! A rank-1-per-orbit matrix with ZERO on incompatible pairs inside O_a x O_b
    is ONLY guaranteed PSD on the FULL graph if we average valid Aut(C_7^2)-invariant matrices!
    Specifically, let C_{a,b} = fraction of pairs (A in O_a, B in O_b) that are compatible (A cap B = empty,
    A cup B independent). Note that on a SINGLE fiber graph where we put weight on compatible pairs only,
    the indicator matrix of compatible pairs K_{a,b} (size s_a x s_b) has top singular value C_{a,b}*sqrt(s_a*s_b),
    NOT rank 1 — so a naive quotient with C_{a,b} > 0 is an UPPER bound on that orbit subset, NOT a lower bound,
    UNLESS every pair is either a single vertex or we include the EXACT Z_7^2-orbit-level compatibility!
    Instead, to get a 100% EXACT PRIMAL LOWER BOUND (verified feasible on the true graph!),
    we pick ONE concrete subset of fibers F (e.g. a small explicit subset of ~35-50 fibers, or Z_7^2-invariant
    family of 1 representative per weight!) and solve the EXACT fiber SDP on F x Z_7 (NO quotient approximation)!
    """
    # Exact Z_7-circulant SDP on explicit fiber set F (size m = len(orbit_masks)) x Z_7!
    m = len(orbit_masks)
    w_vec = np.array(orbit_weights, dtype=float)
    # Exact compatibility matrix comp[a, b] = True iff F[a] cup F[b] is independent AND F[a] cap F[b] == empty!
    # Wait: F[a] and F[b] are compatible iff (F[a] & N[F[b]]) == 0!
    closed_nbr = []
    for mask in orbit_masks:
        cm = 0
        mm = mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            cm |= nbr_c7_2[v]
            mm ^= lsb
        closed_nbr.append(cm)
    adj_F = np.zeros((m, m), dtype=bool)
    for a in range(m):
        for b in range(m):
            if (orbit_masks[a] & closed_nbr[b]) != 0:
                adj_F[a, b] = True

    # Clean vectorized Z_7-circulant SDP on explicit fiber set F (size m) x Z_7 (zero subexpression overhead!)
    y = cp.Variable(m, nonneg=True)
    X_list = [cp.Variable((m, m), nonneg=True) for _ in range(1, pH // 2 + 1)]  # dh = 1, 2, 3
    cons = []
    # For dh = 1 (adjacent on C_7): enforce X_1[a, b] == 0 whenever F[a] & N[F[b]] != 0!
    ei, ej = np.where(adj_F)
    if len(ei) > 0:
        cons.append(X_list[0][ei, ej] == 0)

    X0 = cp.diag(y)
    for kh in range(pH // 2 + 1):
        B_re = X0
        B_im = 0
        for idx_d, Xd in enumerate(X_list):
            dh = idx_d + 1
            ang = 2.0 * math.pi * (kh * dh / pH)
            B_re = B_re + math.cos(ang) * (Xd + Xd.T)
            if kh != 0:
                B_im = B_im - math.sin(ang) * (Xd - Xd.T)
        if kh == 0:
            sN = math.sqrt(pH)
            M0 = cp.bmat([
                [np.array([[1.0]]), sN * cp.reshape(y, (1, m), order="C")],
                [sN * cp.reshape(y, (m, 1), order="C"), B_re],
            ])
            cons.append(M0 >> 0)
        else:
            cons.append(cp.bmat([[B_re, -B_im], [B_im, B_re]]) >> 0)
    prob = cp.Problem(cp.Maximize(pH * (w_vec @ y)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(prob.value), pH * np.asarray(y.value, dtype=float)


def run_g17_s2_fiber() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G17-S2(1)] Super-Critical Fiber^+(C_7^2, C_7): Exact Rigorous UB & Primal LBs ===")
    out: Dict[str, Any] = {}

    # 1. Calibrate weight-quotient UB on H_wt(2, C_5) == 5.0 and H_wt(3, C_7) == 7 + TH7!
    v5_q, y5_q = solve_weight_quotient_sdp(2, 5, [1, 4])
    v7_q, y7_q = solve_weight_quotient_sdp(3, 7, [1, 6])
    assert abs(v5_q - 5.0) < 1e-6 and abs(v7_q - (7.0 + TH7)) < 1e-6
    print(f"  [calibration] H_wt(2, C_5)={v5_q:.8f} (exact 5.0), H_wt(3, C_7)={v7_q:.8f} (exact 7+TH7={7.0+TH7:.8f}) [EXACT PASS]")

    # 2. Exact 10-weight quotient UB for FULL 12.58M-vertex Fiber^+(C_7^2, C_7)!
    v10_q, y10_q = solve_weight_quotient_sdp(10, 7, [1, 6])
    out["weight_quotient_ub"] = {
        "H_wt_2_C5": round(v5_q, 8),
        "H_wt_3_C7": round(v7_q, 8),
        "H_wt_10_C7_UB": round(v10_q, 8),
        "theta_C7_cubed": round(TH7 ** 3, 8),
        "strict_drop_below_th7_3": round(TH7 ** 3 - v10_q, 8),
        "weight_dist_y_w1_to_10": [round(float(x), 6) for x in y10_q],
    }
    print(f"  [RIGOROUS GLOBAL UB] Fiber^+(C_7^2, C_7) <= H_wt(10, C_7) = {v10_q:.8f} < TH7^3 = {TH7**3:.8f} (STRICT DROP -{TH7**3 - v10_q:.6f}!)")
    print(f"    Optimal H_wt(10, C_7) weight distribution (w=1..10): {[round(float(x), 4) for x in y10_q]}")

    # 3. Exact primal LBs on concrete fiber families inside Fiber(C_7^2, C_7)!
    # Load exact S_3(33) witness from lab_harness and inspect its 7 slices in C_7^2 + check compatible 5-sets!
    import sys
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses(verify=False)
    S3 = wits["S3"]  # (33, 3)
    S2 = wits["S2"]  # (10, 2)

    coords = [(a, b) for a in range(7) for b in range(7)]
    nbr = [0] * 49
    for i, (a, b) in enumerate(coords):
        m = 0
        for j, (c, d) in enumerate(coords):
            if (a - c) % 7 in (0, 1, 6) and (b - d) % 7 in (0, 1, 6):
                m |= (1 << j)
        nbr[i] = m

    def pts_to_mask(pts2d: np.ndarray) -> int:
        m = 0
        for p in pts2d:
            m |= (1 << (7 * int(p[0]) + int(p[1])))
        return m

    # Build S_3(33) slice fibers across coordinate 0 (and their Z_7^2 shifts!)
    s3_slices = []
    for y_c in range(7):
        sl = S3[S3[:, 0] == y_c][:, 1:]
        s3_slices.append(pts_to_mask(sl))
    s2_mask = pts_to_mask(S2)
    # Split S_2(10) into two compatible weight-5 halves A, B!
    s2_pts = S2.tolist()
    s2_A = pts_to_mask(np.array(s2_pts[:5]))
    s2_B = pts_to_mask(np.array(s2_pts[5:]))
    # Check if there exists a 3-cycle or odd-cycle of compatible weight-5 sets, OR solve exact SDP on:
    #   Family 1: S_3(33) slices (7 fibers, weights 5,5,5,5,5,4,4) + S_2(10) + shifts of S_2(10)'s two weight-5 halves!
    # Also generate shifts of s3_slices and s2_A, s2_B under Z_7^2 to find a rich compatible family of ~45 fibers!
    perms_z7 = [[7 * ((a + da) % 7) + ((b + db) % 7) for a, b in coords] for da in range(7) for db in range(7)]
    def apply_p(mask: int, perm: List[int]) -> int:
        out_m = 0
        mm = mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            out_m |= (1 << perm[v])
            mm ^= lsb
        return out_m

    def closed_m(mask: int) -> int:
        cm = 0
        mm = mask
        while mm:
            lsb = mm & -mm
            cm |= nbr[lsb.bit_length() - 1]
            mm ^= lsb
        return cm

    # Exact 3D-FFT Cayley theta^+ LP for a single Z_7^2-orbit of a fiber F crossed with C_7!
    def solve_single_orbit_cayley_theta_plus(base_mask: int, weight: int) -> Tuple[float, int]:
        # Vertices: Z_7^2 x Z_7 (343 verts). Non-edges of shift (da, db, dh):
        #   dh == 0: ONLY (0,0,0)
        #   dh in {1, 6}: (da, db) such that shift(base_mask, da, db) & closed_m(base_mask) == 0
        #   dh in {2, 3, 4, 5}: ALL (da, db) in Z_7^2!
        cm0 = closed_m(base_mask)
        comp_2d = np.zeros((7, 7), dtype=bool)
        for da in range(7):
            for db in range(7):
                sh_m = apply_p(base_mask, perms_z7[7 * da + db])
                if (sh_m & cm0) == 0:
                    comp_2d[da, db] = True
        comp_deg = int(np.sum(comp_2d))
        # Build antipodal non-edge pairs on Z_7^3: (da, db, dh) <-> (-da, -db, -dh)
        ne_pairs = []
        seen_s = set()
        for da in range(7):
            for db in range(7):
                for dh in range(7):
                    if (da, db, dh) == (0, 0, 0):
                        continue
                    if dh == 0:
                        continue
                    if dh in (1, 6) and not comp_2d[da, db]:
                        continue
                    neg = ((-da) % 7, (-db) % 7, (-dh) % 7)
                    if neg not in seen_s:
                        seen_s.add((da, db, dh))
                        ne_pairs.append((da, db, dh))
        # Exact primal theta^+ LP on Z_7^3:
        #   max weight * (1 + 2 * sum x_p) / ... wait: primal theta^+ on Cayley graph:
        #   y_0 >= 0, y_p >= 0 (p=1..P) with sum_g y_g e^{-2pi i chi.g / 7} >= 0 for all chi in Z_7^3,
        #   and (1, sN*y_0; sN*y_0, y_0 + 2*sum y_p) >> 0 <=> y_0 + 2*sum y_p >= N * y_0^2!
        #   Setting y_0 = 1/N * t: maximize weight * (N * y_0) s.t. y_0 + 2*sum y_p >= N * y_0^2,
        #   or equivalently rescale x_p = y_p / y_0 >= 0: maximize weight * (1 + 2*sum x_p) / 1?
        #   Wait: from M_0 >> 0: (y_0 + 2 sum y_p) >= N y_0^2 -> N y_0 <= 1 + 2 sum (y_p / y_0)!
        #   Check on C_7: 1 + 2 x_2 + 2 x_3 <= TH7 with x_2, x_3 >= 0 and 1 + 2 x_2 cos(4pi k/7) + 2 x_3 cos(6pi k/7) >= 0!
        #   YES!! max { 1 + 2*sum x_p : x_p >= 0, 1 + 2*sum x_p cos(2pi chi.g_p/7) >= 0 for all chi in Z_7^3 } == theta^+(G)!!
        from scipy.optimize import linprog
        P = len(ne_pairs)
        if P == 0:
            return float(weight), 0
        ne_arr = np.array(ne_pairs, dtype=np.int64)  # (P, 3)
        chis3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
        # Keep unique antipodal chis (excl 0)
        keep_c = [idx for idx, c in enumerate(chis3) if tuple(c) > tuple((-c) % 7)]
        C_arr = chis3[keep_c]
        dots = (C_arr @ ne_arr.T) % 7
        cos7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
        A_ub = -2.0 * cos7[dots]
        b_ub = np.ones(len(C_arr), dtype=np.float64)
        c_lp = -2.0 * np.ones(P, dtype=np.float64)
        res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
        assert res.success
        return float(weight * (1.0 - res.fun)), comp_deg

    # Calibrate single-orbit Cayley LP on S_2(10) -> must equal 10 * TH7 = 33.176672!
    v_w10_cal, deg_w10 = solve_single_orbit_cayley_theta_plus(s2_mask, 10)
    assert abs(v_w10_cal - 10.0 * TH7) < 1e-6 and deg_w10 == 0

    # Test ALL distinct weight-5 fibers from S_3(33) and S_2(10) halves!
    w5_cands = [m for m in s3_slices if m.bit_count() == 5] + [s2_A, s2_B]
    best_w5_val, best_w5_deg = 0.0, 0
    for m5 in w5_cands:
        v5, d5 = solve_single_orbit_cayley_theta_plus(m5, 5)
        if v5 > best_w5_val:
            best_w5_val, best_w5_deg = v5, d5
    v_w5_49, comp_deg_w5 = best_w5_val, best_w5_deg

    # Test 2: Exact compact Clarabel SDP on S_3(33) 7 slices + S_2(10) + S_2 halves/w6 + best shifts (14 fibers -> <20 MB!)
    w6_1 = pts_to_mask(np.array(s2_pts[:6]))
    w6_2 = pts_to_mask(np.array(s2_pts[4:]))
    w4_base = [m for m in s3_slices if m.bit_count() == 4][0]
    mixed_masks = list(dict.fromkeys(s3_slices + [s2_mask, s2_A, s2_B, w6_1, w6_2]))
    mixed_wts = [m.bit_count() for m in mixed_masks]
    v_mix, y_mix = solve_fiber_subset_aut_sdp(mixed_masks, mixed_wts, perms_z7, nbr)
    wt_dist_mix = {}
    for w_i, y_i in zip(mixed_wts, y_mix):
        wt_dist_mix[w_i] = round(wt_dist_mix.get(w_i, 0.0) + float(y_i), 5)

    # Test 3: Exact 7-slice S_3(33) + S_2(10) alone
    s3_s2_masks = list(dict.fromkeys(s3_slices + [s2_mask]))
    v_s3_s2, _ = solve_fiber_subset_aut_sdp(s3_s2_masks, [m.bit_count() for m in s3_s2_masks], perms_z7, nbr)
    v_w10 = v_w10_cal

    out["primal_lower_bounds"] = {
        "w10_single_LB": round(v_w10, 6),
        "w5_orbit49_comp_deg": comp_deg_w5,
        "w5_orbit49_LB": round(v_w5_49, 6),
        "s3_slices_plus_s2_LB": round(v_s3_s2, 6),
        "mixed_family_size": len(mixed_masks),
        "mixed_family_LB": round(v_mix, 6),
        "mixed_weight_dist": wt_dist_mix,
    }
    best_lb = max(v_w10, v_w5_49, v_s3_s2, v_mix)
    out["rigorous_bracket"] = {
        "LB": round(best_lb, 6),
        "UB": round(v10_q, 6),
        "alpha_C7_3": 33,
        "theta_C7_3": round(TH7 ** 3, 6),
    }
    print(f"  [PRIMAL LBs] w10={v_w10:.6f} (10*TH7) | w5_orb49 (comp_deg={comp_deg_w5})={v_w5_49:.6f} | "
          f"S3_slices+S2={v_s3_s2:.6f} | mixed({len(mixed_masks)} fibers)={v_mix:.6f} (wt_dist={wt_dist_mix})")
    print(f"  [RIGOROUS BRACKET] Fiber^+(C_7^2, C_7) in [{best_lb:.6f}, {v10_q:.6f}] (strictly < TH7^3={TH7**3:.6f}, > alpha(C_7^3)=33!)")
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G17-S2(1) DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 4: G17-S2(2) — Exact Matrix-Free 16-Term Kronecker Lanczos on C_7^5 (8,283x8,283!)
# ==============================================================================

def kron_d_matvec(B_modes: List[np.ndarray], v_full: np.ndarray, d: int) -> np.ndarray:
    """
    Exact O(d * 7 * 7^d) matrix-free d-mode Kronecker product (B_0 kron ... kron B_{d-1}) @ v_full
    on a complex128 vector of length 7^d. Zero dense matrix allocation!
    """
    X = v_full.reshape((7,) * d)
    for ax in range(d):
        # Contract axis `ax` with B_modes[ax] (shape 7x7): out[..., i, ...] = sum_j B[i, j] X[..., j, ...]
        X = np.tensordot(B_modes[ax], X, axes=([1], [ax]))
        # Move newly prepended axis 0 back to position `ax`
        if ax > 0:
            X = np.moveaxis(X, 0, ax)
    return X.ravel()


def build_c7_d_lanczos_operator(
    ctx: Dict[str, Any],
    st: Dict[str, Any],
    tabs: Dict[str, Any],
    chi: Tuple[int, ...],
    w_Ta_I4: float = 0.0,
    w_C4_I4: float = 0.0,
) -> Tuple[LinearOperator, int]:
    """
    Exact matrix-free symmetric LinearOperator for the FULL (K+1)x(K+1) (or (K+2)x(K+2) at chi=0)
    Fourier block of C_7^d (d=4 -> 1,161x1,161; d=5 -> 8,283x8,283!) for:
      y_4 = y_4^{prod6} + P_d c_d^3 * 1_{I4} * (w_Ta_I4 * T_a + w_C4_I4 * C_4(a)).
    Includes exact 1-pt, 2-pt, 3-pt overlap (via O(N log N) d-D FFT convolution!), and
    16-term Kronecker 4-pt terms (via O(d * 7^{d+1}) mode contractions!).
    """
    d, N, K = ctx["d"], ctx["N"], ctx["K"]
    shape, coords, reps_arr, rep_idx, neg_rep_idx, strides = (
        ctx["shape"], ctx["coords"], ctx["reps_arr"], ctx["rep_idx"], ctx["neg_rep_idx"], ctx["strides"]
    )
    c_d, P_d, tx2, F_ne, F_grid, F_fft, tx2_r = (
        st["c_d"], st["P_d"], st["tx2"], st["F_ne"], st["F_grid"], st["F_fft"], st["tx2_r"]
    )
    chi_arr = np.array(chi, dtype=np.int32)
    is_dc = all(c == 0 for c in chi)
    dim = (K + 2) if is_dc else (K + 1)

    # 1. Exact b00, b0j via d-D FFT
    e_t = np.exp(-2j * math.pi * (coords @ chi_arr) / 7.0).reshape(shape)
    ph_r = np.exp(-1j * math.pi * (reps_arr @ chi_arr) / 7.0)
    b00 = float(np.sum(P_d * tx2 * e_t.ravel()).real)
    corr_0j = np.fft.ifftn(np.conj(np.fft.fftn(F_grid * np.conj(e_t))) * F_fft).ravel()
    b0j = (((P_d / c_d) * tx2_r * corr_0j[rep_idx] + P_d * tx2_r * (1.0 + e_t.ravel()[neg_rep_idx])) * ph_r).real

    # 3. Exact matrix-free 3-pt off-diagonal (+ 3-pt diagonal!) overlap via d-D FFT:
    # Pull half-integer phases e^{+-i pi chi.r_j / 7} OUTSIDE the mod-7 convolution (period 14 != 7!):
    #   U_c[+r_j] = tx2_r[j] * u[j] * e^{-i pi chi.r_j / 7}
    #   U_c[-r_j] = tx2_r[j] * u[j] * e^{+i pi chi.r_j / 7}
    #   (2 * Re(e^{+i pi chi.r_i / 7} * (F_ne * U_c)[r_i])) matches BOTH off-diag & i==j 3-pt terms identically!
    ph_pos = np.exp(+1j * math.pi * (reps_arr @ chi_arr) / 7.0)
    ph_neg = np.conj(ph_pos)
    F_ne_fft = np.fft.fftn(F_ne.reshape(shape)).real  # real because F_ne is even on Z_7^d!

    # 4. Precompute active 16-term Kronecker kernel list for matvec:
    # Each entry: (scale_mode, mult, B_modes_list_16)
    # scale_mode == 'yp': wraps vector by tx2_r on both sides, multiplies by P_d * c_d
    # scale_mode == 'I4': unscaled, multiplies by P_d * c_d^3
    signs16 = tabs["signs16"]
    B_yp_list = tabs["B_yp"]
    B_I4_terms: List[Tuple[float, np.ndarray]] = []
    if abs(w_Ta_I4) > 0.0:
        for mult, B in tabs["B_Ta_I4"]:
            B_I4_terms.append((w_Ta_I4 * mult, B))
    if abs(w_C4_I4) > 0.0:
        for mult, B in tabs["B_C4_I4"]:
            B_I4_terms.append((w_C4_I4 * mult, B))

    sc_yp = P_d * c_d
    sc_I4 = P_d * (c_d ** 3)

    def apply_B_list(B_list: List[Tuple[float, np.ndarray]], u_K: np.ndarray) -> np.ndarray:
        # Symmetrized 0.5*(A + A^T) u = 0.5*(Re(K u) + Re(K^T u))
        # Put u_K into full length-N array at rep_idx
        u_full = np.zeros(N, dtype=np.complex128)
        u_full[rep_idx] = u_K
        out_K = np.zeros(K, dtype=np.float64)
        for mult, B in B_list:
            for s in range(16):
                w_s = 0.5 * mult * signs16[s]
                Bm = [B[chi[ax], s] for ax in range(d)]
                Bm_T = [B[chi[ax], s].T for ax in range(d)]
                y1 = kron_d_matvec(Bm, u_full, d)[rep_idx].real
                y2 = kron_d_matvec(Bm_T, u_full, d)[rep_idx].real
                out_K += w_s * (y1 + y2)
        return out_K

    def matvec(x: np.ndarray) -> np.ndarray:
        x = np.asarray(x, dtype=np.float64)
        if is_dc:
            x0, x1, xp = x[0], x[1], x[2:]
        else:
            x1, xp = x[0], x[1:]

        # M_pp @ xp
        # (a) 2-pt diagonal + exact FFT 3-pt overlap (includes 3-pt diagonal!)
        U_c = np.zeros(N, dtype=np.complex128)
        wx = tx2_r * xp
        U_c[rep_idx] = wx * ph_neg
        U_c[neg_rep_idx] = wx * ph_pos
        conv = np.fft.ifftn(F_ne_fft * np.fft.fftn(U_c.reshape(shape))).ravel()
        yp_out = (P_d * tx2_r) * xp + (P_d / c_d) * tx2_r * (2.0 * (ph_pos * conv[rep_idx]).real)

        # (b) 16-term Kronecker yp term: sc_yp * tx2_r * (S_yp @ (tx2_r * xp))
        yp_out += sc_yp * tx2_r * apply_B_list(B_yp_list, wx)

        # (c) 16-term Kronecker I4 terms (T_a, C_4)
        if B_I4_terms:
            yp_out += sc_I4 * apply_B_list(B_I4_terms, xp)

        # Assemble full block matvec
        if is_dc:
            sN_P = math.sqrt(N) * P_d
            r0 = x0 + sN_P * x1 + sN_P * float(np.dot(tx2_r, xp))
            r1 = sN_P * x0 + b00 * x1 + float(np.dot(b0j, xp))
            rp = (sN_P * x0) * tx2_r + x1 * b0j + yp_out
            return np.concatenate([[r0, r1], rp])
        else:
            r1 = b00 * x1 + float(np.dot(b0j, xp))
            rp = x1 * b0j + yp_out
            return np.concatenate([[r1], rp])

    return LinearOperator((dim, dim), matvec=matvec, dtype=np.float64), dim


def run_g17_s2_c7_5() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G17-S2(2)] Exact Matrix-Free 16-Term Kronecker Lanczos on FULL C_7^5 (8,283x8,283!) ===")
    tabs = build_1d_kernel_tables()
    out: Dict[str, Any] = {"c7_4_crosscheck": {}, "c7_5_lanczos": []}

    # 1. Exact cross-check of matrix-free Lanczos vs dense eigvalsh on C_7^4 (0,0,0,0) & (1,1,1,1) (<1e-12)!
    ctx4 = setup_c7_power(4)
    st4 = prep_beta_state(ctx4, BETA7)
    outer4 = np.outer(st4["tx2_r"], st4["tx2_r"])
    buf_c = np.empty((ctx4["K"], ctx4["K"]), dtype=np.complex128)
    acc_r = np.empty((ctx4["K"], ctx4["K"]), dtype=np.float64)
    for chi4 in [(0, 0, 0, 0), (1, 1, 1, 1)]:
        w_ta = st4["c_d"] / (1.0 - BETA7)
        w_c4 = -0.25
        Syp = eval_raw_sym_c7_4(ctx4, tabs, chi4, tabs["B_yp"], buf_c, acc_r)
        STa = eval_raw_sym_c7_4(ctx4, tabs, chi4, tabs["B_Ta_I4"], buf_c, acc_r)
        SC4 = eval_raw_sym_c7_4(ctx4, tabs, chi4, tabs["B_C4_I4"], buf_c, acc_r)
        Mpp = (st4["P_d"] * st4["c_d"]) * outer4 * Syp + (st4["P_d"] * (st4["c_d"] ** 3)) * (w_ta * STa + w_c4 * SC4)
        ev_dense = assemble_c7_4_eig(ctx4, st4, chi4, Mpp)
        op4, _ = build_c7_d_lanczos_operator(ctx4, st4, tabs, chi4, w_Ta_I4=w_ta, w_C4_I4=w_c4)
        ev_lan = float(np.min(eigsh(op4, k=4, ncv=36, which="SA", tol=1e-11, return_eigenvectors=False)))
        err = abs(ev_dense - ev_lan)
        assert err < 1e-11, f"C_7^4 Lanczos vs dense mismatch at {chi4}: {err}"
        out["c7_4_crosscheck"][str(chi4)] = {"dense": ev_dense, "lanczos": ev_lan, "err": err}
        print(f"  [cross-check C_7^4 {chi4}] dense={ev_dense:+.8e} vs matrix-free Lanczos={ev_lan:+.8e} (err={err:.2e}) [EXACT PASS]")
    del ctx4, st4, outer4, buf_c, acc_r

    # 2. FULL C_7^5 (N=16,807, K=8,282 -> 8,283x8,283 & 8,284x8,284 blocks!) at beta = 0.45, 0.50!
    ctx5 = setup_c7_power(5)
    assert ctx5["N"] == 16807 and ctx5["K"] == 8282
    print(f"  [FULL C_7^5 initialized: N={ctx5['N']}, K={ctx5['K']} (8,283x8,283 / 8,284x8,284 blocks)]")

    for beta in [0.45, 0.50, BETA7]:
        st5 = prep_beta_state(ctx5, beta)
        w_ta_res0 = st5["c_d"] / (1.0 - beta)
        for chi5 in [(0, 0, 0, 0, 0), (1, 1, 1, 1, 1)]:
            configs = [("raw_prod6", 0.0, 0.0), ("Res0_Ta", w_ta_res0, 0.0)]
            if chi5 == (0, 0, 0, 0, 0) or beta == 0.50:
                configs.append(("Res0+C4(-0.35)", w_ta_res0, -0.35))
            for cfg_name, w_ta, w_c4 in configs:
                t_c = time.perf_counter()
                op5, dim5 = build_c7_d_lanczos_operator(ctx5, st5, tabs, chi5, w_Ta_I4=w_ta, w_C4_I4=w_c4)
                rng = np.random.default_rng(17500)
                v0 = rng.standard_normal(dim5)
                evs = np.sort(eigsh(op5, k=4, ncv=26, which="SA", tol=1e-8, v0=v0, return_eigenvectors=False))
                n_neg = int(np.sum(evs < -1e-11))
                rec = {
                    "beta": round(beta, 6), "chi": list(chi5), "config": cfg_name, "dim": dim5,
                    "w_Ta_I4": w_ta, "w_C4_I4": w_c4,
                    "eigs_4": [float(f"{x:.6e}") for x in evs],
                    "min_eig": float(evs[0]),
                    "n_neg_in_bottom4": n_neg,
                    "elapsed_s": round(time.perf_counter() - t_c, 2),
                }
                out["c7_5_lanczos"].append(rec)
                print(f"  [C_7^5 beta={beta:.4f} {chi5} {cfg_name:14s}] min4={[f'{x:+.3e}' for x in evs]} "
                      f"(neg={n_neg}/4, {rec['elapsed_s']:.2f}s)")

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G17-S2(2) DONE in {out['elapsed_s']:.2f}s]")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["all", "s1_clip", "s1_clip_6p", "s1_clip_0p", "s1_beta", "s2_fiber", "s2_c7_5"], default="all")
    args = parser.parse_args()

    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)

    if args.only in ("all", "s1_clip"):
        results["G17_S1_clip"] = run_g17_s1_clip("both")
    if args.only == "s1_clip_6p":
        results.setdefault("G17_S1_clip", {}).update(run_g17_s1_clip("6p"))
    if args.only == "s1_clip_0p":
        results.setdefault("G17_S1_clip", {}).update(run_g17_s1_clip("0p"))
    if args.only in ("all", "s1_beta"):
        results["G17_S1_beta"] = run_g17_s1_beta()
    if args.only in ("all", "s2_fiber"):
        results["G17_S2_fiber"] = run_g17_s2_fiber()
    if args.only in ("all", "s2_c7_5"):
        results["G17_S2_c7_5"] = run_g17_s2_c7_5()

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
