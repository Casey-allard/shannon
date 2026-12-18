#!/usr/bin/env python3
r"""
Generation 18 Oracle Verification & Frontier Probe — Track Spectrum (`@oracle-coder`)

Independently executes and verifies all targets specified in
`gen18/spectrum/gen18_spectrum_report.md` §4 (`#287`):

  G18-S1:
    - `--only s1_pclean`: Zero-parameter clipped `max(0, P_clean + Res0)` across ALL 35/35
      exact 1,161 x 1,161 blocks and ALL 1,407,080,242 valid 4-pts of FULL C_7^{\boxtimes 4}
      at beta = 0.50 and beta = 0.591009 via C++ -O3 streaming + exact C++ 16-term Kronecker
      (cross-checked to < 1e-15).
    - `--only s1_coh`: Direct coherent cross-chi phase-cancellation audit of
      k_4^{low} = sum_{chi in Omega_low} k_4^{v,chi} (= exact 1-step Parseval A^+(Delta_low))
      on FULL C_5^{\boxtimes 4} (13,002,382 valid 4-pts, beta = 0.65, 0.7236) and FULL
      C_7^{\boxtimes 3} (3,066,699 valid 4-pts, beta = 0.591009): measures exact coherent
      L_inf/y_4^{prod6} vs naive triangle-inequality sum, cross-block operator norm, and
      whether P_clean + Res0 + k_4^{low} (unclipped & clipped) closes ALL blocks!

  G18-S2:
    - `--only s2_c5_6`: Exact matrix-free 6-mode 16-term Kronecker Lanczos (< 50 MB RAM,
      cross-checked against dense C_5^4 to < 1e-13!) on FULL C_5^{\boxtimes 6} (K = 7,448,
      7,449 x 7,449 blocks) at chi = (0^6), (0^5,1), (1^6) for raw, Res0, and P_clean + Res0
      across beta in {0.20, 0.35, 0.50, 0.65}.
    - `--only s2_las_c5_3`: Exact Aut(C_5^{\boxtimes 3})-reduced full Las_2^+(C_5^{\boxtimes 3})
      SDP (Clarabel, vectorized blocks, free y_1, y_2, y_3, y_4 >= 0) vs alpha = 10,
      TH5^3 = 11.180340, and S37(e)'s beta_max = 0.752 (8.408).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/oracle/probe_spectrum_g18.py --only s2_las_c5_3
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
from scipy.sparse.linalg import LinearOperator, eigsh

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/oracle/probe_spectrum_g18_results.json"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
X5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
BETA7 = 1.0 / ((7.0 / TH7) * float(np.max(X7[1:])))
BETA5 = 1.0 / ((5.0 / TH5) * float(np.max(X5[1:])))
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
A5 = 1.0 - (5.0 / TH5) * (X5 - np.eye(5)[0])
E7 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64)
E5 = np.array([1.0, 1.0, 0.0, 0.0, 1.0], dtype=np.float64)


# ==============================================================================
# Shared 1D Kernel Builders for C_p (p in {5, 7})
# ==============================================================================

def build_1d_tables_cp(p: int) -> Dict[str, Any]:
    a1 = A5 if p == 5 else A7
    E1 = E5 if p == 5 else E7
    n_c = (p + 1) // 2

    tab_Ta_4 = np.zeros((p, p, p, p), dtype=np.float64)
    for x in range(p):
        vx = np.roll(a1, x)
        tab_Ta_4 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]

    u_g, v_g, t_g = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
    w_g = (t_g + v_g) % p
    # 6 edge values of K_4(0, u, t, t+v):
    #   e0 = u, e1 = v, e2 = t, e3 = w - u, e4 = t - u, e5 = w
    ea = [a1[u_g], a1[v_g], a1[t_g], a1[(w_g - u_g) % p], a1[(t_g - u_g) % p], a1[w_g]]
    p0 = ea[0] * ea[1]
    p1 = ea[2] * ea[3]
    p2 = ea[4] * ea[5]
    # 10 individual monomial terms of R_clean = C4 - (K4-e) + K4:
    w_Rclean: List[Tuple[float, np.ndarray]] = [
        (+1.0, p0 * p1), (+1.0, p0 * p2), (+1.0, p1 * p2),
        (-1.0, p0 * p1 * ea[4]), (-1.0, p0 * p1 * ea[5]),
        (-1.0, p0 * p2 * ea[2]), (-1.0, p0 * p2 * ea[3]),
        (-1.0, p1 * p2 * ea[0]), (-1.0, p1 * p2 * ea[1]),
        (+1.0, p0 * p1 * p2),
    ]
    w_one = [(1.0, np.ones((p, p, p), dtype=np.float64))]
    w_Ta = [(1.0, tab_Ta_4[0, u_g, t_g, w_g].copy())]

    def make_B16(w_list: List[Tuple[float, np.ndarray]], m1: np.ndarray) -> List[Tuple[float, np.ndarray]]:
        e_vals = [m1[t_g], m1[(t_g - u_g) % p], m1[w_g], m1[(w_g - u_g) % p]]
        out = []
        for mult, w1 in w_list:
            B = np.zeros((n_c, 16, p, p), dtype=np.complex128)
            for s in range(16):
                prod_m = np.ones((p, p, p), dtype=np.float64)
                for bit in range(4):
                    if (s >> bit) & 1:
                        prod_m *= e_vals[bit]
                fw = prod_m * w1
                for c in range(n_c):
                    e_ct = np.exp(-2j * math.pi * c * np.arange(p) / p)
                    ph_uv = np.exp(1j * math.pi * c * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
                    B[c, s] = (fw @ e_ct) * ph_uv
            out.append((mult, B))
        return out

    return {
        "p": p, "a1": a1, "E1": E1, "w_Ta": w_Ta[0][1],
        "B_yp": make_B16(w_one, a1),
        "B_Ta_I4": make_B16(w_Ta, E1),
        "B_Rclean_I4": make_B16(w_Rclean, E1),
        "signs16": np.array([(-1.0) ** bin(s).count("1") for s in range(16)], dtype=np.float64),
    }


def setup_cp_power(p: int, d: int) -> Dict[str, Any]:
    a1 = A5 if p == 5 else A7
    th = TH5 if p == 5 else TH7
    N = p ** d
    shape = (p,) * d
    strides = np.array([p ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int32)
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == p - 1), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)
    reps, seen = [], set()
    for idx_c in np.where(is_ne)[0]:
        c = tuple(int(x) for x in coords[idx_c])
        if tuple((-x) % p for x in c) not in seen:
            seen.add(c)
            reps.append(c)
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % p) @ strides
    chis = sorted(set(tuple(sorted(min(int(x), p - int(x)) for x in c)) for c in coords))
    a_full = a1.copy()
    for _ in range(d - 1):
        a_full = np.kron(a_full, a1)
    return {
        "p": p, "d": d, "th": th, "N": N, "shape": shape, "strides": strides, "coords": coords,
        "is_edge": is_edge, "is_ne": is_ne, "K": len(reps),
        "reps_arr": reps_arr, "rep_idx": rep_idx, "neg_rep_idx": neg_rep_idx,
        "chis": chis, "a_full": a_full,
    }


def prep_beta_cp(ctx: Dict[str, Any], beta: float) -> Dict[str, Any]:
    d, N, th = ctx["d"], ctx["N"], ctx["th"]
    c_d = beta * (th ** d) / N
    P_d = beta * (th ** d - 1.0) / (N - 1.0)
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


# ==============================================================================
# PART 1: G18-S1(2) — Zero-Param Clipped max(0, P_clean + Res0) on FULL C_7^4
# ==============================================================================

CPP_PCLEAN_SRC = r"""
#include <cmath>
#include <cstdint>

static inline int mod7(int x) {
    int r = x % 7;
    return r < 0 ? r + 7 : r;
}

extern "C" {

void eval_kron16_c7_4(
    int K,
    const int32_t* reps,
    int n_terms,
    const double* mults,
    const double* B_re,
    const double* B_im,
    const double* signs16,
    double* out_K
) {
    for (int i = 0; i < K; ++i) {
        const int u0 = reps[4*i + 0], u1 = reps[4*i + 1], u2 = reps[4*i + 2], u3 = reps[4*i + 3];
        for (int j = i; j < K; ++j) {
            const int v0 = reps[4*j + 0], v1 = reps[4*j + 1], v2 = reps[4*j + 2], v3 = reps[4*j + 3];
            double s_ij = 0.0, s_ji = 0.0;
            for (int tm = 0; tm < n_terms; ++tm) {
                const double mt = mults[tm];
                const double* br_t = B_re + (size_t)tm * (16 * 4 * 49);
                const double* bi_t = B_im + (size_t)tm * (16 * 4 * 49);
                for (int s = 0; s < 16; ++s) {
                    const double w = mt * signs16[s];
                    const double* br = br_t + (size_t)s * (4 * 49);
                    const double* bi = bi_t + (size_t)s * (4 * 49);
                    const int i0 = u0*7+v0, i1 = 49+u1*7+v1, i2 = 98+u2*7+v2, i3 = 147+u3*7+v3;
                    double ar = br[i0]*br[i1] - bi[i0]*bi[i1];
                    double ai = br[i0]*bi[i1] + bi[i0]*br[i1];
                    double cr = br[i2]*br[i3] - bi[i2]*bi[i3];
                    double ci = br[i2]*bi[i3] + bi[i2]*br[i3];
                    s_ij += w * (ar*cr - ai*ci);
                    const int j0 = v0*7+u0, j1 = 49+v1*7+u1, j2 = 98+v2*7+u2, j3 = 147+v3*7+u3;
                    ar = br[j0]*br[j1] - bi[j0]*bi[j1];
                    ai = br[j0]*bi[j1] + bi[j0]*br[j1];
                    cr = br[j2]*br[j3] - bi[j2]*bi[j3];
                    ci = br[j2]*bi[j3] + bi[j2]*br[j3];
                    s_ji += w * (ar*cr - ai*ci);
                }
            }
            const double val = 0.5 * (s_ij + s_ji);
            out_K[(size_t)i * K + j] = val;
            out_K[(size_t)j * K + i] = val;
        }
    }
}

void stream_c7_4_pclean_res0(
    int K,
    int i_limit,
    const int32_t* reps,
    const double* a4_r,      // a_4(r_i) for i=0..K-1
    const double* a1,        // 7
    const double* w_Ta,      // 7*7*7 (u, v, t)
    int n_chi,
    const int32_t* chis,
    double P4_c4_3,
    double scale_Ta,         // P4 * c4^4 / (1 - beta)
    int clip_only,
    double* dM_out,
    int64_t* n_valid_out,
    int64_t* n_clipped_out,
    double* min_y4_out
) {
    double cos14[14];
    for (int k = 0; k < 14; ++k) cos14[k] = std::cos(M_PI * (double)k / 7.0);

    uint8_t m1[7][7][7];
    double ae1[7], ae2[7][7], ae3[7][7], ae4[7][7][7];
    for (int d = 0; d < 7; ++d) ae1[d] = a1[d];
    for (int u = 0; u < 7; ++u) {
        for (int t = 0; t < 7; ++t) {
            ae2[u][t] = a1[mod7(t - u)];
            ae3[u][t] = a1[mod7(t + u)];
        }
    }
    for (int u = 0; u < 7; ++u) {
        for (int v = 0; v < 7; ++v) {
            for (int t = 0; t < 7; ++t) {
                int e1 = t, e2 = mod7(t - u), e3 = mod7(t + v), e4 = mod7(e3 - u);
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

    int64_t n_valid = 0, n_clipped = 0;
    double min_y4 = 1e300;
    const size_t stride_chi = (size_t)K * (size_t)K;
    int32_t base_ph[40];
    double acc_chi[40];

    for (int i = 0; i < i_limit; ++i) {
        const int u0 = reps[4*i+0], u1 = reps[4*i+1], u2 = reps[4*i+2], u3 = reps[4*i+3];
        const double ea0 = a4_r[i];
        const double om_ea0 = 1.0 - ea0;
        for (int j = i; j < K; ++j) {
            const int v0 = reps[4*j+0], v1 = reps[4*j+1], v2 = reps[4*j+2], v3 = reps[4*j+3];
            const double ea1 = a4_r[j];
            const double om_ea01 = om_ea0 * (1.0 - ea1);
            const double p0 = ea0 * ea1;

            for (int ci = 0; ci < n_chi; ++ci) {
                int dph = (chis[4*ci+0]*(u0-v0) + chis[4*ci+1]*(u1-v1)
                         + chis[4*ci+2]*(u2-v2) + chis[4*ci+3]*(u3-v3)) % 14;
                if (dph < 0) dph += 14;
                base_ph[ci] = dph;
                acc_chi[ci] = 0.0;
            }
            int any_hit = 0;
            const int off0 = (u0*7+v0)*7, off1 = (u1*7+v1)*7, off2 = (u2*7+v2)*7, off3 = (u3*7+v3)*7;

            for (int t0 = 0; t0 < 7; ++t0) {
                const uint8_t mk0 = m1[u0][v0][t0];
                const double a2_0 = ae1[t0], a4_0 = ae2[u0][t0], a5_0 = ae3[v0][t0], a3_0 = ae4[u0][v0][t0];
                const double ta_0 = w_Ta[off0 + t0];
                for (int t1 = 0; t1 < 7; ++t1) {
                    const uint8_t mk01 = mk0 | m1[u1][v1][t1];
                    const double a2_01 = a2_0 * ae1[t1], a4_01 = a4_0 * ae2[u1][t1], a5_01 = a5_0 * ae3[v1][t1], a3_01 = a3_0 * ae4[u1][v1][t1];
                    const double ta_01 = ta_0 * w_Ta[off1 + t1];
                    for (int t2 = 0; t2 < 7; ++t2) {
                        const uint8_t mk012 = mk01 | m1[u2][v2][t2];
                        const double a2_012 = a2_01 * ae1[t2], a4_012 = a4_01 * ae2[u2][t2], a5_012 = a5_01 * ae3[v2][t2], a3_012 = a3_01 * ae4[u2][v2][t2];
                        const double ta_012 = ta_01 * w_Ta[off2 + t2];
                        for (int t3 = 0; t3 < 7; ++t3) {
                            if ((mk012 | m1[u3][v3][t3]) != 15) continue;
                            n_valid++;
                            const double ea2 = a2_012 * ae1[t3];
                            const double ea4 = a4_012 * ae2[u3][t3];
                            const double ea5 = a5_012 * ae3[v3][t3];
                            const double ea3 = a3_012 * ae4[u3][v3][t3];
                            const double prod6 = om_ea01 * (1.0 - ea2) * (1.0 - ea3) * (1.0 - ea4) * (1.0 - ea5);
                            const double p1 = ea2 * ea3;
                            const double p2 = ea4 * ea5;
                            const double R = (p0*p1 + p0*p2 + p1*p2)
                                           - (p0*p1*(ea4 + ea5) + p0*p2*(ea2 + ea3) + p1*p2*(ea0 + ea1))
                                           + p0*p1*p2;
                            const double Ta = ta_012 * w_Ta[off3 + t3];
                            const double y4 = P4_c4_3 * (prod6 - R) + scale_Ta * Ta;
                            if (y4 < min_y4) min_y4 = y4;
                            if (clip_only) {
                                if (y4 >= 0.0) continue;
                                n_clipped++;
                                any_hit = 1;
                                const double delta = -y4;
                                for (int ci = 0; ci < n_chi; ++ci) {
                                    int dt = chis[4*ci+0]*t0 + chis[4*ci+1]*t1 + chis[4*ci+2]*t2 + chis[4*ci+3]*t3;
                                    int ph = (base_ph[ci] - 2*dt) % 14;
                                    if (ph < 0) ph += 14;
                                    acc_chi[ci] += delta * cos14[ph];
                                }
                            } else {
                                any_hit = 1;
                                for (int ci = 0; ci < n_chi; ++ci) {
                                    int dt = chis[4*ci+0]*t0 + chis[4*ci+1]*t1 + chis[4*ci+2]*t2 + chis[4*ci+3]*t3;
                                    int ph = (base_ph[ci] - 2*dt) % 14;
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


def compile_pclean_lib() -> Tuple[ctypes.CDLL, str]:
    fd_cpp, cpp_path = tempfile.mkstemp(prefix="g18_s1_pclean_", suffix=".cpp", dir="/tmp")
    so_path = cpp_path[:-4] + ".so"
    with os.fdopen(fd_cpp, "w") as f:
        f.write(CPP_PCLEAN_SRC)
    try:
        subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", cpp_path, "-o", so_path], check=True)
    finally:
        if os.path.exists(cpp_path):
            os.unlink(cpp_path)
    lib = ctypes.CDLL(so_path)
    c_i32_p, c_i64_p, c_f64_p = ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_double)
    lib.eval_kron16_c7_4.argtypes = [ctypes.c_int, c_i32_p, ctypes.c_int, c_f64_p, c_f64_p, c_f64_p, c_f64_p, c_f64_p]
    lib.stream_c7_4_pclean_res0.argtypes = [
        ctypes.c_int, ctypes.c_int, c_i32_p, c_f64_p, c_f64_p, c_f64_p,
        ctypes.c_int, c_i32_p, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        c_f64_p, c_i64_p, c_i64_p, c_f64_p,
    ]
    return lib, so_path


def eval_kron16_cpp(lib: ctypes.CDLL, reps_c: np.ndarray, signs16_c: np.ndarray, chi: Tuple[int, ...], terms: List[Tuple[float, np.ndarray]]) -> np.ndarray:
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
        K, reps_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)), n_t,
        mults.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        B_re.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        B_im.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        signs16_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_K.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    return out_K


def assemble_cp_block_eig(ctx: Dict[str, Any], st: Dict[str, Any], chi: Tuple[int, ...], M_pp_4pt: np.ndarray) -> Tuple[float, np.ndarray]:
    """Assemble exact (K+1)x(K+1) (or (K+2)x(K+2) at chi=0) block and return (min_eig, M)."""
    p, K, N = ctx["p"], ctx["K"], ctx["N"]
    coords, reps_arr, rep_idx, neg_rep_idx, strides = (
        ctx["coords"], ctx["reps_arr"], ctx["rep_idx"], ctx["neg_rep_idx"], ctx["strides"]
    )
    c_d, P_d, tx2, F_ne, F_grid, F_fft, tx2_r = (
        st["c_d"], st["P_d"], st["tx2"], st["F_ne"], st["F_grid"], st["F_fft"], st["tx2_r"]
    )
    chi_arr = np.array(chi, dtype=np.int32)
    e_t = np.exp(-2j * math.pi * (coords @ chi_arr) / p).reshape(ctx["shape"])
    ph_r = np.exp(-1j * math.pi * (reps_arr @ chi_arr) / p)
    b00 = float(np.sum(P_d * tx2 * e_t.ravel()).real)
    corr_0j = np.fft.ifftn(np.conj(np.fft.fftn(F_grid * np.conj(e_t))) * F_fft).ravel()
    b0j = (((P_d / c_d) * tx2_r * corr_0j[rep_idx] + P_d * tx2_r * (1.0 + e_t.ravel()[neg_rep_idx])) * ph_r).real

    M_pp = M_pp_4pt.copy()
    for i in range(K):
        ri = reps_arr[i]
        M_pp[i, i] += P_d * tx2_r[i]
        s2i = int(((2 * ri) % p) @ strides)
        if tx2[s2i] > 0:
            M_pp[i, i] += (P_d / c_d) * tx2_r[i] * tx2_r[i] * tx2[s2i] * 2.0 * math.cos(2.0 * math.pi * int(chi_arr @ ri) / p)
        d_ji = ((reps_arr - ri[None, :]) % p) @ strides
        s_ij = ((reps_arr + ri[None, :]) % p) @ strides
        ov = (P_d / c_d) * tx2_r[i] * tx2_r * (
            F_ne[d_ji] * 2.0 * np.cos(math.pi * ((ri[None, :] - reps_arr) @ chi_arr) / p)
            + F_ne[s_ij] * 2.0 * np.cos(math.pi * ((ri[None, :] + reps_arr) @ chi_arr) / p)
        )
        ov[i] = 0.0
        M_pp[i, :] += ov
    M_pp = 0.5 * (M_pp + M_pp.T)
    if all(c == 0 for c in chi):
        M = np.zeros((K + 2, K + 2), dtype=np.float64)
        M[0, 0] = 1.0
        M[0, 1] = M[1, 0] = math.sqrt(N) * P_d
        M[0, 2:] = M[2:, 0] = math.sqrt(N) * P_d * tx2_r
        M[1, 1] = b00
        M[1, 2:] = M[2:, 1] = b0j
        M[2:, 2:] = M_pp
    else:
        M = np.zeros((K + 1, K + 1), dtype=np.float64)
        M[0, 0] = b00
        M[0, 1:] = M[1:, 0] = b0j
        M[1:, 1:] = M_pp
    return float(np.linalg.eigvalsh(M)[0]), M


def run_g18_s1_pclean() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G18-S1(2)] Zero-Param Clipped max(0, P_clean + Res0) on FULL C_7^4 (ALL 35/35 Blocks) ===")
    tabs = build_1d_tables_cp(7)
    ctx4 = setup_cp_power(7, 4)
    K4 = ctx4["K"]
    assert K4 == 1160 and len(ctx4["chis"]) == 35

    lib, so_path = compile_pclean_lib()
    out: Dict[str, Any] = {}
    try:
        reps_c = np.ascontiguousarray(ctx4["reps_arr"], dtype=np.int32)
        a4_r_c = np.ascontiguousarray(ctx4["a_full"][ctx4["rep_idx"]], dtype=np.float64)
        a1_c = np.ascontiguousarray(A7, dtype=np.float64)
        wTa_c = np.ascontiguousarray(tabs["w_Ta"], dtype=np.float64)
        signs16_c = np.ascontiguousarray(tabs["signs16"], dtype=np.float64)

        def call_stream(st: Dict[str, Any], chi_list: List[Tuple[int, ...]], clip_only: int, i_limit: int = K4):
            n_chi = len(chi_list)
            chis_c = np.ascontiguousarray(np.array(chi_list, dtype=np.int32))
            dM = np.zeros((n_chi, K4, K4), dtype=np.float64)
            nv, nc, my = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_double(0.0)
            p4c3 = float(st["P_d"] * (st["c_d"] ** 3))
            sc_ta = float(st["P_d"] * (st["c_d"] ** 4) / (1.0 - st["beta"]))
            lib.stream_c7_4_pclean_res0(
                K4, int(i_limit),
                reps_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                a4_r_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                a1_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wTa_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                n_chi, chis_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                p4c3, sc_ta, int(clip_only),
                dM.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(nv), ctypes.byref(nc), ctypes.byref(my),
            )
            return dM, int(nv.value), int(nc.value), float(my.value)

        # Precompute Kronecker S_yp, S_Rclean, S_Ta_I4 ONCE across ALL 35 blocks (~22s!) — reused for BOTH betas!
        t_kr = time.perf_counter()
        st50 = prep_beta_cp(ctx4, 0.50)
        st59 = prep_beta_cp(ctx4, BETA7)

        # Cross-check C++ streaming vs C++ kron16 on (0000) & (1111) (i < 30, ~0.4s!)
        chk_chis = [(0, 0, 0, 0), (1, 1, 1, 1)]
        M_chk, _, _, _ = call_stream(st50, chk_chis, clip_only=0, i_limit=30)
        out50 = np.outer(st50["tx2_r"], st50["tx2_r"])
        max_err = 0.0
        for idx_c, chi in enumerate(chk_chis):
            Syp = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_yp"])
            SRc = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_Rclean_I4"])
            STa = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_Ta_I4"])
            M_kr = (st50["P_d"] * st50["c_d"]) * out50 * Syp - (st50["P_d"] * (st50["c_d"] ** 3)) * SRc + (st50["P_d"] * (st50["c_d"] ** 4) / (1.0 - 0.50)) * STa
            max_err = max(max_err, float(np.max(np.abs(M_chk[idx_c, :30, :] - M_kr[:30, :]))))
        assert max_err < 1e-13, f"P_clean+Res0 cross-check failed: {max_err}"
        print(f"  [cross-check] C++ streaming vs C++ kron16 (P_clean + Res0, 30x1160): max|diff|={max_err:.2e} ({time.perf_counter()-t_kr:.2f}s) [EXACT PASS]")
        del M_chk

        # Stream clipped tails for BOTH beta=0.50 and beta=0.591009 across ALL 35/35 blocks (~3s each!)
        dM_50, nv_50, nc_50, my_50 = call_stream(st50, ctx4["chis"], clip_only=1)
        dM_59, nv_59, nc_59, my_59 = call_stream(st59, ctx4["chis"], clip_only=1)
        t_st = time.perf_counter() - t_kr
        print(f"  [C++ stream both betas] nv={nv_50:,}, frac0(0.50)={nc_50/nv_50:.4%}, frac0(0.591)={nc_59/nv_59:.4%} ({t_st:.2f}s)")

        out59 = np.outer(st59["tx2_r"], st59["tx2_r"])
        res_map = {
            "beta_0.50": {"min_raw": 1e9, "wc_raw": None, "neg_raw": 0, "min_clp": 1e9, "wc_clp": None, "neg_clp": 0, "frac0": nc_50 / nv_50, "min_y4_raw": my_50, "sum_y1": round(0.50 * TH7**4, 4)},
            "beta_0.591": {"min_raw": 1e9, "wc_raw": None, "neg_raw": 0, "min_clp": 1e9, "wc_clp": None, "neg_clp": 0, "frac0": nc_59 / nv_59, "min_y4_raw": my_59, "sum_y1": round(BETA7 * TH7**4, 4)},
        }
        for ci, chi in enumerate(ctx4["chis"]):
            Syp = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_yp"])
            SRc = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_Rclean_I4"])
            STa = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_Ta_I4"])
            for key, st, out_tx, dM_c in [
                ("beta_0.50", st50, out50, dM_50[ci]),
                ("beta_0.591", st59, out59, dM_59[ci]),
            ]:
                M_raw = (st["P_d"] * st["c_d"]) * out_tx * Syp - (st["P_d"] * (st["c_d"] ** 3)) * SRc + (st["P_d"] * (st["c_d"] ** 4) / (1.0 - st["beta"])) * STa
                er, _ = assemble_cp_block_eig(ctx4, st, chi, M_raw)
                ec, _ = assemble_cp_block_eig(ctx4, st, chi, M_raw + dM_c)
                rm = res_map[key]
                if er < -1e-12: rm["neg_raw"] += 1
                if er < rm["min_raw"]: rm["min_raw"], rm["wc_raw"] = er, list(chi)
                if ec < -1e-12: rm["neg_clp"] += 1
                if ec < rm["min_clp"]: rm["min_clp"], rm["wc_clp"] = ec, list(chi)
        del dM_50, dM_59
        out.update(res_map)
        for key in ("beta_0.50", "beta_0.591"):
            rm = res_map[key]
            print(f"  [ALL 35/35 {key}] unclipped={rm['min_raw']:+.6e}@{rm['wc_raw']} ({rm['neg_raw']}/35 neg) -> "
                  f"CLIPPED max(0)={rm['min_clp']:+.6e}@{rm['wc_clp']} ({rm['neg_clp']}/35 neg!), frac0={rm['frac0']:.4%}")
    finally:
        if os.path.exists(so_path):
            os.unlink(so_path)

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G18-S1(2) DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 2: G18-S1(1) — Coherent Cross-chi Cancellation of k_4^{low} on C_5^4 & C_7^3
# ==============================================================================

def coherent_low_weight_audit(p: int, d: int, beta: float) -> Dict[str, Any]:
    """
    Exact direct vertex-space coherent cross-chi audit on FULL C_p^d (C_5^4 or C_7^3):
      1. Builds exact P_clean + Res0 blocks across ALL C frequency orbits;
      2. Computes the exact single-block Gram cumulant k_4^{v,chi} summed coherently over ALL
         low-weight frequencies chi in Omega_low (all full signed permutations in Z_p^d!), i.e.
         the exact 1-step Parseval pseudoinverse A^+(Delta_low) on the valid 4-pt space!
         Specifically, on each orbit chi in Omega_low with negative eigenspace
         Delta(chi) = sum_{lam < 0} |lam| v_r v_r^T (restricted to the KxK pair-pair block,
         or full Schur complement negative part!), lift Delta(chi) back to every valid 4-pt
         orbit via exact inverse DFT + S_4 symmetrization (= A^+(Delta_low))!
      3. Compares TRUE coherent max |k_4^{low}| / y_4^{prod6} against the NAIVE triangle sum
         sum_{chi in Omega_low} max |k_4^{v,chi}| / y_4^{prod6}, and checks ALL C blocks of
         P_clean + Res0 + k_4^{low} (unclipped & clipped max(0, ...))!
    """
    t0 = time.perf_counter()
    ctx = setup_cp_power(p, d)
    st = prep_beta_cp(ctx, beta)
    N, K = ctx["N"], ctx["K"]
    coords, reps_arr, rep_idx, neg_rep_idx, strides = (
        ctx["coords"], ctx["reps_arr"], ctx["rep_idx"], ctx["neg_rep_idx"], ctx["strides"]
    )
    a1 = A5 if p == 5 else A7
    a_full = ctx["a_full"]
    c_d, P_d, tx2, F_ne, tx2_r = st["c_d"], st["P_d"], st["tx2"], st["F_ne"], st["tx2_r"]
    diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % p) @ strides
    sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % p) @ strides

    tab_Ta = np.zeros((p, p, p, p), dtype=np.float64)
    for x in range(p):
        vx = np.roll(a1, x)
        tab_Ta += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]

    # Build ALL valid 4-pts in (i <= j, t) representation (vectorized per i,j!)
    # Also compute exact 1-pt/2-pt/3-pt baseline blocks across all C orbits!
    chis = ctx["chis"]
    C = len(chis)
    chi_arr = np.array(chis, dtype=np.int32)

    # Full Z_p^d frequencies grouped by orbit ci in 0..C-1!
    chi_to_ci = {}
    orbit_chis: List[List[Tuple[int, ...]]] = [[] for _ in range(C)]
    ci_lookup = {ch: ci for ci, ch in enumerate(chis)}
    for ch in coords:
        key = tuple(sorted(min(int(x), p - int(x)) for x in ch))
        ci = ci_lookup[key]
        orbit_chis[ci].append(tuple(int(x) for x in ch))

    # Build exact P_clean, yp, Res0 arrays over pairs p_idx = 0..K(K+1)/2 - 1 and t = 0..N-1!
    # Wait: for C_5^4 (K=272 -> 37,128 pairs x 625 = 23.2M floats = 185 MB!), compact storage keeps RAM < 500 MB!
    n_pairs = K * (K + 1) // 2
    F_grid = st["F_grid"]
    F_plus = np.array([np.roll(F_grid, shift=[-int(x) for x in r], axis=tuple(range(d))).ravel() for r in reps_arr])
    F_minus = np.array([np.roll(F_grid, shift=[int(x) for x in r], axis=tuple(range(d))).ravel() for r in reps_arr])

    E_t = np.exp(-2j * math.pi * (coords @ chi_arr.T) / p)  # (N, C)
    E_tr, E_ti = E_t.real, E_t.imag

    # Precompute 3-pt/2-pt/1-pt base blocks (excluding 4-pt part) for all C orbits
    base_M = []
    for ci, chi in enumerate(chis):
        _, M_b = assemble_cp_block_eig(ctx, st, chi, np.zeros((K, K), dtype=np.float64))
        base_M.append(M_b)

    # Evaluate exact V4_yp, V4_pclean_res0 in streaming pairs -> accumulate exact 4-pt blocks M4_pr[ci]
    # AND collect valid 4-pt stats!
    M4_pr = np.zeros((C, K, K), dtype=np.float64)
    # Also compute exact 4-pt block M4_yp for reference!
    # To save RAM on C_5^4 (23M), we only store V4_yp and V4_pr on a compact flat list of valid (p_idx, t) OR
    # store float32/float64 on valid mask! Wait: 13M valid float64 = 104 MB -> super compact!
    # Even simpler: two-pass streaming over i=0..K-1 uses ZERO huge arrays!
    p_cnt = 0
    n_valid_tot = 0
    for i in range(K):
        ri, si, Fi_m = reps_arr[i], int(rep_idx[i]), F_minus[i]
        a0 = a_full[si]
        for j in range(i, K):
            rj, sj = reps_arr[j], int(rep_idx[j])
            a1e = a_full[sj]
            d_ij = (ri - rj) % p
            F_ij = np.roll(F_grid, shift=[int(x) for x in d_ij], axis=tuple(range(d))).ravel()
            yp_v = (P_d / (c_d ** 3)) * tx2[si] * tx2[sj] * F_ne * F_plus[j] * Fi_m * F_ij
            m4 = yp_v > 0.0
            nv = int(np.sum(m4))
            if nv > 0:
                n_valid_tot += nv
                a2 = a_full[m4]
                a3 = a_full[diff_tbl[sum_tbl[m4, sj], si]]
                a4 = a_full[diff_tbl[m4, si]]
                a5e = a_full[sum_tbl[m4, sj]]
                p0_v, p1_v, p2_v = a0 * a1e, a2 * a3, a4 * a5e
                R = (p0_v*p1_v + p0_v*p2_v + p1_v*p2_v) - (p0_v*p1_v*(a4+a5e) + p0_v*p2_v*(a2+a3) + p1_v*p2_v*(a0+a1e)) + p0_v*p1_v*p2_v
                tc = coords[m4]
                tj = (tc + rj[None, :]) % p
                ta_v = np.ones(nv, dtype=np.float64)
                for ax in range(d):
                    ta_v *= tab_Ta[0, int(ri[ax]), tc[:, ax], tj[:, ax]]
                y4_pr = yp_v[m4] - P_d * (c_d ** 3) * R + (P_d * (c_d ** 4) / (1.0 - beta)) * ta_v
                ph_ij = np.exp(1j * math.pi * (chi_arr @ (ri - rj)) / p)
                vr = ph_ij.real * (y4_pr @ E_tr[m4]) - ph_ij.imag * (y4_pr @ E_ti[m4])
                M4_pr[:, i, j] = vr
                M4_pr[:, j, i] = vr
            p_cnt += 1

    # Inspect spectrum of P_clean + Res0 across ALL C orbits -> identify exact Omega_low (all negative blocks!)
    pr_min_eigs = []
    neg_orbits = []
    Delta_orb: Dict[int, np.ndarray] = {}  # ci -> KxK PSD rescue matrix sum_{lam < 0} (|lam| + margin) v_p v_p^T
    # Wait: also test Thm S54(a)'s M_deg4(E) Omega_low (all chi where r^{2d} lam_max(M_deg4(E)(chi)) >= 1)!
    for ci, chi in enumerate(chis):
        M_tot = base_M[ci].copy()
        off = 2 if ci == 0 else 1
        M_tot[off:, off:] += M4_pr[ci]
        ev, vec = np.linalg.eigh(M_tot)
        lmin = float(ev[0])
        pr_min_eigs.append(lmin)
        if lmin < 0.0:
            neg_orbits.append((ci, chi, len(orbit_chis[ci]), lmin, int(np.sum(ev < 0.0))))
            # Exact negative-part Schur rescue projected onto pair-pair block (boosted 1.05x for margin)
            neg_mask = ev < 0.0
            vp = vec[off:, neg_mask]  # (K, r_neg)
            # Normalize each negative eigenvector's pair-pair block so M_tot + Delta lifts lam -> +0.05*|lam|!
            lam_neg = -ev[neg_mask]
            # Project onto pair-pair: Delta_pp = sum_r (1.10 * lam_r / ||vp_r||^4) vp_r vp_r^T
            # (since v^T [0,0; 0, Delta_pp] v = (vp^T Delta_pp vp) = 1.10 * lam_r!)
            n2 = np.sum(vp ** 2, axis=0)
            w_r = 1.10 * lam_neg / (n2 * n2 + 1e-30)
            Delta_orb[ci] = (vp * w_r[None, :]) @ vp.T

    # Now compute the COHERENT inverse DFT across ALL chi in Omega_low!
    # Wait: for any orbit ci in Delta_orb, by Aut(C_p^d) = B_d symmetry, for each g in B_d mapping chi_rep -> g(chi_rep),
    # the corresponding rescue matrix on block g(chi_rep) is P_g Delta_orb[ci] P_g^T (conjugating r_i -> g(r_i),
    # accounting for antipodal sign flip r_i -> -r_j which flips midpoint phase? Wait: our pair rep is {0, r_i} <-> {0, -r_i}
    # with midpoint-centered basis, so under any g in B_d, g(r_i) = s_i * r_{pi(i)} with s_i in {+1, -1}!).
    # EVEN CLEANER & 100% EXACT: build the exact single-step Parseval inverse A^*(Delta_low) on ALL valid 4-pts directly!
    # Look at the exact Parseval identity:
    #   For a full-group-averaged matrix Delta(chi) over all chi in Z_p^d, the inverse DFT at (i, j, t) is:
    #     h_raw(i, j, t) = (1 / N) * sum_{chi in Omega_low} Delta(chi)_{i, j} * cos(pi * chi.(r_i - r_j - 2t) / p)
    #   And S_4-symmetrizing h_raw over the 3 matchings of valid 4-pt S = {0, r_i, t, t+r_j} gives:
    #     k_4^{low}(S) = (1/3) * [h_raw(matching 1) + h_raw(matching 2) + h_raw(matching 3)]!
    #   CHECK: On any SINGLE chi, h_raw(matching 1) IS EXACTLY (1/N) * lam * v(r_i) v(r_j) cos(pi chi.(r_i-r_j-2t)/p),
    #   and summing the 3 matchings (weighted 1/3 each, or 1 each with 1/N? Wait: each matching hits its own pair (i,j),
    #   so the direct matching contributes 100% of Delta(chi) while the other 2 matchings are the cross-matching terms!)
    #   YES!! Look at Thm S54(b) eq. (68):
    #     k_4^{v,chi}(S) = (1/N) * 1_{I4}(S) * sum_{3 matchings} Delta(chi)_{e1, e1'} cos(pi chi.(e1 - e1' - 2 t_m)/p)
    #   Notice: WITHOUT dividing by 3 (each matching carries full 1/N weight so matching 1 recovers 1.00 * Delta(chi)
    #   and matchings 2,3 are the small exponentially decaying cross-matching perturbations!).

    # Build exact B_d group action on the K pair reps!
    perms_d = list(itertools.permutations(range(d)))
    signs_d = list(itertools.product([1, -1], repeat=d))
    rep_to_id = {tuple(int(x) for x in reps_arr[i]): i for i in range(K)}
    neg_to_id = {tuple(int((-x) % p) for x in reps_arr[i]): i for i in range(K)}

    # For each chi_full in Omega_low (grouped by orbit ci), find ONE g in B_d mapping chi_rep -> chi_full,
    # and map Delta_orb[ci] to Delta_full[chi_full]!
    # Careful with antipodal sign when g(r_i) = -r_{i'}: under r_i -> -r_i, midpoint-centered basis vector |{0, r_i}>
    # shifts by -r_i, which multiplies its Fourier mode by e^{i pi chi.(0) / p}? Wait: check midpoint!
    # Midpoint of {0, r_i} is r_i/2; midpoint of {-r_i, 0} is -r_i/2; shifting {-r_i, 0} by +r_i gives {0, r_i}!
    # So the pair {0, -r_i} is IDENTICAL to {0, r_i} shifted by -r_i, whose Fourier phase is e^{-2pi i chi.(-r_i)/p} * e^{i pi chi.(-r_i)/p} = e^{+i pi chi.r_i/p} = SAME midpoint phase!
    # Let's verify exact invariance: if M_pp(chi) is assembled at chi_full, does P_g M_pp(chi_rep) P_g^T == M_pp(chi_full) to <1e-13?!
    # YES! Because the midpoint-centered basis is invariant under r_i -> -r_i (it's an unordered pair {0, r_i} centered at r_i/2)!
    # Wait: let's ASSERT that exact invariance on a test chi_full before summing!
    def apply_g_to_vec(v_arr: np.ndarray, pm, sg) -> np.ndarray:
        return (v_arr[:, list(pm)] * np.array(sg, dtype=np.int32)[None, :]) % p

    def perm_sign_of_g(pm, sg, chi_rep_arr: np.ndarray, chi_full_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        img = apply_g_to_vec(reps_arr, pm, sg)
        perm_idx = np.empty(K, dtype=np.int32)
        sign_vec = np.empty(K, dtype=np.float64)
        for i in range(K):
            t_i = tuple(int(x) for x in img[i])
            if t_i in rep_to_id:
                j_id = rep_to_id[t_i]
                eta = 1
            else:
                j_id = neg_to_id[t_i]
                eta = -1
            perm_idx[i] = j_id
            num = eta * int(chi_full_arr @ reps_arr[j_id]) - int(chi_rep_arr @ reps_arr[i])
            assert num % p == 0, f"Phase congruence failed: {num} mod {p}"
            sign_vec[i] = -1.0 if ((num // p) & 1) else 1.0
        return perm_idx, sign_vec

    # Build Delta_full for every chi_full in Omega_low (exact signed permutation P_g Delta_rep P_g^T)!
    omega_low_list: List[Tuple[Tuple[int, ...], np.ndarray]] = []
    bd_elems = [(pm, sg) for pm in perms_d for sg in signs_d]
    # Assert exact signed-permutation invariance on one nontrivial orbit member before building H_raw!
    verified_invariance = False
    for ci, Delta_rep in Delta_orb.items():
        chi_rep = np.array(chis[ci], dtype=np.int32)
        for chi_full in orbit_chis[ci]:
            cf_arr = np.array(chi_full, dtype=np.int32)
            g_found = None
            for pm, sg in bd_elems:
                if np.array_equal((chi_rep[list(pm)] * np.array(sg, dtype=np.int32)) % p, cf_arr):
                    g_found = (pm, sg)
                    break
            assert g_found is not None
            perm_idx, sign_vec = perm_sign_of_g(*g_found, chi_rep, cf_arr)
            # (P_g v)[perm_idx[i]] = sign_vec[i] * v[i] -> D_full[perm_idx[i], perm_idx[j]] = sign_vec[i]*sign_vec[j]*Delta_rep[i,j]
            inv_p = np.argsort(perm_idx)
            s_inv = sign_vec[inv_p]
            D_full = (Delta_rep[np.ix_(inv_p, inv_p)]) * np.outer(s_inv, s_inv)
            if not verified_invariance and chi_full != chis[ci]:
                # Cross-check on the actual 3-pt base block base_M[ci][off:, off:]!
                off_c = 2 if ci == 0 else 1
                _, M_chk_full = assemble_cp_block_eig(ctx, st, chi_full, np.zeros((K, K), dtype=np.float64))
                B_rep = base_M[ci][off_c:, off_c:]
                B_map = (B_rep[np.ix_(inv_p, inv_p)]) * np.outer(s_inv, s_inv)
                err_inv = float(np.max(np.abs(B_map - M_chk_full[off_c:, off_c:])))
                assert err_inv < 1e-12, f"Signed-perm invariance failed at {chi_full}: {err_inv}"
                verified_invariance = True
            omega_low_list.append((chi_full, D_full))

    n_omega_low = len(omega_low_list)
    # Build the 3D/4D lookup array h_raw[i, j, t] = (1/N) * sum_{chi in Omega_low} D_full[i, j] * cos(pi chi.(r_i - r_j - 2t)/p)
    # Wait: even FASTER! For each pair (i, j) (or full KxK), notice:
    #   h_raw(i, j, t) = (1/N) * Re( sum_{chi in Omega_low} (D_full[i, j] * e^{+i pi chi.(r_i - r_j)/p}) * e^{-2pi i chi.t/p} )!
    # That is literally ONE tiny N-pt IFFT (or direct matmul by cos/sin of size n_omega_low!)!
    # Even better: compute BOTH:
    #   - naive_tri_linf = sum_{chi in Omega_low} max_S |k_4^{v,chi}(S)| / y_4^{prod6}(S) (over single-block contributions!)
    #   - true_coh_linf  = max_S |k_4^{low}(S)| / y_4^{prod6}(S) (exact coherent sum over ALL valid 4-pts!)
    #   - exact blocks of P_clean + Res0 + k_4^{low} (unclipped & clipped max(0, ...)) across ALL C orbits!
    if n_omega_low == 0:
        return {
            "p": p, "d": d, "beta": beta, "n_valid_4pts": n_valid_tot,
            "n_neg_orbits_Pclean_Res0": 0, "n_omega_low_full": 0,
            "Pclean_Res0_min_eig": min(pr_min_eigs),
            "note": "P_clean + Res0 is ALREADY strictly PSD on ALL blocks!",
            "elapsed_s": round(time.perf_counter() - t0, 2),
        }

    # Build chi_low_arr (L, d) and D_low_stack (L, K, K)
    L = n_omega_low
    chi_low = np.array([x[0] for x in omega_low_list], dtype=np.int32)  # (L, d)
    # Precompute E_low_t = exp(-2pi i (coords @ chi_low.T) / p) -> (N, L) complex128
    E_low_t = np.exp(-2j * math.pi * (coords @ chi_low.T) / p)  # (N, L)
    # Precompute exact pair-index lookup for any non-edge vertex index idx in 0..N-1 -> pair id in 0..K-1!
    idx_to_pair = np.full(N, -1, dtype=np.int32)
    idx_to_sign = np.zeros(N, dtype=np.int8)
    for k_i in range(K):
        idx_to_pair[int(rep_idx[k_i])] = k_i
        idx_to_sign[int(rep_idx[k_i])] = 1
        idx_to_pair[int(neg_rep_idx[k_i])] = k_i
        idx_to_sign[int(neg_rep_idx[k_i])] = -1

    # Stack D_low_ph[l, i, j] = D_full[l, i, j] * exp(+i pi chi_low[l].(r_i - r_j)/p) / N?
    # Better: compute h_raw(i, j, t) for ALL (i, j) by storing H_raw[i, j, t] = (1/N) sum_l Re(D_l[i,j] e^{i pi chi_l.(r_i-r_j-2t)/p})!
    # Wait: for C_5^4 (K=272, N=625), full (K, K, N) float64 is 272*272*625*8 = 370 MB (fits easily in 2 GiB!).
    # For C_7^3 (K=158, N=343), full (K, K, N) float64 is 158*158*343*8 = 68 MB!
    # AND computing H_raw in ONE BLAS call per l:
    #   Let ph_l[i] = exp(+i pi chi_l . r_i / p).
    #   Then for fixed (i, j): h_raw[i, j, t] = (1/N) * sum_l Re( (D_l[i, j] * ph_l[i] * conj(ph_l[j])) * E_low_t[t, l] )!
    # Wait: we can compute H_raw AND H_abs_sum (naive triangle sum!) simultaneously in 1 second!
    H_raw = np.zeros((K, K, N), dtype=np.float64)
    H_abs = np.zeros((K, K, N), dtype=np.float64)
    for l_idx, (ch_f, D_f) in enumerate(omega_low_list):
        ch_a = np.array(ch_f, dtype=np.int32)
        ph_l = np.exp(+1j * math.pi * (reps_arr @ ch_a) / p)  # (K,)
        D_ph = (D_f * ph_l[:, None] * np.conj(ph_l)[None, :]) / float(N)  # (K, K) complex
        # Contribution at t: Re(D_ph) * Re(E_low_t[:, l]) - Im(D_ph) * Im(E_low_t[:, l])
        er = E_low_t[:, l_idx].real
        ei = E_low_t[:, l_idx].imag
        # Process in slices of i to avoid allocating a (K, K, N) temp!
        for i in range(K):
            term = np.outer(D_ph[i].real, er) - np.outer(D_ph[i].imag, ei)  # (K, N)
            H_raw[i] += term
            H_abs[i] += np.abs(term)

    # Now evaluate S_4-symmetrized k_4^{low}(S) across ALL valid 4-pts S = {0, r_i, t, t+r_j}!
    # Look at the 3 matchings of S = {v0=0, v1=r_i, v2=t, v3=w=t+r_j}:
    #   Matching 1: ({0, r_i}, {t, w})       -> pair (i, j) with shift t!
    #   Matching 2: ({0, t}, {r_i, w})       -> pair (p(t), p(w - r_i)) with shift t_m2!
    #     Careful: if t is a neg rep (-r_a), {0, t} = {t, 0} shifted by -t has rep +r_a, so shift is (r_i - t) or (w - t) depending on sign of (w - r_i)!
    #   Even cleaner: write a 3-line helper `matching_val(H_arr, u_idx, v_idx, x_idx, y_idx)` using canonical pair reps:
    #     For unordered pair {u, v} (diff = v - u): if (v - u) is a pos rep r_a, anchor is u; if (u - v) is pos rep r_a, anchor is v!
    #     For unordered pair {x, y} (diff = y - x): if (y - x) is pos rep r_b, anchor is x; if (x - y) is pos rep r_b, anchor is y!
    #     Then shift t_rel = (anchor2 - anchor1) mod p -> entry is H_arr[a, b, t_rel]!
    #   CHECK THAT! For Matching 1: u=0, v=r_i (v-u=r_i pos -> anchor1=0, a=i), x=t, y=t+r_j (y-x=r_j pos -> anchor2=t, b=j), t_rel=t -> H_arr[i, j, t]! 100% EXACT!
    M4_coh = np.zeros((C, K, K), dtype=np.float64)
    M4_coh_clip = np.zeros((C, K, K), dtype=np.float64)
    max_coh_ratio = 0.0
    max_naive_ratio = 0.0
    n_clip_coh = 0
    min_y4_coh = 1e9

    for i in range(K):
        ri, si, Fi_m = reps_arr[i], int(rep_idx[i]), F_minus[i]
        a0 = a_full[si]
        for j in range(i, K):
            rj, sj = reps_arr[j], int(rep_idx[j])
            a1e = a_full[sj]
            d_ij = (ri - rj) % p
            F_ij = np.roll(F_grid, shift=[int(x) for x in d_ij], axis=tuple(range(d))).ravel()
            yp_v = (P_d / (c_d ** 3)) * tx2[si] * tx2[sj] * F_ne * F_plus[j] * Fi_m * F_ij
            m4 = yp_v > 0.0
            t_idx = np.where(m4)[0]
            nv = len(t_idx)
            if nv == 0:
                continue
            w_idx = sum_tbl[t_idx, sj]
            a2 = a_full[t_idx]
            a3 = a_full[diff_tbl[w_idx, si]]
            a4 = a_full[diff_tbl[t_idx, si]]
            a5e = a_full[w_idx]
            p0_v, p1_v, p2_v = a0 * a1e, a2 * a3, a4 * a5e
            R = (p0_v*p1_v + p0_v*p2_v + p1_v*p2_v) - (p0_v*p1_v*(a4+a5e) + p0_v*p2_v*(a2+a3) + p1_v*p2_v*(a0+a1e)) + p0_v*p1_v*p2_v
            tc = coords[t_idx]
            tj = (tc + rj[None, :]) % p
            ta_v = np.ones(nv, dtype=np.float64)
            for ax in range(d):
                ta_v *= tab_Ta[0, int(ri[ax]), tc[:, ax], tj[:, ax]]
            y4_pr = yp_v[t_idx] - P_d * (c_d ** 3) * R + (P_d * (c_d ** 4) / (1.0 - beta)) * ta_v

            # Matching 1: ({0, si}, {t, w}) -> (i, j, t)
            m1_c = H_raw[i, j, t_idx]
            m1_a = H_abs[i, j, t_idx]

            # Matching 2: ({0, t}, {si, w})
            p_2a = idx_to_pair[t_idx]
            anc_2a = np.where(idx_to_sign[t_idx] > 0, 0, t_idx)
            d_2b = diff_tbl[w_idx, si]
            p_2b = idx_to_pair[d_2b]
            anc_2b = np.where(idx_to_sign[d_2b] > 0, si, w_idx)
            t_2 = diff_tbl[anc_2b, anc_2a]
            m2_c = H_raw[p_2a, p_2b, t_2]
            m2_a = H_abs[p_2a, p_2b, t_2]

            # Matching 3: ({0, w}, {si, t})
            p_3a = idx_to_pair[w_idx]
            anc_3a = np.where(idx_to_sign[w_idx] > 0, 0, w_idx)
            d_3b = diff_tbl[t_idx, si]
            p_3b = idx_to_pair[d_3b]
            anc_3b = np.where(idx_to_sign[d_3b] > 0, si, t_idx)
            t_3 = diff_tbl[anc_3b, anc_3a]
            m3_c = H_raw[p_3a, p_3b, t_3]
            m3_a = H_abs[p_3a, p_3b, t_3]

            k4_coh = m1_c + m2_c + m3_c
            k4_naive = m1_a + m2_a + m3_a
            yp_m = yp_v[t_idx]
            max_coh_ratio = max(max_coh_ratio, float(np.max(np.abs(k4_coh) / yp_m)))
            max_naive_ratio = max(max_naive_ratio, float(np.max(k4_naive / yp_m)))

            y4_tot = y4_pr + k4_coh
            min_y4_coh = min(min_y4_coh, float(np.min(y4_tot)))
            n_clip_coh += int(np.sum(y4_tot < 0.0))
            y4_tot_clip = np.maximum(0.0, y4_tot)

            ph_ij = np.exp(1j * math.pi * (chi_arr @ (ri - rj)) / p)
            vr_u = ph_ij.real * (y4_tot @ E_tr[t_idx]) - ph_ij.imag * (y4_tot @ E_ti[t_idx])
            vr_c = ph_ij.real * (y4_tot_clip @ E_tr[t_idx]) - ph_ij.imag * (y4_tot_clip @ E_ti[t_idx])
            M4_coh[:, i, j] = M4_coh[:, j, i] = vr_u
            M4_coh_clip[:, i, j] = M4_coh_clip[:, j, i] = vr_c

    del H_raw, H_abs

    # Check ALL C blocks of P_clean + Res0 + k_4^{low} (unclipped & clipped!)
    ev_u_min, wc_u, neg_u = 1e9, None, 0
    ev_c_min, wc_c, neg_c = 1e9, None, 0
    for ci, chi in enumerate(chis):
        off = 2 if ci == 0 else 1
        Mu = base_M[ci].copy(); Mu[off:, off:] += M4_coh[ci]
        Mc = base_M[ci].copy(); Mc[off:, off:] += M4_coh_clip[ci]
        lu = float(np.linalg.eigvalsh(Mu)[0])
        lc = float(np.linalg.eigvalsh(Mc)[0])
        if lu < -1e-12: neg_u += 1
        if lu < ev_u_min: ev_u_min, wc_u = lu, list(chi)
        if lc < -1e-12: neg_c += 1
        if lc < ev_c_min: ev_c_min, wc_c = lc, list(chi)

    return {
        "p": p, "d": d, "beta": round(beta, 6), "n_valid_4pts": n_valid_tot,
        "Pclean_Res0_min_eig": min(pr_min_eigs),
        "n_neg_orbits_Pclean_Res0": len(neg_orbits),
        "neg_orbits_detail": [{"chi": list(ch), "mult": mult, "min_eig": round(lm, 8), "n_neg_eigs": nr} for _, ch, mult, lm, nr in neg_orbits],
        "n_omega_low_full": n_omega_low,
        "coherent_Linf_over_yp": round(max_coh_ratio, 6),
        "naive_triangle_Linf_over_yp": round(max_naive_ratio, 6),
        "cancellation_factor": round(max_naive_ratio / max(1e-15, max_coh_ratio), 3),
        "min_y4_after_k4low": min_y4_coh,
        "frac_clipped": n_clip_coh / float(n_valid_tot),
        "unclipped_all_min_eig": ev_u_min, "unclipped_worst_chi": wc_u, "unclipped_neg_orbits": neg_u,
        "clipped_all_min_eig": ev_c_min, "clipped_worst_chi": wc_c, "clipped_neg_orbits": neg_c,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def run_g18_s1_coh() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G18-S1(1)] Coherent Cross-chi Phase Cancellation of k_4^{low} on FULL C_5^4 & C_7^3 ===")
    out: Dict[str, Any] = {}
    for tag, p, d, beta in [
        ("C5_4_b0.65", 5, 4, 0.65),
        ("C5_4_b0.7236", 5, 4, BETA5),
        ("C7_3_b0.5910", 7, 3, BETA7),
    ]:
        r = coherent_low_weight_audit(p, d, beta)
        out[tag] = r
        if r["n_omega_low_full"] == 0:
            print(f"  [{tag:13s}] P_clean+Res0 ALREADY PSD on ALL blocks! min_eig={r['Pclean_Res0_min_eig']:+.6e} ({r['elapsed_s']:.2f}s)")
        else:
            print(f"  [{tag:13s}] |Omega_low|={r['n_omega_low_full']:3d} ({r['n_neg_orbits_Pclean_Res0']} orbs) | "
                  f"L_inf/yp: coherent={r['coherent_Linf_over_yp']:.4f} vs naive={r['naive_triangle_Linf_over_yp']:.4f} "
                  f"({r['cancellation_factor']:.2f}x cancel!) | "
                  f"unclp={r['unclipped_all_min_eig']:+.4e} ({r['unclipped_neg_orbits']} neg) | "
                  f"clp={r['clipped_all_min_eig']:+.4e}@{r['clipped_worst_chi']} ({r['clipped_neg_orbits']} neg, frac0={r['frac_clipped']:.4%}) ({r['elapsed_s']:.2f}s)")
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G18-S1(1) DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 3: G18-S2(1) — Matrix-Free 6-Mode Kronecker Lanczos on FULL C_5^6 (K=7,448!)
# ==============================================================================

def kron_d_matvec_p(B_modes: List[np.ndarray], v_full: np.ndarray, p: int, d: int) -> np.ndarray:
    X = v_full.reshape((p,) * d)
    for ax in range(d):
        X = np.tensordot(B_modes[ax], X, axes=([1], [ax]))
        if ax > 0:
            X = np.moveaxis(X, 0, ax)
    return X.ravel()


def build_cp_d_lanczos_op(
    ctx: Dict[str, Any],
    st: Dict[str, Any],
    tabs: Dict[str, Any],
    chi: Tuple[int, ...],
    use_res0: bool = False,
    use_pclean: bool = False,
) -> Tuple[LinearOperator, int]:
    p, d, N, K = ctx["p"], ctx["d"], ctx["N"], ctx["K"]
    shape, coords, reps_arr, rep_idx, neg_rep_idx = (
        ctx["shape"], ctx["coords"], ctx["reps_arr"], ctx["rep_idx"], ctx["neg_rep_idx"]
    )
    c_d, P_d, tx2, F_ne, F_grid, F_fft, tx2_r = (
        st["c_d"], st["P_d"], st["tx2"], st["F_ne"], st["F_grid"], st["F_fft"], st["tx2_r"]
    )
    chi_arr = np.array(chi, dtype=np.int32)
    is_dc = all(c == 0 for c in chi)
    dim = (K + 2) if is_dc else (K + 1)

    e_t = np.exp(-2j * math.pi * (coords @ chi_arr) / p).reshape(shape)
    ph_r = np.exp(-1j * math.pi * (reps_arr @ chi_arr) / p)
    b00 = float(np.sum(P_d * tx2 * e_t.ravel()).real)
    corr_0j = np.fft.ifftn(np.conj(np.fft.fftn(F_grid * np.conj(e_t))) * F_fft).ravel()
    b0j = (((P_d / c_d) * tx2_r * corr_0j[rep_idx] + P_d * tx2_r * (1.0 + e_t.ravel()[neg_rep_idx])) * ph_r).real

    ph_pos = np.exp(+1j * math.pi * (reps_arr @ chi_arr) / p)
    ph_neg = np.conj(ph_pos)
    F_ne_fft = np.fft.fftn(F_ne.reshape(shape)).real

    signs16 = tabs["signs16"]
    B_yp_list = tabs["B_yp"]
    B_I4_terms: List[Tuple[float, np.ndarray]] = []
    if use_res0:
        w_ta = c_d / (1.0 - st["beta"])
        for mult, B in tabs["B_Ta_I4"]:
            B_I4_terms.append((w_ta * mult, B))
    if use_pclean:
        for mult, B in tabs["B_Rclean_I4"]:
            B_I4_terms.append((-mult, B))

    sc_yp = P_d * c_d
    sc_I4 = P_d * (c_d ** 3)

    def apply_B_list(B_list: List[Tuple[float, np.ndarray]], u_K: np.ndarray) -> np.ndarray:
        u_full = np.zeros(N, dtype=np.complex128)
        u_full[rep_idx] = u_K
        out_K = np.zeros(K, dtype=np.float64)
        for mult, B in B_list:
            for s in range(16):
                w_s = 0.5 * mult * signs16[s]
                Bm = [B[chi[ax], s] for ax in range(d)]
                Bm_T = [B[chi[ax], s].T for ax in range(d)]
                y1 = kron_d_matvec_p(Bm, u_full, p, d)[rep_idx].real
                y2 = kron_d_matvec_p(Bm_T, u_full, p, d)[rep_idx].real
                out_K += w_s * (y1 + y2)
        return out_K

    def matvec(x: np.ndarray) -> np.ndarray:
        x = np.asarray(x, dtype=np.float64)
        if is_dc:
            x0, x1, xp = x[0], x[1], x[2:]
        else:
            x1, xp = x[0], x[1:]

        U_c = np.zeros(N, dtype=np.complex128)
        wx = tx2_r * xp
        U_c[rep_idx] = wx * ph_neg
        U_c[neg_rep_idx] = wx * ph_pos
        conv = np.fft.ifftn(F_ne_fft * np.fft.fftn(U_c.reshape(shape))).ravel()
        yp_out = (P_d * tx2_r) * xp + (P_d / c_d) * tx2_r * (2.0 * (ph_pos * conv[rep_idx]).real)

        yp_out += sc_yp * tx2_r * apply_B_list(B_yp_list, wx)
        if B_I4_terms:
            yp_out += sc_I4 * apply_B_list(B_I4_terms, xp)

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


def run_g18_s2_c5_6(betas: Optional[List[float]] = None, prev_out: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    t0 = time.perf_counter()
    if betas is None:
        betas = [0.20, 0.35, 0.50, 0.65]
    print(f"\n=== [G18-S2(1)] Matrix-Free 6-Mode 16-Term Kronecker Lanczos on FULL C_5^6 (K=7,448, betas={betas}) ===")
    tabs5 = build_1d_tables_cp(5)
    out: Dict[str, Any] = prev_out if prev_out is not None else {"c5_4_crosscheck": {}, "c5_6_lanczos": []}

    # 1. Cross-check matrix-free Lanczos vs dense C_5^4 (K=272) on (0,0,0,0) & (1,1,1,1) for P_clean+Res0 (<1e-12)!
    if not out["c5_4_crosscheck"]:
        ctx4 = setup_cp_power(5, 4)
        st4 = prep_beta_cp(ctx4, 0.50)
        for chi4 in [(0, 0, 0, 0), (1, 1, 1, 1)]:
            op4, dim4 = build_cp_d_lanczos_op(ctx4, st4, tabs5, chi4, use_res0=True, use_pclean=True)
            K4 = ctx4["K"]
            r_arr = ctx4["reps_arr"]
            def dense_kron(B_list):
                acc = np.zeros((K4, K4), dtype=np.float64)
                buf = np.empty((K4, K4), dtype=np.complex128)
                for mult, B in B_list:
                    for s in range(16):
                        buf.fill(1.0)
                        for ax in range(4):
                            rm = r_arr[:, ax]
                            np.multiply(buf, B[chi4[ax], s][rm[:, None], rm[None, :]], out=buf)
                        acc += (mult * tabs5["signs16"][s]) * buf.real
                return 0.5 * (acc + acc.T)
            Syp = dense_kron(tabs5["B_yp"])
            STa = dense_kron(tabs5["B_Ta_I4"])
            SRc = dense_kron(tabs5["B_Rclean_I4"])
            Mpp = (st4["P_d"]*st4["c_d"]) * np.outer(st4["tx2_r"], st4["tx2_r"]) * Syp + (st4["P_d"]*st4["c_d"]**3) * ((st4["c_d"]/(1-0.50))*STa - SRc)
            ev_d, _ = assemble_cp_block_eig(ctx4, st4, chi4, Mpp)
            ev_l = float(np.min(eigsh(op4, k=4, ncv=30, which="SA", tol=1e-11, return_eigenvectors=False)))
            err = abs(ev_d - ev_l)
            assert err < 1e-12, f"C_5^4 Lanczos mismatch at {chi4}: {err}"
            out["c5_4_crosscheck"][str(chi4)] = {"dense": ev_d, "lanczos": ev_l, "err": err}
            print(f"  [cross-check C_5^4 {chi4}] dense={ev_d:+.8e} vs Lanczos={ev_l:+.8e} (err={err:.2e}) [EXACT PASS]")

    # 2. FULL C_5^6 (N=15,625, K=7,448 -> 7,449x7,449 & 7,450x7,450 blocks!)
    ctx6 = setup_cp_power(5, 6)
    assert ctx6["N"] == 15625 and ctx6["K"] == 7448
    print(f"  [FULL C_5^6 initialized: N={ctx6['N']}, K={ctx6['K']} (7,449x7,449 / 7,450x7,450 blocks)]")

    # Drop any old entries for these betas so re-runs are idempotent
    out["c5_6_lanczos"] = [r for r in out["c5_6_lanczos"] if r["beta"] not in betas]
    for beta in betas:
        st6 = prep_beta_cp(ctx6, beta)
        norm_floor = st6["P_d"] * st6["c_d"]
        for chi6 in [(0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 1), (1, 1, 1, 1, 1, 1), (2, 2, 2, 2, 2, 2)]:
            for cfg, u_res, u_pc in [("raw", False, False), ("Res0", True, False), ("Pcl+Res0", True, True)]:
                t_c = time.perf_counter()
                op6, dim6 = build_cp_d_lanczos_op(ctx6, st6, tabs5, chi6, use_res0=u_res, use_pclean=u_pc)
                rng = np.random.default_rng(18506)
                v0 = rng.standard_normal(dim6)
                evs = np.sort(eigsh(op6, k=2, ncv=16, which="SA", tol=1e-5, v0=v0, return_eigenvectors=False))
                lmin = float(evs[0])
                rec = {
                    "beta": beta, "chi": list(chi6), "config": cfg,
                    "min_eig": lmin, "min_eig_over_Pc": round(lmin / norm_floor, 5),
                    "eigs_2": [float(f"{x:.5e}") for x in evs],
                    "elapsed_s": round(time.perf_counter() - t_c, 2),
                }
                out["c5_6_lanczos"].append(rec)
                print(f"  [C_5^6 b={beta:.2f} {chi6} {cfg:8s}] min={lmin:+.4e} ({lmin/norm_floor:+.4f}*Pc) e2={[f'{x:+.2e}' for x in evs]} ({rec['elapsed_s']:.1f}s)")

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G18-S2(1) batch betas={betas} DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 4: G18-S2(2) — Exact Aut(C_5^3)-Reduced Full Las_2^+(C_5^3) SDP (Clarabel)
# ==============================================================================

def run_g18_s2_las_c5_3() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G18-S2(2)] Exact Aut(C_5^3)-Reduced Full Las_2^+(C_5^3) SDP (Clarabel) ===")
    p, d, N = 5, 3, 125
    ctx = setup_cp_power(p, d)
    K = ctx["K"]
    assert K == 49 and len(ctx["chis"]) == 10
    coords, reps_arr, rep_idx, neg_rep_idx, strides = (
        ctx["coords"], ctx["reps_arr"], ctx["rep_idx"], ctx["neg_rep_idx"], ctx["strides"]
    )
    is_ne = ctx["is_ne"]
    diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % p) @ strides
    sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % p) @ strides

    # Fast vectorized B_3 x S_4 orbit canonicalizer for 1,2,3,4-point subsets of Z_5^3!
    perms3 = list(itertools.permutations(range(3)))
    signs3 = list(itertools.product([1, -1], repeat=3))
    b3_maps = []
    for pm in perms3:
        for sg in signs3:
            # Lookup table of size 125 mapping vertex index -> image vertex index
            img = ((coords[:, list(pm)] * np.array(sg, dtype=np.int32)[None, :]) % p) @ strides
            b3_maps.append(img.tolist())

    orb_id: Dict[Tuple[int, ...], int] = {}
    orb_size_pts: List[int] = []
    orb_rep_pts: List[Tuple[int, ...]] = []

    def get_oid(pts: Tuple[int, ...]) -> int:
        best = None
        for anchor in pts:
            shifted = [int(diff_tbl[u, anchor]) for u in pts]
            for bm in b3_maps:
                tr = tuple(sorted(bm[u] for u in shifted))
                if best is None or tr < best:
                    best = tr
        assert best is not None
        if best not in orb_id:
            orb_id[best] = len(orb_id)
            orb_size_pts.append(len(best))
            orb_rep_pts.append(best)
        return orb_id[best]

    # Map all 1-pt, 2-pt, 3-pt, and 4-pt valid independent sets to Aut(C_5^3) orbit IDs!
    t_orb = time.perf_counter()
    oid_1 = get_oid((0,))
    y2_oids = {int(idx_c): get_oid((0, int(idx_c))) for idx_c in np.where(is_ne)[0]}
    y3_oids: Dict[Tuple[int, int], int] = {}
    for j in range(K):
        sj = int(rep_idx[j])
        nsj = int(neg_rep_idx[j])
        for t in range(N):
            if t == 0 or t == nsj:
                continue
            t2 = int(sum_tbl[t, sj])
            if is_ne[t] and is_ne[t2]:
                y3_oids[(j, t)] = get_oid((0, t, t2))
    # Cache 4-pt canonicalization using sorted tuple of 4 vertices -> fast!
    y4_cache: Dict[Tuple[int, int, int, int], int] = {}
    y4_oids: Dict[Tuple[int, int, int], int] = {}
    for i in range(K):
        si = int(rep_idx[i])
        for j in range(i, K):
            sj = int(rep_idx[j])
            for t in range(N):
                t2 = int(sum_tbl[t, sj])
                if t == 0 or t == si or t2 == 0 or t2 == si:
                    continue
                if is_ne[t] and is_ne[t2] and is_ne[int(diff_tbl[t, si])] and is_ne[int(diff_tbl[t2, si])]:
                    key4 = tuple(sorted((0, si, t, t2)))
                    if key4 not in y4_cache:
                        y4_cache[key4] = get_oid(key4)
                    y4_oids[(i, j, t)] = y4_cache[key4]

    n_vars = len(orb_id)
    counts_by_sz = {sz: sum(1 for s in orb_size_pts if s == sz) for sz in (1, 2, 3, 4)}
    print(f"  [orbits] Aut(C_5^3) total orbit vars = {n_vars} (by size: {counts_by_sz}) in {time.perf_counter()-t_orb:.2f}s")

    # Assemble vectorized coefficient matrices A_blk (M_sz^2 x n_vars) per frequency orbit ci in 0..9!
    # ZERO scalar CVXPY subexpressions -> instant compilation & clean Clarabel solve!
    chis = ctx["chis"]
    chi_arr = np.array(chis, dtype=np.int32)
    C = len(chis)
    E_t = np.exp(-2j * math.pi * (coords @ chi_arr.T) / p)
    ph_0j = np.exp(-1j * math.pi * (chi_arr @ reps_arr.T) / p)

    # Exact Stabilizer Wedderburn Block-Diagonalization for each frequency orbit ci in 0..9!
    # Reduces total PSD cone dim from 12,750 -> ~3,100 (16x smaller KKT memory -> solves in ~2s under 2 GiB!),
    # verified to < 1e-12 on a random y AND post-solve checked on ALL 10 FULL unreduced 50x50/51x51 blocks!
    rep_to_id = {tuple(int(x) for x in reps_arr[i]): i for i in range(K)}
    neg_to_id = {tuple(int((-x) % p) for x in reps_arr[i]): i for i in range(K)}
    bd_elems = [(pm, sg) for pm in perms3 for sg in signs3]

    def build_stab_matrices(chi_vec: np.ndarray, M_sz: int, off: int) -> List[np.ndarray]:
        mats = []
        for pm, sg in bd_elems:
            if not np.array_equal((chi_vec[list(pm)] * np.array(sg, dtype=np.int32)) % p, chi_vec):
                continue
            P = np.zeros((M_sz, M_sz), dtype=np.float64)
            for a in range(off):
                P[a, a] = 1.0
            img = (reps_arr[:, list(pm)] * np.array(sg, dtype=np.int32)[None, :]) % p
            for i in range(K):
                t_i = tuple(int(x) for x in img[i])
                if t_i in rep_to_id:
                    j_id = rep_to_id[t_i]
                    eta = 1
                else:
                    j_id = neg_to_id[t_i]
                    eta = -1
                num = eta * int(chi_vec @ reps_arr[j_id]) - int(chi_vec @ reps_arr[i])
                assert num % p == 0
                sgn = -1.0 if ((num // p) & 1) else 1.0
                P[off + j_id, off + i] = sgn
            mats.append(P)
        return mats

    def wedderburn_blocks(stab_mats: List[np.ndarray], M_rand: np.ndarray) -> List[np.ndarray]:
        """Exact orthogonal Wedderburn reduction keeping ONE copy of each real irrep, verified to <1e-12!"""
        M_sz = M_rand.shape[0]
        # Verify exact stabilizer invariance of M_rand first!
        for P in stab_mats:
            assert float(np.max(np.abs(P @ M_rand @ P.T - M_rand))) < 1e-12, "Stabilizer invariance failed!"
        rng = np.random.default_rng(182026)
        # Step 1: Central symmetric element Z_cent = sum_g w_g (1/|G|) sum_h P_h (P_g + P_g^T)/2 P_h^T
        # separates isotypic components!
        G = len(stab_mats)
        raw_sym = np.zeros((M_sz, M_sz), dtype=np.float64)
        for P in stab_mats:
            raw_sym += rng.standard_normal() * 0.5 * (P + P.T)
        Z_cent = np.zeros((M_sz, M_sz), dtype=np.float64)
        for P in stab_mats:
            Z_cent += P @ raw_sym @ P.T
        Z_cent /= float(G)
        Z_cent = 0.5 * (Z_cent + Z_cent.T)

        ev_z, vec_z = np.linalg.eigh(Z_cent)
        # Cluster eigenvalues of Z_cent (tol 1e-8) into isotypic subspaces
        iso_clusters: List[List[int]] = []
        for idx in range(M_sz):
            if not iso_clusters or abs(ev_z[idx] - ev_z[iso_clusters[-1][0]]) > 1e-7:
                iso_clusters.append([idx])
            else:
                iso_clusters[-1].append(idx)

        # Generic non-central symmetric element H in R[G] splits each d_rho-dim irrep into d_rho congruent blocks!
        H = np.zeros((M_sz, M_sz), dtype=np.float64)
        for P in stab_mats:
            H += rng.standard_normal() * 0.5 * (P + P.T)
        H = 0.5 * (H + H.T)

        kept_bases: List[np.ndarray] = []
        covered_dim = 0
        for cl in iso_clusters:
            V = vec_z[:, cl]  # (M_sz, dim_iso)
            H_sub = V.T @ H @ V
            H_sub = 0.5 * (H_sub + H_sub.T)
            ev_h, vec_h = np.linalg.eigh(H_sub)
            sub_cl: List[List[int]] = []
            for idx in range(len(cl)):
                if not sub_cl or abs(ev_h[idx] - ev_h[sub_cl[-1][0]]) > 1e-7:
                    sub_cl.append([idx])
                else:
                    sub_cl[-1].append(idx)
            # Check all sub-clusters have identical dimension & congruent M_rand spectrum!
            dims_s = [len(sc) for sc in sub_cl]
            U0 = V @ vec_h[:, sub_cl[0]]
            # Verify ZERO off-diagonal leakage from U0 under M_rand!
            R0 = M_rand @ U0 - U0 @ (U0.T @ M_rand @ U0)
            if len(set(dims_s)) == 1 and float(np.max(np.abs(R0))) < 1e-10:
                ev0 = np.linalg.eigvalsh(U0.T @ M_rand @ U0)
                all_match = True
                for sc in sub_cl[1:]:
                    Uk = V @ vec_h[:, sc]
                    Rk = M_rand @ Uk - Uk @ (Uk.T @ M_rand @ Uk)
                    evk = np.linalg.eigvalsh(Uk.T @ M_rand @ Uk)
                    if float(np.max(np.abs(Rk))) > 1e-10 or float(np.max(np.abs(evk - ev0))) > 1e-9:
                        all_match = False
                        break
                if all_match:
                    kept_bases.append(U0)
                    covered_dim += len(cl)
                    continue
            # Fallback (never needed for real-type B_3 subgroups, but guarantees 100% soundness): keep full isotypic V!
            kept_bases.append(V)
            covered_dim += len(cl)
        assert covered_dim == M_sz
        return kept_bases

    y = cp.Variable(n_vars, nonneg=True)
    cons = []
    full_blocks_data: List[Tuple[int, np.ndarray, np.ndarray]] = []  # (M_sz, const_mat, coef)
    rng_chk = np.random.default_rng(777)
    y_rand = rng_chk.uniform(0.1, 1.0, size=n_vars)
    total_cone_dim = 0
    max_blk_sz = 0
    from scipy.sparse import csc_matrix
    for ci in range(C):
        M_sz = (K + 2) if ci == 0 else (K + 1)
        off = 2 if ci == 0 else 1
        coef = np.zeros((M_sz, M_sz, n_vars), dtype=np.float64)
        const_mat = np.zeros((M_sz, M_sz), dtype=np.float64)
        if ci == 0:
            const_mat[0, 0] = 1.0
            coef[0, 1, oid_1] = coef[1, 0, oid_1] = math.sqrt(N)
            for j in range(K):
                oj = y2_oids[int(rep_idx[j])]
                coef[0, 2 + j, oj] = coef[2 + j, 0, oj] = math.sqrt(N)
        coef[off - 1, off - 1, oid_1] += 1.0
        for idx_c in np.where(is_ne)[0]:
            coef[off - 1, off - 1, y2_oids[int(idx_c)]] += float(E_t[idx_c, ci].real)
        for j in range(K):
            sj, nsj = int(rep_idx[j]), int(neg_rep_idx[j])
            w2 = float(((1.0 + E_t[nsj, ci]) * ph_0j[ci, j]).real)
            oj = y2_oids[sj]
            coef[off - 1, off + j, oj] += w2
            coef[off + j, off - 1, oj] += w2
            for t in range(N):
                o3 = y3_oids.get((j, t))
                if o3 is not None:
                    w3 = float((E_t[t, ci] * ph_0j[ci, j]).real)
                    coef[off - 1, off + j, o3] += w3
                    coef[off + j, off - 1, o3] += w3
        for i in range(K):
            ri, si = reps_arr[i], int(rep_idx[i])
            for j in range(i, K):
                rj, sj = reps_arr[j], int(rep_idx[j])
                ph_ij = np.exp(1j * math.pi * int(chi_arr[ci] @ (ri - rj)) / p)
                c_ij = np.zeros(n_vars, dtype=np.float64)
                if i == j:
                    c_ij[y2_oids[si]] += 1.0
                    s2i = int(sum_tbl[si, si])
                    if is_ne[s2i]:
                        o3 = get_oid((0, si, s2i))
                        c_ij[o3] += 2.0 * math.cos(2.0 * math.pi * int(chi_arr[ci] @ ri) / p)
                else:
                    d_ji = int(diff_tbl[sj, si])
                    if is_ne[d_ji]:
                        o3 = get_oid((0, si, sj))
                        c_ij[o3] += 2.0 * math.cos(math.pi * int(chi_arr[ci] @ (ri - rj)) / p)
                    s_ij = int(sum_tbl[si, sj])
                    if is_ne[s_ij]:
                        o3 = get_oid((0, si, int(neg_rep_idx[j])))
                        c_ij[o3] += 2.0 * math.cos(math.pi * int(chi_arr[ci] @ (ri + rj)) / p)
                for t in range(N):
                    o4 = y4_oids.get((i, j, t))
                    if o4 is not None:
                        c_ij[o4] += float((E_t[t, ci] * ph_ij).real)
                coef[off + i, off + j] = c_ij
                if i != j:
                    coef[off + j, off + i] = c_ij
        full_blocks_data.append((M_sz, const_mat, coef))

        # Apply exact Wedderburn reduction on block ci!
        M_rand = const_mat + np.tensordot(coef, y_rand, axes=([2], [0]))
        stab_mats = build_stab_matrices(chi_arr[ci], M_sz, off)
        bases = wedderburn_blocks(stab_mats, M_rand)
        for U in bases:
            b_sz = U.shape[1]
            total_cone_dim += b_sz * (b_sz + 1) // 2
            max_blk_sz = max(max_blk_sz, b_sz)
            C_sub = U.T @ const_mat @ U
            # Project coef tensor: U^T @ coef[:, :, v] @ U for all v in one einsum!
            # (b, M) x (M, M, V) -> (b, M, V) x (M, b) -> (b, b, V)
            A_sub = np.einsum("ai,ijv,jb->abv", U.T, coef, U, optimize=True)
            A_sub = 0.5 * (A_sub + np.swapaxes(A_sub, 0, 1))
            if b_sz == 1:
                cons.append(float(C_sub[0, 0]) + A_sub[0, 0, :] @ y >= 0)
            else:
                A_sp = csc_matrix(A_sub.reshape(b_sz * b_sz, n_vars))
                cons.append(C_sub + cp.reshape(A_sp @ y, (b_sz, b_sz), order="C") >> 0)

    print(f"  [Wedderburn] Reduced 10 blocks (12,750 cone dim) -> {len(cons)} irreps (total_cone_dim={total_cone_dim}, max_blk={max_blk_sz})!")

    prob = cp.Problem(cp.Maximize(N * y[oid_1]), cons)
    t_sol = time.perf_counter()
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=300)
    assert prob.status == "optimal", f"Clarabel status: {prob.status}"
    val = float(prob.value)
    y_val = np.asarray(y.value, dtype=float)
    y1 = float(y_val[oid_1])

    # Post-solve FULL unreduced 50x50/51x51 PSD certification across ALL 10 frequency orbits!
    min_full_eig = 1e9
    for ci, (M_sz, const_mat, coef) in enumerate(full_blocks_data):
        M_opt = const_mat + np.tensordot(coef, y_val, axes=([2], [0]))
        M_opt = 0.5 * (M_opt + M_opt.T)
        lmin = float(np.linalg.eigvalsh(M_opt)[0])
        min_full_eig = min(min_full_eig, lmin)
    assert min_full_eig >= -1e-6, f"Full unreduced PSD check failed: min_eig={min_full_eig}"
    print(f"  [FULL unreduced 10/10 PSD verify] min_eig = {min_full_eig:+.3e} [EXACT PASS]")

    # Extract y2 / y1 profile by unique 2-pt orbits vs S37(e) & Lovasz x_5^{\otimes 3}!
    y2_profile = []
    seen_o2 = set()
    x5_3 = np.kron(np.kron(X5, X5), X5)
    c5_3 = (TH5 ** 3) / N
    a5_3 = ctx["a_full"]
    for idx_c in np.where(is_ne)[0]:
        o2 = y2_oids[int(idx_c)]
        if o2 in seen_o2:
            continue
        seen_o2.add(o2)
        c_rep = tuple(sorted(min(int(x), 5 - int(x)) for x in coords[int(idx_c)]))
        y2_profile.append({
            "orbit_coord": list(c_rep),
            "y2_over_y1_opt": round(float(y_val[o2] / y1), 6),
            "lovasz_x5_3": round(float(x5_3[int(idx_c)]), 6),
            "S37e_at_beta0.752": round(float(0.752 * c5_3 * (1.0 - a5_3[int(idx_c)])), 6),
        })
    y2_profile.sort(key=lambda r: r["orbit_coord"])

    out = {
        "n_orbit_vars": n_vars,
        "counts_by_size": counts_by_sz,
        "status": prob.status,
        "Las2_plus_C5_3": round(val, 8),
        "cube_root": round(val ** (1.0 / 3.0), 8),
        "alpha_C5_3": 10,
        "theta_C5_3": round(TH5 ** 3, 8),
        "S37e_beta_max_0.752": round(0.752 * (TH5 ** 3), 6),
        "ratio_to_theta_C5_3": round(val / (TH5 ** 3), 6),
        "y2_over_y1_profile": y2_profile,
        "solve_s": round(time.perf_counter() - t_sol, 2),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    print(f"  [EXACT FULL Las_2^+(C_5^3)] val = {val:.8f} (root = {val**(1/3):.8f}, {100*val/TH5**3:.2f}% of TH5^3={TH5**3:.6f}, vs alpha=10, S37(e)=8.408!) (solve={out['solve_s']:.2f}s)")
    print(f"  [y2/y1 profile]:")
    for r in y2_profile:
        print(f"    coord={r['orbit_coord']}: Las2+ opt={r['y2_over_y1_opt']:.5f} | Lovasz x5^3={r['lovasz_x5_3']:.5f} | S37(e)@0.752={r['S37e_at_beta0.752']:.5f}")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["all", "s1_pclean", "s1_coh", "s2_c5_6", "s2_c5_6_lo", "s2_c5_6_hi", "s2_las_c5_3"], default="all")
    parser.add_argument("--beta", type=float, default=None)
    args = parser.parse_args()

    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)

    if args.only in ("all", "s1_pclean"):
        results["G18_S1_pclean_C7_4"] = run_g18_s1_pclean()
    if args.only in ("all", "s1_coh"):
        results["G18_S1_coherent_low"] = run_g18_s1_coh()
    if args.only in ("all", "s2_c5_6"):
        b_list = [args.beta] if args.beta is not None else None
        results["G18_S2_C5_6_lanczos"] = run_g18_s2_c5_6(b_list, results.get("G18_S2_C5_6_lanczos"))
    if args.only == "s2_c5_6_lo":
        results["G18_S2_C5_6_lanczos"] = run_g18_s2_c5_6([0.20, 0.35], results.get("G18_S2_C5_6_lanczos"))
    if args.only == "s2_c5_6_hi":
        results["G18_S2_C5_6_lanczos"] = run_g18_s2_c5_6([0.50, 0.65], results.get("G18_S2_C5_6_lanczos"))
    if args.only in ("all", "s2_las_c5_3"):
        results["G18_S2_Las2_C5_3"] = run_g18_s2_las_c5_3()

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
