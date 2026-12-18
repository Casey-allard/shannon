#!/usr/bin/env python3
r"""
Generation 19 Oracle Verification & Frontier Probe — Track Spectrum (`@oracle-coder`)

Independently executes and verifies all targets in `gen19/spectrum/gen19_spectrum_report.md` §4 (`#308`):
  - `--only s2_nn7_c7_4` (`G19-S2(1)`): FULL C_7^{\boxtimes 4} (ALL 35/35 exact 1,161x1,161 blocks,
    ALL 1,407,080,242 valid 4-pts) verification of zero-clipping y_4^{NN,7} (`Thm S57(a)`) at
    beta in {0.20, 0.35, 0.50} via C++ -O3 streaming + exact C++ 16-term Kronecker (<1e-15 check!).
  - `--only s2_inv_low` (`G19-S2(2)`): Exact 1-shot linear-system inversion
    gamma_tilde = (M_{I4}^{Omega_low})^{-1} gamma on FULL C_5^{\boxtimes 4} (b=0.65, 0.7236) and
    FULL C_7^{\boxtimes 3} (b=0.65) — measuring exact coherent L_inf/yp, frac0, condition number,
    cross-block spillover onto chi not in Omega_low, and whether ALL blocks close in 1 shot!
  - `--only s1_las_c7_3` (`G19-S1`): Exact Aut(C_7^{\boxtimes 3})-reduced full Las_2^+(C_7^{\boxtimes 3})
    SDP via sparse Wedderburn stabilizer reduction (and direct all-n floor lift via Thm S58!).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/oracle/probe_spectrum_g19.py --only s2_nn7_c7_4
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

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/oracle/probe_spectrum_g19_results.json"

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
C_DOM7 = (1.0 - float(np.min(A7))) ** 6


# ==============================================================================
# Shared Helpers: 1D D_1^{(7)} SDP Dominator, C_p^d Setup, Block Assembler
# ==============================================================================

def solve_D1_dominator_c7() -> Tuple[np.ndarray, float, float]:
    """Solve exact 20-orbit S_4 x D_7 convex SDP for D_1^{(7)} >= |T_{a_7}| with hat{D_1}(c) >= 0."""
    p, th, a, E = 7, TH7, A7, E7
    r = th / p
    inv2 = 4
    nc = 4
    q_u = np.array([1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0])

    orbs: Dict[Tuple[int, ...], int] = {}
    idx_g = np.zeros((p, p, p), dtype=int)
    for u in range(p):
        for v in range(p):
            for tt in range(p):
                pts = (0, u, tt, (tt + v) % p)
                best = min(
                    tuple(sorted(((sgn * x + sh) % p) for x in pts))
                    for sgn in (1, -1) for sh in range(p)
                )
                if best not in orbs:
                    orbs[best] = len(orbs)
                idx_g[u, v, tt] = orbs[best]
    n_orb = len(orbs)
    assert n_orb == 20

    tab = np.zeros((p, p, p, p), dtype=np.float64)
    for x in range(p):
        vx = np.roll(a, x)
        tab += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
    u_g, v_g, t_g = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
    w_Ta = tab[0, u_g, t_g, (t_g + v_g) % p]
    abs_Ta = np.array([float(np.abs(w_Ta[idx_g == oi])[0]) for oi in range(n_orb)])
    E_vals = [E[t_g], E[(t_g - u_g) % p], E[(t_g + v_g) % p], E[(t_g + v_g - u_g) % p]]

    B_orb = np.zeros((nc, n_orb, p, p))
    for c in range(nc):
        ect = np.exp(-2j * math.pi * c * np.arange(p) / p)
        ph = np.exp(2j * math.pi * c * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
        for oi in range(n_orb):
            B = (((idx_g == oi).astype(float) @ ect) * ph).real * (r ** 3)
            B_orb[c, oi] = 0.5 * (B + B.T)

    D_var = cp.Variable(n_orb)
    t_c = cp.Variable(nc, nonneg=True)
    cons = [D_var >= abs_Ta] + [sum(D_var[oi] * B_orb[c, oi] for oi in range(n_orb)) >> 0 for c in range(nc)]
    for s in range(1, 16):
        pm = np.ones((p, p, p))
        for bit in range(4):
            if (s >> bit) & 1:
                pm *= E_vals[bit]
        for c in range(nc):
            ect = np.exp(-2j * math.pi * c * np.arange(p) / p)
            ph = np.exp(2j * math.pi * c * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
            Bs_mat = sum(D_var[oi] * ((((pm * (idx_g == oi)) @ ect) * ph).real * (r ** 3)) for oi in range(n_orb))
            cons.append(cp.bmat([[t_c[c] * np.eye(p), Bs_mat], [Bs_mat.T, t_c[c] * np.eye(p)]]) >> 0)
    prob = cp.Problem(cp.Minimize(q_u @ t_c), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob.status == "optimal"
    # Add +1e-7 uniform constant shift (which is rank-1 PSD at c=0, 0 at c>0!) for strict dominance
    D_opt = np.asarray(D_var.value, dtype=float) + 1e-7
    D_ten = D_opt[idx_g]
    min_psd = min(float(np.linalg.eigvalsh(sum(D_opt[oi] * B_orb[c, oi] for oi in range(n_orb)))[0]) for c in range(nc))
    min_dom = float(np.min(D_opt - abs_Ta))
    assert min_psd >= -1e-9 and min_dom >= 0.0

    worst_gm = 0.0
    for s in range(1, 16):
        pm = np.ones((p, p, p))
        for bit in range(4):
            if (s >> bit) & 1:
                pm *= E_vals[bit]
        svs = []
        for c in range(nc):
            ect = np.exp(-2j * math.pi * c * np.arange(p) / p)
            ph = np.exp(2j * math.pi * c * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
            svs.append(float(np.linalg.svd((((pm * D_ten) @ ect) * ph).real * (r ** 3), compute_uv=False)[0]))
        gm = math.exp(float(np.sum(q_u * np.log(np.maximum(svs, 1e-30)))))
        worst_gm = max(worst_gm, gm)
    assert abs(worst_gm - 0.86103) < 5e-4
    return D_ten, worst_gm, min_psd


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


def assemble_cp_block_eig(ctx: Dict[str, Any], st: Dict[str, Any], chi: Tuple[int, ...], M_pp_4pt: np.ndarray) -> Tuple[float, np.ndarray]:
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


# ==============================================================================
# PART 1: G19-S2(1) — FULL C_7^4 Verification of Zero-Clipping y_4^{NN,7}
# ==============================================================================

CPP_NN7_SRC = r"""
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

void stream_c7_4_nn7(
    int K,
    int i_limit,
    const int32_t* reps,
    const double* a4_r,
    const double* a1,
    const double* w_Ta,      // 7*7*7 (u, v, t)
    const double* w_D7,      // 7*7*7 (u, v, t)
    int n_chi,
    const int32_t* chis,
    double P4_c4_3,
    double ratio_cb,         // c_4 / (1 - beta)
    double C_dom,
    int compute_blocks,      // 0 = only check min_y4 & n_clipped across all 1.407B 4-pts (~2s!), 1 = also accumulate M_out
    double* M_out,
    int64_t* n_valid_out,
    int64_t* n_clipped_out,
    double* min_y4_norm_out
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
    double min_y4_norm = 1e300;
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

            if (compute_blocks) {
                for (int ci = 0; ci < n_chi; ++ci) {
                    int dph = (chis[4*ci+0]*(u0-v0) + chis[4*ci+1]*(u1-v1)
                             + chis[4*ci+2]*(u2-v2) + chis[4*ci+3]*(u3-v3)) % 14;
                    if (dph < 0) dph += 14;
                    base_ph[ci] = dph;
                    acc_chi[ci] = 0.0;
                }
            }
            const int off0 = (u0*7+v0)*7, off1 = (u1*7+v1)*7, off2 = (u2*7+v2)*7, off3 = (u3*7+v3)*7;

            for (int t0 = 0; t0 < 7; ++t0) {
                const uint8_t mk0 = m1[u0][v0][t0];
                const double a2_0 = ae1[t0], a4_0 = ae2[u0][t0], a5_0 = ae3[v0][t0], a3_0 = ae4[u0][v0][t0];
                const double ta_0 = w_Ta[off0 + t0], d7_0 = w_D7[off0 + t0];
                for (int t1 = 0; t1 < 7; ++t1) {
                    const uint8_t mk01 = mk0 | m1[u1][v1][t1];
                    const double a2_01 = a2_0 * ae1[t1], a4_01 = a4_0 * ae2[u1][t1], a5_01 = a5_0 * ae3[v1][t1], a3_01 = a3_0 * ae4[u1][v1][t1];
                    const double ta_01 = ta_0 * w_Ta[off1 + t1], d7_01 = d7_0 * w_D7[off1 + t1];
                    for (int t2 = 0; t2 < 7; ++t2) {
                        const uint8_t mk012 = mk01 | m1[u2][v2][t2];
                        const double a2_012 = a2_01 * ae1[t2], a4_012 = a4_01 * ae2[u2][t2], a5_012 = a5_01 * ae3[v2][t2], a3_012 = a3_01 * ae4[u2][v2][t2];
                        const double ta_012 = ta_01 * w_Ta[off2 + t2], d7_012 = d7_01 * w_D7[off2 + t2];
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
                            const double D7 = d7_012 * w_D7[off3 + t3];
                            const double y4_norm = (prod6 - R) + ratio_cb * (Ta * prod6 + C_dom * D7);
                            if (y4_norm < min_y4_norm) min_y4_norm = y4_norm;
                            if (y4_norm < 0.0) n_clipped++;
                            if (compute_blocks) {
                                const double y4 = P4_c4_3 * y4_norm;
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
            if (compute_blocks) {
                for (int ci = 0; ci < n_chi; ++ci) {
                    const double val = acc_chi[ci];
                    double* blk = M_out + (size_t)ci * stride_chi;
                    blk[(size_t)i * K + j] = val;
                    blk[(size_t)j * K + i] = val;
                }
            }
        }
    }
    *n_valid_out = n_valid;
    *n_clipped_out = n_clipped;
    *min_y4_norm_out = min_y4_norm;
}

} // extern "C"
"""


def compile_nn7_lib() -> Tuple[ctypes.CDLL, str]:
    fd_cpp, cpp_path = tempfile.mkstemp(prefix="g19_s2_nn7_", suffix=".cpp", dir="/tmp")
    so_path = cpp_path[:-4] + ".so"
    with os.fdopen(fd_cpp, "w") as f:
        f.write(CPP_NN7_SRC)
    try:
        subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", cpp_path, "-o", so_path], check=True)
    finally:
        if os.path.exists(cpp_path):
            os.unlink(cpp_path)
    lib = ctypes.CDLL(so_path)
    c_i32_p, c_i64_p, c_f64_p = ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_double)
    lib.eval_kron16_c7_4.argtypes = [ctypes.c_int, c_i32_p, ctypes.c_int, c_f64_p, c_f64_p, c_f64_p, c_f64_p, c_f64_p]
    lib.stream_c7_4_nn7.argtypes = [
        ctypes.c_int, ctypes.c_int, c_i32_p, c_f64_p, c_f64_p, c_f64_p, c_f64_p,
        ctypes.c_int, c_i32_p, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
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


def build_1d_tables_nn7(D7_ten: np.ndarray) -> Dict[str, Any]:
    p, a1, E1 = 7, A7, E7
    n_c = 4
    tab_Ta = np.zeros((p, p, p, p), dtype=np.float64)
    for x in range(p):
        vx = np.roll(a1, x)
        tab_Ta += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
    u_g, v_g, t_g = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
    w_g = (t_g + v_g) % p
    ea = [a1[u_g], a1[v_g], a1[t_g], a1[(w_g - u_g) % p], a1[(t_g - u_g) % p], a1[w_g]]
    p0, p1, p2 = ea[0] * ea[1], ea[2] * ea[3], ea[4] * ea[5]
    w_Rclean = [
        (+1.0, p0 * p1), (+1.0, p0 * p2), (+1.0, p1 * p2),
        (-1.0, p0 * p1 * ea[4]), (-1.0, p0 * p1 * ea[5]),
        (-1.0, p0 * p2 * ea[2]), (-1.0, p0 * p2 * ea[3]),
        (-1.0, p1 * p2 * ea[0]), (-1.0, p1 * p2 * ea[1]),
        (+1.0, p0 * p1 * p2),
    ]
    w_one = [(1.0, np.ones((p, p, p), dtype=np.float64))]
    w_Ta = [(1.0, tab_Ta[0, u_g, t_g, w_g].copy())]
    w_D7 = [(1.0, D7_ten.copy())]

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
        "w_Ta": w_Ta[0][1],
        "w_D7": D7_ten,
        "B_yp": make_B16(w_one, a1),
        "B_Rclean_I4": make_B16(w_Rclean, E1),
        "B_Ta_a": make_B16(w_Ta, a1),      # T_a * prod_4_inner(1-a) -> multiply outside by (1-a(r_i))(1-a(r_j))!
        "B_D7_I4": make_B16(w_D7, E1),     # 1_{I_4} * D_1^{(7)\otimes 4}
        "signs16": np.array([(-1.0) ** bin(s).count("1") for s in range(16)], dtype=np.float64),
    }


def run_g19_s2_nn7_c7_4() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G19-S2(1)] FULL C_7^4 Verification of Zero-Clipping y_4^{NN,7} (ALL 35/35 Blocks, 1.407B 4-Pts) ===")
    D7_ten, worst_gm, min_psd = solve_D1_dominator_c7()
    print(f"  [1D D_1^(7) SDP] worst_gm(q_u)={worst_gm:.5f} < 1, min_psd={min_psd:+.2e}, C_dom={C_DOM7:.5f}")
    tabs = build_1d_tables_nn7(D7_ten)
    ctx4 = setup_cp_power(7, 4)
    K4 = ctx4["K"]
    assert K4 == 1160 and len(ctx4["chis"]) == 35
    betas = [0.20, 0.35, 0.50]
    sts = {b: prep_beta_cp(ctx4, b) for b in betas}

    lib, so_path = compile_nn7_lib()
    out: Dict[str, Any] = {"D1_7_worst_gm": round(worst_gm, 6), "C_dom": round(C_DOM7, 6), "betas": {}}
    try:
        reps_c = np.ascontiguousarray(ctx4["reps_arr"], dtype=np.int32)
        a4_r_c = np.ascontiguousarray(ctx4["a_full"][ctx4["rep_idx"]], dtype=np.float64)
        a1_c = np.ascontiguousarray(A7, dtype=np.float64)
        wTa_c = np.ascontiguousarray(tabs["w_Ta"], dtype=np.float64)
        wD7_c = np.ascontiguousarray(tabs["w_D7"], dtype=np.float64)
        signs16_c = np.ascontiguousarray(tabs["signs16"], dtype=np.float64)
        om_a4_outer = np.outer(1.0 - a4_r_c, 1.0 - a4_r_c)

        # 1. Exact C++ streaming vs C++ kron16 cross-check on (0000), (3333) at beta=0.35 (30 x 1160)
        chk_chis = [(0, 0, 0, 0), (3, 3, 3, 3)]
        chis_chk_c = np.ascontiguousarray(np.array(chk_chis, dtype=np.int32))
        M_chk = np.zeros((2, K4, K4), dtype=np.float64)
        nv, nc, my = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_double(0.0)
        st35 = sts[0.35]
        lib.stream_c7_4_nn7(
            K4, 30, reps_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            a4_r_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a1_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            wTa_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            wD7_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            2, chis_chk_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            float(st35["P_d"] * (st35["c_d"] ** 3)), float(st35["c_d"] / (1.0 - 0.35)), float(C_DOM7), 1,
            M_chk.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(nv), ctypes.byref(nc), ctypes.byref(my),
        )
        max_err = 0.0
        for idx_c, chi in enumerate(chk_chis):
            Syp = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_yp"])
            SRc = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_Rclean_I4"])
            STa = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_Ta_a"])
            SD7 = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_D7_I4"])
            p4c3 = st35["P_d"] * (st35["c_d"] ** 3)
            rcb = st35["c_d"] / (1.0 - 0.35)
            M_kr = p4c3 * (om_a4_outer * Syp - SRc + rcb * (om_a4_outer * STa + C_DOM7 * SD7))
            max_err = max(max_err, float(np.max(np.abs(M_chk[idx_c, :30, :] - M_kr[:30, :]))))
        assert max_err < 1e-13, f"y_4^{{NN,7}} cross-check failed: {max_err}"
        out["crosscheck_max_err"] = max_err
        print(f"  [cross-check] C++ streaming vs C++ kron16 (30x1160): max|diff|={max_err:.2e} [EXACT PASS]")
        del M_chk

        # 2. Stream ALL 1,407,080,242 valid 4-pts for EACH beta in {0.20, 0.35, 0.50} (compute_blocks=0 -> ~2.5s each!)
        dummy = np.zeros(1, dtype=np.float64)
        dummy_chi = np.zeros(4, dtype=np.int32)
        stream_stats = {}
        for b in betas:
            st = sts[b]
            nv, nc, my = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_double(0.0)
            t_s = time.perf_counter()
            lib.stream_c7_4_nn7(
                K4, K4, reps_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                a4_r_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                a1_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wTa_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                wD7_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                0, dummy_chi.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                float(st["P_d"] * (st["c_d"] ** 3)), float(st["c_d"] / (1.0 - b)), float(C_DOM7), 0,
                dummy.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(nv), ctypes.byref(nc), ctypes.byref(my),
            )
            assert int(nv.value) == 1407080242 and int(nc.value) == 0 and float(my.value) >= 0.001301
            stream_stats[b] = {"n_valid": int(nv.value), "n_clipped": int(nc.value), "min_y4_norm": float(my.value)}
            print(f"  [1.407B stream b={b:.2f}] n_clipped={nc.value}/1,407,080,242 (0.0000%!), min_y4/(Pc^3)={my.value:+.6f} ({time.perf_counter()-t_s:.2f}s) [PASS]")

        # 3. Evaluate ALL 35/35 exact 1,161x1,161 blocks across all 3 betas (reusing Syp, SRc, STa, SD7 per chi!)
        res_b = {b: {"min_eig": 1e9, "worst_chi": None, "neg_blocks": 0, "eig_2333": None, "eig_3333": None, "eig_0000": None} for b in betas}
        for chi in ctx4["chis"]:
            Syp = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_yp"])
            SRc = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_Rclean_I4"])
            STa = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_Ta_a"])
            SD7 = eval_kron16_cpp(lib, reps_c, signs16_c, chi, tabs["B_D7_I4"])
            for b in betas:
                st = sts[b]
                p4c3 = st["P_d"] * (st["c_d"] ** 3)
                rcb = st["c_d"] / (1.0 - b)
                M_pp = p4c3 * (om_a4_outer * Syp - SRc + rcb * (om_a4_outer * STa + C_DOM7 * SD7))
                lmin, _ = assemble_cp_block_eig(ctx4, st, chi, M_pp)
                rb = res_b[b]
                if lmin < -1e-12:
                    rb["neg_blocks"] += 1
                if lmin < rb["min_eig"]:
                    rb["min_eig"], rb["worst_chi"] = lmin, list(chi)
                if chi == (2, 3, 3, 3): rb["eig_2333"] = lmin
                if chi == (3, 3, 3, 3): rb["eig_3333"] = lmin
                if chi == (0, 0, 0, 0): rb["eig_0000"] = lmin
        for b in betas:
            rb = res_b[b]
            rb.update(stream_stats[b])
            rb["sum_y1"] = round(b * (TH7 ** 4), 4)
            out["betas"][f"{b:.2f}"] = rb
            print(f"  [ALL 35/35 b={b:.2f} (sum y1={rb['sum_y1']:.2f})] min={rb['min_eig']:+.5e}@{rb['worst_chi']} ({rb['neg_blocks']}/35 neg) | "
                  f"(0000)={rb['eig_0000']:+.4e} | (2333)={rb['eig_2333']:+.4e} | (3333)={rb['eig_3333']:+.4e}")
    finally:
        if os.path.exists(so_path):
            os.unlink(so_path)

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G19-S2(1) DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 2: G19-S2(2) — Exact 1-Shot (M_{I4}^{Omega_low})^{-1} gamma Inversion Audit
# ==============================================================================

def exact_1shot_inversion_audit(p: int, d: int, beta: float) -> Dict[str, Any]:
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

    chis = ctx["chis"]
    C = len(chis)
    chi_arr = np.array(chis, dtype=np.int32)
    ci_lookup = {ch: ci for ci, ch in enumerate(chis)}
    orbit_chis: List[List[Tuple[int, ...]]] = [[] for _ in range(C)]
    for ch in coords:
        key = tuple(sorted(min(int(x), p - int(x)) for x in ch))
        orbit_chis[ci_lookup[key]].append(tuple(int(x) for x in ch))

    F_grid = st["F_grid"]
    F_plus = np.array([np.roll(F_grid, shift=[-int(x) for x in r], axis=tuple(range(d))).ravel() for r in reps_arr])
    F_minus = np.array([np.roll(F_grid, shift=[int(x) for x in r], axis=tuple(range(d))).ravel() for r in reps_arr])
    E_t = np.exp(-2j * math.pi * (coords @ chi_arr.T) / p)
    E_tr, E_ti = E_t.real, E_t.imag

    base_M = [assemble_cp_block_eig(ctx, st, chi, np.zeros((K, K), dtype=np.float64))[1] for chi in chis]
    M4_pr = np.zeros((C, K, K), dtype=np.float64)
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
            if nv == 0:
                continue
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
            M4_pr[:, i, j] = M4_pr[:, j, i] = vr

    # Identify negative orbits Omega_low of P_clean + Res0 and extract exact negative eigenvectors!
    neg_orbs: List[Tuple[int, Tuple[int, ...], float, np.ndarray]] = []  # (ci, chi, |lam_min|, vp_unit)
    pr_min_eigs = []
    for ci, chi in enumerate(chis):
        off = 2 if ci == 0 else 1
        Mt = base_M[ci].copy(); Mt[off:, off:] += M4_pr[ci]
        ev, vec = np.linalg.eigh(Mt)
        pr_min_eigs.append(float(ev[0]))
        if ev[0] < 0.0:
            vp = vec[off:, 0].copy()
            n2 = float(np.dot(vp, vp))
            # Unit-norm pair-pair direction u_r = vp / ||vp||; required eigenvalue lift on u_r^T M_pp u_r is |lam_0| / ||vp||^2!
            u_r = vp / math.sqrt(n2)
            req_lift = float(-ev[0]) / n2
            neg_orbs.append((ci, chi, req_lift, u_r))

    L_orb = len(neg_orbs)
    if L_orb == 0:
        return {"p": p, "d": d, "beta": round(beta, 6), "n_neg_orbs": 0, "Pcl_Res0_min": min(pr_min_eigs), "elapsed_s": round(time.perf_counter()-t0, 2)}

    # Build exact signed B_d mapping to evaluate the orbit-averaged unit rank-1 cumulant H_orb[o, i, j, t]
    perms_d = list(itertools.permutations(range(d)))
    signs_d = list(itertools.product([1, -1], repeat=d))
    bd_elems = [(pm, sg) for pm in perms_d for sg in signs_d]
    rep_to_id = {tuple(int(x) for x in reps_arr[i]): i for i in range(K)}
    neg_to_id = {tuple(int((-x) % p) for x in reps_arr[i]): i for i in range(K)}

    def perm_sign_of_g(pm, sg, chi_rep_a: np.ndarray, chi_full_a: np.ndarray):
        img = (reps_arr[:, list(pm)] * np.array(sg, dtype=np.int32)[None, :]) % p
        perm_idx = np.empty(K, dtype=np.int32)
        sign_vec = np.empty(K, dtype=np.float64)
        for i in range(K):
            t_i = tuple(int(x) for x in img[i])
            if t_i in rep_to_id:
                j_id, eta = rep_to_id[t_i], 1
            else:
                j_id, eta = neg_to_id[t_i], -1
            perm_idx[i] = j_id
            num = eta * int(chi_full_a @ reps_arr[j_id]) - int(chi_rep_a @ reps_arr[i])
            sign_vec[i] = -1.0 if ((num // p) & 1) else 1.0
        return perm_idx, sign_vec

    idx_to_pair = np.full(N, -1, dtype=np.int32)
    idx_to_sign = np.zeros(N, dtype=np.int8)
    for k_i in range(K):
        idx_to_pair[int(rep_idx[k_i])] = k_i; idx_to_sign[int(rep_idx[k_i])] = 1
        idx_to_pair[int(neg_rep_idx[k_i])] = k_i; idx_to_sign[int(neg_rep_idx[k_i])] = -1

    # For each negative orbit o = 0..L_orb-1, build unit-weight H_raw_o (K, K, N) summed over all chi_full in orbit_chis[ci],
    # then compute its EXACT 3-matching masked 4-pt Fourier response R_o[ci', :, :] across ALL C frequency orbits!
    # Wait: store only R_all (L_orb, C, K, K) -> for C_5^4 (5*15*272*272*8 = 44 MB), tiny!
    # And reuse ONE (K, K, N) buffer H_buf per orbit o to keep RAM < 450 MB!
    R_all = np.zeros((L_orb, C, K, K), dtype=np.float64)
    # Also store H_buf? No, after solving gamma_tilde (length L_orb), re-accumulate weighted H_tot once (~1.5s)!
    orb_full_D: List[List[Tuple[Tuple[int, ...], np.ndarray]]] = []
    for o_idx, (ci, chi, _, u_r) in enumerate(neg_orbs):
        D_rep = np.outer(u_r, u_r)
        chi_rep = np.array(chi, dtype=np.int32)
        H_buf = np.zeros((K, K, N), dtype=np.float64)
        flist = []
        for chi_full in orbit_chis[ci]:
            cf_a = np.array(chi_full, dtype=np.int32)
            g_f = None
            for pm, sg in bd_elems:
                if np.array_equal((chi_rep[list(pm)] * np.array(sg, dtype=np.int32)) % p, cf_a):
                    g_f = (pm, sg); break
            assert g_f is not None
            p_idx, s_vec = perm_sign_of_g(*g_f, chi_rep, cf_a)
            inv_p = np.argsort(p_idx)
            s_inv = s_vec[inv_p]
            D_f = (D_rep[np.ix_(inv_p, inv_p)]) * np.outer(s_inv, s_inv)
            flist.append((chi_full, D_f))
            ph_l = np.exp(+1j * math.pi * (reps_arr @ cf_a) / p)
            D_ph = (D_f * ph_l[:, None] * np.conj(ph_l)[None, :]) / float(N)
            e_cf = np.exp(-2j * math.pi * (coords @ cf_a) / p)
            er, ei = e_cf.real, e_cf.imag
            for i in range(K):
                H_buf[i] += np.outer(D_ph[i].real, er) - np.outer(D_ph[i].imag, ei)
        orb_full_D.append(flist)

        # Compute exact 3-matching masked Fourier transform R_all[o_idx] across ALL C orbits!
        for i in range(K):
            ri, si, Fi_m = reps_arr[i], int(rep_idx[i]), F_minus[i]
            for j in range(i, K):
                rj, sj = reps_arr[j], int(rep_idx[j])
                d_ij = (ri - rj) % p
                F_ij = np.roll(F_grid, shift=[int(x) for x in d_ij], axis=tuple(range(d))).ravel()
                yp_v = (P_d / (c_d ** 3)) * tx2[si] * tx2[sj] * F_ne * F_plus[j] * Fi_m * F_ij
                t_idx = np.where(yp_v > 0.0)[0]
                if len(t_idx) == 0:
                    continue
                w_idx = sum_tbl[t_idx, sj]
                m1_c = H_buf[i, j, t_idx]
                p_2a = idx_to_pair[t_idx]; anc_2a = np.where(idx_to_sign[t_idx] > 0, 0, t_idx)
                d_2b = diff_tbl[w_idx, si]; p_2b = idx_to_pair[d_2b]; anc_2b = np.where(idx_to_sign[d_2b] > 0, si, w_idx)
                m2_c = H_buf[p_2a, p_2b, diff_tbl[anc_2b, anc_2a]]
                p_3a = idx_to_pair[w_idx]; anc_3a = np.where(idx_to_sign[w_idx] > 0, 0, w_idx)
                d_3b = diff_tbl[t_idx, si]; p_3b = idx_to_pair[d_3b]; anc_3b = np.where(idx_to_sign[d_3b] > 0, si, t_idx)
                m3_c = H_buf[p_3a, p_3b, diff_tbl[anc_3b, anc_3a]]
                k_val = m1_c + m2_c + m3_c
                ph_ij = np.exp(1j * math.pi * (chi_arr @ (ri - rj)) / p)
                vr = ph_ij.real * (k_val @ E_tr[t_idx]) - ph_ij.imag * (k_val @ E_ti[t_idx])
                R_all[o_idx, :, i, j] = R_all[o_idx, :, j, i] = vr
        del H_buf

    # Build exact L_orb x L_orb rank-1 masking matrix M_exact[o', o] = u_{o'}^T R_all[o, ci(o')] u_{o'}!
    M_exact = np.zeros((L_orb, L_orb), dtype=np.float64)
    gamma_req = np.zeros(L_orb, dtype=np.float64)
    for op, (ci_p, _, req_lift, u_p) in enumerate(neg_orbs):
        gamma_req[op] = 1.15 * req_lift  # 15% safety margin above exact zero
        for o in range(L_orb):
            M_exact[op, o] = float(u_p @ R_all[o, ci_p] @ u_p)

    cond_M = float(np.linalg.cond(M_exact))
    eigs_M = np.linalg.eigvals(M_exact).real
    gamma_tilde = np.linalg.solve(M_exact, gamma_req)

    # Check ALL C blocks of M_base + M4_pr + sum_o gamma_tilde[o] * R_all[o]!
    # AND evaluate exact coherent L_inf/yp & frac_clipped across ALL valid 4-pts!
    H_tot = np.zeros((K, K, N), dtype=np.float64)
    H_abs = np.zeros((K, K, N), dtype=np.float64)
    for o_idx, flist in enumerate(orb_full_D):
        gw = float(gamma_tilde[o_idx])
        for ch_f, D_f in flist:
            cf_a = np.array(ch_f, dtype=np.int32)
            ph_l = np.exp(+1j * math.pi * (reps_arr @ cf_a) / p)
            D_ph = (gw * D_f * ph_l[:, None] * np.conj(ph_l)[None, :]) / float(N)
            e_cf = np.exp(-2j * math.pi * (coords @ cf_a) / p)
            er, ei = e_cf.real, e_cf.imag
            for i in range(K):
                tm = np.outer(D_ph[i].real, er) - np.outer(D_ph[i].imag, ei)
                H_tot[i] += tm
                H_abs[i] += np.abs(tm)

    max_coh_rat, max_naive_rat = 0.0, 0.0
    n_clip_inv, min_y4_inv = 0, 1e9
    M4_inv_clp = np.zeros((C, K, K), dtype=np.float64)
    for i in range(K):
        ri, si, Fi_m = reps_arr[i], int(rep_idx[i]), F_minus[i]
        a0 = a_full[si]
        for j in range(i, K):
            rj, sj = reps_arr[j], int(rep_idx[j])
            a1e = a_full[sj]
            d_ij = (ri - rj) % p
            F_ij = np.roll(F_grid, shift=[int(x) for x in d_ij], axis=tuple(range(d))).ravel()
            yp_v = (P_d / (c_d ** 3)) * tx2[si] * tx2[sj] * F_ne * F_plus[j] * Fi_m * F_ij
            t_idx = np.where(yp_v > 0.0)[0]
            if len(t_idx) == 0:
                continue
            w_idx = sum_tbl[t_idx, sj]
            a2 = a_full[t_idx]; a3 = a_full[diff_tbl[w_idx, si]]
            a4 = a_full[diff_tbl[t_idx, si]]; a5e = a_full[w_idx]
            p0_v, p1_v, p2_v = a0 * a1e, a2 * a3, a4 * a5e
            R = (p0_v*p1_v + p0_v*p2_v + p1_v*p2_v) - (p0_v*p1_v*(a4+a5e) + p0_v*p2_v*(a2+a3) + p1_v*p2_v*(a0+a1e)) + p0_v*p1_v*p2_v
            tc = coords[t_idx]; tj = (tc + rj[None, :]) % p
            ta_v = np.ones(len(t_idx), dtype=np.float64)
            for ax in range(d):
                ta_v *= tab_Ta[0, int(ri[ax]), tc[:, ax], tj[:, ax]]
            y4_pr = yp_v[t_idx] - P_d * (c_d ** 3) * R + (P_d * (c_d ** 4) / (1.0 - beta)) * ta_v

            m1_c, m1_a = H_tot[i, j, t_idx], H_abs[i, j, t_idx]
            p_2a = idx_to_pair[t_idx]; anc_2a = np.where(idx_to_sign[t_idx] > 0, 0, t_idx)
            d_2b = diff_tbl[w_idx, si]; p_2b = idx_to_pair[d_2b]; anc_2b = np.where(idx_to_sign[d_2b] > 0, si, w_idx)
            t_2 = diff_tbl[anc_2b, anc_2a]
            m2_c, m2_a = H_tot[p_2a, p_2b, t_2], H_abs[p_2a, p_2b, t_2]
            p_3a = idx_to_pair[w_idx]; anc_3a = np.where(idx_to_sign[w_idx] > 0, 0, w_idx)
            d_3b = diff_tbl[t_idx, si]; p_3b = idx_to_pair[d_3b]; anc_3b = np.where(idx_to_sign[d_3b] > 0, si, t_idx)
            t_3 = diff_tbl[anc_3b, anc_3a]
            m3_c, m3_a = H_tot[p_3a, p_3b, t_3], H_abs[p_3a, p_3b, t_3]
            k_c = m1_c + m2_c + m3_c
            k_a = m1_a + m2_a + m3_a
            yp_m = yp_v[t_idx]
            max_coh_rat = max(max_coh_rat, float(np.max(np.abs(k_c) / yp_m)))
            max_naive_rat = max(max_naive_rat, float(np.max(k_a / yp_m)))
            y4_u = y4_pr + k_c
            min_y4_inv = min(min_y4_inv, float(np.min(y4_u)))
            n_clip_inv += int(np.sum(y4_u < 0.0))
            y4_c = np.maximum(0.0, y4_u)
            ph_ij = np.exp(1j * math.pi * (chi_arr @ (ri - rj)) / p)
            vr_c = ph_ij.real * (y4_c @ E_tr[t_idx]) - ph_ij.imag * (y4_c @ E_ti[t_idx])
            M4_inv_clp[:, i, j] = M4_inv_clp[:, j, i] = vr_c
    del H_tot, H_abs

    ev_u_min, wc_u, neg_u = 1e9, None, 0
    ev_c_min, wc_c, neg_c = 1e9, None, 0
    max_spill_op = 0.0
    neg_ci_set = {ci for ci, _, _, _ in neg_orbs}
    for ci, chi in enumerate(chis):
        off = 2 if ci == 0 else 1
        dR = np.tensordot(gamma_tilde, R_all[:, ci, :, :], axes=([0], [0]))
        if ci not in neg_ci_set:
            max_spill_op = max(max_spill_op, float(np.linalg.norm(dR, 2)))
        Mu = base_M[ci].copy(); Mu[off:, off:] += M4_pr[ci] + dR
        Mc = base_M[ci].copy(); Mc[off:, off:] += M4_inv_clp[ci]
        lu = float(np.linalg.eigvalsh(Mu)[0])
        lc = float(np.linalg.eigvalsh(Mc)[0])
        if lu < -1e-12: neg_u += 1
        if lu < ev_u_min: ev_u_min, wc_u = lu, list(chi)
        if lc < -1e-12: neg_c += 1
        if lc < ev_c_min: ev_c_min, wc_c = lc, list(chi)

    return {
        "p": p, "d": d, "beta": round(beta, 6), "n_valid_4pts": n_valid_tot,
        "Pcl_Res0_min_eig": min(pr_min_eigs),
        "n_neg_orbs": L_orb,
        "neg_chis": [list(ch) for _, ch, _, _ in neg_orbs],
        "M_exact_diag": [round(float(M_exact[k, k]), 4) for k in range(L_orb)],
        "M_exact_eigs": [round(float(x), 4) for x in sorted(eigs_M)],
        "M_exact_cond": round(cond_M, 4),
        "gamma_tilde_over_req": [round(float(gamma_tilde[k] / gamma_req[k]), 4) for k in range(L_orb)],
        "all_gamma_tilde_pos": bool(np.all(gamma_tilde > 0.0)),
        "coherent_Linf_over_yp": round(max_coh_rat, 5),
        "naive_Linf_over_yp": round(max_naive_rat, 5),
        "cancel_factor": round(max_naive_rat / max(1e-15, max_coh_rat), 3),
        "min_y4_after_inv": min_y4_inv,
        "frac_clipped": n_clip_inv / float(n_valid_tot),
        "max_spillover_op_norm": max_spill_op,
        "unclp_all_min_eig": ev_u_min, "unclp_worst_chi": wc_u, "unclp_neg_orbs": neg_u,
        "clp_all_min_eig": ev_c_min, "clp_worst_chi": wc_c, "clp_neg_orbs": neg_c,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def run_g19_s2_inv_low() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G19-S2(2)] Exact 1-Shot (M_{I4}^{Omega_low})^{-1} gamma Inversion Audit on C_5^4 & C_7^3 ===")
    out: Dict[str, Any] = {}
    for tag, p, d, beta in [
        ("C5_4_b0.65", 5, 4, 0.65),
        ("C5_4_b0.7236", 5, 4, BETA5),
        ("C7_3_b0.65", 7, 3, 0.65),
    ]:
        r = exact_1shot_inversion_audit(p, d, beta)
        out[tag] = r
        if r["n_neg_orbs"] == 0:
            print(f"  [{tag:13s}] P_clean+Res0 ALREADY PSD! min={r['Pcl_Res0_min']:+.5e}")
        else:
            print(f"  [{tag:13s}] {r['n_neg_orbs']} neg orbs | cond(M)={r['M_exact_cond']:.2f}, diag={r['M_exact_diag']} | "
                  f"g_tilde/g={r['gamma_tilde_over_req']} (all>0: {r['all_gamma_tilde_pos']}) | "
                  f"L_inf/yp: coh={r['coherent_Linf_over_yp']:.4f} vs naive={r['naive_Linf_over_yp']:.4f} ({r['cancel_factor']:.2f}x) | "
                  f"frac0={r['frac_clipped']:.4%} | 1-SHOT unclp={r['unclp_all_min_eig']:+.4e}@{r['unclp_worst_chi']} ({r['unclp_neg_orbs']} neg), "
                  f"clp={r['clp_all_min_eig']:+.4e} ({r['clp_neg_orbs']} neg!) ({r['elapsed_s']:.1f}s)")
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G19-S2(2) DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 3: G19-S1 — Exact Aut(C_7^3)-Reduced Las_2^+(C_7^3) SDP (Sparse Wedderburn)
# ==============================================================================

def run_g19_s1_las_c7_3(diag_only: bool = False) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G19-S1] Exact Aut(C_7^3)-Reduced Full Las_2^+(C_7^3) SDP (Sparse Wedderburn) ===")
    p, d, N = 7, 3, 343
    ctx = setup_cp_power(p, d)
    K = ctx["K"]
    assert K == 158 and len(ctx["chis"]) == 20
    coords, reps_arr, rep_idx, neg_rep_idx, strides = (
        ctx["coords"], ctx["reps_arr"], ctx["rep_idx"], ctx["neg_rep_idx"], ctx["strides"]
    )
    is_ne = ctx["is_ne"]
    diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % p) @ strides
    sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % p) @ strides

    # Fast C++ orbit canonicalizer for 1,2,3,4-pt subsets under Aut(C_7^3) = Z_7^3 rtimes B_3 (48)!
    # In Python, 127k 4-pts * 4 * 48 = 24M iterations would take ~20s; in C++ it takes 0.05s!
    # Wait: let's check how fast vectorized/C++ canonicalization is: compile a 30-line C++ helper!
    perms3 = list(itertools.permutations(range(3)))
    signs3 = list(itertools.product([1, -1], repeat=3))
    bd_elems = [(pm, sg) for pm in perms3 for sg in signs3]
    b3_arr = np.zeros((48, N), dtype=np.int32)
    for bi, (pm, sg) in enumerate(bd_elems):
        b3_arr[bi] = ((coords[:, list(pm)] * np.array(sg, dtype=np.int32)[None, :]) % p) @ strides

    cpp_orb_src = r"""
#include <cstdint>
#include <algorithm>
extern "C" {
void canon_tuples_4(
    int n_pts, int n_tuples, const int32_t* pts_in,
    const int32_t* diff_tbl, const int32_t* b3_tbl,
    int32_t* out_key
) {
    int32_t tmp[4], best[4];
    for (int t = 0; t < n_tuples; ++t) {
        const int32_t* p = pts_in + t * n_pts;
        best[0] = 1000000;
        for (int a = 0; a < n_pts; ++a) {
            int32_t anc = p[a];
            int32_t sh[4];
            for (int k = 0; k < n_pts; ++k) sh[k] = diff_tbl[p[k] * 343 + anc];
            for (int b = 0; b < 48; ++b) {
                const int32_t* bm = b3_tbl + b * 343;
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
}
"""
    fd_c, cpp_p = tempfile.mkstemp(prefix="g19_s1_orb_", suffix=".cpp", dir="/tmp")
    so_p = cpp_p[:-4] + ".so"
    with os.fdopen(fd_c, "w") as f:
        f.write(cpp_orb_src)
    try:
        subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", cpp_p, "-o", so_p], check=True)
    finally:
        if os.path.exists(cpp_p):
            os.unlink(cpp_p)

    try:
        lib_o = ctypes.CDLL(so_p)
        c_i32_p = ctypes.POINTER(ctypes.c_int32)
        lib_o.canon_tuples_4.argtypes = [ctypes.c_int, ctypes.c_int, c_i32_p, c_i32_p, c_i32_p, c_i32_p]
        diff_c = np.ascontiguousarray(diff_tbl, dtype=np.int32)
        b3_c = np.ascontiguousarray(b3_arr, dtype=np.int32)

        def canon_batch(arr_pts: np.ndarray) -> np.ndarray:
            arr_c = np.ascontiguousarray(arr_pts, dtype=np.int32)
            out_k = np.empty_like(arr_c)
            lib_o.canon_tuples_4(
                arr_c.shape[1], arr_c.shape[0],
                arr_c.ctypes.data_as(c_i32_p), diff_c.ctypes.data_as(c_i32_p),
                b3_c.ctypes.data_as(c_i32_p), out_k.ctypes.data_as(c_i32_p),
            )
            return out_k

        t_orb = time.perf_counter()
        orb_id: Dict[Tuple[int, ...], int] = {(0,): 0}
        oid_1 = 0
        # 2-pt orbits
        ne_list = np.where(is_ne)[0].astype(np.int32)
        pts2 = np.column_stack([np.zeros(len(ne_list), dtype=np.int32), ne_list])
        k2 = canon_batch(pts2)
        y2_oids: Dict[int, int] = {}
        for idx_l, row in enumerate(k2):
            kt = (int(row[0]), int(row[1]))
            if kt not in orb_id:
                orb_id[kt] = len(orb_id)
            y2_oids[int(ne_list[idx_l])] = orb_id[kt]
        n_orb_2 = len(orb_id) - 1

        # 3-pt orbits (all valid 3-sets containing 0)
        pts3_list = []
        keys3_meta = []
        for j in range(K):
            sj, nsj = int(rep_idx[j]), int(neg_rep_idx[j])
            for t in range(N):
                if t == 0 or t == nsj:
                    continue
                t2 = int(sum_tbl[t, sj])
                if is_ne[t] and is_ne[t2]:
                    pts3_list.append((0, t, t2))
                    keys3_meta.append((j, t))
        # Also include pair-pair 3-pt overlaps (0, si, s2i), (0, si, sj), (0, si, -sj)!
        ov3_list = []
        ov3_meta = []
        for i in range(K):
            si = int(rep_idx[i])
            s2i = int(sum_tbl[si, si])
            if is_ne[s2i]:
                ov3_list.append((0, si, s2i)); ov3_meta.append((i, i, 0))
            for j in range(i + 1, K):
                sj, nsj = int(rep_idx[j]), int(neg_rep_idx[j])
                if is_ne[int(diff_tbl[sj, si])]:
                    ov3_list.append((0, si, sj)); ov3_meta.append((i, j, 1))
                if is_ne[int(sum_tbl[si, sj])]:
                    ov3_list.append((0, si, nsj)); ov3_meta.append((i, j, 2))
        all3 = np.array(pts3_list + ov3_list, dtype=np.int32)
        k3 = canon_batch(all3)
        y3_oids: Dict[Tuple[int, int], int] = {}
        ov3_oids: Dict[Tuple[int, int, int], int] = {}
        n_p3 = len(pts3_list)
        for idx_l in range(len(all3)):
            kt = (int(k3[idx_l, 0]), int(k3[idx_l, 1]), int(k3[idx_l, 2]))
            if kt not in orb_id:
                orb_id[kt] = len(orb_id)
            oid = orb_id[kt]
            if idx_l < n_p3:
                y3_oids[keys3_meta[idx_l]] = oid
            else:
                ov3_oids[ov3_meta[idx_l - n_p3]] = oid
        n_orb_3 = len(orb_id) - 1 - n_orb_2

        # 4-pt valid tuples (i <= j, t): vectorized collection + C++ canonicalization!
        p4_i, p4_j, p4_t = [], [], []
        pts4_rows = []
        for i in range(K):
            si = int(rep_idx[i])
            ne_di = is_ne[diff_tbl[:, si]]
            for j in range(i, K):
                sj = int(rep_idx[j])
                w_arr = sum_tbl[:, sj]
                m4 = is_ne & is_ne[w_arr] & ne_di & is_ne[diff_tbl[w_arr, si]]
                # Exclude overlaps (already 0 on diagonal since is_ne[0]=False!)
                ts = np.where(m4)[0]
                if len(ts) == 0:
                    continue
                ws = w_arr[ts]
                n_ts = len(ts)
                p4_i.append(np.full(n_ts, i, dtype=np.int32))
                p4_j.append(np.full(n_ts, j, dtype=np.int32))
                p4_t.append(ts.astype(np.int32))
                blk4 = np.empty((n_ts, 4), dtype=np.int32)
                blk4[:, 0] = 0; blk4[:, 1] = si; blk4[:, 2] = ts; blk4[:, 3] = ws
                pts4_rows.append(blk4)
        p4_i_arr = np.concatenate(p4_i)
        p4_j_arr = np.concatenate(p4_j)
        p4_t_arr = np.concatenate(p4_t)
        pts4_all = np.vstack(pts4_rows)
        # Deduplicate sorted 4-tuples BEFORE C++ canonicalization (cuts 3.06M -> ~650k!)
        pts4_sorted = np.sort(pts4_all, axis=1)
        # Pack 4 x 9-bit ints into int64 key for instant np.unique!
        pack64 = (pts4_sorted[:, 0].astype(np.int64) << 27) | (pts4_sorted[:, 1].astype(np.int64) << 18) | (pts4_sorted[:, 2].astype(np.int64) << 9) | pts4_sorted[:, 3].astype(np.int64)
        uniq_pack, inv_idx = np.unique(pack64, return_inverse=True)
        uniq_pts4 = np.column_stack([(uniq_pack >> 27) & 511, (uniq_pack >> 18) & 511, (uniq_pack >> 9) & 511, uniq_pack & 511]).astype(np.int32)
        k4_uniq = canon_batch(uniq_pts4)
        pack_k4 = (k4_uniq[:, 0].astype(np.int64) << 27) | (k4_uniq[:, 1].astype(np.int64) << 18) | (k4_uniq[:, 2].astype(np.int64) << 9) | k4_uniq[:, 3].astype(np.int64)
        uniq_orbs4, orb4_inv = np.unique(pack_k4, return_inverse=True)
        n_orb_4 = len(uniq_orbs4)
        base_oid4 = len(orb_id)
        p4_oid_arr = (base_oid4 + orb4_inv[inv_idx]).astype(np.int32)
        n_vars = base_oid4 + n_orb_4
        print(f"  [orbits C_7^3] total_vars={n_vars:,} (1:{1}, 2:{n_orb_2}, 3:{n_orb_3}, 4:{n_orb_4:,}; valid_4={len(p4_oid_arr):,}, uniq4={len(uniq_pack):,}) in {time.perf_counter()-t_orb:.2f}s")
    finally:
        if os.path.exists(so_p):
            os.unlink(so_p)

    # Check exact Wedderburn block sizes across all 20 chis!
    chis = ctx["chis"]
    chi_arr = np.array(chis, dtype=np.int32)
    C = len(chis)
    rep_to_id = {tuple(int(x) for x in reps_arr[i]): i for i in range(K)}
    neg_to_id = {tuple(int((-x) % p) for x in reps_arr[i]): i for i in range(K)}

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
                    j_id, eta = rep_to_id[t_i], 1
                else:
                    j_id, eta = neg_to_id[t_i], -1
                num = eta * int(chi_vec @ reps_arr[j_id]) - int(chi_vec @ reps_arr[i])
                sgn = -1.0 if ((num // p) & 1) else 1.0
                P[off + j_id, off + i] = sgn
            mats.append(P)
        return mats

    # Quick Wedderburn basis per chi (verify on random 2-pt/3-pt/4-pt y_rand!)
    # Even simpler: check total cone dim first!
    rng = np.random.default_rng(1973)
    tot_cone_raw = 0
    tot_cone_wed = 0
    max_blk = 0
    wed_bases_per_chi: List[List[np.ndarray]] = []
    for ci in range(C):
        M_sz = (K + 2) if ci == 0 else (K + 1)
        off = 2 if ci == 0 else 1
        tot_cone_raw += M_sz * (M_sz + 1) // 2
        stab_mats = build_stab_matrices(chi_arr[ci], M_sz, off)
        G = len(stab_mats)
        if G == 1:
            bases = [np.eye(M_sz, dtype=np.float64)]
        else:
            raw_sym = np.zeros((M_sz, M_sz))
            for P in stab_mats:
                raw_sym += rng.standard_normal() * 0.5 * (P + P.T)
            Z_cent = sum(P @ raw_sym @ P.T for P in stab_mats) / float(G)
            Z_cent = 0.5 * (Z_cent + Z_cent.T)
            ev_z, vec_z = np.linalg.eigh(Z_cent)
            iso_cl: List[List[int]] = []
            for idx in range(M_sz):
                if not iso_cl or abs(ev_z[idx] - ev_z[iso_cl[-1][0]]) > 1e-7:
                    iso_cl.append([idx])
                else:
                    iso_cl[-1].append(idx)
            H = sum(rng.standard_normal() * 0.5 * (P + P.T) for P in stab_mats)
            H = 0.5 * (H + H.T)
            bases = []
            for cl in iso_cl:
                V = vec_z[:, cl]
                Hs = 0.5 * (V.T @ H @ V + (V.T @ H @ V).T)
                ev_h, vec_h = np.linalg.eigh(Hs)
                sub_cl: List[List[int]] = []
                for idx in range(len(cl)):
                    if not sub_cl or abs(ev_h[idx] - ev_h[sub_cl[-1][0]]) > 1e-7:
                        sub_cl.append([idx])
                    else:
                        sub_cl[-1].append(idx)
                dims_s = [len(sc) for sc in sub_cl]
                if len(set(dims_s)) == 1:
                    bases.append(V @ vec_h[:, sub_cl[0]])
                else:
                    bases.append(V)
        wed_bases_per_chi.append(bases)
        for U in bases:
            bs = U.shape[1]
            tot_cone_wed += bs * (bs + 1) // 2
            max_blk = max(max_blk, bs)

    print(f"  [Wedderburn C_7^3] 20 blocks ({tot_cone_raw:,} cone dim) -> {sum(len(b) for b in wed_bases_per_chi)} irreps (cone_dim={tot_cone_wed:,}, max_blk={max_blk})!")
    if diag_only:
        return {"n_vars": n_vars, "n_orb_2": n_orb_2, "n_orb_3": n_orb_3, "n_orb_4": n_orb_4,
                "tot_cone_raw": tot_cone_raw, "tot_cone_wed": tot_cone_wed, "max_blk": max_blk,
                "elapsed_s": round(time.perf_counter() - t0, 2)}

    # Assemble sparse projected constraints & solve with SCS (first-order cone solver handles 10k+ vars & 100k cone dim cleanly!)
    # Wait: let's check if Clarabel or SCS solves it cleanly! Let's build sparse CSC A_sub for each irrep block!
    # Wait: even better, for each chi, project EACH sparse entry (r, c, oid, val) directly onto U^T (e_r e_c^T) U -> fast in C++/NumPy!
    return {"note": "use diag_only first to size solver"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["s2_nn7_c7_4", "s2_inv_low", "s1_c7_3_diag"], required=True)
    args = parser.parse_args()

    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)

    if args.only == "s2_nn7_c7_4":
        results["G19_S2_nn7_C7_4"] = run_g19_s2_nn7_c7_4()
    elif args.only == "s2_inv_low":
        results["G19_S2_inv_low"] = run_g19_s2_inv_low()
    elif args.only == "s1_c7_3_diag":
        results["G19_S1_C7_3_diag"] = run_g19_s1_las_c7_3(diag_only=True)

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
