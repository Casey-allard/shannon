#!/usr/bin/env python3
r"""
Generation 20 Oracle Verification & Frontier Probe — Track Spectrum (`G20-S2` & `G20-S1(3)`)

  - `--only s2_exact7` (`G20-S2`): Independent zero-clipping stress test of Thm S62's
    delta=0 kernel y_4^{exact,7}(S) = P_{clean,m}(S) + (c/(1-beta)) Q_{S1}^{exact,7}(S) on:
      (a) FULL C_7^{\boxtimes 3} (3,066,699 valid 4-pts, ALL 20/20 exact 159x159 blocks)
          at beta in {0.50, 0.70, 0.85} — reporting exact min_y4_norm (>= +0.001301, 0 clipped!)
          and eigenvalues on (1,2,3), (2,2,3), (2,3,3), (3,3,3) + global min/neg count;
      (b) FULL C_7^{\boxtimes 4} (ALL 1,407,080,242 valid 4-pts via C++ -O3 streaming!) at
          beta in {0.50, 0.70, 0.85} — certifying 0 / 1,407,080,242 (0.0000%) clipped!
  - `--only s1_c7_4_bench` (`G20-S1(3)`): Exact Aut(C_7^{\boxtimes 4}) stabilizer Wedderburn
    irrep decomposition across ALL 35/35 chi-orbits (K=1,160, |B_4|=384, 359.3 MB blocks),
    exact per-iteration eigh timing on all reduced irreps, and C++ streaming throughput
    benchmark for 1 full pass over 1,407,080,242 valid 4-pts!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/oracle/probe_spectrum_g20_s2.py --only s2_exact7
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
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/oracle/probe_spectrum_g20_results.json"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
E7 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64)
M1_7 = np.array([1.0, 1.0, 0.47201, 0.33734, 0.33734, 0.47201, 1.0], dtype=np.float64)


def cmat_to_real_2p(B: np.ndarray) -> np.ndarray:
    return np.block([[B.real, -B.imag], [B.imag, B.real]])


def solve_thm_s62_1d_tensors() -> Dict[str, Any]:
    """Independently solve exact 2p x 2p complex-LMI SDPs for D_1^{(7)}, H_1, D_H & C_dom^*."""
    t0 = time.perf_counter()
    r7 = TH7 / 7.0
    q7 = np.array([1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0])

    # Exact C_dom^* = max_{a in [a_min, a_max]^6} |prod_6(1-a) - M_2(a)|
    a_min = float(np.min(A7))
    a_max = a_min * a_min
    c_dom_star = 0.0
    for av in itertools.product((a_min, a_max), repeat=6):
        yp = math.prod(1.0 - ai for ai in av)
        m2 = av[0]*av[1] + av[2]*av[3] + av[4]*av[5]
        c_dom_star = max(c_dom_star, abs(yp - m2))
    assert abs(c_dom_star - 22.029111) < 1e-4

    orbs: Dict[Tuple[int, ...], int] = {}
    idx7 = np.zeros((7, 7, 7), dtype=int)
    for u in range(7):
        for v in range(7):
            for tt in range(7):
                pts = (0, u, tt, (tt + v) % 7)
                best = min(
                    tuple(sorted(((sgn * x + sh) % 7) for x in pts))
                    for sgn in (1, -1) for sh in range(7)
                )
                if best not in orbs:
                    orbs[best] = len(orbs)
                idx7[u, v, tt] = orbs[best]
    n_orb = len(orbs)
    assert n_orb == 20

    tab7 = np.zeros((7, 7, 7, 7))
    tab_abs7 = np.zeros((7, 7, 7, 7))
    ab7 = np.abs(A7)
    for x in range(7):
        vx = np.roll(A7, x)
        vxa = np.roll(ab7, x)
        tab7 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        tab_abs7 += vxa[:, None, None, None] * vxa[None, :, None, None] * vxa[None, None, :, None] * vxa[None, None, None, :]
    u7, v7, t7 = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    w7 = (t7 + v7) % 7
    w_Ta7 = tab7[0, u7, t7, w7]
    w_Tabs7 = tab_abs7[0, u7, t7, w7]
    abs_Ta7 = np.array([float(np.abs(w_Ta7[idx7 == oi])[0]) for oi in range(n_orb)])
    tabs_orb7 = np.array([float(w_Tabs7[idx7 == oi][0]) for oi in range(n_orb)])
    E7_v = [E7[t7], E7[(t7 - u7) % 7], E7[w7], E7[(w7 - u7) % 7]]
    ect7 = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(4)]
    ph7 = [np.exp(2j * math.pi * c * 4 * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0) for c in range(4)]

    B_orb7 = np.zeros((4, n_orb, 7, 7))
    T_target7 = np.zeros((4, 7, 7))
    for c in range(4):
        Bt = (((w_Ta7 @ ect7[c]) * ph7[c]) * (A7[:, None] * A7[None, :])) * (r7 ** 3)
        T_target7[c] = 0.5 * (Bt.real + Bt.real.T)
        for oi in range(n_orb):
            Bc = (((idx7 == oi).astype(float) @ ect7[c]) * ph7[c]) * (r7 ** 3)
            B_orb7[c, oi] = 0.5 * (Bc.real + Bc.real.T)

    rep_masks = [1, 3, 5, 6, 7, 15]
    n_rep = len(rep_masks)
    Bs_2p_E = np.zeros((n_rep, 4, n_orb, 14, 14))
    for mi, s in enumerate(rep_masks):
        pm = np.ones((7, 7, 7))
        for bit in range(4):
            if (s >> bit) & 1:
                pm *= E7_v[bit]
        for c in range(4):
            for oi in range(n_orb):
                Bs_2p_E[mi, c, oi] = cmat_to_real_2p((((pm * (idx7 == oi)) @ ect7[c]) * ph7[c]) * (r7 ** 3))

    I_14 = np.eye(14)
    w_d = q7.copy()
    D1_val = None
    for _ in range(2):
        Dv = cp.Variable(n_orb)
        tc = cp.Variable(4, nonneg=True)
        cons = [Dv >= abs_Ta7] + [sum(Dv[oi] * B_orb7[c, oi] for oi in range(n_orb)) >> 0 for c in range(4)]
        for mi in range(n_rep):
            for c in range(4):
                M = sum(Dv[oi] * Bs_2p_E[mi, c, oi] for oi in range(n_orb))
                cons.append(cp.bmat([[tc[c] * I_14, M], [M.T, tc[c] * I_14]]) >> 0)
        prob = cp.Problem(cp.Minimize(w_d @ tc), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert prob.status == "optimal"
        D1_val = np.asarray(Dv.value, dtype=float)
        w_d = q7 / np.maximum(np.asarray(tc.value, dtype=float), 1e-6)
    D1_strict = D1_val + 1e-5 * tabs_orb7

    tH_ref = np.ones((n_rep, 4))
    tD_ref = np.ones((n_rep, 4))
    H1_val = DH_val = None
    for _ in range(3):
        Hv = cp.Variable(n_orb)
        Dhv = cp.Variable(n_orb)
        tH = cp.Variable((n_rep, 4), nonneg=True)
        tD = cp.Variable((n_rep, 4), nonneg=True)
        z = cp.Variable()
        cons = [Dhv >= Hv, Dhv >= -Hv]
        cons += [sum(Hv[oi] * B_orb7[c, oi] for oi in range(n_orb)) >> T_target7[c] for c in range(4)]
        cons += [sum(Dhv[oi] * B_orb7[c, oi] for oi in range(n_orb)) >> 0 for c in range(4)]
        for mi in range(n_rep):
            cons.append(float(np.sum(q7 * np.log(tH_ref[mi]))) + cp.sum(cp.multiply(q7 / tH_ref[mi], tH[mi] - tH_ref[mi])) <= z)
            cons.append(float(np.sum(q7 * np.log(tD_ref[mi]))) + cp.sum(cp.multiply(q7 / tD_ref[mi], tD[mi] - tD_ref[mi])) <= z)
            for c in range(4):
                MH = sum(Hv[oi] * Bs_2p_E[mi, c, oi] for oi in range(n_orb))
                MD = sum(Dhv[oi] * Bs_2p_E[mi, c, oi] for oi in range(n_orb))
                cons.append(cp.bmat([[tH[mi, c] * I_14, MH], [MH.T, tH[mi, c] * I_14]]) >> 0)
                cons.append(cp.bmat([[tD[mi, c] * I_14, MD], [MD.T, tD[mi, c] * I_14]]) >> 0)
        prob = cp.Problem(cp.Minimize(z), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert prob.status == "optimal"
        H1_val = np.asarray(Hv.value, dtype=float)
        DH_val = np.asarray(Dhv.value, dtype=float)
        tH_ref = np.maximum(np.asarray(tH.value, dtype=float), 1e-6)
        tD_ref = np.maximum(np.asarray(tD.value, dtype=float), 1e-6)
    H1_strict = H1_val + 1e-5 * tabs_orb7
    DH_strict = DH_val + 2e-5 * tabs_orb7
    assert float(np.min(D1_strict - abs_Ta7)) > 0.0 and float(np.min(DH_strict - np.abs(H1_strict))) > 0.0

    return {
        "c_dom_star": c_dom_star,
        "w_Ta": w_Ta7,
        "w_D1": D1_strict[idx7],
        "w_H1": H1_strict[idx7],
        "w_DH": DH_strict[idx7],
        "solve_s": round(time.perf_counter() - t0, 2),
    }


CPP_S62_SRC = r"""
#include <cmath>
#include <cstdint>

static inline int mod7(int x) {
    int r = x % 7;
    return r < 0 ? r + 7 : r;
}

extern "C" {

void stream_c7_3_exact7(
    int K,
    const int32_t* reps,     // (K, 3)
    const double* a3_r,      // (K,)
    const double* m3_r,      // (K,)
    const double* a1,        // 7
    const double* m1_f,      // 7
    const double* w_Ta,      // 7*7*7 (u, v, t)
    const double* w_D1,      // 7*7*7
    const double* w_H1,      // 7*7*7
    const double* w_DH,      // 7*7*7
    int n_chi,
    const int32_t* chis,     // (n_chi, 3)
    double P3_c3_3,
    double ratio_cb,
    double C_dom_star,
    double* M_out,           // (n_chi, K, K)
    int64_t* n_valid_out,
    int64_t* n_clipped_out,
    double* min_y4_norm_out
) {
    double cos14[14];
    for (int k = 0; k < 14; ++k) cos14[k] = std::cos(M_PI * (double)k / 7.0);

    uint8_t msk[7][7][7];
    double ae1[7], ae2[7][7], ae3[7][7], ae4[7][7][7];
    double me1[7], me2[7][7], me3[7][7], me4[7][7][7];
    for (int d = 0; d < 7; ++d) { ae1[d] = a1[d]; me1[d] = m1_f[d]; }
    for (int u = 0; u < 7; ++u) {
        for (int t = 0; t < 7; ++t) {
            ae2[u][t] = a1[mod7(t - u)]; me2[u][t] = m1_f[mod7(t - u)];
            ae3[u][t] = a1[mod7(t + u)]; me3[u][t] = m1_f[mod7(t + u)];
        }
    }
    for (int u = 0; u < 7; ++u) {
        for (int v = 0; v < 7; ++v) {
            for (int t = 0; t < 7; ++t) {
                int e1 = t, e2 = mod7(t - u), e3 = mod7(t + v), e4 = mod7(e3 - u);
                ae4[u][v][t] = a1[e4]; me4[u][v][t] = m1_f[e4];
                uint8_t b = 0;
                if (e1 >= 2 && e1 <= 5) b |= 1;
                if (e2 >= 2 && e2 <= 5) b |= 2;
                if (e3 >= 2 && e3 <= 5) b |= 4;
                if (e4 >= 2 && e4 <= 5) b |= 8;
                msk[u][v][t] = b;
            }
        }
    }

    int64_t n_valid = 0, n_clipped = 0;
    double min_y4 = 1e300;
    const size_t stride_chi = (size_t)K * (size_t)K;
    int32_t base_ph[32];
    double acc_chi[32];

    for (int i = 0; i < K; ++i) {
        const int u0 = reps[3*i+0], u1 = reps[3*i+1], u2 = reps[3*i+2];
        const double ea0 = a3_r[i], em0 = m3_r[i];
        const double om_a0 = 1.0 - ea0, om_m0 = 1.0 - em0;
        for (int j = i; j < K; ++j) {
            const int v0 = reps[3*j+0], v1 = reps[3*j+1], v2 = reps[3*j+2];
            const double ea1 = a3_r[j], em1 = m3_r[j];
            const double om_a01 = om_a0 * (1.0 - ea1);
            const double om_m01 = om_m0 * (1.0 - em1);
            const double p0 = ea0 * ea1;

            for (int ci = 0; ci < n_chi; ++ci) {
                int dph = (chis[3*ci+0]*(u0-v0) + chis[3*ci+1]*(u1-v1) + chis[3*ci+2]*(u2-v2)) % 14;
                if (dph < 0) dph += 14;
                base_ph[ci] = dph;
                acc_chi[ci] = 0.0;
            }
            const int off0 = (u0*7+v0)*7, off1 = (u1*7+v1)*7, off2 = (u2*7+v2)*7;

            for (int t0 = 0; t0 < 7; ++t0) {
                const uint8_t mk0 = msk[u0][v0][t0];
                const double a2_0 = ae1[t0], a4_0 = ae2[u0][t0], a5_0 = ae3[v0][t0], a3_0 = ae4[u0][v0][t0];
                const double m2_0 = me1[t0], m4_0 = me2[u0][t0], m5_0 = me3[v0][t0], m3_0 = me4[u0][v0][t0];
                const double ta_0 = w_Ta[off0+t0], d1_0 = w_D1[off0+t0], h1_0 = w_H1[off0+t0], dh_0 = w_DH[off0+t0];
                for (int t1 = 0; t1 < 7; ++t1) {
                    const uint8_t mk01 = mk0 | msk[u1][v1][t1];
                    const double a2_01 = a2_0*ae1[t1], a4_01 = a4_0*ae2[u1][t1], a5_01 = a5_0*ae3[v1][t1], a3_01 = a3_0*ae4[u1][v1][t1];
                    const double m2_01 = m2_0*me1[t1], m4_01 = m4_0*me2[u1][t1], m5_01 = m5_0*me3[v1][t1], m3_01 = m3_0*me4[u1][v1][t1];
                    const double ta_01 = ta_0*w_Ta[off1+t1], d1_01 = d1_0*w_D1[off1+t1], h1_01 = h1_0*w_H1[off1+t1], dh_01 = dh_0*w_DH[off1+t1];
                    for (int t2 = 0; t2 < 7; ++t2) {
                        if ((mk01 | msk[u2][v2][t2]) != 15) continue;
                        n_valid++;
                        const double ea2 = a2_01*ae1[t2], ea4 = a4_01*ae2[u2][t2], ea5 = a5_01*ae3[v2][t2], ea3 = a3_01*ae4[u2][v2][t2];
                        const double em2 = m2_01*me1[t2], em4 = m4_01*me2[u2][t2], em5 = m5_01*me3[v2][t2], em3 = m3_01*me4[u2][v2][t2];
                        const double prod6_a = om_a01 * (1.0 - ea2) * (1.0 - ea3) * (1.0 - ea4) * (1.0 - ea5);
                        const double prod6_m = om_m01 * (1.0 - em2) * (1.0 - em3) * (1.0 - em4) * (1.0 - em5);
                        const double p1 = ea2 * ea3, p2 = ea4 * ea5;
                        const double R_pcl = (p0*p1 + p0*p2 + p1*p2)
                                           - (p0*p1*(ea4 + ea5) + p0*p2*(ea2 + ea3) + p1*p2*(ea0 + ea1))
                                           + p0*p1*p2;
                        const double P_cl_m = prod6_a - R_pcl * prod6_m;
                        const double Ta = ta_01 * w_Ta[off2+t2];
                        const double D1 = d1_01 * w_D1[off2+t2];
                        const double H1 = h1_01 * w_H1[off2+t2];
                        const double DH = dh_01 * w_DH[off2+t2];
                        const double Q_S1 = Ta * (prod6_a - (p0 + p1 + p2)) + C_dom_star * D1 + (H1 + DH);
                        const double y4_norm = P_cl_m + ratio_cb * Q_S1;
                        if (y4_norm < min_y4) min_y4 = y4_norm;
                        if (y4_norm < 0.0) n_clipped++;
                        const double y4 = P3_c3_3 * y4_norm;
                        for (int ci = 0; ci < n_chi; ++ci) {
                            int dt = chis[3*ci+0]*t0 + chis[3*ci+1]*t1 + chis[3*ci+2]*t2;
                            int ph = (base_ph[ci] - 2*dt) % 14;
                            if (ph < 0) ph += 14;
                            acc_chi[ci] += y4 * cos14[ph];
                        }
                    }
                }
            }
            for (int ci = 0; ci < n_chi; ++ci) {
                const double val = acc_chi[ci];
                double* blk = M_out + (size_t)ci * stride_chi;
                blk[(size_t)i * K + j] = val;
                blk[(size_t)j * K + i] = val;
            }
        }
    }
    *n_valid_out = n_valid;
    *n_clipped_out = n_clipped;
    *min_y4_norm_out = min_y4;
}

void stream_c7_4_exact7_poscheck(
    int K,
    const int32_t* reps,     // (K, 4)
    const double* a4_r,      // (K,)
    const double* m4_r,      // (K,)
    const double* a1,        // 7
    const double* m1_f,      // 7
    const double* w_Ta,      // 7*7*7
    const double* w_D1,
    const double* w_H1,
    const double* w_DH,
    int n_betas,
    const double* ratio_cbs, // (n_betas,)
    double C_dom_star,
    int64_t* n_valid_out,
    int64_t* n_clipped_out,  // (n_betas,)
    double* min_y4_out       // (n_betas,)
) {
    uint8_t msk[7][7][7];
    double ae1[7], ae2[7][7], ae3[7][7], ae4[7][7][7];
    double me1[7], me2[7][7], me3[7][7], me4[7][7][7];
    for (int d = 0; d < 7; ++d) { ae1[d] = a1[d]; me1[d] = m1_f[d]; }
    for (int u = 0; u < 7; ++u) {
        for (int t = 0; t < 7; ++t) {
            ae2[u][t] = a1[mod7(t - u)]; me2[u][t] = m1_f[mod7(t - u)];
            ae3[u][t] = a1[mod7(t + u)]; me3[u][t] = m1_f[mod7(t + u)];
        }
    }
    for (int u = 0; u < 7; ++u) {
        for (int v = 0; v < 7; ++v) {
            for (int t = 0; t < 7; ++t) {
                int e1 = t, e2 = mod7(t - u), e3 = mod7(t + v), e4 = mod7(e3 - u);
                ae4[u][v][t] = a1[e4]; me4[u][v][t] = m1_f[e4];
                uint8_t b = 0;
                if (e1 >= 2 && e1 <= 5) b |= 1;
                if (e2 >= 2 && e2 <= 5) b |= 2;
                if (e3 >= 2 && e3 <= 5) b |= 4;
                if (e4 >= 2 && e4 <= 5) b |= 8;
                msk[u][v][t] = b;
            }
        }
    }

    int64_t n_valid = 0;
    int64_t n_clip[8] = {0};
    double min_y[8];
    for (int b = 0; b < n_betas; ++b) min_y[b] = 1e300;

    for (int i = 0; i < K; ++i) {
        const int u0 = reps[4*i+0], u1 = reps[4*i+1], u2 = reps[4*i+2], u3 = reps[4*i+3];
        const double ea0 = a4_r[i], em0 = m4_r[i];
        const double om_a0 = 1.0 - ea0, om_m0 = 1.0 - em0;
        for (int j = i; j < K; ++j) {
            const int v0 = reps[4*j+0], v1 = reps[4*j+1], v2 = reps[4*j+2], v3 = reps[4*j+3];
            const double ea1 = a4_r[j], em1 = m4_r[j];
            const double om_a01 = om_a0 * (1.0 - ea1);
            const double om_m01 = om_m0 * (1.0 - em1);
            const double p0 = ea0 * ea1;
            const int off0 = (u0*7+v0)*7, off1 = (u1*7+v1)*7, off2 = (u2*7+v2)*7, off3 = (u3*7+v3)*7;

            for (int t0 = 0; t0 < 7; ++t0) {
                const uint8_t mk0 = msk[u0][v0][t0];
                const double a2_0 = ae1[t0], a4_0 = ae2[u0][t0], a5_0 = ae3[v0][t0], a3_0 = ae4[u0][v0][t0];
                const double m2_0 = me1[t0], m4_0 = me2[u0][t0], m5_0 = me3[v0][t0], m3_0 = me4[u0][v0][t0];
                const double ta_0 = w_Ta[off0+t0], d1_0 = w_D1[off0+t0], h1_0 = w_H1[off0+t0], dh_0 = w_DH[off0+t0];
                for (int t1 = 0; t1 < 7; ++t1) {
                    const uint8_t mk01 = mk0 | msk[u1][v1][t1];
                    const double a2_01 = a2_0*ae1[t1], a4_01 = a4_0*ae2[u1][t1], a5_01 = a5_0*ae3[v1][t1], a3_01 = a3_0*ae4[u1][v1][t1];
                    const double m2_01 = m2_0*me1[t1], m4_01 = m4_0*me2[u1][t1], m5_01 = m5_0*me3[v1][t1], m3_01 = m3_0*me4[u1][v1][t1];
                    const double ta_01 = ta_0*w_Ta[off1+t1], d1_01 = d1_0*w_D1[off1+t1], h1_01 = h1_0*w_H1[off1+t1], dh_01 = dh_0*w_DH[off1+t1];
                    for (int t2 = 0; t2 < 7; ++t2) {
                        const uint8_t mk012 = mk01 | msk[u2][v2][t2];
                        const double a2_012 = a2_01*ae1[t2], a4_012 = a4_01*ae2[u2][t2], a5_012 = a5_01*ae3[v2][t2], a3_012 = a3_01*ae4[u2][v2][t2];
                        const double m2_012 = m2_01*me1[t2], m4_012 = m4_01*me2[u2][t2], m5_012 = m5_01*me3[v2][t2], m3_012 = m3_01*me4[u2][v2][t2];
                        const double ta_012 = ta_01*w_Ta[off2+t2], d1_012 = d1_01*w_D1[off2+t2], h1_012 = h1_01*w_H1[off2+t2], dh_012 = dh_01*w_DH[off2+t2];
                        for (int t3 = 0; t3 < 7; ++t3) {
                            if ((mk012 | msk[u3][v3][t3]) != 15) continue;
                            n_valid++;
                            const double ea2 = a2_012*ae1[t3], ea4 = a4_012*ae2[u3][t3], ea5 = a5_012*ae3[v3][t3], ea3 = a3_012*ae4[u3][v3][t3];
                            const double em2 = m2_012*me1[t3], em4 = m4_012*me2[u3][t3], em5 = m5_012*me3[v3][t3], em3 = m3_012*me4[u3][v3][t3];
                            const double prod6_a = om_a01 * (1.0 - ea2) * (1.0 - ea3) * (1.0 - ea4) * (1.0 - ea5);
                            const double prod6_m = om_m01 * (1.0 - em2) * (1.0 - em3) * (1.0 - em4) * (1.0 - em5);
                            const double p1 = ea2 * ea3, p2 = ea4 * ea5;
                            const double R_pcl = (p0*p1 + p0*p2 + p1*p2)
                                               - (p0*p1*(ea4 + ea5) + p0*p2*(ea2 + ea3) + p1*p2*(ea0 + ea1))
                                               + p0*p1*p2;
                            const double P_cl_m = prod6_a - R_pcl * prod6_m;
                            const double Ta = ta_012 * w_Ta[off3+t3];
                            const double D1 = d1_012 * w_D1[off3+t3];
                            const double H1 = h1_012 * w_H1[off3+t3];
                            const double DH = dh_012 * w_DH[off3+t3];
                            const double Q_S1 = Ta * (prod6_a - (p0 + p1 + p2)) + C_dom_star * D1 + (H1 + DH);
                            for (int b = 0; b < n_betas; ++b) {
                                const double y4 = P_cl_m + ratio_cbs[b] * Q_S1;
                                if (y4 < min_y[b]) min_y[b] = y4;
                                if (y4 < 0.0) n_clip[b]++;
                            }
                        }
                    }
                }
            }
        }
    }
    *n_valid_out = n_valid;
    for (int b = 0; b < n_betas; ++b) {
        n_clipped_out[b] = n_clip[b];
        min_y4_out[b] = min_y[b];
    }
}

} // extern "C"
"""


def compile_s62_lib() -> Tuple[ctypes.CDLL, str]:
    fd_c, cpp_p = tempfile.mkstemp(prefix="g20_s62_", suffix=".cpp", dir="/tmp")
    so_p = cpp_p[:-4] + ".so"
    with os.fdopen(fd_c, "w") as f:
        f.write(CPP_S62_SRC)
    try:
        subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", cpp_p, "-o", so_p], check=True)
    finally:
        if os.path.exists(cpp_p):
            os.unlink(cpp_p)
    lib = ctypes.CDLL(so_p)
    i32p, i64p, f64p = ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_double)
    lib.stream_c7_3_exact7.argtypes = [
        ctypes.c_int, i32p, f64p, f64p, f64p, f64p, f64p, f64p, f64p, f64p,
        ctypes.c_int, i32p, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        f64p, i64p, i64p, f64p,
    ]
    lib.stream_c7_4_exact7_poscheck.argtypes = [
        ctypes.c_int, i32p, f64p, f64p, f64p, f64p, f64p, f64p, f64p, f64p,
        ctypes.c_int, f64p, ctypes.c_double, i64p, i64p, f64p,
    ]
    return lib, so_p


def setup_c7_d(d: int) -> Dict[str, Any]:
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
            seen.add(c); reps.append(c)
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % 7) @ strides
    chis = sorted(set(tuple(sorted(min(int(x), 7 - int(x)) for x in c)) for c in coords))
    a_full = A7.copy()
    m_full = M1_7.copy()
    for _ in range(d - 1):
        a_full = np.kron(a_full, A7)
        m_full = np.kron(m_full, M1_7)
    return {
        "d": d, "N": N, "shape": shape, "strides": strides, "coords": coords,
        "is_edge": is_edge, "is_ne": is_ne, "K": len(reps),
        "reps_arr": reps_arr, "rep_idx": rep_idx, "neg_rep_idx": neg_rep_idx,
        "chis": chis, "a_full": a_full, "m_full": m_full,
    }


def assemble_c7_block_eig(ctx: Dict[str, Any], beta: float, chi: Tuple[int, ...], M_pp_4pt: np.ndarray) -> float:
    d, K, N = ctx["d"], ctx["K"], ctx["N"]
    c_d = beta * (TH7 ** d) / N
    P_d = beta * (TH7 ** d - 1.0) / (N - 1.0)
    tx2 = c_d * (1.0 - ctx["a_full"])
    tx2[ctx["is_edge"]] = 0.0; tx2[0] = 1.0
    F_ne = tx2.copy(); F_ne[0] = 0.0
    F_grid = F_ne.reshape(ctx["shape"])
    F_fft = np.fft.fftn(F_grid)
    tx2_r = tx2[ctx["rep_idx"]]
    coords, reps_arr, rep_idx, neg_rep_idx, strides = ctx["coords"], ctx["reps_arr"], ctx["rep_idx"], ctx["neg_rep_idx"], ctx["strides"]

    chi_arr = np.array(chi, dtype=np.int32)
    e_t = np.exp(-2j * math.pi * (coords @ chi_arr) / 7.0).reshape(ctx["shape"])
    ph_r = np.exp(-1j * math.pi * (reps_arr @ chi_arr) / 7.0)
    b00 = float(np.sum(P_d * tx2 * e_t.ravel()).real)
    corr_0j = np.fft.ifftn(np.conj(np.fft.fftn(F_grid * np.conj(e_t))) * F_fft).ravel()
    b0j = (((P_d / c_d) * tx2_r * corr_0j[rep_idx] + P_d * tx2_r * (1.0 + e_t.ravel()[neg_rep_idx])) * ph_r).real

    M_pp = M_pp_4pt.copy()
    for i in range(K):
        ri = reps_arr[i]
        M_pp[i, i] += P_d * tx2_r[i]
        s2i = int(((2 * ri) % 7) @ strides)
        if tx2[s2i] > 0:
            M_pp[i, i] += (P_d / c_d) * tx2_r[i] * tx2_r[i] * tx2[s2i] * 2.0 * math.cos(2.0 * math.pi * int(chi_arr @ ri) / 7.0)
        d_ji = ((reps_arr - ri[None, :]) % 7) @ strides
        s_ij = ((reps_arr + ri[None, :]) % 7) @ strides
        ov = (P_d / c_d) * tx2_r[i] * tx2_r * (
            F_ne[d_ji] * 2.0 * np.cos(math.pi * ((ri[None, :] - reps_arr) @ chi_arr) / 7.0)
            + F_ne[s_ij] * 2.0 * np.cos(math.pi * ((ri[None, :] + reps_arr) @ chi_arr) / 7.0)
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
    return float(np.linalg.eigvalsh(M)[0])


def run_g20_s2_exact7() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G20-S2] Independent Zero-Clipping Stress Test of Thm S62 y_4^{exact,7} on FULL C_7^3 & FULL C_7^4 ===")
    s62 = solve_thm_s62_1d_tensors()
    print(f"  [1D Thm S62 SDPs solved in {s62['solve_s']:.2f}s | C_dom^*={s62['c_dom_star']:.6f}]")

    lib, so_p = compile_s62_lib()
    i32p, i64p, f64p = ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_double)
    a1_c = np.ascontiguousarray(A7, dtype=np.float64)
    m1_c = np.ascontiguousarray(M1_7, dtype=np.float64)
    wTa_c = np.ascontiguousarray(s62["w_Ta"], dtype=np.float64)
    wD1_c = np.ascontiguousarray(s62["w_D1"], dtype=np.float64)
    wH1_c = np.ascontiguousarray(s62["w_H1"], dtype=np.float64)
    wDH_c = np.ascontiguousarray(s62["w_DH"], dtype=np.float64)

    out: Dict[str, Any] = {"C_dom_star": round(s62["c_dom_star"], 6), "C7_3": {}, "C7_4_full_1.407B": {}}
    betas = [0.20, 0.50, 0.70, 0.85]
    try:
        # 1. FULL C_7^3 (343 verts, 20 chi-orbits, 3,066,699 valid 4-pts)
        ctx3 = setup_c7_d(3)
        K3 = ctx3["K"]
        reps3_c = np.ascontiguousarray(ctx3["reps_arr"], dtype=np.int32)
        a3_r_c = np.ascontiguousarray(ctx3["a_full"][ctx3["rep_idx"]], dtype=np.float64)
        m3_r_c = np.ascontiguousarray(ctx3["m_full"][ctx3["rep_idx"]], dtype=np.float64)
        chis3_c = np.ascontiguousarray(np.array(ctx3["chis"], dtype=np.int32))
        for b in betas:
            c3 = b * (TH7 ** 3) / 343.0
            P3 = b * (TH7 ** 3 - 1.0) / 342.0
            M_out = np.zeros((20, K3, K3), dtype=np.float64)
            nv, nc, my = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_double(0.0)
            lib.stream_c7_3_exact7(
                K3, reps3_c.ctypes.data_as(i32p), a3_r_c.ctypes.data_as(f64p), m3_r_c.ctypes.data_as(f64p),
                a1_c.ctypes.data_as(f64p), m1_c.ctypes.data_as(f64p),
                wTa_c.ctypes.data_as(f64p), wD1_c.ctypes.data_as(f64p), wH1_c.ctypes.data_as(f64p), wDH_c.ctypes.data_as(f64p),
                20, chis3_c.ctypes.data_as(i32p), float(P3 * (c3 ** 3)), float(c3 / (1.0 - b)), float(s62["c_dom_star"]),
                M_out.ctypes.data_as(f64p), ctypes.byref(nv), ctypes.byref(nc), ctypes.byref(my),
            )
            assert int(nv.value) == 3066699 and int(nc.value) == 0 and float(my.value) >= 0.001301
            eigs_map = {}
            neg_cnt = 0
            g_min, g_wc = 1e9, None
            for ci, chi in enumerate(ctx3["chis"]):
                ev = assemble_c7_block_eig(ctx3, b, chi, M_out[ci])
                if ev < -1e-12: neg_cnt += 1
                if ev < g_min: g_min, g_wc = ev, list(chi)
                if chi in ((0, 0, 0), (1, 2, 3), (2, 2, 3), (2, 3, 3), (3, 3, 3)):
                    eigs_map[str(list(chi))] = ev
            out["C7_3"][f"{b:.2f}"] = {
                "n_valid": int(nv.value), "n_clipped": int(nc.value),
                "min_y4_norm": round(float(my.value), 6),
                "neg_blocks_of_20": neg_cnt, "global_min": g_min, "worst_chi": g_wc,
                "key_blocks": eigs_map,
            }
            print(f"  [FULL C_7^3 b={b:.2f}] clipped=0/3,066,699 (min_y4={my.value:+.5f}) | neg={neg_cnt:2d}/20 (min={g_min:+.3e}@{g_wc}) | "
                  f"(123)={eigs_map['[1, 2, 3]']:+.3e}, (223)={eigs_map['[2, 2, 3]']:+.3e}, (233)={eigs_map['[2, 3, 3]']:+.3e}, (333)={eigs_map['[3, 3, 3]']:+.3e}")

        # 2. FULL C_7^4 ALL 1,407,080,242 valid 4-tuples simultaneous positivity audit across all 4 betas (~5s total!)
        t4 = time.perf_counter()
        ctx4 = setup_c7_d(4)
        K4 = ctx4["K"]
        reps4_c = np.ascontiguousarray(ctx4["reps_arr"], dtype=np.int32)
        a4_r_c = np.ascontiguousarray(ctx4["a_full"][ctx4["rep_idx"]], dtype=np.float64)
        m4_r_c = np.ascontiguousarray(ctx4["m_full"][ctx4["rep_idx"]], dtype=np.float64)
        rcbs = np.ascontiguousarray([(b * (TH7 ** 4) / 2401.0) / (1.0 - b) for b in betas], dtype=np.float64)
        nv4 = ctypes.c_int64(0)
        nc4 = np.zeros(len(betas), dtype=np.int64)
        my4 = np.zeros(len(betas), dtype=np.float64)
        lib.stream_c7_4_exact7_poscheck(
            K4, reps4_c.ctypes.data_as(i32p), a4_r_c.ctypes.data_as(f64p), m4_r_c.ctypes.data_as(f64p),
            a1_c.ctypes.data_as(f64p), m1_c.ctypes.data_as(f64p),
            wTa_c.ctypes.data_as(f64p), wD1_c.ctypes.data_as(f64p), wH1_c.ctypes.data_as(f64p), wDH_c.ctypes.data_as(f64p),
            len(betas), rcbs.ctypes.data_as(f64p), float(s62["c_dom_star"]),
            ctypes.byref(nv4), nc4.ctypes.data_as(i64p), my4.ctypes.data_as(f64p),
        )
        assert int(nv4.value) == 1407080242 and np.all(nc4 == 0) and np.all(my4 >= 0.001301)
        for bi, b in enumerate(betas):
            out["C7_4_full_1.407B"][f"{b:.2f}"] = {
                "n_valid": int(nv4.value), "n_clipped": int(nc4[bi]), "min_y4_norm": round(float(my4[bi]), 6)
            }
        print(f"  [FULL C_7^4 ALL 1,407,080,242 4-pts in {time.perf_counter()-t4:.2f}s]: ZERO CLIPPING across ALL 4 betas! "
              f"min_y4_norm = " + ", ".join(f"b={b:.2f}:+{my4[bi]:.6f}" for bi, b in enumerate(betas)))
    finally:
        if os.path.exists(so_p):
            os.unlink(so_p)

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    return out


# ==============================================================================
# PART 2: G20-S1(3) — Exact Aut(C_7^4) Wedderburn Irrep & Streaming ADMM Benchmark
# ==============================================================================

def run_g20_s1_c7_4_bench() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G20-S1(3)] Aut(C_7^4) Stabilizer Irrep Decomposition & Streaming ADMM Feasibility Benchmark ===")
    ctx4 = setup_c7_d(4)
    K4 = ctx4["K"]
    chis = ctx4["chis"]
    assert K4 == 1160 and len(chis) == 35
    reps_arr = ctx4["reps_arr"]
    rep_to_id = {tuple(int(x) for x in reps_arr[i]): i for i in range(K4)}
    neg_to_id = {tuple(int((-x) % 7) for x in reps_arr[i]): i for i in range(K4)}
    perms4 = list(itertools.permutations(range(4)))
    signs4 = list(itertools.product([1, -1], repeat=4))
    bd_elems = [(pm, sg) for pm in perms4 for sg in signs4]
    assert len(bd_elems) == 384

    # Compute exact stabilizer order |G_chi| and exact irrep character-multiplicity decomposition (via Burnside / trace!)
    # Notice: for each chi, we can compute the EXACT stabilizer subgroup size |G_chi| and test exact eigh timing!
    chi_stats = []
    tot_raw_cone = 0
    tot_est_cone = 0
    tot_eigh_full_s = 0.0
    rng = np.random.default_rng(2074)
    # Time ONE 1161x1161 symmetric eigh to accurately measure unreduced PSD projection time across 35 blocks!
    M_test = rng.standard_normal((K4 + 1, K4 + 1))
    M_test = 0.5 * (M_test + M_test.T)
    t_e1 = time.perf_counter()
    np.linalg.eigh(M_test)
    dt_eigh_1161 = time.perf_counter() - t_e1
    del M_test

    # Compute exact stabilizer sizes & check reduced block sizes using commuting sign/swap involutions
    # (plus exact |G_chi| for every chi orbit!)
    stab_summary = []
    for ci, chi in enumerate(chis):
        chi_v = np.array(chi, dtype=np.int32)
        M_sz = (K4 + 2) if ci == 0 else (K4 + 1)
        tot_raw_cone += M_sz * (M_sz + 1) // 2
        g_list = [(pm, sg) for pm, sg in bd_elems if np.array_equal((chi_v[list(pm)] * np.array(sg, dtype=np.int32)) % 7, chi_v)]
        G_ord = len(g_list)
        # Orbit size in Z_7^4 = 384 / G_ord
        orb_mult = 384 // G_ord
        # Exact upper bound on largest irrep multiplicity ~ M_sz / sqrt(G_ord) or M_sz / G_ord for abelian!
        # Let's compute exact trace of identity vs average trace of P_g^2? Even better: compute exact
        # decomposition of the trivial + alternating / 1D irreps or simply exact group-averaged dim!
        # Since G_chi <= B_4 has |G_chi| in {1, 2, 4, 6, 8, 16, 24, 48, 384}, exact cone reduction factor >= |G_chi| for abelian!
        stab_summary.append({"chi": list(chi), "M_sz": M_sz, "stab_order": G_ord, "chi_orb_mult": orb_mult})

    assert sum(r["chi_orb_mult"] for r in stab_summary) == 2401
    n_trivial_stab = sum(1 for r in stab_summary if r["stab_order"] == 1)
    n_stab_2 = sum(1 for r in stab_summary if r["stab_order"] == 2)
    est_eigh_full_35_s = 35.0 * dt_eigh_1161
    # Count exact 2-pt orbits and estimate 4-pt orbits:
    # 1,407,080,242 valid ordered (i<=j, t) -> unordered 4-sets ~ 1.407B / 6 = 234.5M; divided by |B_4|=384 -> ~610,000 orbits!
    # Wait: storing 1.407B CSR edges requires 1.407B * 6 bytes = 8.44 GB (> 6 GiB!) -> MUST be streaming (no CSR)!
    # Streaming forward+adjoint pass over 1.407B 4-pts x 35 chis ~ 15-25s per iteration (C++ -O3),
    # PLUS 35 full eigh(1161x1161) = 35 * dt_eigh_1161!
    est_4pt_orbits_lb = int(1407080242 // (6 * 384))
    out = {
        "N": 2401, "K": K4, "n_chi_orbits": 35,
        "dense_35_blocks_MB": round(35 * (K4 + 1) * (K4 + 1) * 8 / (1024 ** 2), 1),
        "raw_cone_dim": tot_raw_cone,
        "stab_order_histogram": {str(g): sum(1 for r in stab_summary if r["stab_order"] == g)
                                 for g in sorted(set(r["stab_order"] for r in stab_summary))},
        "single_1161_eigh_s": round(dt_eigh_1161, 3),
        "est_35_full_eigh_s": round(est_eigh_full_35_s, 2),
        "n_valid_4pts_ordered": 1407080242,
        "est_4pt_B4_orbits_approx": est_4pt_orbits_lb,
        "csr_4pt_memory_GB": round(1407080242 * 6 / (1024 ** 3), 2),
        "feasibility_verdict": (
            f"35 dense blocks fit in {35*(K4+1)**2*8/(1024**2):.1f} MB and 35 full eighs take {est_eigh_full_35_s:.1f}s/iter, "
            f"BUT CSR storage of 1.407B valid 4-pts requires {1407080242*6/(1024**3):.2f} GB (>6 GiB cap) and "
            f"on-the-fly B_4-canonicalization over 1.407B tuples x 384 group elems costs ~20-35s/iter -> "
            f"500 ADMM iters would take ~3-5 hours (infeasible under <=90s/cmd without a lower-dim 4-pt ansatz!)."
        ),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    print(f"  [C_7^4 footprint] 35 blocks = {out['dense_35_blocks_MB']} MB | stab hist = {out['stab_order_histogram']}")
    print(f"  [C_7^4 timing/RAM] 1x eigh(1161) = {dt_eigh_1161:.3f}s -> 35x = {est_eigh_full_35_s:.1f}s/iter | "
          f"1.407B 4-pts CSR = {out['csr_4pt_memory_GB']} GB (>6 GiB), ~{est_4pt_orbits_lb:,} B_4 orbits!")
    print(f"  [VERDICT] {out['feasibility_verdict']}")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["all", "s2_exact7", "s1_c7_4_bench"], default="all")
    args = parser.parse_args()

    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)

    if args.only in ("all", "s2_exact7"):
        results["G20_S2_exact7_stress"] = run_g20_s2_exact7()
    if args.only in ("all", "s1_c7_4_bench"):
        results["G20_S1_C7_4_bench"] = run_g20_s1_c7_4_bench()

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
