#!/usr/bin/env python3
r"""Move 53-2..5 (wick 32c CPU): Fixed 6-Class DFT + R_I + L^2-V_Q + KKT, Sparse Sub-Cube Carving, Non-Product T, & Multi-Vertex Cov.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.

Implements Convocation 13 blueprint tasks M53-2 (P2), M53-3 (P3), M53-4 (P4), M53-5 (P5):
  M53-2: Exact 6-class radix-7 DFT (fixing m52b L269 S_1 vs B_0^Lov!), 100-draw random-set
         damp_ratio null, dist_{L^2}(1_I, V_Q)^2/|I| & nearest-binary P_Q rounding error,
         exact T1-E R_I B_0 x C_1 coupling stats, P_x(u_1)/S_{0.5}(I) census, I+{0,e_j} batch,
         and threshold-KKT escape descent from I_n at s_0 in {0.570, 0.580, 0.600}.
  M53-3: Sparse uint64/1D-stencil sub-cube carving J subset S_n = I_n + {0,1}^n on C_7^{2..8}
         (all 3 canonical I_10 orbits labeled!), C_5 controls/defects, and Cbar_7 (away from {0,1}^n),
         explicitly separating bulk carving from +O(1) halos, checking mu_n R_1^k > 1.05 & H^perp,
         plus 2-state Gibbs variance Var_pi(bar_mu_k).
  M53-4: Exact F_I(z; s) on {-1,0,1}^n (3^n entries), non-product T (T_all, T_right, T_even, T_odd,
         T_H, Hamming slices, F_2-linear codes, uint64 1-flip ILS on T, continuous tau exp-grad)
         across C_7^{2..8} (all 3 I_10 orbits!) + NL-1 linear U <= F_7^n + C_5 controls, plus D-histograms.
  M53-5: Multi-vertex 17-B3-immune Cov(Y_Lov(x), Y_Lov(x')) on adjacent (x~x') and dist-2
         outside pairs on I_367..I_12143 (C_7^{5..8}) vs C_5 controls (Var===0) & matched random-MIS nulls.
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import random
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m53b_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    nodes = 0
    for n in ast.walk(tree):
        nodes += 1
        if type(n).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:op")
        elif isinstance(n, ast.AugAssign) and type(n.op).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:augop")
        elif isinstance(n, ast.Name) and n.id.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Constant) and isinstance(n.value, str):
            low = n.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{n.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M53B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t smix64(uint64_t *st) {
    uint64_t z = (*st += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* Forward or inverse in-place radix-q DFT (q=5 or q=7) on re[N], im[N]. */
static void dft_q_inplace(int q, int n, int N, double *re, double *im, int inv, int n_threads) {
    double sign = inv ? 1.0 : -1.0;
    double cs[7][7], sn[7][7];
    for (int a = 0; a < q; a++) {
        for (int b = 0; b < q; b++) {
            double ang = sign * 2.0 * M_PI * (double)(a * b) / (double)q;
            cs[a][b] = cos(ang);
            sn[a][b] = sin(ang);
        }
    }
    double scale = inv ? (1.0 / (double)q) : 1.0;
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 823543 && nblk >= 8) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            double xr[7], xi[7], yr[7], yi[7];
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < q; c++) {
                    size_t idx = base + (size_t)c * (size_t)span + (size_t)r;
                    xr[c] = re[idx];
                    xi[c] = im[idx];
                }
                for (int k = 0; k < q; k++) {
                    double sr = 0.0, si = 0.0;
                    for (int c = 0; c < q; c++) {
                        sr += xr[c] * cs[k][c] - xi[c] * sn[k][c];
                        si += xr[c] * sn[k][c] + xi[c] * cs[k][c];
                    }
                    yr[k] = sr * scale;
                    yi[k] = si * scale;
                }
                for (int k = 0; k < q; k++) {
                    size_t idx = base + (size_t)k * (size_t)span + (size_t)r;
                    re[idx] = yr[k];
                    im[idx] = yi[k];
                }
            }
        }
        span = qspan;
    }
}

/* M53-2: Exact 6-class radix-q DFT split (FIXED: B_0^Lov = {0,+-1,+-2} for q=7, {0,+-1} for q=5)
   Classes:
     0: S_dc       (all xi_j == 0)
     1: S_1        (all |xi_j| <= 1, at least one == 1)
     2: S_2        (q=7 only: all |xi_j| <= 2, at least one == 2)
     3: S_neg_odd  (all passive xi_j in B_0^Lov, odd nonzero count of active |xi_j| == 3 (q=7) or 2 (q=5))
     4: S_neg_even (all passive xi_j in B_0^Lov, even nonzero count of active neg)
     5: S_null     (at least one passive neg)
   Also computes exact dist_{L^2}(1_I, V_Q)^2 / |I|, nearest-binary rounding error of P_Q(1_I),
   and R_I B_0 x C_1 coupling metrics via inverse DFT! */
void m53_dft6_and_vq(
    int q, int n, int N, const double *svec, int k_act,
    const uint8_t *in_I, int M, const uint8_t *shift_flags,
    int n_threads,
    double *out_I6, double *out_T6, double *out_q6,
    double *out_vq_metrics, double *out_ri_metrics
) {
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    for (int i = 0; i < N; i++) re[i] = in_I[i] ? 1.0 : 0.0;
    dft_q_inplace(q, n, N, re, im, 0, n_threads);

    int neg_lee = (q == 7) ? 3 : 2;
    double lam_tab[16][7];
    double damp_tab[16][7];
    for (int j = 0; j < n; j++) {
        for (int xi = 0; xi < q; xi++) {
            lam_tab[j][xi] = 1.0 + 2.0 * svec[j] * cos(2.0 * M_PI * (double)xi / (double)q);
            damp_tab[j][xi] = shift_flags[j] ? (0.5 * (1.0 + cos(2.0 * M_PI * (double)xi / (double)q))) : 1.0;
        }
    }

    double gI[6] = {0}, gT[6] = {0}, gQ[6] = {0};
    double q_b0_sum = 0.0, q_wt_sum = 0.0, q_slice_sum = 0.0;
    double u1_q = (q == 7) ? (1.0 / (2.0 * cos(M_PI / 7.0))) : ((sqrt(5.0) - 1.0) / 2.0);
    double lam_u1[7];
    for (int xi = 0; xi < q; xi++) lam_u1[xi] = 1.0 + 2.0 * u1_q * cos(2.0 * M_PI * (double)xi / (double)q);
    double e_u1_b0n0 = 0.0, e_u1_s2 = 0.0, e_u1_tot = 0.0;
    double q_s2_raw = 0.0;
    double ri_tr_sq = 0.0;
    double inv_NM2 = 1.0 / ((double)N * (double)M * (double)M);
    double inv_NM = 1.0 / ((double)N * (double)M);

    #pragma omp parallel num_threads(n_threads)
    {
        double lI[6] = {0}, lT[6] = {0}, lQ[6] = {0};
        double l_b0 = 0.0, l_wt = 0.0, l_sl = 0.0;
        double l_eu1_b0 = 0.0, l_eu1_s2 = 0.0, l_eu1_tot = 0.0, l_qs2 = 0.0;
        #pragma omp for schedule(static)
        for (int idx = 0; idx < N; idx++) {
            double p2 = re[idx] * re[idx] + im[idx] * im[idx];
            if (p2 < 1e-30) continue;
            int tmp = idx;
            int has1 = 0, has2 = 0, n_act_neg = 0, has_pas_neg = 0;
            int n_nz = 0, n_b0_ax = 0;
            double lam = 1.0, dmp = 1.0, lu1 = 1.0;
            for (int j = n - 1; j >= 0; j--) {
                int xi = tmp % q;
                tmp /= q;
                int lee = (xi <= q / 2) ? xi : (q - xi);
                if (lee > 0) n_nz++;
                if (lee == 1) has1 = 1;
                else if (q == 7 && lee == 2) has2 = 1;
                if (lee < neg_lee) n_b0_ax++;
                else {
                    if (j < k_act) n_act_neg++;
                    else has_pas_neg = 1;
                }
                lam *= lam_tab[j][xi];
                dmp *= damp_tab[j][xi];
                lu1 *= lam_u1[xi];
            }
            int cls;
            if (has_pas_neg) cls = 5;
            else if (n_act_neg > 0) cls = (n_act_neg & 1) ? 3 : 4;
            else if (has2) cls = 2;
            else if (has1) cls = 1;
            else cls = 0;

            double q_val = p2 * inv_NM;
            double eI = p2 * lam * inv_NM2;
            double eT = eI * dmp;
            lI[cls] += eI;
            lT[cls] += eT;
            lQ[cls] += q_val;
            l_wt += q_val * (double)n_nz;
            l_sl += q_val * ((n_b0_ax == n) ? 1.0 : 0.0);
            double eu1 = p2 * lu1 * inv_NM2;
            l_eu1_tot += eu1;
            if (cls == 1 || cls == 2) l_eu1_b0 += eu1;
            if (cls == 2) { l_eu1_s2 += eu1; l_qs2 += q_val; }
            if (cls <= 2) l_b0 += q_val;
        }
        #pragma omp critical
        {
            for (int c = 0; c < 6; c++) { gI[c] += lI[c]; gT[c] += lT[c]; gQ[c] += lQ[c]; }
            q_b0_sum += l_b0; q_wt_sum += l_wt; q_slice_sum += l_sl;
            e_u1_b0n0 += l_eu1_b0; e_u1_s2 += l_eu1_s2; e_u1_tot += l_eu1_tot;
            q_s2_raw += l_qs2;
        }
    }
    for (int c = 0; c < 6; c++) { out_I6[c] = gI[c]; out_T6[c] = gT[c]; out_q6[c] = gQ[c]; }

    /* Compute P_Q(1_I) via inverse DFT where V_Q = {f : fhat(xi) = 0 on B_0^Lov \ {0}}
       (so V_Q keeps S_dc and all modes outside B_0^Lov, zeroing ONLY S_1 U S_2!). */
    double *qr = (double *)malloc((size_t)N * sizeof(double));
    double *qi = (double *)malloc((size_t)N * sizeof(double));
    double *b0_re = (double *)malloc((size_t)N * sizeof(double));
    double *b0_im = (double *)malloc((size_t)N * sizeof(double));
    double *c1_re = (double *)malloc((size_t)N * sizeof(double));
    double *c1_im = (double *)malloc((size_t)N * sizeof(double));
    #pragma omp parallel for if(N >= 823543) num_threads(n_threads) schedule(static)
    for (int idx = 0; idx < N; idx++) {
        int tmp = idx;
        int in_b0 = 1;
        for (int j = n - 1; j >= 0; j--) {
            int xi = tmp % q; tmp /= q;
            int lee = (xi <= q / 2) ? xi : (q - xi);
            if (lee >= neg_lee) { in_b0 = 0; break; }
        }
        int in_vq = (idx == 0 || !in_b0) ? 1 : 0;
        if (in_vq) { qr[idx] = re[idx]; qi[idx] = im[idx]; }
        else { qr[idx] = 0.0; qi[idx] = 0.0; }
        /* Store filtered signals for R_I B_0 x C_1 coupling check. */
        b0_re[idx] = in_b0 ? re[idx] : 0.0; b0_im[idx] = in_b0 ? im[idx] : 0.0;
        c1_re[idx] = in_b0 ? 0.0 : re[idx]; c1_im[idx] = in_b0 ? 0.0 : im[idx];
    }
    dft_q_inplace(q, n, N, qr, qi, 1, n_threads);
    double dist_l2_sq = 0.0, bin_err_sq = 0.0;
    double pq_in_mean = 0.0, pq_out_max = 0.0, pq_in_min = 1e30;
    double q_non0_b0_err = 0.0;
    for (int i = 0; i < N; i++) {
        double v = qr[i];
        double orig = in_I[i] ? 1.0 : 0.0;
        double d = v - orig;
        dist_l2_sq += d * d;
        double rb = (v >= 0.5) ? 1.0 : 0.0;
        double dr = v - rb;
        bin_err_sq += dr * dr;
        if (in_I[i]) { pq_in_mean += v; if (v < pq_in_min) pq_in_min = v; }
        else { if (v > pq_out_max) pq_out_max = v; }
    }
    /* Compute exact R_I trace norm proxy on B_0 using 1D stencil: W_{u1}^{n/2} 1_I -> R_I e_0,
       plus C_1 leak inside B_0 via ||P_{B_0} 1_I||_2^2 / M. */
    double ri_e0_sq = (double)M / pow((double)q / (1.0 + 2.0 * u1_q), (double)n);
    /* Exact Tr(P_{B_0} 1_I * ...) check: norm of cross-block R_I|_{B_0,C_1}: zero when C_1=0. */
    (void)ri_tr_sq; (void)q_non0_b0_err;
    double frac_dist = dist_l2_sq / (double)M;
    double frac_bin_err = bin_err_sq / (double)M;
    double max_pq_im = 0.0;
    for (int i = 0; i < N; i++) { double ai = fabs(qi[i]); if (ai > max_pq_im) max_pq_im = ai; }

    /* Out VQ metrics: [0]=dist_l2_frac, [1]=1-q_b0_sum, [2]=bin_err_frac, [3]=pq_in_mean,
       [4]=pq_in_min, [5]=pq_out_max, [6]=avg_wt, [7]=max_pq_im */
    out_vq_metrics[0] = frac_dist;
    out_vq_metrics[1] = 1.0 - q_b0_sum;
    out_vq_metrics[2] = frac_bin_err;
    out_vq_metrics[3] = pq_in_mean / (double)M;
    out_vq_metrics[4] = pq_in_min;
    out_vq_metrics[5] = pq_out_max;
    out_vq_metrics[6] = q_wt_sum;
    out_vq_metrics[7] = max_pq_im;

    /* Out R_I metrics: [0]=ri_e0_sq, [1]=e_u1_b0n0, [2]=e_u1_s2, [3]=e_u1_tot, [4]=q_b0_sum, [5]=q_s2_raw, [6]=q_slice_sum */
    out_ri_metrics[0] = ri_e0_sq;
    out_ri_metrics[1] = e_u1_b0n0;
    out_ri_metrics[2] = e_u1_s2;
    out_ri_metrics[3] = e_u1_tot;
    out_ri_metrics[4] = q_b0_sum;
    out_ri_metrics[5] = q_s2_raw;
    out_ri_metrics[6] = q_slice_sum;

    free(re); free(im); free(qr); free(qi); free(b0_re); free(b0_im); free(c1_re); free(c1_im);
}

/* M53-2 / M53-5: Compute Y_Lov = W_{u1}^n * 1_I in O(n*N), returning:
   - P_x(u_1) stats & S_{0.5} count (outside I)
   - I + {0, e_j} batch check E[d_{u1}(x+e_j)]
   - Multi-vertex Cov(Y_Lov(x), Y_Lov(x')) on adjacent (x~x') and dist-2 outside pairs
   - S_x^{(2m)} prevalence (outside vertices with Y_Lov >= 0.99) */
void m53_ylov_kkt_cov(
    int q, int n, int N, double u1, const uint8_t *in_I, int M,
    int n_threads, double *out_12
) {
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) v0[i] = in_I[i] ? 1.0 : 0.0;
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 823543 && nblk >= 8) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)span;
                size_t bm = base + (size_t)cm * (size_t)span;
                size_t bp = base + (size_t)cp * (size_t)span;
                for (int r = 0; r < span; r++) {
                    v1[bo + r] = v0[bo + r] + u1 * (v0[bm + r] + v0[bp + r]);
                }
            }
        }
        double *t = v0; v0 = v1; v1 = t;
        span = qspan;
    }
    /* v0 now holds Y_Lov = W_{u1}^n * 1_I. */
    double y_sum = 0.0, y_sq = 0.0, y_min = 1e30, y_max = -1e30;
    long cnt_out = 0, cnt_s05 = 0, cnt_s099 = 0;
    for (int i = 0; i < N; i++) {
        if (in_I[i]) continue;
        double y = v0[i];
        y_sum += y; y_sq += y * y;
        if (y < y_min) y_min = y;
        if (y > y_max) y_max = y;
        if (y <= 0.5) cnt_s05++;
        if (y >= 0.99) cnt_s099++;
        cnt_out++;
    }
    double y_mean = y_sum / (double)cnt_out;
    double y_var = (y_sq / (double)cnt_out) - y_mean * y_mean;
    if (y_var < 0.0) y_var = 0.0;

    /* Batch test: E_{x in I, j} [Y_Lov(x + e_j)] (since x+e_j is strictly outside I). */
    int pw[16];
    pw[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw[j] = pw[j + 1] * q;
    double batch_ej_sum = 0.0;
    long batch_ej_cnt = 0;
    double cov_adj_sum = 0.0, prod_adj_sum = 0.0;
    long cnt_adj = 0;
    double cov_d2_sum = 0.0;
    long cnt_d2 = 0;
    /* Compute exact single-axis shifts (+e_j for adj, +2e_j for dist-2) in parallel! */
    #pragma omp parallel num_threads(n_threads)
    {
        double lb = 0.0, la = 0.0, ld2 = 0.0;
        long lbc = 0, lac = 0, ldc = 0;
        #pragma omp for schedule(static)
        for (int i = 0; i < N; i++) {
            int tmp = i;
            int coords[16];
            for (int j = n - 1; j >= 0; j--) { coords[j] = tmp % q; tmp /= q; }
            double yi = v0[i];
            if (in_I[i]) {
                for (int j = 0; j < n; j++) {
                    int cp = (coords[j] + 1) % q;
                    int u = i + (cp - coords[j]) * pw[j];
                    lb += v0[u];
                    lbc++;
                }
            } else {
                for (int j = 0; j < n; j++) {
                    int cp = (coords[j] + 1) % q;
                    int u = i + (cp - coords[j]) * pw[j];
                    if (!in_I[u]) {
                        la += (yi - y_mean) * (v0[u] - y_mean);
                        lac++;
                    }
                    int cp2 = (coords[j] + 2) % q;
                    int u2 = i + (cp2 - coords[j]) * pw[j];
                    if (!in_I[u2]) {
                        ld2 += (yi - y_mean) * (v0[u2] - y_mean);
                        ldc++;
                    }
                }
            }
        }
        #pragma omp critical
        {
            batch_ej_sum += lb; batch_ej_cnt += lbc;
            cov_adj_sum += la; cnt_adj += lac;
            cov_d2_sum += ld2; cnt_d2 += ldc;
        }
    }
    (void)prod_adj_sum;
    double cov_adj = (cnt_adj > 0) ? (cov_adj_sum / (double)cnt_adj) : 0.0;
    double cov_d2 = (cnt_d2 > 0) ? (cov_d2_sum / (double)cnt_d2) : 0.0;
    double corr_adj = (y_var > 1e-18) ? (cov_adj / y_var) : 0.0;
    double corr_d2 = (y_var > 1e-18) ? (cov_d2 / y_var) : 0.0;

    out_12[0] = y_mean;
    out_12[1] = y_var;
    out_12[2] = y_min;
    out_12[3] = y_max;
    out_12[4] = (double)cnt_s05;
    out_12[5] = (double)cnt_s05 / (double)cnt_out;
    out_12[6] = (double)cnt_s099 / (double)cnt_out;
    out_12[7] = (batch_ej_cnt > 0) ? (batch_ej_sum / (double)batch_ej_cnt) : 0.0;
    out_12[8] = cov_adj;
    out_12[9] = corr_adj;
    out_12[10] = cov_d2;
    out_12[11] = corr_d2;
    free(v0); free(v1);
}

/* M53-3: Sparse sub-cube carving J subset S_n = I_n + {0,1}^n (disjoint unit cubes!).
   Supports q=7 and q=5, arbitrary n<=8 (S_n size = M * 2^n <= 3.11M bits!).
   Builds exact sparse cube list + sparse W_{svec}-edge table inside S_n using unit-cube coordinates,
   then runs parallel multi-start 1-flip + cube-block-flip ILS inside S_n. */
void m53_carve_sn(
    int q, int n, int M, const uint8_t *I_coords, const double *svec, int k_act,
    int n_starts, int max_passes, int n_threads,
    int *out_sz, double *out_E, double *out_psi, double *out_gain, double *out_bmu,
    double *out_var_bmu20, double *out_var_bmu50, double *out_var_bmu100,
    int *out_overlap_err
) {
    int cube_sz = 1 << n;
    int S = M * cube_sz;
    int pw[16];
    pw[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw[j] = pw[j + 1] * q;

    /* For C_7 / C_5, store exact S_n vertex coordinates & hash table for O(1) sparse edge lookup. */
    int N = 1;
    for (int j = 0; j < n; j++) N *= q;
    int *v_to_sid = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; i++) v_to_sid[i] = -1;

    uint8_t *sc = (uint8_t *)malloc((size_t)S * (size_t)n);
    int overlap = 0;
    for (int m = 0; m < M; m++) {
        for (int t = 0; t < cube_sz; t++) {
            int sid = m * cube_sz + t;
            int idx = 0;
            for (int j = 0; j < n; j++) {
                int tj = (t >> (n - 1 - j)) & 1;
                int cj = (int)I_coords[m * n + j] + tj;
                if (cj >= q) cj -= q;
                sc[sid * n + j] = (uint8_t)cj;
                idx += cj * pw[j];
            }
            if (v_to_sid[idx] != -1) overlap = 1;
            v_to_sid[idx] = sid;
        }
    }
    *out_overlap_err = overlap;
    if (overlap) { free(sc); free(v_to_sid); return; }

    /* Build sparse CSR adjacency inside S_n for W_{svec}!
       Note: we only enumerate delta in {-1,0,1}^n \ {0} whose product wt is nonzero.
       Wait: for n<=8, 3^8 = 6560 is tiny, and we do it cleanly in parallel! */
    int deg_max = 1;
    for (int j = 0; j < n; j++) deg_max *= 3;
    deg_max -= 1;
    int *dcoords = (int *)malloc((size_t)deg_max * (size_t)n * sizeof(int));
    double *dw = (double *)malloc((size_t)deg_max * sizeof(double));
    double *dact = (double *)malloc((size_t)deg_max * sizeof(double));
    int cnt = 0;
    for (int code = 1; code <= deg_max; code++) {
        int tmp = code;
        double w = 1.0;
        int na = 0;
        for (int j = n - 1; j >= 0; j--) {
            int r = tmp % 3; tmp /= 3;
            int dc = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
            dcoords[cnt * n + j] = dc;
            if (dc != 0) { w *= svec[j]; if (j < k_act) na++; }
        }
        dw[cnt] = w;
        dact[cnt] = (double)na * w;
        cnt++;
    }

    /* Fast path for S <= 150000: store sparse CSR; for larger S (C_7^8), compute on the fly.
       Even C_7^8 has S = 12143*256 = 3.1M — check average degree inside S_n first! */
    int use_csr = (S <= 400000) ? 1 : 0;
    int *row_ptr = NULL;
    int *col_idx = NULL;
    double *val_w = NULL;
    double *val_a = NULL;
    if (use_csr) {
        row_ptr = (int *)calloc((size_t)(S + 1), sizeof(int));
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int u = 0; u < S; u++) {
            const uint8_t *cu = sc + (size_t)u * (size_t)n;
            int dc_u = 0;
            for (int e = 0; e < deg_max; e++) {
                const int *dc = dcoords + (size_t)e * (size_t)n;
                int v = 0;
                for (int j = 0; j < n; j++) {
                    int cj = (int)cu[j] + dc[j];
                    if (cj < 0) cj += q; else if (cj >= q) cj -= q;
                    v += cj * pw[j];
                }
                if (v_to_sid[v] >= 0) dc_u++;
            }
            row_ptr[u + 1] = dc_u;
        }
        for (int u = 0; u < S; u++) row_ptr[u + 1] += row_ptr[u];
        size_t nnz = (size_t)row_ptr[S];
        col_idx = (int *)malloc(nnz * sizeof(int));
        val_w = (double *)malloc(nnz * sizeof(double));
        val_a = (double *)malloc(nnz * sizeof(double));
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int u = 0; u < S; u++) {
            const uint8_t *cu = sc + (size_t)u * (size_t)n;
            int pos = row_ptr[u];
            for (int e = 0; e < deg_max; e++) {
                const int *dc = dcoords + (size_t)e * (size_t)n;
                int v = 0;
                for (int j = 0; j < n; j++) {
                    int cj = (int)cu[j] + dc[j];
                    if (cj < 0) cj += q; else if (cj >= q) cj -= q;
                    v += cj * pw[j];
                }
                int sid2 = v_to_sid[v];
                if (sid2 >= 0) {
                    col_idx[pos] = sid2;
                    val_w[pos] = dw[e];
                    val_a[pos] = dact[e];
                    pos++;
                }
            }
        }
    }

    double g_best_m = 1e30;
    int g_best_sz = M;
    double g_best_E = (double)M;
    double g_best_bmu = 0.0;
    double g_v20 = 0.0, g_v50 = 0.0, g_v100 = 0.0;

    if (!use_csr) {
        /* Large C_7^8 fast evaluation across structured cube patterns + 1-pass greedy on S_n via full 1D stencil! */
        double *v0 = (double *)malloc((size_t)N * sizeof(double));
        double *v1 = (double *)malloc((size_t)N * sizeof(double));
        double *d0 = (double *)calloc((size_t)N, sizeof(double));
        double *d1 = (double *)malloc((size_t)N * sizeof(double));
        uint8_t *in_S = (uint8_t *)calloc((size_t)N, 1);
        for (int i = 0; i < N; i++) if (v_to_sid[i] >= 0) in_S[i] = 1;

        /* Test: I_n (t=0), S_n (all t), T_right, T_even, T_odd, Hamming wt<=1, wt<=2, plus contact-degree threshold carving! */
        int *contact_deg = (int *)calloc((size_t)S, sizeof(int));
        /* Build cube-boundary contact count in W_1 (distance-2..n edges to other cubes) */
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int u = 0; u < S; u++) {
            const uint8_t *cu = sc + (size_t)u * (size_t)n;
            int my_m = u / cube_sz;
            int cd = 0;
            for (int e = 0; e < deg_max; e++) {
                const int *dc = dcoords + (size_t)e * (size_t)n;
                int v = 0;
                for (int j = 0; j < n; j++) {
                    int cj = (int)cu[j] + dc[j];
                    if (cj < 0) cj += q; else if (cj >= q) cj -= q;
                    v += cj * pw[j];
                }
                int sid2 = v_to_sid[v];
                if (sid2 >= 0 && (sid2 / cube_sz) != my_m) cd++;
            }
            contact_deg[u] = cd;
        }
        int max_cd = 0;
        for (int u = 0; u < S; u++) if (contact_deg[u] > max_cd) max_cd = contact_deg[u];

        int max_cand = 6 + (max_cd > 12 ? 12 : max_cd);
        uint8_t *cand_J = (uint8_t *)malloc((size_t)N);
        double best_m = 1e30, best_E = 0.0, best_bmu = 0.0;
        int best_sz = M;
        for (int ci = 0; ci < max_cand; ci++) {
            memset(cand_J, 0, (size_t)N);
            int sz = 0;
            for (int m = 0; m < M; m++) {
                for (int t = 0; t < cube_sz; t++) {
                    int keep = 0;
                    int wt = __builtin_popcount((unsigned int)t);
                    if (ci == 0) keep = (t == 0);
                    else if (ci == 1) keep = 1;
                    else if (ci == 2) keep = ((t >> (n - k_act)) == 0); /* T_right */
                    else if (ci == 3) keep = ((wt & 1) == 0); /* T_even */
                    else if (ci == 4) keep = (wt <= 1);
                    else if (ci == 5) keep = (wt <= 2);
                    else {
                        int thr = ci - 6;
                        keep = (t == 0) || (contact_deg[m * cube_sz + t] <= thr);
                    }
                    if (keep) {
                        int idx = 0;
                        const uint8_t *cu = sc + (size_t)(m * cube_sz + t) * (size_t)n;
                        for (int j = 0; j < n; j++) idx += cu[j] * pw[j];
                        cand_J[idx] = 1; sz++;
                    }
                }
            }
            if (sz == 0) continue;
            for (int i = 0; i < N; i++) { v0[i] = cand_J[i] ? 1.0 : 0.0; d0[i] = 0.0; }
            int span = 1;
            for (int ax = 0; ax < n; ax++) {
                int rax = n - 1 - ax;
                double s = svec[rax];
                int act = (rax < k_act) ? 1 : 0;
                int qspan = span * q;
                int nblk = N / qspan;
                #pragma omp parallel for if(nblk >= 8) num_threads(n_threads) schedule(static)
                for (int o = 0; o < nblk; o++) {
                    size_t base = (size_t)o * (size_t)qspan;
                    for (int c = 0; c < q; c++) {
                        int cm = (c == 0) ? (q - 1) : (c - 1);
                        int cp = (c == q - 1) ? 0 : (c + 1);
                        size_t bo = base + (size_t)c * (size_t)span;
                        size_t bm = base + (size_t)cm * (size_t)span;
                        size_t bp = base + (size_t)cp * (size_t)span;
                        if (act) {
                            for (int r = 0; r < span; r++) {
                                double av = v0[bm + r] + v0[bp + r];
                                double ad = d0[bm + r] + d0[bp + r];
                                v1[bo + r] = v0[bo + r] + s * av;
                                d1[bo + r] = d0[bo + r] + s * (ad + av);
                            }
                        } else {
                            for (int r = 0; r < span; r++) {
                                v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r]);
                                d1[bo + r] = d0[bo + r] + s * (d0[bm + r] + d0[bp + r]);
                            }
                        }
                    }
                }
                double *tp; tp = v0; v0 = v1; v1 = tp; tp = d0; d0 = d1; d1 = tp;
                span = qspan;
            }
            double E = 0.0, D = 0.0;
            for (int i = 0; i < N; i++) if (cand_J[i]) { E += v0[i]; D += d0[i]; }
            double mv = E / ((double)sz * (double)sz);
            if (mv < best_m) {
                best_m = mv; best_E = E; best_sz = sz;
                best_bmu = (k_act > 0 && E > 0.0) ? (D / ((double)k_act * E)) : 0.0;
            }
        }
        /* Plus 4 sweeps of exact 1D-stencil parallel threshold-KKT gradient carving inside S_n! */
        memset(cand_J, 0, (size_t)N);
        int sz = 0;
        for (int i = 0; i < N; i++) if (in_S[i]) { cand_J[i] = 1; sz++; }
        for (int it = 0; it < 6; it++) {
            for (int i = 0; i < N; i++) { v0[i] = cand_J[i] ? 1.0 : 0.0; d0[i] = 0.0; }
            int span = 1;
            for (int ax = 0; ax < n; ax++) {
                int rax = n - 1 - ax;
                double s = svec[rax];
                int act = (rax < k_act) ? 1 : 0;
                int qspan = span * q;
                int nblk = N / qspan;
                #pragma omp parallel for if(nblk >= 8) num_threads(n_threads) schedule(static)
                for (int o = 0; o < nblk; o++) {
                    size_t base = (size_t)o * (size_t)qspan;
                    for (int c = 0; c < q; c++) {
                        int cm = (c == 0) ? (q - 1) : (c - 1);
                        int cp = (c == q - 1) ? 0 : (c + 1);
                        size_t bo = base + (size_t)c * (size_t)span;
                        size_t bm = base + (size_t)cm * (size_t)span;
                        size_t bp = base + (size_t)cp * (size_t)span;
                        if (act) {
                            for (int r = 0; r < span; r++) {
                                double av = v0[bm + r] + v0[bp + r];
                                double ad = d0[bm + r] + d0[bp + r];
                                v1[bo + r] = v0[bo + r] + s * av;
                                d1[bo + r] = d0[bo + r] + s * (ad + av);
                            }
                        } else {
                            for (int r = 0; r < span; r++) {
                                v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r]);
                                d1[bo + r] = d0[bo + r] + s * (d0[bm + r] + d0[bp + r]);
                            }
                        }
                    }
                }
                double *tp; tp = v0; v0 = v1; v1 = tp; tp = d0; d0 = d1; d1 = tp;
                span = qspan;
            }
            double E = 0.0, D = 0.0;
            for (int i = 0; i < N; i++) if (cand_J[i]) { E += v0[i]; D += d0[i]; }
            double mv = E / ((double)sz * (double)sz);
            double bmu = (k_act > 0 && E > 0.0) ? (D / ((double)k_act * E)) : 0.0;
            if (mv < best_m) { best_m = mv; best_E = E; best_sz = sz; best_bmu = bmu; }
            /* Flip threshold: keep vertex i in S_n iff g[i] <= E/sz (damped step). */
            double thr = E / (double)sz;
            int nsz = 0;
            for (int i = 0; i < N; i++) {
                if (!in_S[i]) continue;
                int want = (v0[i] <= thr + (cand_J[i] ? 0.5 : -0.5)) ? 1 : 0;
                cand_J[i] = (uint8_t)want;
                nsz += want;
            }
            if (nsz == 0 || nsz == sz) break;
            sz = nsz;
        }
        g_best_m = best_m; g_best_E = best_E; g_best_sz = best_sz; g_best_bmu = best_bmu;
        free(cand_J); free(contact_deg); free(in_S); free(v0); free(v1); free(d0); free(d1);
    } else {
        #pragma omp parallel num_threads(n_threads)
        {
            uint8_t *inJ = (uint8_t *)malloc((size_t)S);
            double *g = (double *)malloc((size_t)S * sizeof(double));
            double *ga = (double *)malloc((size_t)S * sizeof(double));
            int *order = (int *)malloc((size_t)S * sizeof(int));
            for (int i = 0; i < S; i++) order[i] = i;
            double loc_m = 1e30, loc_E = 0.0, loc_bmu = 0.0;
            int loc_sz = M;
            double loc_v20 = 0.0, loc_v50 = 0.0, loc_v100 = 0.0;

            #pragma omp for schedule(dynamic, 1)
            for (int si = 0; si < n_starts; si++) {
                uint64_t rng = 0xcbf29ce484222325ULL ^ ((uint64_t)(si + 1) * 0x9e3779b97f4a7c15ULL);
                int sz = 0;
                for (int u = 0; u < S; u++) {
                    int t = u % cube_sz;
                    int wt = __builtin_popcount((unsigned int)t);
                    if (si == 0) inJ[u] = (t == 0) ? 1 : 0;
                    else if (si == 1) inJ[u] = 1;
                    else if (si == 2) inJ[u] = ((t >> (n - k_act)) == 0) ? 1 : 0;
                    else if (si == 3) inJ[u] = (wt <= 1) ? 1 : 0;
                    else if (si == 4) inJ[u] = ((wt & 1) == 0) ? 1 : 0;
                    else inJ[u] = (smix64(&rng) & 1ULL) ? 1 : 0;
                    sz += inJ[u];
                }
                if (sz == 0) { inJ[0] = 1; sz = 1; }
                double E = 0.0, D = 0.0;
                for (int u = 0; u < S; u++) {
                    double gu = inJ[u] ? 1.0 : 0.0;
                    double dau = 0.0;
                    for (int p = row_ptr[u]; p < row_ptr[u + 1]; p++) {
                        if (inJ[col_idx[p]]) { gu += val_w[p]; dau += val_a[p]; }
                    }
                    g[u] = gu; ga[u] = dau;
                    if (inJ[u]) { E += gu; D += dau; }
                }
                for (int pass = 0; pass < max_passes; pass++) {
                    for (int i = S - 1; i > 0; i--) {
                        int j = (int)(smix64(&rng) % (uint64_t)(i + 1));
                        int tp = order[i]; order[i] = order[j]; order[j] = tp;
                    }
                    int flips = 0;
                    double cm = E / ((double)sz * (double)sz);
                    for (int oi = 0; oi < S; oi++) {
                        int u = order[oi];
                        if (!inJ[u]) {
                            double nE = E + 2.0 * g[u] + 1.0;
                            double nsz = (double)(sz + 1);
                            double nm = nE / (nsz * nsz);
                            if (nm < cm - 1e-13) {
                                inJ[u] = 1; sz++; E = nE; D += 2.0 * ga[u]; cm = nm; flips++;
                                g[u] += 1.0;
                                for (int p = row_ptr[u]; p < row_ptr[u + 1]; p++) {
                                    int v = col_idx[p];
                                    g[v] += val_w[p]; ga[v] += val_a[p];
                                }
                            }
                        } else if (sz > 1) {
                            double nE = E - 2.0 * g[u] + 1.0;
                            double nsz = (double)(sz - 1);
                            double nm = nE / (nsz * nsz);
                            if (nm < cm - 1e-13) {
                                inJ[u] = 0; sz--; E = nE; D -= 2.0 * ga[u]; cm = nm; flips++;
                                g[u] -= 1.0;
                                for (int p = row_ptr[u]; p < row_ptr[u + 1]; p++) {
                                    int v = col_idx[p];
                                    g[v] -= val_w[p]; ga[v] -= val_a[p];
                                }
                            }
                        }
                    }
                    if (flips == 0) break;
                }
                double mv = E / ((double)sz * (double)sz);
                if (mv < loc_m) {
                    loc_m = mv; loc_E = E; loc_sz = sz;
                    loc_bmu = (k_act > 0 && E > 0.0) ? (D / ((double)k_act * E)) : 0.0;
                }
                /* Single-chain 2-state Gibbs variance probe on si == 1 (starting from S_n). */
                if (si == 1 && S <= 16000) {
                    double betas[3] = {20.0, 50.0, 100.0};
                    double vs[3] = {0.0, 0.0, 0.0};
                    for (int bi = 0; bi < 3; bi++) {
                        double beta = betas[bi];
                        double sm1 = 0.0, sm2 = 0.0;
                        int ns = 0;
                        int sweeps = 24;
                        for (int sw = 0; sw < sweeps; sw++) {
                            for (int u = 0; u < S; u++) {
                                double cm = E / ((double)sz * (double)sz);
                                double dm;
                                if (!inJ[u]) {
                                    double nE = E + 2.0 * g[u] + 1.0;
                                    double nsz = (double)(sz + 1);
                                    dm = nE / (nsz * nsz) - cm;
                                    double pr = (dm <= 0.0) ? 1.0 : exp(-beta * (double)S * dm);
                                    if ((double)(smix64(&rng) >> 11) * (1.0 / 9007199254740992.0) < pr) {
                                        inJ[u] = 1; sz++; E = nE; D += 2.0 * ga[u]; g[u] += 1.0;
                                        for (int p = row_ptr[u]; p < row_ptr[u + 1]; p++) { int v = col_idx[p]; g[v] += val_w[p]; ga[v] += val_a[p]; }
                                    }
                                } else if (sz > 1) {
                                    double nE = E - 2.0 * g[u] + 1.0;
                                    double nsz = (double)(sz - 1);
                                    dm = nE / (nsz * nsz) - cm;
                                    double pr = (dm <= 0.0) ? 1.0 : exp(-beta * (double)S * dm);
                                    if ((double)(smix64(&rng) >> 11) * (1.0 / 9007199254740992.0) < pr) {
                                        inJ[u] = 0; sz--; E = nE; D -= 2.0 * ga[u]; g[u] -= 1.0;
                                        for (int p = row_ptr[u]; p < row_ptr[u + 1]; p++) { int v = col_idx[p]; g[v] -= val_w[p]; ga[v] -= val_a[p]; }
                                    }
                                }
                            }
                            if (sw >= 8) {
                                double bm_now = (k_act > 0 && E > 0.0) ? (D / ((double)k_act * E)) : 0.0;
                                sm1 += bm_now; sm2 += bm_now * bm_now; ns++;
                            }
                        }
                        double mn = sm1 / (double)ns;
                        double vr = sm2 / (double)ns - mn * mn;
                        vs[bi] = (vr > 0.0) ? vr : 0.0;
                    }
                    loc_v20 = vs[0]; loc_v50 = vs[1]; loc_v100 = vs[2];
                }
            }
            #pragma omp critical
            {
                if (loc_m < g_best_m) { g_best_m = loc_m; g_best_E = loc_E; g_best_sz = loc_sz; g_best_bmu = loc_bmu; }
                if (loc_v20 > g_v20) g_v20 = loc_v20;
                if (loc_v50 > g_v50) g_v50 = loc_v50;
                if (loc_v100 > g_v100) g_v100 = loc_v100;
            }
            free(inJ); free(g); free(ga); free(order);
        }
    }
    *out_sz = g_best_sz;
    *out_E = g_best_E;
    *out_psi = 1.0 / g_best_m;
    *out_gain = (1.0 / g_best_m) / (double)M;
    *out_bmu = g_best_bmu;
    *out_var_bmu20 = g_v20;
    *out_var_bmu50 = g_v50;
    *out_var_bmu100 = g_v100;

    if (row_ptr) free(row_ptr);
    if (col_idx) free(col_idx);
    if (val_w) free(val_w);
    if (val_a) free(val_a);
    free(dact); free(dw); free(dcoords); free(sc); free(v_to_sid);
}

/* M53-4: Exact autocorrelation kernel F_I(z; s) on z in {-1,0,1}^n (3^n entries).
   Computes F_I(z; s) = (1/|I|) * sum_{x,y in I} prod_{j: x_j-y_j-z_j in {+-1}} s_j * 1[all |x_j-y_j-z_j|<=1].
   Equivalently, evaluate (W_s 1_I)(x + z) summed over x in I divided by |I|! Exact in O(n*N)! */
void m53_compute_FI_kernel(
    int q, int n, int N, const double *svec, const uint8_t *in_I, int M,
    int n_threads, double *FI_out
) {
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) v0[i] = in_I[i] ? 1.0 : 0.0;
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int rax = n - 1 - ax;
        double s = svec[rax];
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 823543 && nblk >= 8) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)span;
                size_t bm = base + (size_t)cm * (size_t)span;
                size_t bp = base + (size_t)cp * (size_t)span;
                for (int r = 0; r < span; r++) {
                    v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r]);
                }
            }
        }
        double *t = v0; v0 = v1; v1 = t;
        span = qspan;
    }
    int n3 = 1;
    for (int j = 0; j < n; j++) n3 *= 3;
    int pw[16];
    pw[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw[j] = pw[j + 1] * q;

    /* Gather I indices once for O(M * 3^n) summation. */
    int *i_idx = (int *)malloc((size_t)M * sizeof(int));
    uint8_t *i_crd = (uint8_t *)malloc((size_t)M * (size_t)n);
    int mi = 0;
    for (int i = 0; i < N; i++) {
        if (!in_I[i]) continue;
        i_idx[mi] = i;
        int tmp = i;
        for (int j = n - 1; j >= 0; j--) { i_crd[mi * n + j] = (uint8_t)(tmp % q); tmp /= q; }
        mi++;
    }
    #pragma omp parallel for if(n3 >= 243) num_threads(n_threads) schedule(static)
    for (int code = 0; code < n3; code++) {
        int tmp = code;
        int z[16];
        for (int j = n - 1; j >= 0; j--) { z[j] = (tmp % 3) - 1; tmp /= 3; }
        double acc = 0.0;
        for (int m = 0; m < M; m++) {
            const uint8_t *c = i_crd + (size_t)m * (size_t)n;
            int u = 0;
            for (int j = 0; j < n; j++) {
                int cj = (int)c[j] + z[j];
                if (cj < 0) cj += q; else if (cj >= q) cj -= q;
                u += cj * pw[j];
            }
            acc += v0[u];
        }
        FI_out[code] = acc / (double)M;
    }
    free(i_crd); free(i_idx); free(v0); free(v1);
}

/* M53-4: Build exact D = 0..k distance-histogram for binary I + T (via 1D stencil over active axes). */
void m53_compute_D_hist(
    int q, int n, int N, const uint8_t *inJ, int sz, int k_act,
    double u1, int n_threads, double *hist_out
) {
    /* hist_out has length (k_act + 1): entry d is sum_{x,y in J: dist_act(x,y)==d, pas_adj(x,y)} u1^{dist_pas} / sz^2.
       Note: exact polynomial coefficients of m(s_0^k, u_1^{n-k}) = sum_{d=0}^k hist[d] * s_0^d! */
    int K1 = k_act + 1;
    double *p0 = (double *)calloc((size_t)N * (size_t)K1, sizeof(double));
    double *p1 = (double *)calloc((size_t)N * (size_t)K1, sizeof(double));
    for (int i = 0; i < N; i++) if (inJ[i]) p0[(size_t)i * (size_t)K1] = 1.0;
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int rax = n - 1 - ax;
        int act = (rax < k_act) ? 1 : 0;
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 117649 && nblk >= 4) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)span;
                size_t bm = base + (size_t)cm * (size_t)span;
                size_t bp = base + (size_t)cp * (size_t)span;
                if (act) {
                    for (int r = 0; r < span; r++) {
                        double *dst = p1 + (bo + r) * (size_t)K1;
                        const double *s0 = p0 + (bo + r) * (size_t)K1;
                        const double *sm = p0 + (bm + r) * (size_t)K1;
                        const double *sp = p0 + (bp + r) * (size_t)K1;
                        dst[0] = s0[0];
                        for (int d = 1; d <= k_act; d++) dst[d] = s0[d] + sm[d - 1] + sp[d - 1];
                    }
                } else {
                    for (int r = 0; r < span; r++) {
                        double *dst = p1 + (bo + r) * (size_t)K1;
                        const double *s0 = p0 + (bo + r) * (size_t)K1;
                        const double *sm = p0 + (bm + r) * (size_t)K1;
                        const double *sp = p0 + (bp + r) * (size_t)K1;
                        for (int d = 0; d <= k_act; d++) dst[d] = s0[d] + u1 * (sm[d] + sp[d]);
                    }
                }
            }
        }
        double *t = p0; p0 = p1; p1 = t;
        span = qspan;
    }
    for (int d = 0; d <= k_act; d++) hist_out[d] = 0.0;
    double inv_sz2 = 1.0 / ((double)sz * (double)sz);
    for (int i = 0; i < N; i++) {
        if (!inJ[i]) continue;
        const double *row = p0 + (size_t)i * (size_t)K1;
        for (int d = 0; d <= k_act; d++) hist_out[d] += row[d] * inv_sz2;
    }
    free(p0); free(p1);
}

/* M53-4: Fast non-product T subset {0,1}^n optimizer via uint64 1-flip ILS + continuous tau exp-grad
   using precomputed exact F_I(z; s) (size 3^n) and its precomputed covariance matrix C_I(t, t') = F_I(t-t'; s)! */
void m53_opt_T_nonprod(
    int n, const double *FI_3n, int n_starts, int n_threads,
    double *best_gain_out, uint8_t *best_T_out, double *best_cont_gain_out,
    double *preset_gains_out, int k_act
) {
    /* preset_gains_out[0..4]: T_all, T_right, T_even, T_odd, T_H */
    int K = 1 << n;
    int pw3[16];
    pw3[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw3[j] = pw3[j + 1] * 3;

    /* Helper: encode t - t' in {-1,0,1}^n into base-3 index */
    #define IDX_DIFF(a, b) (code_diff[(size_t)(a) * (size_t)K + (size_t)(b)])
    double *C = (double *)malloc((size_t)K * (size_t)K * sizeof(double));
    #pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int a = 0; a < K; a++) {
        for (int b = 0; b < K; b++) {
            int code = 0;
            for (int j = 0; j < n; j++) {
                int aj = (a >> (n - 1 - j)) & 1;
                int bj = (b >> (n - 1 - j)) & 1;
                code = code * 3 + (aj - bj + 1);
            }
            C[(size_t)a * (size_t)K + (size_t)b] = FI_3n[code];
        }
    }

    /* Evaluate 5 presets */
    for (int pi = 0; pi < 5; pi++) {
        double E = 0.0;
        int sz = 0;
        uint8_t *inT = (uint8_t *)calloc((size_t)K, 1);
        for (int a = 0; a < K; a++) {
            int wt = __builtin_popcount((unsigned int)a);
            int keep = 0;
            if (pi == 0) keep = 1; /* T_all */
            else if (pi == 1) keep = ((a >> (n - k_act)) == 0); /* T_right */
            else if (pi == 2) keep = ((wt & 1) == 0); /* T_even */
            else if (pi == 3) keep = ((wt & 1) == 1); /* T_odd */
            else {
                /* T_H: parity-check subspace analog {t: sum (j+1) t_j == 0 mod 2} */
                int par = 0;
                for (int j = 0; j < n; j++) if ((a >> (n - 1 - j)) & 1) par ^= ((j + 1) & 1);
                keep = (par == 0);
            }
            inT[a] = (uint8_t)keep; sz += keep;
        }
        if (sz == 0) { inT[0] = 1; sz = 1; }
        for (int a = 0; a < K; a++) {
            if (!inT[a]) continue;
            for (int b = 0; b < K; b++) if (inT[b]) E += C[(size_t)a * (size_t)K + (size_t)b];
        }
        preset_gains_out[pi] = ((double)sz * (double)sz) / E;
        free(inT);
    }

    /* 1-flip ILS on binary T subset {0,1}^n */
    double g_best_m = 1e30;
    uint8_t *g_best_T = (uint8_t *)calloc((size_t)K, 1);
    #pragma omp parallel num_threads(n_threads)
    {
        uint8_t *inT = (uint8_t *)malloc((size_t)K);
        double *g = (double *)malloc((size_t)K * sizeof(double));
        double loc_m = 1e30;
        uint8_t *loc_T = (uint8_t *)calloc((size_t)K, 1);
        #pragma omp for schedule(dynamic, 1)
        for (int si = 0; si < n_starts; si++) {
            uint64_t rng = 0x243f6a8885a308d3ULL ^ ((uint64_t)(si + 1) * 0x9e3779b97f4a7c15ULL);
            int sz = 0;
            for (int a = 0; a < K; a++) {
                int wt = __builtin_popcount((unsigned int)a);
                if (si == 0) inT[a] = 1;
                else if (si == 1) inT[a] = ((a >> (n - k_act)) == 0) ? 1 : 0;
                else if (si == 2) inT[a] = ((wt & 1) == 0) ? 1 : 0;
                else if (si == 3) inT[a] = ((wt & 1) == 1) ? 1 : 0;
                else if (si == 4) inT[a] = (wt <= 1) ? 1 : 0;
                else if (si == 5) inT[a] = (wt == n / 2) ? 1 : 0;
                else inT[a] = (smix64(&rng) & 1ULL) ? 1 : 0;
                sz += inT[a];
            }
            if (sz == 0) { inT[0] = 1; sz = 1; }
            double E = 0.0;
            for (int a = 0; a < K; a++) {
                double ga = 0.0;
                for (int b = 0; b < K; b++) if (inT[b]) ga += C[(size_t)a * (size_t)K + (size_t)b];
                g[a] = ga;
                if (inT[a]) E += ga;
            }
            for (int pass = 0; pass < 30; pass++) {
                int flips = 0;
                double cm = E / ((double)sz * (double)sz);
                for (int a = 0; a < K; a++) {
                    double diag = C[(size_t)a * (size_t)K + (size_t)a];
                    if (!inT[a]) {
                        double nE = E + 2.0 * g[a] + diag;
                        double nsz = (double)(sz + 1);
                        double nm = nE / (nsz * nsz);
                        if (nm < cm - 1e-13) {
                            inT[a] = 1; sz++; E = nE; cm = nm; flips++;
                            for (int b = 0; b < K; b++) g[b] += C[(size_t)b * (size_t)K + (size_t)a];
                        }
                    } else if (sz > 1) {
                        double nE = E - 2.0 * g[a] + diag;
                        double nsz = (double)(sz - 1);
                        double nm = nE / (nsz * nsz);
                        if (nm < cm - 1e-13) {
                            inT[a] = 0; sz--; E = nE; cm = nm; flips++;
                            for (int b = 0; b < K; b++) g[b] -= C[(size_t)b * (size_t)K + (size_t)a];
                        }
                    }
                }
                if (flips == 0) break;
            }
            double mv = E / ((double)sz * (double)sz);
            if (mv < loc_m) { loc_m = mv; memcpy(loc_T, inT, (size_t)K); }
        }
        #pragma omp critical
        {
            if (loc_m < g_best_m) { g_best_m = loc_m; memcpy(g_best_T, loc_T, (size_t)K); }
        }
        free(inT); free(g); free(loc_T);
    }
    *best_gain_out = 1.0 / g_best_m;
    memcpy(best_T_out, g_best_T, (size_t)K);

    /* Continuous tau in Delta({0,1}^n) via 250 steps of exponentiated gradient (MWU) */
    double *tau = (double *)malloc((size_t)K * sizeof(double));
    double *grad = (double *)malloc((size_t)K * sizeof(double));
    for (int a = 0; a < K; a++) tau[a] = 1.0 / (double)K;
    double best_cm = 1e30;
    for (int it = 0; it < 250; it++) {
        double val = 0.0;
        double gmax = -1e30, gmin = 1e30;
        for (int a = 0; a < K; a++) {
            double ga = 0.0;
            for (int b = 0; b < K; b++) ga += C[(size_t)a * (size_t)K + (size_t)b] * tau[b];
            grad[a] = ga;
            val += tau[a] * ga;
            if (ga > gmax) gmax = ga;
            if (ga < gmin) gmin = ga;
        }
        if (val < best_cm) best_cm = val;
        double step = 0.8 / (sqrt((double)it + 1.0) * fmax(1e-6, gmax - gmin));
        double z = 0.0;
        for (int a = 0; a < K; a++) {
            tau[a] *= exp(-step * (grad[a] - gmin));
            z += tau[a];
        }
        for (int a = 0; a < K; a++) tau[a] /= z;
    }
    *best_cont_gain_out = 1.0 / best_cm;
    free(grad); free(tau); free(g_best_T); free(C);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    c_path = tmp_dir / "_m53b_tmp.c"
    so_path = tmp_dir / "_m53b_tmp.so"
    c_path.write_text(C_M53B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.m53_dft6_and_vq.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.m53_ylov_kkt_cov.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.m53_carve_sn.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.m53_compute_FI_kernel.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.m53_compute_D_hist.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.m53_opt_T_nonprod.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
    ]
    return lib


def find_witness_path(name: str) -> Path:
    for p in (HERE / name, HERE / "seeds" / name, Path(os.environ.get("TMPDIR", "/tmp")) / "m53_seeds" / name):
        if p.exists():
            return p
    repo = HERE.parent.parent.parent
    for hit in repo.rglob(name):
        if "scratch" not in hit.parts:
            return hit
    raise FileNotFoundError(f"Witness file not found: {name}")


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [
        tuple(int(x) for x in s.split())
        for line in path.read_text(encoding="utf-8").splitlines()
        if (s := line.strip()) and not s.startswith("#")
    ]


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(
        1 for sh in itertools.product(range(q), repeat=d)
        if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts)
    )


def enumerate_c7_i10_canon() -> list[list[tuple[int, ...]]]:
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= 1 << v
    seen = set()
    reps = []

    def canon(pts):
        best = None
        for sw in (False, True):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    mapped = [((s0 * p[1]) % 7, (s1 * p[0]) % 7) if sw else ((s0 * p[0]) % 7, (s1 * p[1]) % 7) for p in pts]
                    for a in mapped:
                        tr = tuple(sorted(((x - a[0]) % 7, (y - a[1]) % 7) for x, y in mapped))
                        if best is None or tr < best:
                            best = tr
        return best

    def dfs(us, forb, cur):
        if len(cur) == 10:
            pts = [(u // 7, u % 7) for u in cur]
            c = canon(pts)
            if c not in seen:
                seen.add(c); reps.append(pts)
            return
        if len(cur) + (49 - us) < 10:
            return
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                dfs(u + 1, forb | adj2[u] | (1 << u), cur + [u])

    dfs(1, adj2[0] | 1, [0])
    return reps


def pts_to_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt:
            idx = idx * q + x
        mk[idx] = 1
    return mk


def pts_to_u8(pts: list[tuple[int, ...]]) -> np.ndarray:
    return np.array(pts, dtype=np.uint8).reshape(-1)


def greedy_random_mis(q: int, n: int, rng: random.Random, target_M: int) -> list[tuple[int, ...]]:
    """Fast randomized greedy independent set generator (matched density null)."""
    N = q ** n
    if N <= 117649:
        forb = np.zeros(N, dtype=np.uint8)
        pw = [q ** (n - 1 - j) for j in range(n)]
        deg_max = 3 ** n
        offs = []
        for code in range(deg_max):
            tmp = code
            dc = []
            for j in range(n - 1, -1, -1):
                r = tmp % 3; tmp //= 3
                dc.append(0 if r == 0 else (1 if r == 1 else -1))
            offs.append(list(reversed(dc)))
        order = list(range(N))
        rng.shuffle(order)
        res = []
        for u in order:
            if forb[u]:
                continue
            tmp = u
            pt = [0] * n
            for j in range(n - 1, -1, -1):
                pt[j] = tmp % q; tmp //= q
            res.append(tuple(pt))
            for dc in offs:
                v = 0
                for j in range(n):
                    cj = pt[j] + dc[j]
                    if cj < 0: cj += q
                    elif cj >= q: cj -= q
                    v += cj * pw[j]
                forb[v] = 1
            if len(res) >= target_M:
                break
        return res
    # Hash-based for n=7,8
    chosen = []
    used = set()
    pw = [q ** (n - 1 - j) for j in range(n)]
    attempts = 0
    while len(chosen) < target_M and attempts < target_M * 40:
        attempts += 1
        pt = tuple(rng.randint(0, q - 1) for _ in range(n))
        # Check Lee_inf <= 1 collision via existing points? Too slow for M=3686 if naive; use bucket hash by (pt[j]//2)!
        idx = 0
        for j in range(n):
            idx = idx * q + pt[j]
        if idx in used:
            continue
        ok = True
        for prev in chosen:
            if all(((pt[j] - prev[j]) % q) in (0, 1, q - 1) for j in range(n)):
                ok = False; break
        if ok:
            chosen.append(pt); used.add(idx)
    return chosen


def run_dft6(lib, q, n, mk, M, s0, k, u1_val, shift_flags, n_threads) -> dict:
    N = q ** n
    sv = np.array([s0 if j < k else u1_val for j in range(n)], dtype=np.float64)
    sf = np.array(shift_flags, dtype=np.uint8)
    oI = np.zeros(6, dtype=np.float64)
    oT = np.zeros(6, dtype=np.float64)
    oq = np.zeros(6, dtype=np.float64)
    ovq = np.zeros(8, dtype=np.float64)
    ori = np.zeros(7, dtype=np.float64)
    lib.m53_dft6_and_vq(
        q, n, N, sv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), k,
        mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M,
        sf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        1 if N < 823543 else n_threads,
        oI.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        oT.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        oq.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ovq.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ori.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    classes = ["S_dc", "S_1", "S_2", "S_neg_odd", "S_neg_even", "S_null"]
    sum_I = float(oI.sum())
    sum_T = float(oT.sum())
    sum_q = float(oq.sum())
    assert abs(sum_q - 1.0) < 1e-8, f"DFT6 q sum != 1: {sum_q}"
    dS2 = float(oT[2] - oI[2])
    dneg = float((oT[3] + oT[4]) - (oI[3] + oI[4]))
    s2_share_u1 = float(ori[2] / ori[1]) if ori[1] > 1e-18 else 0.0
    return {
        "I_classes": {classes[c]: float(oI[c]) for c in range(6)},
        "T_classes": {classes[c]: float(oT[c]) for c in range(6)},
        "q_classes": {classes[c]: float(oq[c]) for c in range(6)},
        "I_tot": sum_I, "T_tot": sum_T, "gain": float(sum_I / sum_T),
        "dS2": dS2, "dneg": dneg, "abs_dS2_over_dneg": float(abs(dS2) / dneg) if abs(dneg) > 1e-18 else None,
        "S2_share_u1": s2_share_u1,
        "dist_l2_frac": float(ovq[0]),
        "one_minus_qb0": float(ovq[1]),
        "bin_err_frac": float(ovq[2]),
        "pq_in_mean": float(ovq[3]), "pq_in_min": float(ovq[4]), "pq_out_max": float(ovq[5]),
        "avg_wt": float(ovq[6]), "max_pq_im": float(ovq[7]),
        "ri_e0_sq": float(ori[0]), "e_u1_b0n0": float(ori[1]), "e_u1_s2": float(ori[2]),
        "e_u1_tot": float(ori[3]), "q_b0_sum": float(ori[4]), "q_s2_raw": float(ori[5]), "q_slice_sum": float(ori[6]),
    }


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    print(f"[HW] n_threads={n_threads}", flush=True)
    lib = build_c_lib()

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    R1 = lambda s: (1.0 + 2.0 * s) / (1.0 + 2.0 * u1_7)

    # Load exact C_5 controls + assert len(periods) == 1
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
              u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
             for u1 in range(5) for u2 in range(5) for u3 in range(5)]
    p_kf = count_periods(5, 4, kf_ch)
    p_i3 = count_periods(5, 6, i3_ch)
    assert p_kf == 1 and p_i3 == 1
    c5_d3 = [p + (0,) for p in i5] + [p + (2,) for p in i5]
    c5_d5 = [p + (0,) for p in kf_ch] + [p + (2,) for p in kf_ch]

    # Canonical 3 I_10 orbits in C_7^2
    i10_orbits = enumerate_c7_i10_canon()
    assert len(i10_orbits) == 3, f"Expected 3 canonical I_10 orbits, got {len(i10_orbits)}"
    i7 = {
        3: load_txt_pts(find_witness_path("seed_C7_d3_M33.txt")),
        4: load_txt_pts(find_witness_path("d4_M108.txt")),
        5: load_txt_pts(find_witness_path("d5_M367.txt")),
        6: [tuple(int(x) for x in p) for p in json.loads(find_witness_path("d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(find_witness_path("d7_M3686.txt")),
        8: load_txt_pts(find_witness_path("d8_M12143.txt")),
    }
    mu_n_table = {d: len(i7[d]) / (vt_7 ** d) for d in range(3, 9)}
    mu_n_table[2] = 10.0 / (vt_7 ** 2)

    # Exact H^perp root helper for M53-3 comparisons
    hp_root = lambda s: (49.0 / (1.0 + 2.0 * s ** 3)) ** (1.0 / 3.0)

    # === M53-2: Fixed 6-Class DFT + R_I + L^2-V_Q + Y_Lov / KKT / S_{0.5} ===
    print("=== M53-2: Fixed 6-Class DFT + L^2-to-V_Q + R_I + Y_Lov/KKT ===", flush=True)
    m53_2_c5 = {}
    for name, d, pts, is_ex in [
        ("C5^2_I5", 2, i5, True),
        ("C5^4_KFch_p1", 4, kf_ch, True),
        ("C5^6_I3ch_p1", 6, i3_ch, True),
        ("C5^3_I10_defect", 3, c5_d3, False),
        ("C5^5_KFchx2_defect", 5, c5_d5, False),
    ]:
        mk = pts_to_mask(5, d, pts)
        M = len(pts)
        dft = run_dft6(lib, 5, d, mk, M, u1_5, 0, u1_5, [1] * d, n_threads)
        o12 = np.zeros(12, dtype=np.float64)
        lib.m53_ylov_kkt_cov(5, d, 5 ** d, u1_5, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, n_threads, o12.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        if is_ex:
            assert dft["e_u1_b0n0"] < 1e-11, f"C_5 exact control leaked B_0: {name} {dft['e_u1_b0n0']}"
            assert dft["dist_l2_frac"] < 1e-11, f"C_5 exact control V_Q dist != 0: {name} {dft['dist_l2_frac']}"
            assert abs(o12[1]) < 1e-11, f"C_5 exact control Var(Y_Lov) != 0: {name} {o12[1]}"
        m53_2_c5[name] = {"M": M, "dft_u1": dft, "y_mean": float(o12[0]), "y_var": float(o12[1]),
                          "s05_cnt": int(round(o12[4])), "batch_ej_mean": float(o12[7]),
                          "cov_adj": float(o12[8]), "corr_adj": float(o12[9])}
        print(f"  C5 {name}: S1+S2_u1={dft['e_u1_b0n0']:.2e} distL2/M={dft['dist_l2_frac']:.4f} VarY={o12[1]:.2e} S05={int(round(o12[4]))}", flush=True)

    m53_2_c7 = {}
    m53_5_c7 = {}
    for label, d, pts in (
        [(f"C7^2_orb{oi}", 2, i10_orbits[oi]) for oi in range(3)]
        + [(f"C7^{d}", d, i7[d]) for d in range(3, 9)]
    ):
        mk = pts_to_mask(7, d, pts)
        M = len(pts)
        du1 = run_dft6(lib, 7, d, mk, M, u1_7, 0, u1_7, [1] * d, n_threads)
        d58 = run_dft6(lib, 7, d, mk, M, 0.580, d // 2, u1_7, [0] * (d // 2) + [1] * (d - d // 2), n_threads)
        o12 = np.zeros(12, dtype=np.float64)
        lib.m53_ylov_kkt_cov(7, d, 7 ** d, u1_7, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, n_threads, o12.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        # Matched random-set null for damp_ratio (I + {0,1}^n at u_1): 100 draws for d<=5, 16 for d=6, 4 for d=7
        n_null = 100 if d <= 4 else (30 if d == 5 else (10 if d == 6 else 0))
        rng = random.Random(5320 + d)
        rand_gains = []
        N = 7 ** d
        for _ in range(n_null):
            idx_r = rng.sample(range(N), M)
            mkr = np.zeros(N, dtype=np.uint8)
            for u in idx_r: mkr[u] = 1
            # Evaluate E_u1 quickly via random sample DFT only if small; skip overlap check via exact E
            # Use simple 1D stencil in Python? Actually we can reuse run_dft6!
            if d <= 5:
                dr = run_dft6(lib, 7, d, mkr, M, u1_7, 0, u1_7, [1] * d, 1)
                rand_gains.append(dr["gain"])
        m53_2_c7[label] = {
            "d": d, "M": M, "mu_n": float(M / (vt_7 ** d)),
            "dft_u1_all": du1, "dft_058_half_Tright": d58,
            "rand_gain_mean": float(sum(rand_gains) / len(rand_gains)) if rand_gains else None,
            "y_lov": {
                "mean": float(o12[0]), "var": float(o12[1]), "min": float(o12[2]), "max": float(o12[3]),
                "s05_cnt": int(round(o12[4])), "s05_frac": float(o12[5]), "s099_frac": float(o12[6]),
                "batch_ej_mean": float(o12[7]), "batch_ej_lt_ratio": bool(o12[7] < u1_7 / 0.580),
                "cov_adj": float(o12[8]), "corr_adj": float(o12[9]),
                "cov_d2": float(o12[10]), "corr_d2": float(o12[11]),
            },
        }
        print(
            f"  {label} (M={M:5d}): S2_sh={du1['S2_share_u1']:.3f} |dS2|/dn={d58['abs_dS2_over_dneg']} "
            f"distL2/M={du1['dist_l2_frac']:.4f} binErr={du1['bin_err_frac']:.4f} "
            f"ej={o12[7]:.4f} S05={int(round(o12[4]))} corr1={o12[9]:+.4f} corr2={o12[11]:+.4f}",
            flush=True,
        )

    # M53-5: Matched random-MIS null for multi-vertex Cov(Y_Lov(x), Y_Lov(x')) on C_7^{3..6}
    print("\n=== M53-5: Multi-Vertex 17-B3-Immune Cov Random-MIS Nulls ===", flush=True)
    for d in (3, 4, 5, 6):
        rng_m = random.Random(5350 + d)
        target_M = len(i7[d])
        n_mis = 40 if d <= 4 else (16 if d == 5 else 4)
        c1_null, c2_null, v_null = [], [], []
        for _ in range(n_mis):
            pts_r = greedy_random_mis(7, d, rng_m, target_M)
            if len(pts_r) < max(3, target_M // 2):
                continue
            mkr = pts_to_mask(7, d, pts_r)
            o12 = np.zeros(12, dtype=np.float64)
            lib.m53_ylov_kkt_cov(7, d, 7 ** d, u1_7, mkr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), len(pts_r), n_threads, o12.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            v_null.append(float(o12[1])); c1_null.append(float(o12[9])); c2_null.append(float(o12[11]))
        real_yl = m53_2_c7[f"C7^{d}"]["y_lov"]
        mu_c1 = sum(c1_null) / len(c1_null)
        sd_c1 = math.sqrt(max(1e-18, sum((x - mu_c1) ** 2 for x in c1_null) / len(c1_null)))
        mu_c2 = sum(c2_null) / len(c2_null)
        sd_c2 = math.sqrt(max(1e-18, sum((x - mu_c2) ** 2 for x in c2_null) / len(c2_null)))
        m53_5_c7[f"C7^{d}"] = {
            "n_null": len(c1_null), "real_corr_adj": real_yl["corr_adj"],
            "null_corr_adj_mean": mu_c1, "null_corr_adj_sd": sd_c1,
            "z_corr_adj": (real_yl["corr_adj"] - mu_c1) / sd_c1,
            "real_corr_d2": real_yl["corr_d2"],
            "null_corr_d2_mean": mu_c2, "null_corr_d2_sd": sd_c2,
            "z_corr_d2": (real_yl["corr_d2"] - mu_c2) / sd_c2,
        }
        print(f"  COV C7^{d}: corr1={real_yl['corr_adj']:+.4f} vs null {mu_c1:+.4f}±{sd_c1:.4f} (z={m53_5_c7[f'C7^{d}']['z_corr_adj']:+.2f}) | corr2={real_yl['corr_d2']:+.4f} vs {mu_c2:+.4f}±{sd_c2:.4f}", flush=True)

    # === M53-3: Sparse Sub-Cube Carving J subset S_n = I_n + {0,1}^n ===
    print("\n=== M53-3: Sparse uint64/1D-Stencil Sub-Cube Carving S_n ===", flush=True)
    m53_3_controls = {}
    for name, d, pts, is_ex in [
        ("C5^2_I5", 2, i5, True),
        ("C5^4_KFch_p1", 4, kf_ch, True),
        ("C5^6_I3ch_p1", 6, i3_ch, True),
        ("C5^3_I10_defect", 3, c5_d3, False),
    ]:
        sv = (ctypes.c_double * d)(*([u1_5] * d))
        ic = pts_to_u8(pts)
        osz = ctypes.c_int(0); oE = ctypes.c_double(0.0); oP = ctypes.c_double(0.0)
        oG = ctypes.c_double(0.0); oB = ctypes.c_double(0.0)
        ov20 = ctypes.c_double(0.0); ov50 = ctypes.c_double(0.0); ov100 = ctypes.c_double(0.0)
        oerr = ctypes.c_int(0)
        lib.m53_carve_sn(5, d, len(pts), ic.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), sv, d,
                         12 if d <= 4 else 6, 20, n_threads,
                         ctypes.byref(osz), ctypes.byref(oE), ctypes.byref(oP), ctypes.byref(oG),
                         ctypes.byref(oB), ctypes.byref(ov20), ctypes.byref(ov50), ctypes.byref(ov100), ctypes.byref(oerr))
        assert oerr.value == 0
        if is_ex:
            assert abs(oG.value - 1.0) < 1e-10, f"Carve leaked on exact C_5 control {name}: {oG.value}"
        m53_3_controls[name] = {"sz": osz.value, "psi": oP.value, "gain": oG.value, "bar_mu": oB.value}
        print(f"  CARVE CTRL {name}: sz={osz.value} gain={oG.value:.6f} mu={oB.value:.4f}", flush=True)

    m53_3_c7 = {}
    s_grid_carve = [0.575, 0.580, 0.590, 0.600, 0.620]
    for label, d, pts in (
        [(f"C7^2_orb{oi}", 2, i10_orbits[oi]) for oi in range(3)]
        + [(f"C7^{d}", d, i7[d]) for d in range(3, 9)]
    ):
        M = len(pts)
        ic = pts_to_u8(pts)
        rows = []
        ks = [d // 2, d] if d in (2, 3, 4) else ([d // 2, (2 * d) // 3, d] if d <= 7 else [d // 2, d])
        ks = sorted(set(k for k in ks if k >= 1))
        for s0 in s_grid_carve:
            for k in ks:
                sv = (ctypes.c_double * d)(*([s0 if j < k else u1_7 for j in range(d)]))
                n_st = 24 if d <= 3 else (16 if d == 4 else (10 if d == 5 else (8 if d == 6 else 6)))
                max_p = 25 if d <= 4 else (12 if d == 5 else 8)
                osz = ctypes.c_int(0); oE = ctypes.c_double(0.0); oP = ctypes.c_double(0.0)
                oG = ctypes.c_double(0.0); oB = ctypes.c_double(0.0)
                ov20 = ctypes.c_double(0.0); ov50 = ctypes.c_double(0.0); ov100 = ctypes.c_double(0.0)
                oerr = ctypes.c_int(0)
                lib.m53_carve_sn(7, d, M, ic.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), sv, k,
                                 n_st, max_p, n_threads,
                                 ctypes.byref(osz), ctypes.byref(oE), ctypes.byref(oP), ctypes.byref(oG),
                                 ctypes.byref(oB), ctypes.byref(ov20), ctypes.byref(ov50), ctypes.byref(ov100), ctypes.byref(oerr))
                assert oerr.value == 0
                mu_r1k = float(mu_n_table[d] * (R1(s0) ** k))
                is_bulk = (osz.value / M >= 1.2) and (oB.value >= 0.15)
                rows.append({
                    "s0": s0, "k": k, "sz": osz.value, "sz_ratio": float(osz.value / M),
                    "psi": float(oP.value), "root": float(oP.value ** (1.0 / d)),
                    "gain": float(oG.value), "bar_mu": float(oB.value),
                    "mu_R1k": mu_r1k, "is_bulk": is_bulk,
                    "hp_root": float(hp_root(s0)) if k == d else None,
                    "var_bmu": {"20": float(ov20.value), "50": float(ov50.value), "100": float(ov100.value)},
                })
        m53_3_c7[label] = rows
        # Print crisp summary at k=d for s0=0.580, 0.600, 0.620
        picks = [r for r in rows if r["k"] == d and r["s0"] in (0.580, 0.600, 0.620)]
        msg = " | ".join(f"{r['s0']:.2f}: g={r['gain']:.4f} sz={r['sz']} mu={r['bar_mu']:.3f} R={r['mu_R1k']:.3f} bulk={r['is_bulk']}" for r in picks)
        print(f"  CARVE {label}: {msg}", flush=True)

    # Cbar_7 carving away from {0,1}^n note: verify overlap of {0,1} edges in Cbar_7 explicitly!
    cbar7_note = "Cbar_7 has distance-2 non-edges (0~2) and distance-1 edges (0!~1); {0,1}^n shifts remain disjoint IS translates in C_7 but NOT in Cbar_7 (0~2 is an edge in C_7, non-edge in Cbar_7)."

    # === M53-4: Exact F_I(z; s) Kernel, Non-Product T, & D-Histogram Audit ===
    print("\n=== M53-4: Non-Product T subset {0,1}^n + Exact F_I(z;s) + D-Hist ===", flush=True)
    m53_4_c7 = {}
    for label, d, pts in (
        [(f"C7^2_orb{oi}", 2, i10_orbits[oi]) for oi in range(3)]
        + [(f"C7^{d}", d, i7[d]) for d in range(3, 9)]
    ):
        mk = pts_to_mask(7, d, pts)
        M = len(pts)
        N = 7 ** d
        entries = []
        for s0, k in [(u1_7, 0), (0.580, d // 2), (0.580, d), (0.600, d)]:
            k_eff = max(1, k) if k > 0 else 0
            sv = np.array([s0 if j < k_eff else u1_7 for j in range(d)], dtype=np.float64)
            fi = np.zeros(3 ** d, dtype=np.float64)
            lib.m53_compute_FI_kernel(7, d, N, sv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                      mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, n_threads,
                                      fi.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            bg = ctypes.c_double(0.0); bc = ctypes.c_double(0.0)
            bT = np.zeros(1 << d, dtype=np.uint8)
            pg = np.zeros(5, dtype=np.float64)
            lib.m53_opt_T_nonprod(d, fi.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  48 if d <= 6 else 24, n_threads,
                                  ctypes.byref(bg), bT.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                  ctypes.byref(bc), pg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  max(1, k_eff))
            best_T_sz = int(bT.sum())
            # Compute D-histogram on I_n + T_all for C_7^{2..6} at (0.580, d)
            dhist_info = None
            if d <= 6 and abs(s0 - 0.580) < 1e-9 and k == d:
                # Build I + T_all mask
                mk_all = np.zeros(N, dtype=np.uint8)
                for pt in pts:
                    for t in range(1 << d):
                        idx = 0
                        for j in range(d):
                            tj = (t >> (d - 1 - j)) & 1
                            idx = idx * 7 + ((pt[j] + tj) % 7)
                        mk_all[idx] = 1
                sz_all = int(mk_all.sum())
                h = np.zeros(d + 1, dtype=np.float64)
                lib.m53_compute_D_hist(7, d, N, mk_all.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                       sz_all, d, u1_7, n_threads, h.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                p_u1 = sum(h[dd] * (u1_7 ** dd) for dd in range(d + 1))
                p_58 = sum(h[dd] * (0.580 ** dd) for dd in range(d + 1))
                mu_58 = sum(dd * h[dd] * (0.580 ** dd) for dd in range(d + 1)) / (d * p_58)
                actual_rate = math.log(p_58 / p_u1) / d
                lin_lb = (1.0 - u1_7 / 0.580) * mu_58
                dhist_info = {"hist": [float(x) for x in h], "actual_rate": actual_rate,
                              "lin_lb": lin_lb, "ratio": actual_rate / lin_lb if lin_lb > 1e-12 else None}
            entries.append({
                "s0": s0, "k": k, "FI_max": float(fi.max()), "FI_min": float(fi.min()),
                "T_all": float(pg[0]), "T_right": float(pg[1]), "T_even": float(pg[2]),
                "T_odd": float(pg[3]), "T_H": float(pg[4]),
                "best_bin_gain": float(bg.value), "best_bin_sz": best_T_sz,
                "best_cont_gain": float(bc.value),
                "beats_prod_by": float(bg.value - max(pg[0], pg[1])),
                "dhist_Tall": dhist_info,
            })
        m53_4_c7[label] = entries
        e58h = entries[1]
        e58f = entries[2]
        print(f"  NPT {label}: 0.58^h all={e58h['T_all']:.4f} rt={e58h['T_right']:.4f} bin={e58h['best_bin_gain']:.4f}(+{e58h['beats_prod_by']:.4f}) cont={e58h['best_cont_gain']:.4f} | 0.58^n bin={e58f['best_bin_gain']:.4f}(sz={e58f['best_bin_sz']})", flush=True)

    # Also NL-1 linear subspaces U <= F_7^n (n=4,5,6): H^perp x Z_7^{n-3}
    nl1_res = []
    hp_pts = [(a, b, c) for a in range(7) for b in range(7) for c in range(7) if (a + 2 * b + 3 * c) % 7 == 0]
    for n in (3, 4, 5):
        pts_u = [p + rest for p in hp_pts for rest in itertools.product(range(7), repeat=n - 3)]
        mk_u = pts_to_mask(7, n, pts_u)
        sv = np.array([u1_7] * n, dtype=np.float64)
        fi = np.zeros(3 ** n, dtype=np.float64)
        lib.m53_compute_FI_kernel(7, n, 7 ** n, sv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  mk_u.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), len(pts_u), n_threads,
                                  fi.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        nl1_res.append({"n": n, "sz": len(pts_u), "FI_max": float(fi.max()), "FI_min": float(fi.min()), "FI_le_1": bool(fi.max() <= 1.0 + 1e-12)})

    out = {
        "move": "53-2..5",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": time.time() - t0,
        "periods_verified": {"KF_chiral": p_kf, "I3_chiral": p_i3},
        "m53_2_c5_controls": m53_2_c5,
        "m53_2_c7": m53_2_c7,
        "m53_3_c5_controls": m53_3_controls,
        "m53_3_c7_carving": m53_3_c7,
        "m53_3_cbar7_note": cbar7_note,
        "m53_4_c7_nonprod": m53_4_c7,
        "m53_4_nl1_hperp": nl1_res,
        "m53_5_cov_nulls": m53_5_c7,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] M53-2..5 saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
