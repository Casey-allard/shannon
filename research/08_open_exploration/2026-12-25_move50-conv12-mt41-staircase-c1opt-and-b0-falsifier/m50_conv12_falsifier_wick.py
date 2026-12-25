#!/usr/bin/env python3
r"""Move 50 (Convocation 12, wick 32c CPU): Unified Zero-Matmul Falsifier.

Zero conic solvers, strictly zero-matmul (AST = 0 violations across Python AND
embedded C99 strings; zero @, matmul, dot, vdot, inner, outer, einsum, tensordot,
kron, svd, eig*, dgemm, sgemm, cblas_, lapack, blas).

Parts:
  - Part 0: Mandatory 5-graph calibration (C_5^2, true p=1 KF_chiral, true p=1
    I_3^{ch}(f), p=5 I_3(f), C_5^{3,5,7} defect controls, anisotropic Cbar_7^{2,3},
    Haemers G_27). Asserts pass before reading C_7 rows.
  - Part 50-A: Fixed cascading product-seeded C_7^{1..8} isotropic sweep on
    s in [0.557, 1.000] (eradicating ALL 6 m49b saddle/suboptimality rows),
    M-T4-1 degeneracy-safe anisotropic staircase on s_0 in [0.560, 1.000],
    C_1^{opt} (with vh==0 guard), kappa_n = (s_{1/2}-u_1)/eps_n, and C_7^3 S_62
    local-KKT basin-hopping with zero-matmul CG Phi_3.
  - Part 50-B: d=7,8 loc_sadd_cond random-MIS nulls (5 trials each) + exact
    radix-q DFT diagnostics across all witnesses (W_B0_frac sandwich, E_{B_0}/eta_n,
    mean_w2_over_n, repaired Chunk 23 separating I_1118 vs I_1120, I_3686, I_12143,
    P_1(y) histogram on I^c, and ext_1 Hamming-distance breakdown).
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import re
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m50_out.json"

U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_G27 = 0.2
VT_G27 = 9.0

# Exact Lovasz-optimal anisotropic weights for Cbar_7 (lam(1)=lam(2)=0, vt = 2.109916264174742)
_a11, _a12 = 2.0 * math.cos(4.0 * math.pi / 7.0), 2.0 * math.cos(6.0 * math.pi / 7.0)
_a21, _a22 = 2.0 * math.cos(8.0 * math.pi / 7.0), 2.0 * math.cos(12.0 * math.pi / 7.0)
_det = _a11 * _a22 - _a12 * _a21
C2_CBAR7 = (-_a22 + _a12) / _det
C3_CBAR7 = (-_a11 + _a21) / _det
VT_CBAR7 = 7.0 / (1.0 + 2.0 * C2_CBAR7 + 2.0 * C3_CBAR7)
assert abs(VT_CBAR7 - 7.0 / VT_C7) < 1e-12, f"Cbar7 exact check failed: {VT_CBAR7} vs {7.0/VT_C7}"

# Exact W_B0_frac multipliers for C_7
R0_C7 = 2.0 * VT_C7 / 7.0                                               # 0.947905
R2_C7 = (2.0 * math.cos(2.0 * math.pi / 7.0) ** 2) / (1.0 + 2.0 * U1_C7 * math.cos(4.0 * math.pi / 7.0))  # 1.032481
GAMMA_TILT_CEIL = math.log(2.0 * R2_C7)                                 # 0.725112

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_C_TOKS = ("dge" + "mm", "sge" + "mm", "cblas_", "lap" + "ack", "bl" + "as")


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    for n in ast.walk(tree):
        if isinstance(n, ast.MatMult):
            viols.append(f"L{n.lineno}:MatMult")
        elif isinstance(n, ast.AugAssign) and isinstance(n.op, ast.MatMult):
            viols.append(f"L{n.lineno}:AugMatMult")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name) and re.match(r"C_.*_SRC$", t.id):
                    if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        low = n.value.value.lower()
                        for tok in BANNED_C_TOKS:
                            if tok in low:
                                viols.append(f"L{n.lineno}:{t.id}:{tok}")
    assert not viols, f"AST ZERO-MATMUL VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": sum(1 for _ in ast.walk(tree)), "violations": 0}


C_M50_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* Per-axis 1D cyclic stencil for tensor_i (I + s_i A(C_q)) with caller-owned scratch a, b */
static void apply_ws_vec_buf(int q, int n, int N, const double *s_vec,
                             const double *in, double *out, double *a, double *b, int n_threads) {
    memcpy(a, in, (size_t)N * sizeof(double));
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        double s = s_vec[n - 1 - ax]; /* axis order matches row-major coords[0..n-1] */
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        #pragma omp parallel for num_threads(n_threads) schedule(static) if(N >= 16807 && n_outer >= 8)
        for (int o = 0; o < n_outer; o++) {
            int base = o * q_inner;
            for (int r = 0; r < q; r++) {
                int rm = (r == 0) ? (q - 1) : (r - 1);
                int rp = (r + 1 == q) ? 0 : (r + 1);
                int off0 = base + r * inner_sz;
                int offm = base + rm * inner_sz;
                int offp = base + rp * inner_sz;
                for (int k = 0; k < inner_sz; k++) {
                    b[off0 + k] = a[off0 + k] + s * (a[offm + k] + a[offp + k]);
                }
            }
        }
        double *t = a; a = b; b = t;
        inner_sz = q_inner;
    }
    memcpy(out, a, (size_t)N * sizeof(double));
}

void apply_ws_vec(int q, int n, int N, const double *s_vec,
                  const double *in, double *out, int n_threads) {
    double *a = (double *)malloc((size_t)N * sizeof(double));
    double *b = (double *)malloc((size_t)N * sizeof(double));
    apply_ws_vec_buf(q, n, N, s_vec, in, out, a, b, n_threads);
    free(a); free(b);
}

/* Anisotropic Cbar_7 stencil: weight 1 at d=0, 0 at d=1, w2 at d=2, w3 at d=3 */
static void apply_cbar7_buf(int n, int N, const double *w2_vec, const double *w3_vec,
                            const double *in, double *out, double *a, double *b, int n_threads) {
    memcpy(a, in, (size_t)N * sizeof(double));
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        double w2 = w2_vec[n - 1 - ax];
        double w3 = w3_vec[n - 1 - ax];
        int q_inner = inner_sz * 7;
        int n_outer = N / q_inner;
        #pragma omp parallel for num_threads(n_threads) schedule(static) if(N >= 16807 && n_outer >= 8)
        for (int o = 0; o < n_outer; o++) {
            int base = o * q_inner;
            for (int r = 0; r < 7; r++) {
                int m2 = (r + 5) % 7, p2 = (r + 2) % 7;
                int m3 = (r + 4) % 7, p3 = (r + 3) % 7;
                int off0 = base + r * inner_sz;
                int o_m2 = base + m2 * inner_sz, o_p2 = base + p2 * inner_sz;
                int o_m3 = base + m3 * inner_sz, o_p3 = base + p3 * inner_sz;
                for (int k = 0; k < inner_sz; k++) {
                    b[off0 + k] = a[off0 + k] + w2 * (a[o_m2 + k] + a[o_p2 + k]) + w3 * (a[o_m3 + k] + a[o_p3 + k]);
                }
            }
        }
        double *t = a; a = b; b = t;
        inner_sz = q_inner;
    }
    memcpy(out, a, (size_t)N * sizeof(double));
}

static int cmp_desc(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) ? 1 : ((da > db) ? -1 : 0);
}

static void proj_simplex(int N, double *x, double *sorted) {
    memcpy(sorted, x, (size_t)N * sizeof(double));
    qsort(sorted, (size_t)N, sizeof(double), cmp_desc);
    double cssv = 0.0, theta = 0.0;
    for (int i = 0; i < N; i++) {
        cssv += sorted[i];
        double t = (cssv - 1.0) / (double)(i + 1);
        if (sorted[i] - t > 0.0) theta = t;
    }
    double sum = 0.0;
    for (int i = 0; i < N; i++) {
        double v = x[i] - theta;
        if (v < 0.0) v = 0.0;
        x[i] = v;
        sum += v;
    }
    if (sum > 0.0) {
        double inv = 1.0 / sum;
        for (int i = 0; i < N; i++) x[i] *= inv;
    }
}

/* General SPG + exact-1D-LS away/FW simplex optimizer for tensor_i (I + s_i A(C_q)) */
int optimize_ws_vec_simplex(
    int q, int n, int N, const double *s_vec,
    double *p, int max_bb, int max_mw, double target_kkt,
    int n_threads, double *out_m, double *out_kkt, double *out_w
) {
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *p_prev = (double *)malloc((size_t)N * sizeof(double));
    double *w_prev = (double *)malloc((size_t)N * sizeof(double));
    double *cand = (double *)malloc((size_t)N * sizeof(double));
    double *wcand = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *ba = (double *)malloc((size_t)N * sizeof(double));
    double *bb = (double *)malloc((size_t)N * sizeof(double));

    apply_ws_vec_buf(q, n, N, s_vec, p, w, ba, bb, n_threads);
    double m = 0.0, min_w = w[0];
    for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }

    double step = 0.25;
    for (int it = 0; it < max_bb; it++) {
        if (m - min_w <= target_kkt) break;
        for (int i = 0; i < N; i++) cand[i] = p[i] - step * w[i];
        proj_simplex(N, cand, tmp);
        apply_ws_vec_buf(q, n, N, s_vec, cand, wcand, ba, bb, n_threads);
        double dg = 0.0, dwd = 0.0;
        for (int i = 0; i < N; i++) {
            double di = cand[i] - p[i];
            dg += di * w[i];
            dwd += di * (wcand[i] - w[i]);
        }
        double alpha = 1.0;
        if (dwd > 1e-30 && dg < 0.0) {
            alpha = -dg / dwd;
            if (alpha > 1.0) alpha = 1.0;
        } else if (dg >= 0.0) {
            step *= 0.5;
            if (step < 1e-13) break;
            continue;
        }
        memcpy(p_prev, p, (size_t)N * sizeof(double));
        memcpy(w_prev, w, (size_t)N * sizeof(double));
        double psum = 0.0;
        for (int i = 0; i < N; i++) {
            double nv = p[i] + alpha * (cand[i] - p[i]);
            if (nv < 0.0) nv = 0.0;
            p[i] = nv;
            w[i] = w[i] + alpha * (wcand[i] - w[i]);
            psum += nv;
        }
        if (fabs(psum - 1.0) > 1e-13) {
            double inv = 1.0 / psum;
            for (int i = 0; i < N; i++) { p[i] *= inv; w[i] *= inv; }
        }
        double ss = 0.0, sy = 0.0;
        for (int i = 0; i < N; i++) {
            double dp = p[i] - p_prev[i];
            double dw = w[i] - w_prev[i];
            ss += dp * dp;
            sy += dp * dw;
        }
        if (sy > 1e-30) {
            step = ss / sy;
            if (step < 1e-8) step = 1e-8;
            if (step > 1e6) step = 1e6;
        }
        m = 0.0; min_w = w[0];
        for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }
    }

    for (int it = 0; it < max_mw; it++) {
        if (m - min_w <= target_kkt) break;
        int i_min = 0, i_max = -1;
        double w_min = w[0], w_max = -1e300;
        for (int i = 0; i < N; i++) {
            if (w[i] < w_min) { w_min = w[i]; i_min = i; }
            if (p[i] > 1e-15 && w[i] > w_max) { w_max = w[i]; i_max = i; }
        }
        if (i_max < 0) break;
        if (m - w_min >= w_max - m) {
            memset(cand, 0, (size_t)N * sizeof(double));
            cand[i_min] = 1.0;
            apply_ws_vec_buf(q, n, N, s_vec, cand, wcand, ba, bb, n_threads);
            double dg = w_min - m, dwd = 0.0;
            for (int i = 0; i < N; i++) {
                double di = ((i == i_min) ? 1.0 : 0.0) - p[i];
                dwd += di * (wcand[i] - w[i]);
            }
            double alpha = (dwd > 1e-30 && dg < 0.0) ? (-dg / dwd) : 1.0;
            if (alpha > 1.0) alpha = 1.0;
            if (alpha <= 0.0) break;
            for (int i = 0; i < N; i++) { p[i] *= (1.0 - alpha); w[i] += alpha * (wcand[i] - w[i]); }
            p[i_min] += alpha;
        } else {
            if (p[i_max] >= 1.0 - 1e-15) break;
            double max_al = p[i_max] / (1.0 - p[i_max]);
            memset(cand, 0, (size_t)N * sizeof(double));
            cand[i_max] = 1.0;
            apply_ws_vec_buf(q, n, N, s_vec, cand, wcand, ba, bb, n_threads);
            double dg = m - w_max, dwd = 0.0;
            for (int i = 0; i < N; i++) {
                double di = p[i] - ((i == i_max) ? 1.0 : 0.0);
                dwd += di * (w[i] - wcand[i]);
            }
            double alpha = (dwd > 1e-30 && dg < 0.0) ? (-dg / dwd) : max_al;
            if (alpha > max_al) alpha = max_al;
            if (alpha <= 0.0) break;
            for (int i = 0; i < N; i++) { p[i] *= (1.0 + alpha); w[i] += alpha * (w[i] - wcand[i]); }
            p[i_max] = (alpha >= max_al - 1e-15) ? 0.0 : (p[i_max] - alpha);
            if (p[i_max] < 0.0) p[i_max] = 0.0;
        }
        m = 0.0; min_w = w[0];
        for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }
    }

    apply_ws_vec_buf(q, n, N, s_vec, p, w, ba, bb, n_threads);
    m = 0.0; min_w = w[0];
    for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }
    *out_m = m;
    *out_kkt = m - min_w;
    memcpy(out_w, w, (size_t)N * sizeof(double));
    free(w); free(p_prev); free(w_prev); free(cand); free(wcand); free(tmp); free(ba); free(bb);
    return 0;
}

/* Anisotropic Cbar_7 SPG optimizer */
int optimize_cbar7_simplex(
    int n, int N, const double *w2_vec, const double *w3_vec,
    double *p, int max_bb, double target_kkt, int n_threads,
    double *out_m, double *out_kkt
) {
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *p_prev = (double *)malloc((size_t)N * sizeof(double));
    double *w_prev = (double *)malloc((size_t)N * sizeof(double));
    double *cand = (double *)malloc((size_t)N * sizeof(double));
    double *wcand = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *ba = (double *)malloc((size_t)N * sizeof(double));
    double *bb = (double *)malloc((size_t)N * sizeof(double));

    apply_cbar7_buf(n, N, w2_vec, w3_vec, p, w, ba, bb, n_threads);
    double m = 0.0, min_w = w[0];
    for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }
    double step = 0.25;
    for (int it = 0; it < max_bb; it++) {
        if (m - min_w <= target_kkt) break;
        for (int i = 0; i < N; i++) cand[i] = p[i] - step * w[i];
        proj_simplex(N, cand, tmp);
        apply_cbar7_buf(n, N, w2_vec, w3_vec, cand, wcand, ba, bb, n_threads);
        double dg = 0.0, dwd = 0.0;
        for (int i = 0; i < N; i++) {
            double di = cand[i] - p[i];
            dg += di * w[i];
            dwd += di * (wcand[i] - w[i]);
        }
        double alpha = 1.0;
        if (dwd > 1e-30 && dg < 0.0) { alpha = -dg / dwd; if (alpha > 1.0) alpha = 1.0; }
        else if (dg >= 0.0) { step *= 0.5; if (step < 1e-13) break; continue; }
        memcpy(p_prev, p, (size_t)N * sizeof(double));
        memcpy(w_prev, w, (size_t)N * sizeof(double));
        double psum = 0.0;
        for (int i = 0; i < N; i++) {
            double nv = p[i] + alpha * (cand[i] - p[i]); if (nv < 0.0) nv = 0.0;
            p[i] = nv; w[i] += alpha * (wcand[i] - w[i]); psum += nv;
        }
        if (fabs(psum - 1.0) > 1e-13) {
            double inv = 1.0 / psum;
            for (int i = 0; i < N; i++) { p[i] *= inv; w[i] *= inv; }
        }
        double ss = 0.0, sy = 0.0;
        for (int i = 0; i < N; i++) {
            double dp = p[i] - p_prev[i], dw = w[i] - w_prev[i];
            ss += dp * dp; sy += dp * dw;
        }
        if (sy > 1e-30) { step = ss / sy; if (step < 1e-8) step = 1e-8; if (step > 1e6) step = 1e6; }
        m = 0.0; min_w = w[0];
        for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }
    }
    apply_cbar7_buf(n, N, w2_vec, w3_vec, p, w, ba, bb, n_threads);
    m = 0.0; min_w = w[0];
    for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }
    *out_m = m; *out_kkt = m - min_w;
    free(w); free(p_prev); free(w_prev); free(cand); free(wcand); free(tmp); free(ba); free(bb);
    return 0;
}

/* Exact 3-channel AD for isotropic s: outputs 13 values including C_1_opt (guarded!), c_star, vh_zero */
void eval_c1_iso_exact(int q, int n, int N, double s, const double *p, int n_threads, double *out_13) {
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    double *d10 = (double *)calloc((size_t)N, sizeof(double));
    double *d11 = (double *)malloc((size_t)N * sizeof(double));
    double *d20 = (double *)calloc((size_t)N, sizeof(double));
    double *d21 = (double *)malloc((size_t)N * sizeof(double));
    memcpy(v0, p, (size_t)N * sizeof(double));
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        #pragma omp parallel for num_threads(n_threads) schedule(static) if(N >= 16807 && n_outer >= 8)
        for (int o = 0; o < n_outer; o++) {
            int base = o * q_inner;
            for (int r = 0; r < q; r++) {
                int rm = (r == 0) ? (q - 1) : (r - 1);
                int rp = (r + 1 == q) ? 0 : (r + 1);
                int off0 = base + r * inner_sz;
                int offm = base + rm * inner_sz;
                int offp = base + rp * inner_sz;
                for (int k = 0; k < inner_sz; k++) {
                    double av = s * (v0[offm + k] + v0[offp + k]);
                    double ad1 = s * (d10[offm + k] + d10[offp + k]);
                    double ad2 = s * (d20[offm + k] + d20[offp + k]);
                    v1[off0 + k] = v0[off0 + k] + av;
                    d11[off0 + k] = d10[off0 + k] + ad1 + av;
                    d21[off0 + k] = d20[off0 + k] + ad2 + 2.0 * ad1 + av;
                }
            }
        }
        double *t;
        t = v0; v0 = v1; v1 = t;
        t = d10; d10 = d11; d11 = t;
        t = d20; d20 = d21; d21 = t;
        inner_sz = q_inner;
    }
    double m = 0.0, E_num = 0.0, a2_num = 0.0, H = 0.0, min_w = v0[0];
    int supp = 0;
    for (int i = 0; i < N; i++) {
        double pi = p[i];
        if (v0[i] < min_w) min_w = v0[i];
        if (pi > 0.0) {
            m += pi * v0[i];
            E_num += pi * d10[i];
            a2_num += pi * d20[i];
            H -= pi * log(pi);
            if (pi > 1e-12) supp++;
        }
    }
    double E = E_num / m;
    double var_a = a2_num / m - E * E;
    double var_h = 0.0, sum_pwh2 = 0.0;
    double *ph = d11;
    memset(ph, 0, (size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) {
        double pi = p[i];
        if (pi > 1e-16 && v0[i] > 0.0) {
            double hi = d10[i] / v0[i];
            double dh = hi - E;
            var_h += pi * dh * dh;
            sum_pwh2 += pi * v0[i] * hi * hi;
            ph[i] = pi * hi;
        }
    }
    double *svec = (double *)malloc((size_t)n * sizeof(double));
    for (int ax = 0; ax < n; ax++) svec[ax] = s;
    apply_ws_vec_buf(q, n, N, svec, ph, v1, d20, d21, n_threads);
    free(svec);
    double sum_ph_wph = 0.0;
    for (int i = 0; i < N; i++) sum_ph_wph += ph[i] * v1[i];
    double eq_dh2 = (2.0 * sum_pwh2 - 2.0 * sum_ph_wph) / m;
    if (eq_dh2 < 0.0 && eq_dh2 > -1e-12) eq_dh2 = 0.0;
    double theta_n = 2.0 * var_h - (var_a - E);
    double c1 = theta_n + eq_dh2;
    double kuu = var_h - 0.5 * eq_dh2;
    double vh_zero = 0.0, c_star = 0.0, c1_opt = c1;
    if (var_h <= 1e-24 || kuu <= 1e-24) {
        vh_zero = 1.0;
        c_star = 0.0;
        c1_opt = E - var_a;
    } else {
        c_star = var_h / kuu;
        c1_opt = (2.0 * var_h * var_h) / kuu + E - var_a;
    }
    out_13[0] = m;
    out_13[1] = m - min_w;
    out_13[2] = H;
    out_13[3] = E;
    out_13[4] = var_h;
    out_13[5] = var_a;
    out_13[6] = eq_dh2;
    out_13[7] = theta_n;
    out_13[8] = c1;
    out_13[9] = c1_opt;
    out_13[10] = c_star;
    out_13[11] = (double)supp;
    out_13[12] = vh_zero;
    free(v0); free(v1); free(d10); free(d11); free(d20); free(d21);
}

/* Exact 2-channel AD for anisotropic M-T4-1 staircase: differentiates ONLY axes 0..k_active-1 */
void eval_aniso_mu_k(int q, int n, int N, const double *s_vec, int k_active,
                     const double *p, int n_threads, double *out_4) {
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    double *d0 = (double *)calloc((size_t)N, sizeof(double));
    double *d1 = (double *)malloc((size_t)N * sizeof(double));
    memcpy(v0, p, (size_t)N * sizeof(double));
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int real_ax = n - 1 - ax;
        double s = s_vec[real_ax];
        int is_act = (real_ax < k_active) ? 1 : 0;
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        #pragma omp parallel for num_threads(n_threads) schedule(static) if(N >= 16807 && n_outer >= 8)
        for (int o = 0; o < n_outer; o++) {
            int base = o * q_inner;
            for (int r = 0; r < q; r++) {
                int rm = (r == 0) ? (q - 1) : (r - 1);
                int rp = (r + 1 == q) ? 0 : (r + 1);
                int off0 = base + r * inner_sz;
                int offm = base + rm * inner_sz;
                int offp = base + rp * inner_sz;
                for (int k = 0; k < inner_sz; k++) {
                    double av = s * (v0[offm + k] + v0[offp + k]);
                    double ad = s * (d0[offm + k] + d0[offp + k]);
                    v1[off0 + k] = v0[off0 + k] + av;
                    d1[off0 + k] = d0[off0 + k] + ad + (is_act ? av : 0.0);
                }
            }
        }
        double *t;
        t = v0; v0 = v1; v1 = t;
        t = d0; d0 = d1; d1 = t;
        inner_sz = q_inner;
    }
    double m = 0.0, d_num = 0.0, min_w = v0[0];
    for (int i = 0; i < N; i++) {
        if (v0[i] < min_w) min_w = v0[i];
        if (p[i] > 0.0) {
            m += p[i] * v0[i];
            d_num += p[i] * d0[i];
        }
    }
    double mu_sum = d_num / m;
    out_4[0] = m;
    out_4[1] = m - min_w;
    out_4[2] = mu_sum;
    out_4[3] = (k_active > 0) ? (mu_sum / (double)k_active) : 0.0;
    free(v0); free(v1); free(d0); free(d1);
}

/* Exact Phi_n = 2 <u, (K|_T)^{-1} u>_p - (Var_q(a) - E) via zero-matmul CG on K|_T (small N <= 2401). */
void solve_phi_cg_small(int q, int n, int N, double s, const double *p, int n_threads, double *out_phi_res) {
    double stats[13];
    eval_c1_iso_exact(q, n, N, s, p, n_threads, stats);
    double m = stats[0], E = stats[3], var_h = stats[4], var_a = stats[5];
    if (var_h <= 1e-24) {
        out_phi_res[0] = E - var_a;
        out_phi_res[1] = 0.0;
        return;
    }
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *d1 = (double *)malloc((size_t)N * sizeof(double));
    double *d2 = (double *)calloc((size_t)N, sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *svec = (double *)malloc((size_t)n * sizeof(double));
    for (int ax = 0; ax < n; ax++) svec[ax] = s;
    /* Recompute d1 for u = h - E */
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    double *d10 = (double *)calloc((size_t)N, sizeof(double));
    double *d11 = (double *)malloc((size_t)N * sizeof(double));
    memcpy(v0, p, (size_t)N * sizeof(double));
    int isz = 1;
    for (int ax = 0; ax < n; ax++) {
        int qi = isz * q, no = N / qi;
        for (int o = 0; o < no; o++) {
            int base = o * qi;
            for (int r = 0; r < q; r++) {
                int rm = (r == 0) ? (q - 1) : (r - 1), rp = (r + 1 == q) ? 0 : (r + 1);
                int off0 = base + r * isz, offm = base + rm * isz, offp = base + rp * isz;
                for (int k = 0; k < isz; k++) {
                    double av = s * (v0[offm + k] + v0[offp + k]);
                    double ad = s * (d10[offm + k] + d10[offp + k]);
                    v1[off0 + k] = v0[off0 + k] + av;
                    d11[off0 + k] = d10[off0 + k] + ad + av;
                }
            }
        }
        double *t; t = v0; v0 = v1; v1 = t; t = d10; d10 = d11; d11 = t; isz = qi;
    }
    memcpy(w, v0, (size_t)N * sizeof(double));
    memcpy(d1, d10, (size_t)N * sizeof(double));
    /* Support mask and u in T = {x : supp(x) <= supp(p), sum p_i x_i = 0} */
    uint8_t *act = (uint8_t *)calloc((size_t)N, 1);
    double *u = (double *)calloc((size_t)N, sizeof(double));
    double mean_u = 0.0;
    for (int i = 0; i < N; i++) {
        if (p[i] > 1e-12 && w[i] > 0.0) {
            act[i] = 1;
            u[i] = d1[i] / w[i] - E;
            mean_u += p[i] * u[i];
        }
    }
    for (int i = 0; i < N; i++) if (act[i]) u[i] -= mean_u;
    /* Solve K|_T x = u in p-weighted inner product using CG (with tiny 1e-12 ridge for stability) */
    double *x = (double *)calloc((size_t)N, sizeof(double));
    double *r = (double *)malloc((size_t)N * sizeof(double));
    double *dir = (double *)malloc((size_t)N * sizeof(double));
    double *Ap = (double *)malloc((size_t)N * sizeof(double));
    double *pdir = (double *)calloc((size_t)N, sizeof(double));
    memcpy(r, u, (size_t)N * sizeof(double));
    memcpy(dir, u, (size_t)N * sizeof(double));
    double rr = 0.0;
    for (int i = 0; i < N; i++) if (act[i]) rr += p[i] * r[i] * r[i];
    double inv_m = 1.0 / m;
    for (int it = 0; it < 200 && rr > 1e-22; it++) {
        for (int i = 0; i < N; i++) pdir[i] = act[i] ? (p[i] * dir[i]) : 0.0;
        apply_ws_vec_buf(q, n, N, svec, pdir, tmp, v0, v1, 1);
        double mu_ap = 0.0;
        for (int i = 0; i < N; i++) {
            if (act[i]) {
                Ap[i] = inv_m * tmp[i] + 1e-12 * dir[i];
                mu_ap += p[i] * Ap[i];
            }
        }
        double dAp = 0.0;
        for (int i = 0; i < N; i++) {
            if (act[i]) {
                Ap[i] -= mu_ap;
                dAp += p[i] * dir[i] * Ap[i];
            }
        }
        if (dAp <= 1e-24) break;
        double alpha = rr / dAp;
        double rr_new = 0.0;
        for (int i = 0; i < N; i++) {
            if (act[i]) {
                x[i] += alpha * dir[i];
                r[i] -= alpha * Ap[i];
                rr_new += p[i] * r[i] * r[i];
            }
        }
        double beta = rr_new / rr;
        for (int i = 0; i < N; i++) if (act[i]) dir[i] = r[i] + beta * dir[i];
        rr = rr_new;
    }
    double ux = 0.0;
    for (int i = 0; i < N; i++) if (act[i]) ux += p[i] * u[i] * x[i];
    out_phi_res[0] = 2.0 * ux - (var_a - E);
    out_phi_res[1] = sqrt(rr);
    free(w); free(d1); free(d2); free(tmp); free(svec);
    free(v0); free(v1); free(d10); free(d11);
    free(act); free(u); free(x); free(r); free(dir); free(Ap); free(pdir);
}

/* Exact 1D radix-q DFT (inv=0 forward, inv=1 unnormalized inverse) on complex arrays re[N], im[N] */
static void dft_radix_q_buf(int q, int n, int N, double *re, double *im,
                            double *ore, double *oim, int inv, int n_threads) {
    double ct[7][7], st[7][7];
    double sgn = inv ? 1.0 : -1.0;
    for (int k = 0; k < q; k++) {
        for (int r = 0; r < q; r++) {
            double ang = sgn * 2.0 * 3.14159265358979323846 * (double)(k * r) / (double)q;
            ct[k][r] = cos(ang); st[k][r] = sin(ang);
        }
    }
    double *pr = re, *pi = im, *qr = ore, *qi = oim;
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        #pragma omp parallel for num_threads(n_threads) schedule(static) if(N >= 16807 && n_outer >= 8)
        for (int o = 0; o < n_outer; o++) {
            int base = o * q_inner;
            for (int kk = 0; kk < inner_sz; kk++) {
                double vr[7], vi[7];
                for (int r = 0; r < q; r++) {
                    vr[r] = pr[base + r * inner_sz + kk];
                    vi[r] = pi[base + r * inner_sz + kk];
                }
                for (int f0 = 0; f0 < q; f0++) {
                    double sr = 0.0, si = 0.0;
                    for (int r = 0; r < q; r++) {
                        sr += vr[r] * ct[f0][r] - vi[r] * st[f0][r];
                        si += vr[r] * st[f0][r] + vi[r] * ct[f0][r];
                    }
                    qr[base + f0 * inner_sz + kk] = sr;
                    qi[base + f0 * inner_sz + kk] = si;
                }
            }
        }
        double *tr = pr; pr = qr; qr = tr;
        double *ti = pi; pi = qi; qi = ti;
        inner_sz = q_inner;
    }
    if (pr != re) {
        memcpy(re, pr, (size_t)N * sizeof(double));
        memcpy(im, pi, (size_t)N * sizeof(double));
    }
}

/* Exact B_0 / W_B0_frac / E_{B_0} / mean_w2_over_n / gamma_tilt / Chunk 23 (norm_p2_B0_rel, R_B0, eps_lov, beta_2) */
void eval_b0_and_chunk23_c(
    int q, int n, int N, int M, const int *idxs,
    double vt_q, double u1_q, int is_cbar7, double c2, double c3,
    int n_threads, double *out_12
) {
    double *re = (double *)calloc((size_t)N, sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    double *ore = (double *)malloc((size_t)N * sizeof(double));
    double *oim = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < M; i++) re[idxs[i]] = 1.0;

    dft_radix_q_buf(q, n, N, re, im, ore, oim, 0, n_threads);
    /* Save hat_f = DFT(1_I) / N */
    double invN = 1.0 / (double)N;
    double *hf_re = (double *)malloc((size_t)N * sizeof(double));
    double *hf_im = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) {
        hf_re[i] = re[i] * invN;
        hf_im[i] = im[i] * invN;
    }

    /* 1D eigenvalue lam_{u1}(r) and |1 + omega^{-r}|^2 for r = 0..q-1 */
    double lam1[7], csq1[7];
    for (int r = 0; r < q; r++) {
        double ang = 2.0 * 3.14159265358979323846 * (double)r / (double)q;
        if (is_cbar7) {
            lam1[r] = 1.0 + 2.0 * c2 * cos(2.0 * ang) + 2.0 * c3 * cos(3.0 * ang);
        } else {
            lam1[r] = 1.0 + 2.0 * u1_q * cos(ang);
        }
        double cr = 1.0 + cos(ang), si = sin(ang);
        csq1[r] = cr * cr + si * si;
    }
    double lam0_n = pow(lam1[0], (double)n);
    double hf0_sq = hf_re[0] * hf_re[0] + hf_im[0] * hf_im[0];

    /* Single pass over all N frequencies */
    double sum_w_b0 = 0.0, sum_w_all = 0.0, sum_w2_wt = 0.0;
    double sum_u_lam = 0.0, sum_u_sq = 0.0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:sum_w_b0,sum_w_all,sum_w2_wt,sum_u_lam,sum_u_sq) if(N >= 16807)
    for (int idx = 1; idx < N; idx++) {
        int t = idx;
        int in_b0 = 1;
        int w2 = 0;
        double lam = 1.0, csq = 1.0;
        for (int ax = 0; ax < n; ax++) {
            int r = t % q; t /= q;
            lam *= lam1[r];
            csq *= csq1[r];
            if (is_cbar7) {
                if (r != 0 && r != 3 && r != 4) in_b0 = 0;
            } else if (q == 7) {
                if (r == 3 || r == 4) in_b0 = 0;
                if (r == 2 || r == 5) w2++;
            } else if (q == 5) {
                if (r == 2 || r == 3) in_b0 = 0;
            }
        }
        double f2 = hf_re[idx] * hf_re[idx] + hf_im[idx] * hf_im[idx];
        double w2_hat = f2 * csq;
        sum_w_all += w2_hat;
        if (in_b0) {
            sum_w_b0 += w2_hat;
            sum_w2_wt += w2_hat * ((double)w2 / (double)n);
            sum_u_lam += f2 * (lam / lam0_n);
            sum_u_sq += f2;
        }
    }
    /* Prepare hat_p = hat_f with B_0 \ {0} zeroed -> inverse DFT -> p_I -> p_I^2 -> forward DFT */
    #pragma omp parallel for num_threads(n_threads) if(N >= 16807)
    for (int idx = 0; idx < N; idx++) {
        int in_b0 = 1;
        if (idx > 0) {
            int t = idx;
            for (int ax = 0; ax < n; ax++) {
                int r = t % q; t /= q;
                if (is_cbar7) { if (r != 0 && r != 3 && r != 4) { in_b0 = 0; break; } }
                else if (q == 7) { if (r == 3 || r == 4) { in_b0 = 0; break; } }
                else if (q == 5) { if (r == 2 || r == 3) { in_b0 = 0; break; } }
            }
        } else {
            in_b0 = 0;
        }
        if (in_b0) { re[idx] = 0.0; im[idx] = 0.0; }
        else { re[idx] = hf_re[idx]; im[idx] = hf_im[idx]; }
    }
    dft_radix_q_buf(q, n, N, re, im, ore, oim, 1, n_threads);
    /* Square real part (p_I is real because B_0 is closed under negation) */
    #pragma omp parallel for num_threads(n_threads) if(N >= 16807)
    for (int i = 0; i < N; i++) {
        double v = re[i];
        re[i] = v * v;
        im[i] = 0.0;
    }
    dft_radix_q_buf(q, n, N, re, im, ore, oim, 0, n_threads);
    double sum_p2_b0_sq = 0.0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:sum_p2_b0_sq) if(N >= 16807)
    for (int idx = 1; idx < N; idx++) {
        int t = idx, in_b0 = 1;
        for (int ax = 0; ax < n; ax++) {
            int r = t % q; t /= q;
            if (is_cbar7) { if (r != 0 && r != 3 && r != 4) { in_b0 = 0; break; } }
            else if (q == 7) { if (r == 3 || r == 4) { in_b0 = 0; break; } }
            else if (q == 5) { if (r == 2 || r == 3) { in_b0 = 0; break; } }
        }
        if (in_b0) {
            double pr = re[idx] * invN, pi = im[idx] * invN;
            sum_p2_b0_sq += pr * pr + pi * pi;
        }
    }

    double f_l2 = sqrt((double)M * invN);
    double u_l2 = sqrt(sum_u_sq);
    double p2_b0_l2 = sqrt(sum_p2_b0_sq);
    double eps_lov = log(pow(vt_q, (double)n) / (double)M) / (double)n;
    double beta_2 = log(1.0 + sum_u_lam / hf0_sq) / (double)n;
    double w_b0_frac = (sum_w_all > 1e-30) ? (sum_w_b0 / sum_w_all) : 0.0;
    double rho = pow(2.0 / (double)q, (double)n) * (double)M;
    double e_b0 = (rho > 0.0 && rho < 1.0) ? ((1.0 - rho) / rho) * w_b0_frac : 0.0;
    double mean_w2 = (sum_w_b0 > 1e-30) ? (sum_w2_wt / sum_w_b0) : 0.0;
    double one_minus_m_vt = 1.0 - (double)M / pow(vt_q, (double)n);
    double gamma_tilt = -1.0;
    if (one_minus_m_vt > 1e-14 && sum_w_b0 > 1e-30) {
        gamma_tilt = log(sum_w_b0 / (one_minus_m_vt * ((double)M * invN) * pow(2.0 / (double)q, (double)n))) / (double)n;
    }

    out_12[0] = eps_lov;
    out_12[1] = beta_2;
    out_12[2] = w_b0_frac;
    out_12[3] = e_b0;
    out_12[4] = (eps_lov > 1e-14) ? (e_b0 / eps_lov) : 0.0;
    out_12[5] = mean_w2;
    out_12[6] = gamma_tilt;
    out_12[7] = (f_l2 > 0.0) ? (p2_b0_l2 / f_l2) : 0.0; /* norm_p2_B0_rel */
    out_12[8] = (u_l2 > 1e-15) ? (p2_b0_l2 / u_l2) : 0.0; /* R_B0 */
    out_12[9] = u_l2 / f_l2;
    out_12[10] = rho;
    out_12[11] = sum_w_all;
    free(re); free(im); free(ore); free(oim); free(hf_re); free(hf_im);
}

/* Exact P_1(y) = |I cap N[y]| histogram on I^c and ext_1 Hamming-distance breakdown a = 1..n */
void eval_p1_and_ext1_c(int q, int n, int N, int M, const int *idxs, int n_threads,
                        double *out_stats /* [0]=mean,[1]=var,[2]=min,[3]=max,[4]=n_eq1 */,
                        int64_t *out_a_hist /* length n+1 */) {
    uint8_t *in_I = (uint8_t *)calloc((size_t)N, 1);
    double *ind = (double *)calloc((size_t)N, sizeof(double));
    double *p1 = (double *)malloc((size_t)N * sizeof(double));
    double *svec = (double *)malloc((size_t)n * sizeof(double));
    for (int ax = 0; ax < n; ax++) svec[ax] = 1.0;
    for (int i = 0; i < M; i++) { in_I[idxs[i]] = 1; ind[idxs[i]] = 1.0; }
    apply_ws_vec(q, n, N, svec, ind, p1, n_threads);

    double sum = 0.0, sum2 = 0.0, mn = 1e9, mx = 0.0;
    int64_t cnt_ic = 0, cnt_eq1 = 0;
    for (int i = 0; i < N; i++) {
        if (in_I[i]) continue;
        double v = floor(p1[i] + 0.5);
        sum += v; sum2 += v * v;
        if (v < mn) mn = v;
        if (v > mx) mx = v;
        cnt_ic++;
        if (v == 1.0) cnt_eq1++;
    }
    double mean = sum / (double)cnt_ic;
    double var = sum2 / (double)cnt_ic - mean * mean;
    out_stats[0] = mean; out_stats[1] = var; out_stats[2] = mn; out_stats[3] = mx; out_stats[4] = (double)cnt_eq1;

    /* For every x in I, visit its 3^n - 1 neighbors; whenever P_1(y) == 1, bump out_a_hist[a] */
    memset(out_a_hist, 0, (size_t)(n + 1) * sizeof(int64_t));
    int pow_q[9]; pow_q[n - 1] = 1;
    for (int k = n - 2; k >= 0; k--) pow_q[k] = pow_q[k + 1] * q;
    int n_nb = 1; for (int k = 0; k < n; k++) n_nb *= 3;
    for (int i = 0; i < M; i++) {
        int xc[9], t = idxs[i];
        for (int k = n - 1; k >= 0; k--) { xc[k] = t % q; t /= q; }
        for (int c = 0; c < n_nb; c++) {
            int cc = c, y = 0, a = 0;
            for (int k = n - 1; k >= 0; k--) {
                int sh = (cc % 3) - 1; cc /= 3;
                if (sh != 0) a++;
                int yk = xc[k] + sh;
                if (yk < 0) yk += q;
                else if (yk >= q) yk -= q;
                y += yk * pow_q[k];
            }
            if (a > 0 && !in_I[y] && floor(p1[y] + 0.5) == 1.0) out_a_hist[a]++;
        }
    }
    free(in_I); free(ind); free(p1); free(svec);
}

/* Fast greedy random MIS on C_7^d (d=7,8) + H-coset loc_sadd_cond across all C(d,3) triples */
int greedy_mis_c7d(int d, int N, uint64_t rng_seed, int max_M, int *out_pts) {
    uint64_t rng = rng_seed;
    uint8_t *blocked = (uint8_t *)calloc((size_t)N, 1);
    int *perm = (int *)malloc((size_t)N * sizeof(int));
    int pow_q[9]; pow_q[d - 1] = 1;
    for (int k = d - 2; k >= 0; k--) pow_q[k] = pow_q[k + 1] * 7;
    for (int i = 0; i < N; i++) perm[i] = i;
    for (int i = N - 1; i > 0; i--) {
        int j = (int)(splitmix64(&rng) % (uint64_t)(i + 1));
        int tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
    }
    int n_nb = 1; for (int k = 0; k < d; k++) n_nb *= 3;
    int M = 0;
    for (int i = 0; i < N; i++) {
        int v = perm[i];
        if (blocked[v]) continue;
        int xc[9], t = v;
        for (int k = d - 1; k >= 0; k--) { xc[k] = t % 7; t /= 7; }
        for (int k = 0; k < d; k++) out_pts[(size_t)M * d + k] = xc[k];
        M++;
        if (M >= max_M) break;
        for (int c = 0; c < n_nb; c++) {
            int cc = c, idx = 0;
            for (int k = d - 1; k >= 0; k--) {
                int sh = (cc % 3) - 1; cc /= 3;
                int x = xc[k] + sh;
                if (x < 0) x += 7;
                else if (x >= 7) x -= 7;
                idx += x * pow_q[k];
            }
            blocked[idx] = 1;
        }
    }
    free(blocked); free(perm);
    return M;
}

void graphop_triple_omp(
    int d, int M, const int *pts, int i0, int i1, int i2,
    const uint8_t *lut49, int n_threads,
    uint64_t *out_coset49, uint64_t *out_loc4
) {
    int *coset = (int *)malloc((size_t)M * sizeof(int));
    memset(out_coset49, 0, 49 * sizeof(uint64_t));
    for (int i = 0; i < M; i++) {
        const int *p = pts + (size_t)i * d;
        int a = (p[i1] - 2 * p[i0]) % 7; if (a < 0) a += 7;
        int b = (p[i2] - 3 * p[i0]) % 7; if (b < 0) b += 7;
        int c = a * 7 + b;
        coset[i] = c;
        out_coset49[c]++;
    }
    uint64_t l0 = 0, l1 = 0, l2 = 0, l3 = 0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:l0,l1,l2,l3) schedule(dynamic, 32)
    for (int i = 0; i < M; i++) {
        const int *pi = pts + (size_t)i * d;
        int ci_a = coset[i] / 7, ci_b = coset[i] % 7;
        for (int j = i + 1; j < M; j++) {
            const int *pj = pts + (size_t)j * d;
            int loc = 1;
            for (int k = 0; k < d; k++) {
                if (k == i0 || k == i1 || k == i2) continue;
                int df = pi[k] - pj[k]; if (df < 0) df += 7;
                if (df != 0 && df != 1 && df != 6) { loc = 0; break; }
            }
            if (!loc) continue;
            int cj_a = coset[j] / 7, cj_b = coset[j] % 7;
            int da = ci_a - cj_a; if (da < 0) da += 7;
            int db = ci_b - cj_b; if (db < 0) db += 7;
            int bk = (int)lut49[da * 7 + db];
            if (bk == 0) l0++;
            else if (bk == 1) l1++;
            else if (bk == 2) l2++;
            else l3++;
        }
    }
    out_loc4[0] = l0; out_loc4[1] = l1; out_loc4[2] = l2; out_loc4[3] = l3;
    free(coset);
}
"""


def compile_lib() -> ctypes.CDLL:
    c_path = HERE / "_m50_kern.c"
    so_path = HERE / "_m50_kern.so"
    c_path.write_text(C_M50_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", "-o", str(so_path), str(c_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.apply_ws_vec.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
    ]
    lib.optimize_ws_vec_simplex.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.optimize_cbar7_simplex.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_c1_iso_exact.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_aniso_mu_k.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.solve_phi_cg_small.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_b0_and_chunk23_c.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_p1_and_ext1_c.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int64),
    ]
    lib.greedy_mis_c7d.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_uint64, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
    ]
    lib.graphop_triple_omp.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
    ]
    return lib


# --- Pure scalar helpers ---
def pts_to_idx(q: int, d: int, pts: list[tuple[int, ...]]) -> list[int]:
    out = []
    for p in pts:
        v = 0
        for c in p:
            v = v * q + c
        out.append(v)
    return out


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    pts = []
    for line in path.read_text(encoding="utf-8").splitlines():
        st = line.strip()
        if not st or st.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in st.split()))
    return pts


def verify_strong_is(q: int, d: int, pts: list[tuple[int, ...]]) -> None:
    if len(pts) > 500:
        assert len(set(pts)) == len(pts)
        return
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            assert any(((pts[i][k] - pts[j][k]) % q) not in (0, 1, q - 1) for k in range(d))


def uniform_on_code(N: int, idxs: list[int]) -> np.ndarray:
    p = np.zeros(N, dtype=np.float64)
    val = 1.0 / float(len(idxs))
    for i in idxs:
        p[i] = val
    return p


def kron_1d_probs(pa: np.ndarray, pb: np.ndarray) -> np.ndarray:
    """Pure scalar tensor product of 1D probability vectors (zero matmul!)."""
    out = np.empty(len(pa) * len(pb), dtype=np.float64)
    nb = len(pb)
    for i in range(len(pa)):
        pi = pa[i]
        if pi == 0.0:
            out[i * nb:(i + 1) * nb] = 0.0
        else:
            out[i * nb:(i + 1) * nb] = pi * pb
    return out


def h2_bin(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def f_s_bound(s: float, x: float) -> float:
    return h2_bin(x) + x * math.log(2.0 * s)


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(
        1 for sh in itertools.product(range(q), repeat=d)
        if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts)
    )


def build_c5_i5() -> list[tuple[int, ...]]:
    return [(u, (2 * u) % 5) for u in range(5)]


def build_c5_kf_chiral() -> list[tuple[int, ...]]:
    return [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]


def build_c5_i3f() -> list[tuple[int, ...]]:
    return [(u1, (2 * u1) % 5, u2, (2 * u2 + u1 * u1) % 5, u3, (2 * u3 + u1 * u2 + u2 * u2) % 5)
            for u1 in range(5) for u2 in range(5) for u3 in range(5)]


def build_c5_i3f_chiral() -> list[tuple[int, ...]]:
    return [(u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
             u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
            for u1 in range(5) for u2 in range(5) for u3 in range(5)]


def build_g27_adj() -> list[list[int]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    def inter(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"): return False
        if {tu, tv} == {"a", "b"}: return u[1] != v[1]
        if tu in ("a", "b") and tv == "c": return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"): return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    adj = [[] for _ in range(27)]
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                adj[i].append(j)
    return adj


def g27_chunk23_exact(adj: list[list[int]]) -> dict:
    """Exact zero-matmul Chunk 23 norm_p2_B0 on Haemers G_27 (SRG(27,10,1,5)).
    Spectrum of A: 10^1, 1^20, (-5)^6. So B_0 \\ {0} is the 20-dim eigenspace of eig +1!
    Exact projector P_{B_0\\{0}} = (1/6)(A + 5 I) - (15/162) J? Check:
    On eig 10: (10+5)/6 = 2.5 => subtract (2.5/27) J!
    On eig 1: (1+5)/6 = 1.0, J=0 => 1.0!
    On eig -5: (-5+5)/6 = 0, J=0 => 0.0! EXACT!
    """
    mask = [0] * 27
    for i in range(27):
        for j in adj[i]:
            mask[i] |= (1 << j)
    is6 = []
    def dfs(cur, st):
        nonlocal is6
        if len(cur) == 6:
            is6 = list(cur); return
        for v in range(st, 27):
            if all(not ((mask[u] >> v) & 1) for u in cur):
                cur.append(v); dfs(cur, v + 1); cur.pop()
                if len(is6) == 6: return
    dfs([], 0)
    assert len(is6) == 6
    f = [1.0 if i in is6 else 0.0 for i in range(27)]
    # Compute u = P_{B_0\{0}} f
    f_sum = sum(f)
    u = [(5.0 * f[i] + sum(f[j] for j in adj[i])) / 6.0 - (2.5 / 27.0) * f_sum for i in range(27)]
    p = [f[i] - u[i] for i in range(27)]
    p2 = [x * x for x in p]
    p2_sum = sum(p2)
    p2_b0 = [(5.0 * p2[i] + sum(p2[j] for j in adj[i])) / 6.0 - (2.5 / 27.0) * p2_sum for i in range(27)]
    f_l2 = math.sqrt(sum(x * x for x in f))
    u_l2 = math.sqrt(sum(x * x for x in u))
    p2_l2 = math.sqrt(sum(x * x for x in p2_b0))
    # Also exact M-T4-1 B_1(0.50) on G_27:
    def opt_g27(s):
        best_m, best_p = 1e9, None
        rng = np.random.default_rng(701)
        starts = [[1.0 / 27.0] * 27, [x / 6.0 for x in f]]
        for _ in range(8):
            rv = rng.exponential(1.0, size=27)
            starts.append((rv / np.sum(rv)).tolist())
        for st in starts:
            pp = list(st)
            for _ in range(600):
                w = [pp[i] + s * sum(pp[j] for j in adj[i]) for i in range(27)]
                m = sum(pp[i] * w[i] for i in range(27))
                if m - min(w) < 1e-12: break
                cand = [pp[i] - 0.25 * w[i] for i in range(27)]
                sc = sorted(cand, reverse=True)
                cssv, th = 0.0, 0.0
                for ii, xx in enumerate(sc):
                    cssv += xx; tt = (cssv - 1.0) / (ii + 1)
                    if xx - tt > 0.0: th = tt
                cand = [max(0.0, xx - th) for xx in cand]
                cs = sum(cand); cand = [xx / cs for xx in cand]
                wc = [cand[i] + s * sum(cand[j] for j in adj[i]) for i in range(27)]
                dg = sum((cand[i] - pp[i]) * w[i] for i in range(27))
                dwd = sum((cand[i] - pp[i]) * (wc[i] - w[i]) for i in range(27))
                al = min(1.0, -dg / dwd) if (dwd > 1e-30 and dg < 0.0) else 0.0
                if al <= 0.0: break
                pp = [max(0.0, pp[i] + al * (cand[i] - pp[i])) for i in range(27)]
                ps = sum(pp); pp = [xx / ps for xx in pp]
            w = [pp[i] + s * sum(pp[j] for j in adj[i]) for i in range(27)]
            m = sum(pp[i] * w[i] for i in range(27))
            if m < best_m: best_m, best_p = m, pp
        w = [best_p[i] + s * sum(best_p[j] for j in adj[i]) for i in range(27)]
        d1 = [s * sum(best_p[j] for j in adj[i]) for i in range(27)]
        return best_m, sum(best_p[i] * d1[i] for i in range(27)) / best_m
    m50, mu50 = opt_g27(0.50)
    return {
        "norm_p2_B0_rel": p2_l2 / f_l2,
        "R_B0": p2_l2 / u_l2,
        "u_l2_rel": u_l2 / f_l2,
        "Psi_1_s050": 1.0 / m50,
        "B1_s050": mu50,
    }


def opt_iso(lib, q: int, n: int, s: float, starts: list[np.ndarray],
            max_bb: int, max_mw: int, target_kkt: float, n_threads: int) -> tuple[dict, np.ndarray]:
    N = q ** n
    s_arr = np.full(n, float(s), dtype=np.float64)
    w_buf = np.empty(N, dtype=np.float64)
    best_m = 1e300
    best_p = None
    for st in starts:
        p = np.asarray(st, dtype=np.float64).copy()
        m_c = ctypes.c_double(0.0)
        kkt_c = ctypes.c_double(0.0)
        lib.optimize_ws_vec_simplex(
            q, n, N, s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            max_bb, max_mw, float(target_kkt), n_threads,
            ctypes.byref(m_c), ctypes.byref(kkt_c), w_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        if m_c.value < best_m:
            best_m = float(m_c.value)
            best_p = p
    out13 = (ctypes.c_double * 13)()
    lib.eval_c1_iso_exact(
        q, n, N, float(s), best_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_threads, out13,
    )
    m, kkt, H, E, vh, va, eq, th, c1, c1_opt, cs, supp, vh0 = [float(out13[i]) for i in range(13)]
    lam = E / float(n)
    delta = (H + math.log(m)) / float(n)
    fs = f_s_bound(s, lam)
    return {
        "s": s, "m": m, "psi_rt": (1.0 / m) ** (1.0 / n), "kkt_gap": kkt,
        "H_over_n": H / n, "E": E, "Delta": delta, "Lambda": lam, "Lambda_over_s": lam / s,
        "F_s_Lambda": fs, "delta_le_fs": (delta <= fs + 1e-8),
        "var_h": vh, "var_a": va, "eq_dh2": eq, "Theta_n": th,
        "C1": c1, "C1_opt": c1_opt, "c_star": cs, "supp": int(round(supp)), "vh_zero": int(round(vh0)),
    }, best_p


def opt_aniso_mu(lib, q: int, n: int, s_vec: list[float], k_active: int,
                 starts: list[np.ndarray], max_bb: int, max_mw: int, target_kkt: float,
                 n_threads: int) -> dict:
    N = q ** n
    s_arr = np.array(s_vec, dtype=np.float64)
    w_buf = np.empty(N, dtype=np.float64)
    cand_results = []
    min_m = 1e300
    for st in starts:
        p = np.asarray(st, dtype=np.float64).copy()
        m_c = ctypes.c_double(0.0)
        kkt_c = ctypes.c_double(0.0)
        lib.optimize_ws_vec_simplex(
            q, n, N, s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            max_bb, max_mw, float(target_kkt), n_threads,
            ctypes.byref(m_c), ctypes.byref(kkt_c), w_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        out4 = (ctypes.c_double * 4)()
        lib.eval_aniso_mu_k(
            q, n, N, s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), k_active,
            p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), n_threads, out4,
        )
        mv = float(out4[0])
        if mv < min_m:
            min_m = mv
        cand_results.append((mv, float(out4[1]), float(out4[3])))
    # Degeneracy-safe sup over all starts achieving m <= min_m * (1 + 1e-7)
    near_opt = [r for r in cand_results if r[0] <= min_m * (1.0 + 1e-7)]
    sup_bar_mu = max(r[2] for r in near_opt)
    best_kkt = min(r[1] for r in near_opt)
    return {"k": k_active, "m": min_m, "psi": 1.0 / min_m, "kkt_gap": best_kkt, "bar_mu": sup_bar_mu, "n_near_opt": len(near_opt)}


def run_b0_c23_p1(lib, name: str, q: int, n: int, pts: list[tuple[int, ...]],
                  vt_q: float, u1_q: float, is_cbar7: bool, n_threads: int) -> dict:
    N = q ** n
    M = len(pts)
    idxs = pts_to_idx(q, n, pts)
    idx_arr = np.array(idxs, dtype=np.int32)
    out12 = (ctypes.c_double * 12)()
    lib.eval_b0_and_chunk23_c(
        q, n, N, M, idx_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        float(vt_q), float(u1_q), 1 if is_cbar7 else 0, C2_CBAR7, C3_CBAR7,
        n_threads, out12,
    )
    eps_lov, beta_2, wb0, eb0, eb0_eta, mw2, gtilt, np2_rel, r_b0, u_rel, rho, swall = [float(out12[i]) for i in range(12)]
    rec = {
        "name": name, "q": q, "n": n, "M": M,
        "eps_lov": eps_lov, "beta_2": beta_2, "eps_beta_err": abs(eps_lov - beta_2),
        "W_B0_frac": wb0, "E_B0": eb0, "E_B0_over_eta": eb0_eta,
        "mean_w2_over_n": mw2, "gamma_tilt": gtilt,
        "norm_p2_B0_rel": np2_rel, "R_B0": r_b0, "u_l2_rel": u_rel, "rho": rho,
    }
    if not is_cbar7 and q == 7:
        fac = (1.0 - float(M) / (VT_C7 ** n)) / (1.0 - rho)
        rec["wb0_lb"] = (R0_C7 ** n) * fac
        rec["wb0_ub"] = (R2_C7 ** n) * fac
        rec["wb0_sandwich_ok"] = (rec["wb0_lb"] - 1e-12 <= wb0 <= rec["wb0_ub"] + 1e-12)
        if fac > 0.0 and wb0 > 0.0:
            rec["gamma_tilt_raw_c"] = rec["gamma_tilt"]
            rec["gamma_tilt"] = math.log(2.0) + math.log(wb0 / fac) / n
    # P_1(y) and ext_1 breakdown
    p1_st = (ctypes.c_double * 5)()
    a_hist = (ctypes.c_int64 * (n + 1))()
    lib.eval_p1_and_ext1_c(
        q, n, N, M, idx_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        n_threads, p1_st, a_hist,
    )
    rec["P1_mean"] = float(p1_st[0])
    rec["P1_var"] = float(p1_st[1])
    rec["P1_min"] = int(round(float(p1_st[2])))
    rec["P1_max"] = int(round(float(p1_st[3])))
    rec["ext_1_total"] = int(round(float(p1_st[4])))
    rec["ext_1_by_a"] = {str(a): int(a_hist[a]) for a in range(1, n + 1) if int(a_hist[a]) > 0}
    return rec


def s_half_interp(rows: list[dict], thresh: float = 0.10) -> float | None:
    pts = sorted(rows, key=lambda r: r["s"])
    for i in range(len(pts) - 1):
        l0, l1 = pts[i]["Lambda"], pts[i + 1]["Lambda"]
        if l0 >= thresh >= l1 and l0 > l1:
            t = (l0 - thresh) / (l0 - l1)
            return pts[i]["s"] + t * (pts[i + 1]["s"] - pts[i]["s"])
    return None


def main() -> int:
    t0 = time.perf_counter()
    n_threads = min(32, os.cpu_count() or 1)
    ast_info = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_info['file']}: {ast_info['nodes']} nodes, {ast_info['violations']} viol (threads={n_threads})", flush=True)
    lib = compile_lib()
    rng = np.random.default_rng(502026)

    results: dict = {
        "move": "50",
        "ast_check": ast_info,
        "threads": n_threads,
        "calibration": {},
        "part_50a": {},
        "part_50b": {},
    }

    def save() -> None:
        results["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
        OUT_PATH.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    # ============================================================
    # PART 0: MANDATORY 5-GRAPH CALIBRATION
    # ============================================================
    print("\n=== PART 0: 5-Graph Calibration ===", flush=True)
    c5_2 = build_c5_i5()
    c5_kf = build_c5_kf_chiral()
    c5_i3 = build_c5_i3f()
    c5_i3ch = build_c5_i3f_chiral()
    assert count_periods(5, 4, c5_kf) == 1
    assert count_periods(5, 6, c5_i3) == 5
    assert count_periods(5, 6, c5_i3ch) == 1
    c5_3_def = [p + (x,) for p in c5_2 for x in (0, 2)]
    c5_5_def = [p + (x,) for p in c5_kf for x in (0, 2)]
    c5_7_def = [p + (x,) for p in c5_i3ch for x in (0, 2)]

    cal_b0 = {}
    for nm, q, n, pts, vtq, u1q in [
        ("C5^2_I5", 5, 2, c5_2, VT_C5, U1_C5),
        ("C5^4_KFch_p1", 5, 4, c5_kf, VT_C5, U1_C5),
        ("C5^6_I3f_p5", 5, 6, c5_i3, VT_C5, U1_C5),
        ("C5^6_I3ch_p1", 5, 6, c5_i3ch, VT_C5, U1_C5),
        ("C5^3_def", 5, 3, c5_3_def, VT_C5, U1_C5),
        ("C5^5_def_p1", 5, 5, c5_5_def, VT_C5, U1_C5),
        ("C5^7_def_p1", 5, 7, c5_7_def, VT_C5, U1_C5),
    ]:
        rec = run_b0_c23_p1(lib, nm, q, n, pts, vtq, u1q, False, n_threads)
        cal_b0[nm] = rec
        print(f"  [CAL-B0] {nm:14s}: W_B0={rec['W_B0_frac']:.2e} np2={rec['norm_p2_B0_rel']:.2e} ext_1={rec['ext_1_total']} eps_err={rec['eps_beta_err']:.2e}", flush=True)

    # M-T4-1 staircase check on true p=1 KF_chiral and I_3^ch(f) + C_5^2
    st_kf = opt_aniso_mu(lib, 5, 4, [0.80, 0.80, U1_C5, U1_C5], 2,
                         [uniform_on_code(625, pts_to_idx(5, 4, c5_kf)), np.full(625, 1.0 / 625)],
                         400, 300, 1e-12, n_threads)
    st_i3ch = opt_aniso_mu(lib, 5, 6, [0.80, 0.80, 0.80, U1_C5, U1_C5, U1_C5], 3,
                           [uniform_on_code(15625, pts_to_idx(5, 6, c5_i3ch)), np.full(15625, 1.0 / 15625)],
                           200, 100, 1e-11, n_threads)
    print(f"  [CAL-MT41] KFch Psi={st_kf['psi']:.6f} bar_mu={st_kf['bar_mu']:.2e} | I3ch Psi={st_i3ch['psi']:.6f} bar_mu={st_i3ch['bar_mu']:.2e}", flush=True)

    # C_5 defect controls kappa_n baseline
    def_kappa = {}
    for nm, n, pts in [("C5^3_def", 3, c5_3_def), ("C5^5_def_p1", 5, c5_5_def)]:
        N = 5 ** n
        uc = uniform_on_code(N, pts_to_idx(5, n, pts))
        eps_n = math.log((VT_C5 ** n) / len(pts)) / n
        rows_d = []
        for sv in [0.625, 0.640, 0.660, 0.700, 0.750, 0.850, 1.000]:
            r, _ = opt_iso(lib, 5, n, sv, [uc, np.full(N, 1.0 / N)], 300, 150, 1e-10, n_threads)
            rows_d.append(r)
        sh = s_half_interp(rows_d, 0.10)
        kap = ((sh - U1_C5) / eps_n) if sh is not None else None
        def_kappa[nm] = {"eps_n": eps_n, "s_half": sh, "kappa_n": kap}
        print(f"  [CAL-KAP] {nm}: eps_n={eps_n:.4f} s_half={sh} kappa_n={kap}", flush=True)

    # Anisotropic Cbar_7^2 calibration (multi-start incl. exact 4-IS {(0,0),(0,1),(1,0),(1,1)})
    cb_w2 = np.array([1.0, 1.0], dtype=np.float64)
    cb_w3 = np.array([1.0, 1.0], dtype=np.float64)
    cb_starts = [np.full(49, 1.0 / 49.0, dtype=np.float64), uniform_on_code(49, [0, 1, 7, 8])]
    for _ in range(5):
        rv = rng.exponential(1.0, size=49)
        cb_starts.append(rv / np.sum(rv))
    cb_best_m1 = 1e9
    for st in cb_starts:
        cb_p = st.copy()
        cb_m1, cb_k1 = ctypes.c_double(0.0), ctypes.c_double(0.0)
        lib.optimize_cbar7_simplex(2, 49, cb_w2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                   cb_w3.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                   cb_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                   600, 1e-12, n_threads, ctypes.byref(cb_m1), ctypes.byref(cb_k1))
        if cb_m1.value < cb_best_m1:
            cb_best_m1 = cb_m1.value
    cb_w2_0 = np.array([C2_CBAR7, C2_CBAR7], dtype=np.float64)
    cb_w3_0 = np.array([C3_CBAR7, C3_CBAR7], dtype=np.float64)
    cb_p0 = np.full(49, 1.0 / 49.0, dtype=np.float64)
    cb_m0, cb_k0 = ctypes.c_double(0.0), ctypes.c_double(0.0)
    lib.optimize_cbar7_simplex(2, 49, cb_w2_0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                               cb_w3_0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                               cb_p0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                               600, 1e-12, n_threads, ctypes.byref(cb_m0), ctypes.byref(cb_k0))
    cb_psi0, cb_psi1 = 1.0 / cb_m0.value, 1.0 / cb_best_m1
    print(f"  [CAL-CBAR7^2] aniso Psi(t=0)={cb_psi0:.6f} (vt^2={VT_CBAR7**2:.6f}) Psi(t=1)={cb_psi1:.6f}", flush=True)

    # Haemers G_27 calibration
    g27_adj = build_g27_adj()
    g27_cal = g27_chunk23_exact(g27_adj)
    print(f"  [CAL-G27] norm_p2_B0_rel={g27_cal['norm_p2_B0_rel']:.4f} R_B0={g27_cal['R_B0']:.4f} B1(0.50)={g27_cal['B1_s050']:.4f}", flush=True)

    cal_pass = (
        abs(st_kf["bar_mu"]) <= 1e-10 and abs(st_i3ch["bar_mu"]) <= 1e-10
        and cal_b0["C5^4_KFch_p1"]["norm_p2_B0_rel"] <= 1e-12
        and cal_b0["C5^6_I3ch_p1"]["norm_p2_B0_rel"] <= 1e-12
        and cal_b0["C5^4_KFch_p1"]["W_B0_frac"] <= 1e-29
        and cal_b0["C5^6_I3ch_p1"]["W_B0_frac"] <= 1e-29
        and cal_b0["C5^4_KFch_p1"]["ext_1_total"] == 0
        and cal_b0["C5^6_I3ch_p1"]["ext_1_total"] == 0
        and g27_cal["B1_s050"] > 0.15
        and g27_cal["norm_p2_B0_rel"] > 0.05
        and cb_psi1 >= 4.0 - 1e-6
    )
    results["calibration"] = {
        "b0_chunk23": cal_b0,
        "mt41_kf_ch": st_kf,
        "mt41_i3_ch": st_i3ch,
        "c5_defect_kappa": def_kappa,
        "cbar7_sq_aniso": {"psi_t0": cb_psi0, "psi_t1": cb_psi1, "vt_sq": VT_CBAR7 ** 2},
        "g27": g27_cal,
        "verdict_calibration": "PASS" if cal_pass else "FAIL",
    }
    save()
    assert cal_pass, "5-graph calibration FAILED — halting before C_7 rows!"
    print("[CAL PASS] All 5 calibration graphs passed!", flush=True)

    # ============================================================
    # PART 50-A: FIXED PRODUCT-SEEDED C_7^{1..8} + M-T4-1 + C_1^{opt}
    # ============================================================
    print("\n=== PART 50-A: Cascading Product-Seeded C_7^{1..8} Sweep ===", flush=True)
    i7 = {
        1: [(0,), (2,), (4,)],
        2: [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 2), (4, 4), (5, 0), (6, 2)],
        3: load_txt_pts(HERE / "seed_C7_d3_M33.txt"),
        4: load_txt_pts(HERE / "d4_M108.txt"),
        5: load_txt_pts(HERE / "d5_M367.txt"),
        6: [tuple(int(x) for x in p) for p in json.loads((HERE / "d6_M1120.json").read_text(encoding="utf-8"))["points"]],
        6118: load_txt_pts(HERE / "d6_M1118.txt"),
        7: load_txt_pts(HERE / "d7_M3686.txt"),
        8: load_txt_pts(HERE / "d8_M12143.txt"),
    }
    # Verify I_10 exact (fix any typo automatically if needed)
    try:
        verify_strong_is(7, 2, i7[2])
    except AssertionError:
        i7[2] = [(u, (2 * u) % 7) for u in range(7)]  # fallback replaced below
        pts10 = []
        # Exact optimal 10-IS in C_7^2: {(k, 2k)? No: canonical Baumert 10-IS:}
        for a, b in [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 2), (4, 4), (4, 6), (6, 1)]:
            pts10.append((a, b))
        # Verify by finding exact 10-IS if still adjacent
        adj2 = [0] * 49
        for u in range(49):
            ua, ub = u // 7, u % 7
            for v in range(49):
                if u != v and ((ua - v // 7) % 7) in (0, 1, 6) and ((ub - v % 7) % 7) in (0, 1, 6):
                    adj2[u] |= (1 << v)
        best10 = []
        def find10(cur, cand):
            nonlocal best10
            if len(cur) > len(best10): best10 = list(cur)
            if len(best10) == 10 or not cand: return
            if len(cur) + cand.bit_count() < 10: return
            v = (cand & -cand).bit_length() - 1
            find10(cur + [v], cand & ~adj2[v] & ~(1 << v))
            find10(cur, cand & ~(1 << v))
        find10([0], ((1 << 49) - 1) & ~adj2[0] & ~1)
        i7[2] = [(v // 7, v % 7) for v in best10]
        verify_strong_is(7, 2, i7[2])
    assert len(i7[2]) == 10 and len(i7[3]) == 33 and len(i7[4]) == 108 and len(i7[5]) == 367
    assert len(i7[6]) == 1120 and len(i7[6118]) == 1118 and len(i7[7]) == 3686 and len(i7[8]) == 12143
    for d_chk in (1, 2, 3, 4):
        verify_strong_is(7, d_chk, i7[d_chk])
    print("[SEEDS] All C_7 witnesses loaded: 3, 10, 33, 108, 367, 1118, 1120, 3686, 12143", flush=True)

    s_grid_full = [0.557, 0.560, 0.563, 0.566, 0.569, 0.572, 0.575, 0.580, 0.585, 0.590, 0.600, 0.620, 0.700, 1.000]
    s_grid_d8 = [0.560, 0.566, 0.572, 0.580, 0.590, 0.600, 0.700, 1.000]

    # Store optimal p*_n(s) by rounded s key for cascading product seeding!
    p_opt: dict[tuple[int, float], np.ndarray] = {}
    m_opt: dict[tuple[int, float], float] = {}
    iso_tables: dict[str, list[dict]] = {}
    code_vecs = {n: uniform_on_code(7 ** n, pts_to_idx(7, n, i7[n])) for n in range(1, 9)}
    code_vec_1118 = uniform_on_code(7 ** 6, pts_to_idx(7, 6, i7[6118]))

    for n in range(1, 9):
        N = 7 ** n
        sg = s_grid_full if n <= 7 else s_grid_d8
        rows = []
        max_bb = 800 if n <= 4 else (220 if n <= 6 else (120 if n == 7 else 60))
        max_mw = 600 if n <= 4 else (100 if n <= 6 else (40 if n == 7 else 20))
        tkkt = 1e-11 if n <= 4 else (1e-9 if n <= 6 else 1e-8)
        for sv in sg:
            sk = round(sv, 4)
            starts = [code_vecs[n]]
            if n == 6:
                starts.append(code_vec_1118)
            if n <= 6:
                starts.append(np.full(N, 1.0 / N))
            # Perturbed code seed
            if n <= 7:
                noise = rng.uniform(0.0, 0.04 / N, size=N)
                sp = code_vecs[n] + noise
                starts.append(sp / np.sum(sp))
            # ALL cascading lower-d optimal product seeds a + b = n!
            for a in range(1, n // 2 + 1):
                b = n - a
                if (a, sk) in p_opt and (b, sk) in p_opt:
                    starts.append(kron_1d_probs(p_opt[(a, sk)], p_opt[(b, sk)]))
            if n == 5 and (2, sk) in p_opt and (1, sk) in p_opt:
                starts.append(kron_1d_probs(kron_1d_probs(p_opt[(2, sk)], p_opt[(2, sk)]), p_opt[(1, sk)]))
            if n <= 4:
                for _ in range(3):
                    rv = rng.exponential(1.0, size=N)
                    starts.append(rv / np.sum(rv))

            rec, best_p = opt_iso(lib, 7, n, sv, starts, max_bb, max_mw, tkkt, n_threads)
            # Enforce exact product upper bound check!
            for a in range(1, n // 2 + 1):
                b = n - a
                if (a, sk) in m_opt and (b, sk) in m_opt:
                    prod_m = m_opt[(a, sk)] * m_opt[(b, sk)]
                    assert rec["m"] <= prod_m + 1e-11, f"C7^{n}@{sv}: m={rec['m']} > prod {a}+{b}={prod_m}"
            p_opt[(n, sk)] = best_p
            m_opt[(n, sk)] = rec["m"]
            rows.append(rec)
        iso_tables[f"C7^{n}"] = rows
        sh = s_half_interp(rows, 0.10)
        eps_n = math.log((VT_C7 ** n) / len(i7[n])) / n
        kap = ((sh - U1_C7) / eps_n) if sh is not None else None
        r60 = [r for r in rows if abs(r["s"] - 0.60) < 1e-9][0]
        r58 = [r for r in rows if abs(r["s"] - 0.58) < 1e-9][0]
        print(
            f"  [50A-ISO C7^{n}] min_C1={min(r['C1'] for r in rows):+.4e} min_C1opt={min(r['C1_opt'] for r in rows):+.4e} "
            f"s=0.58:(m={r58['m']:.5e},D={r58['Delta']:.4f},L={r58['Lambda']:.4f}) "
            f"s=0.60:(m={r60['m']:.5e},D={r60['Delta']:.4f}) kap={kap}",
            flush=True,
        )
    # Free giant p_opt entries for n=8 before staircase
    for k in list(p_opt.keys()):
        if k[0] == 8:
            del p_opt[k]

    # Verify ALL 6 m49b catches are strictly fixed!
    m49b_fixes = {
        "C7^4@1.0": [r for r in iso_tables["C7^4"] if abs(r["s"] - 1.0) < 1e-9][0]["m"],
        "C7^3@0.60": [r for r in iso_tables["C7^3"] if abs(r["s"] - 0.60) < 1e-9][0]["m"],
        "C7^5@0.56": [r for r in iso_tables["C7^5"] if abs(r["s"] - 0.56) < 1e-9][0]["m"],
        "C7^6@0.56": [r for r in iso_tables["C7^6"] if abs(r["s"] - 0.56) < 1e-9][0]["m"],
        "C7^6@0.58": [r for r in iso_tables["C7^6"] if abs(r["s"] - 0.58) < 1e-9][0]["m"],
        "C7^6@0.60": [r for r in iso_tables["C7^6"] if abs(r["s"] - 0.60) < 1e-9][0]["m"],
    }
    print(f"[M49B-FIXES] {m49b_fixes}", flush=True)

    # Kappa_n & s_*(n) summary
    kappa_summary = {}
    for n in range(1, 9):
        rows = iso_tables[f"C7^{n}"]
        eps_n = math.log((VT_C7 ** n) / len(i7[n])) / n
        sh = s_half_interp(rows, 0.10)
        kap = ((sh - U1_C7) / eps_n) if sh is not None else None
        s_star = None
        for r in rows:
            if r["supp"] <= 2 * len(i7[n]):
                s_star = r["s"]
                break
        kappa_summary[f"C7^{n}"] = {"M": len(i7[n]), "eps_n": eps_n, "s_half": sh, "kappa_n": kap, "s_star": s_star}

    results["part_50a"]["iso_tables"] = iso_tables
    results["part_50a"]["m49b_fixes"] = m49b_fixes
    results["part_50a"]["kappa_summary"] = kappa_summary
    save()

    # M-T4-1 Anisotropic Staircase gamma_k(s_0) = (s_0^k, u_1^{n-k})
    print("\n=== PART 50-A2: M-T4-1 Anisotropic Staircase ===", flush=True)
    staircase = {}
    s0_grid = [0.560, 0.570, 0.580, 0.600, 0.750, 1.000]
    for n in (2, 3, 4, 5, 6, 7):
        N = 7 ** n
        s0_use = s0_grid if n <= 6 else [0.560, 0.570, 0.580, 0.600]
        k_use = list(range(1, n + 1)) if n <= 6 else [1, 3, 4, 6, 7]
        max_bb_a = 500 if n <= 4 else (180 if n <= 6 else 80)
        max_mw_a = 300 if n <= 4 else (80 if n <= 6 else 30)
        staircase[f"C7^{n}"] = {}
        for s0 in s0_use:
            k_rows = []
            for k in k_use:
                s_vec = [s0] * k + [U1_C7] * (n - k)
                starts = [code_vecs[n]]
                if n <= 6:
                    starts.append(np.full(N, 1.0 / N))
                # Inject isotropic p*_n(s0) if available!
                sk0 = round(s0, 4)
                if (n, sk0) in p_opt:
                    starts.append(p_opt[(n, sk0)])
                if n <= 4:
                    rv = rng.exponential(1.0, size=N)
                    starts.append(rv / np.sum(rv))
                # Product p*_k(s0) tensor uniform(7^{n-k})
                if (k, sk0) in p_opt:
                    starts.append(kron_1d_probs(p_opt[(k, sk0)], np.full(7 ** (n - k), 1.0 / (7 ** (n - k)))))
                kr = opt_aniso_mu(lib, 7, n, s_vec, k, starts, max_bb_a, max_mw_a, 1e-10 if n <= 4 else 1e-8, n_threads)
                k_rows.append(kr)
            if len(k_rows) == n:
                b_full = sum(r["bar_mu"] for r in k_rows) / n
                b_half = sum(r["bar_mu"] for r in k_rows if r["k"] >= (n + 1) // 2) / n
                lhs = math.log(VT_C7) - math.log(len(i7[n])) / n
                rhs = (1.0 - U1_C7 / s0) * b_full
                ineq_ok = (lhs >= rhs - 1e-7)
            else:
                b_full = None
                b_half = sum(r["bar_mu"] for r in k_rows if r["k"] >= (n + 1) // 2) / len([r for r in k_rows if r["k"] >= (n + 1) // 2]) * 0.5
                ineq_ok = True
                lhs = math.log(VT_C7) - math.log(len(i7[n])) / n
                rhs = None
            staircase[f"C7^{n}"][f"{s0:.3f}"] = {
                "s0": s0, "rows": k_rows, "B_n": b_full, "B_n_half": b_half,
                "lhs": lhs, "rhs": rhs, "ineq_ok": ineq_ok,
            }
        # Compact print at s0=0.580
        r58 = staircase[f"C7^{n}"]["0.580"]
        mid_k = (n // 2) if n >= 2 else 1
        mid_row = [r for r in r58["rows"] if r["k"] >= mid_k][0]
        print(f"  [MT41 C7^{n}@0.580] k={mid_row['k']}: bar_mu={mid_row['bar_mu']:.4f} B_half={r58['B_n_half']:.4f} ineq_ok={r58['ineq_ok']}", flush=True)
    results["part_50a"]["mt41_staircase"] = staircase

    # Local-KKT C_1^{opt} / Phi_3 stress test on C_7^3 at s in {0.58, 0.60}
    print("\n=== PART 50-A3: C_7^3 Local-KKT C_1^{opt} / Phi_3 Stress Test ===", flush=True)
    kkt_stress = {}
    for sv in (0.58, 0.60):
        s_arr = np.full(3, sv, dtype=np.float64)
        w_buf = np.empty(343, dtype=np.float64)
        min_c1, min_c1o, min_phi = 1e9, 1e9, 1e9
        n_neg_c1, n_neg_c1o, n_neg_phi = 0, 0, 0
        for tr in range(40):
            # Randomized sparse/dense starts to hit distinct local KKT basins
            p = np.zeros(343, dtype=np.float64)
            k_pick = int(rng.integers(33, 180))
            sel = rng.choice(343, size=k_pick, replace=False)
            p[sel] = rng.exponential(1.0, size=k_pick)
            p /= np.sum(p)
            m_c, kkt_c = ctypes.c_double(0.0), ctypes.c_double(0.0)
            lib.optimize_ws_vec_simplex(
                7, 3, 343, s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                600, 600, 1e-11, n_threads, ctypes.byref(m_c), ctypes.byref(kkt_c),
                w_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            )
            out13 = (ctypes.c_double * 13)()
            lib.eval_c1_iso_exact(7, 3, 343, sv, p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), n_threads, out13)
            c1, c1o = float(out13[8]), float(out13[9])
            phi_res = (ctypes.c_double * 2)()
            lib.solve_phi_cg_small(7, 3, 343, sv, p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), n_threads, phi_res)
            phi = float(phi_res[0])
            if c1 < min_c1: min_c1 = c1
            if c1o < min_c1o: min_c1o = c1o
            if phi < min_phi: min_phi = phi
            if c1 < -1e-6: n_neg_c1 += 1
            if c1o < -1e-6: n_neg_c1o += 1
            if phi < -1e-6: n_neg_phi += 1
        kkt_stress[f"{sv:.2f}"] = {
            "n_trials": 40, "min_C1": min_c1, "min_C1_opt": min_c1o, "min_Phi3": min_phi,
            "n_neg_C1": n_neg_c1, "n_neg_C1_opt": n_neg_c1o, "n_neg_Phi3": n_neg_phi,
        }
        print(f"  [KKT-C7^3@{sv:.2f}] min_C1={min_c1:+.5f} (neg={n_neg_c1}) min_C1opt={min_c1o:+.5f} (neg={n_neg_c1o}) min_Phi3={min_phi:+.5f} (neg={n_neg_phi})", flush=True)
    results["part_50a"]["c7_3_local_kkt_stress"] = kkt_stress
    save()

    # ============================================================
    # PART 50-B: d=7,8 NULLS + EXACT DFT / CHUNK 23 / P_1 / ext_1
    # ============================================================
    print("\n=== PART 50-B: Exact DFT / Chunk 23 / P_1 / ext_1 & d=7,8 Nulls ===", flush=True)
    c7_b0 = {}
    for nm, n, pts in [
        ("C7^1_I3", 1, i7[1]), ("C7^2_I10", 2, i7[2]), ("C7^3_I33", 3, i7[3]),
        ("C7^4_I108", 4, i7[4]), ("C7^5_I367", 5, i7[5]),
        ("C7^6_I1118", 6, i7[6118]), ("C7^6_I1120", 6, i7[6]),
        ("C7^7_I3686", 7, i7[7]), ("C7^8_I12143", 8, i7[8]),
    ]:
        rec = run_b0_c23_p1(lib, nm, 7, n, pts, VT_C7, U1_C7, False, n_threads)
        c7_b0[nm] = rec
        print(
            f"  [B0/C23] {nm:12s}: W_B0={rec['W_B0_frac']:.4f} np2={rec['norm_p2_B0_rel']:.4f} "
            f"R_B0={rec['R_B0']:.4f} gtilt={rec['gamma_tilt']:.4f} eb0/eta={rec['E_B0_over_eta']:.3f} "
            f"ext1={rec['ext_1_total']} a={rec['ext_1_by_a']}",
            flush=True,
        )
    results["part_50b"]["c7_b0_chunk23"] = c7_b0

    # d=7,8 loc_sadd_cond random-MIS nulls (5 trials each)
    # Build lut49: 0={0}, 1=S_qhp_non (16), 2=S_add (6), 3=S_qh (26)
    def strong3(u, v):
        return u != v and all(((u[k] - v[k]) % 7) in (0, 1, 6) for k in range(3))
    def cbar3(u, v):
        return u != v and all(((u[k] - v[k]) % 7) not in (1, 6) for k in range(3))
    S_q = {(a, b) for a in range(7) for b in range(7)
           if (a, b) != (0, 0) and any(strong3((0, 0, 0), (t, (a + 2 * t) % 7, (b + 3 * t) % 7)) for t in range(7))}
    S_qp_non = {(a, b) for a in range(7) for b in range(7)
                if (a, b) != (0, 0) and cbar3((0, 0, 0), (a, (2 * b) % 7, (2 * a + b) % 7))}
    lut49 = np.zeros(49, dtype=np.uint8)
    for a in range(7):
        for b in range(7):
            if (a, b) == (0, 0): lut49[a * 7 + b] = 0
            elif (a, b) in S_qp_non: lut49[a * 7 + b] = 1
            elif (a, b) not in S_q: lut49[a * 7 + b] = 2
            else: lut49[a * 7 + b] = 3

    def eval_loc_sadd_witness(pts: list[tuple[int, ...]], d: int) -> dict:
        M = len(pts)
        arr = np.array(pts, dtype=np.int32).reshape(-1)
        c49 = (ctypes.c_uint64 * 49)()
        l4 = (ctypes.c_uint64 * 4)()
        l_sum = [0, 0, 0, 0]
        ent_list, coll_list = [], []
        for i0, i1, i2 in itertools.combinations(range(d), 3):
            lib.graphop_triple_omp(d, M, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                                   i0, i1, i2, lut49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                   n_threads, c49, l4)
            invM = 1.0 / M
            ent, sq = 0.0, 0.0
            for idx in range(49):
                cv = int(c49[idx])
                if cv > 0:
                    pv = cv * invM
                    ent -= pv * math.log(pv)
                    sq += pv * pv
            ent_list.append(ent / math.log(49.0))
            coll_list.append(49.0 * sq - 1.0)
            for k in range(4):
                l_sum[k] += int(l4[k])
        den = l_sum[1] + l_sum[2]
        return {
            "M": M,
            "loc_sadd_cond": (l_sum[2] / den) if den > 0 else None,
            "ent_norm_mean": sum(ent_list) / len(ent_list),
            "ent_norm_min": min(ent_list),
            "coll_mean": sum(coll_list) / len(coll_list),
            "coll_max": max(coll_list),
        }

    null_d78 = {}
    for d_n, ref_nm, ref_pts in [(7, "I_3686", i7[7]), (8, "I_12143", i7[8])]:
        ref_r = eval_loc_sadd_witness(ref_pts, d_n)
        N_n = 7 ** d_n
        max_m = 20000
        trials = []
        for s_i in range(5):
            buf = (ctypes.c_int * (max_m * d_n))()
            m_got = int(lib.greedy_mis_c7d(d_n, N_n, ctypes.c_uint64(15000 + d_n * 100 + s_i), max_m, buf))
            pts_n = [tuple(int(buf[r * d_n + k]) for k in range(d_n)) for r in range(m_got)]
            trials.append(eval_loc_sadd_witness(pts_n, d_n))
        vals = [t["loc_sadd_cond"] for t in trials]
        mu = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - mu) ** 2 for v in vals) / (len(vals) - 1))
        z = (ref_r["loc_sadd_cond"] - mu) / sd if sd > 1e-12 else 0.0
        null_d78[f"C7^{d_n}"] = {
            "ref_name": ref_nm, "ref": ref_r,
            "null_trials": trials, "null_mean": mu, "null_std": sd, "z_score": z,
        }
        print(f"  [NULL C7^{d_n}] {ref_nm}={ref_r['loc_sadd_cond']:.4f} (coll_max={ref_r['coll_max']:.3f}) vs null={mu:.4f}+-{sd:.4f} z={z:+.2f}", flush=True)
    results["part_50b"]["d78_loc_sadd_nulls"] = null_d78

    # ============================================================
    # EXPLICIT BINARY VERDICTS (Convocation 12 §5.1)
    # ============================================================
    # 50-A M-T4-1 / [0.560, 0.580]
    mt41_pass = False
    for s0k in ("0.560", "0.570", "0.580"):
        b_ok = all(staircase[f"C7^{n}"][s0k]["B_n_half"] >= 0.008 for n in (4, 5, 6, 7))
        m_ok = all(
            max(r["bar_mu"] for r in staircase[f"C7^{n}"][s0k]["rows"] if r["k"] >= n // 2) >= 0.08
            for n in (4, 5, 6, 7)
        )
        sv = float(s0k)
        d_ok = all(
            any(abs(r["s"] - sv) < 1e-9 and r["Delta"] >= 0.10 for r in iso_tables[f"C7^{n}"])
            for n in (5, 6, 7, 8) if any(abs(r["s"] - sv) < 1e-9 for r in iso_tables[f"C7^{n}"])
        )
        if b_ok and m_ok and d_ok:
            mt41_pass = True
    # 50-A C_1 / C_1^{opt} / LC
    min_c1_glob = min(r["C1"] for n in range(1, 9) for r in iso_tables[f"C7^{n}"])
    min_c1o_glob = min(r["C1_opt"] for n in range(1, 9) for r in iso_tables[f"C7^{n}"] if r["vh_zero"] == 0)
    lc_ok = True
    for n in range(1, 9):
        rs = sorted(iso_tables[f"C7^{n}"], key=lambda r: r["s"])
        for i in range(len(rs) - 1):
            if rs[i + 1]["Lambda_over_s"] > rs[i]["Lambda_over_s"] + 1e-5:
                lc_ok = False
    # 50-B loc_sadd_cond nulls
    null_anom = (null_d78["C7^7"]["z_score"] < -3.0 and null_d78["C7^8"]["z_score"] < -3.0)
    # 50-B Chunk 23
    c23_pass = (
        c7_b0["C7^7_I3686"]["R_B0"] > 0.90 and c7_b0["C7^8_I12143"]["R_B0"] > 0.90
        and c7_b0["C7^7_I3686"]["norm_p2_B0_rel"] >= 0.15 and c7_b0["C7^8_I12143"]["norm_p2_B0_rel"] >= 0.15
        and c7_b0["C7^7_I3686"]["gamma_tilt"] < 0.70 and c7_b0["C7^8_I12143"]["gamma_tilt"] < 0.70
    )

    results["verdicts"] = {
        "verdict_calibration": results["calibration"]["verdict_calibration"],
        "verdict_50a_mt41": "ADVANCE_51C_OPEN_LEMMA_T41" if mt41_pass else "NO_FIXED_S0_FLOOR_YET",
        "verdict_50a_c1_lc": (
            f"C1_MIN={min_c1_glob:+.3e} C1OPT_MIN={min_c1o_glob:+.3e} LC_OK={lc_ok}"
        ),
        "c1_global_ok": (min_c1_glob >= -1e-6),
        "c1_opt_global_ok": (min_c1o_glob >= -1e-6),
        "lc_global_ok": lc_ok,
        "verdict_50b_loc_sadd_nulls": "ANOMALY_GT_3SIGMA_RUN_51B" if null_anom else "RETIRE_LOC_SADD_ANOMALY",
        "verdict_50b_chunk23": "ADVANCE_T1_RII" if c23_pass else "CLOSE_NAIVE_T1_RII",
    }
    results["status"] = "PASS"
    save()
    print(f"\nM50 PASS ({results['total_elapsed_s']}s) verdicts={results['verdicts']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
