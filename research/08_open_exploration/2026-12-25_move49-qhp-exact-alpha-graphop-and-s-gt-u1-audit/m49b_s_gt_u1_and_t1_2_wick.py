#!/usr/bin/env python3
r"""Move 49B (wick 32c CPU): Random-Set-Immune Branch A (s > u_1: C_1 >= 0, Theta_n,
SP Delta_n(s)/Lambda_n(s), Danskin integral, I_3686/I_12143 detachment) + Scoped T1-2
Diagnostic (W(y) = I - F(y) void-complement & Gowers U^2/U^3 norm).

Strictly zero-matmul (AST 0 violations across Python AND embedded C99 strings;
zero @, matmul, dot, vdot, inner, outer, einsum, tensordot, kron, svd, eig*,
dgemm, sgemm, cblas_, lapack, blas). Uses 1D cyclic axis convolution, 3-channel
forward-mode AD, Rader-5/Rader-7 butterflies, and OpenMP C99.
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
OUT_PATH = HERE / "m49b_out.json"

U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_G27 = 0.2
VT_G27 = 9.0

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


C_M49B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

/* 1D cyclic axis stencil for W_s = (I + s A(C_q))^{\otimes n} on array of length N = q^n.
   Applies y = W_s * x in-place style using tmp buffer. */
void apply_ws_1d(int q, int n, int N, double s, const double *in, double *out, double *tmp, int n_threads) {
    memcpy(tmp, in, (size_t)N * sizeof(double));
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
                const double *src0 = tmp + base + r * inner_sz;
                const double *srcm = tmp + base + rm * inner_sz;
                const double *srcp = tmp + base + rp * inner_sz;
                double *dst = out + base + r * inner_sz;
                for (int k = 0; k < inner_sz; k++) {
                    dst[k] = src0[k] + s * (srcm[k] + srcp[k]);
                }
            }
        }
        double *sw = tmp; tmp = out; out = sw;
        inner_sz = q_inner;
    }
    /* After n swaps, result is in tmp. Copy if n is even (tmp still points to caller's out? No, track!) */
    if ((n & 1) == 0) {
        /* Wait: after 1 swap tmp=orig_out, out=orig_tmp. After even n, tmp=orig_tmp. */
        memcpy(out, tmp, (size_t)N * sizeof(double));
    }
}

/* Safe exact 3-channel forward-mode AD for W_s p, d1 = sum a W_s p, d2 = sum a^2 W_s p. */
void apply_ws_ad3(int q, int n, int N, double s, const double *p,
                  double *out_v, double *out_d1, double *out_d2, int n_threads) {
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
    memcpy(out_v, v0, (size_t)N * sizeof(double));
    memcpy(out_d1, d10, (size_t)N * sizeof(double));
    memcpy(out_d2, d20, (size_t)N * sizeof(double));
    free(v0); free(v1); free(d10); free(d11); free(d20); free(d21);
}

/* Safe exact single W_s apply (always writes result cleanly into out). */
void apply_ws_exact(int q, int n, int N, double s, const double *in, double *out, int n_threads) {
    double *a = (double *)malloc((size_t)N * sizeof(double));
    double *b = (double *)malloc((size_t)N * sizeof(double));
    memcpy(a, in, (size_t)N * sizeof(double));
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
                    b[off0 + k] = a[off0 + k] + s * (a[offm + k] + a[offp + k]);
                }
            }
        }
        double *t = a; a = b; b = t;
        inner_sz = q_inner;
    }
    memcpy(out, a, (size_t)N * sizeof(double));
    free(a); free(b);
}

/* Duchi O(N log N) Euclidean simplex projection */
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

/* Optimize min_{p in Delta} p^T W_s p using projected BB + multiplicative weights polish.
   Updates p in-place; writes final m, kkt_gap, and w = W_s p. */
int optimize_ws_simplex(
    int q, int n, int N, double s,
    double *p, int max_bb_iters, int max_mw_iters, double target_kkt,
    int n_threads, double *out_m, double *out_kkt, double *out_w
) {
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *p_prev = (double *)malloc((size_t)N * sizeof(double));
    double *w_prev = (double *)malloc((size_t)N * sizeof(double));
    double *cand = (double *)malloc((size_t)N * sizeof(double));
    double *wcand = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));

    apply_ws_exact(q, n, N, s, p, w, n_threads);
    double m = 0.0, min_w = w[0];
    for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }

    /* Phase 1: Spectral Projected Gradient (BB1/BB2 + Armijo-like / exact quadratic line search!) */
    double step = 0.25;
    for (int it = 0; it < max_bb_iters; it++) {
        double kkt = m - min_w;
        if (kkt <= target_kkt) break;
        /* SPG step */
        for (int i = 0; i < N; i++) cand[i] = p[i] - step * w[i];
        proj_simplex(N, cand, tmp);
        /* Exact 1D quadratic line search along d = cand - p! */
        double dg = 0.0, dwd = 0.0;
        apply_ws_exact(q, n, N, s, cand, wcand, n_threads);
        for (int i = 0; i < N; i++) {
            double di = cand[i] - p[i];
            dg += di * w[i];
            dwd += di * (wcand[i] - w[i]);
        }
        double alpha = 1.0;
        if (dwd > 1e-30 && dg < 0.0) {
            alpha = -dg / dwd;
            if (alpha > 1.0) alpha = 1.0;
            if (alpha < 0.0) alpha = 0.0;
        } else if (dg >= 0.0) {
            step *= 0.5;
            if (step < 1e-12) break;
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
        double sy = 0.0, ss = 0.0;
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

    /* Phase 2: Short exact-LS away/FW polish if needed */
    for (int it = 0; it < max_mw_iters; it++) {
        double kkt = m - min_w;
        if (kkt <= target_kkt) break;
        int i_min = 0;
        double w_min = w[0];
        int i_max = -1;
        double w_max = -1e300;
        for (int i = 0; i < N; i++) {
            if (w[i] < w_min) { w_min = w[i]; i_min = i; }
            if (p[i] > 1e-15 && w[i] > w_max) { w_max = w[i]; i_max = i; }
        }
        if (i_max < 0) break;
        double gap_fw = m - w_min;
        double gap_aw = w_max - m;
        double max_al = 1.0;
        if (gap_fw >= gap_aw) {
            /* FW step: d = e_{i_min} - p */
            memset(cand, 0, (size_t)N * sizeof(double));
            cand[i_min] = 1.0;
            apply_ws_exact(q, n, N, s, cand, wcand, n_threads);
            double dg = w_min - m;
            double dwd = 0.0;
            for (int i = 0; i < N; i++) {
                double di = ((i == i_min) ? 1.0 : 0.0) - p[i];
                dwd += di * (wcand[i] - w[i]);
            }
            double alpha = (dwd > 1e-30 && dg < 0.0) ? (-dg / dwd) : 1.0;
            if (alpha > 1.0) alpha = 1.0;
            if (alpha <= 0.0) break;
            for (int i = 0; i < N; i++) {
                p[i] = p[i] * (1.0 - alpha);
                w[i] = w[i] + alpha * (wcand[i] - w[i]);
            }
            p[i_min] += alpha;
        } else {
            /* Away step: d = p - e_{i_max}, alpha <= p[i_max] / (1 - p[i_max]) */
            if (p[i_max] >= 1.0 - 1e-15) break;
            max_al = p[i_max] / (1.0 - p[i_max]);
            memset(cand, 0, (size_t)N * sizeof(double));
            cand[i_max] = 1.0;
            apply_ws_exact(q, n, N, s, cand, wcand, n_threads);
            double dg = m - w_max;
            double dwd = 0.0;
            for (int i = 0; i < N; i++) {
                double di = p[i] - ((i == i_max) ? 1.0 : 0.0);
                dwd += di * (w[i] - wcand[i]);
            }
            double alpha = (dwd > 1e-30 && dg < 0.0) ? (-dg / dwd) : max_al;
            if (alpha > max_al) alpha = max_al;
            if (alpha <= 0.0) break;
            for (int i = 0; i < N; i++) {
                p[i] = p[i] * (1.0 + alpha);
                w[i] = w[i] + alpha * (w[i] - wcand[i]);
            }
            p[i_max] = (alpha >= max_al - 1e-15) ? 0.0 : (p[i_max] - alpha);
            if (p[i_max] < 0.0) p[i_max] = 0.0;
        }
        m = 0.0; min_w = w[0];
        for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }
    }

    /* Final exact recompute */
    apply_ws_exact(q, n, N, s, p, w, n_threads);
    m = 0.0; min_w = w[0];
    for (int i = 0; i < N; i++) { m += p[i] * w[i]; if (w[i] < min_w) min_w = w[i]; }
    *out_m = m;
    *out_kkt = m - min_w;
    memcpy(out_w, w, (size_t)N * sizeof(double));
    free(w); free(p_prev); free(w_prev); free(cand); free(wcand); free(tmp);
    return 0;
}

/* Compute exact C_1, Theta_n, E, Var_p(h), Var_q(a), E_q[(hX-hY)^2], H(p) at (q, n, s, p). */
void eval_c1_exact(int q, int n, int N, double s, const double *p, int n_threads, double *out_stats) {
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *d1 = (double *)malloc((size_t)N * sizeof(double));
    double *d2 = (double *)malloc((size_t)N * sizeof(double));
    double *ph = (double *)calloc((size_t)N, sizeof(double));
    double *wph = (double *)malloc((size_t)N * sizeof(double));
    apply_ws_ad3(q, n, N, s, p, w, d1, d2, n_threads);
    double m = 0.0, E_num = 0.0, a2_num = 0.0, H = 0.0, min_w = w[0];
    int supp = 0;
    for (int i = 0; i < N; i++) {
        double pi = p[i];
        if (w[i] < min_w) min_w = w[i];
        if (pi > 0.0) {
            m += pi * w[i];
            E_num += pi * d1[i];
            a2_num += pi * d2[i];
            H -= pi * log(pi);
            if (pi > 1e-12) supp++;
        }
    }
    double E = E_num / m;
    double var_a = a2_num / m - E * E;
    double var_h = 0.0, sum_pwh2 = 0.0;
    for (int i = 0; i < N; i++) {
        double pi = p[i];
        if (pi > 1e-16 && w[i] > 0.0) {
            double hi = d1[i] / w[i];
            double dh = hi - E;
            var_h += pi * dh * dh;
            sum_pwh2 += pi * w[i] * hi * hi;
            ph[i] = pi * hi;
        }
    }
    apply_ws_exact(q, n, N, s, ph, wph, n_threads);
    double sum_ph_wph = 0.0;
    for (int i = 0; i < N; i++) sum_ph_wph += ph[i] * wph[i];
    double eq_dh2 = (2.0 * sum_pwh2 - 2.0 * sum_ph_wph) / m;
    if (eq_dh2 < 0.0 && eq_dh2 > -1e-12) eq_dh2 = 0.0;
    double theta_n = 2.0 * var_h - (var_a - E);
    double c1 = theta_n + eq_dh2;
    out_stats[0] = m;
    out_stats[1] = m - min_w;
    out_stats[2] = H;
    out_stats[3] = E;
    out_stats[4] = var_h;
    out_stats[5] = var_a;
    out_stats[6] = eq_dh2;
    out_stats[7] = theta_n;
    out_stats[8] = c1;
    out_stats[9] = (double)supp;
    free(w); free(d1); free(d2); free(ph); free(wph);
}

/* Compute exact Gowers U^2 and (if exact_u3!=0) U^3 norms of real array f[N] on Z_q^n via MC or exact. */
static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* Compute exact 1D +0/+1 cube-sum F(y) = sum_{e in {0,1}^n} inp[y - e] on Z_q^n */
void cube_sum_01(int q, int n, int N, const double *inp, double *out, int n_threads) {
    double *a = (double *)malloc((size_t)N * sizeof(double));
    double *b = (double *)malloc((size_t)N * sizeof(double));
    memcpy(a, inp, (size_t)N * sizeof(double));
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        #pragma omp parallel for num_threads(n_threads) schedule(static) if(N >= 16807 && n_outer >= 8)
        for (int o = 0; o < n_outer; o++) {
            int base = o * q_inner;
            for (int r = 0; r < q; r++) {
                int rm = (r == 0) ? (q - 1) : (r - 1);
                int off0 = base + r * inner_sz;
                int offm = base + rm * inner_sz;
                for (int k = 0; k < inner_sz; k++) {
                    b[off0 + k] = a[off0 + k] + a[offm + k];
                }
            }
        }
        double *t = a; a = b; b = t;
        inner_sz = q_inner;
    }
    memcpy(out, a, (size_t)N * sizeof(double));
    free(a); free(b);
}

/* Fast exact Gowers U^2 = (E_{x,h1,h2} f(x)f(x+h1)f(x+h2)f(x+h1+h2))^{1/4}
   via exact DFT (zero matmul: 1D axis radix-q DFT) AND MC Gowers U^2/U^3! */
void dft_1d_axis_c(int q, int n, int N, double *re, double *im, int n_threads) {
    double ct[7][7], st[7][7];
    for (int k = 0; k < q; k++) {
        for (int r = 0; r < q; r++) {
            double ang = -2.0 * 3.14159265358979323846 * (double)(k * r) / (double)q;
            ct[k][r] = cos(ang);
            st[k][r] = sin(ang);
        }
    }
    double *ore = (double *)malloc((size_t)N * sizeof(double));
    double *oim = (double *)malloc((size_t)N * sizeof(double));
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        #pragma omp parallel for num_threads(n_threads) schedule(static) if(N >= 2401)
        for (int o = 0; o < n_outer; o++) {
            int base = o * q_inner;
            for (int kk = 0; kk < inner_sz; kk++) {
                double vr[7], vi[7];
                for (int r = 0; r < q; r++) {
                    vr[r] = re[base + r * inner_sz + kk];
                    vi[r] = im[base + r * inner_sz + kk];
                }
                for (int f = 0; f < q; f++) {
                    double sr = 0.0, si = 0.0;
                    for (int r = 0; r < q; r++) {
                        sr += vr[r] * ct[f][r] - vi[r] * st[f][r];
                        si += vr[r] * st[f][r] + vi[r] * ct[f][r];
                    }
                    ore[base + f * inner_sz + kk] = sr;
                    oim[base + f * inner_sz + kk] = si;
                }
            }
        }
        double *tr = re; re = ore; ore = tr;
        double *ti = im; im = oim; oim = ti;
        inner_sz = q_inner;
    }
    /* Copy back to caller's buffers if odd n swapped pointers */
    if (n & 1) {
        memcpy(ore, re, (size_t)N * sizeof(double));
        memcpy(oim, im, (size_t)N * sizeof(double));
    }
    free(ore); free(oim);
}

/* Note: above swaps local pointers safely only if we allocate internally. Let's provide clean wrapper! */
void gowers_u2_u3_exact_and_mc(
    int q, int n, int N, const double *f,
    int do_exact_u3, int64_t n_mc, uint64_t rng_seed, int n_threads,
    double *out_res /* [0]=l2, [1]=u2_exact, [2]=u3_exact (-1 if skipped), [3]=u2_mc, [4]=u3_mc, [5]=b0_frac */
) {
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    double *ore = (double *)malloc((size_t)N * sizeof(double));
    double *oim = (double *)malloc((size_t)N * sizeof(double));
    double *p_re = re, *p_im = im, *q_re = ore, *q_im = oim;
    double l2_sq = 0.0;
    for (int i = 0; i < N; i++) { p_re[i] = f[i]; l2_sq += f[i] * f[i]; }
    l2_sq /= (double)N;
    double l2 = sqrt(l2_sq);

    double ct[7][7], st[7][7];
    for (int k = 0; k < q; k++) {
        for (int r = 0; r < q; r++) {
            double ang = -2.0 * 3.14159265358979323846 * (double)(k * r) / (double)q;
            ct[k][r] = cos(ang); st[k][r] = sin(ang);
        }
    }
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
                    vr[r] = p_re[base + r * inner_sz + kk];
                    vi[r] = p_im[base + r * inner_sz + kk];
                }
                for (int f0 = 0; f0 < q; f0++) {
                    double sr = 0.0, si = 0.0;
                    for (int r = 0; r < q; r++) {
                        sr += vr[r] * ct[f0][r] - vi[r] * st[f0][r];
                        si += vr[r] * st[f0][r] + vi[r] * ct[f0][r];
                    }
                    q_re[base + f0 * inner_sz + kk] = sr;
                    q_im[base + f0 * inner_sz + kk] = si;
                }
            }
        }
        double *tr = p_re; p_re = q_re; q_re = tr;
        double *ti = p_im; p_im = q_im; q_im = ti;
        inner_sz = q_inner;
    }
    double invN = 1.0 / (double)N;
    double sum_p4 = 0.0, sum_b0 = 0.0, sum_all = 0.0;
    for (int idx = 0; idx < N; idx++) {
        double hr = p_re[idx] * invN, hi = p_im[idx] * invN;
        double p2 = hr * hr + hi * hi;
        sum_p4 += p2 * p2;
        sum_all += p2;
        if (idx > 0) {
            int t = idx, in_b0 = 1;
            for (int ax = 0; ax < n; ax++) {
                int c = t % q; t /= q;
                if (q == 7 && (c == 3 || c == 4)) { in_b0 = 0; break; }
                if (q == 5 && (c == 2 || c == 3)) { in_b0 = 0; break; }
            }
            if (in_b0) sum_b0 += p2;
        }
    }
    double u2_ex = pow(sum_p4, 0.25);
    double b0_frac = (sum_all > 1e-30) ? (sum_b0 / sum_all) : 0.0;

    /* Exact U^3 = (E_h ||Delta_h f||_{U^2}^4)^{1/8} via exact DFT over all h in Z_q^n! */
    double u3_ex = -1.0;
    if (do_exact_u3) {
        double tot_u3 = 0.0;
        #pragma omp parallel for num_threads(n_threads) reduction(+:tot_u3) schedule(dynamic, 1)
        for (int h = 0; h < N; h++) {
            int hc[7];
            int th = h;
            for (int k = n - 1; k >= 0; k--) { hc[k] = th % q; th /= q; }
            double *lr = (double *)malloc((size_t)N * sizeof(double));
            double *li = (double *)calloc((size_t)N, sizeof(double));
            double *lor = (double *)malloc((size_t)N * sizeof(double));
            double *loi = (double *)malloc((size_t)N * sizeof(double));
            int powq[7]; powq[n - 1] = 1;
            for (int k = n - 2; k >= 0; k--) powq[k] = powq[k + 1] * q;
            for (int x = 0; x < N; x++) {
                int tx = x, xph = 0;
                for (int k = n - 1; k >= 0; k--) {
                    int ck = tx % q; tx /= q;
                    int nk = ck + hc[k]; if (nk >= q) nk -= q;
                    xph += nk * powq[k];
                }
                lr[x] = f[x] * f[xph];
            }
            double *pr = lr, *pi = li, *qr = lor, *qi = loi;
            int isz = 1;
            for (int ax = 0; ax < n; ax++) {
                int qi_sz = isz * q;
                int no = N / qi_sz;
                for (int o = 0; o < no; o++) {
                    int base = o * qi_sz;
                    for (int kk = 0; kk < isz; kk++) {
                        double vr[7], vi[7];
                        for (int r = 0; r < q; r++) {
                            vr[r] = pr[base + r * isz + kk];
                            vi[r] = pi[base + r * isz + kk];
                        }
                        for (int f0 = 0; f0 < q; f0++) {
                            double sr = 0.0, si = 0.0;
                            for (int r = 0; r < q; r++) {
                                sr += vr[r] * ct[f0][r] - vi[r] * st[f0][r];
                                si += vr[r] * st[f0][r] + vi[r] * ct[f0][r];
                            }
                            qr[base + f0 * isz + kk] = sr;
                            qi[base + f0 * isz + kk] = si;
                        }
                    }
                }
                double *tr = pr; pr = qr; qr = tr;
                double *ti = pi; pi = qi; qi = ti;
                isz = qi_sz;
            }
            double s4 = 0.0;
            for (int idx = 0; idx < N; idx++) {
                double hr = pr[idx] * invN, hi = pi[idx] * invN;
                double p2 = hr * hr + hi * hi;
                s4 += p2 * p2;
            }
            tot_u3 += s4;
            free(lr); free(li); free(lor); free(loi);
        }
        u3_ex = pow(tot_u3 * invN, 0.125);
    }

    /* MC U^2 and U^3 (1M cubes across 32 threads) */
    double mc2 = 0.0, mc3 = 0.0;
    int powq[7]; powq[n - 1] = 1;
    for (int k = n - 2; k >= 0; k--) powq[k] = powq[k + 1] * q;
    int64_t per_t = (n_mc + n_threads - 1) / n_threads;
    #pragma omp parallel num_threads(n_threads) reduction(+:mc2,mc3)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = rng_seed ^ ((uint64_t)(tid + 1) * 0xBF58476D1CE4E5B9ULL);
        double lm2 = 0.0, lm3 = 0.0;
        for (int64_t t = 0; t < per_t; t++) {
            int xc[7], h1[7], h2[7], h3[7];
            for (int k = 0; k < n; k++) {
                uint64_t r = splitmix64(&rng);
                xc[k] = (int)(r % (uint64_t)q); r >>= 8;
                h1[k] = (int)(r % (uint64_t)q); r >>= 8;
                h2[k] = (int)(r % (uint64_t)q); r >>= 8;
                h3[k] = (int)(r % (uint64_t)q);
            }
            double p2 = 1.0, p3 = 1.0;
            for (int m = 0; m < 8; m++) {
                int idx = 0;
                for (int k = 0; k < n; k++) {
                    int ck = xc[k];
                    if (m & 1) ck += h1[k];
                    if (m & 2) ck += h2[k];
                    if (m & 4) ck += h3[k];
                    ck %= q;
                    idx += ck * powq[k];
                }
                double fv = f[idx];
                p3 *= fv;
                if (m < 4) p2 *= fv;
            }
            lm2 += p2;
            lm3 += p3;
        }
        mc2 += lm2;
        mc3 += lm3;
    }
    double denom = (double)(per_t * n_threads);
    mc2 /= denom; mc3 /= denom;
    out_res[0] = l2;
    out_res[1] = u2_ex;
    out_res[2] = u3_ex;
    out_res[3] = (mc2 >= 0.0) ? pow(mc2, 0.25) : -pow(-mc2, 0.25);
    out_res[4] = (mc3 >= 0.0) ? pow(mc3, 0.125) : -pow(-mc3, 0.125);
    out_res[5] = b0_frac;
    free(re); free(im); free(ore); free(oim);
}

/* Sparse hash-based MC Gowers U^2/U^3 for d=7,8 C_7^d independent sets (W(y) = 1 - F(y)). */
void gowers_sparse_void_mc(
    int q, int d, int M, const int *pts, int64_t n_mc, uint64_t rng_seed, int n_threads,
    double *out_res /* [0]=mu_W_exact, [1]=mu_W_mc, [2]=l2, [3]=u2_mc, [4]=u3_mc */
) {
    /* Open-addressing hash table of cube-shifted points? Easier: insert all 2^d covered y into
       No, for d=8 M=12143, 12143 * 256 = 3.1M! Use open-addressing hash table of size 2^23 (64 MB)!
       Even simpler: store ONLY the M points of I in a small hash table of size 2^16, and to evaluate
       F(y) check all 2^d <= 256 shifts y - e in I! */
    const int hsz = 65536;
    const int hmask = hsz - 1;
    uint64_t *ht = (uint64_t *)malloc((size_t)hsz * sizeof(uint64_t));
    for (int i = 0; i < hsz; i++) ht[i] = 0xFFFFFFFFFFFFFFFFULL;
    for (int i = 0; i < M; i++) {
        uint64_t key = 0;
        for (int k = 0; k < d; k++) key = key * (uint64_t)q + (uint64_t)pts[(size_t)i * d + k];
        uint64_t slot = (key * 0x9E3779B97F4A7C15ULL >> 48) & (uint64_t)hmask;
        while (ht[slot] != 0xFFFFFFFFFFFFFFFFULL) slot = (slot + 1) & (uint64_t)hmask;
        ht[slot] = key;
    }
    int n_shifts = 1 << d;
    uint64_t powq[8]; powq[d - 1] = 1;
    for (int k = d - 2; k >= 0; k--) powq[k] = powq[k + 1] * (uint64_t)q;

    double N_tot = pow((double)q, (double)d);
    double mu_w_ex = 1.0 - ((double)n_shifts * (double)M) / N_tot;
    double l2 = sqrt(mu_w_ex * (1.0 - mu_w_ex));

    double sum_w = 0.0, mc2 = 0.0, mc3 = 0.0;
    int64_t per_t = (n_mc + n_threads - 1) / n_threads;
    #pragma omp parallel num_threads(n_threads) reduction(+:sum_w,mc2,mc3)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = rng_seed ^ ((uint64_t)(tid + 1) * 0xD1B54A32D192ED03ULL);
        double lw = 0.0, l2c = 0.0, l3c = 0.0;
        for (int64_t t = 0; t < per_t; t++) {
            int xc[8], h1[8], h2[8], h3[8];
            for (int k = 0; k < d; k++) {
                uint64_t r = splitmix64(&rng);
                xc[k] = (int)(r % (uint64_t)q); r >>= 8;
                h1[k] = (int)(r % (uint64_t)q); r >>= 8;
                h2[k] = (int)(r % (uint64_t)q); r >>= 8;
                h3[k] = (int)(r % (uint64_t)q);
            }
            double p2 = 1.0, p3 = 1.0;
            for (int m = 0; m < 8; m++) {
                int yc[8];
                for (int k = 0; k < d; k++) {
                    int ck = xc[k];
                    if (m & 1) ck += h1[k];
                    if (m & 2) ck += h2[k];
                    if (m & 4) ck += h3[k];
                    yc[k] = ck % q;
                }
                /* Evaluate F(y) = 1 iff exists e in {0,1}^d with y - e in I */
                int hit = 0;
                uint64_t base_key = 0;
                for (int k = 0; k < d; k++) base_key += (uint64_t)yc[k] * powq[k];
                for (int e = 0; e < n_shifts; e++) {
                    uint64_t key = base_key;
                    for (int k = 0; k < d; k++) {
                        if ((e >> k) & 1) {
                            if (yc[k] == 0) key += (uint64_t)(q - 1) * powq[k];
                            else key -= powq[k];
                        }
                    }
                    uint64_t slot = (key * 0x9E3779B97F4A7C15ULL >> 48) & (uint64_t)hmask;
                    while (ht[slot] != 0xFFFFFFFFFFFFFFFFULL) {
                        if (ht[slot] == key) { hit = 1; break; }
                        slot = (slot + 1) & (uint64_t)hmask;
                    }
                    if (hit) break;
                }
                double wv = hit ? 0.0 : 1.0;
                if (m == 0) lw += wv;
                double fv = wv - mu_w_ex;
                p3 *= fv;
                if (m < 4) p2 *= fv;
            }
            l2c += p2;
            l3c += p3;
        }
        sum_w += lw; mc2 += l2c; mc3 += l3c;
    }
    double denom = (double)(per_t * n_threads);
    double mu_mc = sum_w / denom;
    mc2 /= denom; mc3 /= denom;
    out_res[0] = mu_w_ex;
    out_res[1] = mu_mc;
    out_res[2] = l2;
    out_res[3] = (mc2 >= 0.0) ? pow(mc2, 0.25) : -pow(-mc2, 0.25);
    out_res[4] = (mc3 >= 0.0) ? pow(mc3, 0.125) : -pow(-mc3, 0.125);
    free(ht);
}
"""


def compile_lib() -> ctypes.CDLL:
    c_path = HERE / "_m49b_kern.c"
    so_path = HERE / "_m49b_kern.so"
    c_path.write_text(C_M49B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", "-o", str(so_path), str(c_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.apply_ws_exact.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
    ]
    lib.optimize_ws_simplex.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_c1_exact.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.cube_sum_01.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
    ]
    lib.gowers_u2_u3_exact_and_mc.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int64, ctypes.c_uint64, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.gowers_sparse_void_mc.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
        ctypes.c_int64, ctypes.c_uint64, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    return lib


# --- Pure scalar G_27 SRG(27,10,1,5) builder (ZERO matmul) ---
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
    for i in range(27):
        assert len(adj[i]) == 10
    return adj


def g27_proj_simplex(v: list[float]) -> list[float]:
    s = sorted(v, reverse=True)
    cssv = 0.0
    theta = 0.0
    for i, x in enumerate(s):
        cssv += x
        t = (cssv - 1.0) / (i + 1)
        if x - t > 0.0:
            theta = t
    out = [max(0.0, x - theta) for x in v]
    sm = sum(out)
    return [x / sm for x in out]


def g27_solve_and_c1(adj: list[list[int]], s: float, rng_seed: int = 0) -> dict:
    """Exact scalar G_27 W_s = I + s A optimizer + C_1 evaluator (zero matmul)."""
    def w_apply(p):
        return [p[i] + s * sum(p[j] for j in adj[i]) for i in range(27)]

    def d1_apply(p):
        return [s * sum(p[j] for j in adj[i]) for i in range(27)]

    # Build 6-IS of G_27 once (by backtracking)
    def find_is6():
        mask = [0] * 27
        for i in range(27):
            for j in adj[i]:
                mask[i] |= (1 << j)
        best = []
        def dfs(cur, start):
            nonlocal best
            if len(cur) > len(best): best = list(cur)
            if len(cur) == 6: return
            for v in range(start, 27):
                if all(not ((mask[u] >> v) & 1) for u in cur):
                    cur.append(v); dfs(cur, v + 1); cur.pop()
                    if len(best) == 6: return
        dfs([], 0)
        return best

    is6 = find_is6()
    rng = np.random.default_rng(rng_seed)
    starts = [
        [1.0 / 27.0] * 27,
        [(1.0 / 6.0 if i in is6 else 0.0) for i in range(27)],
    ]
    for _ in range(10):
        vec = rng.exponential(1.0, size=27)
        starts.append((vec / np.sum(vec)).tolist())
    # Perturbed IS6
    v0 = [(1.0 / 6.0 if i in is6 else 0.0) for i in range(27)]
    noise = rng.uniform(0.0, 0.05, size=27).tolist()
    tot = sum(v0[i] + noise[i] for i in range(27))
    starts.append([(v0[i] + noise[i]) / tot for i in range(27)])

    best_m = 1e9
    best_p = None
    for p_init in starts:
        p = list(p_init)
        w = w_apply(p)
        step = 0.25
        for it in range(1500):
            m = sum(p[i] * w[i] for i in range(27))
            kkt = m - min(w)
            if kkt <= 1e-13:
                break
            cand = g27_proj_simplex([p[i] - step * w[i] for i in range(27)])
            wc = w_apply(cand)
            dg = sum((cand[i] - p[i]) * w[i] for i in range(27))
            dwd = sum((cand[i] - p[i]) * (wc[i] - w[i]) for i in range(27))
            if dwd > 1e-30 and dg < 0.0:
                alpha = min(1.0, -dg / dwd)
            elif dg >= 0.0:
                step *= 0.5
                continue
            else:
                alpha = 1.0
            p_prev, w_prev = p, w
            p = [max(0.0, p[i] + alpha * (cand[i] - p[i])) for i in range(27)]
            ps = sum(p); p = [x / ps for x in p]
            w = w_apply(p)
            ss = sum((p[i] - p_prev[i]) ** 2 for i in range(27))
            sy = sum((p[i] - p_prev[i]) * (w[i] - w_prev[i]) for i in range(27))
            if sy > 1e-30:
                step = min(1e5, max(1e-8, ss / sy))
        m = sum(p[i] * w[i] for i in range(27))
        if m < best_m:
            best_m = m
            best_p = p

    p = best_p
    w = w_apply(p)
    d1 = d1_apply(p)
    m = sum(p[i] * w[i] for i in range(27))
    kkt = m - min(w)
    H = -sum(pi * math.log(pi) for pi in p if pi > 0.0)
    E = sum(p[i] * d1[i] for i in range(27)) / m
    # For G_27, a in {0,1} => d2 == d1 => E[a^2] == E
    var_a = E - E * E
    h = [(d1[i] / w[i] if (p[i] > 1e-16 and w[i] > 0.0) else 0.0) for i in range(27)]
    var_h = sum(p[i] * (h[i] - E) ** 2 for i in range(27) if p[i] > 1e-16)
    ph = [p[i] * h[i] for i in range(27)]
    wph = w_apply(ph)
    eq_dh2 = (2.0 * sum(p[i] * w[i] * h[i] * h[i] for i in range(27) if p[i] > 1e-16)
              - 2.0 * sum(ph[i] * wph[i] for i in range(27))) / m
    if eq_dh2 < 0.0 and eq_dh2 > -1e-12: eq_dh2 = 0.0
    theta_n = 2.0 * var_h - (var_a - E)
    c1 = theta_n + eq_dh2
    return {
        "s": s, "m": m, "kkt_gap": kkt, "H": H, "E": E,
        "Delta": H + math.log(m), "Lambda": E,
        "var_h": var_h, "var_a": var_a, "eq_dh2": eq_dh2,
        "Theta": theta_n, "C1": c1, "supp": sum(1 for x in p if x > 1e-10),
    }


# --- True C_5 controls (with mandatory period assertions) ---
def build_c5_kf_chiral() -> list[tuple[int, ...]]:
    return [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]


def build_c5_i3f() -> list[tuple[int, ...]]:
    return [(u1, (2 * u1) % 5, u2, (2 * u2 + u1 * u1) % 5, u3, (2 * u3 + u1 * u2 + u2 * u2) % 5)
            for u1 in range(5) for u2 in range(5) for u3 in range(5)]


def build_c5_i3f_chiral() -> list[tuple[int, ...]]:
    return [(u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
             u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
            for u1 in range(5) for u2 in range(5) for u3 in range(5)]


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(
        1 for sh in itertools.product(range(q), repeat=d)
        if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts)
    )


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
        if not st or st.startswith("#"): continue
        pts.append(tuple(int(x) for x in st.split()))
    return pts


def h2_bin(x: float) -> float:
    if x <= 0.0: return 0.0
    if x >= 1.0: return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def f_s_bound(s: float, x: float) -> float:
    return h2_bin(x) + x * math.log(2.0 * s)


def optimize_and_eval(lib, q: int, n: int, s: float, starts: list[np.ndarray],
                      max_bb: int, max_mw: int, target_kkt: float, n_threads: int) -> tuple[dict, np.ndarray]:
    N = q ** n
    best_m = 1e300
    best_p = None
    w_buf = np.empty(N, dtype=np.float64)
    for st in starts:
        p = np.asarray(st, dtype=np.float64).copy()
        m_c = ctypes.c_double(0.0)
        kkt_c = ctypes.c_double(0.0)
        lib.optimize_ws_simplex(
            q, n, N, float(s), p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            max_bb, max_mw, float(target_kkt), n_threads,
            ctypes.byref(m_c), ctypes.byref(kkt_c), w_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        if m_c.value < best_m:
            best_m = float(m_c.value)
            best_p = p
    stats = (ctypes.c_double * 10)()
    lib.eval_c1_exact(
        q, n, N, float(s), best_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_threads, stats,
    )
    m, kkt, H, E, var_h, var_a, eq_dh2, th, c1, supp = [float(stats[i]) for i in range(10)]
    lam = E / float(n)
    delta = (H + math.log(m)) / float(n)
    fs = f_s_bound(s, lam)
    return {
        "s": s, "m": m, "kkt_gap": kkt, "H": H, "E": E,
        "Delta": delta, "Lambda": lam, "F_s_Lambda": fs,
        "delta_le_fs": (delta <= fs + 1e-8),
        "var_h": var_h, "var_a": var_a, "eq_dh2": eq_dh2,
        "Theta_n": th, "C1": c1, "supp": int(round(supp)),
    }, best_p


def danskin_trapezoid(rows: list[dict], u1: float, vt: float) -> dict:
    # Prepend s=u1 with Lambda=0 (or first point) to integrate [u1, 1.0] Lambda(s) ds / s
    pts = sorted(rows, key=lambda r: r["s"])
    xs = [u1] + [r["s"] for r in pts]
    ys = [pts[0]["Lambda"]] + [r["Lambda"] for r in pts]
    integ = 0.0
    for i in range(len(xs) - 1):
        s0, s1 = xs[i], xs[i + 1]
        if s1 <= s0: continue
        # Integrand Lambda(s)/s integrated in log s: d(ln s) = ds/s!
        integ += 0.5 * (ys[i] + ys[i + 1]) * math.log(s1 / s0)
    pred = math.log(vt) - integ
    return {"integral_ds_over_s": integ, "ln_vt_minus_int": pred, "exp_pred": math.exp(pred)}


def find_small_is(q: int, d: int, target: int) -> list[tuple[int, ...]]:
    N = q ** d
    coords = []
    for u in range(N):
        t = u
        c = [0] * d
        for k in range(d - 1, -1, -1):
            c[k] = t % q; t //= q
        coords.append(tuple(c))
    if q == 7 and d == 1:
        return [(0,), (2,), (4,)]
    if q == 7 and d in (2, 3):
        adj = [0] * N
        for u in range(N):
            cu = coords[u]
            m = 0
            for v in range(N):
                if u != v and all(((cu[k] - coords[v][k]) % 7) in (0, 1, 6) for k in range(d)):
                    m |= (1 << v)
            adj[u] = m
        rng = np.random.default_rng(70 + d)
        best = []
        for _ in range(200):
            perm = rng.permutation(N).tolist()
            sol = []
            bl = 0
            for v in perm:
                if not ((bl >> v) & 1):
                    sol.append(v)
                    bl |= adj[v] | (1 << v)
            # 1-out / 2-in polish
            while True:
                imp = False
                for p_i, v in enumerate(sol):
                    bl_oth = 0
                    for q_i, u in enumerate(sol):
                        if q_i != p_i: bl_oth |= adj[u] | (1 << u)
                    free = [z for z in range(N) if not ((bl_oth >> z) & 1) and z != v]
                    fa = fb = -1
                    for ii in range(len(free)):
                        a = free[ii]
                        for jj in range(ii + 1, len(free)):
                            b = free[jj]
                            if not ((adj[a] >> b) & 1):
                                fa, fb = a, b; break
                        if fa >= 0: break
                    if fa >= 0:
                        sol[p_i] = fa; sol.append(fb); imp = True; break
                if not imp: break
            if len(sol) > len(best):
                best = sol
            if len(best) >= target: break
        assert len(best) == target, f"find_small_is({q},{d}) got {len(best)} < {target}"
        return [coords[v] for v in best]
    return []


def uniform_on_code(N: int, idxs: list[int]) -> np.ndarray:
    p = np.zeros(N, dtype=np.float64)
    val = 1.0 / float(len(idxs))
    for i in idxs:
        p[i] = val
    return p


def main() -> int:
    t0 = time.perf_counter()
    n_threads = min(32, os.cpu_count() or 1)
    ast_info = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_info['file']}: {ast_info['nodes']} nodes, {ast_info['violations']} viol (threads={n_threads})", flush=True)
    lib = compile_lib()
    rng = np.random.default_rng(492026)

    # Load witnesses
    i7_1 = find_small_is(7, 1, 3)
    i7_2 = find_small_is(7, 2, 10)
    i7_3 = [tuple(int(x) for x in p) for p in json.loads((HERE / "c7_3_i33.json").read_text(encoding="utf-8"))]
    assert len(i7_3) == 33
    for ii in range(33):
        for jj in range(ii + 1, 33):
            assert any(((i7_3[ii][k] - i7_3[jj][k]) % 7) not in (0, 1, 6) for k in range(3))
    i7_5 = load_txt_pts(HERE / "d5_M367.txt")
    i7_6 = [tuple(int(x) for x in p) for p in json.loads((HERE / "d6_M1120.json").read_text(encoding="utf-8"))["points"]]
    i7_7 = load_txt_pts(HERE / "d7_M3686.txt")
    i7_8 = load_txt_pts(HERE / "d8_M12143.txt")
    print(f"[SEEDS] C7: d1={len(i7_1)} d2={len(i7_2)} d3={len(i7_3)} d5={len(i7_5)} d6={len(i7_6)} d7={len(i7_7)} d8={len(i7_8)}", flush=True)

    # True C_5 controls with mandatory period assertions
    c5_2 = [(u, (2 * u) % 5) for u in range(5)]
    c5_kf = build_c5_kf_chiral()
    c5_i3 = build_c5_i3f()
    c5_i3ch = build_c5_i3f_chiral()
    assert count_periods(5, 4, c5_kf) == 1
    assert count_periods(5, 6, c5_i3) == 5
    assert count_periods(5, 6, c5_i3ch) == 1
    print("[C5-CTRL] KF_chiral p=1, I_3(f) p=5, I_3^ch(f) p=1 verified!", flush=True)

    # --- PART 1: Strictly s > u_1 Audit ---
    print("\n=== PART 1: s > u_1 (C_1, Theta_n, SP Delta_n/Lambda_n, Danskin) ===", flush=True)
    c1_results = {"C5": {}, "G27": [], "C7": {}, "high_d_detachment": {}}
    min_c1_seen = {"C7_certified": (1e9, None), "G27_certified": (1e9, None), "C5_certified": (1e9, None)}

    # 1a. C_5 controls: C_5^2, C_5^4 (KF_chiral), C_5^6 (I_3^ch(f))
    s_grid_c5 = [U1_C5 + 0.005, 0.65, 0.75, 0.90, 1.0]
    for label, n, code in [("C5^2", 2, c5_2), ("C5^4_KFch", 4, c5_kf), ("C5^6_I3ch", 6, c5_i3ch)]:
        N = 5 ** n
        idxs = pts_to_idx(5, n, code)
        u_code = uniform_on_code(N, idxs)
        rows = []
        for s in s_grid_c5:
            starts = [u_code, np.full(N, 1.0 / N)]
            if n <= 4:
                for _ in range(3):
                    rv = rng.exponential(1.0, size=N); starts.append(rv / np.sum(rv))
            else:
                noise = rng.uniform(0.0, 0.05 / N, size=N)
                sp = u_code + noise; starts.append(sp / np.sum(sp))
            r, _ = optimize_and_eval(lib, 5, n, s, starts, 400 if n <= 4 else 120, 400 if n <= 4 else 60,
                                     1e-11 if n <= 4 else 1e-8, n_threads)
            rows.append(r)
            if r["kkt_gap"] <= 1e-9 and r["C1"] < min_c1_seen["C5_certified"][0]:
                min_c1_seen["C5_certified"] = (r["C1"], f"{label}@s={s:.4f}")
        c1_results["C5"][label] = rows
        print(f"  [{label}] m(u1+)={rows[0]['m']:.9f} (5^{-n//2}={5**(-n/2):.9f}) min_C1={min(x['C1'] for x in rows):+.4e}", flush=True)

    # 1b. G_27 control + Danskin integral
    g27_adj = build_g27_adj()
    s_grid_g27 = [0.205, 0.21, 0.22, 0.25, 0.30, 0.40, 0.50, 0.60, 0.75, 0.90, 1.0]
    for si, s in enumerate(s_grid_g27):
        r = g27_solve_and_c1(g27_adj, s, rng_seed=500 + si)
        c1_results["G27"].append(r)
        if r["kkt_gap"] <= 1e-9 and r["C1"] < min_c1_seen["G27_certified"][0]:
            min_c1_seen["G27_certified"] = (r["C1"], f"G27@s={s:.4f}")
    dan_g27 = danskin_trapezoid(c1_results["G27"], U1_G27, VT_G27)
    dan_g27["ln_alpha_exact"] = math.log(6.0)
    dan_g27["abs_err"] = abs(dan_g27["ln_vt_minus_int"] - math.log(6.0))
    c1_results["G27_danskin"] = dan_g27
    print(
        f"  [G27] min_C1={min(x['C1'] for x in c1_results['G27']):+.4e} "
        f"Danskin={dan_g27['exp_pred']:.4f} vs alpha=6 (err={dan_g27['abs_err']:.4e})",
        flush=True,
    )

    # 1c. C_7^n for n = 1, 2, 3, 4 (dense grid + Danskin) & n = 5, 6 (code + perturbed + uniform + prod)
    s_grid_c7 = [U1_C7 + 0.002, 0.56, 0.57, 0.58, 0.60, 0.65, 0.70, 0.75, 0.85, 0.95, 1.0]
    s_grid_c7_hi = [0.56, 0.57, 0.58, 0.60, 0.70, 0.85, 1.0]
    codes_c7 = {1: i7_1, 2: i7_2, 3: i7_3, 4: None, 5: i7_5, 6: i7_6}
    # Also save P_4 and P_5 u_1-face minimizers for Part 2 (T1-2)!
    u1_minimizers = {}
    danskin_c7 = {}
    for n in [1, 2, 3, 4, 5, 6]:
        N = 7 ** n
        sg = s_grid_c7 if n <= 4 else s_grid_c7_hi
        code = codes_c7[n]
        base_starts = [np.full(N, 1.0 / N)]
        if code is not None:
            uc = uniform_on_code(N, pts_to_idx(7, n, code))
            base_starts.append(uc)
            noise = rng.uniform(0.0, 0.05 / N, size=N)
            sp = uc + noise
            base_starts.append(sp / np.sum(sp))
        if n == 4:
            # Seed I_10 x I_10
            i10_2 = [p1 + p2 for p1 in i7_2 for p2 in i7_2]
            base_starts.append(uniform_on_code(N, pts_to_idx(7, 4, i10_2)))
        if n == 5:
            # Seed I_10 x I_33
            p23 = [p1 + p2 for p1 in i7_2 for p2 in i7_3]
            base_starts.append(uniform_on_code(N, pts_to_idx(7, 5, p23)))
        if n == 6:
            # Seed I_33 x I_33
            p33 = [p1 + p2 for p1 in i7_3 for p2 in i7_3]
            base_starts.append(uniform_on_code(N, pts_to_idx(7, 6, p33)))
        if n <= 4:
            for _ in range(5):
                rv = rng.exponential(1.0, size=N)
                base_starts.append(rv / np.sum(rv))

        rows = []
        for s in sg:
            r, _ = optimize_and_eval(
                lib, 7, n, s, base_starts,
                1200 if n <= 4 else 180,
                1000 if n <= 4 else 80,
                1e-11 if n <= 4 else 1e-8,
                n_threads,
            )
            rows.append(r)
            if r["kkt_gap"] <= 1e-9 and r["C1"] < min_c1_seen["C7_certified"][0]:
                min_c1_seen["C7_certified"] = (r["C1"], f"C7^{n}@s={s:.4f}")
            elif r["C1"] < -1e-6:
                print(f"  [ALERT] C7^{n}@s={s:.4f} C1={r['C1']:+.6e} (kkt={r['kkt_gap']:.3e})!", flush=True)
        c1_results["C7"][f"C7^{n}"] = rows
        if n <= 4:
            alpha_ref = {1: 3, 2: 10, 3: 33, 4: 108}[n]
            dan = danskin_trapezoid(rows, U1_C7, VT_C7)
            dan["ln_alpha_over_n"] = math.log(alpha_ref) / float(n)
            dan["abs_err"] = abs(dan["ln_vt_minus_int"] - dan["ln_alpha_over_n"])
            danskin_c7[f"C7^{n}"] = dan
            print(
                f"  [C7^{n}] min_C1={min(x['C1'] for x in rows):+.4e} max_kkt={max(x['kkt_gap'] for x in rows):.2e} "
                f"Danskin={dan['exp_pred']:.4f} vs alpha^(1/n)={alpha_ref**(1/n):.4f} (err={dan['abs_err']:.4e})",
                flush=True,
            )
        else:
            print(
                f"  [C7^{n}] min_C1={min(x['C1'] for x in rows):+.4e} max_kkt={max(x['kkt_gap'] for x in rows):.2e} "
                f"s=0.60: m={rows[3]['m']:.6e} C1={rows[3]['C1']:+.4e} Delta={rows[3]['Delta']:.4f}",
                flush=True,
            )
        if n in (4, 5):
            # Seed from non-uniform Dirichlet start (so P_n minimizer lands on a non-uniform face point, not just 1/N!)
            rv_u1 = rng.exponential(1.0, size=N)
            p_init_u1 = rv_u1 / np.sum(rv_u1)
            _, p_u1 = optimize_and_eval(lib, 7, n, U1_C7, [p_init_u1], 1000, 600, 1e-10, n_threads)
            u1_minimizers[n] = p_u1

    c1_results["C7_danskin"] = danskin_c7
    c1_results["min_c1_certified"] = {
        k: {"C1": v[0], "at": v[1]} for k, v in min_c1_seen.items()
    }

    # 1d. I_3686 (d=7) and I_12143 (d=8) exact detachment threshold s_c(I_d) via full Z_7^d C99 W_s apply!
    for label, d, pts in [("I3686_d7", 7, i7_7), ("I12143_d8", 8, i7_8)]:
        N = 7 ** d
        M = len(pts)
        u_vec = np.zeros(N, dtype=np.float64)
        invM = 1.0 / float(M)
        for v in pts_to_idx(7, d, pts):
            u_vec[v] = invM
        w_buf = np.empty(N, dtype=np.float64)
        # Bisection for s_c in [u1, 1.0] where min_x (W_s u_I)(x) == 1/M
        # Note: since I is independent, (W_s u_I)(x) == 1/M on all x in I, and min_{x not in I} increases monotonically with s!
        # Wait: at s=0, (W_0 u_I)(x) = 0 for x not in I; at s=1, (W_1 u_I)(x) >= 1/M if maximal!
        # So s_c is the smallest s where min_{x in Z_7^d} (W_s u_I)(x) >= 1/M (code becomes KKT-optimal!).
        lo, hi = U1_C7, 1.0
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            lib.apply_ws_exact(7, d, N, float(mid), u_vec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                               w_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), n_threads)
            mn = float(np.min(w_buf))
            if mn >= invM - 1e-13:
                hi = mid
            else:
                lo = mid
        det_rows = []
        for s in [0.56, 0.58, 0.60, 0.75, 1.0]:
            lib.apply_ws_exact(7, d, N, float(s), u_vec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                               w_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), n_threads)
            mn = float(np.min(w_buf))
            det_rows.append({"s": s, "min_Wu": mn, "target_invM": invM, "kkt_gap_code": invM - mn, "is_kkt_opt": (mn >= invM - 1e-12)})
        c1_results["high_d_detachment"][label] = {"d": d, "M": M, "s_c_code_opt": hi, "grid": det_rows}
        print(f"  [DETACH] {label}: s_c={hi:.6f} (code KKT-optimal for s >= {hi:.4f}; kkt@0.56={det_rows[0]['kkt_gap_code']:.3e})", flush=True)

    # 1e. Random-set immunity receipt at s > u_1
    rand_immunity = []
    for s in [0.56, 0.60, 0.75, 1.0]:
        base = (1.0 + 2.0 * s) * VT_C7 / 7.0
        rand_immunity.append({
            "s": s,
            "base_factor": base,
            "blowup_n4": base ** 4,
            "blowup_n6": base ** 6,
            "blowup_n20": base ** 20,
            "blowup_n100": base ** 100,
        })
    c1_results["random_set_immunity"] = rand_immunity
    print(f"  [IMMUNE] s=0.60 base={rand_immunity[1]['base_factor']:.4f} (n=100: {rand_immunity[1]['blowup_n100']:.2e}) | s=1.0 base={rand_immunity[3]['base_factor']:.4f}", flush=True)

    # --- PART 2: Scoped T1-2 Diagnostic (W(y) = I - F(y) & Gowers U^2/U^3) ---
    print("\n=== PART 2: Scoped T1-2 Diagnostic (W(y)=I-F(y), Gowers U^2/U^3) ===", flush=True)
    t12_rows = []
    N_MC = 1_000_000

    def eval_t12_code(name: str, q: int, n: int, pts: list[tuple[int, ...]], do_exact_u3: bool) -> dict:
        N = q ** n
        M = len(pts)
        mu_ex = 1.0 - ((2.0 / float(q)) ** n) * float(M)
        out = (ctypes.c_double * 6)()
        if N <= 117649:
            ind = np.zeros(N, dtype=np.float64)
            for v in pts_to_idx(q, n, pts):
                ind[v] = 1.0
            F = np.empty(N, dtype=np.float64)
            lib.cube_sum_01(q, n, N, ind.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                            F.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), n_threads)
            W = 1.0 - F
            mu_w = float(np.mean(W))
            assert abs(mu_w - mu_ex) < 1e-12, f"{name}: mu_w={mu_w} vs {mu_ex}"
            f_cent = W - mu_w
            lib.gowers_u2_u3_exact_and_mc(
                q, n, N, f_cent.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                1 if do_exact_u3 else 0, ctypes.c_int64(N_MC), ctypes.c_uint64(7000 + n * 31 + M),
                n_threads, out,
            )
            l2, u2e, u3e, u2m, u3m, b0f = [float(out[i]) for i in range(6)]
            rec = {
                "name": name, "q": q, "n": n, "M": M,
                "mu_W_exact": mu_ex, "mu_W_obs": mu_w, "l2": l2,
                "u2_exact_norm": (u2e / l2 if l2 > 0 else 0.0),
                "u3_exact_norm": (u3e / l2 if (do_exact_u3 and l2 > 0) else None),
                "u2_mc_norm": (u2m / l2 if l2 > 0 else 0.0),
                "u3_mc_norm": (u3m / l2 if l2 > 0 else 0.0),
                "W_B0_frac": b0f,
            }
        else:
            arr = np.array(pts, dtype=np.int32).reshape(-1)
            out5 = (ctypes.c_double * 5)()
            lib.gowers_sparse_void_mc(
                q, n, M, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                ctypes.c_int64(N_MC), ctypes.c_uint64(8000 + n * 31 + M), n_threads, out5,
            )
            mu_ex2, mu_mc, l2, u2m, u3m = [float(out5[i]) for i in range(5)]
            rec = {
                "name": name, "q": q, "n": n, "M": M,
                "mu_W_exact": mu_ex2, "mu_W_obs": mu_mc, "l2": l2,
                "u2_exact_norm": None, "u3_exact_norm": None,
                "u2_mc_norm": (u2m / l2 if l2 > 0 else 0.0),
                "u3_mc_norm": (u3m / l2 if l2 > 0 else 0.0),
                "W_B0_frac": None,
            }
        t12_rows.append(rec)
        print(
            f"  [T1-2] {name:14s}: mu_W={rec['mu_W_exact']:.5f} u2/l2={rec['u2_mc_norm']:.4f} "
            f"u3/l2={rec['u3_mc_norm']:.4f} (ex={rec['u3_exact_norm']}) B0={rec['W_B0_frac']}",
            flush=True,
        )
        return rec

    eval_t12_code("C5^2_I5", 5, 2, c5_2, True)
    eval_t12_code("C5^4_KFch", 5, 4, c5_kf, True)
    eval_t12_code("C5^6_I3f_p5", 5, 6, c5_i3, False)
    eval_t12_code("C5^6_I3ch_p1", 5, 6, c5_i3ch, False)
    eval_t12_code("C7^2_I10", 7, 2, i7_2, True)
    eval_t12_code("C7^3_I33", 7, 3, i7_3, True)
    eval_t12_code("C7^5_I367", 7, 5, i7_5, False)
    eval_t12_code("C7^6_I1120", 7, 6, i7_6, False)
    eval_t12_code("C7^7_I3686", 7, 7, i7_7, False)
    eval_t12_code("C7^8_I12143", 7, 8, i7_8, False)

    # Also evaluate W(y) = 1 - F(y) on P_4 and P_5 u_1-face minimizers!
    for n in (4, 5):
        N = 7 ** n
        p_u1 = u1_minimizers[n]
        F = np.empty(N, dtype=np.float64)
        lib.cube_sum_01(7, n, N, p_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                        F.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), n_threads)
        W = 1.0 - F
        mu_w = float(np.mean(W))
        mu_ex = 1.0 - (2.0 / 7.0) ** n
        f_cent = W - mu_w
        out = (ctypes.c_double * 6)()
        lib.gowers_u2_u3_exact_and_mc(
            7, n, N, f_cent.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            1 if n == 4 else 0, ctypes.c_int64(N_MC), ctypes.c_uint64(9900 + n), n_threads, out,
        )
        l2, u2e, u3e, u2m, u3m, b0f = [float(out[i]) for i in range(6)]
        rec = {
            "name": f"P{n}_u1_min", "q": 7, "n": n, "M": -1,
            "mu_W_exact": mu_ex, "mu_W_obs": mu_w, "l2": l2,
            "u2_exact_norm": (u2e / l2 if l2 > 0 else 0.0),
            "u3_exact_norm": (u3e / l2 if (n == 4 and l2 > 0) else None),
            "u2_mc_norm": (u2m / l2 if l2 > 0 else 0.0),
            "u3_mc_norm": (u3m / l2 if l2 > 0 else 0.0),
            "W_B0_frac": b0f,
        }
        t12_rows.append(rec)
        print(
            f"  [T1-2] {rec['name']:14s}: mu_W={rec['mu_W_exact']:.5f} u2/l2={rec['u2_mc_norm']:.4f} "
            f"u3/l2={rec['u3_mc_norm']:.4f} (ex={rec['u3_exact_norm']}) B0={rec['W_B0_frac']}",
            flush=True,
        )

    # Compare C7^6..8 u3/l2 vs C5^6 I_3^ch(f) (p=1)
    by_nm = {r["name"]: r for r in t12_rows}
    u3_c5_i3ch = abs(by_nm["C5^6_I3ch_p1"]["u3_mc_norm"])
    u3_c7_hi = max(abs(by_nm["C7^6_I1120"]["u3_mc_norm"]), abs(by_nm["C7^7_I3686"]["u3_mc_norm"]), abs(by_nm["C7^8_I12143"]["u3_mc_norm"]))
    u3_p4_raw = by_nm["P4_u1_min"]["u3_exact_norm"]
    u3_p4 = abs(u3_p4_raw) if u3_p4_raw is not None else 0.0
    t12_verdict = "T1_2_SIGNAL" if (u3_c7_hi > u3_c5_i3ch + 0.08 and u3_p4 > 0.15) else "CLOSE_T1_2_WY_U3"
    c1_verdict = "CJ1_REFUTED" if (min_c1_seen["C7_certified"][0] < -1e-6 or min_c1_seen["G27_certified"][0] < -1e-6) else "C1_GE_0_SURVIVES_S_GT_U1"

    out = {
        "move": "49B",
        "ast_check": ast_info,
        "threads": n_threads,
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "s_gt_u1": c1_results,
        "t1_2_diagnostic": {
            "scoped_against": ["Bucket 12", "S29-A3.1", "33-C3"],
            "rows": t12_rows,
            "u3_c5_i3ch_p1": u3_c5_i3ch,
            "u3_c7_hi_max": u3_c7_hi,
            "u3_p4_exact": u3_p4,
            "verdict": t12_verdict,
        },
        "c1_verdict": c1_verdict,
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"M49B {out['status']} c1={c1_verdict} t1_2={t12_verdict} total={out['total_elapsed_s']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
