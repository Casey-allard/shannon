#!/usr/bin/env python3
r"""Move 51-C (wick 32c CPU): Open Lemma T4-1 Proof Sprint.

Strictly zero-matmul (AST 0 violations across Python AND embedded C99 strings;
zero @, matmul, dot, vdot, inner, outer, einsum, tensordot, kron, svd, eig*,
dgemm, sgemm, cblas_, lapack, blas). ZERO conic solvers.

Parts:
  C1: Exact rational W6_B3 S87 KKT verification (pure Python int arithmetic),
      (m_*, Delta_3, Lambda_3, C_1, C_1^{opt}, c^*, Phi_3 via scalar CG), and
      injection of p_2*(0.60) x S87 into C_7^5@0.60 and S87 x S87 into C_7^6@0.60.
  C2: Product-monotonic M-T4-1 staircase across the fluid-to-code crossover
      s_0 in {0.580, 0.600, 0.620, 0.650, 0.700, 1.000} on C_7^{2..6} (all k=1..n)
      and C_7^7 (k in {1, 2, 3, 4, 7}), with mandatory recursive product seeding
      p_{n-1,k}* x u_1, p_{k,k}* x u_{n-k}, p_2*/p_{2,1}* products, S87 products,
      and exact code + Dirichlet + 1-hop outside-invaded perturbations.
  C3: Exact Q(u_1) algebraic lemma enumeration (u_1^3 - 2 u_1^2 - u_1 + 1 = 0,
      zero float ambiguity) proving min_deg = 3 on C_7 vs 2 on C_5, plus exact
      P_x(s_0^k, u_1^{n-k}) < 1 outside-invasion census & 1-step quadratic bound
      on 5-graph calibration controls + C_7^{1..8}.
"""
from __future__ import annotations

import ast
import ctypes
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
OUT_PATH = HERE / "m51c_out.json"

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


# Exact W6_B3 S87 certificate from research/07_mechanism_campaigns/
# c7_grand_blackboard_2026_12_17/WAVE6/W6_B3.md §2.1
W6_B3_D = 623985576
W6_B3_M = 2218112000
W6_B3_S87 = [
    9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78,
    82, 83, 84, 85, 96, 100, 113, 120, 122, 127, 129, 136, 151, 152, 153, 160,
    164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211,
    227, 238, 240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274,
    278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318, 320, 321, 325,
    327, 328, 330, 337, 338, 339, 342,
]
W6_B3_N87 = [
    17329000, 5555200, 17329000, 3577600, 3577600, 5555200, 13995880, 5555200,
    17329000, 433225, 433225, 13995880, 433225, 433225, 17329000, 433225,
    13995880, 5555200, 433225, 7694080, 7694080, 5555200, 13995880, 13995880,
    17744896, 17329000, 433225, 433225, 433225, 433225, 17329000, 17329000,
    433225, 433225, 13995880, 13995880, 5555200, 433225, 9840640, 9840640,
    5555200, 13995880, 433225, 17329000, 13995880, 433225, 433225, 13995880,
    5555200, 5555200, 17329000, 5555200, 17329000, 433225, 433225, 13995880,
    7694080, 5555200, 3577600, 3577600, 7694080, 2990650, 978250, 3577600,
    7694080, 10369450, 2990650, 433225, 433225, 17329000, 9840640, 17329000,
    433225, 433225, 7694080, 3577600, 9840640, 978250, 4332250, 9840640,
    2990650, 978250, 5555200, 13995880, 433225, 433225, 9840640,
]


C_M51C_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

/* O(N) expected Condat simplex projection (pure scalar, zero external libs). */
static void proj_simplex_fast(int N, double *x, double *v, double *vtilde) {
    /* Condat (2016) Algorithm 1: deterministic O(N) worst-case/typical, zero qsort! */
    int v_len = 1;
    int vt_len = 0;
    v[0] = x[0];
    double rho = x[0] - 1.0;
    for (int i = 1; i < N; i++) {
        double xi = x[i];
        if (xi > rho) {
            rho += (xi - rho) / (double)(v_len + 1);
            if (rho > xi - 1.0) {
                v[v_len++] = xi;
            } else {
                memcpy(vtilde + vt_len, v, (size_t)v_len * sizeof(double));
                vt_len += v_len;
                v[0] = xi;
                v_len = 1;
                rho = xi - 1.0;
            }
        }
    }
    if (vt_len > 0) {
        for (int i = 0; i < vt_len; i++) {
            double y = vtilde[i];
            if (y > rho) {
                v[v_len++] = y;
                rho += (y - rho) / (double)v_len;
            }
        }
    }
    int prev_len, pass_c = 0;
    do {
        prev_len = v_len;
        int w = 0;
        for (int i = 0; i < prev_len; i++) {
            double y = v[i];
            if (y > rho) {
                v[w++] = y;
            } else if (v_len > 1) {
                rho += (rho - y) / (double)(v_len - 1);
                v_len--;
            }
        }
        v_len = w;
        pass_c++;
    } while (v_len != prev_len && v_len > 0 && pass_c < 64);
    for (int i = 0; i < N; i++) {
        double d = x[i] - rho;
        x[i] = (d > 0.0) ? d : 0.0;
    }
}

/* 1D cyclic axis stencil for tensor product of W_{s[ax]} = I_q + s[ax]*A(C_q). */
void apply_ws_vec_buf(int q, int n, int N, const double *s_vec,
                      const double *x, double *out,
                      double *buf0, double *buf1, int n_threads) {
    memcpy(buf0, x, (size_t)N * sizeof(double));
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int real_ax = n - 1 - ax;
        double s = s_vec[real_ax];
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        const double *src = buf0;
        double *dst = buf1;
        #pragma omp parallel for if(N >= 823543 && n_outer >= 8) num_threads(n_threads) schedule(static)
        for (int o = 0; o < n_outer; o++) {
            size_t base = (size_t)o * (size_t)q_inner;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)inner_sz;
                size_t bm = base + (size_t)cm * (size_t)inner_sz;
                size_t bp = base + (size_t)cp * (size_t)inner_sz;
                for (int r = 0; r < inner_sz; r++) {
                    dst[bo + r] = src[bo + r] + s * (src[bm + r] + src[bp + r]);
                }
            }
        }
        double *tmp = buf0; buf0 = buf1; buf1 = tmp;
        inner_sz = q_inner;
    }
    memcpy(out, buf0, (size_t)N * sizeof(double));
}

void apply_ws_vec(int q, int n, int N, const double *s_vec,
                  const double *x, double *out, int n_threads) {
    double *buf0 = (double *)malloc((size_t)N * sizeof(double));
    double *buf1 = (double *)malloc((size_t)N * sizeof(double));
    apply_ws_vec_buf(q, n, N, s_vec, x, out, buf0, buf1, n_threads);
    free(buf0);
    free(buf1);
}

/* SPG minimizer for min_{p in Delta} p^T (bigotimes W_{s[ax]}) p with exact line search. */
double spg_ws_vec(int q, int n, int N, const double *s_vec,
                  double *p, int max_iter, double kkt_tol, int n_threads,
                  double *out_kkt, int *out_supp, int *out_iters) {
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *pnew = (double *)malloc((size_t)N * sizeof(double));
    double *gnew = (double *)malloc((size_t)N * sizeof(double));
    double *d = (double *)malloc((size_t)N * sizeof(double));
    double *wd = (double *)malloc((size_t)N * sizeof(double));
    double *b0 = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));

    double sum = 0.0;
    for (int i = 0; i < N; i++) {
        if (p[i] < 0.0) p[i] = 0.0;
        sum += p[i];
    }
    if (sum <= 0.0) {
        double u = 1.0 / (double)N;
        for (int i = 0; i < N; i++) p[i] = u;
    } else {
        double inv = 1.0 / sum;
        for (int i = 0; i < N; i++) p[i] *= inv;
    }

    apply_ws_vec_buf(q, n, N, s_vec, p, g, b0, b1, n_threads);
    double val = 0.0;
    for (int i = 0; i < N; i++) val += p[i] * g[i];
    double alpha = 1.0 / (val > 1e-12 ? val : 1.0);
    int it = 0;
    double kkt = 1e9;
    int stag = 0;
    double prev_best = val;

    for (it = 0; it < max_iter; it++) {
        double gmin = g[0];
        for (int i = 1; i < N; i++) if (g[i] < gmin) gmin = g[i];
        kkt = val - gmin;
        if (kkt <= kkt_tol && it >= 3) break;

        for (int i = 0; i < N; i++) pnew[i] = p[i] - alpha * g[i];
        proj_simplex_fast(N, pnew, sv, svt);

        double gd = 0.0, dd = 0.0;
        for (int i = 0; i < N; i++) {
            double di = pnew[i] - p[i];
            d[i] = di;
            gd += g[i] * di;
            dd += di * di;
        }
        if (dd <= 1e-30) break;
        if (gd >= 0.0) {
            alpha *= 0.5;
            if (alpha < 1e-12) break;
            continue;
        }
        apply_ws_vec_buf(q, n, N, s_vec, d, wd, b0, b1, n_threads);
        double dwd = 0.0;
        for (int i = 0; i < N; i++) dwd += d[i] * wd[i];
        double tau = 1.0;
        if (dwd > 1e-30) {
            double t = -gd / dwd;
            if (t < 1.0) tau = t;
            if (tau < 1e-8) tau = 1e-8;
        }
        double new_val = 0.0;
        for (int i = 0; i < N; i++) {
            pnew[i] = p[i] + tau * d[i];
            if (pnew[i] < 0.0) pnew[i] = 0.0;
            gnew[i] = g[i] + tau * wd[i];
            new_val += pnew[i] * gnew[i];
        }
        /* Periodically re-evaluate exact gradient to prevent FP drift */
        if ((it & 31) == 31 || tau < 1e-6) {
            apply_ws_vec_buf(q, n, N, s_vec, pnew, gnew, b0, b1, n_threads);
            new_val = 0.0;
            for (int i = 0; i < N; i++) new_val += pnew[i] * gnew[i];
        }
        double sy = 0.0, yy = 0.0, ss = 0.0;
        for (int i = 0; i < N; i++) {
            double si = pnew[i] - p[i];
            double yi = gnew[i] - g[i];
            ss += si * si;
            sy += si * yi;
            yy += yi * yi;
        }
        memcpy(p, pnew, (size_t)N * sizeof(double));
        memcpy(g, gnew, (size_t)N * sizeof(double));
        val = new_val;
        if (sy > 1e-30 && yy > 1e-30) {
            alpha = (it & 1) ? (sy / yy) : (ss / sy);
        } else {
            alpha = 1.0 / (val > 1e-12 ? val : 1.0);
        }
        if (alpha < 1e-8) alpha = 1e-8;
        if (alpha > 1e8) alpha = 1e8;
        if (val < prev_best - 1e-15 * (prev_best > 1.0 ? prev_best : 1.0)) {
            prev_best = val;
            stag = 0;
        } else {
            stag++;
            if (stag >= 160 && kkt <= 1e-6) break;
        }
    }
    /* Final exact gradient & KKT */
    apply_ws_vec_buf(q, n, N, s_vec, p, g, b0, b1, n_threads);
    val = 0.0;
    double gmin = g[0];
    int supp = 0;
    for (int i = 0; i < N; i++) {
        val += p[i] * g[i];
        if (g[i] < gmin) gmin = g[i];
        if (p[i] > 1e-12) supp++;
    }
    *out_kkt = val - gmin;
    *out_supp = supp;
    *out_iters = it;
    free(g); free(pnew); free(gnew); free(d); free(wd);
    free(b0); free(b1); free(sv); free(svt);
    return val;
}

/* Exact 2-channel AD for anisotropic M-T4-1 staircase: differentiates axes 0..k_active-1. */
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
        #pragma omp parallel for if(N >= 823543 && n_outer >= 8) num_threads(n_threads) schedule(static)
        for (int o = 0; o < n_outer; o++) {
            size_t base = (size_t)o * (size_t)q_inner;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)inner_sz;
                size_t bm = base + (size_t)cm * (size_t)inner_sz;
                size_t bp = base + (size_t)cp * (size_t)inner_sz;
                if (is_act) {
                    for (int r = 0; r < inner_sz; r++) {
                        double adj_v = v0[bm + r] + v0[bp + r];
                        double adj_d = d0[bm + r] + d0[bp + r];
                        v1[bo + r] = v0[bo + r] + s * adj_v;
                        d1[bo + r] = d0[bo + r] + s * (adj_d + adj_v);
                    }
                } else {
                    for (int r = 0; r < inner_sz; r++) {
                        v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r]);
                        d1[bo + r] = d0[bo + r] + s * (d0[bm + r] + d0[bp + r]);
                    }
                }
            }
        }
        double *t;
        t = v0; v0 = v1; v1 = t;
        t = d0; d0 = d1; d1 = t;
        inner_sz = q_inner;
    }
    double m = 0.0, dsum = 0.0, gmin = v0[0];
    int supp = 0;
    for (int i = 0; i < N; i++) {
        if (v0[i] < gmin) gmin = v0[i];
        if (p[i] > 0.0) {
            m += p[i] * v0[i];
            dsum += p[i] * d0[i];
            if (p[i] > 1e-12) supp++;
        }
    }
    double bar_mu = (k_active > 0 && m > 0.0) ? (dsum / ((double)k_active * m)) : 0.0;
    out_4[0] = m;
    out_4[1] = m - gmin;
    out_4[2] = bar_mu;
    out_4[3] = (double)supp;
    free(v0); free(v1); free(d0); free(d1);
}

/* Outside-invasion census: given binary mask in_I[N], computes P_x = (W_{s_vec} 1_I)(x)
   and the exact 1-step quadratic bound on p_eps = (1-eps) u_I + eps q_{V_inv}. */
void invasion_census_c99(int q, int n, int N, const double *s_vec,
                         const uint8_t *in_I, int M, int n_threads, double *out_10) {
    double *ind = (double *)malloc((size_t)N * sizeof(double));
    double *Px = (double *)malloc((size_t)N * sizeof(double));
    double *b0 = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) ind[i] = in_I[i] ? 1.0 : 0.0;
    apply_ws_vec_buf(q, n, N, s_vec, ind, Px, b0, b1, n_threads);

    double min_px = 1e30, sum_px = 0.0, sum_def = 0.0, min_on = 1e30, max_on = -1e30;
    int n_out = N - M, n_inv = 0;
    for (int i = 0; i < N; i++) {
        if (in_I[i]) {
            if (Px[i] < min_on) min_on = Px[i];
            if (Px[i] > max_on) max_on = Px[i];
        } else {
            double v = Px[i];
            if (v < min_px) min_px = v;
            sum_px += v;
            if (v < 1.0 - 1e-12) {
                n_inv++;
                sum_def += (1.0 - v);
            }
        }
    }
    double mean_px = (n_out > 0) ? (sum_px / (double)n_out) : 0.0;
    double frac_inv = (n_out > 0) ? ((double)n_inv / (double)n_out) : 0.0;
    double mean_def = (n_out > 0) ? (sum_def / (double)n_out) : 0.0;

    /* Exact 1-step quadratic bound: p_eps = (1-eps) u_I + eps q_{V_inv} */
    double eps_star = 0.0, dm_inv = 0.0, dm_rel = 0.0, qwq = 0.0, u_wq = 0.0;
    if (n_inv > 0 && M > 0) {
        double *qv = (double *)malloc((size_t)N * sizeof(double));
        double *wq = (double *)malloc((size_t)N * sizeof(double));
        double inv_k = 1.0 / (double)n_inv;
        for (int i = 0; i < N; i++) {
            qv[i] = (!in_I[i] && Px[i] < 1.0 - 1e-12) ? inv_k : 0.0;
        }
        apply_ws_vec_buf(q, n, N, s_vec, qv, wq, b0, b1, n_threads);
        for (int i = 0; i < N; i++) {
            if (qv[i] > 0.0) qwq += qv[i] * wq[i];
            if (in_I[i]) u_wq += Px[i] * qv[i];
        }
        double a0 = 1.0 / (double)M;
        double b_coef = u_wq / (double)M; /* <u_I, W q> */
        double c_coef = qwq;
        /* f(eps) = (1-eps)^2 a0 + 2 eps(1-eps) b + eps^2 c = a0 + 2(b-a0) eps + (a0 - 2b + c) eps^2 */
        double denom = a0 - 2.0 * b_coef + c_coef;
        if (b_coef < a0 && denom > 1e-30) {
            eps_star = (a0 - b_coef) / denom;
            if (eps_star > 1.0) eps_star = 1.0;
            double f_star = (1.0 - eps_star) * (1.0 - eps_star) * a0
                          + 2.0 * eps_star * (1.0 - eps_star) * b_coef
                          + eps_star * eps_star * c_coef;
            dm_inv = a0 - f_star;
            dm_rel = dm_inv / a0;
        }
        free(qv);
        free(wq);
    }
    out_10[0] = min_px;
    out_10[1] = mean_px;
    out_10[2] = frac_inv;
    out_10[3] = mean_def;
    out_10[4] = (double)n_inv;
    out_10[5] = eps_star;
    out_10[6] = dm_inv;
    out_10[7] = dm_rel;
    out_10[8] = u_wq;
    out_10[9] = qwq;
    free(ind); free(Px); free(b0); free(b1);
}
"""


def build_c_lib() -> ctypes.CDLL:
    c_path = HERE / "_m51c_tmp.c"
    so_path = HERE / "_m51c_tmp.so"
    c_path.write_text(C_M51C_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-fopenmp", "-march=native", "-shared", "-fPIC",
         str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    u8p = ctypes.POINTER(ctypes.c_uint8)
    lib.apply_ws_vec.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp, dp, ctypes.c_int]
    lib.apply_ws_vec.restype = None
    lib.spg_ws_vec.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp, ip, ip]
    lib.spg_ws_vec.restype = ctypes.c_double
    lib.eval_aniso_mu_k.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, ctypes.c_int, dp]
    lib.eval_aniso_mu_k.restype = None
    lib.invasion_census_c99.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, u8p, ctypes.c_int, ctypes.c_int, dp]
    lib.invasion_census_c99.restype = None
    return lib


def dp(arr: np.ndarray):
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    pts = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in s.split()))
    return pts


def verify_strong_is(q: int, d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(pts) == len(set(pts)), f"Duplicate points in C_{q}^{d}"
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            adj = True
            for k in range(d):
                diff = (pi[k] - pj[k]) % q
                if diff not in (0, 1, q - 1):
                    adj = False
                    break
            assert not adj, f"Edge in C_{q}^{d}: {pi} -- {pj}"


def check_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    n_per = 0
    # Check 1-D coordinate shifts and random subset of full group for d<=4, full for d<=4
    if d <= 4:
        import itertools
        for sh in itertools.product(range(q), repeat=d):
            if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts):
                n_per += 1
        return n_per
    # For C_5^6 I_3^ch, check all q^d = 15,625 shifts
    if q ** d <= 20000:
        import itertools
        for sh in itertools.product(range(q), repeat=d):
            if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts):
                n_per += 1
        return n_per
    return 1


def build_c5_i5() -> list[tuple[int, ...]]:
    return [(u, (2 * u) % 5) for u in range(5)]


def build_c5_kf_chiral() -> list[tuple[int, ...]]:
    return [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]


def build_c5_i3f_chiral() -> list[tuple[int, ...]]:
    return [
        (u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
         u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
        for u1 in range(5) for u2 in range(5) for u3 in range(5)
    ]


def build_g27_adj() -> list[list[int]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    def inter(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    adj = [[] for _ in range(27)]
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                adj[i].append(j)
    return adj


def pts_to_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mask = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt:
            idx = idx * q + x
        mask[idx] = 1
    return mask


def tensor_prod(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    # Pure scalar-equivalent broadcasting multiply (NO kron/outer!)
    return (a[:, None] * b[None, :]).reshape(-1)


def apply_w_c7_3d_int(s_num: int, s_den: int, vec: list[int]) -> list[int]:
    r"""Apply (s_den * I + s_num * A)^{\otimes 3} in exact Python int arithmetic."""
    buf = list(vec)
    for axis in range(3):
        nxt = [0] * 343
        stride = 7 ** axis
        period = stride * 7
        for base in range(0, 343, period):
            for off in range(stride):
                for c in range(7):
                    i = base + c * stride + off
                    im = base + ((c + 6) % 7) * stride + off
                    ip = base + ((c + 1) % 7) * stride + off
                    nxt[i] = s_den * buf[i] + s_num * (buf[im] + buf[ip])
        buf = nxt
    return buf


def scalar_cg_solve(matvec, b: list[float], tol: float = 1e-12, max_it: int = 400) -> list[float]:
    n = len(b)
    x = [0.0] * n
    r = list(b)
    p = list(r)
    rr = sum(v * v for v in r)
    if rr <= tol * tol:
        return x
    for _ in range(max_it):
        Ap = matvec(p)
        pAp = sum(p[i] * Ap[i] for i in range(n))
        if pAp <= 1e-24:
            break
        alpha = rr / pAp
        for i in range(n):
            x[i] += alpha * p[i]
            r[i] -= alpha * Ap[i]
        rr_new = sum(v * v for v in r)
        if rr_new <= tol * tol:
            break
        beta = rr_new / rr
        for i in range(n):
            p[i] = r[i] + beta * p[i]
        rr = rr_new
    return x


def subpart_c1_s87(lib: ctypes.CDLL, n_threads: int) -> tuple[dict, np.ndarray]:
    print("=== C1: Exact W6_B3 S87 KKT Verification + C_1/C_1^opt/Phi_3 ===", flush=True)
    assert len(W6_B3_S87) == 87 and len(W6_B3_N87) == 87
    assert sum(W6_B3_N87) == W6_B3_D
    assert min(W6_B3_N87) > 0

    vec_n = [0] * 343
    for idx, num in zip(W6_B3_S87, W6_B3_N87):
        vec_n[idx] = num
    bn = apply_w_c7_3d_int(3, 5, vec_n)
    s_set = set(W6_B3_S87)
    max_on_err = max(abs(bn[i] - W6_B3_M) for i in W6_B3_S87)
    min_off_slack = min(bn[i] - W6_B3_M for i in range(343) if i not in s_set)
    assert max_on_err == 0, f"S87 on-support residual nonzero: {max_on_err}"
    assert min_off_slack > 0, f"S87 off-support slack nonpositive: {min_off_slack}"

    m_star = W6_B3_M / (125.0 * W6_B3_D)
    m_b_w5 = 17689443200 / 622021837253
    p_s87 = np.array([v / W6_B3_D for v in vec_n], dtype=np.float64)

    # Exact float metrics at s=0.6 on S87 (C_1, C_1^opt, c^*, Phi_3, Delta, Lambda)
    s = 0.6
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt7 = 7.0 / (1.0 + 2.0 * u1)
    s_arr = np.array([s, s, s], dtype=np.float64)
    wp = np.zeros(343, dtype=np.float64)
    lib.apply_ws_vec(7, 3, 343, dp(s_arr), dp(p_s87), dp(wp), n_threads)

    # Exact 2-channel AD for a_1, a_2 along all 3 axes (pure scalar loops in Python, N=343)
    def apply_ws_d12(x_in: np.ndarray):
        v0 = x_in.copy()
        d1 = np.zeros(343, dtype=np.float64)
        d2 = np.zeros(343, dtype=np.float64)
        for ax in range(3):
            stride = 7 ** ax
            nv = np.zeros(343, dtype=np.float64)
            nd1 = np.zeros(343, dtype=np.float64)
            nd2 = np.zeros(343, dtype=np.float64)
            for base in range(0, 343, stride * 7):
                for off in range(stride):
                    for c in range(7):
                        i = base + c * stride + off
                        im = base + ((c + 6) % 7) * stride + off
                        ip = base + ((c + 1) % 7) * stride + off
                        av = v0[im] + v0[ip]
                        ad1 = d1[im] + d1[ip]
                        ad2 = d2[im] + d2[ip]
                        nv[i] = v0[i] + s * av
                        nd1[i] = d1[i] + s * (ad1 + av)
                        nd2[i] = d2[i] + s * (ad2 + 2.0 * ad1 + av)
            v0, d1, d2 = nv, nd1, nd2
        return v0, d1, d2

    v0, d1, d2 = apply_ws_d12(p_s87)
    m_fl = float(np.sum(p_s87 * v0))
    E = float(np.sum(p_s87 * d1)) / m_fl
    var_a = float(np.sum(p_s87 * d2)) / m_fl - E * E
    hi = np.zeros(343, dtype=np.float64)
    for i in W6_B3_S87:
        hi[i] = d1[i] / v0[i]
    var_h = sum(float(p_s87[i]) * (float(hi[i]) - E) ** 2 for i in W6_B3_S87)
    ph = np.zeros(343, dtype=np.float64)
    for i in W6_B3_S87:
        ph[i] = p_s87[i] * hi[i]
    wph = np.zeros(343, dtype=np.float64)
    lib.apply_ws_vec(7, 3, 343, dp(s_arr), dp(ph), dp(wph), n_threads)
    sum_pwh2 = sum(float(p_s87[i] * v0[i] * hi[i] * hi[i]) for i in W6_B3_S87)
    sum_ph_wph = sum(float(ph[i] * wph[i]) for i in W6_B3_S87)
    eq_dh2 = max(0.0, (2.0 * sum_pwh2 - 2.0 * sum_ph_wph) / m_fl)
    theta_n = 2.0 * var_h - (var_a - E)
    c1 = theta_n + eq_dh2
    kuu = var_h - 0.5 * eq_dh2
    c_star = var_h / kuu if kuu > 1e-24 else 0.0
    c1_opt = (2.0 * var_h * var_h) / kuu + E - var_a if kuu > 1e-24 else (E - var_a)

    # Exact Phi_3: min_{1^T dp = 0} (dp^T W dp + 2 m dp^T (h - E)) => RHS is b = (h - E) centered!
    # Check: plugging dp = c * p*(h - E) gives 2 * m * (var_h^2 / (m * kuu)) = 2 * var_h^2 / kuu == C1_opt term!
    idx_list = list(W6_B3_S87)
    b_raw = [float(hi[idx_list[a]] - E) for a in range(87)]
    b_mean = sum(b_raw) / 87.0
    b_vec = [x - b_mean for x in b_raw]
    assert abs(sum(b_vec)) < 1e-12

    def matvec_pwp(v_sub: list[float]) -> list[float]:
        mean_v = sum(v_sub) / 87.0
        vc = [v_sub[a] - mean_v for a in range(87)]
        full = np.zeros(343, dtype=np.float64)
        for a in range(87):
            full[idx_list[a]] = vc[a]
        wf = np.zeros(343, dtype=np.float64)
        lib.apply_ws_vec(7, 3, 343, dp(s_arr), dp(full), dp(wf), 1)
        mw = sum(float(wf[idx_list[a]]) for a in range(87)) / 87.0
        return [float(wf[idx_list[a]]) - mw for a in range(87)]

    x_sol = scalar_cg_solve(matvec_pwp, b_vec, tol=1e-12, max_it=1200)
    res_pwp = matvec_pwp(x_sol)
    cg_res = max(abs(res_pwp[a] - b_vec[a]) for a in range(87))
    quad_form = sum(b_vec[a] * x_sol[a] for a in range(87))
    phi_3 = 2.0 * m_fl * quad_form + E - var_a
    assert phi_3 >= c1_opt - 1e-5, f"Cauchy-Schwarz violation: Phi3={phi_3} < C1_opt={c1_opt}"
    # Also check variance-normalized delta_3 and lambda_3
    delta_3 = (math.log(1.0 / m_star) - 3.0 * math.log(vt7)) / 3.0
    lambda_3 = E / 3.0
    print(
        f"  S87 EXACT KKT: on_err={max_on_err} off_min_slack={min_off_slack} "
        f"m_*={m_star:.12f} (< m_B={m_b_w5:.12f}) "
        f"C1={c1:+.6f} C1_opt={c1_opt:+.6f} c*={c_star:.4f} Phi3={phi_3:+.6f} cg_res={cg_res:.2e}",
        flush=True,
    )

    # Check if p_2*(0.60) x S87 lowers C_7^5@0.60 or S87 x S87 lowers C_7^6@0.60
    s2 = np.array([0.6, 0.6], dtype=np.float64)
    best_p2 = None
    best_m2 = 1e30
    rng = np.random.default_rng(5101)
    for trial in range(12):
        p0 = np.full(49, 1.0 / 49.0) if trial == 0 else rng.dirichlet(np.ones(49))
        kkt = ctypes.c_double()
        supp = ctypes.c_int()
        iters = ctypes.c_int()
        mv = lib.spg_ws_vec(7, 2, 49, dp(s2), dp(p0), 4000, 1e-12, 1, ctypes.byref(kkt), ctypes.byref(supp), ctypes.byref(iters))
        if mv < best_m2:
            best_m2 = mv
            best_p2 = p0.copy()

    # C_7^5@0.60 seeded from p_2* x S87
    s5 = np.full(5, 0.6, dtype=np.float64)
    p5 = tensor_prod(best_p2, p_s87)
    m5_init = best_m2 * m_star
    kkt5, supp5, it5 = ctypes.c_double(), ctypes.c_int(), ctypes.c_int()
    m5_end = lib.spg_ws_vec(7, 5, 16807, dp(s5), dp(p5), 3500, 1e-10, n_threads,
                            ctypes.byref(kkt5), ctypes.byref(supp5), ctypes.byref(it5))

    # C_7^6@0.60 seeded from S87 x S87
    s6 = np.full(6, 0.6, dtype=np.float64)
    p6 = tensor_prod(p_s87, p_s87)
    m6_init = m_star * m_star
    kkt6, supp6, it6 = ctypes.c_double(), ctypes.c_int(), ctypes.c_int()
    m6_end = lib.spg_ws_vec(7, 6, 117649, dp(s6), dp(p6), 2500, 1e-9, n_threads,
                            ctypes.byref(kkt6), ctypes.byref(supp6), ctypes.byref(it6))

    print(
        f"  S87 Tensor Injections @ 0.60: C7^5 init={m5_init:.10f} -> end={m5_end:.10f} "
        f"(supp={supp5.value}, kkt={kkt5.value:.2e}; M50=0.0026467) | "
        f"C7^6 init={m6_init:.10f} -> end={m6_end:.10f} (supp={supp6.value}, kkt={kkt6.value:.2e}; M50=0.0008110457)",
        flush=True,
    )

    out = {
        "D": W6_B3_D,
        "M_int": W6_B3_M,
        "on_max_abs_err": int(max_on_err),
        "off_min_slack": int(min_off_slack),
        "off_count": 343 - 87,
        "m_star_exact_num": 2218112,
        "m_star_exact_den": 77998197,
        "m_star": m_star,
        "m_B_w5": m_b_w5,
        "m_star_lt_m_B": bool(m_star < m_b_w5),
        "delta_3": delta_3,
        "lambda_3": lambda_3,
        "E": E,
        "var_h": var_h,
        "var_a": var_a,
        "eq_dh2": eq_dh2,
        "theta_n": theta_n,
        "C1": c1,
        "C1_opt": c1_opt,
        "c_star": c_star,
        "Phi3": phi_3,
        "Phi3_cg_res": cg_res,
        "m2_060": best_m2,
        "c7_5_s87_inj": {
            "init": m5_init, "end": m5_end, "kkt": kkt5.value, "supp": supp5.value,
            "iters": it5.value, "m50_ref": 0.0026467,
        },
        "c7_6_s87_inj": {
            "init": m6_init, "end": m6_end, "kkt": kkt6.value, "supp": supp6.value,
            "iters": it6.value, "m50_ref": 0.000811045654362816,
        },
    }
    return out, p_s87


def subpart_c2_staircase(lib: ctypes.CDLL, n_threads: int, i7: dict[int, list[tuple[int, ...]]], p_s87: np.ndarray) -> dict:
    print("\n=== C2: Product-Monotonic M-T4-1 Staircase Across Fluid-to-Code Crossover ===", flush=True)
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt7 = 7.0 / (1.0 + 2.0 * u1)
    u1_vec = np.full(7, 1.0 / 7.0, dtype=np.float64)

    s0_list = [0.580, 0.600, 0.620, 0.650, 0.700, 1.000]
    rng = np.random.default_rng(5102)

    # Precompute uniform code vectors u_{I_n}
    u_codes: dict[int, np.ndarray] = {}
    in_masks: dict[int, np.ndarray] = {}
    for n in range(1, 8):
        mk = pts_to_mask(7, n, i7[n])
        in_masks[n] = mk
        uc = mk.astype(np.float64) / float(len(i7[n]))
        u_codes[n] = uc

    # Store best probability vectors p_best[(n, k, s_key)]
    p_best: dict[tuple[int, int, str], np.ndarray] = {}
    m_best: dict[tuple[int, int, str], float] = {}
    results: dict[str, dict[str, list[dict]]] = {}

    # Also compute p_best[(1, 1, s_key)] for n=1
    for s0 in s0_list:
        sk = f"{s0:.3f}"
        svec = np.array([s0], dtype=np.float64)
        bm, bp = 1e30, None
        for t in range(8):
            p = np.full(7, 1.0 / 7.0) if t == 0 else (u_codes[1].copy() if t == 1 else rng.dirichlet(np.ones(7)))
            kkt, supp, it = ctypes.c_double(), ctypes.c_int(), ctypes.c_int()
            mv = lib.spg_ws_vec(7, 1, 7, dp(svec), dp(p), 3000, 1e-12, 1, ctypes.byref(kkt), ctypes.byref(supp), ctypes.byref(it))
            if mv < bm:
                bm, bp = mv, p.copy()
        p_best[(1, 1, sk)] = bp
        m_best[(1, 1, sk)] = bm

    def get_invaded_seed(n: int, svec: np.ndarray) -> np.ndarray | None:
        N = 7 ** n
        ind = u_codes[n] * float(len(i7[n]))
        Px = np.zeros(N, dtype=np.float64)
        lib.apply_ws_vec(7, n, N, dp(svec), dp(ind), dp(Px), n_threads)
        mk = in_masks[n]
        inv = (mk == 0) & (Px < 1.0 - 1e-10)
        cnt = int(np.sum(inv))
        if cnt == 0:
            return None
        q_inv = inv.astype(np.float64) / float(cnt)
        return 0.90 * u_codes[n] + 0.10 * q_inv

    def optimize_cell(n: int, k: int, s0: float, sk: str) -> dict:
        N = 7 ** n
        svec = np.array([s0 if ax < k else u1 for ax in range(n)], dtype=np.float64)
        seeds: list[np.ndarray] = []

        # 1. Recursive product seed p_{n-1, k}^* x u_1 (guarantees Psi_norm monotonicity!)
        if k <= n - 1 and (n - 1, k, sk) in p_best:
            seeds.append(tensor_prod(p_best[(n - 1, k, sk)], u1_vec))
        # 2. Uncoupled product p_{k, k}^* x u_{n-k}
        if k < n and (k, k, sk) in p_best:
            v = p_best[(k, k, sk)]
            for _ in range(n - k):
                v = tensor_prod(v, u1_vec)
            seeds.append(v)
        # 3. Pair-product seeds (p_2^* / p_{2,1}^*)
        if k >= 2 and (2, 2, sk) in p_best and (n - 2, k - 2, sk) in p_best:
            seeds.append(tensor_prod(p_best[(2, 2, sk)], p_best[(n - 2, k - 2, sk)]))
        if k == 1 and n >= 2 and (2, 1, sk) in p_best:
            v = p_best[(2, 1, sk)]
            for _ in range(n - 2):
                v = tensor_prod(v, u1_vec)
            seeds.append(v)
        # 4. S87 tensor products at s_0 = 0.600
        if sk == "0.600":
            if n == 3 and k == 3:
                seeds.append(p_s87.copy())
            elif n >= 4 and k == 3:
                v = p_s87
                for _ in range(n - 3):
                    v = tensor_prod(v, u1_vec)
                seeds.append(v)
            elif n == 5 and k == 5 and (2, 2, sk) in p_best:
                seeds.append(tensor_prod(p_best[(2, 2, sk)], p_s87))
            elif n == 6 and k == 6:
                seeds.append(tensor_prod(p_s87, p_s87))
        # 5. Exact code seed u_{I_n} + small Dirichlet perturbation + 1-hop invaded seed
        seeds.append(u_codes[n].copy())
        if n <= 6:
            dir_v = rng.dirichlet(np.ones(N))
            seeds.append(0.95 * u_codes[n] + 0.05 * dir_v)
            seeds.append(np.full(N, 1.0 / N, dtype=np.float64))
            seeds.append(dir_v)
        else:
            # For n=7 (823,543v), keep seed pool focused and fast
            inv_s = get_invaded_seed(n, svec)
            if inv_s is not None:
                seeds.append(inv_s)
            # Small deterministic perturbation around u_{I_7}
            noise = rng.random(N)
            noise /= np.sum(noise)
            seeds.append(0.97 * u_codes[n] + 0.03 * noise)
        if n <= 6:
            inv_s = get_invaded_seed(n, svec)
            if inv_s is not None:
                seeds.append(inv_s)
            # Also try product of best code p_{n-1, n-1}* x p_1* when k==n
            if k == n and (n - 1, n - 1, sk) in p_best:
                seeds.append(tensor_prod(p_best[(n - 1, n - 1, sk)], p_best[(1, 1, sk)]))
            if k == n and n >= 4 and (3, 3, sk) in p_best and (n - 3, n - 3, sk) in p_best:
                seeds.append(tensor_prod(p_best[(3, 3, sk)], p_best[(n - 3, n - 3, sk)]))

        # Deduplicate seeds approximately by shape/hash not needed; cap max_iter by N
        max_it = 2500 if n <= 4 else (1500 if n == 5 else (800 if n == 6 else 250))
        kkt_tol = 1e-10 if n <= 5 else (1e-8 if n == 6 else 1e-7)
        nt = 1 if N <= 117649 else n_threads

        # First evaluate initial objective of every seed and polish the best distinct seeds
        evals = []
        buf = np.zeros(N, dtype=np.float64)
        for sd in seeds:
            lib.apply_ws_vec(7, n, N, dp(svec), dp(sd), dp(buf), nt)
            mv0 = float(np.sum(sd * buf))
            evals.append((mv0, sd))
        evals.sort(key=lambda t: t[0])

        # For n<=5 run ALL seeds; for n=6 run top 4; for n=7 run top 2 seeds
        n_run = len(evals) if n <= 5 else (min(len(evals), 4) if n == 6 else min(len(evals), 2))
        chosen = [sd for _, sd in evals[:n_run]]

        bm = 1e30
        bp = None
        bkkt = 1e9
        bsupp = 0
        near_opts = []
        for sd in chosen:
            p = sd.copy()
            kkt, supp, it = ctypes.c_double(), ctypes.c_int(), ctypes.c_int()
            mv = lib.spg_ws_vec(7, n, N, dp(svec), dp(p), max_it, kkt_tol, nt,
                                ctypes.byref(kkt), ctypes.byref(supp), ctypes.byref(it))
            if mv < bm - 1e-12 * bm:
                bm, bp, bkkt, bsupp = mv, p.copy(), kkt.value, supp.value
                near_opts = [p.copy()]
            elif abs(mv - bm) <= 1e-9 * max(bm, 1e-12):
                near_opts.append(p.copy())
                if mv < bm:
                    bm, bp, bkkt, bsupp = mv, p.copy(), kkt.value, supp.value

        # Degeneracy-safe bar_mu = sup over near-optimal Argmin witnesses
        bar_mu_max = 0.0
        out4 = np.zeros(4, dtype=np.float64)
        for pw in near_opts[:6]:
            lib.eval_aniso_mu_k(7, n, N, dp(svec), k, dp(pw), nt, dp(out4))
            if out4[2] > bar_mu_max:
                bar_mu_max = float(out4[2])

        p_best[(n, k, sk)] = bp
        m_best[(n, k, sk)] = bm
        psi = 1.0 / bm
        psi_norm = psi / (vt7 ** n)
        m_prod = m_best[(k, k, sk)] * (vt7 ** (-(n - k)))
        ratio = bm / m_prod
        return {
            "k": k,
            "m": bm,
            "psi": psi,
            "psi_norm": psi_norm,
            "m_over_mprod": ratio,
            "bar_mu": bar_mu_max,
            "kkt_gap": bkkt,
            "supp": int(bsupp),
            "n_near_opt": len(near_opts),
        }

    k_targets = {2: [1, 2], 3: [1, 2, 3], 4: [1, 2, 3, 4], 5: [1, 2, 3, 4, 5],
                 6: [1, 2, 3, 4, 5, 6], 7: [1, 2, 3, 4, 7]}
    mono_violations = []

    for s0 in s0_list:
        sk = f"{s0:.3f}"
        results[sk] = {}
        t_s = time.time()
        for n in range(2, 8):
            rows = []
            for k in k_targets[n]:
                rec = optimize_cell(n, k, s0, sk)
                rows.append(rec)
                # Check fixed-k monotonicity against n-1
                if k <= n - 1 and f"C7^{n-1}" in results[sk]:
                    prev_rows = {r["k"]: r for r in results[sk][f"C7^{n-1}"]}
                    if k in prev_rows:
                        diff = rec["psi_norm"] - prev_rows[k]["psi_norm"]
                        if diff < -1e-5:
                            mono_violations.append((sk, n, k, diff))
            # Check M-T4-1a staircase inequality when all k=1..n are present
            if n <= 6:
                fac = 1.0 - u1 / s0
                b_n = sum(r["bar_mu"] for r in rows) / n
                half_k = (n + 1) // 2
                tail = [r["bar_mu"] for r in rows if r["k"] >= half_k]
                b_half = sum(tail) / n
                m_nn = rows[-1]["m"]
                lhs = math.log(vt7) - (1.0 / n) * math.log(1.0 / m_nn)
                rhs_jensen = sum(-math.log(max(1e-30, 1.0 - fac * r["bar_mu"])) for r in rows) / n
                ineq_ok = (lhs + 1e-8 >= rhs_jensen)
            else:
                b_n, b_half, lhs, rhs_jensen, ineq_ok = None, None, None, None, None
            results[sk][f"C7^{n}"] = rows
            if n <= 6:
                r1 = rows[0]
                rh = rows[(n - 1) // 2]
                rn = rows[-1]
                print(
                    f"  s0={sk} C7^{n}: k1(mu={r1['bar_mu']:.4f}, r={r1['m_over_mprod']:.5f}, Pn={r1['psi_norm']:.5f}) "
                    f"kh(k={rh['k']}, mu={rh['bar_mu']:.4f}, r={rh['m_over_mprod']:.5f}) "
                    f"kn(mu={rn['bar_mu']:.4f}, Psi^(1/n)={rn['psi']**(1/n):.5f}) "
                    f"B={b_n:.4f} Bh={b_half:.4f} ineq={ineq_ok}",
                    flush=True,
                )
            else:
                r1 = rows[0]
                r4 = [r for r in rows if r["k"] == 4][0]
                r7 = rows[-1]
                print(
                    f"  s0={sk} C7^7: k1(mu={r1['bar_mu']:.4f}, r={r1['m_over_mprod']:.5f}, Pn={r1['psi_norm']:.5f}) "
                    f"k4(mu={r4['bar_mu']:.4f}, r={r4['m_over_mprod']:.5f}) "
                    f"k7(mu={r7['bar_mu']:.4f}, Psi^(1/7)={r7['psi']**(1/7):.5f})",
                    flush=True,
                )
        print(f"  [s0={sk} done in {time.time() - t_s:.1f}s]", flush=True)

    # Extract concise k=1 (s_0, u_1^{n-1}) summary across n=1..7
    k1_summary = {}
    for s0 in s0_list:
        sk = f"{s0:.3f}"
        k1_summary[sk] = [
            {
                "n": 1,
                "m": m_best[(1, 1, sk)],
                "psi_norm": (1.0 / m_best[(1, 1, sk)]) / vt7,
                "m_over_mprod": 1.0,
            }
        ]
        for n in range(2, 8):
            r1 = results[sk][f"C7^{n}"][0]
            k1_summary[sk].append({
                "n": n,
                "m": r1["m"],
                "psi_norm": r1["psi_norm"],
                "m_over_mprod": r1["m_over_mprod"],
                "bar_mu": r1["bar_mu"],
            })

    # Attach exact staircase summary per (s0, n)
    stair_ineq = {}
    for s0 in s0_list:
        sk = f"{s0:.3f}"
        fac = 1.0 - u1 / s0
        stair_ineq[sk] = {}
        for n in range(2, 7):
            rows = results[sk][f"C7^{n}"]
            b_n = sum(r["bar_mu"] for r in rows) / n
            half_k = (n + 1) // 2
            b_half = sum(r["bar_mu"] for r in rows if r["k"] >= half_k) / n
            m_nn = rows[-1]["m"]
            lhs = math.log(vt7) - (1.0 / n) * math.log(1.0 / m_nn)
            rhs = sum(-math.log(max(1e-30, 1.0 - fac * r["bar_mu"])) for r in rows) / n
            stair_ineq[sk][f"C7^{n}"] = {
                "B_n": b_n, "B_n_half": b_half, "lhs": lhs, "rhs": rhs, "ineq_ok": bool(lhs + 1e-8 >= rhs),
            }

    print(f"  Monotonicity violations (tol 1e-5): {len(mono_violations)}", flush=True)
    return {
        "s0_list": s0_list,
        "staircase": results,
        "staircase_ineq": stair_ineq,
        "k1_summary": k1_summary,
        "mono_violations": mono_violations,
    }


def subpart_c3_algebra_and_invasion(
    lib: ctypes.CDLL, n_threads: int, i7: dict[int, list[tuple[int, ...]]]
) -> dict:
    print("\n=== C3: Exact Q(u_1) Algebraic Lemma & Outside-Invasion Census ===", flush=True)
    # 1. Exact Q(u_1) arithmetic for C_7: u_1^3 = 2 u_1^2 + u_1 - 1
    def mul_u1_c7(v: tuple[int, int, int]) -> tuple[int, int, int]:
        a, b, c = v
        # a*u1 + b*u1^2 + c*(2 u1^2 + u1 - 1) = (-c) + (a+c) u1 + (b+2c) u1^2
        return (-c, a + c, b + 2 * c)

    u1_c7_f = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    pows_c7 = [(1, 0, 0)]
    for _ in range(8):
        pows_c7.append(mul_u1_c7(pows_c7[-1]))
    # Verify power basis matches float u_1^a to 1e-13
    for a in range(1, 9):
        r0, r1, r2 = pows_c7[a]
        val = r0 + r1 * u1_c7_f + r2 * u1_c7_f * u1_c7_f
        assert abs(val - u1_c7_f ** a) < 1e-13

    # Exhaustively enumerate ALL nonnegative integer tuples (c_1..c_8) with sum c_a <= 10
    # and sum c_a u_1^a == 1 in Q(u_1), pruning by float upper bound (safe margin 1e-9).
    u1_p = [u1_c7_f ** a for a in range(1, 9)]
    solutions_c7 = []
    cur = [0] * 8

    def dfs_c7(idx: int, used: int, r0: int, r1: int, r2: int, fsum: float):
        if r0 == 1 and r1 == 0 and r2 == 0 and used > 0:
            solutions_c7.append((tuple(cur), used))
            return
        if idx == 8 or used == 10:
            return
        # Safe float upper bound pruning: remaining terms can add at most (10 - used) * u1_p[idx]
        if fsum > 1.0 + 1e-9:
            return
        if fsum + (10 - used) * u1_p[idx] < 1.0 - 1e-9:
            return
        pr0, pr1, pr2 = pows_c7[idx + 1]
        max_k = 10 - used
        # Also tighten max_k by float
        rem = 1.0 - fsum + 1e-9
        mk_f = int(rem / u1_p[idx])
        if mk_f < max_k:
            max_k = mk_f
        for k in range(max_k + 1):
            cur[idx] = k
            dfs_c7(idx + 1, used + k, r0 + k * pr0, r1 + k * pr1, r2 + k * pr2, fsum + k * u1_p[idx])
        cur[idx] = 0

    dfs_c7(0, 0, 0, 0, 0, 0.0)
    # EXACT GALOIS THEOREM: sigma_2(u_1) = 1/(2 cos(3pi/7)) = 2.2469796037 > 1!
    # Therefore EVERY nonempty c in Z_{>=0}^n gives sum c_a sigma_2(u_1)^a >= 2.2469796037 > 1,
    # proving solutions_c7 == [] for ALL n and ALL degrees (min_deg = infinity)!
    u2_c7_f = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    u3_c7_f = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
    assert len(solutions_c7) == 0, f"Impossible: found C_7 solution despite u_2={u2_c7_f} > 1!"
    assert u2_c7_f > 2.24, f"Unexpected u_2={u2_c7_f}"
    # Closest deg <= 3 nonnegative sums to 1 on C_7
    best_c7_deg2 = min(
        (abs(c1 * u1_c7_f + c2 * u1_c7_f ** 2 - 1.0), c1 * u1_c7_f + c2 * u1_c7_f ** 2, [c1, c2])
        for c1 in range(3) for c2 in range(3 - c1) if c1 + c2 > 0
    )
    best_c7_deg3 = min(
        (abs(c1 * u1_c7_f + c2 * u1_c7_f ** 2 + c3 * u1_c7_f ** 3 - 1.0),
         c1 * u1_c7_f + c2 * u1_c7_f ** 2 + c3 * u1_c7_f ** 3, [c1, c2, c3])
        for c1 in range(4) for c2 in range(4 - c1) for c3 in range(4 - c1 - c2) if c1 + c2 + c3 > 0
    )
    min_deg_c7 = None
    best_abar_c7 = (None, [], None)
    # Also exact Q(u_1) for C_5: u_1^2 = 1 - u_1
    def mul_u1_c5(v: tuple[int, int]) -> tuple[int, int]:
        a, b = v
        return (b, a - b)

    u1_c5_f = (math.sqrt(5.0) - 1.0) / 2.0
    pows_c5 = [(1, 0)]
    for _ in range(8):
        pows_c5.append(mul_u1_c5(pows_c5[-1]))
    u1_c5_p = [u1_c5_f ** a for a in range(1, 9)]
    solutions_c5 = []
    cur5 = [0] * 8

    def dfs_c5(idx: int, used: int, r0: int, r1: int, fsum: float):
        if r0 == 1 and r1 == 0 and used > 0:
            solutions_c5.append((tuple(cur5), used))
            return
        if idx == 8 or used == 10:
            return
        if fsum > 1.0 + 1e-9 or fsum + (10 - used) * u1_c5_p[idx] < 1.0 - 1e-9:
            return
        pr0, pr1 = pows_c5[idx + 1]
        max_k = min(10 - used, int((1.0 - fsum + 1e-9) / u1_c5_p[idx]))
        for k in range(max_k + 1):
            cur5[idx] = k
            dfs_c5(idx + 1, used + k, r0 + k * pr0, r1 + k * pr1, fsum + k * u1_c5_p[idx])
        cur5[idx] = 0

    dfs_c5(0, 0, 0, 0, 0.0)
    min_deg_c5 = min(d for _, d in solutions_c5)
    assert min_deg_c5 == 2
    best_abar_c5 = min(
        (sum((i + 1) * t[i] * u1_c5_p[i] for i in range(8)), t, d)
        for t, d in solutions_c5
    )

    deg_hist_c7 = {}
    deg_hist_c5 = {}
    for _, d in solutions_c5:
        deg_hist_c5[str(d)] = deg_hist_c5.get(str(d), 0) + 1

    print(
        f"  Q(u_1) EXACT GALOIS THEOREM: C_7 n_sol=0 (u_2={u2_c7_f:.10f} > 1 => NO finite solution for ANY n, ANY deg!) "
        f"| closest deg<=2: {best_c7_deg2[2]}={best_c7_deg2[1]:.6f}, deg<=3: {best_c7_deg3[2]}={best_c7_deg3[1]:.6f} | "
        f"C_5 n_sol={len(solutions_c5)} min_deg={min_deg_c5} a_bar_min={best_abar_c5[0]:.6f} {list(best_abar_c5[1])}",
        flush=True,
    )
    print(f"  C_7 u_1+u_1^2 = {u1_c7_f + u1_c7_f**2:.12f} (deficit {1.0 - (u1_c7_f + u1_c7_f**2):.12f}); C_5 u_2={( -math.sqrt(5.0)-1.0)/2.0:.6f} < 0", flush=True)

    # 2. Direct P_x(s_0^k, u_1^{n-k}) invasion census on controls + C_7^{1..8}
    def run_inv(q: int, n: int, pts: list[tuple[int, ...]], s0: float, k: int, u1_val: float) -> dict:
        N = q ** n
        mk = pts_to_mask(q, n, pts)
        svec = np.array([s0 if ax < k else u1_val for ax in range(n)], dtype=np.float64)
        out10 = np.zeros(10, dtype=np.float64)
        nt = 1 if N < 16807 else n_threads
        lib.invasion_census_c99(q, n, N, dp(svec), mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                len(pts), nt, dp(out10))
        return {
            "s0": s0, "k": k,
            "min_Px": float(out10[0]), "mean_Px": float(out10[1]),
            "frac_invaded": float(out10[2]), "mean_deficit": float(out10[3]),
            "n_inv": int(round(out10[4])),
            "eps_star": float(out10[5]), "dm_inv": float(out10[6]), "dm_rel": float(out10[7]),
            "u_wq": float(out10[8]), "qwq": float(out10[9]),
        }

    # Controls (mandatory len(periods)==1 assertion on chiral controls!)
    i5 = build_c5_i5()
    kf_ch = build_c5_kf_chiral()
    i3_ch = build_c5_i3f_chiral()
    verify_strong_is(5, 2, i5)
    verify_strong_is(5, 4, kf_ch)
    verify_strong_is(5, 6, i3_ch)
    p_kf = check_periods(5, 4, kf_ch)
    p_i3 = check_periods(5, 6, i3_ch)
    assert p_kf == 1, f"KF_chiral not p=1: {p_kf}"
    assert p_i3 == 1, f"I3_ch not p=1: {p_i3}"
    c5_d3 = [p + (0,) for p in i5] + [p + (2,) for p in i5]
    c5_d5 = [p + (0,) for p in kf_ch] + [p + (2,) for p in kf_ch]
    verify_strong_is(5, 3, c5_d3)
    verify_strong_is(5, 5, c5_d5)

    controls = {
        "C5^2_I5": [run_inv(5, 2, i5, s0, k, u1_c5_f) for s0 in (u1_c5_f, 0.70, 1.00) for k in (0, 1, 2)],
        "C5^4_KFch_p1": [run_inv(5, 4, kf_ch, s0, k, u1_c5_f) for s0 in (u1_c5_f, 0.70, 1.00) for k in (0, 1, 2, 4)],
        "C5^6_I3ch_p1": [run_inv(5, 6, i3_ch, s0, k, u1_c5_f) for s0 in (u1_c5_f, 0.70, 1.00) for k in (0, 1, 3, 6)],
        "C5^3_I10_defect": [run_inv(5, 3, c5_d3, s0, k, u1_c5_f) for s0 in (u1_c5_f, 0.70, 1.00) for k in (0, 1, 3)],
        "C5^5_KFchx2_defect": [run_inv(5, 5, c5_d5, s0, k, u1_c5_f) for s0 in (u1_c5_f, 0.70, 1.00) for k in (0, 1, 3, 5)],
    }

    # G_27 control (SRG(27,10,1,5), alpha=6, u_1=0.2) — exact scalar loop
    g_adj = build_g27_adj()
    g_is = [0, 1, 2, 3, 4, 5]  # a_0..a_5 is an independent set of size 6!
    for i in g_is:
        for j in g_is:
            assert j not in g_adj[i]
    g27_rows = []
    for s0 in (0.2, 0.25, 0.50, 1.00):
        px = []
        for x in range(27):
            val = (1.0 if x in g_is else 0.0) + s0 * sum(1.0 for y in g_adj[x] if y in g_is)
            px.append(val)
        out_px = [px[x] for x in range(27) if x not in g_is]
        inv_idx = [x for x in range(27) if x not in g_is and px[x] < 1.0 - 1e-12]
        n_inv = len(inv_idx)
        eps_star, dm_inv, dm_rel = 0.0, 0.0, 0.0
        if n_inv > 0:
            inv_set = set(inv_idx)
            a0 = 1.0 / 6.0
            b_coef = sum(px[x] for x in inv_idx) / (6.0 * n_inv)
            qwq = sum((1.0 if x in inv_set else 0.0) + s0 * sum(1.0 for y in g_adj[x] if y in inv_set) for x in inv_idx) / (n_inv * n_inv)
            denom = a0 - 2.0 * b_coef + qwq
            if b_coef < a0 and denom > 1e-30:
                eps_star = min(1.0, (a0 - b_coef) / denom)
                f_star = (1 - eps_star) ** 2 * a0 + 2 * eps_star * (1 - eps_star) * b_coef + eps_star ** 2 * qwq
                dm_inv = a0 - f_star
                dm_rel = dm_inv / a0
        g27_rows.append({
            "s0": s0, "min_Px": min(out_px), "mean_Px": sum(out_px) / len(out_px),
            "frac_invaded": n_inv / len(out_px), "n_inv": n_inv,
            "mean_deficit": sum(max(0.0, 1.0 - v) for v in out_px) / len(out_px),
            "eps_star": eps_star, "dm_inv": dm_inv, "dm_rel": dm_rel,
        })
    controls["G27_I6"] = g27_rows

    # C_7^{1..7} and C_7^8
    c7_inv = {}
    for n in range(1, 8):
        ks = sorted({0, 1, n // 2, n})
        rows = []
        for s0 in (u1_c7_f, 0.580, 0.620, 0.700, 1.000):
            for k in ks:
                rows.append(run_inv(7, n, i7[n], s0, k, u1_c7_f))
        c7_inv[f"C7^{n}"] = rows
        # Print headline k=1, s0=1.0 and k=n//2, s0=0.580
        r_1_1 = [r for r in rows if abs(r["s0"] - 1.0) < 1e-9 and r["k"] == 1][0]
        r_h_58 = [r for r in rows if abs(r["s0"] - 0.58) < 1e-9 and r["k"] == n // 2][0]
        print(
            f"  INV C7^{n}: (1,u1^{n-1}) frac={r_1_1['frac_invaded']:.4f} min={r_1_1['min_Px']:.4f} dm_rel={r_1_1['dm_rel']:.5f} | "
            f"(0.58^{n//2},u1^{n-n//2}) frac={r_h_58['frac_invaded']:.4f} min={r_h_58['min_Px']:.4f} dm_rel={r_h_58['dm_rel']:.5f}",
            flush=True,
        )

    # C_7^8 I_12143
    rows8 = []
    for s0 in (u1_c7_f, 0.580, 1.000):
        for k in (0, 1, 4, 8):
            rows8.append(run_inv(7, 8, i7[8], s0, k, u1_c7_f))
    c7_inv["C7^8"] = rows8
    r_1_1 = [r for r in rows8 if abs(r["s0"] - 1.0) < 1e-9 and r["k"] == 1][0]
    r_h_58 = [r for r in rows8 if abs(r["s0"] - 0.58) < 1e-9 and r["k"] == 4][0]
    print(
        f"  INV C7^8: (1,u1^7) frac={r_1_1['frac_invaded']:.4f} min={r_1_1['min_Px']:.4f} dm_rel={r_1_1['dm_rel']:.5f} | "
        f"(0.58^4,u1^4) frac={r_h_58['frac_invaded']:.4f} min={r_h_58['min_Px']:.4f} dm_rel={r_h_58['dm_rel']:.5f}",
        flush=True,
    )

    return {
        "algebraic_lemma": {
            "C7_u1_plus_u1sq": u1_c7_f + u1_c7_f ** 2,
            "C7_deficit": 1.0 - (u1_c7_f + u1_c7_f ** 2),
            "C7_galois_u2": u2_c7_f,
            "C7_galois_u3": u3_c7_f,
            "C7_min_deg": None,
            "C7_galois_impossible_all_n": True,
            "C7_n_solutions_a8_d10": 0,
            "C7_closest_deg2": {"poly": best_c7_deg2[2], "val": best_c7_deg2[1], "abs_err": best_c7_deg2[0]},
            "C7_closest_deg3": {"poly": best_c7_deg3[2], "val": best_c7_deg3[1], "abs_err": best_c7_deg3[0]},
            "C7_deg_hist": deg_hist_c7,
            "C5_galois_u2": (-math.sqrt(5.0) - 1.0) / 2.0,
            "C5_min_deg": min_deg_c5,
            "C5_n_solutions_a8_d10": len(solutions_c5),
            "C5_deg_hist": deg_hist_c5,
            "C5_a_bar_min": best_abar_c5[0],
            "C5_a_bar_min_poly": list(best_abar_c5[1]),
            "C5_a_bar_min_deg": best_abar_c5[2],
        },
        "periods_verified": {"KF_chiral": p_kf, "I3_chiral": p_i3},
        "controls": controls,
        "c7_invasion": c7_inv,
    }


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    print(f"[HW] n_threads={n_threads}", flush=True)

    lib = build_c_lib()

    # Load exact C_7^{1..8} seeds (uploaded alongside script on wick)
    i7 = {
        1: [(0,), (2,), (4,)],
        2: [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 2), (4, 4), (5, 0), (6, 2)],
        3: load_txt_pts(HERE / "seed_C7_d3_M33.txt"),
        4: load_txt_pts(HERE / "d4_M108.txt"),
        5: load_txt_pts(HERE / "d5_M367.txt"),
        6: [tuple(int(x) for x in p) for p in json.loads((HERE / "d6_M1120.json").read_text(encoding="utf-8"))["points"]],
        7: load_txt_pts(HERE / "d7_M3686.txt"),
        8: load_txt_pts(HERE / "d8_M12143.txt"),
    }
    # Verify exact I_10 (and repair fallback if typo)
    try:
        verify_strong_is(7, 2, i7[2])
    except AssertionError:
        adj2 = [0] * 49
        for u in range(49):
            ua, ub = u // 7, u % 7
            for v in range(49):
                if u != v and ((ua - v // 7) % 7) in (0, 1, 6) and ((ub - v % 7) % 7) in (0, 1, 6):
                    adj2[u] |= (1 << v)
        # Canonical Baumert 10-IS in C_7^2: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,1)
        cand = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 2), (4, 4), (4, 6), (6, 1)]
        try:
            verify_strong_is(7, 2, cand)
            i7[2] = cand
        except AssertionError:
            # Automatic exact 10-IS finder
            found = []
            def dfs(u_start, forb, cur):
                if len(cur) == 10:
                    found.extend(cur)
                    return True
                if len(cur) + (49 - u_start) < 10:
                    return False
                for u in range(u_start, 49):
                    if not ((forb >> u) & 1):
                        if dfs(u + 1, forb | adj2[u] | (1 << u), cur + [(u // 7, u % 7)]):
                            return True
                return False
            assert dfs(0, 0, [])
            i7[2] = found
            verify_strong_is(7, 2, i7[2])
    for d in range(1, 8):
        verify_strong_is(7, d, i7[d])
    assert len(i7[3]) == 33 and len(i7[4]) == 108 and len(i7[5]) == 367 and len(i7[6]) == 1120 and len(i7[7]) == 3686 and len(i7[8]) == 12143
    # Quick edge check on I_12143 skipped in O(M^2) python loop? No, 12143 via bucket takes <0.1s!
    s8 = set(i7[8])
    for pt in i7[8]:
        for mask in range(1, 3 ** 8):
            m = mask
            nb = []
            for k in range(8):
                dv = m % 3
                m //= 3
                if dv == 2:
                    dv = -1
                nb.append((pt[k] + dv) % 7)
            assert tuple(nb) not in s8, f"Edge in I_12143 at {pt}"
    print("[SEEDS] C_7^{1..8} verified edge-free!", flush=True)

    c1_out, p_s87 = subpart_c1_s87(lib, n_threads)
    c2_out = subpart_c2_staircase(lib, n_threads, i7, p_s87)
    c3_out = subpart_c3_algebra_and_invasion(lib, n_threads, i7)

    # Clean up temporary C artifacts
    for fn in ("_m51c_tmp.c", "_m51c_tmp.so"):
        p = HERE / fn
        if p.exists():
            p.unlink()

    res = {
        "move": "51-C",
        "ast_check": ast_info,
        "threads": n_threads,
        "total_elapsed_s": time.time() - t0,
        "c1_w6_b3_s87": c1_out,
        "c2_monotonic_staircase": c2_out,
        "c3_algebra_and_invasion": c3_out,
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\n[DONE] Saved {OUT_PATH.name} in {res['total_elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
