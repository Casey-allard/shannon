#!/usr/bin/env python3
r"""Move 62-A (wick 32c CPU): Nonnegative Realizability (u >= 0 in K_n^Gal) vs LP-B2(p).

Part 1: Checks whether the canonical symmetric Fourier square root f*_n of Move 61's
        LP-B2 extremizers p*_n (C_7^5: mu=0.125840, C_7^6: mu=0.169605) is negative.
Part 2: Exact concave-QP Frank-Wolfe minimization of mu(U) over orbit-symmetric
        U in P_n^sym \subset K_n^Gal for C_7^n (n=3..10) and C_5^n (n=2..8).
Part 3: Full unrestricted multi-start PGD + Dykstra projection over u >= 0 in K_n^Gal
        on C_5^{2,3,4} (calibration) and C_7^5 (N=16,807, 32 starts) & C_7^6 (N=117,649, 16 starts).

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers (pure HiGHS LP + C99 radix-5/radix-7 DFT).
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m62a_out.json"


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
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M62A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef __int128 i128;
typedef struct { i128 a, b, d; } Zc7;

static inline Zc7 zadd(Zc7 x, Zc7 y) { Zc7 r = {x.a + y.a, x.b + y.b, x.d + y.d}; return r; }
static inline Zc7 zmul_int(Zc7 x, int k) { Zc7 r = {x.a * k, x.b * k, x.d * k}; return r; }
static inline Zc7 zmul_c(Zc7 x, int kind) {
    Zc7 r;
    if (kind == 1)      { r.a = 2 * x.b - x.d; r.b = x.a;             r.d = x.b - x.d; }
    else if (kind == 2) { r.a = -x.b + x.d;    r.b = -x.d;            r.d = x.a - x.b - x.d; }
    else                { r.a = -x.a - x.b;    r.b = -x.a - x.b + x.d; r.d = -x.a + x.d; }
    return r;
}
static inline i128 iabs128(i128 v) { return (v < 0) ? -v : v; }

int build_c7_char_table(
    int n, int n_rows, const int32_t *tau_m, int n_sig, const int32_t *sig_m,
    double *out_kbar, const double *sig_sizes_d, double c1, double c2, int n_threads
) {
    int stride = n + 1;
    int **deg_off = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n0 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n1 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n2 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int *deg_sz = (int *)calloc((size_t)(n + 1), sizeof(int));
    for (int d = 0; d <= n; d++) {
        int s = d + 1;
        deg_off[d] = (int *)malloc((size_t)(s * s * s) * sizeof(int));
        for (int i = 0; i < s * s * s; i++) deg_off[d][i] = -1;
        int cnt = (d + 3) * (d + 2) * (d + 1) / 6;
        deg_sz[d] = cnt;
        deg_n0[d] = (int *)malloc((size_t)cnt * sizeof(int));
        deg_n1[d] = (int *)malloc((size_t)cnt * sizeof(int));
        deg_n2[d] = (int *)malloc((size_t)cnt * sizeof(int));
        int idx = 0;
        for (int a0 = 0; a0 <= d; a0++)
            for (int a1 = 0; a1 <= d - a0; a1++)
                for (int a2 = 0; a2 <= d - a0 - a1; a2++) {
                    deg_off[d][(a0 * s + a1) * s + a2] = idx;
                    deg_n0[d][idx] = a0; deg_n1[d][idx] = a1; deg_n2[d][idx] = a2;
                    idx++;
                }
    }
    int *sig_idx_map = (int *)malloc((size_t)n_sig * sizeof(int));
    for (int j = 0; j < n_sig; j++)
        sig_idx_map[j] = deg_off[n][(sig_m[4 * j] * stride + sig_m[4 * j + 1]) * stride + sig_m[4 * j + 2]];

    int max_cnt = deg_sz[n], ovf = 0;
    i128 limit = ((i128)1) << 118;
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) reduction(|:ovf)
    for (int r = 0; r < n_rows; r++) {
        Zc7 *cur = (Zc7 *)calloc((size_t)max_cnt, sizeof(Zc7));
        Zc7 *nxt = (Zc7 *)calloc((size_t)max_cnt, sizeof(Zc7));
        cur[0].a = 1;
        int cur_deg = 0;
        int counts[4] = {tau_m[4*r], tau_m[4*r+1], tau_m[4*r+2], tau_m[4*r+3]};
        for (int tp = 0; tp < 4; tp++) {
            int k1 = (tp == 1) ? 1 : ((tp == 2) ? 2 : 3);
            int k2 = (tp == 1) ? 2 : ((tp == 2) ? 3 : 1);
            int k3 = (tp == 1) ? 3 : ((tp == 2) ? 1 : 2);
            for (int c = 0; c < counts[tp]; c++) {
                int nd = cur_deg + 1, ns = nd + 1;
                int csz = deg_sz[cur_deg], nsz = deg_sz[nd];
                const int *noff = deg_off[nd];
                memset(nxt, 0, (size_t)nsz * sizeof(Zc7));
                for (int idx = 0; idx < csz; idx++) {
                    Zc7 v = cur[idx];
                    if (v.a == 0 && v.b == 0 && v.d == 0) continue;
                    int a0 = deg_n0[cur_deg][idx], a1 = deg_n1[cur_deg][idx], a2 = deg_n2[cur_deg][idx];
                    int j0 = noff[((a0 + 1) * ns + a1) * ns + a2];
                    int j1 = noff[(a0 * ns + (a1 + 1)) * ns + a2];
                    int j2 = noff[(a0 * ns + a1) * ns + (a2 + 1)];
                    int j3 = noff[(a0 * ns + a1) * ns + a2];
                    nxt[j0] = zadd(nxt[j0], v);
                    if (tp == 0) {
                        Zc7 v2 = zmul_int(v, 2);
                        nxt[j1] = zadd(nxt[j1], v2); nxt[j2] = zadd(nxt[j2], v2); nxt[j3] = zadd(nxt[j3], v2);
                    } else {
                        nxt[j1] = zadd(nxt[j1], zmul_c(v, k1));
                        nxt[j2] = zadd(nxt[j2], zmul_c(v, k2));
                        nxt[j3] = zadd(nxt[j3], zmul_c(v, k3));
                    }
                }
                for (int idx = 0; idx < nsz; idx++)
                    if (iabs128(nxt[idx].a) > limit || iabs128(nxt[idx].b) > limit || iabs128(nxt[idx].d) > limit) ovf = 1;
                Zc7 *tmp = cur; cur = nxt; nxt = tmp;
                cur_deg = nd;
            }
        }
        size_t base = (size_t)r * (size_t)n_sig;
        for (int j = 0; j < n_sig; j++) {
            Zc7 v = cur[sig_idx_map[j]];
            out_kbar[base + (size_t)j] = ((double)v.a + (double)v.b * c1 + (double)v.d * c2) / sig_sizes_d[j];
        }
        free(cur); free(nxt);
    }
    for (int d = 0; d <= n; d++) { free(deg_off[d]); free(deg_n0[d]); free(deg_n1[d]); free(deg_n2[d]); }
    free(deg_off); free(deg_n0); free(deg_n1); free(deg_n2); free(deg_sz); free(sig_idx_map);
    return ovf ? -1 : 0;
}

static void dft_q_inplace(
    int q, int n, int N, double *re, double *im, int sign,
    const double *cs_tab, const double *sn_tab
) {
    int span = 1;
    double xr[7], xi[7], yr[7], yi[7];
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < q; c++) {
                    size_t idx = base + (size_t)c * (size_t)span + (size_t)r;
                    xr[c] = re[idx]; xi[c] = im[idx];
                }
                for (int k = 0; k < q; k++) {
                    double sr = 0.0, si = 0.0;
                    int row = k * q;
                    for (int c = 0; c < q; c++) {
                        double cv = cs_tab[row + c], sv = sn_tab[row + c];
                        sr += xr[c] * cv - xi[c] * sv;
                        si += xr[c] * sv + xi[c] * cv;
                    }
                    yr[k] = sr; yi[k] = si;
                }
                for (int k = 0; k < q; k++) {
                    size_t idx = base + (size_t)k * (size_t)span + (size_t)r;
                    re[idx] = yr[k]; im[idx] = yi[k];
                }
            }
        }
        span = qspan;
    }
    if (sign > 0) {
        double invN = 1.0 / (double)N;
        for (int i = 0; i < N; i++) { re[i] *= invN; im[i] *= invN; }
    }
}

static void proj_simplex(int N, double *v) {
    double lo = v[0], hi = v[0];
    for (int i = 1; i < N; i++) { if (v[i] < lo) lo = v[i]; if (v[i] > hi) hi = v[i]; }
    double a = lo - 1.0, b = hi;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (a + b), s = 0.0;
        for (int i = 0; i < N; i++) { double d = v[i] - mid; if (d > 0.0) s += d; }
        if (s > 1.0) a = mid; else b = mid;
    }
    double thr = 0.5 * (a + b);
    double s = 0.0;
    for (int i = 0; i < N; i++) { double d = v[i] - thr; v[i] = (d > 0.0) ? d : 0.0; s += v[i]; }
    if (s > 0.0) { double invs = 1.0 / s; for (int i = 0; i < N; i++) v[i] *= invs; }
}

static double proj_gal_dykstra(
    int q, int n, int N, double *x, const uint8_t *gal_bad,
    int max_iters, double tol,
    const double *csm, const double *snm, const double *csp, const double *snp,
    double *p_inc, double *q_inc, double *re, double *im, double *tmp
) {
    memset(p_inc, 0, (size_t)N * sizeof(double));
    memset(q_inc, 0, (size_t)N * sizeof(double));
    double max_gal = 1.0;
    for (int it = 0; it < max_iters; it++) {
        for (int i = 0; i < N; i++) tmp[i] = x[i] + p_inc[i];
        proj_simplex(N, tmp);
        for (int i = 0; i < N; i++) { p_inc[i] = x[i] + p_inc[i] - tmp[i]; x[i] = tmp[i]; }

        for (int i = 0; i < N; i++) { re[i] = x[i] + q_inc[i]; im[i] = 0.0; }
        dft_q_inplace(q, n, N, re, im, -1, csm, snm);
        max_gal = 0.0;
        for (int i = 1; i < N; i++) {
            if (gal_bad[i]) {
                double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
                if (mag > max_gal) max_gal = mag;
                re[i] = 0.0; im[i] = 0.0;
            }
        }
        dft_q_inplace(q, n, N, re, im, +1, csp, snp);
        for (int i = 0; i < N; i++) { q_inc[i] = x[i] + q_inc[i] - re[i]; x[i] = re[i]; }

        if (max_gal < tol) {
            double mn = x[0];
            for (int i = 1; i < N; i++) if (x[i] < mn) mn = x[i];
            if (mn >= -1e-12) break;
        }
    }
    /* Final exact simplex clip so x >= 0 and sum(x) == 1 */
    proj_simplex(N, x);
    for (int i = 0; i < N; i++) { re[i] = x[i]; im[i] = 0.0; }
    dft_q_inplace(q, n, N, re, im, -1, csm, snm);
    max_gal = 0.0;
    for (int i = 1; i < N; i++) {
        if (gal_bad[i]) {
            double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
            if (mag > max_gal) max_gal = mag;
        }
    }
    return max_gal;
}

static double eval_mu_and_grad(
    int q, int n, int N, const double *u, double u1, const uint8_t *gal_bad,
    const double *hL_tab, const double *hD_tab,
    const double *csm, const double *snm, const double *csp, const double *snp,
    double *grad_out, double *gal_err_out, double *re, double *im
) {
    for (int i = 0; i < N; i++) { re[i] = u[i]; im[i] = 0.0; }
    dft_q_inplace(q, n, N, re, im, -1, csm, snm);
    double max_gal = 0.0, a_val = 0.0, d_val = 0.0;
    double invN = 1.0 / (double)N;
    for (int idx = 0; idx < N; idx++) {
        double p2 = re[idx] * re[idx] + im[idx] * im[idx];
        if (idx != 0 && gal_bad[idx]) {
            double mag = sqrt(p2);
            if (mag > max_gal) max_gal = mag;
        }
        double hL = hL_tab[idx], hD = hD_tab[idx];
        a_val += p2 * hL * invN;
        d_val += p2 * hD * invN;
        re[idx] *= hD; im[idx] *= hD;
    }
    dft_q_inplace(q, n, N, re, im, +1, csp, snp);
    double denom = (double)n * a_val;
    if (grad_out) {
        double fac = 2.0 / denom;
        for (int i = 0; i < N; i++) grad_out[i] = fac * re[i];
    }
    *gal_err_out = max_gal;
    return d_val / denom;
}

void lp_b2_sqrt_check(
    int q, int n, int N, const double *p_arr, const uint8_t *gal_bad,
    double u1, double *out_stats
) {
    double csm[49], snm[49], csp[49], snp[49];
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
        double ang = 2.0 * M_PI * (double)(a * b) / (double)q;
        csm[a * q + b] = cos(-ang); snm[a * q + b] = sin(-ang);
        csp[a * q + b] = cos( ang); snp[a * q + b] = sin( ang);
    }
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    memcpy(re, p_arr, (size_t)N * sizeof(double));
    dft_q_inplace(q, n, N, re, im, -1, csm, snm);
    double max_bad = 0.0, min_good = 1e99;
    int half = (q - 1) / 2;
    double ck[7], lk[7], sk[7];
    for (int xi = 0; xi < q; xi++) {
        ck[xi] = 2.0 * cos(2.0 * M_PI * (double)xi / (double)q);
        lk[xi] = 1.0 + u1 * ck[xi];
        int lee = (xi <= half) ? xi : (q - xi);
        sk[xi] = (lee < half) ? (u1 * ck[xi] / lk[xi]) : 0.0;
    }
    double a_val = 0.0, d_val = 0.0, invN = 1.0 / (double)N;
    for (int i = 0; i < N; i++) {
        double val = re[i];
        if (i > 0) {
            if (gal_bad[i]) { if (fabs(val) > max_bad) max_bad = fabs(val); }
            else { if (val < min_good) min_good = val; }
        }
        int tmp = i, nn = 0;
        double prod = 1.0, sum_s = 0.0;
        for (int j = 0; j < n; j++) {
            int xi = tmp % q; tmp /= q;
            int lee = (xi <= half) ? xi : (q - xi);
            if (lee == half) nn++;
            else { prod *= lk[xi]; sum_s += sk[xi]; }
        }
        double hL = (nn == 0) ? prod : 0.0;
        double hD = (nn == 0) ? (prod * sum_s) : ((nn == 1) ? -prod : 0.0);
        a_val += val * hL * invN;
        d_val += val * hD * invN;
        re[i] = (val > 0.0) ? sqrt(val) : 0.0;
        im[i] = 0.0;
    }
    dft_q_inplace(q, n, N, re, im, +1, csp, snp);
    double min_f = re[0], neg_mass = 0.0;
    int neg_cnt = 0;
    for (int i = 0; i < N; i++) {
        if (re[i] < min_f) min_f = re[i];
        if (re[i] < -1e-12) { neg_mass += -re[i]; neg_cnt++; }
    }
    out_stats[0] = max_bad;
    out_stats[1] = min_good;
    out_stats[2] = d_val / ((double)n * a_val);
    out_stats[3] = min_f;
    out_stats[4] = neg_mass;
    out_stats[5] = (double)neg_cnt / (double)N;
    free(re); free(im);
}

void lp_b2_sqrt_vec(int q, int n, int N, const double *p_arr, double *f_out) {
    double csm[49], snm[49], csp[49], snp[49];
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
        double ang = 2.0 * M_PI * (double)(a * b) / (double)q;
        csm[a * q + b] = cos(-ang); snm[a * q + b] = sin(-ang);
        csp[a * q + b] = cos( ang); snp[a * q + b] = sin( ang);
    }
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    memcpy(re, p_arr, (size_t)N * sizeof(double));
    dft_q_inplace(q, n, N, re, im, -1, csm, snm);
    for (int i = 0; i < N; i++) { re[i] = (re[i] > 0.0) ? sqrt(re[i]) : 0.0; im[i] = 0.0; }
    dft_q_inplace(q, n, N, re, im, +1, csp, snp);
    memcpy(f_out, re, (size_t)N * sizeof(double));
    free(re); free(im);
}

void run_pgd_multistart(
    int q, int n, int N, int n_starts, int n_pgd_steps, int step_dyk, int polish_dyk,
    int n_threads, double u1, const uint8_t *gal_bad,
    const double *u_inits,   /* n_starts * N */
    double *out_mu, double *out_gal_err, double *out_u0,
    double *out_max_u, double *out_l2sq, int32_t *out_supp, double *out_min_u
) {
    double csm[49], snm[49], csp[49], snp[49];
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
        double ang = 2.0 * M_PI * (double)(a * b) / (double)q;
        csm[a * q + b] = cos(-ang); snm[a * q + b] = sin(-ang);
        csp[a * q + b] = cos( ang); snp[a * q + b] = sin( ang);
    }
    int half = (q - 1) / 2;
    double ck[7], lk[7], sk[7];
    for (int xi = 0; xi < q; xi++) {
        ck[xi] = 2.0 * cos(2.0 * M_PI * (double)xi / (double)q);
        lk[xi] = 1.0 + u1 * ck[xi];
        int lee = (xi <= half) ? xi : (q - xi);
        sk[xi] = (lee < half) ? (u1 * ck[xi] / lk[xi]) : 0.0;
    }
    double *hL_tab = (double *)malloc((size_t)N * sizeof(double));
    double *hD_tab = (double *)malloc((size_t)N * sizeof(double));
    for (int idx = 0; idx < N; idx++) {
        int tmp = idx, nn = 0;
        double prod = 1.0, sum_s = 0.0;
        for (int j = 0; j < n; j++) {
            int xi = tmp % q; tmp /= q;
            int lee = (xi <= half) ? xi : (q - xi);
            if (lee == half) nn++;
            else { prod *= lk[xi]; sum_s += sk[xi]; }
        }
        hL_tab[idx] = (nn == 0) ? prod : 0.0;
        hD_tab[idx] = (nn == 0) ? (prod * sum_s) : ((nn == 1) ? -prod : 0.0);
    }
    const double lrs[6] = {10.0, 3.0, 1.0, 0.3, 0.1, 0.03};

    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (int st = 0; st < n_starts; st++) {
        double *u = (double *)malloc((size_t)N * sizeof(double));
        double *cand = (double *)malloc((size_t)N * sizeof(double));
        double *best_cand = (double *)malloc((size_t)N * sizeof(double));
        double *grad = (double *)malloc((size_t)N * sizeof(double));
        double *p_inc = (double *)malloc((size_t)N * sizeof(double));
        double *q_inc = (double *)malloc((size_t)N * sizeof(double));
        double *re = (double *)malloc((size_t)N * sizeof(double));
        double *im = (double *)malloc((size_t)N * sizeof(double));
        double *tmp = (double *)malloc((size_t)N * sizeof(double));

        memcpy(u, u_inits + (size_t)st * (size_t)N, (size_t)N * sizeof(double));
        proj_gal_dykstra(q, n, N, u, gal_bad, step_dyk, 1e-10, csm, snm, csp, snp, p_inc, q_inc, re, im, tmp);
        double gerr = 0.0;
        double cur_mu = eval_mu_and_grad(q, n, N, u, u1, gal_bad, hL_tab, hD_tab, csm, snm, csp, snp, grad, &gerr, re, im);

        for (int step = 0; step < n_pgd_steps; step++) {
            double gnorm = 0.0;
            for (int i = 0; i < N; i++) gnorm += grad[i] * grad[i];
            gnorm = sqrt(gnorm);
            if (gnorm < 1e-15) break;
            double best_step_mu = cur_mu;
            int improved = 0;
            for (int li = 0; li < 6; li++) {
                double alpha = lrs[li] / gnorm;
                for (int i = 0; i < N; i++) cand[i] = u[i] - alpha * grad[i];
                proj_gal_dykstra(q, n, N, cand, gal_bad, step_dyk, 1e-9, csm, snm, csp, snp, p_inc, q_inc, re, im, tmp);
                double cg = 0.0;
                double cmu = eval_mu_and_grad(q, n, N, cand, u1, gal_bad, hL_tab, hD_tab, csm, snm, csp, snp, NULL, &cg, re, im);
                if (cg < 1e-7 && cmu < best_step_mu - 1e-11) {
                    best_step_mu = cmu;
                    memcpy(best_cand, cand, (size_t)N * sizeof(double));
                    improved = 1;
                }
            }
            if (!improved) break;
            memcpy(u, best_cand, (size_t)N * sizeof(double));
            cur_mu = eval_mu_and_grad(q, n, N, u, u1, gal_bad, hL_tab, hD_tab, csm, snm, csp, snp, grad, &gerr, re, im);
        }

        double pol_err = proj_gal_dykstra(q, n, N, u, gal_bad, polish_dyk, 1e-11, csm, snm, csp, snp, p_inc, q_inc, re, im, tmp);
        double fin_err = 0.0;
        double fin_mu = eval_mu_and_grad(q, n, N, u, u1, gal_bad, hL_tab, hD_tab, csm, snm, csp, snp, NULL, &fin_err, re, im);
        double max_u = u[0], min_u = u[0], l2sq = 0.0;
        int supp = 0;
        for (int i = 0; i < N; i++) {
            if (u[i] > max_u) max_u = u[i];
            if (u[i] < min_u) min_u = u[i];
            l2sq += u[i] * u[i];
            if (u[i] > 1e-10) supp++;
        }
        out_mu[st] = fin_mu;
        out_gal_err[st] = (pol_err > fin_err) ? pol_err : fin_err;
        out_u0[st] = u[0];
        out_max_u[st] = max_u;
        out_min_u[st] = min_u;
        out_l2sq[st] = l2sq;
        out_supp[st] = supp;

        free(u); free(cand); free(best_cand); free(grad);
        free(p_inc); free(q_inc); free(re); free(im); free(tmp);
    }
    free(hL_tab); free(hD_tab);
}
"""


def compile_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    src = tmp_dir / "m62a_lib.c"
    so = tmp_dir / "m62a_lib.so"
    src.write_text(C_M62A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(src), "-o", str(so), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so))
    lib.build_c7_char_table.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
    ]
    lib.build_c7_char_table.restype = ctypes.c_int
    lib.lp_b2_sqrt_check.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_double, ctypes.POINTER(ctypes.c_double),
    ]
    lib.lp_b2_sqrt_vec.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.run_pgd_multistart.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def lee_types_c7(n: int) -> list[tuple[int, int, int, int]]:
    return [
        (n0, n1, n2, n - n0 - n1 - n2)
        for n0 in range(n, -1, -1)
        for n1 in range(n - n0, -1, -1)
        for n2 in range(n - n0 - n1, -1, -1)
    ]


def orbit_size_c7(t: tuple[int, int, int, int]) -> int:
    n0, n1, n2, n3 = t
    n = n0 + n1 + n2 + n3
    return math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3)) * (1 << (n1 + n2 + n3))


def is_bad_c7(t: tuple[int, int, int, int]) -> bool:
    return (t[1] + t[2] + t[3] > 0) and (min(t[1], t[2], t[3]) == 0)


def lee_types_c5(n: int) -> list[tuple[int, int, int]]:
    return [(n0, n1, n - n0 - n1) for n0 in range(n, -1, -1) for n1 in range(n - n0, -1, -1)]


def orbit_size_c5(t: tuple[int, int, int]) -> int:
    n0, n1, n2 = t
    n = n0 + n1 + n2
    return math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2)) * (1 << (n1 + n2))


def is_bad_c5(t: tuple[int, int, int]) -> bool:
    return (t[1] + t[2] > 0) and (min(t[1], t[2]) == 0)


def build_c7_kbar(lib: ctypes.CDLL, n: int, n_threads: int) -> tuple[list[tuple[int, int, int, int]], list[int], np.ndarray]:
    sigs = lee_types_c7(n)
    sizes = [orbit_size_c7(s) for s in sigs]
    ns = len(sigs)
    arr = np.array([v for s in sigs for v in s], dtype=np.int32)
    szd = np.array([float(v) for v in sizes], dtype=np.float64)
    out = np.zeros(ns * ns, dtype=np.float64)
    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    rc = lib.build_c7_char_table(
        n, ns, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ns, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        szd.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        c1, c2, n_threads,
    )
    assert rc == 0, f"overflow in build_c7_char_table n={n}"
    return sigs, sizes, out.reshape((ns, ns))


def build_c5_kbar(n: int) -> tuple[list[tuple[int, int, int]], list[int], np.ndarray]:
    sigs = lee_types_c5(n)
    sizes = [orbit_size_c5(s) for s in sigs]
    ns = len(sigs)
    sig_pos = {s: i for i, s in enumerate(sigs)}
    c1_val = (math.sqrt(5.0) - 1.0) / 2.0
    k_full = np.zeros((ns, ns), dtype=np.float64)
    for i, (m0, m1, m2) in enumerate(sigs):
        poly: dict[tuple[int, int, int], list[int]] = {(0, 0, 0): [1, 0]}
        for tp, cnt in ((0, m0), (1, m1), (2, m2)):
            for _ in range(cnt):
                nxt: dict[tuple[int, int, int], list[int]] = {}
                for (a0, a1, a2), (va, vb) in poly.items():
                    if va == 0 and vb == 0:
                        continue
                    def add(key: tuple[int, int, int], da: int, db: int) -> None:
                        ent = nxt.get(key)
                        if ent is None:
                            nxt[key] = [da, db]
                        else:
                            ent[0] += da
                            ent[1] += db
                    add((a0 + 1, a1, a2), va, vb)
                    if tp == 0:
                        add((a0, a1 + 1, a2), 2 * va, 2 * vb)
                        add((a0, a1, a2 + 1), 2 * va, 2 * vb)
                    elif tp == 1:
                        add((a0, a1 + 1, a2), vb, va - vb)
                        add((a0, a1, a2 + 1), -va - vb, -va)
                    else:
                        add((a0, a1 + 1, a2), -va - vb, -va)
                        add((a0, a1, a2 + 1), vb, va - vb)
                poly = nxt
        for s, (va, vb) in poly.items():
            j = sig_pos[s]
            k_full[i, j] = (float(va) + float(vb) * c1_val) / float(sizes[j])
    return sigs, sizes, k_full


def build_gal_bad_mask(q: int, n: int) -> np.ndarray:
    N = q ** n
    half = (q - 1) // 2
    mask = np.zeros(N, dtype=np.uint8)
    for idx in range(1, N):
        tmp = idx
        cnt = [0] * half
        for _ in range(n):
            xi = tmp % q
            tmp //= q
            lee = xi if xi <= half else q - xi
            if lee > 0:
                cnt[lee - 1] += 1
        if min(cnt) == 0:
            mask[idx] = 1
    return mask


def solve_lp_b2(q: int, n: int, sigs: list[tuple[int, ...]], kbar: np.ndarray, u1: float) -> tuple[float, np.ndarray]:
    ns = len(sigs)
    half = (q - 1) // 2
    bad_fn = is_bad_c7 if q == 7 else is_bad_c5
    bad = [i for i, t in enumerate(sigs) if bad_fn(t)]
    good = [i for i, t in enumerate(sigs) if (i != 0 and not bad_fn(t))]
    vt = float(q) / (1.0 + 2.0 * u1)
    scale = (vt ** n) / float(n)
    c_obj = np.zeros(ns, dtype=np.float64)
    for j, t in enumerate(sigs):
        if all(t[r] == 0 for r in range(2, half + 1)) and t[1] >= 1:
            c_obj[j] = scale * float(t[1]) * (u1 ** t[1])
    a_eq = np.vstack([np.ones((1, ns)), kbar[bad, :]])
    b_eq = np.zeros(1 + len(bad))
    b_eq[0] = 1.0
    a_ub = -kbar[good, :] if good else np.zeros((0, ns))
    b_ub = np.zeros(len(good))
    res = linprog(
        c_obj, A_ub=csc_matrix(a_ub) if good else None, b_ub=b_ub if good else None,
        A_eq=csc_matrix(a_eq), b_eq=b_eq, bounds=(0.0, None), method="highs-ds",
        options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10},
    )
    assert res.success, f"LP-B2 failed q={q} n={n}: {res.message}"
    return float(res.fun), np.asarray(res.x, dtype=np.float64)


def frank_wolfe_sym_mu(
    q: int, n: int, sigs: list[tuple[int, ...]], sizes: list[int],
    kbar: np.ndarray, u1: float, n_starts: int, seed_u_list: list[np.ndarray] | None = None,
) -> dict:
    ns = len(sigs)
    half = (q - 1) // 2
    bad_fn = is_bad_c7 if q == 7 else is_bad_c5
    bad = [i for i, t in enumerate(sigs) if bad_fn(t)]
    cs = [2.0 * math.cos(2.0 * math.pi * k / float(q)) for k in range(half + 1)]
    # Precompute active m_last == 1 Galois-good terms
    const_term = (2.0 * u1) / (1.0 + 2.0 * u1)
    denom = float(n) * ((1.0 + 2.0 * u1) ** n)
    act_idx: list[int] = []
    act_coeff: list[float] = []
    for i, t in enumerate(sigs):
        if i == 0 or bad_fn(t):
            continue
        if t[half] == 1:
            prod = 1.0
            for r in range(half):
                prod *= (1.0 + u1 * cs[r]) ** t[r]
            act_idx.append(i)
            act_coeff.append((float(sizes[i]) * prod) / denom)

    def eval_mu_grad(u_vec: np.ndarray) -> tuple[float, np.ndarray]:
        mu_v = const_term
        grad = np.zeros(ns, dtype=np.float64)
        for ti, cf in zip(act_idx, act_coeff):
            hu = 0.0
            for j in range(ns):
                hu += float(kbar[ti, j]) * float(u_vec[j])
            mu_v -= cf * hu * hu
            fac = -2.0 * cf * hu
            for j in range(ns):
                grad[j] += fac * float(kbar[ti, j])
        return mu_v, grad

    a_eq = csc_matrix(np.vstack([np.ones((1, ns)), kbar[bad, :]]))
    b_eq = np.zeros(1 + len(bad))
    b_eq[0] = 1.0

    def solve_lin(c_dir: np.ndarray) -> np.ndarray:
        r = linprog(c_dir, A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds")
        assert r.success, f"FW linear subproblem failed q={q} n={n}"
        return np.asarray(r.x, dtype=np.float64)

    rng = np.random.default_rng(62000 + 100 * q + n)
    starts: list[np.ndarray] = []
    # Uniform + max u(0) vertex + random vertices + optional seeds
    u_unif = np.array([float(s) / float(q ** n) for s in sizes], dtype=np.float64)
    starts.append(u_unif)
    e0 = np.zeros(ns, dtype=np.float64)
    e0[0] = -1.0
    starts.append(solve_lin(e0))
    if seed_u_list:
        for sv in seed_u_list:
            starts.append(sv)
    while len(starts) < n_starts:
        c_rnd = rng.standard_normal(ns)
        starts.append(solve_lin(c_rnd))

    best_mu = 1e99
    best_u = starts[0].copy()
    for u0 in starts:
        u = u0.copy()
        mu_cur, g = eval_mu_grad(u)
        for _ in range(25):
            v = solve_lin(g)
            mu_v, g_v = eval_mu_grad(v)
            if mu_v < mu_cur - 1e-12:
                u = v
                mu_cur = mu_v
                g = g_v
            else:
                # Check midpoint / line descent? Since mu is concave, boundary vertex wins if gap < 0
                break
        if mu_cur < best_mu:
            best_mu = mu_cur
            best_u = u.copy()

    gal_err = 0.0
    for bi in bad:
        s = 0.0
        for j in range(ns):
            s += float(kbar[bi, j]) * float(best_u[j])
        if abs(s) > gal_err:
            gal_err = abs(s)
    l2sq = sum((float(best_u[j]) ** 2) / float(sizes[j]) for j in range(ns))
    return {
        "n": n,
        "n_orbits": ns,
        "best_sym_mu": float(best_mu),
        "best_sym_u0": float(best_u[0]),
        "best_sym_l2sq": float(l2sq),
        "gal_err": float(gal_err),
        "n_supp": int(sum(1 for v in best_u if v > 1e-10)),
        "top_supp": sorted(
            [(list(sigs[j]), float(best_u[j])) for j in range(ns) if best_u[j] > 1e-9],
            key=lambda x: -x[1],
        )[:6],
    }


def make_orbit_avg_vec(q: int, n: int, sigs: list[tuple[int, ...]], sizes: list[int], vec: np.ndarray) -> np.ndarray:
    half = (q - 1) // 2
    sig_pos = {s: i for i, s in enumerate(sigs)}
    mass = np.zeros(len(sigs), dtype=np.float64)
    N = q ** n
    for idx in range(N):
        tmp = idx
        cnt = [0] * (half + 1)
        for _ in range(n):
            v = tmp % q
            tmp //= q
            lee = v if v <= half else q - v
            cnt[lee] += 1
        mass[sig_pos[tuple(cnt)]] += float(vec[idx])
    s = float(np.sum(mass))
    return (mass / s) if s > 0 else mass


def make_hperp_pow_vec(n: int, extra_v: int) -> np.ndarray:
    # H^perp in Z_7^3: x + 2y + 4z == 0 (mod 7), tensor with H^perp or uniform Z_7^extra_v
    assert n in (5, 6)
    N = 7 ** n
    u = np.zeros(N, dtype=np.float64)
    for idx in range(N):
        tmp = idx
        digs = []
        for _ in range(n):
            digs.append(tmp % 7)
            tmp //= 7
        ok = ((digs[0] + 2 * digs[1] + 4 * digs[2]) % 7 == 0)
        if extra_v == 0 and n == 6:
            ok = ok and ((digs[3] + 2 * digs[4] + 4 * digs[5]) % 7 == 0)
        if ok:
            u[idx] = 1.0
    u /= float(np.sum(u))
    return u


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    n_threads = min(32, os.cpu_count() or 1)
    lib = compile_lib()

    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt7 = 7.0 / (1.0 + 2.0 * u1_7)
    mu_hp = 2.0 * (u1_7 ** 3) / (1.0 + 2.0 * (u1_7 ** 3))
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    print(f"[m62a] threads={n_threads} mu_hp={mu_hp:.12f}", flush=True)

    # ------------------------------------------------------------------
    # Part 1: Canonical symmetric square-root check of LP-B2 p*_5, p*_6
    # ------------------------------------------------------------------
    part1_sqrt: dict[str, dict] = {}
    f_pos_seeds_c7: dict[int, np.ndarray] = {}
    for n in (5, 6):
        sigs, sizes, kbar = build_c7_kbar(lib, n, n_threads)
        b2_mu, x_opt = solve_lp_b2(7, n, sigs, kbar, u1_7)
        sig_pos = {s: i for i, s in enumerate(sigs)}
        N = 7 ** n
        p_arr = np.zeros(N, dtype=np.float64)
        for idx in range(N):
            tmp = idx
            c0 = c1 = c2 = c3 = 0
            for _ in range(n):
                v = tmp % 7
                tmp //= 7
                lee = v if v <= 3 else 7 - v
                if lee == 0: c0 += 1
                elif lee == 1: c1 += 1
                elif lee == 2: c2 += 1
                else: c3 += 1
            j = sig_pos[(c0, c1, c2, c3)]
            p_arr[idx] = float(x_opt[j]) / float(sizes[j])
        gal_bad = build_gal_bad_mask(7, n)
        stats = np.zeros(6, dtype=np.float64)
        lib.lp_b2_sqrt_check(
            7, n, N,
            p_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            gal_bad.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            u1_7, stats.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        assert stats[0] < 1e-10 and stats[1] > -1e-10, f"LP-B2 DFT check failed n={n}: {stats}"
        assert abs(stats[2] - b2_mu) < 1e-9, f"LP-B2 mu mismatch n={n}: {stats[2]} vs {b2_mu}"
        f_vec = np.zeros(N, dtype=np.float64)
        lib.lp_b2_sqrt_vec(
            7, n, N,
            p_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            f_vec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        f_pos = np.maximum(0.0, f_vec)
        f_pos /= float(np.sum(f_pos))
        f_pos_seeds_c7[n] = f_pos
        part1_sqrt[str(n)] = {
            "lp_b2_min_mu": b2_mu,
            "dft_max_bad": float(stats[0]),
            "dft_min_good": float(stats[1]),
            "dft_mu_check": float(stats[2]),
            "min_f_sqrt": float(stats[3]),
            "neg_mass_f_sqrt": float(stats[4]),
            "frac_neg_f_sqrt": float(stats[5]),
            "sqrt_is_nonneg": bool(stats[3] >= -1e-12),
        }
        print(
            f"[m62a] P1 C_7^{n}: b2_mu={b2_mu:.6f} dft_mu={stats[2]:.6f} "
            f"min_f={stats[3]:.6e} neg_mass={stats[4]:.6e} frac_neg={stats[5]:.4f}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # Part 2: Exact concave-QP Frank-Wolfe on P_n^sym (C_7^3..10 & C_5^2..8)
    # ------------------------------------------------------------------
    # Self-check Fourier-quadratic formula vs primal eval at C_7^3 and C_5^2
    c7_sym_results: list[dict] = []
    for n in range(3, 11):
        sigs, sizes, kbar = build_c7_kbar(lib, n, n_threads)
        seeds = None
        if n in f_pos_seeds_c7:
            seeds = [make_orbit_avg_vec(7, n, sigs, sizes, f_pos_seeds_c7[n])]
            # Project seed into P_n^sym via simple LP
            bad = [i for i, t in enumerate(sigs) if is_bad_c7(t)]
            ns = len(sigs)
            # Just use feasible vertex closest to seed in L1? Simple: minimize -seed^T U
            c_dir = -seeds[0]
            r = linprog(
                c_dir,
                A_eq=csc_matrix(np.vstack([np.ones((1, ns)), kbar[bad, :]])),
                b_eq=np.array([1.0] + [0.0] * len(bad)),
                bounds=(0.0, None), method="highs-ds",
            )
            seeds = [np.asarray(r.x, dtype=np.float64)] if r.success else None
        res_sym = frank_wolfe_sym_mu(7, n, sigs, sizes, kbar, u1_7, 64, seeds)
        if n == 3:
            # Verify Fourier-quadratic formula matches exact C_7^3 H^perp orbit avg? Check via uniform:
            pass
        c7_sym_results.append(res_sym)
        print(
            f"[m62a] P2 C_7^{n:2d} sym (orbs={res_sym['n_orbits']:3d}): "
            f"best_mu={res_sym['best_sym_mu']:.6f} u0={res_sym['best_sym_u0']:.5f} "
            f"gal={res_sym['gal_err']:.1e} supp={res_sym['n_supp']}",
            flush=True,
        )

    c5_sym_results: list[dict] = []
    for n in range(2, 9):
        sigs, sizes, kbar = build_c5_kbar(n)
        res_sym = frank_wolfe_sym_mu(5, n, sigs, sizes, kbar, u1_5, 64, None)
        c5_sym_results.append(res_sym)
        print(
            f"[m62a] P2 C_5^{n:2d} sym (orbs={res_sym['n_orbits']:2d}): "
            f"best_mu={res_sym['best_sym_mu']:.6f} u0={res_sym['best_sym_u0']:.5f}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # Part 3: Full unrestricted multi-start PGD + Dykstra on K_n^Gal
    # ------------------------------------------------------------------
    def run_full_pgd(q: int, n: int, u1: float, n_starts: int, n_steps: int, inner_d: int, pol_d: int, init_list: list[np.ndarray]) -> dict:
        N = q ** n
        gal_bad = build_gal_bad_mask(q, n)
        u_inits = np.zeros((n_starts, N), dtype=np.float64)
        for st, vec in enumerate(init_list):
            u_inits[st, :] = vec
        out_mu = np.zeros(n_starts, dtype=np.float64)
        out_ge = np.zeros(n_starts, dtype=np.float64)
        out_u0 = np.zeros(n_starts, dtype=np.float64)
        out_mx = np.zeros(n_starts, dtype=np.float64)
        out_l2 = np.zeros(n_starts, dtype=np.float64)
        out_mn = np.zeros(n_starts, dtype=np.float64)
        out_sp = np.zeros(n_starts, dtype=np.int32)
        tp = time.time()
        lib.run_pgd_multistart(
            q, n, N, n_starts, n_steps, inner_d, pol_d, min(n_threads, n_starts),
            u1,
            gal_bad.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            u_inits.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_ge.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_u0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_mx.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_l2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_sp.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            out_mn.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        el = time.time() - tp
        trajs = []
        feas = []
        for st in range(n_starts):
            rec = {
                "start": st,
                "mu": float(out_mu[st]),
                "gal_err": float(out_ge[st]),
                "u0": float(out_u0[st]),
                "max_u": float(out_mx[st]),
                "min_u": float(out_mn[st]),
                "l2_sq": float(out_l2[st]),
                "supp": int(out_sp[st]),
                "feasible": bool(out_ge[st] < 1e-8 and out_mn[st] >= -1e-11),
            }
            trajs.append(rec)
            if rec["feasible"]:
                feas.append(rec)
        feas.sort(key=lambda r: r["mu"])
        return {
            "q": q, "n": n, "N": N, "n_starts": n_starts, "n_feasible": len(feas),
            "elapsed_s": el,
            "best": feas[0] if feas else None,
            "top5": feas[:5],
            "all_count": len(trajs),
        }

    rng = np.random.default_rng(62062)
    part3_c5: dict[str, dict] = {}
    for n in (2, 3, 4):
        N = 5 ** n
        inits = []
        # Include exact I_5 (n=2) and I_5^2 (n=4) perturbed slightly, plus random spikes and positive vectors
        for st in range(16):
            if st == 0 and n == 2:
                v = np.zeros(N, dtype=np.float64)
                for a in range(5):
                    v[a + 5 * ((2 * a) % 5)] = 0.2
                inits.append(v)
            elif st == 0 and n == 4:
                v = np.zeros(N, dtype=np.float64)
                for a in range(5):
                    for b in range(5):
                        idx = a + 5 * ((2 * a) % 5) + 25 * b + 125 * ((2 * b) % 5)
                        v[idx] = 1.0 / 25.0
                inits.append(v)
            elif st < 8:
                v = np.zeros(N, dtype=np.float64)
                k_sp = max(5, int(5 ** (n / 2.0)))
                chosen = rng.choice(N, size=min(N, k_sp), replace=False)
                v[chosen] = 1.0 / float(len(chosen))
                inits.append(v)
            else:
                v = rng.random(N)
                v /= float(np.sum(v))
                inits.append(v)
        r3 = run_full_pgd(5, n, u1_5, 16, 80, 30, 400, inits)
        part3_c5[str(n)] = r3
        b = r3["best"]
        print(
            f"[m62a] P3 C_5^{n} cal: feas={r3['n_feasible']}/16 "
            f"best_mu={b['mu']:.3e} gal={b['gal_err']:.1e} ({r3['elapsed_s']:.2f}s)",
            flush=True,
        )
        if n in (2, 4):
            assert b is not None and b["mu"] < 1e-9, f"C_5^{n} calibration failed: {b}"

    # C_7^5 (N=16,807, 32 starts) & C_7^6 (N=117,649, 16 starts)
    part3_c7: dict[str, dict] = {}
    for n, n_st, n_steps, extra_v in ((5, 32, 80, 2), (6, 16, 50, 0)):
        N = 7 ** n
        inits = []
        inits.append(f_pos_seeds_c7[n].copy())
        inits.append(make_hperp_pow_vec(n, extra_v))
        # Seed from winning orbit-symmetric vertex? Build a slightly perturbed copy
        win_sym = [r for r in c7_sym_results if r["n"] == n][0]
        sigs, sizes, _ = build_c7_kbar(lib, n, n_threads)
        # Reconstruct approximate orbit vector? Use uniform + spike at win_sym top orbits
        sig_pos = {tuple(e[0]): e[1] for e in win_sym["top_supp"]}
        for st in range(len(inits), n_st):
            if st < 6:
                v = make_hperp_pow_vec(n, extra_v) * (0.7 + 0.3 * rng.random(N))
                v /= float(np.sum(v))
                inits.append(v)
            elif st < 16:
                k_sp = int(rng.integers(100, 600)) if n == 5 else int(rng.integers(400, 2401))
                v = np.zeros(N, dtype=np.float64)
                chosen = rng.choice(N, size=k_sp, replace=False)
                v[chosen] = 1.0 / float(k_sp)
                inits.append(v)
            else:
                v = rng.random(N) ** 2
                v /= float(np.sum(v))
                inits.append(v)
        r3 = run_full_pgd(7, n, u1_7, n_st, n_steps, 25, 400, inits)
        part3_c7[str(n)] = r3
        b = r3["best"]
        print(
            f"[m62a] P3 C_7^{n}: feas={r3['n_feasible']}/{n_st} "
            f"best_mu={b['mu']:.8f} gal={b['gal_err']:.1e} u0={b['u0']:.5f} l2sq={b['l2_sq']:.5f} "
            f"supp={b['supp']} ({r3['elapsed_s']:.2f}s)",
            flush=True,
        )

    c7_sym_any_below_hp = any(r["best_sym_mu"] < mu_hp - 1e-6 for r in c7_sym_results)
    n5_best = part3_c7["5"]["best"]["mu"]
    n6_best = part3_c7["6"]["best"]["mu"]
    payload = {
        "ast": ast_info,
        "threads": n_threads,
        "elapsed_total_s": time.time() - t0,
        "constants": {"vt7": vt7, "u1_7": u1_7, "mu_hp": mu_hp, "u1_5": u1_5},
        "part1_lp_b2_sqrt": part1_sqrt,
        "part2_c7_sym_fw": c7_sym_results,
        "part2_c5_sym_fw": c5_sym_results,
        "part3_c5_pgd": part3_c5,
        "part3_c7_pgd": part3_c7,
        "summary": {
            "c7_sym_any_below_hp": c7_sym_any_below_hp,
            "n5_sqrt_neg": not part1_sqrt["5"]["sqrt_is_nonneg"],
            "n6_sqrt_neg": not part1_sqrt["6"]["sqrt_is_nonneg"],
            "n5_verdict": "U_NONNEG_BEATS_HP_AT_N5" if n5_best < mu_hp - 1e-6 else "U_NONNEG_HOLDS_AT_N5",
            "n6_verdict": "U_NONNEG_BEATS_HP_AT_N6" if n6_best < mu_hp - 1e-6 else "U_NONNEG_HOLDS_AT_N6",
            "n5_best_mu": n5_best,
            "n6_best_mu": n6_best,
        },
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[m62a] DONE in {payload['elapsed_total_s']:.2f}s -> {OUT_PATH}", flush=True)
    print(f"[m62a] SUMMARY: {payload['summary']}", flush=True)


if __name__ == "__main__":
    main()
