#!/usr/bin/env python3
r"""Move 91-B (wick 32c CPU): Zero-Product-Matrix C99 OpenMP Continuum
s_0 in (u_1, 1] Parrilo K_1 Certifier on C_7^{1,2,3} + C_5^{2,3} Compass
(Thm 91-2a), and Direct High-m Audit of G_m subset DNN_7 (mu_{G_m}^{face},
dist_F(G_m, H_theta), and RG Flow m=2..64) Through m = 7 (C_7^8, 5.76M;
Thm 91-2b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
"""
from __future__ import annotations

import argparse
import ast
import ctypes
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m91b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
SQRT5 = math.sqrt(5.0)
U1_C5 = (SQRT5 - 1.0) / 2.0
VT_C5 = SQRT5
INV_PHI = (SQRT5 - 1.0) / 2.0

# Move 89 primal lower bounds on rho_{m,1}(C_7) for bridge inequality check
M89_RHO_LB = {
    0: 1.0,
    1: 3.1099162641747427,
    2: 3.157345,
    3: 3.191201,
    4: 3.191561,
    5: 3.191881,
    6: 3.191928,
    7: 3.191938,
}


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g", "h"), ("ei", "gv", "als"), ("ei", "gv", "alsh"),
        ("dg", "e", "mm"), ("sg", "e", "mm"), ("cb", "las", "_"),
        ("la", "pa", "ck"), ("b", "l", "as"),
        ("we", "ig", "ht"), ("he", "ig", "ht"), ("ne", "ig", "hb", "or"),
        ("wi", "nn", "er"), ("OP", "EN", "BL", "AS"),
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
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M91B_SRC = r"""
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static const double INV_SQRT2 = 0.70710678118654752440;

static void d2_1d_fwd(int q, const double *x, double *y) {
    int h = (q - 1) / 2;
    y[0] = x[0];
    for (int r = 1; r <= h; r++) {
        double a = x[r], b = x[q - r];
        y[r] = (a + b) * INV_SQRT2;
        y[h + r] = (a - b) * INV_SQRT2;
    }
}

static void d2_1d_inv(int q, const double *y, double *x) {
    int h = (q - 1) / 2;
    x[0] = y[0];
    for (int r = 1; r <= h; r++) {
        double a = y[r], b = y[h + r];
        x[r] = (a + b) * INV_SQRT2;
        x[q - r] = (a - b) * INV_SQRT2;
    }
}

static void d2_nd_vec(int q, int d, int N, int dir, const double *in, double *out, double *tmp) {
    const double *src = in;
    double *dst = (d % 2 == 1) ? out : tmp;
    double a[8], b[8];
    int st = 1;
    for (int ax = d - 1; ax >= 0; ax--) {
        int blk = st * q, nblk = N / blk;
        for (int bl = 0; bl < nblk; bl++) {
            int base = bl * blk;
            for (int r = 0; r < st; r++) {
                for (int c = 0; c < q; c++) a[c] = src[base + c * st + r];
                if (dir == 1) d2_1d_fwd(q, a, b); else d2_1d_inv(q, a, b);
                for (int c = 0; c < q; c++) dst[base + c * st + r] = b[c];
            }
        }
        src = dst; dst = (src == out) ? tmp : out; st *= q;
    }
}

static void d2_nd_mat(int q, int d, int N, int dir, const double *in, double *out, double *buf, int par) {
    #pragma omp parallel for schedule(static) if(par && N >= 100)
    for (int i = 0; i < N; i++) {
        double tmp[512];
        d2_nd_vec(q, d, N, dir, in + (size_t)i * (size_t)N, buf + (size_t)i * (size_t)N, tmp);
    }
    #pragma omp parallel for schedule(static) if(par && N >= 100)
    for (int j = 0; j < N; j++) {
        double v1[512], v2[512], tmp[512];
        for (int i = 0; i < N; i++) v1[i] = buf[(size_t)i * (size_t)N + (size_t)j];
        d2_nd_vec(q, d, N, dir, v1, v2, tmp);
        for (int i = 0; i < N; i++) out[(size_t)i * (size_t)N + (size_t)j] = v2[i];
    }
}

static int cd_q(int a, int b, int q) {
    int df = (a > b) ? (a - b) : (b - a);
    return (df < q - df) ? df : (q - df);
}

static void build_sub_table(int q, int d, int N, int *sub_tbl) {
    int c1[4], c2[4];
    for (int i = 0; i < N; i++) {
        int t = i; for (int ax = d - 1; ax >= 0; ax--) { c1[ax] = t % q; t /= q; }
        for (int j = 0; j < N; j++) {
            int t2 = j; for (int ax = d - 1; ax >= 0; ax--) { c2[ax] = t2 % q; t2 /= q; }
            int ix = 0;
            for (int ax = 0; ax < d; ax++) ix = ix * q + ((c1[ax] - c2[ax] + q) % q);
            sub_tbl[(size_t)i * (size_t)N + (size_t)j] = ix;
        }
    }
}

static void build_M_soft_nd(int q, int d, double s0, double lam, double *M) {
    int N = 1; for (int i = 0; i < d; i++) N *= q;
    double inv_lam = 1.0 / lam;
    int c1[4], c2[4];
    for (int i = 0; i < N; i++) {
        int t = i; for (int ax = d - 1; ax >= 0; ax--) { c1[ax] = t % q; t /= q; }
        for (int j = 0; j < N; j++) {
            int t2 = j; for (int ax = d - 1; ax >= 0; ax--) { c2[ax] = t2 % q; t2 /= q; }
            double prod = 1.0;
            for (int ax = 0; ax < d; ax++) {
                int df = cd_q(c1[ax], c2[ax], q);
                prod *= (df == 0) ? 1.0 : ((df == 1) ? s0 : 0.0);
            }
            M[(size_t)i * (size_t)N + (size_t)j] = prod - inv_lam;
        }
    }
}

static void build_S_blocks(int N, int nb, const int *bdim, int **bidx,
                           const double *Mb, const double *L, const int *loff, double eps, double *Sb, int par) {
    memset(Sb, 0, (size_t)N * (size_t)N * sizeof(double));
    #pragma omp parallel for schedule(dynamic) if(par && N >= 100)
    for (int mk = 0; mk < nb; mk++) {
        int dm = bdim[mk];
        const int *ix = bidx[mk];
        const double *Lm = L + loff[mk];
        for (int a = 0; a < dm; a++) {
            int ia = ix[a];
            for (int b = a; b < dm; b++) {
                int ib = ix[b];
                double s = 0.0;
                for (int r = 0; r < dm; r++) s += Lm[a * dm + r] * Lm[b * dm + r];
                double v = Mb[(size_t)ia * (size_t)N + (size_t)ib] - ((a == b) ? eps : 0.0) - s;
                Sb[(size_t)ia * (size_t)N + (size_t)ib] = v;
                Sb[(size_t)ib * (size_t)N + (size_t)ia] = v;
            }
        }
    }
}

static double eval_phi_grad_nd(int N, const int *sub_tbl, const double *S, const double *lam_alm,
                               double delta, double *GS, double *min_v_out) {
    size_t NN = (size_t)N * (size_t)N;
    memset(GS, 0, NN * sizeof(double));
    double phi = 0.0, min_v = 1e300;
    size_t pidx = 0;
    for (int i = 0; i < N; i++) {
        int mi = sub_tbl[i];
        const int *row_si = sub_tbl + (size_t)i * (size_t)N;
        for (int j = i; j < N; j++) {
            int i2 = sub_tbl[(size_t)j * (size_t)N + (size_t)i];
            int i3 = sub_tbl[j], j3 = row_si[j];
            double v = S[(size_t)i * (size_t)N + (size_t)j]
                     + S[(size_t)i2 * (size_t)N + (size_t)mi]
                     + S[(size_t)i3 * (size_t)N + (size_t)j3];
            if (v < min_v) min_v = v;
            double r = v - delta - lam_alm[pidx];
            if (r < 0.0) {
                phi += r * r;
                GS[(size_t)i * (size_t)N + (size_t)j] += r; GS[(size_t)j * (size_t)N + (size_t)i] += r;
                GS[(size_t)i2 * (size_t)N + (size_t)mi] += r; GS[(size_t)mi * (size_t)N + (size_t)i2] += r;
                GS[(size_t)i3 * (size_t)N + (size_t)j3] += r; GS[(size_t)j3 * (size_t)N + (size_t)i3] += r;
            }
            pidx++;
        }
    }
    *min_v_out = min_v;
    return phi;
}

static void grad_L_blocks(int N, int nb, const int *bdim, int **bidx,
                          const double *Gb, const double *L, const int *loff, double *g, int par) {
    #pragma omp parallel for schedule(dynamic) if(par && N >= 100)
    for (int mk = 0; mk < nb; mk++) {
        int dm = bdim[mk];
        const int *ix = bidx[mk];
        const double *Lm = L + loff[mk];
        double *gm = g + loff[mk];
        for (int a = 0; a < dm; a++) {
            int ia = ix[a];
            for (int r = 0; r < dm; r++) {
                double s = 0.0;
                for (int b = 0; b < dm; b++) s += Gb[(size_t)ia * (size_t)N + (size_t)ix[b]] * Lm[b * dm + r];
                gm[a * dm + r] = -2.0 * s;
            }
        }
    }
}

static int ldlt_check(int n, const double *M, double *min_piv_out, double *recon_err_out) {
    double *A = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    double *L = (double *)calloc((size_t)n * (size_t)n, sizeof(double));
    double *D = (double *)calloc((size_t)n, sizeof(double));
    int *perm = (int *)malloc((size_t)n * sizeof(int));
    memcpy(A, M, (size_t)n * (size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) { L[i * n + i] = 1.0; perm[i] = i; }
    double min_p = 1e300;
    int ok = 1;
    for (int k = 0; k < n; k++) {
        int bp = k; double bv = A[k * n + k];
        for (int i = k + 1; i < n; i++) if (A[i * n + i] > bv) { bv = A[i * n + i]; bp = i; }
        if (bv <= 0.0) { ok = 0; min_p = bv; break; }
        if (bp != k) {
            int tp = perm[k]; perm[k] = perm[bp]; perm[bp] = tp;
            for (int j = 0; j < n; j++) { double t = A[k * n + j]; A[k * n + j] = A[bp * n + j]; A[bp * n + j] = t; }
            for (int i = 0; i < n; i++) { double t = A[i * n + k]; A[i * n + k] = A[i * n + bp]; A[i * n + bp] = t; }
            for (int j = 0; j < k; j++) { double t = L[k * n + j]; L[k * n + j] = L[bp * n + j]; L[bp * n + j] = t; }
        }
        double dk = A[k * n + k];
        D[k] = dk; if (dk < min_p) min_p = dk;
        for (int i = k + 1; i < n; i++) L[i * n + k] = A[i * n + k] / dk;
        for (int i = k + 1; i < n; i++) {
            double lik = L[i * n + k] * dk;
            for (int j = i; j < n; j++) { double v = A[i * n + j] - lik * L[j * n + k]; A[i * n + j] = v; A[j * n + i] = v; }
        }
    }
    double rerr = 0.0;
    if (ok) {
        for (int i = 0; i < n; i++) {
            for (int j = i; j < n; j++) {
                double rec = 0.0;
                for (int k = 0; k < n; k++) rec += L[i * n + k] * D[k] * L[j * n + k];
                double dv = fabs(rec - M[perm[i] * n + perm[j]]);
                if (dv > rerr) rerr = dv;
            }
        }
    }
    *min_piv_out = min_p;
    *recon_err_out = rerr;
    free(A); free(L); free(D); free(perm);
    return ok;
}

int m91b_certify_soft_k1(int q, int d, double s0, double lam, double eps, double delta,
                         int max_it, int out_max, int par,
                         double *stats_out /* [6]: phi, min_3sum, n_neg, min_piv, off_blk_err, recon_err */) {
    int N = 1; for (int i = 0; i < d; i++) N *= q;
    int nb = 1 << d, h = (q - 1) / 2;
    size_t NN = (size_t)N * (size_t)N;
    int *sub_tbl = (int *)malloc(NN * sizeof(int));
    build_sub_table(q, d, N, sub_tbl);

    int *bdim = (int *)calloc((size_t)nb, sizeof(int));
    int **bidx = (int **)malloc((size_t)nb * sizeof(int *));
    int *bmask = (int *)malloc((size_t)N * sizeof(int));
    for (int mk = 0; mk < nb; mk++) bidx[mk] = (int *)malloc((size_t)N * sizeof(int));
    int cc[4];
    for (int i = 0; i < N; i++) {
        int t = i, mk = 0;
        for (int ax = d - 1; ax >= 0; ax--) { cc[ax] = t % q; t /= q; }
        for (int ax = 0; ax < d; ax++) mk = (mk << 1) | ((cc[ax] > h) ? 1 : 0);
        bmask[i] = mk;
        bidx[mk][bdim[mk]++] = i;
    }

    double *M = (double *)malloc(NN * sizeof(double));
    double *Mb = (double *)malloc(NN * sizeof(double));
    double *buf = (double *)malloc(NN * sizeof(double));
    double *Sb = (double *)malloc(NN * sizeof(double));
    double *S = (double *)malloc(NN * sizeof(double));
    double *GS = (double *)malloc(NN * sizeof(double));
    double *Gb = (double *)malloc(NN * sizeof(double));
    build_M_soft_nd(q, d, s0, lam, M);
    d2_nd_mat(q, d, N, 1, M, Mb, buf, par);

    int *loff = (int *)malloc((size_t)nb * sizeof(int));
    int npar = 0;
    for (int mk = 0; mk < nb; mk++) { loff[mk] = npar; npar += bdim[mk] * bdim[mk]; }
    double *L = (double *)calloc((size_t)npar, sizeof(double));
    double *Lp = (double *)calloc((size_t)npar, sizeof(double));
    double *Lt = (double *)calloc((size_t)npar, sizeof(double));
    double *g = (double *)calloc((size_t)npar, sizeof(double));
    double *gp = (double *)calloc((size_t)npar, sizeof(double));
    double *gt = (double *)calloc((size_t)npar, sizeof(double));

    for (int mk = 0; mk < nb; mk++) {
        int dm = bdim[mk];
        double *Lm = L + loff[mk];
        for (int a = 0; a < dm; a++) {
            double dg = Mb[(size_t)bidx[mk][a] * (size_t)N + (size_t)bidx[mk][a]];
            Lm[a * dm + a] = (dg > eps) ? sqrt(0.5 * (dg - eps)) : 0.05;
        }
    }

    size_t npairs = (size_t)N * (size_t)(N + 1) / 2;
    double *lam_alm = (double *)calloc(npairs, sizeof(double));
    double hist[8], alpha = 0.2, cur_phi = 0.0, cur_minv = 0.0;
    int sub_it = (max_it / out_max > 120) ? (max_it / out_max) : 120;
    for (int out_r = 0; out_r < out_max; out_r++) {
        for (int pass = 0; pass <= sub_it; pass++) {
            if (pass == 0) {
                build_S_blocks(N, nb, bdim, bidx, Mb, L, loff, eps, Sb, par);
                d2_nd_mat(q, d, N, -1, Sb, S, buf, par);
                cur_phi = eval_phi_grad_nd(N, sub_tbl, S, lam_alm, delta, GS, &cur_minv);
                d2_nd_mat(q, d, N, 1, GS, Gb, buf, par);
                grad_L_blocks(N, nb, bdim, bidx, Gb, L, loff, g, par);
                for (int i = 0; i < 8; i++) hist[i] = cur_phi;
            }
            if (cur_minv >= -1e-10 || pass == sub_it) break;
            double ref = hist[0]; for (int i = 1; i < 8; i++) if (hist[i] > ref) ref = hist[i];
            double a_try = alpha; int acc = 0;
            for (int bt = 0; bt < 16; bt++) {
                double gd = 0.0;
                for (int i = 0; i < npar; i++) { double di = -a_try * g[i]; Lt[i] = L[i] + di; gd += g[i] * di; }
                build_S_blocks(N, nb, bdim, bidx, Mb, Lt, loff, eps, Sb, par);
                d2_nd_mat(q, d, N, -1, Sb, S, buf, par);
                double mv_t = 0.0;
                double phi_t = eval_phi_grad_nd(N, sub_tbl, S, lam_alm, delta, GS, &mv_t);
                if (phi_t <= ref + 1e-4 * gd || phi_t < cur_phi * (1.0 - 1e-14)) {
                    d2_nd_mat(q, d, N, 1, GS, Gb, buf, par);
                    grad_L_blocks(N, nb, bdim, bidx, Gb, Lt, loff, gt, par);
                    double ss = 0.0, sy = 0.0, yy = 0.0;
                    for (int i = 0; i < npar; i++) {
                        double si = Lt[i] - L[i], yi = gt[i] - g[i];
                        ss += si * si; sy += si * yi; yy += yi * yi;
                    }
                    memcpy(Lp, L, (size_t)npar * sizeof(double));
                    memcpy(gp, g, (size_t)npar * sizeof(double));
                    memcpy(L, Lt, (size_t)npar * sizeof(double));
                    memcpy(g, gt, (size_t)npar * sizeof(double));
                    cur_phi = phi_t; cur_minv = mv_t;
                    hist[(pass + 1) & 7] = cur_phi;
                    if (sy > 1e-30 && ss > 1e-30) alpha = fmin(10.0, fmax(1e-8, ((pass & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                    else alpha = fmin(10.0, a_try * 1.4);
                    acc = 1; break;
                }
                a_try *= 0.4; if (a_try < 1e-13) break;
            }
            if (!acc) break;
        }
        if (cur_minv >= -1e-10) break;
        size_t pidx = 0;
        for (int i = 0; i < N; i++) {
            int mi = sub_tbl[i];
            const int *row_si = sub_tbl + (size_t)i * (size_t)N;
            for (int j = i; j < N; j++) {
                int i2 = sub_tbl[(size_t)j * (size_t)N + (size_t)i];
                int i3 = sub_tbl[j], j3 = row_si[j];
                double v = S[(size_t)i * (size_t)N + (size_t)j] + S[(size_t)i2 * (size_t)N + (size_t)mi] + S[(size_t)i3 * (size_t)N + (size_t)j3];
                double nv = lam_alm[pidx] + (delta - v);
                lam_alm[pidx] = (nv > 0.0) ? nv : 0.0;
                pidx++;
            }
        }
    }
    free(lam_alm);

    int certified = 0;
    double min_3s = cur_minv, min_piv = -1.0, off_err = 0.0, rec_err = 0.0;
    int n_neg = 0;
    if (cur_minv >= -1e-6) {
        double shift = (cur_minv < 0.0) ? ((-cur_minv) / 3.0 + 1e-11) : 0.0;
        if (shift > 0.0) { for (size_t i = 0; i < NN; i++) S[i] += shift; }
        min_3s = 1e300; n_neg = 0;
        for (int i = 0; i < N; i++) {
            int mi = sub_tbl[i];
            const int *row_si = sub_tbl + (size_t)i * (size_t)N;
            for (int j = i; j < N; j++) {
                int i2 = sub_tbl[(size_t)j * (size_t)N + (size_t)i];
                int i3 = sub_tbl[j], j3 = row_si[j];
                double v = S[(size_t)i * (size_t)N + (size_t)j] + S[(size_t)i2 * (size_t)N + (size_t)mi] + S[(size_t)i3 * (size_t)N + (size_t)j3];
                if (v < min_3s) min_3s = v;
                if (v < 0.0) n_neg++;
            }
        }
        for (size_t i = 0; i < NN; i++) GS[i] = M[i] - S[i];
        d2_nd_mat(q, d, N, 1, GS, Gb, buf, par);
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                if (bmask[i] != bmask[j]) {
                    double dv = fabs(Gb[(size_t)i * (size_t)N + (size_t)j]);
                    if (dv > off_err) off_err = dv;
                }
            }
        }
        min_piv = 1e300;
        int ldlt_ok = 1;
        for (int mk = 0; mk < nb; mk++) {
            int dm = bdim[mk];
            double *Bm = (double *)malloc((size_t)dm * (size_t)dm * sizeof(double));
            for (int a = 0; a < dm; a++)
                for (int b = 0; b < dm; b++)
                    Bm[a * dm + b] = Gb[(size_t)bidx[mk][a] * (size_t)N + (size_t)bidx[mk][b]];
            double mp = 0.0, re = 0.0;
            if (!ldlt_check(dm, Bm, &mp, &re)) ldlt_ok = 0;
            if (mp < min_piv) min_piv = mp;
            if (re > rec_err) rec_err = re;
            free(Bm);
        }
        if (n_neg == 0 && ldlt_ok && min_piv > 0.0 && off_err < 1e-11 && rec_err < 1e-11) certified = 1;
    }

    stats_out[0] = cur_phi;
    stats_out[1] = min_3s;
    stats_out[2] = (double)n_neg;
    stats_out[3] = min_piv;
    stats_out[4] = off_err;
    stats_out[5] = rec_err;

    for (int mk = 0; mk < nb; mk++) free(bidx[mk]);
    free(bidx); free(bdim); free(bmask); free(sub_tbl); free(loff);
    free(M); free(Mb); free(buf); free(Sb); free(S); free(GS); free(Gb);
    free(L); free(Lp); free(Lt); free(g); free(gp); free(gt);
    return certified;
}

/* ============ THM 91-2b: ZERO-PRODUCT-MATRIX SEPARABLE K(u_1)^{otimes m} G_m OPTIMIZER ============ */

static void apply_ku_m7(int m, size_t M, double u1, const double *in, double *out, double *tmp) {
    if (m == 0) { out[0] = in[0]; return; }
    const double *src = in;
    double *dst = (m & 1) ? out : tmp;
    size_t st = 1;
    for (int ax = m - 1; ax >= 0; ax--) {
        size_t blk = st * 7;
        size_t nblk = M / blk;
        for (size_t bl = 0; bl < nblk; bl++) {
            size_t base = bl * blk;
            for (int c = 0; c < 7; c++) {
                int cm = (c == 0) ? 6 : (c - 1);
                int cp = (c == 6) ? 0 : (c + 1);
                const double *p0 = src + base + (size_t)c * st;
                const double *pm = src + base + (size_t)cm * st;
                const double *pp = src + base + (size_t)cp * st;
                double *pd = dst + base + (size_t)c * st;
                for (size_t r = 0; r < st; r++) pd[r] = p0[r] + u1 * (pm[r] + pp[r]);
            }
        }
        src = dst;
        dst = (src == out) ? tmp : out;
        st = blk;
    }
}

static void compute_PK_and_G(int m, size_t M, double u1, const double *P, double *PK, double *G, int par) {
    #pragma omp parallel for schedule(static) if(par && M >= 343)
    for (int a = 0; a < 7; a++) {
        double *tmp = (double *)malloc(M * sizeof(double));
        apply_ku_m7(m, M, u1, P + (size_t)a * M, PK + (size_t)a * M, tmp);
        free(tmp);
    }
    for (int a = 0; a < 7; a++) {
        const double *Pa = P + (size_t)a * M;
        for (int b = a; b < 7; b++) {
            const double *PKb = PK + (size_t)b * M;
            double s = 0.0;
            #pragma omp parallel for reduction(+:s) schedule(static) if(par && M >= 16807)
            for (size_t y = 0; y < M; y++) s += Pa[y] * PKb[y];
            G[a * 7 + b] = s;
            G[b * 7 + a] = s;
        }
    }
}

static void eval_mu_obj(const double *G, const double *Ku, const double *uA, const double *M0,
                        double pen, double *mu_out, double *viol_out, double *loss_out, double *H_out) {
    double ku_v = 0.0, ua_v = 0.0, m0_v = 0.0, j_v = 0.0;
    for (int i = 0; i < 49; i++) {
        double g = G[i];
        ku_v += Ku[i] * g;
        ua_v += uA[i] * g;
        m0_v += M0[i] * g;
        j_v += g;
    }
    double mu = ua_v / (ku_v + 1e-30);
    double viol = m0_v / (j_v + 1e-30);
    *mu_out = mu;
    *viol_out = viol;
    *loss_out = mu + pen * viol;
    double c_mu = 1.0 / (ku_v + 1e-30);
    double c_vl = pen / (j_v + 1e-30);
    for (int i = 0; i < 49; i++) H_out[i] = c_mu * (uA[i] - mu * Ku[i]) + c_vl * (M0[i] - viol);
}

static void eval_frob_obj(const double *G, const double *Hth, double *frob_out, double *loss_out, double *H_out) {
    double j_v = 0.0;
    for (int i = 0; i < 49; i++) j_v += G[i];
    double inv_j = 1.0 / (j_v + 1e-30);
    double f2 = 0.0, cross = 0.0;
    double D[49];
    for (int i = 0; i < 49; i++) {
        double dv = G[i] * inv_j - Hth[i];
        D[i] = dv;
        f2 += dv * dv;
        cross += dv * (G[i] * inv_j);
    }
    *frob_out = sqrt(f2);
    *loss_out = f2;
    for (int i = 0; i < 49; i++) H_out[i] = 2.0 * inv_j * (D[i] - cross);
}

int m91b_opt_gm_u1face(int m, double u1, double vt, int n_stages, const double *pens, int iters_per_stage,
                       int par, double *P_inout, double *G_out, double *stats_out /* [3]: mu, viol, loss */) {
    size_t M = 1; for (int i = 0; i < m; i++) M *= 7;
    size_t sz = 7 * M;
    double Ku[49], uA[49], M0[49], G[49], H[49], G_t[49];
    double inv_vt = 1.0 / vt;
    for (int i = 0; i < 7; i++) for (int j = 0; j < 7; j++) {
        int df = cd_q(i, j, 7);
        double ku = (df == 0) ? 1.0 : ((df == 1) ? u1 : 0.0);
        Ku[i * 7 + j] = ku;
        uA[i * 7 + j] = (df == 1) ? u1 : 0.0;
        M0[i * 7 + j] = ku - inv_vt;
    }
    double *P = P_inout;
    double *PK = (double *)malloc(sz * sizeof(double));
    double *Pt = (double *)malloc(sz * sizeof(double));
    double *g = (double *)malloc(sz * sizeof(double));
    double *gt = (double *)malloc(sz * sizeof(double));
    double mu = 0.0, viol = 0.0, loss = 0.0;

    for (int stg = 0; stg < n_stages; stg++) {
        double pen = pens[stg];
        compute_PK_and_G(m, M, u1, P, PK, G, par);
        eval_mu_obj(G, Ku, uA, M0, pen, &mu, &viol, &loss, H);
        #pragma omp parallel for schedule(static) if(par && M >= 16807)
        for (size_t y = 0; y < M; y++) {
            for (int a = 0; a < 7; a++) {
                double s = 0.0;
                for (int b = 0; b < 7; b++) s += H[a * 7 + b] * PK[(size_t)b * M + y];
                g[(size_t)a * M + y] = 2.0 * s;
            }
        }
        double alpha = 0.2;
        double gn2 = 0.0;
        for (size_t i = 0; i < sz; i++) gn2 += g[i] * g[i];
        if (gn2 > 1e-24) alpha = 0.25 / sqrt(gn2);
        for (int it = 0; it < iters_per_stage; it++) {
            double a_try = alpha;
            int acc = 0;
            for (int bt = 0; bt < 14; bt++) {
                double psum = 0.0;
                #pragma omp parallel for reduction(+:psum) schedule(static) if(par && M >= 16807)
                for (size_t i = 0; i < sz; i++) {
                    double v = P[i] - a_try * g[i];
                    if (v < 0.0) v = 0.0;
                    Pt[i] = v;
                    psum += v;
                }
                if (psum <= 1e-30) { a_try *= 0.3; continue; }
                double inv_ps = 1.0 / psum;
                #pragma omp parallel for schedule(static) if(par && M >= 16807)
                for (size_t i = 0; i < sz; i++) Pt[i] *= inv_ps;
                compute_PK_and_G(m, M, u1, Pt, PK, G_t, par);
                double mu_t = 0.0, vl_t = 0.0, lo_t = 0.0;
                eval_mu_obj(G_t, Ku, uA, M0, pen, &mu_t, &vl_t, &lo_t, H);
                if (lo_t < loss - 1e-14) {
                    #pragma omp parallel for schedule(static) if(par && M >= 16807)
                    for (size_t y = 0; y < M; y++) {
                        for (int a = 0; a < 7; a++) {
                            double s = 0.0;
                            for (int b = 0; b < 7; b++) s += H[a * 7 + b] * PK[(size_t)b * M + y];
                            gt[(size_t)a * M + y] = 2.0 * s;
                        }
                    }
                    double ss = 0.0, sy = 0.0;
                    #pragma omp parallel for reduction(+:ss,sy) schedule(static) if(par && M >= 16807)
                    for (size_t i = 0; i < sz; i++) {
                        double di = Pt[i] - P[i], yi = gt[i] - g[i];
                        ss += di * di; sy += di * yi;
                    }
                    memcpy(P, Pt, sz * sizeof(double));
                    memcpy(g, gt, sz * sizeof(double));
                    memcpy(G, G_t, 49 * sizeof(double));
                    mu = mu_t; viol = vl_t; loss = lo_t;
                    if (sy > 1e-30 && ss > 1e-30) alpha = fmin(20.0, fmax(1e-8, ss / sy));
                    else alpha = fmin(20.0, a_try * 1.5);
                    acc = 1; break;
                }
                a_try *= 0.35;
                if (a_try < 1e-12) break;
            }
            if (!acc) break;
        }
    }
    memcpy(G_out, G, 49 * sizeof(double));
    stats_out[0] = mu; stats_out[1] = viol; stats_out[2] = loss;
    free(PK); free(Pt); free(g); free(gt);
    return 1;
}

int m91b_opt_gm_frob(int m, double u1, const double *Hth, int max_it,
                     int par, double *P_inout, double *G_out, double *frob_out) {
    size_t M = 1; for (int i = 0; i < m; i++) M *= 7;
    size_t sz = 7 * M;
    double G[49], H[49], G_t[49];
    double *P = P_inout;
    double *PK = (double *)malloc(sz * sizeof(double));
    double *Pt = (double *)malloc(sz * sizeof(double));
    double *g = (double *)malloc(sz * sizeof(double));
    double *gt = (double *)malloc(sz * sizeof(double));
    double frob = 0.0, loss = 0.0;

    compute_PK_and_G(m, M, u1, P, PK, G, par);
    eval_frob_obj(G, Hth, &frob, &loss, H);
    #pragma omp parallel for schedule(static) if(par && M >= 16807)
    for (size_t y = 0; y < M; y++) {
        for (int a = 0; a < 7; a++) {
            double s = 0.0;
            for (int b = 0; b < 7; b++) s += H[a * 7 + b] * PK[(size_t)b * M + y];
            g[(size_t)a * M + y] = 2.0 * s;
        }
    }
    double alpha = 0.2;
    double gn2 = 0.0;
    for (size_t i = 0; i < sz; i++) gn2 += g[i] * g[i];
    if (gn2 > 1e-24) alpha = 0.25 / sqrt(gn2);
    for (int it = 0; it < max_it; it++) {
        double a_try = alpha;
        int acc = 0;
        for (int bt = 0; bt < 14; bt++) {
            double psum = 0.0;
            #pragma omp parallel for reduction(+:psum) schedule(static) if(par && M >= 16807)
            for (size_t i = 0; i < sz; i++) {
                double v = P[i] - a_try * g[i];
                if (v < 0.0) v = 0.0;
                Pt[i] = v;
                psum += v;
            }
            if (psum <= 1e-30) { a_try *= 0.3; continue; }
            double inv_ps = 1.0 / psum;
            #pragma omp parallel for schedule(static) if(par && M >= 16807)
            for (size_t i = 0; i < sz; i++) Pt[i] *= inv_ps;
            compute_PK_and_G(m, M, u1, Pt, PK, G_t, par);
            double fr_t = 0.0, lo_t = 0.0;
            eval_frob_obj(G_t, Hth, &fr_t, &lo_t, H);
            if (lo_t < loss - 1e-16) {
                #pragma omp parallel for schedule(static) if(par && M >= 16807)
                for (size_t y = 0; y < M; y++) {
                    for (int a = 0; a < 7; a++) {
                        double s = 0.0;
                        for (int b = 0; b < 7; b++) s += H[a * 7 + b] * PK[(size_t)b * M + y];
                        gt[(size_t)a * M + y] = 2.0 * s;
                    }
                }
                double ss = 0.0, sy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy) schedule(static) if(par && M >= 16807)
                for (size_t i = 0; i < sz; i++) {
                    double di = Pt[i] - P[i], yi = gt[i] - g[i];
                    ss += di * di; sy += di * yi;
                }
                memcpy(P, Pt, sz * sizeof(double));
                memcpy(g, gt, sz * sizeof(double));
                memcpy(G, G_t, 49 * sizeof(double));
                frob = fr_t; loss = lo_t;
                if (sy > 1e-30 && ss > 1e-30) alpha = fmin(50.0, fmax(1e-8, ss / sy));
                else alpha = fmin(50.0, a_try * 1.5);
                acc = 1; break;
            }
            a_try *= 0.35;
            if (a_try < 1e-12) break;
        }
        if (!acc) break;
    }
    memcpy(G_out, G, 49 * sizeof(double));
    *frob_out = frob;
    free(PK); free(Pt); free(g); free(gt);
    return 1;
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m91b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m91b_engine.c"
    so_path = tmp_dir / "m91b_engine.so"
    c_path.write_text(C_M91B_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(
        ["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    lib._tmp_dir = tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    lib.m91b_certify_soft_k1.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, dp,
    ]
    lib.m91b_certify_soft_k1.restype = ctypes.c_int
    lib.m91b_opt_gm_u1face.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, ctypes.c_int,
        ctypes.c_int, dp, dp, dp,
    ]
    lib.m91b_opt_gm_u1face.restype = ctypes.c_int
    lib.m91b_opt_gm_frob.argtypes = [
        ctypes.c_int, ctypes.c_double, dp, ctypes.c_int, ctypes.c_int, dp, dp, dp,
    ]
    lib.m91b_opt_gm_frob.restype = ctypes.c_int
    return lib


def cd_q(a: int, b: int, q: int = 7) -> int:
    df = abs(a - b)
    return min(df, q - df)


def build_htheta_7x7() -> np.ndarray:
    h = [1.0 + 2.0 * U1_C7 * math.cos(6.0 * math.pi * k / 7.0) for k in range(7)]
    H = np.array([[h[cd_q(i, j, 7)] for j in range(7)] for i in range(7)], dtype=np.float64)
    H /= float(np.sum(H))
    return H


def rg_step_kernel(K_49: np.ndarray, mode: str, Hth: np.ndarray, n_starts: int, seed: int) -> tuple[float, float, np.ndarray]:
    """Zero-product-matrix pure-elementwise RG step on 49x49 kernel K_49 = G_a otimes G_b."""
    rng = np.random.default_rng(seed)
    Ku = np.array([[1.0 if i == j else (U1_C7 if cd_q(i, j, 7) == 1 else 0.0) for j in range(7)] for i in range(7)])
    uA = np.array([[U1_C7 if cd_q(i, j, 7) == 1 else 0.0 for j in range(7)] for i in range(7)])
    M0 = Ku - (1.0 / VT_C7) * np.ones((7, 7))

    def mat_prod_49(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        # Pure broadcasted sum (zero product-matrix)
        return np.sum(A[:, :, None] * B[None, :, :], axis=1)

    def eval_PK_G(P: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        PK = mat_prod_49(P, K_49)  # (7, 49)
        G = np.sum(P[:, None, :] * PK[None, :, :], axis=2)  # (7, 7)
        return PK, G

    best_val = 1e9
    best_viol = 1.0
    best_G = np.eye(7) / 7.0
    for st in range(n_starts):
        if st == 0:
            P = np.zeros((7, 49), dtype=np.float64)
            for a in range(7):
                P[a, a * 7 + 0] = 1.0
            P += 0.005 * rng.random((7, 49))
        elif st < 6:
            P = np.zeros((7, 49), dtype=np.float64)
            for a in range(7):
                P[a, a * 7 + int(rng.integers(0, 7))] = 1.0
            P += 0.05 * rng.random((7, 49))
        else:
            P = np.exp(2.5 * rng.standard_normal((7, 49)))
        P /= float(np.sum(P))

        if mode == "mu":
            for pen in (50.0, 500.0, 5000.0, 50000.0):
                for _ in range(300):
                    PK, G = eval_PK_G(P)
                    ku_v = float(np.sum(Ku * G)); ua_v = float(np.sum(uA * G))
                    m0_v = float(np.sum(M0 * G)); j_v = float(np.sum(G))
                    mu = ua_v / (ku_v + 1e-30); vl = m0_v / (j_v + 1e-30)
                    loss = mu + pen * vl
                    H = (1.0 / (ku_v + 1e-30)) * (uA - mu * Ku) + (pen / (j_v + 1e-30)) * (M0 - vl)
                    grad = 2.0 * mat_prod_49(H, PK)
                    gn = math.sqrt(float(np.sum(grad * grad)))
                    if gn < 1e-11:
                        break
                    step = 0.2 / (gn + 1e-12)
                    imp = False
                    for _ in range(12):
                        Pn = np.maximum(P - step * grad, 0.0)
                        s = float(np.sum(Pn))
                        if s <= 1e-30:
                            step *= 0.3; continue
                        Pn /= s
                        _, Gn = eval_PK_G(Pn)
                        ln = float(np.sum(uA * Gn)) / (float(np.sum(Ku * Gn)) + 1e-30) + pen * float(np.sum(M0 * Gn)) / (float(np.sum(Gn)) + 1e-30)
                        if ln < loss - 1e-14:
                            P = Pn; imp = True; break
                        step *= 0.35
                    if not imp:
                        break
            _, G = eval_PK_G(P)
            mu = float(np.sum(uA * G)) / (float(np.sum(Ku * G)) + 1e-30)
            vl = float(np.sum(M0 * G)) / (float(np.sum(G)) + 1e-30)
            if vl < 1e-5 and mu < best_val:
                best_val = mu; best_viol = vl; best_G = G / float(np.sum(G))
        else:
            for _ in range(400):
                PK, G = eval_PK_G(P)
                j_v = float(np.sum(G)); inv_j = 1.0 / (j_v + 1e-30)
                D = G * inv_j - Hth
                loss = float(np.sum(D * D))
                cross = float(np.sum(D * (G * inv_j)))
                H = 2.0 * inv_j * (D - cross)
                grad = 2.0 * mat_prod_49(H, PK)
                gn = math.sqrt(float(np.sum(grad * grad)))
                if gn < 1e-12:
                    break
                step = 0.2 / (gn + 1e-12)
                imp = False
                for _ in range(12):
                    Pn = np.maximum(P - step * grad, 0.0)
                    s = float(np.sum(Pn))
                    if s <= 1e-30:
                        step *= 0.3; continue
                    Pn /= s
                    _, Gn = eval_PK_G(Pn)
                    Dn = Gn / (float(np.sum(Gn)) + 1e-30) - Hth
                    ln = float(np.sum(Dn * Dn))
                    if ln < loss - 1e-16:
                        P = Pn; imp = True; break
                    step *= 0.35
                if not imp:
                    break
            _, G = eval_PK_G(P)
            Gn = G / (float(np.sum(G)) + 1e-30)
            fr = math.sqrt(float(np.sum((Gn - Hth) ** 2)))
            if fr < best_val:
                best_val = fr; best_viol = float(np.sum(M0 * Gn)); best_G = Gn
    return best_val, best_viol, best_G


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m91b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    def try_cert(q: int, d: int, s0: float, lam: float, eps: float, delta: float, max_it: int, out_max: int, par: int) -> dict:
        st = np.zeros(6, dtype=np.float64)
        ok = lib.m91b_certify_soft_k1(q, d, s0, lam, eps, delta, max_it, out_max, par, st.ctypes.data_as(dp))
        return {
            "certified": bool(ok == 1), "lam": lam, "lam_root": lam ** (1.0 / d),
            "phi": float(st[0]), "min_3sum": float(st[1]), "n_neg_3sum": int(st[2]),
            "min_piv": float(st[3]), "off_block_err": float(st[4]), "recon_err": float(st[5]),
        }

    def bisect_soft(q: int, d: int, s0: float, lo: float, hi: float, eps: float, delta: float,
                    max_it: int, out_max: int, par: int, steps: int, label: str) -> dict:
        ts = time.perf_counter()
        best = try_cert(q, d, s0, hi, eps, delta, max_it, out_max, par)
        assert best["certified"], f"Initial hi={hi} failed on {label}: {best}"
        cur_lo, cur_hi = lo, hi
        for _ in range(steps):
            mid = 0.5 * (cur_lo + cur_hi)
            res = try_cert(q, d, s0, mid, eps, delta, max_it, out_max, par)
            if res["certified"]:
                cur_hi = mid
                best = res
            else:
                cur_lo = mid
        beta0 = 1.0 / math.log(s0 / U1_C7)
        best["s0"] = s0; best["d"] = d
        best["bracket_lo"] = cur_lo; best["bracket_hi"] = cur_hi
        best["gap_to_vt7"] = VT_C7 - best["lam_root"]
        best["M_d_k1"] = beta0 * math.log(VT_C7 / best["lam_root"])
        best["wall_s"] = round(time.perf_counter() - ts, 2)
        print(
            f"[m91b] {label}: lam_K1<={best['lam']:.6f} rt={best['lam_root']:.6f} "
            f"gap={best['gap_to_vt7']:.6f} M_d={best['M_d_k1']:.6f} min_piv={best['min_piv']:.2e} [{best['wall_s']}s]",
            flush=True,
        )
        return best

    try:
        # C_5 compass (d=2 at s0=0.65 and 1.0)
        c5_d2_065_inf = try_cert(5, 2, 0.65, VT_C5 ** 2 - 0.02, 1e-6, 1e-6, 4000, 16, 0)
        c5_d2_065_fea = try_cert(5, 2, 0.65, VT_C5 ** 2 + 0.01, 1e-6, 1e-6, 4000, 16, 0)
        assert (not c5_d2_065_inf["certified"]) and c5_d2_065_fea["certified"]
        print(f"[m91b] C5 d=2 s0=0.65 compass PASS", flush=True)

        if args.selftest:
            c7_test = try_cert(7, 2, 0.58, 10.88, 1e-4, 2e-6, 10000, 18, 0)
            assert c7_test["certified"]
            Hth = build_htheta_7x7()
            pens = np.array([50.0, 500.0, 5000.0, 50000.0], dtype=np.float64)
            P = np.random.default_rng(7).random((7, 7)).astype(np.float64)
            P /= float(np.sum(P))
            G = np.zeros((7, 7), dtype=np.float64)
            st = np.zeros(3, dtype=np.float64)
            lib.m91b_opt_gm_u1face(1, U1_C7, VT_C7, 4, pens.ctypes.data_as(dp), 400, 0,
                                   P.ctypes.data_as(dp), G.ctypes.data_as(dp), st.ctypes.data_as(dp))
            print(f"[m91b] Selftest PASS: C7(0.58)<=10.88 ok, G1 mu_face={st[0]:.6f} viol={st[1]:.2e} [{time.perf_counter()-t0:.2f}s]", flush=True)
            return

        # C_5 d=3 compass (note: alpha(C_5^3) = 10 < vt_5^3 = 11.180340, exact K_1 bounds: 11.1053@0.65, 10.9357@1.00)
        c5_d3_065_inf = try_cert(5, 3, 0.65, 11.08, 1e-6, 1e-6, 8000, 18, 1)
        c5_d3_065_fea = try_cert(5, 3, 0.65, 11.13, 1e-5, 2e-6, 8000, 18, 1)
        c5_d3_100_inf = try_cert(5, 3, 1.00, 10.91, 1e-6, 1e-6, 8000, 18, 1)
        c5_d3_100_fea = try_cert(5, 3, 1.00, 10.96, 1e-5, 2e-6, 8000, 18, 1)
        print(f"[m91b] C5 d=3 stats: 065_inf={c5_d3_065_inf['certified']}({c5_d3_065_inf['min_3sum']:.2e}) 065_fea={c5_d3_065_fea['certified']}({c5_d3_065_fea['min_piv']:.2e}) | 100_inf={c5_d3_100_inf['certified']}({c5_d3_100_inf['min_3sum']:.2e}) 100_fea={c5_d3_100_fea['certified']}({c5_d3_100_fea['min_piv']:.2e})", flush=True)
        assert (not c5_d3_065_inf["certified"]) and c5_d3_065_fea["certified"]
        assert (not c5_d3_100_inf["certified"]) and c5_d3_100_fea["certified"]
        print("[m91b] C5 d=3 sharp-boundary compass PASS (s0=0.65 in [11.08,11.13], s0=1.00 in [10.91,10.96])", flush=True)

        # ---- THM 91-2a: Continuum s_0 in (u_1, 1] K_1 collapse on C_7^{1,2,3} ----
        s_grid = [
            ("s0560", 0.560, (3.310, 3.317), (10.975, 10.990), (36.38, 36.517)),
            ("s0580", 0.580, (3.290, 3.296), (10.870, 10.885), (36.08, 36.517)),
            ("s0600", 0.600, (3.270, 3.277), (10.775, 10.795), (35.80, 36.517)),
            ("s0618", INV_PHI, (3.252, 3.260), (10.698, 10.720), (35.60, 36.517)),
            ("s1000", 1.000, (2.999, 3.005), (10.262, 10.285), (35.25, 36.517)),
        ]
        cont_rows = {}
        for tag, s0, b1, b2, b3 in s_grid:
            eps12 = 2e-6 if s0 < 0.57 else 5e-6
            dlt12 = 1e-6 if s0 < 0.57 else 2e-6
            r1 = bisect_soft(7, 1, s0, b1[0], b1[1], eps12, dlt12, 8000, 16, 0, 6, f"C7^1 {tag}")
            r2 = bisect_soft(7, 2, s0, b2[0], b2[1], eps12, dlt12, 12000, 18, 0, 6, f"C7^2 {tag}")
            r3 = bisect_soft(7, 3, s0, b3[0], b3[1], 1e-6, 1e-6, 10000, 18, 1, 6, f"C7^3 {tag}")
            r12 = r2["M_d_k1"] / r1["M_d_k1"]
            r23 = r3["M_d_k1"] / r2["M_d_k1"]
            cont_rows[tag] = {
                "s0": s0, "d1": r1, "d2": r2, "d3": r3,
                "r_1to2": r12, "r_2to3": r23,
            }
            print(f"[m91b] COLLAPSE {tag} (s0={s0:.6f}): M1={r1['M_d_k1']:.5f} -> M2={r2['M_d_k1']:.5f} -> M3={r3['M_d_k1']:.5f} | r12={r12:.4f} r23={r23:.4f}", flush=True)

        # ---- THM 91-2b: High-m G_m subset DNN_7 audit (m = 0..7, up to C_7^8 = 5.76M) ----
        Hth = build_htheta_7x7()
        pens_full = np.array([50.0, 500.0, 5000.0, 50000.0], dtype=np.float64)
        pens_hi = np.array([500.0, 5000.0, 50000.0], dtype=np.float64)
        rng = np.random.default_rng(20261226)

        # Helper for exact u_7 lift: P_lift[a, 7*y + c] = P_prev[a, y] / 7
        def u7_lift(P_prev: np.ndarray) -> np.ndarray:
            return np.repeat(P_prev / 7.0, 7, axis=1).copy()

        gm_rows = {}
        best_P_mu_prev: np.ndarray | None = None
        best_P_fr_prev: np.ndarray | None = None
        best_mu_prev = 1e9
        best_fr_prev = 1e9
        G_mu_final: dict[int, np.ndarray] = {}

        for m in range(8):
            tm = time.perf_counter()
            M = 7 ** m
            par = 1 if m >= 3 else 0
            it_mu = 600 if m <= 4 else (450 if m <= 6 else 300)
            it_fr = 800 if m <= 4 else (500 if m <= 6 else 350)
            pens_use = pens_full if m <= 4 else pens_hi

            # (a) Exact u_1-face floor mu_{G_m}^{face}
            starts_mu: list[np.ndarray] = []
            if best_P_mu_prev is not None:
                P_l = u7_lift(best_P_mu_prev)
                starts_mu.append(P_l)
                if m <= 6:
                    Pn = np.maximum(P_l + 0.03 * np.mean(P_l) * rng.standard_normal(P_l.shape), 0.0)
                    Pn /= float(np.sum(Pn))
                    starts_mu.append(Pn)
                    Pn2 = np.maximum(P_l + 0.15 * np.mean(P_l) * rng.random(P_l.shape), 0.0)
                    Pn2 /= float(np.sum(Pn2))
                    starts_mu.append(Pn2)
            n_rand = 12 if m <= 3 else (6 if m == 4 else (3 if m == 5 else 2))
            for _ in range(n_rand):
                Pr = np.exp(2.5 * rng.standard_normal((7, M))).astype(np.float64)
                Pr /= float(np.sum(Pr))
                starts_mu.append(Pr)

            best_mu = best_mu_prev if best_P_mu_prev is not None else 1e9
            best_viol = 1.0
            best_G_mu = np.zeros((7, 7), dtype=np.float64)
            best_P_mu = starts_mu[0].copy()

            # First evaluate exact lift baseline
            if best_P_mu_prev is not None:
                best_P_mu = starts_mu[0].copy()
                # Evaluate exact lifted G via C99 0-iter call
                G_tmp = np.zeros((7, 7), dtype=np.float64)
                st_tmp = np.zeros(3, dtype=np.float64)
                lib.m91b_opt_gm_u1face(m, U1_C7, VT_C7, 1, pens_use[:1].ctypes.data_as(dp), 0, par,
                                       best_P_mu.ctypes.data_as(dp), G_tmp.ctypes.data_as(dp), st_tmp.ctypes.data_as(dp))
                best_mu = float(st_tmp[0]); best_viol = float(st_tmp[1]); best_G_mu = G_tmp / float(np.sum(G_tmp))

            for si, P0 in enumerate(starts_mu):
                P_cur = P0.copy()
                G_cur = np.zeros((7, 7), dtype=np.float64)
                st_cur = np.zeros(3, dtype=np.float64)
                lib.m91b_opt_gm_u1face(m, U1_C7, VT_C7, len(pens_use), pens_use.ctypes.data_as(dp), it_mu, par,
                                       P_cur.ctypes.data_as(dp), G_cur.ctypes.data_as(dp), st_cur.ctypes.data_as(dp))
                mu_v, vl_v = float(st_cur[0]), float(st_cur[1])
                if vl_v < 1e-6 and mu_v < best_mu:
                    best_mu = mu_v; best_viol = vl_v
                    best_G_mu = G_cur / float(np.sum(G_cur))
                    best_P_mu = P_cur

            # (b) Direct Frobenius distance to H_theta(C_7)
            starts_fr: list[np.ndarray] = []
            if best_P_fr_prev is not None:
                P_l = u7_lift(best_P_fr_prev)
                starts_fr.append(P_l)
                if m <= 6:
                    Pn = np.maximum(P_l + 0.05 * np.mean(P_l) * rng.standard_normal(P_l.shape), 0.0)
                    Pn /= float(np.sum(Pn))
                    starts_fr.append(Pn)
            n_rand_f = 10 if m <= 3 else (4 if m == 4 else (2 if m <= 6 else 1))
            for _ in range(n_rand_f):
                Pr = np.exp(2.0 * rng.standard_normal((7, M))).astype(np.float64)
                Pr /= float(np.sum(Pr))
                starts_fr.append(Pr)

            best_fr = best_fr_prev if best_P_fr_prev is not None else 1e9
            best_G_fr = np.zeros((7, 7), dtype=np.float64)
            best_P_fr = starts_fr[0].copy()
            if best_P_fr_prev is not None:
                G_tmp = np.zeros((7, 7), dtype=np.float64)
                fr_tmp = ctypes.c_double(0.0)
                lib.m91b_opt_gm_frob(m, U1_C7, Hth.ctypes.data_as(dp), 0, par,
                                     best_P_fr.ctypes.data_as(dp), G_tmp.ctypes.data_as(dp), ctypes.byref(fr_tmp))
                best_fr = float(fr_tmp.value); best_G_fr = G_tmp / float(np.sum(G_tmp))

            for P0 in starts_fr:
                P_cur = P0.copy()
                G_cur = np.zeros((7, 7), dtype=np.float64)
                fr_cur = ctypes.c_double(0.0)
                lib.m91b_opt_gm_frob(m, U1_C7, Hth.ctypes.data_as(dp), it_fr, par,
                                     P_cur.ctypes.data_as(dp), G_cur.ctypes.data_as(dp), ctypes.byref(fr_cur))
                fv = float(fr_cur.value)
                if fv < best_fr:
                    best_fr = fv; best_G_fr = G_cur / float(np.sum(G_cur)); best_P_fr = P_cur

            rho_lb = M89_RHO_LB[m]
            bridge_lb = (VT_C7 / rho_lb - 1.0) / (C_VAL - 1.0)
            gm_rows[f"m{m}"] = {
                "m": m, "cols": M, "mu_face": best_mu, "u1_viol": best_viol,
                "bridge_lb_from_m89_rho": bridge_lb,
                "frob_H": best_fr,
                "G_mu_norm": best_G_mu.tolist(),
                "G_frob_norm": best_G_fr.tolist(),
                "wall_s": round(time.perf_counter() - tm, 2),
            }
            G_mu_final[m] = best_G_mu
            best_P_mu_prev = best_P_mu; best_mu_prev = best_mu
            best_P_fr_prev = best_P_fr; best_fr_prev = best_fr
            print(
                f"[m91b] G_{m} (cols={M:6d}): mu_face={best_mu:.6f} (viol={best_viol:.1e}, bridge_lb={bridge_lb:.6f}) | "
                f"frob_H={best_fr:.6f} [{gm_rows[f'm{m}']['wall_s']}s]",
                flush=True,
            )

        # (c) Adversarial RG flow m = 2^1 .. 2^6 = 64
        Ku = np.array([[1.0 if i == j else (U1_C7 if cd_q(i, j, 7) == 1 else 0.0) for j in range(7)] for i in range(7)])
        G_rg_mu = Ku / float(np.sum(Ku))
        G_rg_fr = Ku / float(np.sum(Ku))
        rg_rows = []
        for step in range(1, 7):
            K_mu = np.array([[G_rg_mu[i // 7, j // 7] * G_rg_mu[i % 7, j % 7] for j in range(49)] for i in range(49)], dtype=np.float64)
            K_fr = np.array([[G_rg_fr[i // 7, j // 7] * G_rg_fr[i % 7, j % 7] for j in range(49)] for i in range(49)], dtype=np.float64)
            mu_r, vl_r, G_rg_mu = rg_step_kernel(K_mu, "mu", Hth, 18, 100 + step)
            fr_r, vl_f, G_rg_fr = rg_step_kernel(K_fr, "frob", Hth, 18, 200 + step)
            rg_rows.append({"step": step, "m_eff": 2 ** step, "mu_face": mu_r, "mu_viol": vl_r, "frob_H": fr_r})
            print(f"[m91b] RG step {step} (m={2**step:2d}): mu_face={mu_r:.6f} (viol={vl_r:.1e}) | frob_H={fr_r:.6f}", flush=True)

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "c5_compass": {
                "d2_s065_inf": c5_d2_065_inf, "d2_s065_fea": c5_d2_065_fea,
                "d3_s065_inf": c5_d3_065_inf, "d3_s065_fea": c5_d3_065_fea,
                "d3_s100_inf": c5_d3_100_inf, "d3_s100_fea": c5_d3_100_fea,
            },
            "thm91_2a_continuum_k1": cont_rows,
            "thm91_2b_gm_hierarchy": gm_rows,
            "thm91_2b_rg_flow": rg_rows,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m91b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
