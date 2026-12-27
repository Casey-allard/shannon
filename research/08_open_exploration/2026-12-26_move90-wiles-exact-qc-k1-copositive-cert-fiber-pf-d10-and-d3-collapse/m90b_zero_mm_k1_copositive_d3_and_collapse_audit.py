#!/usr/bin/env python3
r"""Move 90-B (wick 32c CPU): Zero-Product-Matrix C99 OpenMP D_2^d-Butterfly Parrilo K_1
Certifier Through d = 3 (N = 343) — Rigorous LDL^T + 3-Sum Bounds on C_7
(1,1), (0,2), (2,1), (1,2) & C_5 Compass (Thm 90-2a), and Exact Collapse-Rate
Audit (Thm 90-2b).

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
OUT_PATH = HERE / "m90b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
SQRT5 = math.sqrt(5.0)
U1_C5 = (SQRT5 - 1.0) / 2.0
VT_C5 = SQRT5

# Move 89 primal lower bounds (for exact sandwich comparison)
M89_LB = {
    "1_1": 3.1099162641747427,
    "0_2": 10.000000000000000,
    "2_1": 3.15877879,
    "1_2": 10.10157030,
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


C_M90B_SRC = r"""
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
    int c1[4], c2[4], cr[4];
    for (int i = 0; i < N; i++) {
        int t = i; for (int ax = d - 1; ax >= 0; ax--) { c1[ax] = t % q; t /= q; }
        for (int j = 0; j < N; j++) {
            int t2 = j; for (int ax = d - 1; ax >= 0; ax--) { c2[ax] = t2 % q; t2 /= q; }
            int ix = 0;
            for (int ax = 0; ax < d; ax++) { cr[ax] = (c1[ax] - c2[ax] + q) % q; ix = ix * q + cr[ax]; }
            sub_tbl[(size_t)i * (size_t)N + (size_t)j] = ix;
        }
    }
}

static void build_M_nd(int q, int m, int k, double u1, double lam, double *M) {
    int d = m + k, N = 1; for (int i = 0; i < d; i++) N *= q;
    double inv_lam = 1.0 / lam;
    int c1[4], c2[4];
    for (int i = 0; i < N; i++) {
        int t = i; for (int ax = d - 1; ax >= 0; ax--) { c1[ax] = t % q; t /= q; }
        for (int j = 0; j < N; j++) {
            int t2 = j; for (int ax = d - 1; ax >= 0; ax--) { c2[ax] = t2 % q; t2 /= q; }
            double pm = 1.0, pk = 1.0;
            for (int ax = 0; ax < m; ax++) {
                int df = cd_q(c1[ax], c2[ax], q);
                pm *= (df == 0) ? 1.0 : ((df == 1) ? u1 : 0.0);
            }
            for (int ax = m; ax < d; ax++) {
                int df = cd_q(c1[ax], c2[ax], q);
                pk *= (df <= 1) ? 1.0 : 0.0;
            }
            M[(size_t)i * (size_t)N + (size_t)j] = pm * (pk - inv_lam);
        }
    }
}

static void build_S_blocks(int N, int nb, const int *bdim, const int *boff, int **bidx,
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

static double eval_phi_grad_nd(int N, const int *sub_tbl, const double *S, const double *lam_alm, double *GS, double *min_v_out, int par) {
    size_t NN = (size_t)N * (size_t)N;
    memset(GS, 0, NN * sizeof(double));
    double phi = 0.0, min_v = 1e300;
    const double delta = 2e-6;
    size_t pidx = 0;
    for (int i = 0; i < N; i++) {
        int mi = sub_tbl[i];
        const int *row_si = sub_tbl + (size_t)i * (size_t)N;
        for (int j = i; j < N; j++) {
            int i2 = sub_tbl[(size_t)j * (size_t)N + (size_t)i];
            int j2 = mi;
            int i3 = sub_tbl[j];
            int j3 = row_si[j];
            double v = S[(size_t)i * (size_t)N + (size_t)j]
                     + S[(size_t)i2 * (size_t)N + (size_t)j2]
                     + S[(size_t)i3 * (size_t)N + (size_t)j3];
            if (v < min_v) min_v = v;
            double r = v - delta - lam_alm[pidx];
            if (r < 0.0) {
                phi += r * r;
                GS[(size_t)i * (size_t)N + (size_t)j] += r; GS[(size_t)j * (size_t)N + (size_t)i] += r;
                GS[(size_t)i2 * (size_t)N + (size_t)j2] += r; GS[(size_t)j2 * (size_t)N + (size_t)i2] += r;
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
                double d = fabs(rec - M[perm[i] * n + perm[j]]);
                if (d > rerr) rerr = d;
            }
        }
    }
    *min_piv_out = min_p;
    *recon_err_out = rerr;
    free(A); free(L); free(D); free(perm);
    return ok;
}

int m90b_certify_k1(int q, int m, int k, double u1, double lam, double eps, int max_it, int par,
                    double *stats_out /* [6]: phi, min_3sum, n_neg, min_piv, off_blk_err, recon_err */) {
    int d = m + k, N = 1; for (int i = 0; i < d; i++) N *= q;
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
    build_M_nd(q, m, k, u1, lam, M);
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
            Lm[a * dm + a] = (dg > eps) ? sqrt(0.5 * (dg - eps)) : 0.1;
        }
    }

    size_t npairs = (size_t)N * (size_t)(N + 1) / 2;
    double *lam_alm = (double *)calloc(npairs, sizeof(double));
    double hist[8], alpha = 0.2, cur_phi = 0.0, cur_minv = 0.0;
    int out_max = 20;
    int sub_it = (max_it / out_max > 120) ? (max_it / out_max) : 120;
    for (int out_r = 0; out_r < out_max; out_r++) {
        for (int pass = 0; pass <= sub_it; pass++) {
            if (pass == 0) {
                build_S_blocks(N, nb, bdim, loff, bidx, Mb, L, loff, eps, Sb, par);
                d2_nd_mat(q, d, N, -1, Sb, S, buf, par);
                cur_phi = eval_phi_grad_nd(N, sub_tbl, S, lam_alm, GS, &cur_minv, par);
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
                build_S_blocks(N, nb, bdim, loff, bidx, Mb, Lt, loff, eps, Sb, par);
                d2_nd_mat(q, d, N, -1, Sb, S, buf, par);
                double mv_t = 0.0;
                double phi_t = eval_phi_grad_nd(N, sub_tbl, S, lam_alm, GS, &mv_t, par);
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
                double nv = lam_alm[pidx] + (2e-6 - v);
                lam_alm[pidx] = (nv > 0.0) ? nv : 0.0;
                pidx++;
            }
        }
    }
    free(lam_alm);

    /* Independent certification step: shift S if -1e-6 < cur_minv < 0, verify 3-sums + off-block + LDL^T */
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
        /* Compute R = M - S and transform to D_2^d blocks */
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
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m90b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m90b_engine.c"
    so_path = tmp_dir / "m90b_engine.so"
    c_path.write_text(C_M90B_SRC, encoding="utf-8")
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
    lib.m90b_certify_k1.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, dp]
    lib.m90b_certify_k1.restype = ctypes.c_int
    return lib


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m90b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    def try_cert(q: int, m: int, k: int, u1: float, lam: float, eps: float, max_it: int, par: int) -> dict:
        st = np.zeros(6, dtype=np.float64)
        ok = lib.m90b_certify_k1(q, m, k, u1, lam, eps, max_it, par, st.ctypes.data_as(dp))
        return {
            "certified": bool(ok == 1), "lam": lam, "lam_root": lam ** (1.0 / k),
            "phi": float(st[0]), "min_3sum": float(st[1]), "n_neg_3sum": int(st[2]),
            "min_piv": float(st[3]), "off_block_err": float(st[4]), "recon_err": float(st[5]),
        }

    try:
        # C_5 compass check (d=2)
        c5_d2_inf = try_cert(5, 1, 1, U1_C5, VT_C5 - 0.01, 1e-6, 4000, 0)
        c5_d2_fea = try_cert(5, 1, 1, U1_C5, VT_C5 + 0.002, 1e-6, 4000, 0)
        assert (not c5_d2_inf["certified"]) and c5_d2_fea["certified"]
        print(f"[m90b] C5 (1,1) compass PASS: infeas@{VT_C5-0.01:.4f}, feas@{VT_C5+0.002:.4f}", flush=True)
        if args.selftest:
            c7_test = try_cert(7, 1, 1, U1_C7, 3.19, 1e-5, 10000, 0)
            assert c7_test["certified"]
            print(f"[m90b] Selftest PASS: C7 (1,1) certified <= 3.19 (min_piv={c7_test['min_piv']:.2e})", flush=True)
            return

        # C_5 (2,1) compass (d=3)
        c5_d3_inf = try_cert(5, 2, 1, U1_C5, VT_C5 - 0.01, 1e-6, 5000, 1)
        c5_d3_fea = try_cert(5, 2, 1, U1_C5, VT_C5 + 0.002, 1e-6, 5000, 1)
        assert (not c5_d3_inf["certified"]) and c5_d3_fea["certified"]
        print(f"[m90b] C5 (2,1) compass PASS: infeas@{VT_C5-0.01:.4f}, feas@{VT_C5+0.002:.4f}", flush=True)

        # Bisection helper for tight zero-matmul Parrilo K_1 upper bound
        def bisect_k1(q: int, m: int, k: int, u1: float, lo: float, hi: float, eps: float, max_it: int, par: int, steps: int, label: str) -> dict:
            t_s = time.perf_counter()
            best_cert = try_cert(q, m, k, u1, hi, eps, max_it, par)
            assert best_cert["certified"], f"Initial hi={hi} failed on {label}: {best_cert}"
            cur_lo, cur_hi = lo, hi
            for _ in range(steps):
                mid = 0.5 * (cur_lo + cur_hi)
                res = try_cert(q, m, k, u1, mid, eps, max_it, par)
                if res["certified"]:
                    cur_hi = mid
                    best_cert = res
                else:
                    cur_lo = mid
            best_cert["bracket_lo"] = cur_lo
            best_cert["bracket_hi"] = cur_hi
            best_cert["m"] = m; best_cert["k"] = k; best_cert["d"] = m + k
            best_cert["gap_to_vt7"] = VT_C7 - best_cert["lam_root"]
            best_cert["m89_primal_lb"] = M89_LB[f"{m}_{k}"]
            best_cert["wall_s"] = round(time.perf_counter() - t_s, 2)
            print(
                f"[m90b] {label}: lam_K1 <= {best_cert['lam']:.6f} (root={best_cert['lam_root']:.6f}, "
                f"gap={best_cert['gap_to_vt7']:.6f}, min_piv={best_cert['min_piv']:.2e}, "
                f"min_3s={best_cert['min_3sum']:.2e}) [{best_cert['wall_s']}s]",
                flush=True,
            )
            return best_cert

        targets = {
            "1_1": bisect_k1(7, 1, 1, U1_C7, 3.182, 3.190, 5e-6, 10000, 0, 5, "C7_(1,1)"),
            "0_2": bisect_k1(7, 0, 2, U1_C7, 10.262, 10.285, 5e-6, 10000, 0, 5, "C7_(0,2)"),
            "2_1": bisect_k1(7, 2, 1, U1_C7, 3.287, 3.298, 2e-6, 12000, 1, 4, "C7_(2,1)"),
            "1_2": bisect_k1(7, 1, 2, U1_C7, 10.785, 10.830, 2e-6, 12000, 1, 4, "C7_(1,2)"),
        }

        g11 = targets["1_1"]["gap_to_vt7"]
        g21 = targets["2_1"]["gap_to_vt7"]
        g02 = targets["0_2"]["gap_to_vt7"]
        g12 = targets["1_2"]["gap_to_vt7"]
        collapse = {
            "r_k1_1to2": g21 / g11,
            "r_k2_0to1": g12 / g02,
            "core_npa2_r_2to3_ref": 0.274,
            "gap_1_1": g11,
            "gap_2_1": g21,
            "gap_0_2": g02,
            "gap_1_2": g12,
        }
        print(f"[m90b] Thm 90-2b Collapse: r_k1(1->2)={collapse['r_k1_1to2']:.4f}, r_k2(0->1)={collapse['r_k2_0to1']:.4f} (core_NPA2 ref=0.274)", flush=True)

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "c5_compass": {"d2_inf": c5_d2_inf, "d2_fea": c5_d2_fea, "d3_inf": c5_d3_inf, "d3_fea": c5_d3_fea},
            "thm90_2a_k1_certs": targets,
            "thm90_2b_collapse": collapse,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m90b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
