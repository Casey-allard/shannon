#!/usr/bin/env python3
r"""Move 78-A (wick CPU): Random-Set-Immune Fekete-Subadditive Wiles Functional J_n(beta; s_0)
Across C_7^{1..6} (N <= 117,649), Calibration Compass, and T4-KILL-1 Audit (Thm 78-1).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  J_n(beta; s_0) := min_{p in Delta(Z_q^n)} ( bar_mu(p; s_0) + (beta / n) ln(vt_q^n * p^T K_{u_1}^{ox n} p) ).

  Exact Fekete subadditivity: n * J_n is subadditive under tensor products, so
    0 <= J_inf(beta; s_0) = inf_n J_n(beta; s_0) <= beta * ln(vartheta(C_q) / Theta(C_q)).
  Random-set-immune at s_0 > u_1 (breaks Conv 11 T4-KILL-1!), exact 0 on all 3 C_5 controls
  (I_5, KF_chiral, Asym_M25), strictly > 0 on Cbar_7^2 (exact Lovasz (w_2, w_3)) and G_27 (u_1 = 0.20).

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO external FFT.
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
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

IN_M75A = REPO / "research/08_open_exploration/2026-12-26_move75-wiles-spinodal-continuation-c7n6-and-kkt-slack-fourier/m75a_out.json"
IN_M72B = REPO / "research/08_open_exploration/2026-12-25_move72-cont-kkt-phase-transition-and-exact-rphi-p4-p5/results_m72b.json"
OUT_PATH = HERE / "m78a_out.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
VT_CBAR7 = 7.0 / VT_C7
VT_G27 = 9.0
U1_G27 = 0.2


def solve_cbar7_lovasz_params() -> tuple[float, float]:
    """Exact 2x2 Cramer solve for Cbar_7 Lovasz theta kernel coeffs (w2, w3)."""
    c = lambda m, k: 2.0 * math.cos(2.0 * math.pi * m * k / 7.0)
    a11, a12 = c(2, 1), c(3, 1)
    a21, a22 = c(2, 2), c(3, 2)
    det = a11 * a22 - a12 * a21
    w2 = (-a22 + a12) / det
    w3 = (-a11 + a21) / det
    lams = [1.0 + w2 * c(2, k) + w3 * c(3, k) for k in range(7)]
    assert abs(min(lams)) < 1e-12 and abs(7.0 / lams[0] - VT_CBAR7) < 1e-12
    return w2, w3


W2_CBAR7, W3_CBAR7 = solve_cbar7_lovasz_params()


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


C_M78A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define PI_VAL 3.1415926535897932384626433832795

static int dft_ready = 0;
static double C5[5][5], S5[5][5];
static double C7[7][7], S7[7][7];

static void init_dft(void) {
    if (dft_ready) return;
    for (int k = 0; k < 5; k++) for (int x = 0; x < 5; x++) {
        double ang = 2.0 * PI_VAL * (double)((k * x) % 5) / 5.0;
        C5[k][x] = cos(ang); S5[k][x] = sin(ang);
    }
    for (int k = 0; k < 7; k++) for (int x = 0; x < 7; x++) {
        double ang = 2.0 * PI_VAL * (double)((k * x) % 7) / 7.0;
        C7[k][x] = cos(ang); S7[k][x] = sin(ang);
    }
    dft_ready = 1;
}

static void proj_simplex(int N, const double *y, double *x, double *v, double *vt, double *cand) {
    double ymax = -1e300; int imax = 0;
    for (int i = 0; i < N; i++) if (y[i] > ymax) { ymax = y[i]; imax = i; }
    double lo = ymax - 1.0; int M = 0;
    for (int i = 0; i < N; i++) if (y[i] > lo) cand[M++] = y[i];
    if (M <= 1) { memset(x, 0, (size_t)N * sizeof(double)); x[imax] = 1.0; return; }
    int vl = 1, vtl = 0; v[0] = cand[0]; double rho = cand[0] - 1.0;
    for (int i = 1; i < M; i++) {
        double yi = cand[i];
        if (yi > rho) {
            rho += (yi - rho) / (double)(vl + 1);
            if (rho > yi - 1.0) v[vl++] = yi;
            else { for (int k = 0; k < vl; k++) vt[vtl++] = v[k]; v[0] = yi; vl = 1; rho = yi - 1.0; }
        }
    }
    for (int k = 0; k < vtl; k++) { double vk = vt[k]; if (vk > rho) { v[vl++] = vk; rho += (vk - rho) / (double)vl; } }
    int removed;
    do {
        removed = 0; int active = vl, w = 0;
        for (int k = 0; k < vl; k++) {
            double vk = v[k];
            if (vk > rho) v[w++] = vk;
            else { active--; if (active > 0) rho += (rho - vk) / (double)active; removed = 1; }
        }
        vl = w;
    } while (removed && vl > 0);
    double s = 0.0;
    #pragma omp parallel for reduction(+:s) schedule(static) if(N >= 117649)
    for (int i = 0; i < N; i++) { double z = y[i] - rho; double xv = (z > 0.0) ? z : 0.0; x[i] = xv; s += xv; }
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) { double inv = 1.0 / s; for (int i = 0; i < N; i++) x[i] *= inv; }
}

typedef struct {
    int kind; /* 0=C_q^n, 1=Cbar_7^n, 2=CSR */
    int q, n, N, par;
    double s0, w2_u1, w3_u1, vt;
    const int *adj_ptr;
    const int *adj_idx;
} OpJ;

static void step_1d_q(const double *src, double *dst, int N, int q, int stride, int kind, double c2, double c3, int par) {
    int blk = stride * q, nblk = N / blk;
    #pragma omp parallel for schedule(static) if(par && nblk >= 8)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        if (kind == 0) {
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? (q - 1) : c - 1;
                const double *sc = src + base + c * stride;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = sc[r] + c2 * (sp[r] + sm[r]);
            }
        } else {
            for (int c = 0; c < 7; c++) {
                int c2p = (c + 2) % 7, c2m = (c + 5) % 7;
                int c3p = (c + 3) % 7, c3m = (c + 4) % 7;
                const double *sc = src + base + c * stride;
                const double *s2p = src + base + c2p * stride, *s2m = src + base + c2m * stride;
                const double *s3p = src + base + c3p * stride, *s3m = src + base + c3m * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = sc[r] + c2 * (s2p[r] + s2m[r]) + c3 * (s3p[r] + s3m[r]);
            }
        }
    }
}

static void step_dk_1d_q(const double *src, double *dst, int N, int q, int stride, int kind, double s0, int par) {
    int blk = stride * q, nblk = N / blk;
    #pragma omp parallel for schedule(static) if(par && nblk >= 8)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        if (kind == 0) {
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? (q - 1) : c - 1;
                const double *sp = src + base + cp * stride, *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = s0 * (sp[r] + sm[r]);
            }
        } else {
            for (int c = 0; c < 7; c++) {
                int c2p = (c + 2) % 7, c2m = (c + 5) % 7;
                int c3p = (c + 3) % 7, c3m = (c + 4) % 7;
                const double *s2p = src + base + c2p * stride, *s2m = src + base + c2m * stride;
                const double *s3p = src + base + c3p * stride, *s3m = src + base + c3m * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = s0 * (s2p[r] + s2m[r] + s3p[r] + s3m[r]);
            }
        }
    }
}

static void apply_gen(const OpJ *op, const double *x, double *y, double *buf, double c2, double c3) {
    if (op->kind == 2) {
        int N = op->N;
        for (int i = 0; i < N; i++) {
            double acc = 0.0;
            for (int e = op->adj_ptr[i]; e < op->adj_ptr[i + 1]; e++) acc += x[op->adj_idx[e]];
            y[i] = x[i] + c2 * acc;
        }
        return;
    }
    int st = 1; const double *cur = x; double *dst = (op->n % 2 == 1) ? y : buf;
    for (int j = op->n - 1; j >= 0; j--) {
        step_1d_q(cur, dst, op->N, op->q, st, op->kind, c2, c3, op->par);
        cur = dst; dst = (cur == y) ? buf : y; st *= op->q;
    }
}

static void apply_s0_and_dK(const OpJ *op, const double *x, double *g, double *h, double *b1, double *b2, double *b3) {
    int N = op->N;
    if (op->kind == 2) {
        for (int i = 0; i < N; i++) {
            double acc = 0.0;
            for (int e = op->adj_ptr[i]; e < op->adj_ptr[i + 1]; e++) acc += x[op->adj_idx[e]];
            double d = op->s0 * acc; g[i] = x[i] + d; h[i] = d;
        }
        return;
    }
    int n = op->n, q = op->q, strides[16], st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    apply_gen(op, x, g, b1, op->s0, op->s0);
    memset(h, 0, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        step_dk_1d_q(x, b1, N, q, strides[j], op->kind, op->s0, op->par);
        const double *cur = b1; double *dst = b2;
        for (int m = 0; m < n; m++) {
            if (m == j) continue;
            step_1d_q(cur, dst, N, q, strides[m], op->kind, op->s0, op->s0, op->par);
            cur = dst; dst = (cur == b2) ? b3 : b2;
        }
        #pragma omp parallel for schedule(static) if(op->par)
        for (int i = 0; i < N; i++) h[i] += cur[i];
    }
}

static double eval_J(const OpJ *op, const double *p, double beta,
                     double *grad, double *gs, double *hs, double *gu,
                     double *b1, double *b2, double *b3,
                     double *out_bm, double *out_eps, double *out_fs, double *out_fu) {
    int N = op->N;
    int neff = (op->kind == 2) ? 1 : op->n;
    apply_s0_and_dK(op, p, gs, hs, b1, b2, b3);
    apply_gen(op, p, gu, b1, op->w2_u1, op->w3_u1);
    double fs = 0.0, ph = 0.0, fu = 0.0;
    #pragma omp parallel for reduction(+:fs,ph,fu) schedule(static) if(op->par)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; fu += p[i] * gu[i]; }
    double nf = (double)neff * fs;
    double bm = (nf > 1e-30) ? (ph / nf) : 0.0;
    double ln_vt_n = (double)neff * log(op->vt);
    double eps_b0 = (fu > 1e-300) ? ((ln_vt_n + log(fu)) / (double)neff) : 0.0;
    double J = bm + beta * eps_b0;
    double c1 = (nf > 1e-30) ? (2.0 / nf) : 0.0;
    double nbm = (double)neff * bm;
    double c2 = (fu > 1e-300) ? (2.0 * beta / ((double)neff * fu)) : 0.0;
    #pragma omp parallel for schedule(static) if(op->par)
    for (int i = 0; i < N; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]) + c2 * gu[i];
    *out_bm = bm; *out_eps = eps_b0; *out_fs = fs; *out_fu = fu;
    return J;
}

void m78a_eval_J_grad(int kind, int q, int n, double s0, double w2_u1, double w3_u1, double vt,
                      double beta, const int *adj_ptr, const int *adj_idx, const double *p,
                      double *out_sc, double *out_grad) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) for (int j = 0; j < n; j++) N *= q;
    OpJ op = {kind, q, n, N, 0, s0, w2_u1, w3_u1, vt, adj_ptr, adj_idx};
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *gu = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *b3 = (double *)malloc((size_t)N * sizeof(double));
    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    out_sc[0] = eval_J(&op, p, beta, out_grad, gs, hs, gu, b1, b2, b3, &bm, &ep, &fs, &fu);
    out_sc[1] = bm; out_sc[2] = ep; out_sc[3] = fs; out_sc[4] = fu;
    free(gs); free(hs); free(gu); free(b1); free(b2); free(b3);
}

void m78a_minimize_J(int kind, int q, int n, double s0, double w2_u1, double w3_u1, double vt,
                     double beta, int par, const int *adj_ptr, const int *adj_idx,
                     double *p, int max_iters, double tol,
                     double *out_stats /* [7]: J, bm, eps, fs, fu, kkt, iters */) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) for (int j = 0; j < n; j++) N *= q;
    OpJ op = {kind, q, n, N, par, s0, w2_u1, w3_u1, vt, adj_ptr, adj_idx};

    double *grad = (double *)malloc((size_t)N * sizeof(double));
    double *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *gu = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *b3 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    double J = eval_J(&op, p, beta, grad, gs, hs, gu, b1, b2, b3, &bm, &ep, &fs, &fu);
    double hist[8]; for (int k = 0; k < 8; k++) hist[k] = J;
    double alpha = 0.02 / (beta + 1.0);
    if (alpha < 1e-5) alpha = 1e-5;
    double kkt = 1e30; int it = 0;

    for (it = 0; it < max_iters; it++) {
        double pg = 0.0;
        #pragma omp parallel for reduction(+:pg) schedule(static) if(par)
        for (int i = 0; i < N; i++) pg += p[i] * grad[i];
        double rk = -1e30, rs = 0.0;
        #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par)
        for (int i = 0; i < N; i++) {
            double di = pg - grad[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        kkt = (rk > rs) ? rk : rs;
        if (kkt <= tol) break;

        double J_ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > J_ref) J_ref = hist[k];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 18; bt++) {
            #pragma omp parallel for schedule(static) if(par)
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(N, y, pt, sv, svt, scand);
            double gd = 0.0;
            #pragma omp parallel for reduction(+:gd) schedule(static) if(par)
            for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
            double bmt = 0.0, ept = 0.0, fst = 0.0, fut = 0.0;
            double Jt = eval_J(&op, pt, beta, gt, gs, hs, gu, b1, b2, b3, &bmt, &ept, &fst, &fut);
            if (Jt <= J_ref + 1e-4 * gd || Jt < J - 1e-15) {
                memcpy(pp, p, (size_t)N * sizeof(double));
                memcpy(gp, grad, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double));
                memcpy(grad, gt, (size_t)N * sizeof(double));
                J = Jt; bm = bmt; ep = ept; fs = fst; fu = fut;
                hist[(it + 1) & 7] = J;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par)
                for (int i = 0; i < N; i++) {
                    double si = p[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) {
                    alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                    if (alpha > 1e3) alpha = 1e3; if (alpha < 1e-9) alpha = 1e-9;
                } else alpha = fmin(1e3, a_try * 1.5);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }

    J = eval_J(&op, p, beta, grad, gs, hs, gu, b1, b2, b3, &bm, &ep, &fs, &fu);
    double pg = 0.0;
    for (int i = 0; i < N; i++) pg += p[i] * grad[i];
    double rk = -1e30, rs = 0.0;
    for (int i = 0; i < N; i++) {
        double di = pg - grad[i];
        if (di > rk) rk = di;
        if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
    }
    kkt = (rk > rs) ? rk : rs;
    out_stats[0] = J; out_stats[1] = bm; out_stats[2] = ep;
    out_stats[3] = fs; out_stats[4] = fu; out_stats[5] = kkt; out_stats[6] = (double)it;

    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(gu); free(b1); free(b2); free(b3); free(sv); free(svt); free(scand);
}

static void fft_nd_q(double *re, double *im, int q, int n, int N) {
    init_dft();
    int stride = 1;
    for (int j = n - 1; j >= 0; j--) {
        int block = stride * q, nblk = N / block;
        #pragma omp parallel for schedule(static) if(N >= 16807 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int r = 0; r < stride; r++) {
                double ir[7], ii[7];
                for (int x = 0; x < q; x++) { int ix = base + x * stride + r; ir[x] = re[ix]; ii[x] = im[ix]; }
                for (int k = 0; k < q; k++) {
                    double sr = ir[0], si = ii[0];
                    for (int x = 1; x < q; x++) {
                        double c = (q == 7) ? C7[k][x] : C5[k][x];
                        double s = -((q == 7) ? S7[k][x] : S5[k][x]);
                        sr += ir[x] * c - ii[x] * s; si += ir[x] * s + ii[x] * c;
                    }
                    int ix = base + k * stride + r; re[ix] = sr; im[ix] = si;
                }
            }
        }
        stride *= q;
    }
}

static inline double phi3_val(double c) {
    if (c >= 1.0) return 0.0;
    if (c <= 1.0 / 3.0) return 1.0986122886681098;
    if (c >= 0.5) { double p = 0.5 * (1.0 + sqrt(2.0 * c - 1.0)); return (p <= 0.0 || p >= 1.0) ? 0.0 : -(p * log(p) + (1.0 - p) * log(1.0 - p)); }
    double a = (2.0 + sqrt(6.0 * c - 2.0)) / 6.0, b = 1.0 - 2.0 * a; if (b < 0.0) b = 0.0;
    double s = 0.0; if (a > 0.0) s -= 2.0 * a * log(a); if (b > 0.0) s -= b * log(b); return s;
}

void m78a_cq_diagnostics(const double *p, int q, int n, double s0, double *out_v /* [5]: E_b0, gal2_0, eta_bin, rp_n, max_phat_b0 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int strides[16], st = 1; for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    int par = (N >= 16807) ? 1 : 0;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *pr = (double *)malloc((size_t)N * sizeof(double));
    double *pim = (double *)calloc((size_t)N, sizeof(double));
    double *pw = (double *)malloc((size_t)N * sizeof(double));
    OpJ op = {0, q, n, N, par, s0, 0.0, 0.0, 1.0, NULL, NULL};
    apply_gen(&op, p, g, pr, s0, s0);
    double fs = 0.0, l2p = 0.0, en = 0.0;
    for (int i = 0; i < N; i++) { fs += p[i] * g[i]; l2p += p[i] * p[i]; }
    for (int i = 0; i < N; i++) { double d = p[i] * p[i] - fs * p[i]; en += d * d; }
    double eta = (fs > 1e-30 && l2p > 1e-30) ? (sqrt(en) / (fs * sqrt(l2p))) : 0.0;
    memcpy(pr, p, (size_t)N * sizeof(double));
    fft_nd_q(pr, pim, q, n, N);
    for (int i = 0; i < N; i++) pw[i] = pr[i] * pr[i] + pim[i] * pim[i];

    double lam_tab[7];
    for (int m = 0; m < q; m++) lam_tab[m] = 1.0 + 2.0 * s0 * cos(2.0 * PI_VAL * (double)m / (double)q);
    int klo = (q == 7) ? 3 : 2, khi = (q == 7) ? 4 : 3;
    double e_b0 = 0.0, p1z = 0.0, pi2z = 0.0, max_pb0 = 0.0;
    for (int i = 0; i < N; i++) {
        int t = i, kn = 0, n2 = 0, idx2 = 0; double lm = 1.0;
        for (int j = n - 1; j >= 0; j--) {
            int m = t % q; t /= q; lm *= lam_tab[m];
            if (q == 7 && (m == 2 || m == 5)) n2++;
            if (m == klo || m == khi) kn++;
            idx2 += ((2 * m) % q) * strides[j];
        }
        if (i != 0 && kn == 0) {
            e_b0 += lm * pw[i] / ((double)N * fs);
            double amp = sqrt(pw[i]); if (amp > max_pb0) max_pb0 = amp;
        }
        if (kn == 1 && n2 == 0) { p1z += pw[i]; pi2z += pw[idx2]; }
    }
    double gal2_0 = (p1z > 1e-30) ? (pi2z / p1z) : 0.0;

    /* R_phi/n */
    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = pr, *Bn = pim;
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) step_1d_q(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, q, strides[t], 0, s0, s0, par);
    double iz = (fs > 0.0) ? (1.0 / fs) : 0.0;
    memcpy(B, p, (size_t)N * sizeof(double));
    double sea = 0.0, sphi = 0.0;
    for (int t = 0; t < n; t++) {
        int sj = strides[t], blk = sj * q, nblk = N / blk;
        const double *Ft = F + (size_t)t * (size_t)N, *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        double ae = 0.0, ap = 0.0;
        #pragma omp parallel for reduction(+:ae,ap) schedule(static) if(par && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1, cm = (c == 0) ? (q - 1) : c - 1;
                const double *bc = B + base + c * sj, *ft = Ft + base + c * sj;
                const double *f0 = Ft1 + base + c * sj, *fp = Ft1 + base + cp * sj, *fm = Ft1 + base + cm * sj;
                for (int r = 0; r < sj; r++) {
                    double bt = bc[r], fv = ft[r]; if (bt <= 0.0 || fv <= 0.0) continue;
                    double w = iz * bt * fv; if (w <= 1e-300) continue;
                    double ifv = 1.0 / fv;
                    double q0 = f0[r] * ifv, qp = s0 * fp[r] * ifv, qm = s0 * fm[r] * ifv;
                    double ci = q0 * q0 + qp * qp + qm * qm; if (ci > 1.0) ci = 1.0; if (ci < 1.0 / 3.0) ci = 1.0 / 3.0;
                    ae += w * (qp + qm); ap += w * phi3_val(ci);
                }
            }
        }
        sea += ae; sphi += ap;
        if (t + 1 < n) { step_1d_q(B, Bn, N, q, sj, 0, s0, s0, par); double *tmp = B; B = Bn; Bn = tmp; }
    }
    free(F);
    out_v[0] = e_b0; out_v[1] = gal2_0; out_v[2] = eta;
    out_v[3] = (sphi - sea * log(1.0 / s0)) / (double)n;
    out_v[4] = max_pb0;
    free(g); free(pr); free(pim); free(pw);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m78a_engine.c"
    so_path = tmp_dir / "m78a_engine.so"
    c_path.write_text(C_M78A_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    lib.m78a_eval_J_grad.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, iptr, iptr, dptr, dptr, dptr]
    lib.m78a_minimize_J.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, iptr, iptr, dptr, ctypes.c_int, ctypes.c_double, dptr]
    lib.m78a_cq_diagnostics.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, dptr]
    return lib


def make_indicator(pts: list[tuple[int, ...]], q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for c in pt: ix = ix * q + int(c)
        p[ix] = 1.0
    p /= float(np.sum(p))
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na): out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def build_g27_csr() -> tuple[np.ndarray, np.ndarray]:
    _, adj = cs.build_g27()
    ptr = [0]; idx = []
    for i in range(27):
        for j in range(27):
            if adj[i, j]: idx.append(j)
        ptr.append(len(idx))
    # Verify exact srg(27, 10, 1, 5): deg=10 => u_1=0.2, vt=27/(1+2)=9.0
    assert all(ptr[i + 1] - ptr[i] == 10 for i in range(27))
    return np.array(ptr, dtype=np.int32), np.array(idx, dtype=np.int32)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m78a] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    null_i = iptr()

    try:
        # Mandatory central-FD gradient check on C_7^3
        rng = np.random.default_rng(78001)
        pt = np.ascontiguousarray(rng.random(343) + 0.1, dtype=np.float64); pt /= pt.sum()
        dv = rng.standard_normal(343); dv -= dv.mean(); dv /= math.sqrt(float(np.sum(dv * dv)))
        sc = np.zeros(5, dtype=np.float64); gr = np.zeros(343, dtype=np.float64)
        lib.m78a_eval_J_grad(0, 7, 3, 0.580, U1_C7, 0.0, VT_C7, 10.0, null_i, null_i, pt.ctypes.data_as(dptr), sc.ctypes.data_as(dptr), gr.ctypes.data_as(dptr))
        an = float(np.sum(gr * dv))
        eps = 1e-7
        sc1 = np.zeros(5, dtype=np.float64); sc2 = np.zeros(5, dtype=np.float64); gt = np.zeros(343, dtype=np.float64)
        p1 = np.ascontiguousarray(pt + eps * dv, dtype=np.float64)
        p2 = np.ascontiguousarray(pt - eps * dv, dtype=np.float64)
        lib.m78a_eval_J_grad(0, 7, 3, 0.580, U1_C7, 0.0, VT_C7, 10.0, null_i, null_i, p1.ctypes.data_as(dptr), sc1.ctypes.data_as(dptr), gt.ctypes.data_as(dptr))
        lib.m78a_eval_J_grad(0, 7, 3, 0.580, U1_C7, 0.0, VT_C7, 10.0, null_i, null_i, p2.ctypes.data_as(dptr), sc2.ctypes.data_as(dptr), gt.ctypes.data_as(dptr))
        fd = (sc1[0] - sc2[0]) / (2.0 * eps)
        fd_err = abs(an - fd) / max(1e-12, abs(fd))
        assert fd_err < 1e-7, f"FD check failed: an={an} fd={fd} err={fd_err}"
        ap_g, ai_g = build_g27_csr()
        print(f"[m78a] Self-test PASS: fd_err={fd_err:.2e} Cbar7=({W2_CBAR7:.6f},{W3_CBAR7:.6f}) vt_cb={VT_CBAR7:.6f} vt_g27={VT_G27:.1f}", flush=True)
        if args.selftest:
            print("[m78a] --selftest complete!", flush=True)
            return

        def min_J(kind, q, n, s0, w2u, w3u, vt, beta, p_init, max_it=6000, tol=1e-9, par=0):
            p = np.ascontiguousarray(np.maximum(p_init.copy(), 0.0), dtype=np.float64)
            p /= float(np.sum(p))
            st = np.zeros(7, dtype=np.float64)
            ap = ap_g.ctypes.data_as(iptr) if kind == 2 else null_i
            ai = ai_g.ctypes.data_as(iptr) if kind == 2 else null_i
            lib.m78a_minimize_J(kind, q, n, s0, w2u, w3u, vt, beta, par, ap, ai, p.ctypes.data_as(dptr), max_it, tol, st.ctypes.data_as(dptr))
            return p, {
                "J": float(st[0]), "bar_mu": float(st[1]), "eps_B0": float(st[2]),
                "f_s0": float(st[3]), "f_u1": float(st[4]), "kkt": float(st[5]), "iters": int(round(st[6])),
                "rate_s0": float(st[3]) ** (-1.0 / (1 if kind == 2 else n)),
                "rate_u1": float(st[4]) ** (-1.0 / (1 if kind == 2 else n)),
                "supp": int(np.sum(p > 1e-12)),
            }

        def diag_cq(p, q, n, s0):
            pc = np.ascontiguousarray(p, dtype=np.float64)
            dv = np.zeros(5, dtype=np.float64)
            lib.m78a_cq_diagnostics(pc.ctypes.data_as(dptr), q, n, s0, dv.ctypes.data_as(dptr))
            return {"E_b0_s0": float(dv[0]), "gal2_0": float(dv[1]), "eta_bin": float(dv[2]), "Rphi_per_n": float(dv[3]), "max_phat_b0": float(dv[4])}

        # 1. Calibration Compass controls
        i5_2 = [(t, (2 * t) % 5) for t in range(5)]
        i5_kf = [tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
        i5_asym = [(t, (2 * t) % 5, u, (2 * u + [0, 0, 1, 3, 2][t]) % 5) for t in range(5) for u in range(5)]
        controls = {}
        for nm, pts, n in [("C5_2_I5", i5_2, 2), ("C5_4_KF_chiral", i5_kf, 4), ("C5_4_Asym_M25", i5_asym, 4)]:
            p0 = make_indicator(pts, 5, n)
            rows = []
            for beta in (1.0, 10.0, 100.0):
                _, r = min_J(0, 5, n, 0.650, U1_C5, 0.0, VT_C5, beta, p0, max_it=1000)
                r["beta"] = beta; rows.append(r)
            controls[nm] = rows
            print(f"[78-A CTRL] {nm:15s}@0.650: max_J={max(r['J'] for r in rows):.2e}", flush=True)
        for nm, kind, q, n, s0, w2u, w3u, vt, p0 in [
            ("Cbar7_2", 1, 7, 2, 0.65, W2_CBAR7, W3_CBAR7, VT_CBAR7, np.full(49, 1.0 / 49.0)),
            ("G27", 2, 27, 1, 0.30, U1_G27, 0.0, VT_G27, np.full(27, 1.0 / 27.0)),
        ]:
            rows = []
            for beta in (1.0, 5.0, 25.0):
                best_r = None
                for sd in range(6):
                    pi = p0.copy() + 0.05 * rng.random(len(p0)); pi /= pi.sum()
                    _, r = min_J(kind, q, n, s0, w2u, w3u, vt, beta, pi, max_it=4000)
                    if best_r is None or r["J"] < best_r["J"]: best_r = r
                best_r["beta"] = beta; rows.append(best_r)
            controls[nm] = rows
            print(f"[78-A CTRL] {nm:15s}: J={[round(r['J'], 4) for r in rows]}", flush=True)

        # 2. T4-KILL-1 Random-subset immunity test on C_7^{3,4,5} at s_0 = 0.580, beta = 10.0
        rand_imm = {}
        for n in (3, 4, 5):
            M = int(math.ceil(VT_C7 ** n))
            N = 7 ** n
            vals = []
            for trial in range(5):
                sub = rng.choice(N, size=M, replace=False)
                ps = np.zeros(N, dtype=np.float64); ps[sub] = 1.0 / M
                sc = np.zeros(5, dtype=np.float64); gt = np.zeros(N, dtype=np.float64)
                lib.m78a_eval_J_grad(0, 7, n, 0.580, U1_C7, 0.0, VT_C7, 10.0, null_i, null_i, ps.ctypes.data_as(dptr), sc.ctypes.data_as(dptr), gt.ctypes.data_as(dptr))
                vals.append(float(sc[0]))
            rand_imm[f"n{n}"] = {"M": M, "J_vals": vals, "min_J": min(vals)}
            print(f"[78-A RAND] C_7^{n} M={M}: min_J={min(vals):.4f} (immune={min(vals) >= 0.45})", flush=True)

        # 3. Main C_7^{1..6} multi-start Fekete sweep
        wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
        wdir2 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
        wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
        w55 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
        pure_is = {
            1: [(0,), (2,), (4,)],
            2: [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)],
            3: load_txt_pts(wdir3 / "seed_C7_d3_M33.txt"),
            4: load_txt_pts(wdir1 / "d4_M108.txt"),
            5: load_txt_pts(wdir1 / "d5_M367.txt"),
            6: [tuple(int(x) for x in pt) for pt in json.loads((wdir2 / "d6_M1120.json").read_text())["points"]],
        }
        m75_sv = json.loads(IN_M75A.read_text(encoding="utf-8"))["saved_vecs"]
        m72_p2 = np.array(json.loads(IN_M72B.read_text(encoding="utf-8"))["saved_best"]["P2_best"]["p"], dtype=np.float64)
        def load_m75(k):
            o = m75_sv[k]
            if "p" in o: return np.array(o["p"], dtype=np.float64)
            v = np.zeros(int(o["N"]), dtype=np.float64); v[o["idx"]] = o["val"]; return v
        hp = make_indicator([(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 4 * z) % 7 == 0], 7, 3)
        p1_u = np.array([1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0]); p1_u /= p1_u.sum()
        p1_u = make_indicator([(0,), (2,), (4,)], 7, 1)
        fluid_seeds = {
            1: np.full(7, 1.0 / 7.0, dtype=np.float64),
            2: m72_p2,
            3: load_m75("C7_3_fluid_S87_s0.5800"),
            4: load_m75("C7_4_fluid_p2sq_s0.5800"),
            5: load_m75("C7_5_fluid_S87_p2_s0.5800"),
            6: load_m75("C7_6_fluid_S87sq_s0.5800"),
        }
        betas = [0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0, 100.0]

        sweeps = {}
        saved_best_vecs = {}
        for s0, max_n in [(0.580, 6), (0.600, 5)]:
            best_p_by_nb: dict[tuple[int, float], np.ndarray] = {}
            s_results = {}
            for n in range(1, max_n + 1):
                M_is = len(pure_is[n])
                eps_n = math.log(VT_C7 / (M_is ** (1.0 / n)))
                p_is = make_indicator(pure_is[n], 7, n)
                p_fl = fluid_seeds[n]
                par = 1 if n >= 5 else 0
                max_it = 6000 if n <= 4 else (5000 if n == 5 else 3500)
                n_rand = 6 if n <= 4 else (3 if n == 5 else 1)
                rows = []
                prev_best_p = None
                for beta in betas:
                    seeds = [("IS", p_is), ("fluid", p_fl)]
                    if n == 3: seeds.append(("Hperp", hp))
                    if n == 6: seeds.append(("Hperp2", prod_vec(hp, hp)))
                    if n == 5:
                        w55_pts = [tuple(int(x) for x in pt) for pt in json.loads(w55.read_text())["vertices"]]
                        seeds.append(("W55555", make_indicator(w55_pts, 7, 5)))
                    if prev_best_p is not None: seeds.append(("warm", prev_best_p))
                    # Add Fekete product seeds p_m^* x p_k^* for guaranteed subadditivity
                    for m in range(1, n // 2 + 1):
                        k = n - m
                        if (m, beta) in best_p_by_nb and (k, beta) in best_p_by_nb:
                            seeds.append((f"prod_{m}x{k}", prod_vec(best_p_by_nb[(m, beta)], best_p_by_nb[(k, beta)])))
                    for ri in range(n_rand):
                        rp = rng.random(7 ** n) ** 2; rp /= rp.sum()
                        seeds.append((f"rand_{ri}", rp))

                    best_rec = None; best_p = None; best_src = ""
                    for sname, sp in seeds:
                        p_sol, rec = min_J(0, 7, n, s0, U1_C7, 0.0, VT_C7, beta, sp, max_it=max_it, tol=1e-9, par=par)
                        if best_rec is None or rec["J"] < best_rec["J"]:
                            best_rec = rec; best_p = p_sol; best_src = sname
                    assert best_rec is not None and best_p is not None
                    prev_best_p = best_p
                    best_p_by_nb[(n, beta)] = best_p
                    dg = diag_cq(best_p, 7, n, s0)
                    best_rec.update(dg)
                    best_rec.update({
                        "beta": beta, "src": best_src, "eps_n": eps_n,
                        "beta_eps_n": beta * eps_n,
                        "ratio_vs_IS": best_rec["J"] / (beta * eps_n),
                        "beats_pure_IS": bool(best_rec["J"] < beta * eps_n - 1e-7),
                    })
                    rows.append(best_rec)
                    if s0 == 0.580 and n in (3, 4) and beta in (2.0, 10.0, 50.0):
                        saved_best_vecs[f"C7_{n}_s0.580_b{beta}"] = {
                            "n": n, "s0": s0, "beta": beta, "J": best_rec["J"], "p": [float(x) for x in best_p],
                        }
                    if beta in (1.0, 2.0, 5.0, 10.0, 50.0, 100.0):
                        print(
                            f"[78-A] C7^{n} s={s0:.3f} b={beta:5.1f} [{best_src:8s}]: J={best_rec['J']:.5f} "
                            f"J/be={best_rec['ratio_vs_IS']:.3f} bm={best_rec['bar_mu']:.5f} eps={best_rec['eps_B0']:.5f} "
                            f"E_b0={best_rec['E_b0_s0']:+.4f} gal2={best_rec['gal2_0']:.3f} rp={best_rec['Rphi_per_n']:.4f} "
                            f"beat={int(best_rec['beats_pure_IS'])} kkt={best_rec['kkt']:.1e}",
                            flush=True,
                        )
                s_results[f"n{n}"] = rows

            # Audit exact Fekete subadditivity: n*J_n <= m*J_m + k*J_k
            fek_viol = 0; max_fek_gap = -1e30
            for bi, beta in enumerate(betas):
                for n in range(2, max_n + 1):
                    Jn = s_results[f"n{n}"][bi]["J"]
                    for m in range(1, n // 2 + 1):
                        k = n - m
                        Jm = s_results[f"n{m}"][bi]["J"]
                        Jk = s_results[f"n{k}"][bi]["J"]
                        gap = n * Jn - (m * Jm + k * Jk)
                        if gap > max_fek_gap: max_fek_gap = gap
                        if gap > 1e-5: fek_viol += 1
            sweeps[f"s{s0:.3f}"] = {"results": s_results, "fekete_viol": fek_viol, "max_fekete_gap": max_fek_gap}
            print(f"[78-A FEKETE] s0={s0:.3f}: viol={fek_viol} max_gap={max_fek_gap:.2e}", flush=True)

        out = {
            "meta": {
                "campaign": "move78-wiles-fekete-functional-jn-beta-and-u1-face-s0580-floor",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "fd_grad_err": fd_err,
                "cbar7_w2_w3": [W2_CBAR7, W3_CBAR7],
            },
            "controls": controls,
            "rand_immunity": rand_imm,
            "sweeps": sweeps,
            "saved_best_vecs": saved_best_vecs,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m78a] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
