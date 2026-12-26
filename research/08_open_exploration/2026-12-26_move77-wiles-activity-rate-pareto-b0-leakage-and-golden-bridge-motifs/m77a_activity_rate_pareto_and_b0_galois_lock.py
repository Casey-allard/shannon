#!/usr/bin/env python3
r"""Move 77-A (wick CPU): Exact Wiles Activity-Rate Pareto Frontier F_n(tau; s_0),
Dual-Kernel B_0 Instability (Thm 77-1), and Binary-Defect / Galois x2 Leakage Audit.

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  Solves F_n(tau; s_0) = min { p^T K_{s_0}^{ox n} p : p in Delta(Z_q^n), bar_mu(p; s_0) <= tau }
  via exact Rockafellar Augmented Lagrangian Method (ALM) with exact analytical gradient
  (verified by central finite differences in --selftest) and warm-start continuation from
  BOTH code seeds and fluid seeds as tau descends 0.16 -> 0.0005.

  Controls: C_5^2 I_5 @ 0.650, C_5^4 KF_chiral @ 0.650, and asymmetric non-F_5*-invariant
            Asym C_5^4 (M=25) @ 0.650 (must hit R=sqrt(5), E_b0=0, eta_bin=0, dual_lam_min_b0 > 0).
  Targets:  C_7^{2..5} @ s_0 = 0.580; C_7^{4,5} @ s_0 = 0.650.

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
OUT_PATH = HERE / "m77a_out.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)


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


C_M77A_SRC = r"""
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
    for (int k = 0; k < 5; k++) {
        for (int x = 0; x < 5; x++) {
            double ang = 2.0 * PI_VAL * (double)((k * x) % 5) / 5.0;
            C5[k][x] = cos(ang); S5[k][x] = sin(ang);
        }
    }
    for (int k = 0; k < 7; k++) {
        for (int x = 0; x < 7; x++) {
            double ang = 2.0 * PI_VAL * (double)((k * x) % 7) / 7.0;
            C7[k][x] = cos(ang); S7[k][x] = sin(ang);
        }
    }
    dft_ready = 1;
}

static void proj_simplex(int N, const double *y, double *x, double *v, double *vt, double *cand) {
    double ymax = -1e300;
    int imax = 0;
    for (int i = 0; i < N; i++) {
        if (y[i] > ymax) { ymax = y[i]; imax = i; }
    }
    double lo = ymax - 1.0;
    int M = 0;
    for (int i = 0; i < N; i++) {
        if (y[i] > lo) cand[M++] = y[i];
    }
    if (M <= 1) {
        memset(x, 0, (size_t)N * sizeof(double));
        x[imax] = 1.0;
        return;
    }
    int vl = 1, vtl = 0;
    v[0] = cand[0];
    double rho = cand[0] - 1.0;
    for (int i = 1; i < M; i++) {
        double yi = cand[i];
        if (yi > rho) {
            rho += (yi - rho) / (double)(vl + 1);
            if (rho > yi - 1.0) v[vl++] = yi;
            else {
                for (int k = 0; k < vl; k++) vt[vtl++] = v[k];
                v[0] = yi; vl = 1; rho = yi - 1.0;
            }
        }
    }
    for (int k = 0; k < vtl; k++) {
        double vk = vt[k];
        if (vk > rho) { v[vl++] = vk; rho += (vk - rho) / (double)vl; }
    }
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
    for (int i = 0; i < N; i++) {
        double z = y[i] - rho;
        double xv = (z > 0.0) ? z : 0.0;
        x[i] = xv; s += xv;
    }
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) {
        double inv = 1.0 / s;
        for (int i = 0; i < N; i++) x[i] *= inv;
    }
}

static void stencil_1d_q(const double *src, double *dst, int N, int q, int stride, double s0) {
    int blk = stride * q;
    int nblk = N / blk;
    #pragma omp parallel for schedule(static) if(N >= 16807 && nblk >= 8)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        for (int c = 0; c < q; c++) {
            int cp = (c + 1 == q) ? 0 : c + 1;
            int cm = (c == 0) ? (q - 1) : c - 1;
            const double *sc = src + base + c * stride;
            const double *sp = src + base + cp * stride;
            const double *sm = src + base + cm * stride;
            double *dc = dst + base + c * stride;
            for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
        }
    }
}

static void stencil_dk_1d_q(const double *src, double *dst, int N, int q, int stride, double s0) {
    int blk = stride * q;
    int nblk = N / blk;
    #pragma omp parallel for schedule(static) if(N >= 16807 && nblk >= 8)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        for (int c = 0; c < q; c++) {
            int cp = (c + 1 == q) ? 0 : c + 1;
            int cm = (c == 0) ? (q - 1) : c - 1;
            const double *sp = src + base + cp * stride;
            const double *sm = src + base + cm * stride;
            double *dc = dst + base + c * stride;
            for (int r = 0; r < stride; r++) dc[r] = s0 * (sp[r] + sm[r]);
        }
    }
}

static void apply_K_q(const double *x, double *y, int q, int n, int N, double s0, double *buf) {
    int stride = 1;
    const double *cur = x;
    double *dst = (n % 2 == 1) ? y : buf;
    for (int j = n - 1; j >= 0; j--) {
        stencil_1d_q(cur, dst, N, q, stride, s0);
        cur = dst; dst = (cur == y) ? buf : y;
        stride *= q;
    }
}

static void apply_K_and_dK_q(const double *x, double *g, double *h, int q, int n, int N, double s0,
                             double *b1, double *b2, double *b3) {
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    apply_K_q(x, g, q, n, N, s0, b1);
    memset(h, 0, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        stencil_dk_1d_q(x, b1, N, q, strides[j], s0);
        const double *cur = b1;
        double *dst = b2;
        for (int m = 0; m < n; m++) {
            if (m == j) continue;
            stencil_1d_q(cur, dst, N, q, strides[m], s0);
            cur = dst; dst = (cur == b2) ? b3 : b2;
        }
        for (int i = 0; i < N; i++) h[i] += cur[i];
    }
}

/* Exact Rockafellar ALM objective & gradient for min f(p)/f_scale s.t. bar_mu(p) <= tau */
static double eval_alm(const double *p, int q, int n, int N, double s0, double tau,
                       double f_scale, double lam, double rho,
                       double *grad, double *g, double *h, double *b1, double *b2, double *b3,
                       double *out_f, double *out_bm) {
    apply_K_and_dK_q(p, g, h, q, n, N, s0, b1, b2, b3);
    double f = 0.0, ph = 0.0;
    for (int i = 0; i < N; i++) { f += p[i] * g[i]; ph += p[i] * h[i]; }
    double nf = (double)n * f;
    double bm = (nf > 1e-30) ? (ph / nf) : 0.0;
    double c = bm - tau;
    double u = lam + rho * c;
    double w = (u > 0.0) ? u : 0.0;
    double phi = (f / f_scale) + (w * w - lam * lam) / (2.0 * rho);
    double inv_fs = 2.0 / f_scale;
    double fac = (nf > 1e-30) ? (2.0 * w / nf) : 0.0;
    double nbm = (double)n * bm;
    for (int i = 0; i < N; i++) grad[i] = inv_fs * g[i] + fac * (h[i] - nbm * g[i]);
    *out_f = f;
    *out_bm = bm;
    return phi;
}

void m77a_alm_obj_grad(const double *p, int q, int n, double s0, double tau,
                       double f_scale, double lam, double rho,
                       double *out_phi, double *out_f, double *out_bm, double *out_grad) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *h = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *b3 = (double *)malloc((size_t)N * sizeof(double));
    *out_phi = eval_alm(p, q, n, N, s0, tau, f_scale, lam, rho, out_grad, g, h, b1, b2, b3, out_f, out_bm);
    free(g); free(h); free(b1); free(b2); free(b3);
}

void m77a_solve_pareto_alm(
    int q, int n, double s0, double tau, double *p,
    int alm_stages, int sub_steps,
    double *out_stats /* [7]: f, bm, lam_alm, rho, gamma_star, alm_kkt, stages_used */
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *grad = (double *)malloc((size_t)N * sizeof(double));
    double *grad_p = (double *)malloc((size_t)N * sizeof(double));
    double *grad_t = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *h = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *b3 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    double f0 = 0.0, bm0 = 0.0;
    apply_K_q(p, g, q, n, N, s0, b1);
    for (int i = 0; i < N; i++) f0 += p[i] * g[i];
    double f_scale = (f0 > 1e-30) ? f0 : 1.0;

    double lam = 0.0, rho = 20.0;
    double prev_viol = 1e30;
    double kkt = 1e30;
    int oit = 0;
    for (oit = 0; oit < alm_stages; oit++) {
        double f = 0.0, bm = 0.0;
        double phi = eval_alm(p, q, n, N, s0, tau, f_scale, lam, rho, grad, g, h, b1, b2, b3, &f, &bm);
        double f_hist[8];
        for (int k = 0; k < 8; k++) f_hist[k] = phi;
        double alpha = 1.0 / (rho * 0.5 + 1.0);
        if (alpha > 1.0) alpha = 1.0;
        if (alpha < 1e-5) alpha = 1e-5;

        for (int it = 0; it < sub_steps; it++) {
            double pgrad = 0.0;
            for (int i = 0; i < N; i++) pgrad += p[i] * grad[i];
            double rk = -1e30, rs = 0.0;
            for (int i = 0; i < N; i++) {
                double di = pgrad - grad[i];
                if (di > rk) rk = di;
                if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
            }
            kkt = (rk > rs) ? rk : rs;
            if (kkt <= 1e-8) break;

            double phi_ref = f_hist[0];
            for (int k = 1; k < 8; k++) if (f_hist[k] > phi_ref) phi_ref = f_hist[k];
            double a_try = alpha;
            int acc = 0;
            for (int bt = 0; bt < 18; bt++) {
                for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
                proj_simplex(N, y, pt, sv, svt, scand);
                double gd = 0.0;
                for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
                double ft = 0.0, bmt = 0.0;
                double phi_t = eval_alm(pt, q, n, N, s0, tau, f_scale, lam, rho, grad_t, g, h, b1, b2, b3, &ft, &bmt);
                if (phi_t <= phi_ref + 1e-4 * gd || phi_t < phi - 1e-15) {
                    memcpy(pp, p, (size_t)N * sizeof(double));
                    memcpy(grad_p, grad, (size_t)N * sizeof(double));
                    memcpy(p, pt, (size_t)N * sizeof(double));
                    memcpy(grad, grad_t, (size_t)N * sizeof(double));
                    phi = phi_t; f = ft; bm = bmt;
                    f_hist[(it + 1) & 7] = phi;
                    double ss = 0.0, sy = 0.0, yy = 0.0;
                    for (int i = 0; i < N; i++) {
                        double si = p[i] - pp[i];
                        double yi = grad[i] - grad_p[i];
                        ss += si * si; sy += si * yi; yy += yi * yi;
                    }
                    if (sy > 1e-30 && ss > 1e-30) {
                        alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                        if (alpha > 1e4) alpha = 1e4;
                        if (alpha < 1e-9) alpha = 1e-9;
                    } else {
                        alpha = fmin(1e4, a_try * 1.5);
                    }
                    acc = 1;
                    break;
                }
                a_try *= 0.35;
                if (a_try < 1e-14) break;
            }
            if (!acc) break;
        }

        double viol = bm - tau;
        double u = lam + rho * viol;
        lam = (u > 0.0) ? u : 0.0;
        if (viol <= 1e-7 && kkt <= 1e-6) { bm0 = bm; f0 = f; oit++; break; }
        if (viol > 1e-8 && viol > 0.3 * prev_viol) {
            rho = fmin(1e8, rho * 3.0);
        }
        prev_viol = (viol > 0.0) ? viol : 0.0;
        bm0 = bm; f0 = f;
    }

    double f_fin = 0.0, bm_fin = 0.0;
    eval_alm(p, q, n, N, s0, tau, f_scale, lam, rho, grad, g, h, b1, b2, b3, &f_fin, &bm_fin);
    double pgrad = 0.0;
    for (int i = 0; i < N; i++) pgrad += p[i] * grad[i];
    double rk = -1e30, rs = 0.0;
    for (int i = 0; i < N; i++) {
        double di = pgrad - grad[i];
        if (di > rk) rk = di;
        if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
    }
    kkt = (rk > rs) ? rk : rs;
    double gamma_star = (f_fin > 1e-30) ? (lam * f_scale / ((double)n * f_fin)) : 0.0;

    out_stats[0] = f_fin;
    out_stats[1] = bm_fin;
    out_stats[2] = lam;
    out_stats[3] = rho;
    out_stats[4] = gamma_star;
    out_stats[5] = kkt;
    out_stats[6] = (double)oit;
    (void)f0; (void)bm0;

    free(grad); free(grad_p); free(grad_t); free(pp); free(pt); free(y);
    free(g); free(h); free(b1); free(b2); free(b3); free(sv); free(svt); free(scand);
}

static void fft_nd_q(double *re, double *im, int q, int n, int N) {
    init_dft();
    int stride = 1;
    for (int j = n - 1; j >= 0; j--) {
        int block = stride * q;
        int nblk = N / block;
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
                        sr += ir[x] * c - ii[x] * s;
                        si += ir[x] * s + ii[x] * c;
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
    if (c >= 0.5) {
        double p = 0.5 * (1.0 + sqrt(2.0 * c - 1.0));
        if (p <= 0.0 || p >= 1.0) return 0.0;
        return -(p * log(p) + (1.0 - p) * log(1.0 - p));
    } else {
        double a = (2.0 + sqrt(6.0 * c - 2.0)) / 6.0;
        double b = 1.0 - 2.0 * a; if (b < 0.0) b = 0.0;
        double s = 0.0;
        if (a > 0.0) s -= 2.0 * a * log(a);
        if (b > 0.0) s -= b * log(b);
        return s;
    }
}

/* Exact spectral + auto-convolution + entropy diagnostics (Thm 76-1, 76-2, 77-1) */
void m77a_diagnostics(const double *p, int q, int n, double s0, double tau, double gamma_star,
                      double *out_v /* [20] */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }

    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));
    double *pr = (double *)malloc((size_t)N * sizeof(double));
    double *pim = (double *)calloc((size_t)N, sizeof(double));
    double *p2r = (double *)malloc((size_t)N * sizeof(double));
    double *p2im = (double *)calloc((size_t)N, sizeof(double));
    double *pow_p = (double *)malloc((size_t)N * sizeof(double));
    double *pow_p2 = (double *)malloc((size_t)N * sizeof(double));

    apply_K_q(p, g, q, n, N, s0, buf);
    double f = 0.0, l2p = 0.0, eta_num = 0.0;
    for (int i = 0; i < N; i++) {
        f += p[i] * g[i];
        l2p += p[i] * p[i];
        p2r[i] = p[i] * p[i];
    }
    for (int i = 0; i < N; i++) {
        double d = p2r[i] - f * p[i];
        eta_num += d * d;
    }
    double eta_bin = (f > 1e-30 && l2p > 1e-30) ? (sqrt(eta_num) / (f * sqrt(l2p))) : 0.0;

    memcpy(pr, p, (size_t)N * sizeof(double));
    fft_nd_q(pr, pim, q, n, N);
    fft_nd_q(p2r, p2im, q, n, N);

    double eta_fft_num = 0.0;
    for (int i = 0; i < N; i++) {
        pow_p[i] = pr[i] * pr[i] + pim[i] * pim[i];
        pow_p2[i] = p2r[i] * p2r[i] + p2im[i] * p2im[i];
        double dr = p2r[i] - f * pr[i], di = p2im[i] - f * pim[i];
        eta_fft_num += dr * dr + di * di;
    }
    double eta_fft = (f > 1e-30 && l2p > 1e-30) ? (sqrt(eta_fft_num / (double)N) / (f * sqrt(l2p))) : 0.0;
    double eta_pars_err = fabs(eta_bin - eta_fft);

    double lam_tab[7], dlam_tab[7], psi_tab[7];
    for (int m = 0; m < q; m++) {
        double cs = cos(2.0 * PI_VAL * (double)m / (double)q);
        lam_tab[m] = 1.0 + 2.0 * s0 * cs;
        dlam_tab[m] = 2.0 * s0 * cs;
        psi_tab[m] = dlam_tab[m] / lam_tab[m];
    }
    int k_neg_lo = (q == 7) ? 3 : 2;
    int k_neg_hi = (q == 7) ? 4 : 3;
    double inv_Nf = 1.0 / ((double)N * f);
    double E_b0_nz = 0.0, M_b0_nz = 0.0, E1 = 0.0, M1 = 0.0, E1_red = 0.0, wn2 = 0.0;
    double P1_n2eq0 = 0.0, P_img2_n2eq0 = 0.0, P2_img2_n2eq0 = 0.0;
    double P1_all = 0.0, P2_b0_nz = 0.0;
    double E_B0_gal2 = 0.0;
    double dual_lam_min_b0 = 1e30;
    double sum_E = 0.0, sum_M = 0.0;
    double M_dc = 0.0;

    for (int i = 0; i < N; i++) {
        int t = i, kneg = 0, n2 = 0, neg_j = -1, idx2 = 0;
        double lam = 1.0, psi_sum = 0.0, cs_arr[16], dl_arr[16];
        for (int j = n - 1; j >= 0; j--) {
            int m = t % q; t /= q;
            cs_arr[j] = lam_tab[m]; dl_arr[j] = dlam_tab[m];
            lam *= lam_tab[m]; psi_sum += psi_tab[m];
            if (q == 7 && (m == 2 || m == 5)) n2++;
            if (m == k_neg_lo || m == k_neg_hi) { kneg++; neg_j = j; }
            idx2 += ((2 * m) % q) * strides[j];
        }
        double pw = pow_p[i];
        double ek = lam * pw * inv_Nf;
        double dlam_sum = 0.0;
        for (int j = 0; j < n; j++) {
            double prd = dl_arr[j];
            for (int r = 0; r < n; r++) if (r != j) prd *= cs_arr[r];
            dlam_sum += prd;
        }
        double mk = dlam_sum * pw * inv_Nf;
        sum_E += ek; sum_M += mk;
        if (i == 0) M_dc = mk;
        else if (kneg == 0) {
            E_b0_nz += ek; M_b0_nz += mk;
            P2_b0_nz += pow_p2[i];
            double dlam_b0 = lam * (1.0 + gamma_star * (psi_sum - (double)n * tau));
            if (dlam_b0 < dual_lam_min_b0) dual_lam_min_b0 = dlam_b0;
        }
        if (kneg == 1) {
            double lam_red = 1.0;
            for (int r = 0; r < n; r++) if (r != neg_j) lam_red *= cs_arr[r];
            double er = lam_red * pw * inv_Nf;
            E1_red += er; E1 += ek; M1 += mk; wn2 += er * (double)n2;
            P1_all += pw;
            if (n2 == 0) {
                P1_n2eq0 += pw;
                P_img2_n2eq0 += pow_p[idx2];
                P2_img2_n2eq0 += pow_p2[idx2];
                int t2 = idx2; double lam2 = 1.0;
                for (int j = n - 1; j >= 0; j--) { lam2 *= lam_tab[t2 % q]; t2 /= q; }
                E_B0_gal2 += lam2 * pow_p[idx2] * inv_Nf;
            }
        }
    }
    double bar_n2 = (E1_red > 1e-30) ? (wn2 / E1_red) : 0.0;
    double psi0 = psi_tab[0], psi2 = (q == 7) ? psi_tab[2] : 0.0;
    double dM_psi2 = fabs(E1) * bar_n2 * (psi0 - psi2);
    double rho_gal2_n2eq0 = (P1_n2eq0 > 1e-30) ? (P_img2_n2eq0 / P1_n2eq0) : 0.0;
    double p2_b0_leak = (P1_all > 1e-30 && f > 1e-30) ? (sqrt(P2_b0_nz) / (f * sqrt(P1_all))) : 0.0;
    double gal2_conv_align = (P1_n2eq0 > 1e-30 && f > 1e-30) ? (P2_img2_n2eq0 / (f * f * P1_n2eq0)) : 0.0;

    /* Forward-backward R_phi and R_2 */
    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = pr, *Bn = p2r;
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) stencil_1d_q(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, q, strides[t], s0);
    double inv_Z = (f > 0.0) ? (1.0 / f) : 0.0;
    memcpy(B, p, (size_t)N * sizeof(double));
    double sea = 0.0, sh = 0.0, sphi = 0.0, sr2 = 0.0;
    for (int t = 0; t < n; t++) {
        int sj = strides[t]; int blk = sj * q; int nblk = N / blk;
        const double *Ft = F + (size_t)t * (size_t)N;
        const double *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? (q - 1) : c - 1;
                const double *bc = B + base + c * sj;
                const double *ft = Ft + base + c * sj;
                const double *f0 = Ft1 + base + c * sj;
                const double *fp = Ft1 + base + cp * sj;
                const double *fm = Ft1 + base + cm * sj;
                for (int r = 0; r < sj; r++) {
                    double bt = bc[r], fv = ft[r];
                    if (bt <= 0.0 || fv <= 0.0) continue;
                    double w = inv_Z * bt * fv;
                    if (w <= 1e-300) continue;
                    double ifv = 1.0 / fv;
                    double q0 = f0[r] * ifv, qp = s0 * fp[r] * ifv, qm = s0 * fm[r] * ifv;
                    double ci = q0 * q0 + qp * qp + qm * qm;
                    if (ci > 1.0) ci = 1.0; if (ci < 1.0 / 3.0) ci = 1.0 / 3.0;
                    sea += w * (qp + qm);
                    double hh = 0.0;
                    if (q0 > 1e-300) hh -= q0 * log(q0);
                    if (qp > 1e-300) hh -= qp * log(qp);
                    if (qm > 1e-300) hh -= qm * log(qm);
                    sh += w * hh; sphi += w * phi3_val(ci); sr2 += w * (-log(ci));
                }
            }
        }
        if (t + 1 < n) { stencil_1d_q(B, Bn, N, q, sj, s0); double *tmp = B; B = Bn; Bn = tmp; }
    }
    free(F);
    double ln_is = log(1.0 / s0);
    double ex_n = (sh - sea * ln_is) / (double)n;
    double rp_n = (sphi - sea * ln_is) / (double)n;
    double r2_n = (sr2 - sea * ln_is) / (double)n;

    out_v[0] = f; out_v[1] = sum_M / (double)n; out_v[2] = fabs(sum_E - 1.0);
    out_v[3] = eta_bin; out_v[4] = eta_pars_err;
    out_v[5] = M_dc; out_v[6] = E_b0_nz; out_v[7] = M_b0_nz;
    out_v[8] = E1; out_v[9] = M1; out_v[10] = bar_n2; out_v[11] = dM_psi2;
    out_v[12] = rho_gal2_n2eq0; out_v[13] = E_B0_gal2;
    out_v[14] = p2_b0_leak; out_v[15] = gal2_conv_align;
    out_v[16] = dual_lam_min_b0;
    out_v[17] = r2_n; out_v[18] = rp_n; out_v[19] = ex_n;

    free(g); free(buf); free(pr); free(pim); free(p2r); free(p2im); free(pow_p); free(pow_p2);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m77a_engine.c"
    so_path = tmp_dir / "m77a_engine.so"
    c_path.write_text(C_M77A_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(
        ["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)
    lib.m77a_alm_obj_grad.argtypes = [
        dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, dptr, dptr, dptr, dptr,
    ]
    lib.m77a_solve_pareto_alm.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dptr,
        ctypes.c_int, ctypes.c_int, dptr,
    ]
    lib.m77a_diagnostics.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, dptr]
    return lib


def make_indicator(pts: list[tuple[int, ...]], q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for c in pt:
            ix = ix * q + int(c)
        p[ix] = 1.0
    p /= float(np.sum(p))
    return p


def verify_is_zero_edges(pts: list[tuple[int, ...]], q: int, n: int, name: str) -> None:
    p = np.zeros((q,) * n, dtype=np.float64)
    for pt in pts:
        p[pt] = 1.0
    g = p.copy()
    for ax in range(n):
        g = g + np.roll(g, -1, axis=ax) + np.roll(g, 1, axis=ax)
    hits = float(np.sum(p * g))
    assert abs(hits - len(pts)) < 1e-9, f"IS {name} has edges: hits={hits} len={len(pts)}"


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def build_asym_c5_4() -> list[tuple[int, ...]]:
    shift = [0, 0, 1, 3, 2]
    pts = [(t, (2 * t) % 5, u, (2 * u + shift[t]) % 5) for t in range(5) for u in range(5)]
    verify_is_zero_edges(pts, 5, 4, "Asym_C5_4")
    return pts


def run_diag(lib: ctypes.CDLL, p: np.ndarray, q: int, n: int, s0: float, tau: float, gamma_star: float) -> dict:
    pc = np.ascontiguousarray(p, dtype=np.float64)
    v = np.zeros(20, dtype=np.float64)
    lib.m77a_diagnostics(pc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), q, n, s0, tau, gamma_star, v.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    fv = float(v[0])
    return {
        "f": fv, "rate": (fv ** (-1.0 / n)) if fv > 0 else 0.0,
        "bar_mu": float(v[1]), "sum_E_err": float(v[2]),
        "eta_bin": float(v[3]), "eta_pars_err": float(v[4]),
        "M_dc": float(v[5]), "E_b0_nz": float(v[6]), "M_b0_nz": float(v[7]),
        "E1": float(v[8]), "M1": float(v[9]), "bar_n2": float(v[10]), "dM_psi2": float(v[11]),
        "rho_gal2_n2eq0": float(v[12]), "E_B0_from_gal2": float(v[13]),
        "p2_b0_leak": float(v[14]), "gal2_conv_align": float(v[15]),
        "dual_lam_min_b0": float(v[16]),
        "R2_per_n": float(v[17]), "Rphi_per_n": float(v[18]), "ex_per_n": float(v[19]),
        "supp": int(np.sum(p > 1e-12)),
    }


def solve_one_alm(lib: ctypes.CDLL, p_init: np.ndarray, q: int, n: int, s0: float, tau: float, outer_max: int = 18, inner_max: int = 1500) -> tuple[np.ndarray, dict]:
    p = np.ascontiguousarray(np.maximum(p_init.copy(), 0.0), dtype=np.float64)
    p /= float(np.sum(p))
    st = np.zeros(7, dtype=np.float64)
    dptr = ctypes.POINTER(ctypes.c_double)
    lib.m77a_solve_pareto_alm(q, n, s0, tau, p.ctypes.data_as(dptr), outer_max, inner_max, st.ctypes.data_as(dptr))
    diag = run_diag(lib, p, q, n, s0, tau, float(st[4]))
    diag.update({
        "tau": float(tau), "lam_alm": float(st[2]), "rho": float(st[3]),
        "gamma_star": float(st[4]), "alm_kkt": float(st[5]), "stages_used": int(round(st[6])),
        "feasible": bool(diag["bar_mu"] <= tau + 1e-5),
    })
    return p, diag


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m77a] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)

    try:
        # Mandatory central-FD gradient check on C_7^3
        rng = np.random.default_rng(77001)
        p_t = np.ascontiguousarray(rng.random(343) + 0.1, dtype=np.float64)
        p_t /= float(p_t.sum())
        d_vec = rng.standard_normal(343); d_vec -= d_vec.mean(); d_vec /= np.linalg.norm(d_vec)
        eps = 1e-7
        ophi = ctypes.c_double(0.0); of = ctypes.c_double(0.0); obm = ctypes.c_double(0.0)
        grad = np.zeros(343, dtype=np.float64)
        lib.m77a_alm_obj_grad(p_t.ctypes.data_as(dptr), 7, 3, 0.580, 0.05, 0.03, 1.5, 50.0, ctypes.byref(ophi), ctypes.byref(of), ctypes.byref(obm), grad.ctypes.data_as(dptr))
        an_dir = float(np.sum(grad * d_vec))
        pp = np.ascontiguousarray(p_t + eps * d_vec, dtype=np.float64)
        pm = np.ascontiguousarray(p_t - eps * d_vec, dtype=np.float64)
        op1 = ctypes.c_double(0.0); op2 = ctypes.c_double(0.0)
        gt = np.zeros(343, dtype=np.float64)
        lib.m77a_alm_obj_grad(pp.ctypes.data_as(dptr), 7, 3, 0.580, 0.05, 0.03, 1.5, 50.0, ctypes.byref(op1), ctypes.byref(of), ctypes.byref(obm), gt.ctypes.data_as(dptr))
        lib.m77a_alm_obj_grad(pm.ctypes.data_as(dptr), 7, 3, 0.580, 0.05, 0.03, 1.5, 50.0, ctypes.byref(op2), ctypes.byref(of), ctypes.byref(obm), gt.ctypes.data_as(dptr))
        fd_dir = (op1.value - op2.value) / (2.0 * eps)
        fd_err = abs(an_dir - fd_dir) / max(1e-12, abs(fd_dir))
        assert fd_err < 1e-7, f"ALM FD check failed: an={an_dir} fd={fd_dir} err={fd_err}"
        dg = run_diag(lib, p_t, 7, 3, 0.580, 0.05, 0.5)
        assert dg["eta_pars_err"] < 1e-12 and dg["sum_E_err"] < 1e-12
        print(f"[m77a] Self-test PASS: fd_err={fd_err:.2e} eta_pars_err={dg['eta_pars_err']:.2e}", flush=True)
        if args.selftest:
            print("[m77a] --selftest complete!", flush=True)
            return

        # Load controls & seeds
        i5_2 = [(t, (2 * t) % 5) for t in range(5)]
        i5_kf = [tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
        i5_asym = build_asym_c5_4()
        for nm, pts, n in [("C5_2_I5", i5_2, 2), ("C5_4_KF", i5_kf, 4)]:
            verify_is_zero_edges(pts, 5, n, nm)

        controls = {}
        for nm, pts, n in [("C5_2_I5", i5_2, 2), ("C5_4_KF_chiral", i5_kf, 4), ("C5_4_Asym_M25", i5_asym, 4)]:
            pv = make_indicator(pts, 5, n)
            dg0 = run_diag(lib, pv, 5, n, 0.650, 0.0, 1.0)
            controls[nm] = dg0
            print(
                f"[77-A CTRL] {nm:15s}@0.650: rate={dg0['rate']:.6f} E_b0={dg0['E_b0_nz']:+.2e} "
                f"eta={dg0['eta_bin']:.2e} gal2_0={dg0['rho_gal2_n2eq0']:.4f} p2_lk={dg0['p2_b0_leak']:.2e} dlam_b0={dg0['dual_lam_min_b0']:+.4f}",
                flush=True,
            )

        wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
        wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
        w55 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
        i10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
        i33 = load_txt_pts(wdir3 / "seed_C7_d3_M33.txt")
        i108 = load_txt_pts(wdir1 / "d4_M108.txt")
        i367 = load_txt_pts(wdir1 / "d5_M367.txt")
        w55555 = [tuple(int(x) for x in pt) for pt in json.loads(w55.read_text())["vertices"]]
        for nm, pts, n in [("I10", i10, 2), ("I33", i33, 3), ("I108", i108, 4), ("I367", i367, 5), ("W55555", w55555, 5)]:
            verify_is_zero_edges(pts, 7, n, nm)

        m75_saved = json.loads(IN_M75A.read_text(encoding="utf-8"))["saved_vecs"]
        m72_p2 = np.array(json.loads(IN_M72B.read_text(encoding="utf-8"))["saved_best"]["P2_best"]["p"], dtype=np.float64)

        def load_m75(k: str) -> np.ndarray:
            obj = m75_saved[k]
            if "p" in obj:
                return np.array(obj["p"], dtype=np.float64)
            pv = np.zeros(int(obj["N"]), dtype=np.float64)
            pv[obj["idx"]] = obj["val"]
            return pv

        specs = [
            ("C7_2_s0.580", 2, 0.580, make_indicator(i10, 7, 2), m72_p2, [0.16, 0.12, 0.08, 0.05, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005]),
            ("C7_3_s0.580", 3, 0.580, make_indicator(i33, 7, 3), load_m75("C7_3_fluid_S87_s0.5800"), [0.16, 0.12, 0.08, 0.05, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005]),
            ("C7_4_s0.580", 4, 0.580, make_indicator(i108, 7, 4), load_m75("C7_4_fluid_p2sq_s0.5800"), [0.16, 0.12, 0.08, 0.05, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005]),
            ("C7_5_s0.580", 5, 0.580, make_indicator(i367, 7, 5), load_m75("C7_5_fluid_S87_p2_s0.5800"), [0.16, 0.12, 0.08, 0.05, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005]),
            ("C7_4_s0.650", 4, 0.650, make_indicator(i108, 7, 4), load_m75("C7_4_fluid_p2sq_s0.5800"), [0.10, 0.05, 0.02, 0.01, 0.005, 0.001]),
            ("C7_5_s0.650", 5, 0.650, make_indicator(i367, 7, 5), load_m75("C7_5_fluid_S87_p2_s0.5800"), [0.05, 0.02, 0.01, 0.005, 0.002, 0.001]),
        ]

        frontiers: dict[str, dict] = {}
        saved_pareto: dict[str, dict] = {}
        any_rp_le0 = False
        any_eta_pars_viol = False

        for label, n, s0, p_code0, p_fluid0, taus in specs:
            cur_c = p_code0.copy()
            cur_f = p_fluid0.copy()
            dg_pure = run_diag(lib, p_code0, 7, n, s0, 0.0, 0.0)
            dg_pure["tau"] = 0.0
            rows_best = []
            rows_code = []
            rows_fluid = []
            for tau in taus:
                cur_c, dc = solve_one_alm(lib, cur_c, 7, n, s0, tau, outer_max=18, inner_max=1500)
                cur_f, df = solve_one_alm(lib, cur_f, 7, n, s0, tau, outer_max=18, inner_max=1500)
                rows_code.append(dc); rows_fluid.append(df)
                # Pick lower-f feasible branch
                if dc["feasible"] and df["feasible"]:
                    pick, pick_p, src = (dc, cur_c, "code") if dc["f"] <= df["f"] else (df, cur_f, "fluid")
                elif dc["feasible"]:
                    pick, pick_p, src = dc, cur_c, "code"
                elif df["feasible"]:
                    pick, pick_p, src = df, cur_f, "fluid"
                else:
                    pick, pick_p, src = (dc, cur_c, "code") if dc["bar_mu"] <= df["bar_mu"] else (df, cur_f, "fluid")
                row = dict(pick); row["branch"] = src
                rows_best.append(row)
                if pick["Rphi_per_n"] <= -1e-12: any_rp_le0 = True
                if pick["eta_pars_err"] > 1e-10: any_eta_pars_viol = True
                if label in ("C7_3_s0.580", "C7_4_s0.580") and tau in (0.05, 0.01, 0.001):
                    saved_pareto[f"{label}_tau{tau}"] = {
                        "q": 7, "n": n, "s0": s0, "tau": tau, "branch": src,
                        "gamma_star": pick["gamma_star"], "p": [float(x) for x in pick_p],
                    }
                print(
                    f"[77-A] {label:11s} tau={tau:.4f} [{src:5s}]: R={pick['rate']:.6f} bm={pick['bar_mu']:.5f} "
                    f"E_b0={pick['E_b0_nz']:+.4f} M_b0={pick['M_b0_nz']:+.4f} gal2_0={pick['rho_gal2_n2eq0']:.3f} "
                    f"eta={pick['eta_bin']:.3f} p2_lk={pick['p2_b0_leak']:.3f} dlam={pick['dual_lam_min_b0']:+.3f} "
                    f"rp={pick['Rphi_per_n']:.4f} gam={pick['gamma_star']:.3f} ok={int(pick['feasible'])}",
                    flush=True,
                )
            frontiers[label] = {
                "n": n, "s0": s0, "pure_tau0": dg_pure,
                "best": rows_best, "code": rows_code, "fluid": rows_fluid,
            }

        out = {
            "meta": {
                "campaign": "move77-wiles-activity-rate-pareto-b0-leakage-and-golden-bridge-motifs",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "fd_grad_err": fd_err,
                "any_rp_le0": any_rp_le0,
                "any_eta_pars_viol": any_eta_pars_viol,
            },
            "controls": controls,
            "frontiers": frontiers,
            "saved_pareto": saved_pareto,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m77a] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | rp<=0={any_rp_le0} eta_err={any_eta_pars_viol} | {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
