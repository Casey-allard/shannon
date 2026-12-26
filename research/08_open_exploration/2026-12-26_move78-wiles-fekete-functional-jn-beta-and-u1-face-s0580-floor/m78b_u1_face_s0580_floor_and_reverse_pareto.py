#!/usr/bin/env python3
r"""Move 78-B (wick CPU): Exact u_1-Face Activity Floor mu_n^P(0.580) vs mu_n^P(u_1)
and Reverse Pareto Frontier mu_n^*(delta; 0.580) Across C_7^{1..5} (Thm 78-2).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  Solves mu_n^*(delta; s_0) := min { bar_mu(p; s_0) : p in Delta(Z_q^n), eps_{B_0}(p; u_1) <= delta }
  where eps_{B_0}(p; u_1) := (1 / n) ln(vt_q^n * p^T K_{u_1}^{ox n} p), via exact
  Rockafellar ALM (verified by central FD in --selftest).
  At delta = 0.0, this gives the exact beta -> inf limit mu_n^P(s_0) of J_n(beta; s_0) / beta
  on the Lovasz u_1-face P_n = Delta cap ker(A_n).

  Controls: C_5^2 I_5, C_5^4 KF_chiral @ 0.650 (must hit mu^P == 0).
  Targets:  C_7^{1..5} @ s_0 = 0.580 across delta in [0.05..0.0], plus exact delta = 0 at s_0 = u_1(C_7).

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
OUT_PATH = HERE / "m78b_out.json"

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


C_M78B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define PI_VAL 3.1415926535897932384626433832795

static int dft_ready = 0;
static double C5[5][5], S5[5][5], C7[7][7], S7[7][7];

static void init_dft(void) {
    if (dft_ready) return;
    for (int k = 0; k < 5; k++) for (int x = 0; x < 5; x++) { double a = 2.0 * PI_VAL * (double)((k * x) % 5) / 5.0; C5[k][x] = cos(a); S5[k][x] = sin(a); }
    for (int k = 0; k < 7; k++) for (int x = 0; x < 7; x++) { double a = 2.0 * PI_VAL * (double)((k * x) % 7) / 7.0; C7[k][x] = cos(a); S7[k][x] = sin(a); }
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
    for (int i = 0; i < N; i++) { double z = y[i] - rho; double xv = (z > 0.0) ? z : 0.0; x[i] = xv; s += xv; }
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) { double inv = 1.0 / s; for (int i = 0; i < N; i++) x[i] *= inv; }
}

static void step_1d_q(const double *src, double *dst, int N, int q, int stride, double s0) {
    int blk = stride * q, nblk = N / blk;
    #pragma omp parallel for schedule(static) if(N >= 16807 && nblk >= 8)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        for (int c = 0; c < q; c++) {
            int cp = (c + 1 == q) ? 0 : c + 1, cm = (c == 0) ? (q - 1) : c - 1;
            const double *sc = src + base + c * stride, *sp = src + base + cp * stride, *sm = src + base + cm * stride;
            double *dc = dst + base + c * stride;
            for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
        }
    }
}

static void step_dk_1d_q(const double *src, double *dst, int N, int q, int stride, double s0) {
    int blk = stride * q, nblk = N / blk;
    #pragma omp parallel for schedule(static) if(N >= 16807 && nblk >= 8)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        for (int c = 0; c < q; c++) {
            int cp = (c + 1 == q) ? 0 : c + 1, cm = (c == 0) ? (q - 1) : c - 1;
            const double *sp = src + base + cp * stride, *sm = src + base + cm * stride;
            double *dc = dst + base + c * stride;
            for (int r = 0; r < stride; r++) dc[r] = s0 * (sp[r] + sm[r]);
        }
    }
}

static void apply_K_q(const double *x, double *y, int q, int n, int N, double s0, double *buf) {
    int st = 1; const double *cur = x; double *dst = (n % 2 == 1) ? y : buf;
    for (int j = n - 1; j >= 0; j--) { step_1d_q(cur, dst, N, q, st, s0); cur = dst; dst = (cur == y) ? buf : y; st *= q; }
}

static void apply_K_and_dK_q(const double *x, double *g, double *h, int q, int n, int N, double s0, double *b1, double *b2, double *b3) {
    int strides[16], st = 1; for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    apply_K_q(x, g, q, n, N, s0, b1);
    memset(h, 0, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        step_dk_1d_q(x, b1, N, q, strides[j], s0);
        const double *cur = b1; double *dst = b2;
        for (int m = 0; m < n; m++) {
            if (m == j) continue;
            step_1d_q(cur, dst, N, q, strides[m], s0);
            cur = dst; dst = (cur == b2) ? b3 : b2;
        }
        for (int i = 0; i < N; i++) h[i] += cur[i];
    }
}

static double eval_rev_alm(const double *p, int q, int n, int N, double s0, double u1, double vt,
                           double delta, double lam, double rho,
                           double *grad, double *gs, double *hs, double *gu, double *b1, double *b2, double *b3,
                           double *out_bm, double *out_ep, double *out_fs, double *out_fu) {
    apply_K_and_dK_q(p, gs, hs, q, n, N, s0, b1, b2, b3);
    apply_K_q(p, gu, q, n, N, u1, b1);
    double fs = 0.0, ph = 0.0, fu = 0.0;
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; fu += p[i] * gu[i]; }
    double nf = (double)n * fs;
    double bm = (nf > 1e-30) ? (ph / nf) : 0.0;
    double ep = (fu > 1e-300) ? (((double)n * log(vt) + log(fu)) / (double)n) : 0.0;
    double c = ep - delta;
    double u = lam + rho * c;
    double w = (u > 0.0) ? u : 0.0;
    double phi = bm + (w * w - lam * lam) / (2.0 * rho);
    double c1 = (nf > 1e-30) ? (2.0 / nf) : 0.0;
    double nbm = (double)n * bm;
    double c2 = (fu > 1e-300) ? (2.0 * w / ((double)n * fu)) : 0.0;
    for (int i = 0; i < N; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]) + c2 * gu[i];
    *out_bm = bm; *out_ep = ep; *out_fs = fs; *out_fu = fu;
    return phi;
}

void m78b_eval_alm_grad(const double *p, int q, int n, double s0, double u1, double vt,
                        double delta, double lam, double rho, double *out_sc, double *out_grad) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *gu = (double *)malloc((size_t)N * sizeof(double)), *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double)), *b3 = (double *)malloc((size_t)N * sizeof(double));
    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    out_sc[0] = eval_rev_alm(p, q, n, N, s0, u1, vt, delta, lam, rho, out_grad, gs, hs, gu, b1, b2, b3, &bm, &ep, &fs, &fu);
    out_sc[1] = bm; out_sc[2] = ep; out_sc[3] = fs; out_sc[4] = fu;
    free(gs); free(hs); free(gu); free(b1); free(b2); free(b3);
}

void m78b_solve_rev_alm(int q, int n, double s0, double u1, double vt, double delta, double *p,
                        int alm_stages, int sub_steps, double *out_st /* [6]: bm, eps, fs, fu, kkt, lam */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double)), *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double)), *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *gu = (double *)malloc((size_t)N * sizeof(double)), *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double)), *b3 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double)), *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    double lam = 0.0, rho = 50.0, prev_viol = 1e30;
    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0, kkt = 1e30;
    for (int os = 0; os < alm_stages; os++) {
        double phi = eval_rev_alm(p, q, n, N, s0, u1, vt, delta, lam, rho, grad, gs, hs, gu, b1, b2, b3, &bm, &ep, &fs, &fu);
        double hist[8]; for (int k = 0; k < 8; k++) hist[k] = phi;
        double alpha = fmin(0.5, 1.0 / (rho * 0.25 + 1.0));
        for (int it = 0; it < sub_steps; it++) {
            double pg = 0.0; for (int i = 0; i < N; i++) pg += p[i] * grad[i];
            double rk = -1e30, rs = 0.0;
            for (int i = 0; i < N; i++) { double di = pg - grad[i]; if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di); }
            kkt = (rk > rs) ? rk : rs;
            if (kkt <= 1e-9) break;
            double ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > ref) ref = hist[k];
            double a_try = alpha; int acc = 0;
            for (int bt = 0; bt < 18; bt++) {
                for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
                proj_simplex(N, y, pt, sv, svt, scand);
                double gd = 0.0; for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
                double bmt = 0.0, ept = 0.0, fst = 0.0, fut = 0.0;
                double phit = eval_rev_alm(pt, q, n, N, s0, u1, vt, delta, lam, rho, gt, gs, hs, gu, b1, b2, b3, &bmt, &ept, &fst, &fut);
                if (phit <= ref + 1e-4 * gd || phit < phi - 1e-15) {
                    memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, grad, (size_t)N * sizeof(double));
                    memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(grad, gt, (size_t)N * sizeof(double));
                    phi = phit; bm = bmt; ep = ept; fs = fst; fu = fut;
                    hist[(it + 1) & 7] = phi;
                    double ss = 0.0, sy = 0.0, yy = 0.0;
                    for (int i = 0; i < N; i++) { double si = p[i] - pp[i], yi = grad[i] - gp[i]; ss += si * si; sy += si * yi; yy += yi * yi; }
                    if (sy > 1e-30 && ss > 1e-30) { alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy); if (alpha > 1e3) alpha = 1e3; if (alpha < 1e-10) alpha = 1e-10; }
                    else alpha = fmin(1e3, a_try * 1.5);
                    acc = 1; break;
                }
                a_try *= 0.35; if (a_try < 1e-14) break;
            }
            if (!acc) break;
        }
        double viol = ep - delta;
        double u = lam + rho * viol;
        lam = (u > 0.0) ? u : 0.0;
        if (viol <= 1e-10 && kkt <= 1e-7) break;
        if (viol > 1e-10 && viol > 0.3 * prev_viol) rho = fmin(1e10, rho * 5.0);
        prev_viol = (viol > 0.0) ? viol : 0.0;
    }
    eval_rev_alm(p, q, n, N, s0, u1, vt, delta, lam, rho, grad, gs, hs, gu, b1, b2, b3, &bm, &ep, &fs, &fu);
    double pg = 0.0; for (int i = 0; i < N; i++) pg += p[i] * grad[i];
    double rk = -1e30, rs = 0.0;
    for (int i = 0; i < N; i++) { double di = pg - grad[i]; if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di); }
    kkt = (rk > rs) ? rk : rs;
    out_st[0] = bm; out_st[1] = ep; out_st[2] = fs; out_st[3] = fu; out_st[4] = kkt; out_st[5] = lam;

    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(gu); free(b1); free(b2); free(b3); free(sv); free(svt); free(scand);
}

static void fft_nd_q(double *re, double *im, int q, int n, int N) {
    init_dft(); int stride = 1;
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
                        double c = (q == 7) ? C7[k][x] : C5[k][x], s = -((q == 7) ? S7[k][x] : S5[k][x]);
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

void m78b_diag(const double *p, int q, int n, double s0, double *out_v /* [6]: E_b0, max_phat_b0, gal2_0, eta, r2_n, rp_n */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int strides[16], st = 1; for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    double *g = (double *)malloc((size_t)N * sizeof(double)), *pr = (double *)malloc((size_t)N * sizeof(double));
    double *pim = (double *)calloc((size_t)N, sizeof(double)), *pw = (double *)malloc((size_t)N * sizeof(double));
    apply_K_q(p, g, q, n, N, s0, pr);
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
    double e_b0 = 0.0, max_pb0 = 0.0, p1z = 0.0, pi2z = 0.0;
    for (int i = 0; i < N; i++) {
        int t = i, kn = 0, n2 = 0, idx2 = 0; double lm = 1.0;
        for (int j = n - 1; j >= 0; j--) {
            int m = t % q; t /= q; lm *= lam_tab[m];
            if (q == 7 && (m == 2 || m == 5)) n2++;
            if (m == klo || m == khi) kn++;
            idx2 += ((2 * m) % q) * strides[j];
        }
        if (i != 0 && kn == 0) { e_b0 += lm * pw[i] / ((double)N * fs); double amp = sqrt(pw[i]); if (amp > max_pb0) max_pb0 = amp; }
        if (kn == 1 && n2 == 0) { p1z += pw[i]; pi2z += pw[idx2]; }
    }
    double gal2_0 = (p1z > 1e-30) ? (pi2z / p1z) : 0.0;

    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = pr, *Bn = pim;
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) step_1d_q(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, q, strides[t], s0);
    double iz = (fs > 0.0) ? (1.0 / fs) : 0.0;
    memcpy(B, p, (size_t)N * sizeof(double));
    double sea = 0.0, sphi = 0.0, sr2 = 0.0;
    for (int t = 0; t < n; t++) {
        int sj = strides[t], blk = sj * q, nblk = N / blk;
        const double *Ft = F + (size_t)t * (size_t)N, *Ft1 = F + (size_t)(t + 1) * (size_t)N;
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
                    sea += w * (qp + qm); sphi += w * phi3_val(ci); sr2 += w * (-log(ci));
                }
            }
        }
        if (t + 1 < n) { step_1d_q(B, Bn, N, q, sj, s0); double *tmp = B; B = Bn; Bn = tmp; }
    }
    free(F);
    double ln_is = log(1.0 / s0);
    out_v[0] = e_b0; out_v[1] = max_pb0; out_v[2] = gal2_0; out_v[3] = eta;
    out_v[4] = (sr2 - sea * ln_is) / (double)n;
    out_v[5] = (sphi - sea * ln_is) / (double)n;
    free(g); free(pr); free(pim); free(pw);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m78b_engine.c"
    so_path = tmp_dir / "m78b_engine.so"
    c_path.write_text(C_M78B_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)
    lib.m78b_eval_alm_grad.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, dptr, dptr]
    lib.m78b_solve_rev_alm.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, dptr, ctypes.c_int, ctypes.c_int, dptr]
    lib.m78b_diag.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, dptr]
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


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m78b] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)

    try:
        rng = np.random.default_rng(78002)
        pt = np.ascontiguousarray(rng.random(343) + 0.1, dtype=np.float64); pt /= pt.sum()
        dv = rng.standard_normal(343); dv -= dv.mean(); dv /= math.sqrt(float(np.sum(dv * dv)))
        sc = np.zeros(5, dtype=np.float64); gr = np.zeros(343, dtype=np.float64)
        lib.m78b_eval_alm_grad(pt.ctypes.data_as(dptr), 7, 3, 0.580, U1_C7, VT_C7, 0.005, 2.0, 100.0, sc.ctypes.data_as(dptr), gr.ctypes.data_as(dptr))
        an = float(np.sum(gr * dv))
        eps = 1e-7
        sc1 = np.zeros(5, dtype=np.float64); sc2 = np.zeros(5, dtype=np.float64); gt = np.zeros(343, dtype=np.float64)
        p1 = np.ascontiguousarray(pt + eps * dv, dtype=np.float64)
        p2 = np.ascontiguousarray(pt - eps * dv, dtype=np.float64)
        lib.m78b_eval_alm_grad(p1.ctypes.data_as(dptr), 7, 3, 0.580, U1_C7, VT_C7, 0.005, 2.0, 100.0, sc1.ctypes.data_as(dptr), gt.ctypes.data_as(dptr))
        lib.m78b_eval_alm_grad(p2.ctypes.data_as(dptr), 7, 3, 0.580, U1_C7, VT_C7, 0.005, 2.0, 100.0, sc2.ctypes.data_as(dptr), gt.ctypes.data_as(dptr))
        fd = (sc1[0] - sc2[0]) / (2.0 * eps)
        fd_err = abs(an - fd) / max(1e-12, abs(fd))
        assert fd_err < 1e-7
        print(f"[m78b] Self-test PASS: fd_err={fd_err:.2e}", flush=True)
        if args.selftest:
            print("[m78b] --selftest complete!", flush=True)
            return

        def solve_one(q, n, s0, u1, vt, delta, p_init):
            p = np.ascontiguousarray(np.maximum(p_init.copy(), 0.0), dtype=np.float64); p /= p.sum()
            st = np.zeros(6, dtype=np.float64)
            lib.m78b_solve_rev_alm(q, n, s0, u1, vt, delta, p.ctypes.data_as(dptr), 20, 1500, st.ctypes.data_as(dptr))
            dv = np.zeros(6, dtype=np.float64)
            lib.m78b_diag(p.ctypes.data_as(dptr), q, n, s0, dv.ctypes.data_as(dptr))
            return p, {
                "delta": delta, "bar_mu": float(st[0]), "eps_B0": float(st[1]),
                "rate_s0": float(st[2]) ** (-1.0 / n), "rate_u1": float(st[3]) ** (-1.0 / n),
                "kkt": float(st[4]), "lam_alm": float(st[5]),
                "E_b0_s0": float(dv[0]), "max_phat_b0": float(dv[1]), "gal2_0": float(dv[2]),
                "eta_bin": float(dv[3]), "R2_per_n": float(dv[4]), "Rphi_per_n": float(dv[5]),
                "supp": int(np.sum(p > 1e-12)),
                "feasible": bool(float(st[1]) <= delta + 1e-6),
            }

        # C_5 controls at s_0 = 0.650, delta = 0
        c5_ctrls = {}
        for nm, pts, n in [
            ("C5_2_I5", [(t, (2 * t) % 5) for t in range(5)], 2),
            ("C5_4_KF_chiral", [tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()], 4),
        ]:
            _, r = solve_one(5, n, 0.650, U1_C5, VT_C5, 0.0, make_indicator(pts, 5, n))
            c5_ctrls[nm] = r
            print(f"[78-B CTRL] {nm:15s}@0.650 d=0: bm={r['bar_mu']:.2e} eps={r['eps_B0']:.2e}", flush=True)

        # C_7^{1..5} reverse Pareto @ s_0 = 0.580 and exact delta=0 u_1-face comparison vs s_0 = u_1
        wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
        wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
        m75_sv = json.loads(IN_M75A.read_text(encoding="utf-8"))["saved_vecs"]
        m72_p2 = np.array(json.loads(IN_M72B.read_text(encoding="utf-8"))["saved_best"]["P2_best"]["p"], dtype=np.float64)
        def load_m75(k):
            o = m75_sv[k]
            if "p" in o: return np.array(o["p"], dtype=np.float64)
            v = np.zeros(int(o["N"]), dtype=np.float64); v[o["idx"]] = o["val"]; return v
        hp = make_indicator([(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 4 * z) % 7 == 0], 7, 3)
        p1_opt = np.full(7, 1.0 / 7.0, dtype=np.float64)
        # Solve exact 1D P_1^*
        p1_opt, _ = solve_one(7, 1, 0.580, U1_C7, VT_C7, 0.0, p1_opt)
        seeds_map = {
            1: [("unif", np.full(7, 1.0 / 7.0)), ("p1", p1_opt)],
            2: [("p2", m72_p2), ("p1sq", prod_vec(p1_opt, p1_opt)), ("I10", make_indicator([(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], 7, 2))],
            3: [("Hperp", hp), ("S87", load_m75("C7_3_fluid_S87_s0.5800")), ("I33", make_indicator([tuple(int(x) for x in ln.split()) for ln in (wdir3 / "seed_C7_d3_M33.txt").read_text().splitlines() if ln.strip()], 7, 3))],
            4: [("Hp_p1", prod_vec(hp, p1_opt)), ("p2sq", load_m75("C7_4_fluid_p2sq_s0.5800")), ("I108", make_indicator([tuple(int(x) for x in ln.split()) for ln in (wdir1 / "d4_M108.txt").read_text().splitlines() if ln.strip()], 7, 4))],
            5: [("Hp_p2", prod_vec(hp, m72_p2)), ("S87_p2", load_m75("C7_5_fluid_S87_p2_s0.5800")), ("I367", make_indicator([tuple(int(x) for x in ln.split()) for ln in (wdir1 / "d5_M367.txt").read_text().splitlines() if ln.strip()], 7, 5))],
        }
        deltas = [0.05, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0001, 0.0]
        rev_pareto = {}
        u1_face_cmp = {}
        saved_face = {}

        for n in range(1, 6):
            rows = []
            for delta in deltas:
                best_r = None; best_p = None; best_s = ""
                slist = list(seeds_map[n])
                if n >= 2:
                    rp = rng.random(7 ** n) ** 2; rp /= rp.sum(); slist.append(("rand", rp))
                for sname, sp in slist:
                    ps, rec = solve_one(7, n, 0.580, U1_C7, VT_C7, delta, sp)
                    if best_r is None or (rec["feasible"] and (not best_r["feasible"] or rec["bar_mu"] < best_r["bar_mu"])) or ((not best_r["feasible"]) and rec["eps_B0"] < best_r["eps_B0"]):
                        best_r = rec; best_p = ps; best_s = sname
                assert best_r is not None and best_p is not None
                best_r["src"] = best_s
                rows.append(best_r)
                if delta == 0.0:
                    # Also solve exact delta=0 at s_0 = u_1(C_7) for direct comparison
                    _, ru1 = solve_one(7, n, U1_C7, U1_C7, VT_C7, 0.0, best_p)
                    u1_face_cmp[f"n{n}"] = {"s0580": best_r, "su1": ru1}
                    if n in (2, 3, 4):
                        saved_face[f"C7_{n}_delta0"] = {"n": n, "s0": 0.580, "p": [float(x) for x in best_p]}
                if delta in (0.05, 0.01, 0.001, 0.0):
                    print(
                        f"[78-B] C7^{n} d={delta:.4f} [{best_s:6s}]: bm={best_r['bar_mu']:.5f} eps={best_r['eps_B0']:.2e} "
                        f"maxB0={best_r['max_phat_b0']:.2e} R_s0={best_r['rate_s0']:.5f} rp={best_r['Rphi_per_n']:.4f} "
                        f"gal2={best_r['gal2_0']:.3f} ok={int(best_r['feasible'])}",
                        flush=True,
                    )
            rev_pareto[f"n{n}"] = rows
            print(f"[78-B FACE] C7^{n}: mu^P(0.580)={u1_face_cmp[f'n{n}']['s0580']['bar_mu']:.6f} vs mu^P(u_1)={u1_face_cmp[f'n{n}']['su1']['bar_mu']:.6f}", flush=True)

        out = {
            "meta": {
                "campaign": "move78-wiles-fekete-functional-jn-beta-and-u1-face-s0580-floor",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "fd_grad_err": fd_err,
            },
            "c5_controls": c5_ctrls,
            "rev_pareto": rev_pareto,
            "u1_face_cmp": u1_face_cmp,
            "saved_face": saved_face,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m78b] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
