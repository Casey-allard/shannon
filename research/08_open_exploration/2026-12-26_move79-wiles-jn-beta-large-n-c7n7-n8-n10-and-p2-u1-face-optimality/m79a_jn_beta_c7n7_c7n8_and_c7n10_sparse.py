#!/usr/bin/env python3
r"""Move 79-A (wick CPU): Large-n Wiles Fekete Functional J_n(beta; 0.580)
on Full C_7^7 (N=823,543), Full C_7^8 (I_12143, N=5,764,801), and
Exact Sparse-Support C_7^10 (I_134705 + Weak Holes, N=282,475,249) (Thm 79-1).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  J_n(beta; s_0) := min_{p in Delta(Z_q^n)} ( bar_mu(p; s_0) + (beta / n) ln(vt_q^n * p^T K_{u_1}^{ox n} p) ).

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
Uses exact O(n) product-rule fused stencil for (K_s p, dK_s p), y_max - 1 pre-filtered
Condat simplex projection, and exact half-split bucket CSR Hamming-distance engine
for sparse-support C_7^10.
"""
from __future__ import annotations

import argparse
import ast
import ctypes
import hashlib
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

IN_M78A = REPO / "research/08_open_exploration/2026-12-26_move78-wiles-fekete-functional-jn-beta-and-u1-face-s0580-floor/m78a_out.json"
IN_M78B = REPO / "research/08_open_exploration/2026-12-26_move78-wiles-fekete-functional-jn-beta-and-u1-face-s0580-floor/m78b_out.json"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
SEED_D7 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
SEED_D8 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt"
SEED_D10 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d10_M134705.json"
SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
OUT_PATH = HERE / "m79a_out.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
INV_PHI = (math.sqrt(5.0) - 1.0) / 2.0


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


C_M79A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static void proj_simplex(int N, const double *y, double *x, double *v, double *vt, double *cand, int par) {
    double ymax = -1e300; int imax = 0;
    if (par && N >= 117649) {
        #pragma omp parallel
        {
            double lmax = -1e300; int limax = 0;
            #pragma omp for nowait schedule(static)
            for (int i = 0; i < N; i++) {
                if (y[i] > lmax) { lmax = y[i]; limax = i; }
            }
            #pragma omp critical
            {
                if (lmax > ymax) { ymax = lmax; imax = limax; }
            }
        }
    } else {
        for (int i = 0; i < N; i++) if (y[i] > ymax) { ymax = y[i]; imax = i; }
    }
    double lo = ymax - 1.0;
    int M = 0;
    for (int i = 0; i < N; i++) if (y[i] > lo) cand[M++] = y[i];
    if (M <= 1) {
        if (par && N >= 117649) {
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < N; i++) x[i] = 0.0;
        } else {
            memset(x, 0, (size_t)N * sizeof(double));
        }
        x[imax] = 1.0;
        return;
    }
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
    #pragma omp parallel for reduction(+:s) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { double z = y[i] - rho; double xv = (z > 0.0) ? z : 0.0; x[i] = xv; s += xv; }
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) {
        double inv = 1.0 / s;
        #pragma omp parallel for schedule(static) if(par && N >= 117649)
        for (int i = 0; i < N; i++) x[i] *= inv;
    }
}

static void step_1d_q(const double *src, double *dst, int N, int q, int stride, double c, int par) {
    int blk = stride * q, nblk = N / blk;
    if (par && N >= 16807) {
        if (nblk >= 8) {
            #pragma omp parallel for schedule(static)
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int k = 0; k < q; k++) {
                    int kp = (k + 1 == q) ? 0 : k + 1;
                    int km = (k == 0) ? (q - 1) : k - 1;
                    const double *sc = src + base + k * stride;
                    const double *sp = src + base + kp * stride;
                    const double *sm = src + base + km * stride;
                    double *dc = dst + base + k * stride;
                    for (int r = 0; r < stride; r++) dc[r] = sc[r] + c * (sp[r] + sm[r]);
                }
            }
        } else {
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int k = 0; k < q; k++) {
                    int kp = (k + 1 == q) ? 0 : k + 1;
                    int km = (k == 0) ? (q - 1) : k - 1;
                    const double *sc = src + base + k * stride;
                    const double *sp = src + base + kp * stride;
                    const double *sm = src + base + km * stride;
                    double *dc = dst + base + k * stride;
                    #pragma omp parallel for schedule(static)
                    for (int r = 0; r < stride; r++) dc[r] = sc[r] + c * (sp[r] + sm[r]);
                }
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < q; k++) {
                int kp = (k + 1 == q) ? 0 : k + 1;
                int km = (k == 0) ? (q - 1) : k - 1;
                const double *sc = src + base + k * stride;
                const double *sp = src + base + kp * stride;
                const double *sm = src + base + km * stride;
                double *dc = dst + base + k * stride;
                for (int r = 0; r < stride; r++) dc[r] = sc[r] + c * (sp[r] + sm[r]);
            }
        }
    }
}

/* Fused product-rule step:
   g_dst = T(g_src)
   h_dst = T(h_src) + T_prime(g_src)
   Exact O(n) evaluation of (K_s^{ox n} x, dK_s^{ox n} x) in a single pass! */
static void step_1d_fused(const double *gsrc, const double *hsrc,
                          double *gdst, double *hdst,
                          int N, int q, int stride, double s0, int par) {
    int blk = stride * q, nblk = N / blk;
    if (par && N >= 16807) {
        if (nblk >= 8) {
            #pragma omp parallel for schedule(static)
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int k = 0; k < q; k++) {
                    int kp = (k + 1 == q) ? 0 : k + 1;
                    int km = (k == 0) ? (q - 1) : k - 1;
                    const double *gc = gsrc + base + k * stride;
                    const double *gp = gsrc + base + kp * stride;
                    const double *gm = gsrc + base + km * stride;
                    const double *hc = hsrc + base + k * stride;
                    const double *hp = hsrc + base + kp * stride;
                    const double *hm = hsrc + base + km * stride;
                    double *gd = gdst + base + k * stride;
                    double *hd = hdst + base + k * stride;
                    for (int r = 0; r < stride; r++) {
                        double gsum = s0 * (gp[r] + gm[r]);
                        gd[r] = gc[r] + gsum;
                        hd[r] = hc[r] + s0 * (hp[r] + hm[r]) + gsum;
                    }
                }
            }
        } else {
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int k = 0; k < q; k++) {
                    int kp = (k + 1 == q) ? 0 : k + 1;
                    int km = (k == 0) ? (q - 1) : k - 1;
                    const double *gc = gsrc + base + k * stride;
                    const double *gp = gsrc + base + kp * stride;
                    const double *gm = gsrc + base + km * stride;
                    const double *hc = hsrc + base + k * stride;
                    const double *hp = hsrc + base + kp * stride;
                    const double *hm = hsrc + base + km * stride;
                    double *gd = gdst + base + k * stride;
                    double *hd = hdst + base + k * stride;
                    #pragma omp parallel for schedule(static)
                    for (int r = 0; r < stride; r++) {
                        double gsum = s0 * (gp[r] + gm[r]);
                        gd[r] = gc[r] + gsum;
                        hd[r] = hc[r] + s0 * (hp[r] + hm[r]) + gsum;
                    }
                }
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < q; k++) {
                int kp = (k + 1 == q) ? 0 : k + 1;
                int km = (k == 0) ? (q - 1) : k - 1;
                const double *gc = gsrc + base + k * stride;
                const double *gp = gsrc + base + kp * stride;
                const double *gm = gsrc + base + km * stride;
                const double *hc = hsrc + base + k * stride;
                const double *hp = hsrc + base + kp * stride;
                const double *hm = hsrc + base + km * stride;
                double *gd = gdst + base + k * stride;
                double *hd = hdst + base + k * stride;
                for (int r = 0; r < stride; r++) {
                    double gsum = s0 * (gp[r] + gm[r]);
                    gd[r] = gc[r] + gsum;
                    hd[r] = hc[r] + s0 * (hp[r] + hm[r]) + gsum;
                }
            }
        }
    }
}

static void apply_K_q(const double *x, double *y, double *buf, int q, int n, int N, double c, int par) {
    int st = 1; const double *cur = x; double *dst = (n % 2 == 1) ? y : buf;
    for (int j = n - 1; j >= 0; j--) {
        step_1d_q(cur, dst, N, q, st, c, par);
        cur = dst; dst = (cur == y) ? buf : y; st *= q;
    }
}

static void apply_K_and_dK_fused(const double *x, double *g, double *h, double *b1, double *b2,
                                 int q, int n, int N, double s0, int par) {
    int st = 1;
    const double *gc = NULL, *hc = NULL;
    double *gd = NULL, *hd = NULL;
    /* Clean non-aliasing scheme: step 0 reads (x, 0) and writes (g0, h0). */
    double *g0 = (n % 2 == 1) ? g : b1;
    double *h0 = (n % 2 == 1) ? h : b2;
    int blk = st * q, nblk = N / blk;
    if (par && N >= 16807 && nblk >= 8) {
        #pragma omp parallel for schedule(static)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < q; k++) {
                int kp = (k + 1 == q) ? 0 : k + 1;
                int km = (k == 0) ? (q - 1) : k - 1;
                const double *xc = x + base + k * st;
                const double *xp = x + base + kp * st;
                const double *xm = x + base + km * st;
                double *og = g0 + base + k * st;
                double *oh = h0 + base + k * st;
                for (int r = 0; r < st; r++) {
                    double gs = s0 * (xp[r] + xm[r]);
                    og[r] = xc[r] + gs;
                    oh[r] = gs;
                }
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < q; k++) {
                int kp = (k + 1 == q) ? 0 : k + 1;
                int km = (k == 0) ? (q - 1) : k - 1;
                const double *xc = x + base + k * st;
                const double *xp = x + base + kp * st;
                const double *xm = x + base + km * st;
                double *og = g0 + base + k * st;
                double *oh = h0 + base + k * st;
                for (int r = 0; r < st; r++) {
                    double gs = s0 * (xp[r] + xm[r]);
                    og[r] = xc[r] + gs;
                    oh[r] = gs;
                }
            }
        }
    }
    gc = g0; hc = h0;
    gd = (gc == g) ? b1 : g;
    hd = (hc == h) ? b2 : h;
    st *= q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused(gc, hc, gd, hd, N, q, st, s0, par);
        gc = gd; hc = hd;
        gd = (gc == g) ? b1 : g;
        hd = (hc == h) ? b2 : h;
        st *= q;
    }
}

static double eval_J_dense(int q, int n, int N, double s0, double u1, double vt, double beta, int par,
                           const double *p, double *grad, double *gs, double *hs, double *gu,
                           double *b1, double *b2,
                           double *out_bm, double *out_eps, double *out_fs, double *out_fu) {
    apply_K_and_dK_fused(p, gs, hs, b1, b2, q, n, N, s0, par);
    apply_K_q(p, gu, b1, q, n, N, u1, par);
    double fs = 0.0, ph = 0.0, fu = 0.0;
    #pragma omp parallel for reduction(+:fs,ph,fu) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; fu += p[i] * gu[i]; }
    double nf = (double)n * fs;
    double bm = (nf > 1e-30) ? (ph / nf) : 0.0;
    double eps_b0 = (fu > 1e-300) ? (((double)n * log(vt) + log(fu)) / (double)n) : 0.0;
    double J = bm + beta * eps_b0;
    double c1 = (nf > 1e-30) ? (2.0 / nf) : 0.0;
    double nbm = (double)n * bm;
    double c2 = (fu > 1e-300) ? (2.0 * beta / ((double)n * fu)) : 0.0;
    #pragma omp parallel for schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]) + c2 * gu[i];
    *out_bm = bm; *out_eps = eps_b0; *out_fs = fs; *out_fu = fu;
    return J;
}

void m79a_eval_dense_grad(int q, int n, double s0, double u1, double vt, double beta,
                          const double *p, double *out_sc, double *out_grad) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *gu = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    out_sc[0] = eval_J_dense(q, n, N, s0, u1, vt, beta, 0, p, out_grad, gs, hs, gu, b1, b2, &bm, &ep, &fs, &fu);
    out_sc[1] = bm; out_sc[2] = ep; out_sc[3] = fs; out_sc[4] = fu;
    free(gs); free(hs); free(gu); free(b1); free(b2);
}

void m79a_apply_K_dense(int q, int n, double s0, int par, const double *x, double *y) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    apply_K_q(x, y, b1, q, n, N, s0, par);
    free(b1);
}

void m79a_minimize_dense(int q, int n, double s0, double u1, double vt, double beta, int par,
                         double *p, int max_iters, double tol,
                         double *out_stats /* [7]: J, bm, eps, fs, fu, kkt, iters */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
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
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    double J = eval_J_dense(q, n, N, s0, u1, vt, beta, par, p, grad, gs, hs, gu, b1, b2, &bm, &ep, &fs, &fu);
    double hist[8]; for (int k = 0; k < 8; k++) hist[k] = J;
    double alpha = 0.02 / (beta + 1.0); if (alpha < 1e-5) alpha = 1e-5;
    double kkt = 1e30; int it = 0;

    for (it = 0; it < max_iters; it++) {
        double pg = 0.0;
        #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) pg += p[i] * grad[i];
        double rk = -1e30, rs = 0.0;
        #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) {
            double di = pg - grad[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        kkt = (rk > rs) ? rk : rs;
        if (kkt <= tol) break;

        double J_ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > J_ref) J_ref = hist[k];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 16; bt++) {
            #pragma omp parallel for schedule(static) if(par && N >= 16807)
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(N, y, pt, sv, svt, scand, par);
            double gd = 0.0;
            #pragma omp parallel for reduction(+:gd) schedule(static) if(par && N >= 16807)
            for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
            double bmt = 0.0, ept = 0.0, fst = 0.0, fut = 0.0;
            double Jt = eval_J_dense(q, n, N, s0, u1, vt, beta, par, pt, gt, gs, hs, gu, b1, b2, &bmt, &ept, &fst, &fut);
            if (Jt <= J_ref + 1e-4 * gd || Jt < J - 1e-15) {
                if (par && N >= 117649) {
                    #pragma omp parallel for schedule(static)
                    for (int i = 0; i < N; i++) { pp[i] = p[i]; gp[i] = grad[i]; p[i] = pt[i]; grad[i] = gt[i]; }
                } else {
                    memcpy(pp, p, (size_t)N * sizeof(double));
                    memcpy(gp, grad, (size_t)N * sizeof(double));
                    memcpy(p, pt, (size_t)N * sizeof(double));
                    memcpy(grad, gt, (size_t)N * sizeof(double));
                }
                J = Jt; bm = bmt; ep = ept; fs = fst; fu = fut;
                hist[(it + 1) & 7] = J;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 16807)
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

    J = eval_J_dense(q, n, N, s0, u1, vt, beta, par, p, grad, gs, hs, gu, b1, b2, &bm, &ep, &fs, &fu);
    double pg = 0.0;
    #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) pg += p[i] * grad[i];
    double rk = -1e30, rs = 0.0;
    #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) {
        double di = pg - grad[i];
        if (di > rk) rk = di;
        if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
    }
    kkt = (rk > rs) ? rk : rs;
    out_stats[0] = J; out_stats[1] = bm; out_stats[2] = ep;
    out_stats[3] = fs; out_stats[4] = fu; out_stats[5] = kkt; out_stats[6] = (double)it;

    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(gu); free(b1); free(b2); free(sv); free(svt); free(scand);
}

/* ================= SPARSE HALF-SPLIT BUCKET ENGINE ================= */

static inline int cyc_dist_ok(int a, int b, int q) {
    int d = a - b; if (d < 0) d = -d; if (d > q - d) d = q - d;
    return d <= 1;
}

static inline int code_half(const uint8_t *pt, int off, int len, int q) {
    int c = 0;
    for (int j = 0; j < len; j++) c = c * q + (int)pt[off + j];
    return c;
}

static int build_left_index(int m, int q, int n, int nL, const uint8_t *pts,
                            int **out_bptr, int **out_ord) {
    int nb = 1; for (int j = 0; j < nL; j++) nb *= q;
    int *cnt = (int *)calloc((size_t)nb, sizeof(int));
    for (int i = 0; i < m; i++) cnt[code_half(pts + (size_t)i * (size_t)n, 0, nL, q)]++;
    int *bptr = (int *)malloc((size_t)(nb + 1) * sizeof(int));
    bptr[0] = 0;
    for (int b = 0; b < nb; b++) bptr[b + 1] = bptr[b] + cnt[b];
    int *cur = (int *)malloc((size_t)nb * sizeof(int));
    memcpy(cur, bptr, (size_t)nb * sizeof(int));
    int *ord = (int *)malloc((size_t)m * sizeof(int));
    for (int i = 0; i < m; i++) {
        int b = code_half(pts + (size_t)i * (size_t)n, 0, nL, q);
        ord[cur[b]++] = i;
    }
    free(cnt); free(cur);
    *out_bptr = bptr; *out_ord = ord;
    return nb;
}

static void gen_left_adj(const uint8_t *u, int q, int nL, int *codes, int *dists, int *out_cnt) {
    int ncomb = 1; for (int j = 0; j < nL; j++) ncomb *= 3;
    int c_mult[16]; int p = 1;
    for (int j = nL - 1; j >= 0; j--) { c_mult[j] = p; p *= q; }
    int base = code_half(u, 0, nL, q);
    for (int mask = 0; mask < ncomb; mask++) {
        int t = mask, code = base, dl = 0;
        for (int j = 0; j < nL; j++) {
            int s = t % 3; t /= 3;
            int uj = (int)u[j];
            if (s == 1) {
                int vj = (uj + 1 == q) ? 0 : uj + 1;
                code += (vj - uj) * c_mult[j]; dl++;
            } else if (s == 2) {
                int vj = (uj == 0) ? (q - 1) : uj - 1;
                code += (vj - uj) * c_mult[j]; dl++;
            }
        }
        codes[mask] = code; dists[mask] = dl;
    }
    *out_cnt = ncomb;
}

/* Verify zero strong-product edges inside pts[0..m-1] and return total edge violations */
int64_t m79a_sparse_check_edges(int m, int q, int n, const uint8_t *pts, int par) {
    int nL = n / 2; if (nL < 1) nL = 1; if (nL > n) nL = n;
    int *bptr = NULL, *ord = NULL;
    build_left_index(m, q, n, nL, pts, &bptr, &ord);
    int max_comb = 1; for (int j = 0; j < nL; j++) max_comb *= 3;
    int64_t viol = 0;
    #pragma omp parallel reduction(+:viol) if(par && m >= 1024)
    {
        int *codes = (int *)malloc((size_t)max_comb * sizeof(int));
        int *dists = (int *)malloc((size_t)max_comb * sizeof(int));
        #pragma omp for schedule(dynamic, 256)
        for (int i = 0; i < m; i++) {
            const uint8_t *u = pts + (size_t)i * (size_t)n;
            int nc = 0; gen_left_adj(u, q, nL, codes, dists, &nc);
            for (int c = 0; c < nc; c++) {
                int bk = codes[c];
                for (int t = bptr[bk]; t < bptr[bk + 1]; t++) {
                    int j = ord[t];
                    if (j <= i) continue;
                    const uint8_t *v = pts + (size_t)j * (size_t)n;
                    int ok = 1;
                    for (int k = nL; k < n; k++) {
                        if (!cyc_dist_ok((int)u[k], (int)v[k], q)) { ok = 0; break; }
                    }
                    if (ok) viol++;
                }
            }
        }
        free(codes); free(dists);
    }
    free(bptr); free(ord);
    return viol;
}

/* Score candidate points against base IS points: d_I(cand[i]; s0) = sum_{v in I, adj} s0^h(u,v) */
void m79a_sparse_score_dom(int m_base, const uint8_t *base_pts,
                           int m_cand, const uint8_t *cand_pts,
                           int q, int n, double s0, int par, double *out_scores) {
    int nL = n / 2; if (nL < 1) nL = 1; if (nL > n) nL = n;
    int *bptr = NULL, *ord = NULL;
    build_left_index(m_base, q, n, nL, base_pts, &bptr, &ord);
    double ptab[32]; ptab[0] = 1.0; for (int k = 1; k <= n; k++) ptab[k] = ptab[k - 1] * s0;
    int max_comb = 1; for (int j = 0; j < nL; j++) max_comb *= 3;
    #pragma omp parallel if(par && m_cand >= 1024)
    {
        int *codes = (int *)malloc((size_t)max_comb * sizeof(int));
        int *dists = (int *)malloc((size_t)max_comb * sizeof(int));
        #pragma omp for schedule(dynamic, 256)
        for (int i = 0; i < m_cand; i++) {
            const uint8_t *u = cand_pts + (size_t)i * (size_t)n;
            int nc = 0; gen_left_adj(u, q, nL, codes, dists, &nc);
            double acc = 0.0;
            for (int c = 0; c < nc; c++) {
                int bk = codes[c], dl = dists[c];
                for (int t = bptr[bk]; t < bptr[bk + 1]; t++) {
                    int j = ord[t];
                    const uint8_t *v = base_pts + (size_t)j * (size_t)n;
                    int ok = 1, h = dl;
                    for (int k = nL; k < n; k++) {
                        int d = (int)u[k] - (int)v[k]; if (d < 0) d = -d; if (d > q - d) d = q - d;
                        if (d > 1) { ok = 0; break; }
                        h += d;
                    }
                    if (ok) acc += ptab[h];
                }
            }
            out_scores[i] = acc;
        }
        free(codes); free(dists);
    }
    free(bptr); free(ord);
}

/* Two-pass CSR builder for support S with exact Hamming distances h in 1..n.
   Returns total directed edges (or -1 if > max_edges). */
int64_t m79a_sparse_count_csr(int m, int q, int n, const uint8_t *pts, int par, int64_t *out_ptr) {
    int nL = n / 2; if (nL < 1) nL = 1; if (nL > n) nL = n;
    int *bptr = NULL, *ord = NULL;
    build_left_index(m, q, n, nL, pts, &bptr, &ord);
    int max_comb = 1; for (int j = 0; j < nL; j++) max_comb *= 3;
    int64_t total = 0;
    #pragma omp parallel reduction(+:total) if(par && m >= 1024)
    {
        int *codes = (int *)malloc((size_t)max_comb * sizeof(int));
        int *dists = (int *)malloc((size_t)max_comb * sizeof(int));
        #pragma omp for schedule(dynamic, 256)
        for (int i = 0; i < m; i++) {
            const uint8_t *u = pts + (size_t)i * (size_t)n;
            int nc = 0; gen_left_adj(u, q, nL, codes, dists, &nc);
            int64_t deg = 0;
            for (int c = 0; c < nc; c++) {
                int bk = codes[c];
                for (int t = bptr[bk]; t < bptr[bk + 1]; t++) {
                    int j = ord[t];
                    if (j == i) continue;
                    const uint8_t *v = pts + (size_t)j * (size_t)n;
                    int ok = 1;
                    for (int k = nL; k < n; k++) {
                        if (!cyc_dist_ok((int)u[k], (int)v[k], q)) { ok = 0; break; }
                    }
                    if (ok) deg++;
                }
            }
            out_ptr[i + 1] = deg;
            total += deg;
        }
        free(codes); free(dists);
    }
    out_ptr[0] = 0;
    for (int i = 0; i < m; i++) out_ptr[i + 1] += out_ptr[i];
    free(bptr); free(ord);
    return total;
}

void m79a_sparse_fill_csr(int m, int q, int n, const uint8_t *pts, int par,
                          const int64_t *adj_ptr, int *adj_idx, uint8_t *adj_h) {
    int nL = n / 2; if (nL < 1) nL = 1; if (nL > n) nL = n;
    int *bptr = NULL, *ord = NULL;
    build_left_index(m, q, n, nL, pts, &bptr, &ord);
    int max_comb = 1; for (int j = 0; j < nL; j++) max_comb *= 3;
    #pragma omp parallel if(par && m >= 1024)
    {
        int *codes = (int *)malloc((size_t)max_comb * sizeof(int));
        int *dists = (int *)malloc((size_t)max_comb * sizeof(int));
        #pragma omp for schedule(dynamic, 256)
        for (int i = 0; i < m; i++) {
            const uint8_t *u = pts + (size_t)i * (size_t)n;
            int nc = 0; gen_left_adj(u, q, nL, codes, dists, &nc);
            int64_t pos = adj_ptr[i];
            for (int c = 0; c < nc; c++) {
                int bk = codes[c], dl = dists[c];
                for (int t = bptr[bk]; t < bptr[bk + 1]; t++) {
                    int j = ord[t];
                    if (j == i) continue;
                    const uint8_t *v = pts + (size_t)j * (size_t)n;
                    int ok = 1, h = dl;
                    for (int k = nL; k < n; k++) {
                        int d = (int)u[k] - (int)v[k]; if (d < 0) d = -d; if (d > q - d) d = q - d;
                        if (d > 1) { ok = 0; break; }
                        h += d;
                    }
                    if (ok) { adj_idx[pos] = j; adj_h[pos] = (uint8_t)h; pos++; }
                }
            }
        }
        free(codes); free(dists);
    }
    free(bptr); free(ord);
}

static double eval_J_sparse(int m, int n, double s0, double u1, double vt, double beta, int par,
                            const int64_t *adj_ptr, const int *adj_idx, const uint8_t *adj_h,
                            const double *p, double *grad, double *gs, double *hs, double *gu,
                            double *out_bm, double *out_eps, double *out_fs, double *out_fu) {
    double ps[32], dps[32], pu[32];
    ps[0] = 1.0; dps[0] = 0.0; pu[0] = 1.0;
    for (int h = 1; h <= n; h++) {
        ps[h] = ps[h - 1] * s0;
        dps[h] = (double)h * ps[h];
        pu[h] = pu[h - 1] * u1;
    }
    double fs = 0.0, ph = 0.0, fu = 0.0;
    #pragma omp parallel for reduction(+:fs,ph,fu) schedule(static) if(par && m >= 1024)
    for (int i = 0; i < m; i++) {
        double pi = p[i];
        double ag = pi, ah = 0.0, au = pi;
        int64_t e0 = adj_ptr[i], e1 = adj_ptr[i + 1];
        for (int64_t e = e0; e < e1; e++) {
            double pv = p[adj_idx[e]];
            uint8_t h = adj_h[e];
            ag += ps[h] * pv;
            ah += dps[h] * pv;
            au += pu[h] * pv;
        }
        gs[i] = ag; hs[i] = ah; gu[i] = au;
        fs += pi * ag; ph += pi * ah; fu += pi * au;
    }
    double nf = (double)n * fs;
    double bm = (nf > 1e-30) ? (ph / nf) : 0.0;
    double eps_b0 = (fu > 1e-300) ? (((double)n * log(vt) + log(fu)) / (double)n) : 0.0;
    double J = bm + beta * eps_b0;
    double c1 = (nf > 1e-30) ? (2.0 / nf) : 0.0;
    double nbm = (double)n * bm;
    double c2 = (fu > 1e-300) ? (2.0 * beta / ((double)n * fu)) : 0.0;
    #pragma omp parallel for schedule(static) if(par && m >= 1024)
    for (int i = 0; i < m; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]) + c2 * gu[i];
    *out_bm = bm; *out_eps = eps_b0; *out_fs = fs; *out_fu = fu;
    return J;
}

void m79a_eval_sparse_grad(int m, int n, double s0, double u1, double vt, double beta,
                           const int64_t *adj_ptr, const int *adj_idx, const uint8_t *adj_h,
                           const double *p, double *out_sc, double *out_grad) {
    double *gs = (double *)malloc((size_t)m * sizeof(double));
    double *hs = (double *)malloc((size_t)m * sizeof(double));
    double *gu = (double *)malloc((size_t)m * sizeof(double));
    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    out_sc[0] = eval_J_sparse(m, n, s0, u1, vt, beta, 0, adj_ptr, adj_idx, adj_h, p, out_grad, gs, hs, gu, &bm, &ep, &fs, &fu);
    out_sc[1] = bm; out_sc[2] = ep; out_sc[3] = fs; out_sc[4] = fu;
    free(gs); free(hs); free(gu);
}

void m79a_minimize_sparse(int m, int n, double s0, double u1, double vt, double beta, int par,
                          const int64_t *adj_ptr, const int *adj_idx, const uint8_t *adj_h,
                          double *p, int max_iters, double tol,
                          double *out_stats /* [7]: J, bm, eps, fs, fu, kkt, iters */) {
    double *grad = (double *)malloc((size_t)m * sizeof(double));
    double *gp = (double *)malloc((size_t)m * sizeof(double));
    double *gt = (double *)malloc((size_t)m * sizeof(double));
    double *pp = (double *)malloc((size_t)m * sizeof(double));
    double *pt = (double *)malloc((size_t)m * sizeof(double));
    double *y = (double *)malloc((size_t)m * sizeof(double));
    double *gs = (double *)malloc((size_t)m * sizeof(double));
    double *hs = (double *)malloc((size_t)m * sizeof(double));
    double *gu = (double *)malloc((size_t)m * sizeof(double));
    double *sv = (double *)malloc((size_t)m * sizeof(double));
    double *svt = (double *)malloc((size_t)m * sizeof(double));
    double *scand = (double *)malloc((size_t)m * sizeof(double));

    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    double J = eval_J_sparse(m, n, s0, u1, vt, beta, par, adj_ptr, adj_idx, adj_h, p, grad, gs, hs, gu, &bm, &ep, &fs, &fu);
    double hist[8]; for (int k = 0; k < 8; k++) hist[k] = J;
    double alpha = 0.02 / (beta + 1.0); if (alpha < 1e-5) alpha = 1e-5;
    double kkt = 1e30; int it = 0;

    for (it = 0; it < max_iters; it++) {
        double pg = 0.0;
        #pragma omp parallel for reduction(+:pg) schedule(static) if(par && m >= 1024)
        for (int i = 0; i < m; i++) pg += p[i] * grad[i];
        double rk = -1e30, rs = 0.0;
        #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par && m >= 1024)
        for (int i = 0; i < m; i++) {
            double di = pg - grad[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        kkt = (rk > rs) ? rk : rs;
        if (kkt <= tol) break;

        double J_ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > J_ref) J_ref = hist[k];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 16; bt++) {
            #pragma omp parallel for schedule(static) if(par && m >= 1024)
            for (int i = 0; i < m; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(m, y, pt, sv, svt, scand, par);
            double gd = 0.0;
            #pragma omp parallel for reduction(+:gd) schedule(static) if(par && m >= 1024)
            for (int i = 0; i < m; i++) gd += grad[i] * (pt[i] - p[i]);
            double bmt = 0.0, ept = 0.0, fst = 0.0, fut = 0.0;
            double Jt = eval_J_sparse(m, n, s0, u1, vt, beta, par, adj_ptr, adj_idx, adj_h, pt, gt, gs, hs, gu, &bmt, &ept, &fst, &fut);
            if (Jt <= J_ref + 1e-4 * gd || Jt < J - 1e-15) {
                memcpy(pp, p, (size_t)m * sizeof(double));
                memcpy(gp, grad, (size_t)m * sizeof(double));
                memcpy(p, pt, (size_t)m * sizeof(double));
                memcpy(grad, gt, (size_t)m * sizeof(double));
                J = Jt; bm = bmt; ep = ept; fs = fst; fu = fut;
                hist[(it + 1) & 7] = J;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && m >= 1024)
                for (int i = 0; i < m; i++) {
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

    J = eval_J_sparse(m, n, s0, u1, vt, beta, par, adj_ptr, adj_idx, adj_h, p, grad, gs, hs, gu, &bm, &ep, &fs, &fu);
    double pg = 0.0;
    for (int i = 0; i < m; i++) pg += p[i] * grad[i];
    double rk = -1e30, rs = 0.0;
    for (int i = 0; i < m; i++) {
        double di = pg - grad[i];
        if (di > rk) rk = di;
        if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
    }
    kkt = (rk > rs) ? rk : rs;
    out_stats[0] = J; out_stats[1] = bm; out_stats[2] = ep;
    out_stats[3] = fs; out_stats[4] = fu; out_stats[5] = kkt; out_stats[6] = (double)it;

    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(gu); free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m79a_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m79a_engine.c"
    so_path = tmp_dir / "m79a_engine.so"
    c_path.write_text(C_M79A_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    lib._tmp_dir = tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    i64p = ctypes.POINTER(ctypes.c_int64)
    u8p = ctypes.POINTER(ctypes.c_uint8)
    lib.m79a_eval_dense_grad.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, dp, dp, dp]
    lib.m79a_apply_K_dense.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp, dp]
    lib.m79a_minimize_dense.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, ctypes.c_int, ctypes.c_double, dp]
    lib.m79a_sparse_check_edges.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, u8p, ctypes.c_int]
    lib.m79a_sparse_check_edges.restype = ctypes.c_int64
    lib.m79a_sparse_score_dom.argtypes = [ctypes.c_int, u8p, ctypes.c_int, u8p, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp]
    lib.m79a_sparse_count_csr.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, u8p, ctypes.c_int, i64p]
    lib.m79a_sparse_count_csr.restype = ctypes.c_int64
    lib.m79a_sparse_fill_csr.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, u8p, ctypes.c_int, i64p, ip, u8p]
    lib.m79a_eval_sparse_grad.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, i64p, ip, u8p, dp, dp, dp]
    lib.m79a_minimize_sparse.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, i64p, ip, u8p, dp, ctypes.c_int, ctypes.c_double, dp]
    return lib


def load_txt_pts(path: Path) -> np.ndarray:
    rows = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(x) for x in s.split()])
    return np.ascontiguousarray(rows, dtype=np.uint8)


def pts_to_indices(pts: np.ndarray, q: int) -> np.ndarray:
    n = pts.shape[1]
    idx = np.zeros(pts.shape[0], dtype=np.int64)
    for j in range(n):
        idx = idx * q + pts[:, j].astype(np.int64)
    return idx


def make_indicator_from_pts(pts: np.ndarray, q: int) -> np.ndarray:
    n = pts.shape[1]
    p = np.zeros(q ** n, dtype=np.float64)
    idx = pts_to_indices(pts, q)
    p[idx] = 1.0 / float(len(idx))
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def vec_sha256(v: np.ndarray) -> str:
    return hashlib.sha256(np.ascontiguousarray(v, dtype=np.float64).tobytes()).hexdigest()[:16]


def build_csr(lib: ctypes.CDLL, pts: np.ndarray, q: int, par: int, max_edges: int = 100_000_000):
    u8p = ctypes.POINTER(ctypes.c_uint8)
    ip = ctypes.POINTER(ctypes.c_int)
    i64p = ctypes.POINTER(ctypes.c_int64)
    m, n = pts.shape
    pts_c = np.ascontiguousarray(pts, dtype=np.uint8)
    adj_ptr = np.zeros(m + 1, dtype=np.int64)
    nedges = int(lib.m79a_sparse_count_csr(m, q, n, pts_c.ctypes.data_as(u8p), par, adj_ptr.ctypes.data_as(i64p)))
    if nedges > max_edges:
        return None, None, None, nedges
    adj_idx = np.empty(nedges, dtype=np.int32)
    adj_h = np.empty(nedges, dtype=np.uint8)
    lib.m79a_sparse_fill_csr(m, q, n, pts_c.ctypes.data_as(u8p), par, adj_ptr.ctypes.data_as(i64p), adj_idx.ctypes.data_as(ip), adj_h.ctypes.data_as(u8p))
    return adj_ptr, adj_idx, adj_h, nedges


def sparse_vs_dense_check(lib: ctypes.CDLL, pts_is: np.ndarray, q: int, s0: float, u1: float, vt: float, beta: float, k_holes: int) -> float:
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    i64p = ctypes.POINTER(ctypes.c_int64)
    u8p = ctypes.POINTER(ctypes.c_uint8)
    n = pts_is.shape[1]
    N = q ** n
    ind = np.zeros(N, dtype=np.float64)
    is_idx = pts_to_indices(pts_is, q)
    ind[is_idx] = 1.0
    dom = np.zeros(N, dtype=np.float64)
    lib.m79a_apply_K_dense(q, n, s0, 0, ind.ctypes.data_as(dp), dom.ctypes.data_as(dp))
    mask_non = np.ones(N, dtype=bool)
    mask_non[is_idx] = False
    non_idx = np.flatnonzero(mask_non)
    order = np.argsort(dom[non_idx])[:k_holes]
    hole_idx = non_idx[order]
    supp_idx = np.concatenate([is_idx, hole_idx])
    # decode supp_idx back to uint8 coords
    supp_pts = np.empty((len(supp_idx), n), dtype=np.uint8)
    tmp = supp_idx.copy()
    for j in range(n - 1, -1, -1):
        supp_pts[:, j] = (tmp % q).astype(np.uint8)
        tmp //= q
    adj_ptr, adj_idx, adj_h, nedges = build_csr(lib, supp_pts, q, 0)
    assert adj_ptr is not None
    rng = np.random.default_rng(79000 + n)
    p_s = rng.random(len(supp_idx)) + 0.05
    p_s /= p_s.sum()
    p_s = np.ascontiguousarray(p_s, dtype=np.float64)
    p_d = np.zeros(N, dtype=np.float64)
    p_d[supp_idx] = p_s
    sc_s = np.zeros(5, dtype=np.float64); gr_s = np.zeros(len(supp_idx), dtype=np.float64)
    sc_d = np.zeros(5, dtype=np.float64); gr_d = np.zeros(N, dtype=np.float64)
    lib.m79a_eval_sparse_grad(len(supp_idx), n, s0, u1, vt, beta, adj_ptr.ctypes.data_as(i64p), adj_idx.ctypes.data_as(ip), adj_h.ctypes.data_as(u8p), p_s.ctypes.data_as(dp), sc_s.ctypes.data_as(dp), gr_s.ctypes.data_as(dp))
    lib.m79a_eval_dense_grad(q, n, s0, u1, vt, beta, p_d.ctypes.data_as(dp), sc_d.ctypes.data_as(dp), gr_d.ctypes.data_as(dp))
    err_sc = float(np.max(np.abs(sc_s - sc_d)))
    err_gr = float(np.max(np.abs(gr_s - gr_d[supp_idx])))
    return max(err_sc, err_gr)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--patch-c7-7", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m79a] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    i64p = ctypes.POINTER(ctypes.c_int64)
    u8p = ctypes.POINTER(ctypes.c_uint8)

    try:
        # 1. Central FD gradient check (dense C_7^2, C_7^3)
        rng = np.random.default_rng(79001)
        fd_errs = {}
        for n in (2, 3):
            N = 7 ** n
            pt = np.ascontiguousarray(rng.random(N) + 0.1, dtype=np.float64); pt /= pt.sum()
            dv = rng.standard_normal(N); dv -= dv.mean(); dv /= math.sqrt(float(np.sum(dv * dv)))
            sc = np.zeros(5, dtype=np.float64); gr = np.zeros(N, dtype=np.float64)
            lib.m79a_eval_dense_grad(7, n, 0.580, U1_C7, VT_C7, 10.0, pt.ctypes.data_as(dp), sc.ctypes.data_as(dp), gr.ctypes.data_as(dp))
            an = float(np.sum(gr * dv))
            ep = 1e-7
            sc1 = np.zeros(5, dtype=np.float64); sc2 = np.zeros(5, dtype=np.float64); gt = np.zeros(N, dtype=np.float64)
            p1 = np.ascontiguousarray(pt + ep * dv, dtype=np.float64)
            p2 = np.ascontiguousarray(pt - ep * dv, dtype=np.float64)
            lib.m79a_eval_dense_grad(7, n, 0.580, U1_C7, VT_C7, 10.0, p1.ctypes.data_as(dp), sc1.ctypes.data_as(dp), gt.ctypes.data_as(dp))
            lib.m79a_eval_dense_grad(7, n, 0.580, U1_C7, VT_C7, 10.0, p2.ctypes.data_as(dp), sc2.ctypes.data_as(dp), gt.ctypes.data_as(dp))
            fd = (sc1[0] - sc2[0]) / (2.0 * ep)
            err = abs(an - fd) / max(1e-12, abs(fd))
            assert err < 1e-7, f"dense FD fail n={n}: {err}"
            fd_errs[f"dense_C7_{n}"] = err

        # 2. Sparse vs dense exact cross-check on C_7^3 (I_33 + 50 weak holes) and sparse FD
        pts3 = load_txt_pts(SEED_D3)
        assert pts3.shape == (33, 3)
        assert int(lib.m79a_sparse_check_edges(33, 7, 3, pts3.ctypes.data_as(u8p), 0)) == 0
        sv_err_3 = sparse_vs_dense_check(lib, pts3, 7, 0.580, U1_C7, VT_C7, 10.0, 50)
        assert sv_err_3 < 1e-13, f"sparse_vs_dense C7^3 fail: {sv_err_3}"

        # Sparse FD on C_7^3 subset
        adj_ptr3, adj_idx3, adj_h3, _ = build_csr(lib, pts3, 7, 0)
        assert adj_ptr3 is not None
        ps3 = np.ascontiguousarray(rng.random(33) + 0.1, dtype=np.float64); ps3 /= ps3.sum()
        dv3 = rng.standard_normal(33); dv3 -= dv3.mean(); dv3 /= math.sqrt(float(np.sum(dv3 * dv3)))
        sc_s = np.zeros(5, dtype=np.float64); gr_s = np.zeros(33, dtype=np.float64)
        lib.m79a_eval_sparse_grad(33, 3, 0.580, U1_C7, VT_C7, 10.0, adj_ptr3.ctypes.data_as(i64p), adj_idx3.ctypes.data_as(ip), adj_h3.ctypes.data_as(u8p), ps3.ctypes.data_as(dp), sc_s.ctypes.data_as(dp), gr_s.ctypes.data_as(dp))
        an3 = float(np.sum(gr_s * dv3))
        ep = 1e-7
        sc1 = np.zeros(5, dtype=np.float64); sc2 = np.zeros(5, dtype=np.float64); gt = np.zeros(33, dtype=np.float64)
        lib.m79a_eval_sparse_grad(33, 3, 0.580, U1_C7, VT_C7, 10.0, adj_ptr3.ctypes.data_as(i64p), adj_idx3.ctypes.data_as(ip), adj_h3.ctypes.data_as(u8p), np.ascontiguousarray(ps3 + ep * dv3).ctypes.data_as(dp), sc1.ctypes.data_as(dp), gt.ctypes.data_as(dp))
        lib.m79a_eval_sparse_grad(33, 3, 0.580, U1_C7, VT_C7, 10.0, adj_ptr3.ctypes.data_as(i64p), adj_idx3.ctypes.data_as(ip), adj_h3.ctypes.data_as(u8p), np.ascontiguousarray(ps3 - ep * dv3).ctypes.data_as(dp), sc2.ctypes.data_as(dp), gt.ctypes.data_as(dp))
        fd3 = (sc1[0] - sc2[0]) / (2.0 * ep)
        fd_errs["sparse_C7_3"] = abs(an3 - fd3) / max(1e-12, abs(fd3))
        assert fd_errs["sparse_C7_3"] < 1e-7

        # 3. C_5^2 I_5 control (J <= 1e-13)
        p_c5 = make_indicator_from_pts(np.array([(t, (2 * t) % 5) for t in range(5)], dtype=np.uint8), 5)
        st_c5 = np.zeros(7, dtype=np.float64)
        lib.m79a_minimize_dense(5, 2, 0.650, U1_C5, VT_C5, 10.0, 0, p_c5.ctypes.data_as(dp), 100, 1e-12, st_c5.ctypes.data_as(dp))
        assert abs(st_c5[0]) <= 1e-13, f"C_5^2 ctrl fail: {st_c5[0]}"
        print(f"[m79a] Self-test PASS: fd={fd_errs} sv_C7_3={sv_err_3:.2e} C5_2_J={st_c5[0]:.2e}", flush=True)

        if args.selftest:
            print("[m79a] --selftest complete!", flush=True)
            return

        if args.patch_c7_7:
            existing = json.loads(OUT_PATH.read_text(encoding="utf-8"))
            m78a = json.loads(IN_M78A.read_text(encoding="utf-8"))
            m78b = json.loads(IN_M78B.read_text(encoding="utf-8"))
            res78 = m78a["sweeps"]["s0.580"]["results"]
            m78_j = {n: {float(r["beta"]): float(r["J"]) for r in res78[f"n{n}"]} for n in range(1, 7)}
            sv78b = m78b["saved_face"]
            p2_face = np.array(sv78b["C7_2_delta0"]["p"], dtype=np.float64)
            p3_face = np.array(sv78b["C7_3_delta0"]["p"], dtype=np.float64)
            pts3_s = load_txt_pts(SEED_D3)
            pts4_s = load_txt_pts(SEED_D4)
            pts5_s = load_txt_pts(SEED_D5)
            pts7 = load_txt_pts(SEED_D7)
            p1_unif = np.full(7, 1.0 / 7.0, dtype=np.float64)
            p2_i10 = 0.9999 * make_indicator_from_pts(np.array([(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.uint8), 7) + 0.0001 / 49.0
            p3_is_sm = 0.9999 * make_indicator_from_pts(pts3_s, 7) + 0.0001 / float(7 ** 3)
            p4_is_sm = 0.9999 * make_indicator_from_pts(pts4_s, 7) + 0.0001 / float(7 ** 4)
            p5_is_sm = 0.9999 * make_indicator_from_pts(pts5_s, 7) + 0.0001 / float(7 ** 5)
            p7_is_sm = np.ascontiguousarray(0.9999 * make_indicator_from_pts(pts7, 7) + 0.0001 / float(7 ** 7), dtype=np.float64)
            eps7_pure = (7.0 * math.log(VT_C7) - math.log(3686.0)) / 7.0
            fluid_s87_p2sq = prod_vec(p3_face, prod_vec(p2_face, p2_face))
            betas = [1.0, 2.0, 5.0, 10.0, 25.0, 50.0, 100.0]
            rng_p = np.random.default_rng(79777)

            j2_ref_p = {}
            c7_7_rows_p = []
            warm_p7 = None
            fekete_viols_7 = 0
            for beta in betas:
                # p1*(beta)
                best1_p, best1_j = None, 1e30
                for p1_0 in (p1_unif, np.array([1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0]) / 2.0, np.array([1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0]) / 3.0):
                    pc = p1_0.copy(); st1 = np.zeros(7, dtype=np.float64)
                    lib.m79a_minimize_dense(7, 1, 0.580, U1_C7, VT_C7, beta, 0, pc.ctypes.data_as(dp), 400, 1e-11, st1.ctypes.data_as(dp))
                    if st1[0] < best1_j: best1_j, best1_p = float(st1[0]), pc.copy()

                # p2*(beta) with 12 starts (p2_face, I_10, 10 random 49D)
                best2_p, best2_st = None, None
                p2_starts = [p2_face, p2_i10]
                for _ in range(10):
                    rp = rng_p.random(49) ** 2; rp /= rp.sum(); p2_starts.append(rp)
                for p2_0 in p2_starts:
                    pc = np.ascontiguousarray(p2_0.copy(), dtype=np.float64); st2 = np.zeros(7, dtype=np.float64)
                    lib.m79a_minimize_dense(7, 2, 0.580, U1_C7, VT_C7, beta, 0, pc.ctypes.data_as(dp), 500, 1e-11, st2.ctypes.data_as(dp))
                    if best2_st is None or st2[0] < best2_st[0]: best2_st, best2_p = st2.copy(), pc.copy()
                j2_ref_p[str(beta)] = {"J": float(best2_st[0]), "bm": float(best2_st[1]), "eps": float(best2_st[2])}

                # p3*(beta) with p3_face, I_33, prod_1x2, 3 random
                best3_p, best3_j = None, 1e30
                p3_starts = [p3_face, p3_is_sm, prod_vec(best1_p, best2_p)]
                for _ in range(3):
                    rp = rng_p.random(343) ** 2; rp /= rp.sum(); p3_starts.append(rp)
                for p3_0 in p3_starts:
                    pc = np.ascontiguousarray(p3_0.copy(), dtype=np.float64); st3 = np.zeros(7, dtype=np.float64)
                    lib.m79a_minimize_dense(7, 3, 0.580, U1_C7, VT_C7, beta, 0, pc.ctypes.data_as(dp), 500, 1e-10, st3.ctypes.data_as(dp))
                    if st3[0] < best3_j: best3_j, best3_p = float(st3[0]), pc.copy()

                # p4*(beta) with prod_2x2, I_108, prod_1x3
                best4_p, best4_j = None, 1e30
                for p4_0 in (prod_vec(best2_p, best2_p), p4_is_sm, prod_vec(best1_p, best3_p)):
                    pc = np.ascontiguousarray(p4_0.copy(), dtype=np.float64); st4 = np.zeros(7, dtype=np.float64)
                    lib.m79a_minimize_dense(7, 4, 0.580, U1_C7, VT_C7, beta, 0, pc.ctypes.data_as(dp), 500, 1e-9, st4.ctypes.data_as(dp))
                    if st4[0] < best4_j: best4_j, best4_p = float(st4[0]), pc.copy()

                # p5*(beta) with prod_2x3, I_367, prod_1x4
                best5_p, best5_j = None, 1e30
                for p5_0 in (prod_vec(best2_p, best3_p), p5_is_sm, prod_vec(best1_p, best4_p)):
                    pc = np.ascontiguousarray(p5_0.copy(), dtype=np.float64); st5 = np.zeros(7, dtype=np.float64)
                    lib.m79a_minimize_dense(7, 5, 0.580, U1_C7, VT_C7, beta, 1, pc.ctypes.data_as(dp), 500, 1e-9, st5.ctypes.data_as(dp))
                    if st5[0] < best5_j: best5_j, best5_p = float(st5[0]), pc.copy()

                prod_3x4 = prod_vec(best3_p, best4_p)
                prod_2x5 = prod_vec(best2_p, best5_p)
                seeds7 = [
                    ("prod_3x4", prod_3x4),
                    ("prod_2x5", prod_2x5),
                    ("I_3686", p7_is_sm),
                    ("fluid_S87_p2sq", fluid_s87_p2sq),
                ]
                if warm_p7 is not None:
                    seeds7.append(("warm", warm_p7))
                best_st = None; best_p = None; best_src = ""; seed_summary = {}
                for sname, sp in seeds7:
                    p_cur = np.ascontiguousarray(np.maximum(sp, 0.0), dtype=np.float64)
                    p_cur /= float(np.sum(p_cur))
                    st = np.zeros(7, dtype=np.float64)
                    lib.m79a_minimize_dense(7, 7, 0.580, U1_C7, VT_C7, beta, 1, p_cur.ctypes.data_as(dp), 600, 1e-8, st.ctypes.data_as(dp))
                    seed_summary[sname] = {
                        "J": float(st[0]), "bm": float(st[1]), "eps": float(st[2]),
                        "kkt": float(st[5]), "iters": int(st[6]), "supp": int(np.sum(p_cur > 1e-9)),
                    }
                    if best_st is None or st[0] < best_st[0]:
                        best_st = st.copy(); best_p = p_cur.copy(); best_src = sname
                warm_p7 = best_p
                fek_34 = (3.0 * m78_j[3][beta] + 4.0 * m78_j[4][beta]) / 7.0
                fek_25 = (2.0 * m78_j[2][beta] + 5.0 * m78_j[5][beta]) / 7.0
                viol_34 = best_st[0] - fek_34
                viol_25 = best_st[0] - fek_25
                if viol_34 > 1e-4 or viol_25 > 1e-4:
                    fekete_viols_7 += 1
                c7_7_rows_p.append({
                    "beta": beta, "J": float(best_st[0]), "bm": float(best_st[1]), "eps": float(best_st[2]),
                    "fs": float(best_st[3]), "fu": float(best_st[4]),
                    "kkt": float(best_st[5]), "iters": int(best_st[6]),
                    "supp_1e9": int(np.sum(best_p > 1e-9)), "supp_1e7": int(np.sum(best_p > 1e-7)),
                    "src": best_src, "sha256_16": vec_sha256(best_p),
                    "fekete_3x4": fek_34, "gap_3x4": float(viol_34),
                    "fekete_2x5": fek_25, "gap_2x5": float(viol_25),
                    "beta_eps7_pure": float(beta * eps7_pure),
                    "J2_ref": j2_ref_p[str(beta)]["J"],
                    "seeds": seed_summary,
                })
                print(
                    f"[79-A1 PATCH] C7^7 b={beta:5.1f} [{best_src:14s}]: J={best_st[0]:.6f} (bm={best_st[1]:.5f} eps={best_st[2]:.5f}) "
                    f"gap34={viol_34:+.2e} gap25={viol_25:+.2e} J2={j2_ref_p[str(beta)]['J']:.6f} J3={best3_j:.6f} J5={best5_j:.6f}",
                    flush=True,
                )
            existing["j2_ref"] = j2_ref_p
            existing["c7_7"]["rows"] = c7_7_rows_p
            existing["c7_7"]["fekete_viols"] = fekete_viols_7
            existing["meta"]["patched_c7_7_s"] = time.perf_counter() - t0
            OUT_PATH.write_text(json.dumps(existing, indent=1), encoding="utf-8")
            print(f"[m79a] Patched {OUT_PATH} ({OUT_PATH.stat().st_size} B) | fek_viols={fekete_viols_7} | {time.perf_counter()-t0:.2f}s", flush=True)
            return

        # Additional sparse-vs-dense checks on C_7^4 (I_108 + 400 holes) and C_7^5 (I_367 + 1000 holes)
        pts4 = load_txt_pts(SEED_D4)
        pts5 = load_txt_pts(SEED_D5)
        sv_err_4 = sparse_vs_dense_check(lib, pts4, 7, 0.580, U1_C7, VT_C7, 10.0, 400)
        sv_err_5 = sparse_vs_dense_check(lib, pts5, 7, 0.580, U1_C7, VT_C7, 10.0, 1000)
        assert sv_err_4 < 1e-13 and sv_err_5 < 1e-13
        print(f"[m79a] Sparse-vs-dense checks: C7^3={sv_err_3:.2e} C7^4={sv_err_4:.2e} C7^5={sv_err_5:.2e}", flush=True)

        # C_5^4 KF_chiral sparse control @ 0.650
        pts_c5_4 = np.ascontiguousarray(cs.c5_nonlinear_keyed_flat_4d(), dtype=np.uint8)
        assert int(lib.m79a_sparse_check_edges(pts_c5_4.shape[0], 5, 4, pts_c5_4.ctypes.data_as(u8p), 0)) == 0
        ind_c5_4 = make_indicator_from_pts(pts_c5_4, 5) * float(pts_c5_4.shape[0])
        dom_c5_4 = np.zeros(625, dtype=np.float64)
        lib.m79a_apply_K_dense(5, 4, 0.650, 0, ind_c5_4.ctypes.data_as(dp), dom_c5_4.ctypes.data_as(dp))
        c5_4_idx = pts_to_indices(pts_c5_4, 5)
        c5_4_non = np.ones(625, dtype=bool); c5_4_non[c5_4_idx] = False
        c5_4_weak_holes = int(np.sum(dom_c5_4[c5_4_non] < 1.0 - 1e-12))
        c5_4_min_dom_non = float(np.min(dom_c5_4[c5_4_non]))
        ap_c5, ai_c5, ah_c5, ne_c5 = build_csr(lib, pts_c5_4, 5, 0)
        assert ne_c5 == 0 and c5_4_weak_holes == 0
        p_c5_4 = np.full(pts_c5_4.shape[0], 1.0 / pts_c5_4.shape[0], dtype=np.float64)
        st_c5_4 = np.zeros(7, dtype=np.float64)
        lib.m79a_minimize_sparse(pts_c5_4.shape[0], 4, 0.650, U1_C5, VT_C5, 10.0, 0, ap_c5.ctypes.data_as(i64p), ai_c5.ctypes.data_as(ip), ah_c5.ctypes.data_as(u8p), p_c5_4.ctypes.data_as(dp), 100, 1e-12, st_c5_4.ctypes.data_as(dp))
        assert abs(st_c5_4[0]) <= 1e-13
        c5_4_ctrl = {
            "M": int(pts_c5_4.shape[0]),
            "edges": ne_c5,
            "weak_holes_0650": c5_4_weak_holes,
            "min_dom_non_0650": c5_4_min_dom_non,
            "J_supp_b10": float(st_c5_4[0]),
            "bm": float(st_c5_4[1]),
            "eps_B0": float(st_c5_4[2]),
        }
        print(f"[79-A CTRL] C5^4 KF_chiral@0.650: weak_holes={c5_4_weak_holes} min_dom={c5_4_min_dom_non:.6f} J={st_c5_4[0]:.2e}", flush=True)

        # Load Move 78 reference outputs for Fekete & seeds
        m78a = json.loads(IN_M78A.read_text(encoding="utf-8"))
        m78b = json.loads(IN_M78B.read_text(encoding="utf-8"))
        res78 = m78a["sweeps"]["s0.580"]["results"]
        m78_j = {n: {float(r["beta"]): float(r["J"]) for r in res78[f"n{n}"]} for n in range(1, 7)}
        sv78a = m78a["saved_best_vecs"]
        sv78b = m78b["saved_face"]
        p2_face = np.array(sv78b["C7_2_delta0"]["p"], dtype=np.float64)
        p3_face = np.array(sv78b["C7_3_delta0"]["p"], dtype=np.float64)
        p4_face = np.array(sv78b["C7_4_delta0"]["p"], dtype=np.float64)
        p2_sq_face = prod_vec(p2_face, p2_face)
        p2_pow4_face = prod_vec(p2_sq_face, p2_sq_face)
        fluid_s87_p2sq = prod_vec(p3_face, p2_sq_face)
        assert len(fluid_s87_p2sq) == 7 ** 7

        def nearest_saved(n: int, beta: float) -> np.ndarray:
            cands = [(2.0, "b2.0"), (10.0, "b10.0"), (50.0, "b50.0")]
            _, tag = min(cands, key=lambda kv: abs(math.log(beta / kv[0])))
            key = f"C7_{n}_s0.580_{tag}"
            return np.array(sv78a[key]["p"], dtype=np.float64)

        betas = [1.0, 2.0, 5.0, 10.0, 25.0, 50.0, 100.0]

        # Recompute exact J_2(beta; 0.580), p_3^*(beta), p_4^*(beta), p_5^*(beta) at each exact beta for Fekete-tight seeds
        j2_ref = {}
        p2_by_beta = {}
        p3_by_beta = {}
        p4_by_beta = {}
        p5_by_beta = {}
        pts3_s = load_txt_pts(SEED_D3)
        pts4_s = load_txt_pts(SEED_D4)
        pts5_s = load_txt_pts(SEED_D5)
        p3_is_sm = 0.9999 * make_indicator_from_pts(pts3_s, 7) + 0.0001 / float(7 ** 3)
        p4_is_sm = 0.9999 * make_indicator_from_pts(pts4_s, 7) + 0.0001 / float(7 ** 4)
        p5_is_sm = 0.9999 * make_indicator_from_pts(pts5_s, 7) + 0.0001 / float(7 ** 5)
        for beta in betas:
            p2b = p2_face.copy()
            st2 = np.zeros(7, dtype=np.float64)
            lib.m79a_minimize_dense(7, 2, 0.580, U1_C7, VT_C7, beta, 0, p2b.ctypes.data_as(dp), 400, 1e-11, st2.ctypes.data_as(dp))
            p2i = make_indicator_from_pts(np.array([(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.uint8), 7)
            p2i = 0.9999 * p2i + 0.0001 / 49.0
            st2i = np.zeros(7, dtype=np.float64)
            lib.m79a_minimize_dense(7, 2, 0.580, U1_C7, VT_C7, beta, 0, p2i.ctypes.data_as(dp), 400, 1e-11, st2i.ctypes.data_as(dp))
            if st2i[0] < st2[0]:
                st2, p2b = st2i, p2i
            j2_ref[str(beta)] = {"J": float(st2[0]), "bm": float(st2[1]), "eps": float(st2[2])}
            p2_by_beta[beta] = p2b

            # Exact p3*(beta)
            p3a = p3_face.copy(); st3a = np.zeros(7, dtype=np.float64)
            lib.m79a_minimize_dense(7, 3, 0.580, U1_C7, VT_C7, beta, 0, p3a.ctypes.data_as(dp), 400, 1e-9, st3a.ctypes.data_as(dp))
            p3b = p3_is_sm.copy(); st3b = np.zeros(7, dtype=np.float64)
            lib.m79a_minimize_dense(7, 3, 0.580, U1_C7, VT_C7, beta, 0, p3b.ctypes.data_as(dp), 400, 1e-9, st3b.ctypes.data_as(dp))
            p3_by_beta[beta] = p3a if st3a[0] <= st3b[0] else p3b

            # Exact p4*(beta)
            p4a = prod_vec(p2b, p2b); st4a = np.zeros(7, dtype=np.float64)
            lib.m79a_minimize_dense(7, 4, 0.580, U1_C7, VT_C7, beta, 0, p4a.ctypes.data_as(dp), 350, 1e-9, st4a.ctypes.data_as(dp))
            p4b = p4_is_sm.copy(); st4b = np.zeros(7, dtype=np.float64)
            lib.m79a_minimize_dense(7, 4, 0.580, U1_C7, VT_C7, beta, 0, p4b.ctypes.data_as(dp), 350, 1e-9, st4b.ctypes.data_as(dp))
            p4_by_beta[beta] = p4a if st4a[0] <= st4b[0] else p4b

            # Exact p5*(beta)
            p5a = prod_vec(p2b, p3_by_beta[beta]); st5a = np.zeros(7, dtype=np.float64)
            lib.m79a_minimize_dense(7, 5, 0.580, U1_C7, VT_C7, beta, 1, p5a.ctypes.data_as(dp), 350, 1e-8, st5a.ctypes.data_as(dp))
            p5b = p5_is_sm.copy(); st5b = np.zeros(7, dtype=np.float64)
            lib.m79a_minimize_dense(7, 5, 0.580, U1_C7, VT_C7, beta, 1, p5b.ctypes.data_as(dp), 350, 1e-8, st5b.ctypes.data_as(dp))
            p5_by_beta[beta] = p5a if st5a[0] <= st5b[0] else p5b

        # ================= PART A1: FULL DENSE C_7^7 (N = 823,543) =================
        t_a1 = time.perf_counter()
        pts7 = load_txt_pts(SEED_D7)
        assert pts7.shape == (3686, 7)
        e7 = int(lib.m79a_sparse_check_edges(pts7.shape[0], 7, 7, pts7.ctypes.data_as(u8p), 1))
        assert e7 == 0, f"I_3686 edges={e7}"
        N7 = 7 ** 7
        p7_is_raw = make_indicator_from_pts(pts7, 7)
        p7_is_sm = np.ascontiguousarray(0.9999 * p7_is_raw + 0.0001 / float(N7), dtype=np.float64)
        eps7_pure = (7.0 * math.log(VT_C7) - math.log(3686.0)) / 7.0

        # Exact domination stats of I_3686
        ind7 = p7_is_raw * 3686.0
        dom7_058 = np.zeros(N7, dtype=np.float64)
        lib.m79a_apply_K_dense(7, 7, 0.580, 1, ind7.ctypes.data_as(dp), dom7_058.ctypes.data_as(dp))
        idx7 = pts_to_indices(pts7, 7)
        assert float(np.max(np.abs(dom7_058[idx7] - 1.0))) < 1e-12
        mask7_non = np.ones(N7, dtype=bool); mask7_non[idx7] = False
        hole7_058 = float(np.mean(dom7_058[mask7_non] < 1.0))
        min_dom7_058 = float(np.min(dom7_058[mask7_non]))
        max_dom7_058 = float(np.max(dom7_058[mask7_non]))

        dom7_phi = np.zeros(N7, dtype=np.float64)
        lib.m79a_apply_K_dense(7, 7, INV_PHI, 1, ind7.ctypes.data_as(dp), dom7_phi.ctypes.data_as(dp))
        hole7_phi = float(np.mean(dom7_phi[mask7_non] < 1.0))
        print(f"[79-A1] C7^7 I_3686 verified (0 edges): eps7={eps7_pure:.6f} hole(.58)={hole7_058:.4f} hole(1/phi)={hole7_phi:.4f} min_dom={min_dom7_058:.5f}", flush=True)

        c7_7_rows = []
        warm_p7 = None
        fekete_viols_7 = 0
        for beta in betas:
            prod_3x4 = prod_vec(p3_by_beta[beta], p4_by_beta[beta])
            prod_2x5 = prod_vec(p2_by_beta[beta], p5_by_beta[beta])
            seeds7 = [
                ("I_3686", p7_is_sm),
                ("prod_3x4", prod_3x4),
                ("prod_2x5", prod_2x5),
                ("fluid_S87_p2sq", fluid_s87_p2sq),
            ]
            if warm_p7 is not None:
                seeds7.append(("warm", warm_p7))
            if beta in (10.0, 25.0):
                seeds7.append(("mix_I_fl", 0.5 * p7_is_sm + 0.5 * fluid_s87_p2sq))

            best_st = None; best_p = None; best_src = ""; seed_summary = {}
            for sname, sp in seeds7:
                p_cur = np.ascontiguousarray(np.maximum(sp, 0.0), dtype=np.float64)
                p_cur /= float(np.sum(p_cur))
                st = np.zeros(7, dtype=np.float64)
                lib.m79a_minimize_dense(7, 7, 0.580, U1_C7, VT_C7, beta, 1, p_cur.ctypes.data_as(dp), 400, 1e-7, st.ctypes.data_as(dp))
                seed_summary[sname] = {
                    "J": float(st[0]), "bm": float(st[1]), "eps": float(st[2]),
                    "kkt": float(st[5]), "iters": int(st[6]), "supp": int(np.sum(p_cur > 1e-9)),
                }
                if best_st is None or st[0] < best_st[0]:
                    best_st = st.copy(); best_p = p_cur.copy(); best_src = sname
            assert best_st is not None and best_p is not None
            warm_p7 = best_p
            fek_34 = (3.0 * m78_j[3][beta] + 4.0 * m78_j[4][beta]) / 7.0
            fek_25 = (2.0 * m78_j[2][beta] + 5.0 * m78_j[5][beta]) / 7.0
            viol_34 = best_st[0] - fek_34
            viol_25 = best_st[0] - fek_25
            if viol_34 > 1e-4 or viol_25 > 1e-4:
                fekete_viols_7 += 1
            row = {
                "beta": beta, "J": float(best_st[0]), "bm": float(best_st[1]), "eps": float(best_st[2]),
                "fs": float(best_st[3]), "fu": float(best_st[4]),
                "kkt": float(best_st[5]), "iters": int(best_st[6]),
                "supp_1e9": int(np.sum(best_p > 1e-9)), "supp_1e7": int(np.sum(best_p > 1e-7)),
                "src": best_src, "sha256_16": vec_sha256(best_p),
                "fekete_3x4": fek_34, "gap_3x4": float(viol_34),
                "fekete_2x5": fek_25, "gap_2x5": float(viol_25),
                "beta_eps7_pure": float(beta * eps7_pure),
                "J2_ref": j2_ref[str(beta)]["J"],
                "seeds": seed_summary,
            }
            c7_7_rows.append(row)
            print(
                f"[79-A1] C7^7 b={beta:5.1f} [{best_src:14s}]: J={best_st[0]:.6f} (bm={best_st[1]:.5f} eps={best_st[2]:.5f}) "
                f"kkt={best_st[5]:.2e} it={int(best_st[6]):3d} gap34={viol_34:+.2e} gap25={viol_25:+.2e} J2={j2_ref[str(beta)]['J']:.6f}",
                flush=True,
            )
        t_a1_s = time.perf_counter() - t_a1
        del dom7_058, dom7_phi, ind7, p7_is_raw, p7_is_sm, warm_p7

        # ================= PART A2: FULL DENSE C_7^8 (N = 5,764,801) =================
        t_a2 = time.perf_counter()
        pts8 = load_txt_pts(SEED_D8)
        assert pts8.shape == (12143, 8)
        e8 = int(lib.m79a_sparse_check_edges(pts8.shape[0], 7, 8, pts8.ctypes.data_as(u8p), 1))
        assert e8 == 0, f"I_12143 edges={e8}"
        N8 = 7 ** 8
        idx8 = pts_to_indices(pts8, 7)
        # Verify 0 edges also via full dense stencil on indicator
        ind8 = np.zeros(N8, dtype=np.float64); ind8[idx8] = 1.0
        dom8_1 = np.zeros(N8, dtype=np.float64)
        lib.m79a_apply_K_dense(7, 8, 1.0, 1, ind8.ctypes.data_as(dp), dom8_1.ctypes.data_as(dp))
        max_self_err8 = float(np.max(np.abs(dom8_1[idx8] - 1.0)))
        assert max_self_err8 < 1e-12, f"C7^8 stencil self-check fail: {max_self_err8}"
        del dom8_1

        eps8_pure = (8.0 * math.log(VT_C7) - math.log(12143.0)) / 8.0
        dom8_058 = np.zeros(N8, dtype=np.float64)
        lib.m79a_apply_K_dense(7, 8, 0.580, 1, ind8.ctypes.data_as(dp), dom8_058.ctypes.data_as(dp))
        mask8_non = np.ones(N8, dtype=bool); mask8_non[idx8] = False
        hole8_058 = float(np.mean(dom8_058[mask8_non] < 1.0))
        min_dom8_058 = float(np.min(dom8_058[mask8_non]))
        max_dom8_058 = float(np.max(dom8_058[mask8_non]))
        del dom8_058

        dom8_phi = np.zeros(N8, dtype=np.float64)
        lib.m79a_apply_K_dense(7, 8, INV_PHI, 1, ind8.ctypes.data_as(dp), dom8_phi.ctypes.data_as(dp))
        hole8_phi = float(np.mean(dom8_phi[mask8_non] < 1.0))
        del dom8_phi, mask8_non

        print(f"[79-A2] C7^8 I_12143 verified (0 edges, stencil err={max_self_err8:.2e}): eps8={eps8_pure:.6f} hole(.58)={hole8_058:.4f} hole(1/phi)={hole8_phi:.4f} min_dom={min_dom8_058:.5f} max_dom={max_dom8_058:.4f}", flush=True)

        p8_is_sm = np.ascontiguousarray((0.9999 / 12143.0) * ind8 + (0.0001 / float(N8)), dtype=np.float64)
        del ind8
        c7_8_rows = []
        warm_p8 = None
        for beta in betas:
            seed_summary8 = {}
            best_st = None; best_src = ""
            # Exact analytical tensor-power baseline p_2^*(beta)^{\otimes 4}
            j2_val = j2_ref[str(beta)]["J"]
            seed_summary8["prod_2pow4_exact"] = {
                "J": j2_val, "bm": j2_ref[str(beta)]["bm"], "eps": j2_ref[str(beta)]["eps"],
            }
            best_st = np.array([j2_val, j2_ref[str(beta)]["bm"], j2_ref[str(beta)]["eps"], 0.0, 0.0, 0.0, 0.0])
            best_src = "prod_2pow4_exact"

            # Run 1: from I_12143 smoothed
            p_cur = p8_is_sm.copy()
            st = np.zeros(7, dtype=np.float64)
            lib.m79a_minimize_dense(7, 8, 0.580, U1_C7, VT_C7, beta, 1, p_cur.ctypes.data_as(dp), 180, 1e-6, st.ctypes.data_as(dp))
            seed_summary8["I_12143"] = {
                "J": float(st[0]), "bm": float(st[1]), "eps": float(st[2]),
                "kkt": float(st[5]), "iters": int(st[6]), "supp_1e9": int(np.sum(p_cur > 1e-9)),
            }
            if st[0] < best_st[0]:
                best_st = st.copy(); best_src = "I_12143"; warm_p8 = p_cur.copy()

            # Run 2: mixed perturbation around prod_2pow4 at beta >= 10
            if beta in (10.0, 25.0, 50.0, 100.0):
                p2b = p2_by_beta[beta]
                p2b2 = prod_vec(p2b, p2b)
                p2b4 = prod_vec(p2b2, p2b2)
                p_mix = np.ascontiguousarray(0.999 * p2b4 + 0.001 * p8_is_sm, dtype=np.float64)
                p_mix /= float(np.sum(p_mix))
                st_m = np.zeros(7, dtype=np.float64)
                lib.m79a_minimize_dense(7, 8, 0.580, U1_C7, VT_C7, beta, 1, p_mix.ctypes.data_as(dp), 60, 1e-6, st_m.ctypes.data_as(dp))
                seed_summary8["mix_p2pow4_I8"] = {
                    "J": float(st_m[0]), "bm": float(st_m[1]), "eps": float(st_m[2]),
                    "kkt": float(st_m[5]), "iters": int(st_m[6]), "supp_1e9": int(np.sum(p_mix > 1e-9)),
                }
                if st_m[0] < best_st[0]:
                    best_st = st_m.copy(); best_src = "mix_p2pow4_I8"
                del p2b2, p2b4, p_mix
            elif warm_p8 is not None:
                p_w = warm_p8.copy()
                st_w = np.zeros(7, dtype=np.float64)
                lib.m79a_minimize_dense(7, 8, 0.580, U1_C7, VT_C7, beta, 1, p_w.ctypes.data_as(dp), 120, 1e-6, st_w.ctypes.data_as(dp))
                seed_summary8["warm"] = {
                    "J": float(st_w[0]), "bm": float(st_w[1]), "eps": float(st_w[2]),
                    "kkt": float(st_w[5]), "iters": int(st_w[6]), "supp_1e9": int(np.sum(p_w > 1e-9)),
                }
                if st_w[0] < best_st[0]:
                    best_st = st_w.copy(); best_src = "warm"; warm_p8 = p_w.copy()

            row8 = {
                "beta": beta, "J": float(best_st[0]), "bm": float(best_st[1]), "eps": float(best_st[2]),
                "src": best_src, "beta_eps8_pure": float(beta * eps8_pure),
                "J2_ref": j2_val, "seeds": seed_summary8,
            }
            c7_8_rows.append(row8)
            print(
                f"[79-A2] C7^8 b={beta:5.1f} [{best_src:16s}]: J={best_st[0]:.6f} (bm={best_st[1]:.5f} eps={best_st[2]:.5f}) "
                f"I8_J={seed_summary8['I_12143']['J']:.6f} b*eps8={beta*eps8_pure:.5f} J2={j2_val:.6f}",
                flush=True,
            )
        t_a2_s = time.perf_counter() - t_a2
        del p8_is_sm, warm_p8

        # ================= PART A3: SPARSE-SUPPORT C_7^10 (I_134705 + 25k DEEP HOLES) =================
        t_a3 = time.perf_counter()
        d10_obj = json.loads(SEED_D10.read_text(encoding="utf-8"))
        pts10 = np.ascontiguousarray(d10_obj["points"], dtype=np.uint8)
        m10, n10 = pts10.shape
        assert m10 == 134705 and n10 == 10
        e10 = int(lib.m79a_sparse_check_edges(m10, 7, 10, pts10.ctypes.data_as(u8p), 1))
        assert e10 == 0, f"I_134705 edges={e10}"
        eps10_pure = (10.0 * math.log(VT_C7) - math.log(float(m10))) / 10.0
        print(f"[79-A3] C7^10 I_134705 verified (0 edges): eps10={eps10_pure:.6f}", flush=True)

        # Uniform sample weak-hole rate estimate (100,000 uniform random non-IS points)
        rng10 = np.random.default_rng(79010)
        unif_cand = np.ascontiguousarray(rng10.integers(0, 7, size=(100_000, 10), dtype=np.uint8))
        unif_s058 = np.zeros(100_000, dtype=np.float64)
        unif_sphi = np.zeros(100_000, dtype=np.float64)
        lib.m79a_sparse_score_dom(m10, pts10.ctypes.data_as(u8p), 100_000, unif_cand.ctypes.data_as(u8p), 7, 10, 0.580, 1, unif_s058.ctypes.data_as(dp))
        lib.m79a_sparse_score_dom(m10, pts10.ctypes.data_as(u8p), 100_000, unif_cand.ctypes.data_as(u8p), 7, 10, INV_PHI, 1, unif_sphi.ctypes.data_as(dp))
        # Exclude any accidental hit in I_134705 (prob ~0.00048)
        is_set10 = set(map(bytes, pts10))
        keep_u = np.array([bytes(unif_cand[i]) not in is_set10 for i in range(100_000)], dtype=bool)
        u_hole_058 = float(np.mean(unif_s058[keep_u] < 1.0))
        u_hole_phi = float(np.mean(unif_sphi[keep_u] < 1.0))
        u_min_058 = float(np.min(unif_s058[keep_u]))
        u_med_058 = float(np.median(unif_s058[keep_u]))
        print(f"[79-A3] Uniform 100k sample: hole(.58)={u_hole_058:.4f} hole(1/phi)={u_hole_phi:.4f} min(.58)={u_min_058:.5f} med(.58)={u_med_058:.5f}", flush=True)

        # Harvest 600,000 distinct non-IS candidates (1/2/3-hop shifts from I_134705 + uniform)
        target_cands = 600_000
        seen = set(is_set10)
        cand_chunks = []
        n_collected = 0
        # 150k 1-hop shifts
        # 150k 2-hop shifts
        # 150k 3-hop shifts
        # 150k uniform (start with our 100k already scored)
        def harvest_hops(hops: int, want: int) -> None:
            nonlocal n_collected
            got = []
            while len(got) < want:
                batch = min(want - len(got) + 20_000, 120_000)
                idx_b = rng10.integers(0, m10, size=batch)
                arr = pts10[idx_b].copy()
                for _ in range(hops):
                    cols = rng10.integers(0, 10, size=batch)
                    shifts = rng10.choice(np.array([1, 6], dtype=np.uint8), size=batch)
                    arr[np.arange(batch), cols] = (arr[np.arange(batch), cols] + shifts) % 7
                for row in arr:
                    key = bytes(row)
                    if key not in seen:
                        seen.add(key)
                        got.append(row)
                        if len(got) >= want:
                            break
            cand_chunks.append(np.array(got, dtype=np.uint8))
            n_collected += len(got)

        harvest_hops(1, 150_000)
        harvest_hops(2, 150_000)
        harvest_hops(3, 150_000)
        extra_unif = []
        for i in range(100_000):
            key = bytes(unif_cand[i])
            if key not in seen:
                seen.add(key); extra_unif.append(unif_cand[i])
        while len(extra_unif) < target_cands - n_collected:
            arr = rng10.integers(0, 7, size=(30_000, 10), dtype=np.uint8)
            for row in arr:
                key = bytes(row)
                if key not in seen:
                    seen.add(key); extra_unif.append(row)
                    if len(extra_unif) >= target_cands - n_collected:
                        break
        cand_chunks.append(np.array(extra_unif, dtype=np.uint8))
        cand_all = np.ascontiguousarray(np.vstack(cand_chunks), dtype=np.uint8)
        del seen, cand_chunks, extra_unif, unif_cand
        cand_scores = np.zeros(cand_all.shape[0], dtype=np.float64)
        lib.m79a_sparse_score_dom(m10, pts10.ctypes.data_as(u8p), cand_all.shape[0], cand_all.ctypes.data_as(u8p), 7, 10, 0.580, 1, cand_scores.ctypes.data_as(dp))
        n_weak_found = int(np.sum(cand_scores < 1.0))
        k_keep = min(25_000, n_weak_found)
        order_h = np.argsort(cand_scores)[:k_keep]
        holes10 = cand_all[order_h]
        h10_min = float(cand_scores[order_h[0]])
        h10_max = float(cand_scores[order_h[-1]])
        h10_med = float(np.median(cand_scores[order_h]))
        del cand_all, cand_scores

        S10 = np.ascontiguousarray(np.vstack([pts10, holes10]), dtype=np.uint8)
        mS10 = S10.shape[0]
        del holes10
        print(f"[79-A3] Harvested {n_weak_found}/600k weak holes; keeping K={k_keep} deepest (dom in [{h10_min:.5f}, {h10_max:.5f}], med={h10_med:.5f}), |S10|={mS10}", flush=True)

        ap10, ai10, ah10, ne10 = build_csr(lib, S10, 7, 1, max_edges=100_000_000)
        if ap10 is None:
            print(f"[79-A3] RE-PLAN GUARD: S10 CSR edge count {ne10} > 100M!", flush=True)
            raise RuntimeError(f"S10 CSR exceeded 100M directed edges: {ne10}")
        print(f"[79-A3] Built exact CSR on S10: m={mS10}, directed_edges={ne10} (avg_deg={ne10/mS10:.2f})", flush=True)

        p10_is_sm = np.zeros(mS10, dtype=np.float64)
        p10_is_sm[:m10] = 0.9999 / float(m10)
        p10_is_sm += 0.0001 / float(mS10)
        p10_mix = np.zeros(mS10, dtype=np.float64)
        p10_mix[:m10] = 0.5 / float(m10)
        p10_mix[m10:] = 0.5 / float(k_keep)

        c7_10_rows = []
        warm_p10 = None
        for beta in betas:
            seeds10 = [("I_134705_sm", p10_is_sm), ("mix_I_H", p10_mix)]
            if warm_p10 is not None:
                seeds10.append(("warm", warm_p10))
            best_st = None; best_src = ""; best_p = None; ssum = {}
            for sname, sp in seeds10:
                p_cur = np.ascontiguousarray(sp.copy(), dtype=np.float64)
                p_cur /= float(np.sum(p_cur))
                st = np.zeros(7, dtype=np.float64)
                lib.m79a_minimize_sparse(mS10, 10, 0.580, U1_C7, VT_C7, beta, 1, ap10.ctypes.data_as(i64p), ai10.ctypes.data_as(ip), ah10.ctypes.data_as(u8p), p_cur.ctypes.data_as(dp), 300, 1e-7, st.ctypes.data_as(dp))
                ssum[sname] = {
                    "J": float(st[0]), "bm": float(st[1]), "eps": float(st[2]),
                    "kkt": float(st[5]), "iters": int(st[6]),
                    "mass_H": float(np.sum(p_cur[m10:])), "supp_1e9": int(np.sum(p_cur > 1e-9)),
                }
                if best_st is None or st[0] < best_st[0]:
                    best_st = st.copy(); best_src = sname; best_p = p_cur.copy()
            assert best_st is not None and best_p is not None
            warm_p10 = best_p
            c7_10_rows.append({
                "beta": beta, "J_supp": float(best_st[0]), "bm": float(best_st[1]), "eps": float(best_st[2]),
                "fs": float(best_st[3]), "fu": float(best_st[4]),
                "kkt": float(best_st[5]), "iters": int(best_st[6]),
                "mass_H": float(np.sum(best_p[m10:])),
                "supp_1e9": int(np.sum(best_p > 1e-9)),
                "src": best_src, "beta_eps10_pure": float(beta * eps10_pure),
                "J2_ref": j2_ref[str(beta)]["J"], "seeds": ssum,
            })
            print(
                f"[79-A3] C7^10 b={beta:5.1f} [{best_src:11s}]: J_supp={best_st[0]:.6f} (bm={best_st[1]:.5f} eps={best_st[2]:.5f}) "
                f"mass_H={np.sum(best_p[m10:]):.3f} b*eps10={beta*eps10_pure:.5f} J2={j2_ref[str(beta)]['J']:.6f}",
                flush=True,
            )
        t_a3_s = time.perf_counter() - t_a3

        out = {
            "meta": {
                "campaign": "move79-wiles-jn-beta-large-n-c7n7-n8-n10-and-p2-u1-face-optimality",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "t_a1_s": t_a1_s, "t_a2_s": t_a2_s, "t_a3_s": t_a3_s,
                "fd_errs": fd_errs,
                "sparse_vs_dense": {"C7_3": sv_err_3, "C7_4": sv_err_4, "C7_5": sv_err_5},
            },
            "c5_4_ctrl": c5_4_ctrl,
            "j2_ref": j2_ref,
            "c7_7": {
                "N": N7, "M": 3686, "edges": e7, "eps7_pure": eps7_pure,
                "hole_frac_0580": hole7_058, "hole_frac_phi": hole7_phi,
                "min_dom_0580": min_dom7_058, "max_dom_0580": max_dom7_058,
                "fekete_viols": fekete_viols_7,
                "rows": c7_7_rows,
            },
            "c7_8": {
                "N": N8, "M": 12143, "edges": e8, "stencil_self_err": max_self_err8,
                "eps8_pure": eps8_pure,
                "hole_frac_0580": hole8_058, "hole_frac_phi": hole8_phi,
                "min_dom_0580": min_dom8_058, "max_dom_0580": max_dom8_058,
                "rows": c7_8_rows,
            },
            "c7_10_sparse": {
                "N": 7 ** 10, "M": m10, "edges": e10, "eps10_pure": eps10_pure,
                "unif_sample_100k": {
                    "n_non_is": int(np.sum(keep_u)),
                    "hole_frac_0580": u_hole_058, "hole_frac_phi": u_hole_phi,
                    "min_dom_0580": u_min_058, "med_dom_0580": u_med_058,
                },
                "harvest": {
                    "cands": target_cands, "weak_found_0580": n_weak_found,
                    "k_holes_kept": k_keep, "m_S10": mS10, "csr_directed_edges": ne10,
                    "avg_deg": float(ne10) / float(mS10),
                    "dom_min": h10_min, "dom_max": h10_max, "dom_med": h10_med,
                },
                "rows": c7_10_rows,
            },
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m79a] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
