#!/usr/bin/env python3
r"""Move 76-B (wick 32c CPU): High-Precision C_7^7 (N = 823,543) Spinodal Continuation & Thm 75-1/2/3 + Thm 76-1/2 Audit.

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  Runs warm-start PG-BB continuation (target rel_kkt <= 1e-8 AND rel_sp <= 1e-8,
  Condat O(N) simplex projection, factorized 1D stencil) on C_7^7 (N = 823,543) across
  s_0 in {0.650, 0.618034, 0.600, 0.5924, 0.580} for three branches:
    1. code_I3686        (downward from verified 0-edge d7_M3686.txt)
    2. fluid_S87sq_x_p1  (upward from S87 x S87 x p_1^*)
    3. fluid_S87_x_p2sq  (upward from S87 x p_2^* x p_2^*)
  Plus pure discrete I_3686 at s_0 = 0.580 and 0.650 (0 iterations).

  Pins s_cross(7) and audits Thm 75-1 (heavy-core distance exclusion), Thm 75-2 &
  Thm 76-2 (R_2 <= R_phi <= ex <= ceil_2D <= ceil_1D <= ceil_h3 under q_X), and
  Thm 75-3 & Thm 76-1 ((n_0, n_1, n_2) Lee-shell drag & Galois x2/x3 coupling),
  with independent np.fft.fftn cross-checks on full 7^7 witnesses.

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
OUT_PATH = HERE / "m76b_out.json"
WIT_DIR = HERE / "data"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0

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


C_M76B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define PI_VAL 3.1415926535897932384626433832795

static int dft_ready = 0;
static double C7[7][7], S7[7][7];

static void init_dft7(void) {
    if (dft_ready) return;
    for (int k = 0; k < 7; k++) {
        for (int x = 0; x < 7; x++) {
            double ang = 2.0 * PI_VAL * (double)((k * x) % 7) / 7.0;
            C7[k][x] = cos(ang); S7[k][x] = sin(ang);
        }
    }
    dft_ready = 1;
}

static inline uint64_t xs64(uint64_t *st) {
    uint64_t x = *st;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    *st = x;
    return x;
}

static inline double u01(uint64_t *st) {
    return (double)(xs64(st) >> 11) * (1.0 / 9007199254740992.0);
}

/* Exact y_max - 1 pre-filtered Condat O(M) Euclidean projection onto unit simplex */
static void proj_simplex(int N, const double *y, double *x, double *v, double *vt, double *cand) {
    double ymax = -1e300;
    int imax = 0;
    #pragma omp parallel for reduction(max:ymax) schedule(static) if(N >= 117649)
    for (int i = 0; i < N; i++) {
        if (y[i] > ymax) ymax = y[i];
    }
    double lo = ymax - 1.0;
    int M = 0;
    for (int i = 0; i < N; i++) {
        double yi = y[i];
        if (yi == ymax) imax = i;
        if (yi > lo) cand[M++] = yi;
    }
    if (M <= 1) {
        #pragma omp parallel for schedule(static) if(N >= 117649)
        for (int i = 0; i < N; i++) x[i] = 0.0;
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
            if (rho > yi - 1.0) {
                v[vl++] = yi;
            } else {
                for (int k = 0; k < vl; k++) vt[vtl++] = v[k];
                v[0] = yi;
                vl = 1;
                rho = yi - 1.0;
            }
        }
    }
    for (int k = 0; k < vtl; k++) {
        double vk = vt[k];
        if (vk > rho) {
            v[vl++] = vk;
            rho += (vk - rho) / (double)vl;
        }
    }
    int removed;
    do {
        removed = 0;
        int active = vl;
        int w = 0;
        for (int k = 0; k < vl; k++) {
            double vk = v[k];
            if (vk > rho) {
                v[w++] = vk;
            } else {
                active--;
                if (active > 0) rho += (rho - vk) / (double)active;
                removed = 1;
            }
        }
        vl = w;
    } while (removed && vl > 0);
    double tau = rho;
    double s = 0.0;
    #pragma omp parallel for reduction(+:s) schedule(static) if(N >= 117649)
    for (int i = 0; i < N; i++) {
        double z = y[i] - tau;
        double xv = (z > 0.0) ? z : 0.0;
        x[i] = xv;
        s += xv;
    }
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) {
        double inv = 1.0 / s;
        #pragma omp parallel for schedule(static) if(N >= 117649)
        for (int i = 0; i < N; i++) x[i] *= inv;
    }
}

void m76b_proj_simplex_test(int N, const double *y, double *x) {
    double *v = (double *)malloc((size_t)N * sizeof(double));
    double *vt = (double *)malloc((size_t)N * sizeof(double));
    double *cand = (double *)malloc((size_t)N * sizeof(double));
    proj_simplex(N, y, x, v, vt, cand);
    free(v); free(vt); free(cand);
}

static void stencil_1d_7(const double *src, double *dst, int N, int stride, double s0, int par) {
    int blk = stride * 7;
    int nblk = N / blk;
    if (par && nblk >= 16) {
        #pragma omp parallel for schedule(static)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < 7; c++) {
                int cp = (c + 1 == 7) ? 0 : c + 1;
                int cm = (c == 0) ? 6 : c - 1;
                const double *sc = src + base + c * stride;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
            }
        }
    } else if (par && stride >= 1024) {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < 7; c++) {
                int cp = (c + 1 == 7) ? 0 : c + 1;
                int cm = (c == 0) ? 6 : c - 1;
                const double *sc = src + base + c * stride;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                #pragma omp parallel for schedule(static)
                for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < 7; c++) {
                int cp = (c + 1 == 7) ? 0 : c + 1;
                int cm = (c == 0) ? 6 : c - 1;
                const double *sc = src + base + c * stride;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
            }
        }
    }
}

static void stencil_dk_1d_7(const double *src, double *dst, int N, int stride, double s0, int par) {
    int blk = stride * 7;
    int nblk = N / blk;
    if (par && nblk >= 16) {
        #pragma omp parallel for schedule(static)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < 7; c++) {
                int cp = (c + 1 == 7) ? 0 : c + 1;
                int cm = (c == 0) ? 6 : c - 1;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = s0 * (sp[r] + sm[r]);
            }
        }
    } else if (par && stride >= 1024) {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < 7; c++) {
                int cp = (c + 1 == 7) ? 0 : c + 1;
                int cm = (c == 0) ? 6 : c - 1;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                #pragma omp parallel for schedule(static)
                for (int r = 0; r < stride; r++) dc[r] = s0 * (sp[r] + sm[r]);
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < 7; c++) {
                int cp = (c + 1 == 7) ? 0 : c + 1;
                int cm = (c == 0) ? 6 : c - 1;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = s0 * (sp[r] + sm[r]);
            }
        }
    }
}

static void apply_K7(const double *x, double *y, int n, int N, double s0, double *buf, int par) {
    int stride = 1;
    const double *cur = x;
    double *dst = (n % 2 == 1) ? y : buf;
    for (int j = n - 1; j >= 0; j--) {
        stencil_1d_7(cur, dst, N, stride, s0, par);
        cur = dst;
        dst = (cur == y) ? buf : y;
        stride *= 7;
    }
}

static void apply_K7_and_dK7(const double *x, double *g, double *h, int n, int N, double s0,
                             double *b1, double *b2, double *b3, int par) {
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= 7; }
    apply_K7(x, g, n, N, s0, b1, par);
    memset(h, 0, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        stencil_dk_1d_7(x, b1, N, strides[j], s0, par);
        const double *cur = b1;
        double *dst = b2;
        for (int m = 0; m < n; m++) {
            if (m == j) continue;
            stencil_1d_7(cur, dst, N, strides[m], s0, par);
            cur = dst;
            dst = (cur == b2) ? b3 : b2;
        }
        #pragma omp parallel for schedule(static) if(par)
        for (int i = 0; i < N; i++) h[i] += cur[i];
    }
}

static double check_curv7(const double *p, int n, int N, double s0, int par, uint64_t seed,
                          double *d, double *Kd, double *b1) {
    int cnt = 0;
    for (int i = 0; i < N; i++) if (p[i] > 1e-12) cnt++;
    if (cnt == 0) return 0.0;
    uint64_t st = seed;
    double mc = 1e30;
    int trials = (N <= 16807) ? 40 : 12;
    for (int t = 0; t < trials; t++) {
        double sd = 0.0;
        for (int i = 0; i < N; i++) {
            double z = u01(&st) + u01(&st) - 1.0;
            if (p[i] <= 1e-12 && z < 0.0) z = -z;
            d[i] = z; sd += z;
        }
        double shift = sd / (double)cnt;
        double n2 = 0.0;
        #pragma omp parallel for reduction(+:n2) schedule(static) if(par)
        for (int i = 0; i < N; i++) {
            if (p[i] > 1e-12) d[i] -= shift;
            n2 += d[i] * d[i];
        }
        if (n2 < 1e-24) continue;
        apply_K7(d, Kd, n, N, s0, b1, par);
        double qf = 0.0;
        #pragma omp parallel for reduction(+:qf) schedule(static) if(par)
        for (int i = 0; i < N; i++) qf += d[i] * Kd[i];
        double ray = qf / n2;
        if (ray < mc) mc = ray;
    }
    return mc;
}

void m76b_pgbb_c7(
    int n, double s0, int par, double *p, int max_iters, double tol,
    double *out_f, double *out_bm, double *out_rk, double *out_rs,
    int *out_supp, double *out_mc, int *out_it
) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *gp = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *h = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *b3 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    apply_K7(p, g, n, N, s0, b1, par);
    double f = 0.0;
    #pragma omp parallel for reduction(+:f) schedule(static) if(par)
    for (int i = 0; i < N; i++) f += p[i] * g[i];
    double f_hist[8];
    for (int k = 0; k < 8; k++) f_hist[k] = f;
    double alpha = 1.0 / (f + 1e-12);
    if (alpha > 1e6) alpha = 1e6;
    if (alpha < 1e-4) alpha = 1e-4;
    int it = 0;
    int partial_cnt = 0;
    int bad_gd_cnt = 0;

    for (it = 0; it < max_iters; it++) {
        double inv_f = 1.0 / ((f > 1e-30) ? f : 1e-30);
        double rk = -1e30, rs = 0.0;
        #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par)
        for (int i = 0; i < N; i++) {
            double ri = 1.0 - g[i] * inv_f;
            if (ri > rk) rk = ri;
            if (p[i] > 1e-12) {
                double ari = fabs(ri);
                if (ari > rs) rs = ari;
            }
        }
        if (rk <= tol && rs <= tol) break;

        double f_ref = f_hist[0];
        for (int k = 1; k < 8; k++) if (f_hist[k] > f_ref) f_ref = f_hist[k];

        #pragma omp parallel for schedule(static) if(par)
        for (int i = 0; i < N; i++) y[i] = p[i] - alpha * (2.0 * g[i]);
        proj_simplex(N, y, pt, sv, svt, scand);
        apply_K7(pt, gt, n, N, s0, b1, par);

        double f_try = 0.0, gd = 0.0, dKd = 0.0;
        #pragma omp parallel for reduction(+:f_try,gd,dKd) schedule(static) if(par)
        for (int i = 0; i < N; i++) {
            double di = pt[i] - p[i];
            f_try += pt[i] * gt[i];
            gd += g[i] * di;
            dKd += di * (gt[i] - g[i]);
        }

        if (f_try <= f_ref + 2e-4 * gd + 1e-14 * f) {
            memcpy(pp, p, (size_t)N * sizeof(double));
            memcpy(gp, g, (size_t)N * sizeof(double));
            memcpy(p, pt, (size_t)N * sizeof(double));
            memcpy(g, gt, (size_t)N * sizeof(double));
            f = f_try;
            bad_gd_cnt = 0;
        } else if (gd < 0.0) {
            double t = (dKd > 1e-30) ? (-gd / dKd) : 1.0;
            if (t > 1.0) t = 1.0;
            if (t < 0.0) t = 0.0;
            memcpy(pp, p, (size_t)N * sizeof(double));
            memcpy(gp, g, (size_t)N * sizeof(double));
            #pragma omp parallel for schedule(static) if(par)
            for (int i = 0; i < N; i++) {
                p[i] += t * (pt[i] - p[i]);
                g[i] += t * (gt[i] - g[i]);
            }
            f = f + 2.0 * t * gd + t * t * dKd;
            partial_cnt++;
            bad_gd_cnt = 0;
            if (partial_cnt >= 100 || f <= 0.0) {
                apply_K7(p, g, n, N, s0, b1, par);
                double fn = 0.0;
                #pragma omp parallel for reduction(+:fn) schedule(static) if(par)
                for (int i = 0; i < N; i++) fn += p[i] * g[i];
                f = fn;
                partial_cnt = 0;
            }
        } else {
            bad_gd_cnt++;
            alpha = ((bad_gd_cnt & 1) == 1) ? fmax(1e-8, alpha * 0.1) : (0.25 / (f + 1e-30));
            if (alpha > 1e8) alpha = 1e8;
            if (alpha < 1e-8) alpha = 1e-8;
            apply_K7(p, g, n, N, s0, b1, par);
            double fn = 0.0;
            #pragma omp parallel for reduction(+:fn) schedule(static) if(par)
            for (int i = 0; i < N; i++) fn += p[i] * g[i];
            f = fn;
            if (bad_gd_cnt >= 12) break;
            continue;
        }

        f_hist[(it + 1) & 7] = f;
        double sy = 0.0, ss = 0.0, yy = 0.0;
        #pragma omp parallel for reduction(+:sy,ss,yy) schedule(static) if(par)
        for (int i = 0; i < N; i++) {
            double si = p[i] - pp[i];
            double yi = 2.0 * (g[i] - gp[i]);
            ss += si * si; sy += si * yi; yy += yi * yi;
        }
        if (sy > 1e-30 && ss > 1e-30) {
            alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
            if (alpha > 1e8) alpha = 1e8;
            if (alpha < 1e-8) alpha = 1e-8;
        } else {
            alpha *= 1.5;
            if (alpha > 1e8) alpha = 1e8;
        }
    }

    apply_K7_and_dK7(p, g, h, n, N, s0, b1, b2, b3, par);
    double ff = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:ff,ph) schedule(static) if(par)
    for (int i = 0; i < N; i++) { ff += p[i] * g[i]; ph += p[i] * h[i]; }
    double inv_f = 1.0 / ((ff > 1e-30) ? ff : 1e-30);
    double rk = -1e30, rs = 0.0;
    int supp = 0;
    #pragma omp parallel for reduction(max:rk,rs) reduction(+:supp) schedule(static) if(par)
    for (int i = 0; i < N; i++) {
        double ri = 1.0 - g[i] * inv_f;
        if (ri > rk) rk = ri;
        if (p[i] > 1e-12) {
            supp++;
            double ari = fabs(ri);
            if (ari > rs) rs = ari;
        }
    }
    *out_f = ff;
    *out_bm = ph / ((double)n * ff);
    *out_rk = rk;
    *out_rs = rs;
    *out_supp = supp;
    *out_it = it;
    *out_mc = check_curv7(p, n, N, s0, par, 0x9E3779B97F4A7C15ULL + (uint64_t)(n * 131 + (int)(s0 * 10000)), y, h, b1);

    free(g); free(gp); free(pp); free(pt); free(gt);
    free(y); free(h); free(b1); free(b2); free(b3); free(sv); free(svt); free(scand);
}

/* Exact Hamming-distance spectrum q_d[0..n] */
void m76b_hamming_c7(const double *p, int n, double s0, int par, double *out_qd, double *out_Z) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= 7; }
    size_t sz = (size_t)(n + 1) * (size_t)N;
    double *cur = (double *)calloc(sz, sizeof(double));
    double *nxt = (double *)calloc(sz, sizeof(double));
    memcpy(cur, p, (size_t)N * sizeof(double));
    for (int ax = 0; ax < n; ax++) {
        int sj = strides[ax]; int blk = sj * 7; int nblk = N / blk;
        memcpy(nxt, cur, sz * sizeof(double));
        for (int d = 0; d < ax + 1; d++) {
            const double *src_d = cur + (size_t)d * (size_t)N;
            double *dst_d1 = nxt + (size_t)(d + 1) * (size_t)N;
            #pragma omp parallel for schedule(static) if(par && nblk >= 4)
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int c = 0; c < 7; c++) {
                    int cp = (c + 1 == 7) ? 0 : c + 1;
                    int cm = (c == 0) ? 6 : c - 1;
                    const double *sp = src_d + base + cp * sj;
                    const double *sm = src_d + base + cm * sj;
                    double *dc = dst_d1 + base + c * sj;
                    for (int r = 0; r < sj; r++) dc[r] += sp[r] + sm[r];
                }
            }
        }
        double *tmp = cur; cur = nxt; nxt = tmp;
    }
    double Z = 0.0, sp = 1.0;
    for (int d = 0; d <= n; d++) {
        const double *cd = cur + (size_t)d * (size_t)N;
        double acc = 0.0;
        #pragma omp parallel for reduction(+:acc) schedule(static) if(par)
        for (int i = 0; i < N; i++) acc += p[i] * cd[i];
        double val = acc * sp;
        out_qd[d] = val;
        Z += val;
        sp *= s0;
    }
    double inv_Z = (Z > 0.0) ? (1.0 / Z) : 0.0;
    for (int d = 0; d <= n; d++) out_qd[d] *= inv_Z;
    *out_Z = Z;
    free(cur); free(nxt);
}

/* Exact Thm 75-1 heavy-core exclusion audit in C99 (zero allocations beyond small mask DP) */
void m76b_heavy_core_c7(const double *p, int n, double s0, double f, int strict, int par,
                        int *out_counts, double *out_masses) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= 7; }
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));
    apply_K7(p, g, n, N, s0, buf, par);

    unsigned char *iso = (unsigned char *)calloc((size_t)N, 1);
    unsigned char *supp = (unsigned char *)calloc((size_t)N, 1);
    int iso_cnt = 0;
    double iso_mass = 0.0, pmax = 0.0;
    #pragma omp parallel for reduction(+:iso_cnt,iso_mass) reduction(max:pmax) schedule(static) if(par)
    for (int i = 0; i < N; i++) {
        if (p[i] > pmax) pmax = p[i];
        if (p[i] > 1e-12) {
            supp[i] = 1;
            if (fabs(g[i] - p[i]) <= 1e-9 * f) {
                iso[i] = 1;
                iso_cnt++;
                iso_mass += p[i];
            }
        }
    }
    int iso_viol = 0;
    if (strict && iso_cnt > 0) {
        double *sd = (double *)malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++) sd[i] = (double)supp[i];
        apply_K7(sd, g, n, N, 1.0, buf, par);
        #pragma omp parallel for reduction(+:iso_viol) schedule(static) if(par)
        for (int i = 0; i < N; i++) if (iso[i] && g[i] > 1.5) iso_viol++;
        free(sd);
    }

    int c_cnt[2] = {0, 0}, c_viol[2] = {0, 0};
    double c_mass[2] = {0.0, 0.0};
    for (int k = 1; k <= 2; k++) {
        double sk = pow(s0, (double)k);
        double dk = sk / (1.0 + sk);
        double thr = (1.0 - dk + 1e-7) * f;
        unsigned char *cm = (unsigned char *)calloc((size_t)N, 1);
        int cc = 0; double cmass = 0.0;
        #pragma omp parallel for reduction(+:cc,cmass) schedule(static) if(par)
        for (int i = 0; i < N; i++) {
            if (p[i] > thr) { cm[i] = 1; cc++; cmass += p[i]; }
        }
        int viol = 0;
        if (strict && cc > 1) {
            size_t sz = (size_t)(k + 1) * (size_t)N;
            int *cur = (int *)calloc(sz, sizeof(int));
            int *nxt = (int *)calloc(sz, sizeof(int));
            for (int i = 0; i < N; i++) cur[i] = (int)cm[i];
            for (int ax = 0; ax < n; ax++) {
                int sj = strides[ax]; int blk = sj * 7; int nblk = N / blk;
                memcpy(nxt, cur, sz * sizeof(int));
                for (int d = 0; d < k && d < ax + 1; d++) {
                    const int *sd = cur + (size_t)d * (size_t)N;
                    int *dd = nxt + (size_t)(d + 1) * (size_t)N;
                    #pragma omp parallel for schedule(static) if(par && nblk >= 4)
                    for (int b = 0; b < nblk; b++) {
                        int base = b * blk;
                        for (int c = 0; c < 7; c++) {
                            int cp = (c + 1 == 7) ? 0 : c + 1;
                            int cmc = (c == 0) ? 6 : c - 1;
                            const int *sp = sd + base + cp * sj;
                            const int *sm = sd + base + cmc * sj;
                            int *dc = dd + base + c * sj;
                            for (int r = 0; r < sj; r++) dc[r] += sp[r] + sm[r];
                        }
                    }
                }
                int *tmp = cur; cur = nxt; nxt = tmp;
            }
            #pragma omp parallel for reduction(+:viol) schedule(static) if(par)
            for (int i = 0; i < N; i++) {
                if (!cm[i]) continue;
                int hits = 0;
                for (int d = 1; d <= k; d++) hits += cur[(size_t)d * (size_t)N + (size_t)i];
                if (hits > 0) viol++;
            }
            free(cur); free(nxt);
        }
        c_cnt[k - 1] = cc; c_mass[k - 1] = cmass; c_viol[k - 1] = viol;
        free(cm);
    }

    out_counts[0] = iso_cnt; out_counts[1] = iso_viol;
    out_counts[2] = c_cnt[0]; out_counts[3] = c_viol[0];
    out_counts[4] = c_cnt[1]; out_counts[5] = c_viol[1];
    out_masses[0] = (f > 0.0) ? (pmax / f) : 0.0;
    out_masses[1] = iso_mass; out_masses[2] = c_mass[0]; out_masses[3] = c_mass[1];
    free(g); free(buf); free(iso); free(supp);
}

static void fft_nd_7(double *re, double *im, int n, int N, int par) {
    init_dft7();
    int stride = 1;
    for (int j = n - 1; j >= 0; j--) {
        int block = stride * 7;
        int nblk = N / block;
        #pragma omp parallel for schedule(static) if(par && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int r = 0; r < stride; r++) {
                double ir[7], ii[7];
                for (int x = 0; x < 7; x++) {
                    int idx = base + x * stride + r;
                    ir[x] = re[idx]; ii[x] = im[idx];
                }
                for (int k = 0; k < 7; k++) {
                    double sr = ir[0], si = ii[0];
                    for (int x = 1; x < 7; x++) {
                        double c = C7[k][x], s = -S7[k][x];
                        sr += ir[x] * c - ii[x] * s;
                        si += ir[x] * s + ii[x] * c;
                    }
                    int idx = base + k * stride + r;
                    re[idx] = sr; im[idx] = si;
                }
            }
        }
        stride *= 7;
    }
}

void m76b_shell_galois_c7(
    const double *p, int n, double s0, int par,
    double *out_scalars, /* [26] */
    double *out_E_k,     /* [n+1] */
    double *out_M_k,     /* [n+1] */
    double *out_E1_n2,   /* [n] */
    double *out_M1_n2    /* [n] */
) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= 7; }

    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));
    double *pr = (double *)malloc((size_t)N * sizeof(double));
    double *pim = (double *)calloc((size_t)N, sizeof(double));
    double *pow_arr = (double *)malloc((size_t)N * sizeof(double));

    apply_K7(p, g, n, N, s0, buf, par);
    double f = 0.0, l2p = 0.0, s1 = 0.0, s2 = 0.0;
    #pragma omp parallel for reduction(+:f,l2p) schedule(static) if(par)
    for (int i = 0; i < N; i++) { f += p[i] * g[i]; l2p += p[i] * p[i]; }
    #pragma omp parallel for reduction(+:s1,s2) schedule(static) if(par)
    for (int i = 0; i < N; i++) {
        double raw = g[i] - f;
        double sv = (raw > 0.0) ? raw : 0.0;
        s1 += sv; s2 += sv * sv;
    }
    double sl2 = (s1 > 1e-15) ? ((double)N * s2 / (s1 * s1)) : 0.0;

    memcpy(pr, p, (size_t)N * sizeof(double));
    fft_nd_7(pr, pim, n, N, par);
    double sum_pow = 0.0;
    #pragma omp parallel for reduction(+:sum_pow) schedule(static) if(par)
    for (int i = 0; i < N; i++) {
        double pw = pr[i] * pr[i] + pim[i] * pim[i];
        pow_arr[i] = pw; sum_pow += pw;
    }
    double parseval_err = fabs(sum_pow / (double)N - l2p) / fmax(1e-30, l2p);

    double lam_tab[7], psi_tab[7], dlam_tab[7];
    for (int m = 0; m < 7; m++) {
        double cs = cos(2.0 * PI_VAL * (double)m / 7.0);
        lam_tab[m] = 1.0 + 2.0 * s0 * cs;
        dlam_tab[m] = 2.0 * s0 * cs;
        psi_tab[m] = dlam_tab[m] / lam_tab[m];
    }
    double psi0 = psi_tab[0], psi1 = psi_tab[1], psi2 = psi_tab[2], psi3 = psi_tab[3];

    for (int k = 0; k <= n; k++) { out_E_k[k] = 0.0; out_M_k[k] = 0.0; }
    for (int k = 0; k < n; k++) { out_E1_n2[k] = 0.0; out_M1_n2[k] = 0.0; }
    double inv_Nf = 1.0 / ((double)N * f);
    double sum_E = 0.0, sum_M = 0.0, M_dc = 0.0, M_b0_nz = 0.0;
    double E1_red = 0.0, E1_signed = 0.0, M1_sum = 0.0;
    double wn0 = 0.0, wn1 = 0.0, wn2 = 0.0;
    double P1_n2eq0 = 0.0, P1_n2ge1 = 0.0, P_img2_n2eq0 = 0.0, P_img2_n2ge1 = 0.0;
    double P1_n1eq0 = 0.0, P1_n1ge1 = 0.0, P_img3_n1eq0 = 0.0, P_img3_n1ge1 = 0.0;
    double E1_n2eq0 = 0.0, E_B0_from_gal2 = 0.0;
    int destabil_cnt = 0;
    double lam_neg = lam_tab[3], dlam_neg = dlam_tab[3];
    int at_u1_pole = (fabs(lam_neg) < 1e-13) ? 1 : 0;

    for (int i = 0; i < N; i++) {
        int t = i;
        int k3 = 0, n1 = 0, n2 = 0, n0 = 0, neg_j = -1;
        double lam = 1.0, psi_sum = 0.0;
        int idx2 = 0, idx3 = 0;
        double cs_arr[16], dl_arr[16];
        for (int j = n - 1; j >= 0; j--) {
            int m = t % 7; t /= 7;
            cs_arr[j] = lam_tab[m]; dl_arr[j] = dlam_tab[m];
            lam *= lam_tab[m];
            if (!at_u1_pole) psi_sum += psi_tab[m];
            if (m == 0) n0++;
            else if (m == 1 || m == 6) n1++;
            else if (m == 2 || m == 5) n2++;
            else { k3++; neg_j = j; }
            idx2 += ((2 * m) % 7) * strides[j];
            idx3 += ((3 * m) % 7) * strides[j];
        }
        double pw = pow_arr[i];
        double ek = lam * pw * inv_Nf;
        double dlam_sum = 0.0;
        for (int j = 0; j < n; j++) {
            double prd = dl_arr[j];
            for (int r = 0; r < n; r++) if (r != j) prd *= cs_arr[r];
            dlam_sum += prd;
        }
        double mk = dlam_sum * pw * inv_Nf;
        out_E_k[k3] += ek; out_M_k[k3] += mk;
        sum_E += ek; sum_M += mk;
        if (i == 0) M_dc = mk;
        else if (k3 == 0) M_b0_nz += mk;

        if (k3 == 1) {
            double lam_red = 1.0;
            for (int r = 0; r < n; r++) if (r != neg_j) lam_red *= cs_arr[r];
            double e_red = lam_red * pw * inv_Nf;
            E1_red += e_red; E1_signed += ek; M1_sum += mk;
            wn0 += e_red * (double)n0; wn1 += e_red * (double)n1; wn2 += e_red * (double)n2;
            out_E1_n2[n2] += ek; out_M1_n2[n2] += mk;
            if (!at_u1_pole && psi_sum < 0.0) destabil_cnt++;
            int t2 = idx2; double lam2 = 1.0;
            for (int j = n - 1; j >= 0; j--) { lam2 *= lam_tab[t2 % 7]; t2 /= 7; }
            double ek2 = lam2 * pow_arr[idx2] * inv_Nf;
            if (n2 == 0) { P1_n2eq0 += pw; P_img2_n2eq0 += pow_arr[idx2]; E1_n2eq0 += ek; E_B0_from_gal2 += ek2; }
            else { P1_n2ge1 += pw; P_img2_n2ge1 += pow_arr[idx2]; }
            if (n1 == 0) { P1_n1eq0 += pw; P_img3_n1eq0 += pow_arr[idx3]; }
            else { P1_n1ge1 += pw; P_img3_n1ge1 += pow_arr[idx3]; }
        }
    }

    double bm = sum_M / (double)n;
    double bar_n0 = (E1_red > 1e-30) ? (wn0 / E1_red) : 0.0;
    double bar_n1 = (E1_red > 1e-30) ? (wn1 / E1_red) : 0.0;
    double bar_n2 = (E1_red > 1e-30) ? (wn2 / E1_red) : 0.0;
    double M1_recon = dlam_neg * E1_red + E1_signed * ((double)(n - 1) * psi0 - bar_n1 * (psi0 - psi1) - bar_n2 * (psi0 - psi2));
    double M1_recon_err = fabs(M1_recon - M1_sum);
    double drag_psi2 = bar_n2 * (psi0 - psi2);
    double dM_psi2 = fabs(E1_signed) * drag_psi2;
    double P1_all = P1_n2eq0 + P1_n2ge1;
    double E1_abs = fabs(lam_neg) * E1_red;
    (void)psi3;

    out_scalars[0] = f; out_scalars[1] = bm; out_scalars[2] = parseval_err;
    out_scalars[3] = fabs(sum_E - 1.0); out_scalars[4] = M_dc; out_scalars[5] = M_b0_nz;
    out_scalars[6] = sl2; out_scalars[7] = E1_signed; out_scalars[8] = M1_sum;
    out_scalars[9] = bar_n0; out_scalars[10] = bar_n1; out_scalars[11] = bar_n2;
    out_scalars[12] = M1_recon; out_scalars[13] = M1_recon_err;
    out_scalars[14] = drag_psi2; out_scalars[15] = dM_psi2;
    out_scalars[16] = (double)destabil_cnt;
    out_scalars[17] = (E1_abs > 1e-30) ? (fabs(E1_n2eq0) / E1_abs) : 0.0;
    out_scalars[18] = E_B0_from_gal2;
    out_scalars[19] = (P1_n2eq0 > 1e-30) ? (P_img2_n2eq0 / P1_n2eq0) : 0.0;
    out_scalars[20] = (P1_all > 1e-30) ? ((P_img2_n2eq0 + P_img2_n2ge1) / P1_all) : 0.0;
    out_scalars[21] = (P1_all > 1e-30) ? ((P_img3_n1eq0 + P_img3_n1ge1) / P1_all) : 0.0;
    out_scalars[22] = (P1_n2ge1 > 1e-30) ? (P_img2_n2ge1 / P1_n2ge1) : 0.0;
    out_scalars[23] = (P1_n1eq0 > 1e-30) ? (P_img3_n1eq0 / P1_n1eq0) : 0.0;
    out_scalars[24] = s1; out_scalars[25] = 0.0;

    free(g); free(buf); free(pr); free(pim); free(pow_arr);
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
        double b = 1.0 - 2.0 * a;
        if (b < 0.0) b = 0.0;
        double s = 0.0;
        if (a > 0.0) s -= 2.0 * a * log(a);
        if (b > 0.0) s -= b * log(b);
        return s;
    }
}

void m76b_pair_mi_and_rphi_c7(
    const double *p, int n, double s0, int par, double *out_vals /* [18] */
) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= 7; }

    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *qx = (double *)malloc((size_t)N * sizeof(double));
    double *w1 = (double *)malloc((size_t)N * sizeof(double));
    double *w2 = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));

    apply_K7(p, g, n, N, s0, buf, par);
    double Z = 0.0;
    #pragma omp parallel for reduction(+:Z) schedule(static) if(par)
    for (int i = 0; i < N; i++) Z += p[i] * g[i];
    double inv_Z = (Z > 0.0) ? (1.0 / Z) : 0.0;
    double H_qX = 0.0, D_KL = 0.0;
    #pragma omp parallel for reduction(+:H_qX,D_KL) schedule(static) if(par)
    for (int i = 0; i < N; i++) {
        double qv = p[i] * g[i] * inv_Z;
        qx[i] = qv;
        if (qv > 1e-300) {
            H_qX -= qv * log(qv);
            if (p[i] > 1e-300) D_KL += qv * log(qv / p[i]);
        }
    }

    double H1[16];
    double mu_sum = 0.0, psum_err1 = 0.0;
    for (int i_ax = 0; i_ax < n; i_ax++) {
        const double *cur = p; double *dst = w1;
        for (int r = 0; r < n; r++) {
            if (r == i_ax) continue;
            stencil_1d_7(cur, dst, N, strides[r], s0, par);
            cur = dst; dst = (cur == w1) ? buf : w1;
        }
        int sj = strides[i_ax]; int blk = sj * 7; int nblk = N / blk;
        double hi = 0.0, mui = 0.0, pe = 0.0;
        #pragma omp parallel for reduction(+:hi,mui) reduction(max:pe) schedule(static) if(par && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < 7; c++) {
                int cp = (c + 1 == 7) ? 0 : c + 1;
                int cm = (c == 0) ? 6 : c - 1;
                const double *qc = qx + base + c * sj;
                const double *gc = g + base + c * sj;
                const double *w0 = cur + base + c * sj;
                const double *wp = cur + base + cp * sj;
                const double *wm = cur + base + cm * sj;
                for (int r = 0; r < sj; r++) {
                    double qv = qc[r];
                    if (qv <= 1e-300) continue;
                    double ig = 1.0 / gc[r];
                    double a0 = w0[r] * ig;
                    double ap = s0 * wp[r] * ig;
                    double am = s0 * wm[r] * ig;
                    double er = fabs(a0 + ap + am - 1.0);
                    if (er > pe) pe = er;
                    mui += qv * (ap + am);
                    double hh = 0.0;
                    if (a0 > 1e-300) hh -= a0 * log(a0);
                    if (ap > 1e-300) hh -= ap * log(ap);
                    if (am > 1e-300) hh -= am * log(am);
                    hi += qv * hh;
                }
            }
        }
        H1[i_ax] = hi; mu_sum += mui;
        if (pe > psum_err1) psum_err1 = pe;
    }
    double bar_mu = mu_sum / (double)n;
    double H1_sum = 0.0;
    for (int i_ax = 0; i_ax < n; i_ax++) H1_sum += H1[i_ax];

    double H2_sum = 0.0, I2_sum = 0.0, I2_min = 1e30, I2_max = -1e30, marg_err2 = 0.0;
    int npairs = 0;
    for (int i_ax = 0; i_ax < n; i_ax++) {
        for (int j_ax = i_ax + 1; j_ax < n; j_ax++) {
            const double *cur = p; double *dst = w2;
            for (int r = 0; r < n; r++) {
                if (r == i_ax || r == j_ax) continue;
                stencil_1d_7(cur, dst, N, strides[r], s0, par);
                cur = dst; dst = (cur == w2) ? buf : w2;
            }
            int si = strides[i_ax], sj = strides[j_ax];
            int bi = si * 7, bj = sj * 7;
            double hij = 0.0, me = 0.0;
            #pragma omp parallel for reduction(+:hij) reduction(max:me) schedule(static) if(par)
            for (int idx = 0; idx < N; idx++) {
                double qv = qx[idx];
                if (qv <= 1e-300) continue;
                int base_i = (idx / bi) * bi, rem_i = idx - base_i;
                int ci = rem_i / si, off_i = rem_i - ci * si;
                int base_j = (off_i / bj) * bj, rem_j = off_i - base_j;
                int cj = rem_j / sj, off_j = rem_j - cj * sj;
                double ig = 1.0 / g[idx];
                double hh = 0.0;
                double row_s = 0.0;
                double w_fac[3] = {s0, 1.0, s0};
                for (int di = 0; di < 3; di++) {
                    int nci = (ci + di + 6) % 7;
                    int p_i = base_i + nci * si + base_j + off_j;
                    for (int dj = 0; dj < 3; dj++) {
                        int ncj = (cj + dj + 6) % 7;
                        double prb = w_fac[di] * w_fac[dj] * cur[p_i + ncj * sj] * ig;
                        row_s += prb;
                        if (prb > 1e-300) hh -= prb * log(prb);
                    }
                }
                double er = fabs(row_s - 1.0);
                if (er > me) me = er;
                hij += qv * hh;
            }
            double Iij = H1[i_ax] + H1[j_ax] - hij;
            H2_sum += hij; I2_sum += Iij;
            if (Iij < I2_min) I2_min = Iij;
            if (Iij > I2_max) I2_max = Iij;
            if (me > marg_err2) marg_err2 = me;
            npairs++;
        }
    }
    if (npairs == 0) { I2_min = 0.0; I2_max = 0.0; }

    /* Forward-backward R_phi and R_2 */
    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = w1, *Bn = w2;
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d_7(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, strides[t], s0, par);
    }
    memcpy(B, p, (size_t)N * sizeof(double));
    double sea = 0.0, sh = 0.0, sphi = 0.0, sr2 = 0.0;
    for (int t = 0; t < n; t++) {
        int sj = strides[t]; int blk = sj * 7; int nblk = N / blk;
        const double *Ft = F + (size_t)t * (size_t)N;
        const double *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        double a_ea = 0.0, a_h = 0.0, a_phi = 0.0, a_r2 = 0.0;
        #pragma omp parallel for reduction(+:a_ea,a_h,a_phi,a_r2) schedule(static) if(par && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < 7; c++) {
                int cp = (c + 1 == 7) ? 0 : c + 1;
                int cm = (c == 0) ? 6 : c - 1;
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
                    double inv_fv = 1.0 / fv;
                    double q0 = f0[r] * inv_fv;
                    double qp = s0 * fp[r] * inv_fv;
                    double qm = s0 * fm[r] * inv_fv;
                    double ci = q0 * q0 + qp * qp + qm * qm;
                    if (ci > 1.0) ci = 1.0;
                    if (ci < 1.0 / 3.0) ci = 1.0 / 3.0;
                    a_ea += w * (qp + qm);
                    double hh = 0.0;
                    if (q0 > 1e-300) hh -= q0 * log(q0);
                    if (qp > 1e-300) hh -= qp * log(qp);
                    if (qm > 1e-300) hh -= qm * log(qm);
                    a_h += w * hh;
                    a_phi += w * phi3_val(ci);
                    a_r2 += w * (-log(ci));
                }
            }
        }
        sea += a_ea; sh += a_h; sphi += a_phi; sr2 += a_r2;
        if (t + 1 < n) {
            stencil_1d_7(B, Bn, N, sj, s0, par);
            double *tmp = B; B = Bn; Bn = tmp;
        }
    }
    free(F);

    double ln_is = log(1.0 / s0);
    double h3_bm = (bar_mu > 0.0 && bar_mu < 1.0) ? (-(1.0 - bar_mu) * log(1.0 - bar_mu) - bar_mu * log(bar_mu / 2.0)) : ((bar_mu >= 1.0) ? log(2.0) : 0.0);
    double H_chain_id = H_qX + 2.0 * D_KL - log(1.0 / Z) + (double)n * bar_mu * ln_is;
    double ex_per_n = (sh - sea * ln_is) / (double)n;
    double rp_per_n = (sphi - sea * ln_is) / (double)n;
    double r2_per_n = (sr2 - sea * ln_is) / (double)n;
    double ceil_h3 = h3_bm - bar_mu * ln_is;
    double ceil_1D = (H1_sum / (double)n) - bar_mu * ln_is;
    double ceil_2D = (n >= 2) ? (H2_sum / (double)(n * (n - 1)) - bar_mu * ln_is) : ceil_1D;
    double tc = ceil_1D - ex_per_n;

    out_vals[0] = Z; out_vals[1] = bar_mu; out_vals[2] = H_qX; out_vals[3] = D_KL;
    out_vals[4] = fabs(sh - H_chain_id) / fmax(1.0, sh);
    out_vals[5] = psum_err1; out_vals[6] = marg_err2;
    out_vals[7] = r2_per_n; out_vals[8] = rp_per_n; out_vals[9] = ex_per_n;
    out_vals[10] = ceil_2D; out_vals[11] = ceil_1D; out_vals[12] = ceil_h3;
    out_vals[13] = (npairs > 0) ? (I2_sum / (double)npairs) : 0.0;
    out_vals[14] = I2_min; out_vals[15] = I2_max;
    out_vals[16] = (tc > 1e-12) ? ((ceil_1D - ceil_2D) / tc) : 0.0;
    out_vals[17] = fabs(sea / (double)n - bar_mu);

    free(g); free(qx); free(w1); free(w2); free(buf);
}
"""


def compile_engine(tag: str = "main") -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / f"m76b_engine_{tag}.c"
    so_path = tmp_dir / f"m76b_engine_{tag}.so"
    c_path.write_text(C_M76B_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(
        ["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    lib.m76b_proj_simplex_test.argtypes = [ctypes.c_int, dptr, dptr]
    lib.m76b_pgbb_c7.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_int, dptr, ctypes.c_int, ctypes.c_double,
        dptr, dptr, dptr, dptr, iptr, dptr, iptr,
    ]
    lib.m76b_hamming_c7.argtypes = [dptr, ctypes.c_int, ctypes.c_double, ctypes.c_int, dptr, dptr]
    lib.m76b_heavy_core_c7.argtypes = [dptr, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, iptr, dptr]
    lib.m76b_shell_galois_c7.argtypes = [dptr, ctypes.c_int, ctypes.c_double, ctypes.c_int, dptr, dptr, dptr, dptr, dptr]
    lib.m76b_pair_mi_and_rphi_c7.argtypes = [dptr, ctypes.c_int, ctypes.c_double, ctypes.c_int, dptr]
    return lib


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def make_indicator(pts: list[tuple[int, ...]], n: int) -> np.ndarray:
    p = np.zeros(7 ** n, dtype=np.float64)
    for pt in pts:
        idx = 0
        for c in pt:
            idx = idx * 7 + int(c)
        p[idx] = 1.0
    s = float(np.sum(p))
    if s > 0.0:
        p /= s
    return p


def build_s87_c7() -> np.ndarray:
    p = np.zeros(343, dtype=np.float64)
    tot = float(sum(W6_B3_N87))
    for i, v in zip(W6_B3_S87, W6_B3_N87):
        p[i] = float(v) / tot
    return p


def load_d7_m3686() -> list[tuple[int, ...]]:
    path = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
    pts = [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]
    assert len(pts) == 3686 and len(set(pts)) == 3686
    assert all(len(pt) == 7 and all(0 <= c < 7 for c in pt) for pt in pts)
    return pts


def verify_is_zero_edges_c7(pts: list[tuple[int, ...]], n: int) -> None:
    p = np.zeros((7,) * n, dtype=np.float64)
    for pt in pts:
        p[pt] = 1.0
    g = p.copy()
    for ax in range(n):
        g = g + np.roll(g, -1, axis=ax) + np.roll(g, 1, axis=ax)
    hits = float(np.sum(p * g))
    assert abs(hits - len(pts)) < 1e-9, f"IS has edges: hits={hits} len={len(pts)}"


def proj_simplex_sort_ref(y: np.ndarray) -> np.ndarray:
    u = np.sort(y)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(y) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(y - theta, 0.0)


def run_full_audit(lib: ctypes.CDLL, pv: np.ndarray, n: int, s0: float, strict: bool, par: int) -> dict:
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    pc = np.ascontiguousarray(pv, dtype=np.float64)
    qd = np.zeros(n + 1, dtype=np.float64)
    oZ = ctypes.c_double(0.0)
    lib.m76b_hamming_c7(pc.ctypes.data_as(dptr), n, s0, par, qd.ctypes.data_as(dptr), ctypes.byref(oZ))
    fv = float(oZ.value)

    hc_cnt = np.zeros(6, dtype=np.int32)
    hc_mass = np.zeros(4, dtype=np.float64)
    lib.m76b_heavy_core_c7(pc.ctypes.data_as(dptr), n, s0, fv, 1 if strict else 0, par, hc_cnt.ctypes.data_as(iptr), hc_mass.ctypes.data_as(dptr))

    sh_sc = np.zeros(26, dtype=np.float64)
    ek = np.zeros(n + 1, dtype=np.float64)
    mk = np.zeros(n + 1, dtype=np.float64)
    e1n2 = np.zeros(n, dtype=np.float64)
    m1n2 = np.zeros(n, dtype=np.float64)
    lib.m76b_shell_galois_c7(
        pc.ctypes.data_as(dptr), n, s0, par,
        sh_sc.ctypes.data_as(dptr), ek.ctypes.data_as(dptr), mk.ctypes.data_as(dptr),
        e1n2.ctypes.data_as(dptr), m1n2.ctypes.data_as(dptr),
    )

    pv_arr = np.zeros(18, dtype=np.float64)
    lib.m76b_pair_mi_and_rphi_c7(pc.ctypes.data_as(dptr), n, s0, par, pv_arr.ctypes.data_as(dptr))

    r2, rp, ex, c2, c1, ch3 = [float(pv_arr[k]) for k in (7, 8, 9, 10, 11, 12)]
    tol = 1e-9
    ok76_2 = (
        r2 >= -tol and rp >= r2 - tol and ex >= rp - tol
        and c2 >= ex - tol and c1 >= c2 - tol and ch3 >= c1 - tol
        and float(pv_arr[14]) >= -tol
    )
    bm = float(sh_sc[1])
    qd_list = [float(x) for x in qd]
    return {
        "q_d": qd_list,
        "qd_sum_err": abs(sum(qd_list) - 1.0),
        "qd_bm_err": abs(sum(d * qd_list[d] for d in range(n + 1)) / n - bm),
        "hc": {
            "pmax_over_f": float(hc_mass[0]),
            "iso_cnt": int(hc_cnt[0]), "iso_mass": float(hc_mass[1]), "iso_edge_viol": int(hc_cnt[1]),
            "c1_cnt": int(hc_cnt[2]), "c1_mass": float(hc_mass[2]), "c1_viol": int(hc_cnt[3]),
            "c2_cnt": int(hc_cnt[4]), "c2_mass": float(hc_mass[3]), "c2_viol": int(hc_cnt[5]),
        },
        "shell": {
            "f": float(sh_sc[0]), "bar_mu": bm,
            "parseval_err": float(sh_sc[2]), "sum_E_err": float(sh_sc[3]),
            "M_dc": float(sh_sc[4]), "M_b0_nz": float(sh_sc[5]),
            "slack_l2_conc": float(sh_sc[6]),
            "E1": float(sh_sc[7]), "M1": float(sh_sc[8]),
            "bar_n0": float(sh_sc[9]), "bar_n1": float(sh_sc[10]), "bar_n2": float(sh_sc[11]),
            "M1_recon": float(sh_sc[12]), "M1_recon_err": float(sh_sc[13]),
            "drag_psi2": float(sh_sc[14]), "dM_psi2": float(sh_sc[15]),
            "destabil_cnt": int(round(sh_sc[16])),
            "E1_n2eq0_frac": float(sh_sc[17]), "E_B0_from_gal2": float(sh_sc[18]),
            "rho_gal2_n2eq0": float(sh_sc[19]), "rho_gal2_all": float(sh_sc[20]),
            "rho_gal3_all": float(sh_sc[21]), "rho_gal2_n2ge1": float(sh_sc[22]),
            "E_k": [float(x) for x in ek], "M_k": [float(x) for x in mk],
            "E1_by_n2": [float(x) for x in e1n2], "M1_by_n2": [float(x) for x in m1n2],
        },
        "pair": {
            "Z": float(pv_arr[0]), "bar_mu": float(pv_arr[1]),
            "H_qX": float(pv_arr[2]), "D_KL": float(pv_arr[3]),
            "HY_id_err": float(pv_arr[4]), "psum_err1": float(pv_arr[5]), "marg_err2": float(pv_arr[6]),
            "R2_per_n": r2, "Rphi_per_n": rp, "ex_per_n": ex,
            "ceil_2D": c2, "ceil_1D": c1, "ceil_h3": ch3,
            "I2_bar": float(pv_arr[13]), "I2_min": float(pv_arr[14]), "I2_max": float(pv_arr[15]),
            "pair_capture_frac": float(pv_arr[16]), "bm_err": float(pv_arr[17]),
            "thm76_2_ok": bool(ok76_2),
        },
    }


def fft_crosscheck_7d(pv: np.ndarray, n: int, s0: float, sh: dict) -> float:
    ph = np.fft.fftn(pv.reshape((7,) * n))
    pw = (ph.real ** 2 + ph.imag ** 2).ravel()
    lam1 = np.array([1.0 + 2.0 * s0 * math.cos(2.0 * math.pi * m / 7.0) for m in range(7)], dtype=np.float64)
    psi1 = np.array([2.0 * s0 * math.cos(2.0 * math.pi * m / 7.0) / lam1[m] for m in range(7)], dtype=np.float64)
    # Vectorized index coordinates via integer division
    idx = np.arange(7 ** n, dtype=np.int32)
    lam_all = np.ones(7 ** n, dtype=np.float64)
    psi_all = np.zeros(7 ** n, dtype=np.float64)
    k3_all = np.zeros(7 ** n, dtype=np.int8)
    n2_all = np.zeros(7 ** n, dtype=np.int8)
    t = idx
    for _ in range(n):
        m = t % 7
        t = t // 7
        lam_all *= lam1[m]
        psi_all += psi1[m]
        k3_all += ((m == 3) | (m == 4)).astype(np.int8)
        n2_all += ((m == 2) | (m == 5)).astype(np.int8)
    mask1 = (k3_all == 1)
    ev = lam_all[mask1] * pw[mask1] / ((7 ** n) * sh["f"])
    e1_ref = float(np.sum(ev))
    m1_ref = float(np.sum(ev * psi_all[mask1]))
    bn2_ref = float(np.sum(np.abs(ev) * n2_all[mask1]) / np.sum(np.abs(ev)))
    return float(max(abs(e1_ref - sh["E1"]), abs(m1_ref - sh["M1"]), abs(bn2_ref - sh["bar_n2"])))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument(
        "--branch",
        choices=["all", "code_I3686", "fluid_S87sq_x_p1", "fluid_S87_x_p2sq", "merge"],
        default="all",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m76b:{args.branch}] AST check: {ast_info}", flush=True)
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    s_down = [0.650, U1_C5, 0.600, 0.5924, 0.580]
    s_up = [0.580, 0.5924, 0.600, U1_C5, 0.650]
    bnames_all = ["code_I3686", "fluid_S87sq_x_p1", "fluid_S87_x_p2sq"]

    if args.branch == "merge":
        branches: dict[str, list[dict]] = {}
        fft_checks: dict[str, float] = {}
        pure_rows: list[dict] = []
        max_elapsed = 0.0
        proj_err = 0.0
        ff3 = 0.0
        for bn in bnames_all:
            sp = tmp_dir / f"m76b_shard_{bn}.json"
            shd = json.loads(sp.read_text(encoding="utf-8"))
            branches[bn] = shd["rows"]
            fft_checks.update(shd["fft_checks"])
            if shd["pure_rows"]:
                pure_rows = shd["pure_rows"]
            max_elapsed = max(max_elapsed, float(shd["elapsed_s"]))
            proj_err = max(proj_err, float(shd["proj_err"]))
            ff3 = max(ff3, float(shd["ff3"]))
        common_s = sorted(s_up)
        code_map = {round(r["s0"], 4): r for r in branches["code_I3686"]}
        f1_map = {round(r["s0"], 4): r for r in branches["fluid_S87sq_x_p1"]}
        f2_map = {round(r["s0"], 4): r for r in branches["fluid_S87_x_p2sq"]}
        cross_table = []
        s_cross_lo, s_cross_hi = None, None
        prev_diff = None; prev_s = None
        for s0 in common_s:
            k = round(s0, 4)
            rc = code_map[k]["rate"]
            rf1 = f1_map[k]["rate"]
            rf2 = f2_map[k]["rate"]
            rf_best = max(rf1, rf2)
            diff = rc - rf_best
            cross_table.append({"s0": s0, "code": rc, "fluid_1": rf1, "fluid_2": rf2, "code_minus_best_fluid": diff})
            if prev_diff is not None and prev_diff <= 0.0 and diff > 0.0:
                s_cross_lo, s_cross_hi = prev_s, s0
            prev_diff = diff; prev_s = s0
        out = {
            "meta": {
                "campaign": "move76-wiles-psi2-shell-drag-galois-coupling-and-c7n7-spinodal",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": max_elapsed,
                "threads": int(os.environ.get("OMP_NUM_THREADS", "1")) * 3,
                "mode": "parallel_3x10",
                "selftest_proj_err": proj_err,
                "selftest_fft_c7n3_err": ff3,
                "fft_crosschecks_7d": fft_checks,
                "s_cross_7_bracket": [s_cross_lo, s_cross_hi],
            },
            "pure_rows": pure_rows,
            "branches": branches,
            "cross_table": cross_table,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m76b:merge] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | s_cross(7) in [{s_cross_lo}, {s_cross_hi}]", flush=True)
        return

    lib = compile_engine(args.branch)
    so_path = lib._so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)

    try:
        # 0. Self-test: Condat simplex proj (standard + shifted large-scale), d7_M3686 0-edge check, C_7^3 end-to-end
        rng = np.random.default_rng(76002)
        yv = np.ascontiguousarray(rng.standard_normal(1000) * 0.5, dtype=np.float64)
        xv = np.zeros(1000, dtype=np.float64)
        lib.m76b_proj_simplex_test(1000, yv.ctypes.data_as(dptr), xv.ctypes.data_as(dptr))
        xref = proj_simplex_sort_ref(yv)
        proj_err = float(np.max(np.abs(xv - xref)))
        assert proj_err < 1e-13 and abs(float(np.sum(xv)) - 1.0) < 1e-13

        yv2 = np.ascontiguousarray(-500.0 + 2.0 * rng.standard_normal(10000), dtype=np.float64)
        xv2 = np.zeros(10000, dtype=np.float64)
        lib.m76b_proj_simplex_test(10000, yv2.ctypes.data_as(dptr), xv2.ctypes.data_as(dptr))
        xref2 = proj_simplex_sort_ref(yv2)
        proj_err2 = float(np.max(np.abs(xv2 - xref2)))
        assert proj_err2 < 1e-12 and abs(float(np.sum(xv2)) - 1.0) < 1e-13
        proj_err = max(proj_err, proj_err2)

        pts7 = load_d7_m3686()
        verify_is_zero_edges_c7(pts7, 7)

        i33 = [tuple(int(x) for x in ln.split()) for ln in (REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt").read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]
        p3 = np.ascontiguousarray(make_indicator(i33, 3), dtype=np.float64)
        of = ctypes.c_double(0.0); obm = ctypes.c_double(0.0); ork = ctypes.c_double(0.0); ors = ctypes.c_double(0.0)
        osp = ctypes.c_int(0); omc = ctypes.c_double(0.0); oit = ctypes.c_int(0)
        lib.m76b_pgbb_c7(3, 0.580, 0, p3.ctypes.data_as(dptr), 10000, 1e-10, ctypes.byref(of), ctypes.byref(obm), ctypes.byref(ork), ctypes.byref(ors), ctypes.byref(osp), ctypes.byref(omc), ctypes.byref(oit))
        aud3 = run_full_audit(lib, p3, 3, 0.580, ork.value <= 1e-8 and ors.value <= 1e-8, 0)
        ff3 = fft_crosscheck_7d(p3, 3, 0.580, aud3["shell"])
        assert ff3 < 1e-11 and aud3["pair"]["thm76_2_ok"] and aud3["hc"]["iso_edge_viol"] == 0 and aud3["hc"]["c1_viol"] == 0 and aud3["hc"]["c2_viol"] == 0
        print(
            f"[m76b:{args.branch}] Self-test PASS: proj_err={proj_err:.2e} d7_M3686=3686/0-edges "
            f"C7_3@0.580 rate={of.value**(-1/3):.6f} rk={ork.value:.2e} fft_err={ff3:.2e}",
            flush=True,
        )
        if args.selftest:
            print(f"[m76b:{args.branch}] --selftest complete!", flush=True)
            return

        # Build exact C_7^1 and C_7^2 fluid factors at s_0 = 0.580
        p1 = np.full(7, 1.0 / 7.0, dtype=np.float64)
        lib.m76b_pgbb_c7(1, 0.580, 0, p1.ctypes.data_as(dptr), 5000, 1e-12, ctypes.byref(of), ctypes.byref(obm), ctypes.byref(ork), ctypes.byref(ors), ctypes.byref(osp), ctypes.byref(omc), ctypes.byref(oit))
        i10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
        p2 = np.ascontiguousarray(make_indicator(i10, 2), dtype=np.float64)
        lib.m76b_pgbb_c7(2, 0.580, 0, p2.ctypes.data_as(dptr), 10000, 1e-12, ctypes.byref(of), ctypes.byref(obm), ctypes.byref(ork), ctypes.byref(ors), ctypes.byref(osp), ctypes.byref(omc), ctypes.byref(oit))

        s87 = build_s87_c7()
        def add_eps(vec: np.ndarray, eps: float) -> np.ndarray:
            v = vec.copy()
            if eps > 0.0:
                zm = v <= 1e-14
                v[zm] = eps * rng.random(int(np.sum(zm)))
            v /= float(np.sum(v))
            return np.ascontiguousarray(v, dtype=np.float64)

        pure_rows = []
        if args.branch in ("all", "code_I3686"):
            p_code0 = make_indicator(pts7, 7)
            for s0 in [0.580, 0.650]:
                aud = run_full_audit(lib, p_code0, 7, s0, False, 1)
                f_val = aud["shell"]["f"]
                pure_rows.append({"label": f"C7_7_I3686_pure_s{s0:.4f}", "s0": s0, "f": f_val, "rate": f_val ** (-1.0 / 7.0), "audit": aud})
                print(
                    f"[76-B PURE] s0={s0:.4f}: rate={f_val**(-1/7):.6f} bm={aud['shell']['bar_mu']:+.5f} "
                    f"E1={aud['shell']['E1']:+.4f} M1={aud['shell']['M1']:+.4f} bn2={aud['shell']['bar_n2']:.3f} pcap={aud['pair']['pair_capture_frac']:.3f}",
                    flush=True,
                )

        all_specs = {
            "code_I3686": (make_indicator(pts7, 7), s_down, 0.0),
            "fluid_S87sq_x_p1": (prod_vec(prod_vec(s87, s87), p1), s_up, 1e-6),
            "fluid_S87_x_p2sq": (prod_vec(s87, prod_vec(p2, p2)), s_up, 1e-6),
        }
        run_names = bnames_all if args.branch == "all" else [args.branch]
        branches: dict[str, list[dict]] = {}
        fft_checks: dict[str, float] = {}
        saved_sparse_code580 = None

        for bname in run_names:
            p_start, s_grid, j_eps = all_specs[bname]
            cur_p = add_eps(p_start, j_eps)
            b_rows = []
            for s0 in s_grid:
                ts = time.perf_counter()
                lib.m76b_pgbb_c7(
                    7, s0, 1, cur_p.ctypes.data_as(dptr), 25000, 1e-8,
                    ctypes.byref(of), ctypes.byref(obm), ctypes.byref(ork), ctypes.byref(ors),
                    ctypes.byref(osp), ctypes.byref(omc), ctypes.byref(oit),
                )
                fv = float(of.value); rk = float(ork.value); rs = float(ors.value)
                strict = bool(rk <= 1e-8 and rs <= 1e-8)
                aud = run_full_audit(lib, cur_p, 7, s0, strict, 1)
                dt = time.perf_counter() - ts
                rec = {
                    "s0": float(s0), "f": fv, "rate": fv ** (-1.0 / 7.0),
                    "bar_mu": float(obm.value), "rel_kkt": rk, "rel_sp": rs,
                    "supp": int(osp.value), "min_curv": float(omc.value), "iters": int(oit.value),
                    "strict_kkt": strict, "elapsed_s": dt, "audit": aud,
                }
                b_rows.append(rec)
                if bname in ("code_I3686", "fluid_S87sq_x_p1") and abs(s0 - 0.580) < 1e-6:
                    fft_checks[f"{bname}_s0.5800"] = fft_crosscheck_7d(cur_p, 7, s0, aud["shell"])
                    print(f"[76-B FFT] {bname}@0.580 np.fft.fftn max_diff={fft_checks[f'{bname}_s0.5800']:.2e}", flush=True)
                if bname == "code_I3686" and abs(s0 - 0.580) < 1e-6 and int(osp.value) <= 30000:
                    nz = np.nonzero(cur_p > 1e-13)[0]
                    saved_sparse_code580 = {
                        "q": 7, "n": 7, "N": int(7 ** 7), "s0": float(s0),
                        "idx": [int(i) for i in nz], "val": [float(cur_p[i]) for i in nz],
                    }
                sh = aud["shell"]; pm = aud["pair"]; hc = aud["hc"]
                print(
                    f"[76-B] {bname:18s} s0={s0:.4f}: rate={rec['rate']:.6f} bm={rec['bar_mu']:.5f} "
                    f"rk={rk:.2e} rs={rs:.2e} it={rec['iters']:5d} supp={rec['supp']:6d} iso={hc['iso_cnt']:4d} "
                    f"E1={sh['E1']:+.4f} M1={sh['M1']:+.4f} bn2={sh['bar_n2']:.3f} dM2={sh['dM_psi2']:.4f} "
                    f"rp={pm['Rphi_per_n']:.4f} ex={pm['ex_per_n']:.4f} c2={pm['ceil_2D']:.4f} pcap={pm['pair_capture_frac']:.3f} ({dt:.1f}s)",
                    flush=True,
                )
            branches[bname] = b_rows

        if saved_sparse_code580 is not None:
            WIT_DIR.mkdir(parents=True, exist_ok=True)
            wpath = WIT_DIR / "c7n7_code_I3686_s0580.json"
            wpath.write_text(json.dumps(saved_sparse_code580), encoding="utf-8")
            print(f"[m76b:{args.branch}] Saved sparse witness {wpath.name} ({wpath.stat().st_size} B, nnz={len(saved_sparse_code580['idx'])})", flush=True)

        if args.branch != "all":
            sp = tmp_dir / f"m76b_shard_{args.branch}.json"
            sp.write_text(json.dumps({
                "branch": args.branch, "rows": branches[args.branch],
                "pure_rows": pure_rows, "fft_checks": fft_checks,
                "elapsed_s": time.perf_counter() - t0, "proj_err": proj_err, "ff3": ff3,
            }), encoding="utf-8")
            print(f"[m76b:{args.branch}] Wrote shard {sp.name} in {time.perf_counter()-t0:.1f}s", flush=True)
            return

        common_s = sorted(s_up)
        code_map = {round(r["s0"], 4): r for r in branches["code_I3686"]}
        f1_map = {round(r["s0"], 4): r for r in branches["fluid_S87sq_x_p1"]}
        f2_map = {round(r["s0"], 4): r for r in branches["fluid_S87_x_p2sq"]}
        cross_table = []
        s_cross_lo, s_cross_hi = None, None
        prev_diff = None; prev_s = None
        for s0 in common_s:
            k = round(s0, 4)
            rc = code_map[k]["rate"]; rf1 = f1_map[k]["rate"]; rf2 = f2_map[k]["rate"]
            rf_best = max(rf1, rf2); diff = rc - rf_best
            cross_table.append({"s0": s0, "code": rc, "fluid_1": rf1, "fluid_2": rf2, "code_minus_best_fluid": diff})
            if prev_diff is not None and prev_diff <= 0.0 and diff > 0.0:
                s_cross_lo, s_cross_hi = prev_s, s0
            prev_diff = diff; prev_s = s0

        out = {
            "meta": {
                "campaign": "move76-wiles-psi2-shell-drag-galois-coupling-and-c7n7-spinodal",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
                "selftest_proj_err": proj_err,
                "selftest_fft_c7n3_err": ff3,
                "fft_crosschecks_7d": fft_checks,
                "s_cross_7_bracket": [s_cross_lo, s_cross_hi],
            },
            "pure_rows": pure_rows,
            "branches": branches,
            "cross_table": cross_table,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m76b] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | s_cross(7) in [{s_cross_lo}, {s_cross_hi}] | {time.perf_counter()-t0:.1f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
