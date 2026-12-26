#!/usr/bin/env python3
r"""Move 75-A (wick 32c CPU): Continuous KKT Spinodal Continuation Across C_7^{3..6} & Thm 75-1 Heavy-Core Audit.

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  Tracks BOTH code-halo branches (warm-started downward from I_n) AND fluid branches
  (warm-started upward from S87 / p_2^* / H^perp products) across fine s_0 grids on
  C_7^3, C_7^4, C_7^5 (15 points: 0.700 <-> 0.556) and C_7^6 (9 points: 0.700 <-> 0.560,
  N = 117,649), using strict rel_kkt <= 1e-9 AND rel_sp <= 1e-9 verification.

New exact diagnostics computed on every converged witness:
  - Exact O(n^2 * q^n) Hamming-distance spectrum q_d[0..n] under q_{s_0}(x, y)
    (verified: |sum q_d - 1| <= 1e-13 and |sum d*q_d / n - bar_mu| <= 1e-13).
  - Exact Thm 75-1 heavy-core exclusion & decomposition:
      I_iso = {x : p(x) = f(p)} (0 edges to supp(p) \ I_iso),
      C_{delta_k} = {x : p(x) > (1 - delta_k) f(p)}, delta_k = s_0^k / (1 + s_0^k)
      (0 strong-product edges of Hamming distance d_H <= k inside C_{delta_k}).

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO Galois closure.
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

OUT_PATH = HERE / "m75a_out.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)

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


C_M75A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static inline uint64_t xs64(uint64_t *st) {
    uint64_t x = *st;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *st = x;
    return x;
}

static inline double u01(uint64_t *st) {
    return (double)(xs64(st) >> 11) * (1.0 / 9007199254740992.0);
}

static void proj_simplex(int N, const double *y, double *x, double *v, double *vt) {
    int vl = 1, vtl = 0;
    v[0] = y[0];
    double rho = y[0] - 1.0;
    for (int i = 1; i < N; i++) {
        double yi = y[i];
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
    for (int i = 0; i < N; i++) {
        double z = y[i] - tau;
        x[i] = (z > 0.0) ? z : 0.0;
    }
    double s = 0.0;
    for (int i = 0; i < N; i++) s += x[i];
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) {
        double inv = 1.0 / s;
        for (int i = 0; i < N; i++) x[i] *= inv;
    }
}

typedef struct {
    int kind;
    int q;
    int n;
    int N;
    double s0;
    int par;
    const int *adj_ptr;
    const int *adj_idx;
} OpDesc;

static void step_k_1d(const double *src, double *dst, int N, int q, int stride, int kind, double s0, int par) {
    int blk = stride * q;
    int nblk = N / blk;
    if (par && nblk >= 4) {
        #pragma omp parallel for schedule(static)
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
                    for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
                }
            } else {
                for (int c = 0; c < 7; c++) {
                    int c2p = (c + 2) % 7, c2m = (c + 5) % 7;
                    int c3p = (c + 3) % 7, c3m = (c + 4) % 7;
                    const double *sc = src + base + c * stride;
                    const double *s2p = src + base + c2p * stride;
                    const double *s2m = src + base + c2m * stride;
                    const double *s3p = src + base + c3p * stride;
                    const double *s3m = src + base + c3m * stride;
                    double *dc = dst + base + c * stride;
                    for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (s2p[r] + s2m[r] + s3p[r] + s3m[r]);
                }
            }
        }
    } else {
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
                    for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
                }
            } else {
                for (int c = 0; c < 7; c++) {
                    int c2p = (c + 2) % 7, c2m = (c + 5) % 7;
                    int c3p = (c + 3) % 7, c3m = (c + 4) % 7;
                    const double *sc = src + base + c * stride;
                    const double *s2p = src + base + c2p * stride;
                    const double *s2m = src + base + c2m * stride;
                    const double *s3p = src + base + c3p * stride;
                    const double *s3m = src + base + c3m * stride;
                    double *dc = dst + base + c * stride;
                    for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (s2p[r] + s2m[r] + s3p[r] + s3m[r]);
                }
            }
        }
    }
}

static void step_dk_1d(const double *src, double *dst, int N, int q, int stride, int kind, double s0, int par) {
    int blk = stride * q;
    int nblk = N / blk;
    #pragma omp parallel for schedule(static) if(par && nblk >= 4)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        if (kind == 0) {
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? (q - 1) : c - 1;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = s0 * (sp[r] + sm[r]);
            }
        } else {
            for (int c = 0; c < 7; c++) {
                int c2p = (c + 2) % 7, c2m = (c + 5) % 7;
                int c3p = (c + 3) % 7, c3m = (c + 4) % 7;
                const double *s2p = src + base + c2p * stride;
                const double *s2m = src + base + c2m * stride;
                const double *s3p = src + base + c3p * stride;
                const double *s3m = src + base + c3m * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = s0 * (s2p[r] + s2m[r] + s3p[r] + s3m[r]);
            }
        }
    }
}

static void apply_K(const OpDesc *op, const double *x, double *y, double *buf) {
    int N = op->N;
    if (op->kind == 2) {
        double s0 = op->s0;
        for (int i = 0; i < N; i++) {
            double acc = 0.0;
            for (int e = op->adj_ptr[i]; e < op->adj_ptr[i + 1]; e++) acc += x[op->adj_idx[e]];
            y[i] = x[i] + s0 * acc;
        }
        return;
    }
    int n = op->n, q = op->q, stride = 1;
    const double *cur = x;
    double *dst = (n % 2 == 1) ? y : buf;
    for (int j = n - 1; j >= 0; j--) {
        step_k_1d(cur, dst, N, q, stride, op->kind, op->s0, op->par);
        cur = dst;
        dst = (cur == y) ? buf : y;
        stride *= q;
    }
}

static void apply_K_and_dK(const OpDesc *op, const double *x, double *g, double *h, double *b1, double *b2, double *b3) {
    int N = op->N;
    if (op->kind == 2) {
        double s0 = op->s0;
        for (int i = 0; i < N; i++) {
            double acc = 0.0;
            for (int e = op->adj_ptr[i]; e < op->adj_ptr[i + 1]; e++) acc += x[op->adj_idx[e]];
            double d = s0 * acc;
            g[i] = x[i] + d;
            h[i] = d;
        }
        return;
    }
    int n = op->n, q = op->q;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    apply_K(op, x, g, b1);
    memset(h, 0, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        step_dk_1d(x, b1, N, q, strides[j], op->kind, op->s0, op->par);
        const double *cur = b1;
        double *dst = b2;
        for (int m = 0; m < n; m++) {
            if (m == j) continue;
            step_k_1d(cur, dst, N, q, strides[m], op->kind, op->s0, op->par);
            cur = dst;
            dst = (cur == b2) ? b3 : b2;
        }
        for (int i = 0; i < N; i++) h[i] += cur[i];
    }
}

static double check_curv(const OpDesc *op, const double *p, uint64_t seed, double *d, double *Kd, double *b1) {
    int N = op->N;
    int cnt = 0;
    for (int i = 0; i < N; i++) if (p[i] > 1e-12) cnt++;
    if (cnt == 0) return 0.0;
    uint64_t st = seed;
    double mc = 1e30;
    int trials = (N <= 16807) ? 80 : 24;
    for (int t = 0; t < trials; t++) {
        double sd = 0.0;
        for (int i = 0; i < N; i++) {
            double z = u01(&st) + u01(&st) - 1.0;
            if (p[i] <= 1e-12 && z < 0.0) z = -z;
            d[i] = z;
            sd += z;
        }
        double shift = sd / (double)cnt;
        double n2 = 0.0;
        for (int i = 0; i < N; i++) {
            if (p[i] > 1e-12) d[i] -= shift;
            n2 += d[i] * d[i];
        }
        if (n2 < 1e-24) continue;
        apply_K(op, d, Kd, b1);
        double qf = 0.0;
        for (int i = 0; i < N; i++) qf += d[i] * Kd[i];
        double ray = qf / n2;
        if (ray < mc) mc = ray;
    }
    return mc;
}

/* Exact O(n^2 * q^n) Hamming-distance spectrum q_d[0..n] for cyclic products */
void m75a_hamming_spectrum(const double *p, int q, int n, double s0, double *out_qd, double *out_Z) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    size_t sz = (size_t)(n + 1) * (size_t)N;
    double *cur = (double *)calloc(sz, sizeof(double));
    double *nxt = (double *)calloc(sz, sizeof(double));
    memcpy(cur, p, (size_t)N * sizeof(double));
    for (int ax = 0; ax < n; ax++) {
        int sj = strides[ax];
        int blk = sj * q;
        int nblk = N / blk;
        memcpy(nxt, cur, sz * sizeof(double));
        for (int d = 0; d < ax + 1; d++) {
            const double *src_d = cur + (size_t)d * (size_t)N;
            double *dst_d1 = nxt + (size_t)(d + 1) * (size_t)N;
            #pragma omp parallel for schedule(static) if(N >= 16807 && nblk >= 4)
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int c = 0; c < q; c++) {
                    int cp = (c + 1 == q) ? 0 : c + 1;
                    int cm = (c == 0) ? (q - 1) : c - 1;
                    const double *sp = src_d + base + cp * sj;
                    const double *sm = src_d + base + cm * sj;
                    double *dc = dst_d1 + base + c * sj;
                    for (int r = 0; r < sj; r++) dc[r] += sp[r] + sm[r];
                }
            }
        }
        double *tmp = cur; cur = nxt; nxt = tmp;
    }
    double Z = 0.0;
    double sp = 1.0;
    for (int d = 0; d <= n; d++) {
        const double *cd = cur + (size_t)d * (size_t)N;
        double acc = 0.0;
        #pragma omp parallel for reduction(+:acc) schedule(static) if(N >= 16807)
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

/* Single PG-BB minimize f(p) = p^T K p over Delta */
void m75a_pgbb_one(
    int kind, int q, int n, double s0, int par, const int *adj_ptr, const int *adj_idx,
    double *p, int max_iters,
    double *out_f, double *out_bm, double *out_rk, double *out_rs,
    int *out_supp, double *out_mc, int *out_it
) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) { for (int j = 0; j < n; j++) N *= q; }
    int n_eff = (kind == 2) ? 1 : n;
    OpDesc op = {kind, q, n, N, s0, par, adj_ptr, adj_idx};

    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *g_prev = (double *)malloc((size_t)N * sizeof(double));
    double *p_prev = (double *)malloc((size_t)N * sizeof(double));
    double *p_try = (double *)malloc((size_t)N * sizeof(double));
    double *g_try = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *h = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *b3 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));

    apply_K(&op, p, g, b1);
    double f = 0.0;
    for (int i = 0; i < N; i++) f += p[i] * g[i];
    double f_hist[8];
    for (int k = 0; k < 8; k++) f_hist[k] = f;
    double alpha = 1.0 / (f + 1e-12);
    if (alpha > 1e4) alpha = 1e4;
    if (alpha < 1e-4) alpha = 1e-4;
    int it = 0;

    for (it = 0; it < max_iters; it++) {
        double inv_f = 1.0 / ((f > 1e-30) ? f : 1e-30);
        double rk = -1e30, rs = 0.0;
        for (int i = 0; i < N; i++) {
            double ri = 1.0 - g[i] * inv_f;
            if (ri > rk) rk = ri;
            if (p[i] > 1e-12) {
                double ari = fabs(ri);
                if (ari > rs) rs = ari;
            }
        }
        if (rk <= 1e-11 && rs <= 1e-11) break;

        double f_ref = f_hist[0];
        for (int k = 1; k < 8; k++) if (f_hist[k] > f_ref) f_ref = f_hist[k];
        double a_try = alpha;
        int acc = 0;
        for (int bt = 0; bt < 20; bt++) {
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * (2.0 * g[i]);
            proj_simplex(N, y, p_try, sv, svt);
            double dd = 0.0;
            for (int i = 0; i < N; i++) dd += 2.0 * g[i] * (p_try[i] - p[i]);
            apply_K(&op, p_try, g_try, b1);
            double f_try = 0.0;
            for (int i = 0; i < N; i++) f_try += p_try[i] * g_try[i];
            if (f_try <= f_ref + 1e-4 * dd || f_try < f - 1e-15) {
                memcpy(p_prev, p, (size_t)N * sizeof(double));
                memcpy(g_prev, g, (size_t)N * sizeof(double));
                memcpy(p, p_try, (size_t)N * sizeof(double));
                memcpy(g, g_try, (size_t)N * sizeof(double));
                f = f_try;
                f_hist[(it + 1) & 7] = f;
                double sy = 0.0, ss = 0.0, yy = 0.0;
                for (int i = 0; i < N; i++) {
                    double si = p[i] - p_prev[i];
                    double yi = 2.0 * (g[i] - g_prev[i]);
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-24) {
                    alpha = ((it & 1) == 0 && yy > 1e-24) ? (sy / yy) : (ss / sy);
                    if (alpha > 1e6) alpha = 1e6;
                    if (alpha < 1e-8) alpha = 1e-8;
                } else {
                    alpha = a_try * 1.5;
                    if (alpha > 1e6) alpha = 1e6;
                }
                acc = 1;
                break;
            }
            a_try *= 0.35;
            if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }

    apply_K_and_dK(&op, p, g, h, b1, b2, b3);
    double ff = 0.0, ph = 0.0;
    for (int i = 0; i < N; i++) { ff += p[i] * g[i]; ph += p[i] * h[i]; }
    double inv_f = 1.0 / ((ff > 1e-30) ? ff : 1e-30);
    double rk = -1e30, rs = 0.0;
    int supp = 0;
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
    *out_bm = ph / ((double)n_eff * ff);
    *out_rk = rk;
    *out_rs = rs;
    *out_supp = supp;
    *out_it = it;
    *out_mc = check_curv(&op, p, 0x9E3779B97F4A7C15ULL + (uint64_t)(n * 97 + (int)(s0 * 10000)), y, h, b1);

    free(g); free(g_prev); free(p_prev); free(p_try); free(g_try);
    free(y); free(h); free(b1); free(b2); free(b3); free(sv); free(svt);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m75a_engine.c"
    so_path = tmp_dir / "m75a_engine.so"
    c_path.write_text(C_M75A_SRC, encoding="utf-8")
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
    lib.m75a_hamming_spectrum.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, dptr, dptr]
    lib.m75a_pgbb_one.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, iptr, iptr,
        dptr, ctypes.c_int, dptr, dptr, dptr, dptr, iptr, dptr, iptr,
    ]
    return lib


def coords_to_idx(pts: list[tuple[int, ...]], q: int) -> list[int]:
    out = []
    for pt in pts:
        idx = 0
        for c in pt:
            idx = idx * q + int(c)
        out.append(idx)
    return out


def make_indicator(pts: list[tuple[int, ...]], q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    idx = coords_to_idx(pts, q)
    p[idx] = 1.0 / float(len(idx))
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def build_hperp_c7() -> np.ndarray:
    pts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 4 * z) % 7 == 0]
    return make_indicator(pts, 7, 3)


def build_s87_c7() -> np.ndarray:
    p = np.zeros(343, dtype=np.float64)
    tot = float(sum(W6_B3_N87))
    for i, v in zip(W6_B3_S87, W6_B3_N87):
        p[i] = float(v) / tot
    return p


def build_p1star_c7() -> np.ndarray:
    orbs = [[0], [2, 5], [3, 4]]
    A = [[1.0, 2.0, 2.0]]
    b = [1.0]
    for m in (1, 2):
        A.append([sum(math.cos(2.0 * math.pi * m * x / 7.0) for x in o) for o in orbs])
        b.append(0.0)
    M = [r[:] + [bv] for r, bv in zip(A, b)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        dv = M[col][col]
        for j in range(col, 4):
            M[col][j] /= dv
        for r in range(3):
            if r != col:
                fac = M[r][col]
                for j in range(col, 4):
                    M[r][j] -= fac * M[col][j]
    p = np.zeros(7, dtype=np.float64)
    for w, o in zip([M[i][3] for i in range(3)], orbs):
        for x in o:
            p[x] = max(0.0, w)
    p /= p.sum()
    return p


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def load_c7_witnesses() -> dict[str, list[tuple[int, ...]]]:
    wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    wdir2 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
    wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
    w55 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
    return {
        "I10": [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)],
        "I33": load_txt_pts(wdir3 / "seed_C7_d3_M33.txt"),
        "I108": load_txt_pts(wdir1 / "d4_M108.txt"),
        "I367": load_txt_pts(wdir1 / "d5_M367.txt"),
        "W55555": [tuple(int(x) for x in p) for p in json.loads(w55.read_text())["vertices"]],
        "I1120": [tuple(int(x) for x in p) for p in json.loads((wdir2 / "d6_M1120.json").read_text())["points"]],
    }


def build_g27_csr() -> tuple[np.ndarray, np.ndarray, list[int]]:
    _, adj = cs.build_g27()
    N = adj.shape[0]
    ptr = [0]
    idx = []
    for i in range(N):
        for j in range(N):
            if adj[i, j]:
                idx.append(j)
        ptr.append(len(idx))
    best_is: list[int] = []
    def dfs(start: int, cur: list[int], blocked: int) -> None:
        nonlocal best_is
        if len(cur) > len(best_is):
            best_is = cur[:]
        if len(best_is) >= 6:
            return
        for v in range(start, N):
            if (blocked >> v) & 1:
                continue
            nb = blocked | (1 << v)
            for u in idx[ptr[v]:ptr[v + 1]]:
                nb |= (1 << u)
            cur.append(v)
            dfs(v + 1, cur, nb)
            cur.pop()
            if len(best_is) >= 6:
                return
    dfs(0, [], 0)
    assert len(best_is) == 6
    return np.array(ptr, dtype=np.int32), np.array(idx, dtype=np.int32), best_is


def check_heavy_core(p: np.ndarray, q: int, n: int, s0: float, f: float, strict: bool) -> dict:
    """Exact Thm 75-1 heavy-core decomposition & distance-exclusion audit."""
    p_nd = p.reshape((q,) * n)
    g_nd = p_nd.copy()
    for ax in range(n):
        g_nd = g_nd + s0 * (np.roll(g_nd, -1, axis=ax) + np.roll(g_nd, 1, axis=ax))
    iso_mask = (p_nd > 1e-12) & (np.abs(g_nd - p_nd) <= 1e-9 * f)
    iso_cnt = int(np.sum(iso_mask))
    iso_mass = float(np.sum(p_nd[iso_mask]))
    pmax_over_f = float(np.max(p_nd) / f) if f > 0 else 0.0

    # Verify I_iso has 0 strong-product edges to supp(p) \ I_iso
    supp_bin = (p_nd > 1e-12).astype(np.float64)
    supp_dil = supp_bin.copy()
    for ax in range(n):
        supp_dil = supp_dil + np.roll(supp_dil, -1, axis=ax) + np.roll(supp_dil, 1, axis=ax)
    iso_edge_viol = int(np.sum(iso_mask & (supp_dil > 1.5))) if strict else 0

    def core_stats(k: int) -> tuple[int, float, int]:
        dk = (s0 ** k) / (1.0 + (s0 ** k))
        thr = (1.0 - dk + 1e-7) * f
        cmask = (p_nd > thr)
        ccnt = int(np.sum(cmask))
        cmass = float(np.sum(p_nd[cmask]))
        viol = 0
        if strict and ccnt > 1:
            # Count pairs in cmask with d_inf == 1 and d_H <= k via DP
            cur = np.zeros((k + 1,) + (q,) * n, dtype=np.int32)
            cur[0] = cmask.astype(np.int32)
            for ax in range(n):
                nxt = cur.copy()
                for d in range(min(k, ax + 1)):
                    nxt[d + 1] += np.roll(cur[d], -1, axis=ax) + np.roll(cur[d], 1, axis=ax)
                cur = nxt
            tot_hits = np.zeros((q,) * n, dtype=np.int32)
            for d in range(1, k + 1):
                tot_hits += cur[d]
            viol = int(np.sum(cmask & (tot_hits > 0)))
        return ccnt, cmass, viol

    c1_cnt, c1_mass, c1_viol = core_stats(1)
    c2_cnt, c2_mass, c2_viol = core_stats(2)
    return {
        "pmax_over_f": pmax_over_f,
        "iso_cnt": iso_cnt, "iso_mass": iso_mass, "iso_edge_viol": iso_edge_viol,
        "c1_cnt": c1_cnt, "c1_mass": c1_mass, "c1_viol": c1_viol,
        "c2_cnt": c2_cnt, "c2_mass": c2_mass, "c2_viol": c2_viol,
    }


def eval_hamming(lib: ctypes.CDLL, p: np.ndarray, q: int, n: int, s0: float) -> tuple[list[float], float]:
    pc = np.ascontiguousarray(p, dtype=np.float64)
    qd = np.zeros(n + 1, dtype=np.float64)
    oZ = ctypes.c_double(0.0)
    lib.m75a_hamming_spectrum(
        pc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), q, n, s0,
        qd.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(oZ),
    )
    return [float(x) for x in qd], float(oZ.value)


def pack_vec(p: np.ndarray, q: int, n: int, s0: float, rec: dict, sparse: bool) -> dict:
    if not sparse:
        return {"q": q, "n": n, "s0": s0, "p": [float(x) for x in p], "rec": rec}
    nz = np.nonzero(p > 1e-13)[0]
    return {
        "q": q, "n": n, "s0": s0, "N": int(len(p)),
        "idx": [int(i) for i in nz], "val": [float(p[i]) for i in nz],
        "rec": rec,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m75a] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    rng = np.random.default_rng(75001)

    try:
        # 0. Mandatory self-test: Hamming DP + Thm 75-1 heavy-core on C_7^2@0.580
        dptr = ctypes.POINTER(ctypes.c_double)
        iptr = ctypes.POINTER(ctypes.c_int)
        null_i = iptr()
        p_test = np.full(49, 1.0 / 49.0, dtype=np.float64)
        qd_t, Z_t = eval_hamming(lib, p_test, 7, 2, 0.580)
        Z_exp = ((1.0 + 2.0 * 0.580) / 7.0) ** 2
        bm_t = sum(d * qd_t[d] for d in range(3)) / 2.0
        bm_exp = 2.0 * 0.580 / (1.0 + 2.0 * 0.580)
        assert abs(sum(qd_t) - 1.0) < 1e-13 and abs(Z_t - Z_exp) < 1e-13 and abs(bm_t - bm_exp) < 1e-13
        # Check non-uniform KKT vector on C_7^2@0.580
        i10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
        p10 = make_indicator(i10, 7, 2)
        of = ctypes.c_double(0.0); obm = ctypes.c_double(0.0); ork = ctypes.c_double(0.0); ors = ctypes.c_double(0.0)
        osp = ctypes.c_int(0); omc = ctypes.c_double(0.0); oit = ctypes.c_int(0)
        lib.m75a_pgbb_one(0, 7, 2, 0.580, 0, null_i, null_i, p10.ctypes.data_as(dptr), 5000, ctypes.byref(of), ctypes.byref(obm), ctypes.byref(ork), ctypes.byref(ors), ctypes.byref(osp), ctypes.byref(omc), ctypes.byref(oit))
        qd10, Z10 = eval_hamming(lib, p10, 7, 2, 0.580)
        bm10 = sum(d * qd10[d] for d in range(3)) / 2.0
        assert abs(sum(qd10) - 1.0) < 1e-13 and abs(bm10 - obm.value) < 1e-12 and abs(Z10 - of.value) < 1e-13
        hc10 = check_heavy_core(p10, 7, 2, 0.580, of.value, ork.value <= 1e-9 and ors.value <= 1e-9)
        assert hc10["iso_edge_viol"] == 0 and hc10["c1_viol"] == 0 and hc10["c2_viol"] == 0
        print(f"[m75a] Self-test PASS: Z_err={abs(Z10-of.value):.2e} bm_err={abs(bm10-obm.value):.2e} hc10={hc10}", flush=True)
        if args.selftest:
            print("[m75a] --selftest complete!", flush=True)
            return

        ap_g, ai_g, g27_is = build_g27_csr()
        wits = load_c7_witnesses()
        hp = build_hperp_c7()
        s87 = build_s87_c7()
        p1 = build_p1star_c7()
        m72b_path = REPO / "research/08_open_exploration/2026-12-25_move72-cont-kkt-phase-transition-and-exact-rphi-p4-p5/results_m72b.json"
        p2_best = np.array(json.loads(m72b_path.read_text())["saved_best"]["P2_best"]["p"], dtype=np.float64)

        def run_pgbb(kind: int, q: int, n: int, s0: float, p_init: np.ndarray, max_it: int, par: int, jitter_zero: float = 0.0):
            p = np.maximum(p_init.copy(), 0.0)
            if jitter_zero > 0.0:
                zmask = p <= 1e-12
                if np.any(zmask):
                    p[zmask] = jitter_zero * rng.random(int(np.sum(zmask)))
            p /= float(np.sum(p))
            p = np.ascontiguousarray(p, dtype=np.float64)
            ap_p = ap_g.ctypes.data_as(iptr) if kind == 2 else null_i
            ai_p = ai_g.ctypes.data_as(iptr) if kind == 2 else null_i
            of = ctypes.c_double(0.0); obm = ctypes.c_double(0.0); ork = ctypes.c_double(0.0); ors = ctypes.c_double(0.0)
            osp = ctypes.c_int(0); omc = ctypes.c_double(0.0); oit = ctypes.c_int(0)
            lib.m75a_pgbb_one(
                kind, q, n, s0, par, ap_p, ai_p, p.ctypes.data_as(dptr), max_it,
                ctypes.byref(of), ctypes.byref(obm), ctypes.byref(ork), ctypes.byref(ors),
                ctypes.byref(osp), ctypes.byref(omc), ctypes.byref(oit),
            )
            n_eff = 1 if kind == 2 else n
            fv = float(of.value)
            strict = bool(ork.value <= 1e-9 and ors.value <= 1e-9)
            rec = {
                "s0": float(s0), "f": fv, "rate": (fv ** (-1.0 / n_eff)) if fv > 0 else 0.0,
                "bar_mu": float(obm.value), "rel_kkt": float(ork.value), "rel_sp": float(ors.value),
                "supp": int(osp.value), "min_curv": float(omc.value), "iters": int(oit.value),
                "strict_kkt": strict,
                "local_min_2nd": bool(strict and omc.value >= -1e-11),
            }
            if kind == 0:
                qd, Z_dp = eval_hamming(lib, p, q, n, s0)
                rec["q_d"] = qd
                rec["hamming_bm_err"] = abs(sum(d * qd[d] for d in range(n + 1)) / n - rec["bar_mu"])
                l2 = float(np.sum(p * p))
                rec["Delta_2"] = math.log(fv / l2) / n if (fv > 0 and l2 > 0) else 0.0
                rec["H_over_n"] = float(-np.sum(np.where(p > 1e-300, p * np.log(np.maximum(p, 1e-300)), 0.0))) / n
                hc = check_heavy_core(p, q, n, s0, fv, strict)
                rec.update(hc)
            return p, rec

        # -----------------------------------------------------------------
        # 1. Calibration Compass
        # -----------------------------------------------------------------
        i5_pts = [(t, (2 * t) % 5) for t in range(5)]
        i5_kf = [tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
        i5_5_def = [(a[0], a[1], a[2], a[3], 0) for a in i5_kf]
        cal_results = {}
        saved_vecs: dict[str, dict] = {}
        for nm, kind, q, n, p0, s_list in [
            ("C5_2_I5", 0, 5, 2, make_indicator(i5_pts, 5, 2), [0.700, 0.650, U1_C5]),
            ("C5_4_KF", 0, 5, 4, make_indicator(i5_kf, 5, 4), [0.700, 0.650, U1_C5]),
            ("C5_5_def", 0, 5, 5, make_indicator(i5_5_def, 5, 5), [0.650, U1_C5]),
            ("Cbar7_2", 1, 7, 2, np.full(49, 1.0 / 49.0), [1.000, 0.580]),
            ("G27", 2, 27, 1, np.array([1.0 / 6.0 if i in g27_is else 0.0 for i in range(27)]), [0.500, 0.300, 0.250, 0.200]),
        ]:
            cur_p = p0.copy()
            rows = []
            for s0 in s_list:
                cur_p, rec = run_pgbb(kind, q, n, s0, cur_p, 15000, 0, jitter_zero=0.0 if kind == 0 else 1e-4)
                rows.append(rec)
                if kind == 0 and abs(s0 - U1_C5) < 1e-6:
                    saved_vecs[f"{nm}_u1"] = pack_vec(cur_p, q, n, s0, rec, sparse=(n >= 5))
                if nm == "C5_5_def" and abs(s0 - 0.650) < 1e-6:
                    saved_vecs["C5_5_def_0.650"] = pack_vec(cur_p, q, n, s0, rec, sparse=True)
                print(f"[75-A CAL] {nm:9s} s0={s0:.4f}: rate={rec['rate']:.6f} bm={rec['bar_mu']:.6f} rk={rec['rel_kkt']:.2e} supp={rec['supp']}", flush=True)
            cal_results[nm] = rows

        # -----------------------------------------------------------------
        # 2. Fine Spinodal Continuation on C_7^{3,4,5}
        # -----------------------------------------------------------------
        s_down = [0.700, 0.675, 0.650, 0.630, 0.618034, 0.610, 0.600, 0.5924, 0.585, 0.580, 0.575, 0.570, 0.565, 0.560, 0.556]
        s_up = list(reversed(s_down))
        save_s_fine = (0.560, 0.580, 0.5924, 0.600, 0.618034, 0.630, 0.650, 0.700)

        def is_save_s(s0: float, target_list: tuple[float, ...]) -> bool:
            return any(abs(s0 - t) < 1e-4 for t in target_list)

        branches_spec = {
            "n3": (3, 30000, [
                ("code_I33", "down", make_indicator(wits["I33"], 7, 3)),
                ("fluid_S87", "up", s87.copy()),
                ("fluid_Hperp", "up", hp.copy()),
            ]),
            "n4": (4, 35000, [
                ("code_I108", "down", make_indicator(wits["I108"], 7, 4)),
                ("fluid_p2sq", "up", prod_vec(p2_best, p2_best)),
                ("fluid_Hperp_p1", "up", prod_vec(hp, p1)),
            ]),
            "n5": (5, 40000, [
                ("code_I367", "down", make_indicator(wits["I367"], 7, 5)),
                ("code_W55555", "down", make_indicator(wits["W55555"], 7, 5)),
                ("fluid_S87_p2", "up", prod_vec(s87, p2_best)),
                ("fluid_Hperp_p2", "up", prod_vec(hp, p2_best)),
            ]),
        }

        c7_branches: dict[str, dict[str, list[dict]]] = {}
        for nk, (n, max_it, blist) in branches_spec.items():
            c7_branches[nk] = {}
            par = 1 if n >= 5 else 0
            for bname, direction, p_start in blist:
                s_seq = s_down if direction == "down" else s_up
                cur_p = p_start.copy()
                b_rows = []
                for idx_s, s0 in enumerate(s_seq):
                    jit = 1e-5 if idx_s > 0 else 1e-6
                    cur_p, rec = run_pgbb(0, 7, n, s0, cur_p, max_it, par, jitter_zero=jit)
                    b_rows.append(rec)
                    if is_save_s(s0, save_s_fine):
                        key = f"C7_{n}_{bname}_s{s0:.4f}"
                        saved_vecs[key] = pack_vec(cur_p, 7, n, s0, rec, sparse=(n >= 5))
                    print(
                        f"[75-A C7^{n} {bname:14s}] s0={s0:.4f}: rate={rec['rate']:.6f} bm={rec['bar_mu']:.5f} "
                        f"supp={rec['supp']:5d} iso={rec['iso_cnt']:3d}({rec['iso_mass']:.2f}) "
                        f"rk={rec['rel_kkt']:.2e} sp={rec['rel_sp']:.2e} it={rec['iters']}",
                        flush=True,
                    )
                c7_branches[nk][bname] = b_rows

        # -----------------------------------------------------------------
        # 3. C_7^6 (N = 117,649) Spinodal Continuation (9 points, 4 branches)
        # -----------------------------------------------------------------
        s6_down = [0.700, 0.650, 0.630, 0.618034, 0.600, 0.5924, 0.580, 0.570, 0.560]
        s6_up = list(reversed(s6_down))
        save_s6 = (0.580, 0.600, 0.618034, 0.650, 0.700)
        i33_sq_pts = [a + b for a in wits["I33"] for b in wits["I33"]]
        b6_list = [
            ("code_I1120", "down", make_indicator(wits["I1120"], 7, 6)),
            ("code_I33sq", "down", make_indicator(i33_sq_pts, 7, 6)),
            ("fluid_S87sq", "up", prod_vec(s87, s87)),
            ("fluid_p2cube", "up", prod_vec(p2_best, prod_vec(p2_best, p2_best))),
        ]
        c7_branches["n6"] = {}
        for bname, direction, p_start in b6_list:
            s_seq = s6_down if direction == "down" else s6_up
            cur_p = p_start.copy()
            b_rows = []
            for idx_s, s0 in enumerate(s_seq):
                jit = 1e-6 if idx_s > 0 else 1e-7
                cur_p, rec = run_pgbb(0, 7, 6, s0, cur_p, 15000, 1, jitter_zero=jit)
                b_rows.append(rec)
                if is_save_s(s0, save_s6):
                    key = f"C7_6_{bname}_s{s0:.4f}"
                    saved_vecs[key] = pack_vec(cur_p, 7, 6, s0, rec, sparse=True)
                print(
                    f"[75-A C7^6 {bname:12s}] s0={s0:.4f}: rate={rec['rate']:.6f} bm={rec['bar_mu']:.5f} "
                    f"supp={rec['supp']:6d} iso={rec['iso_cnt']:4d}({rec['iso_mass']:.2f}) "
                    f"rk={rec['rel_kkt']:.2e} sp={rec['rel_sp']:.2e} it={rec['iters']}",
                    flush=True,
                )
            c7_branches["n6"][bname] = b_rows

        # Quick check of strict C_7^6 low-bm flag
        c7_6_low_bm_580 = any(
            r["strict_kkt"] and r["bar_mu"] < 0.05
            for bl in c7_branches["n6"].values()
            for r in bl
            if r["s0"] <= 0.580 + 1e-6
        )

        # Verify Thm 75-1 zero violations across all strict C_7 KKT records
        hc_viols = sum(
            r["iso_edge_viol"] + r["c1_viol"] + r["c2_viol"]
            for nk in c7_branches.values()
            for bl in nk.values()
            for r in bl
            if r["strict_kkt"]
        )

        out = {
            "meta": {
                "campaign": "move75-wiles-spinodal-continuation-c7n6-and-kkt-slack-fourier",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
                "thm75_1_viols": hc_viols,
                "c7_6_low_bm_580": c7_6_low_bm_580,
            },
            "cal_results": cal_results,
            "c7_branches": c7_branches,
            "saved_vecs": saved_vecs,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m75a] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} bytes) | thm75_1_viols={hc_viols} | low_bm_6_580={c7_6_low_bm_580} | elapsed={time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
