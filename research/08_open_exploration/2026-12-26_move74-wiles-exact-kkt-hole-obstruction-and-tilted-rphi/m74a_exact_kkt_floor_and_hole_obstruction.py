#!/usr/bin/env python3
r"""Move 74-A (wick 32c CPU): Exact KKT Basin Census, ALM min-barmu Floor & Dual Hole-Plugging Obstruction.

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  Assume Theta(C_7) = vartheta(C_7). Then for any fixed s_0 in (u_1(C_7), u_1(C_5)),
  the Frey minimizer p_n^*(s_0) = argmin_{p in Delta} p^T K_{s_0}^{ox n} p satisfies:
    (1) Exact KKT: r_z(p) := 1 - (K_{s_0}^{ox n} p)(z) / f(p) <= 0 for all z,
        and r_z(p) = 0 on supp(p), AND
    (2) Vanishing edge-activity: bar_mu(p; s_0) := (p^T (s_0 d_s K) p) / (n f(p)) -> 0.

Sub-part 74-A1 (Exact rel_kkt <= 1e-9 Basin Census + Hestenes-Powell ALM):
  Fixes Move 73-A2's quadratic-penalty stall (rel_kkt ~ 1e-3) via:
    Phase I: Multi-seed PG-BB census of f-minimizer KKT basins (rel_kkt <= 1e-12 target)
             + 2nd-order feasible tangent curvature audit.
    Phase II: Normalized Hestenes-Powell ALM minimizing bar_mu(p; s_0) subject to
             r_z(p) <= 0 and p_z r_z(p) = 0, plus pure KKT-feasibility polish.
  Calibration: C_5^2, C_5^4 (KF_chiral), C_5^5 defect, Cbar_7^2, G_27 (CSR).
  Main sweep: C_7^{2,3,4,5} across s_0 in [0.560, 0.570, 0.580, 0.5924, 0.600, 0.618034, 0.630, 0.650, 0.700].

Sub-part 74-A2 (Exact Hole-Plugging Cost tau_min & Analytic Dual Witness Lower Bounds):
  On I_10, I_33, I_108, I_367, W55555, I_1120 (plus C_5^2, C_5^4, C_5^5, G_27 controls):
    - Exact hole anatomy (|H_viol|/N, d_min, d_mean_hole, deep count, quantiles, hole self-energy).
    - Smooth LogSumExp minimax bisection for nonlinear tau_min(I_n; s_0) and linear tau_min_lin(I_n; s_0).
    - Analytic single-witness lower bounds tau_LB_lin(nu) for nu_hole, nu_deep, Gibbs nu_beta, and nu_LSE^*.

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

OUT_PATH = HERE / "m74a_out.json"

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


C_M74A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* Deterministic xorshift64 PRNG */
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

/* Canonical O(N) Condat simplex projection */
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

/* Operator descriptors:
 * kind == 0: cycle product C_q^{ox n} (adj = +-1)
 * kind == 1: complement cycle product Cbar_7^{ox n} (q=7, adj = +-2, +-3)
 * kind == 2: general CSR graph (adj_ptr[N+1], adj_idx[nnz])
 */
typedef struct {
    int kind;
    int q;
    int n;
    int N;
    double s0;
    const int *adj_ptr;
    const int *adj_idx;
} OpDesc;

static void step_k_1d(const double *src, double *dst, int N, int q, int stride, int kind, double s0) {
    int blk = stride * q;
    int nblk = N / blk;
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
                for (int r = 0; r < stride; r++) {
                    dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
                }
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
                for (int r = 0; r < stride; r++) {
                    dc[r] = sc[r] + s0 * (s2p[r] + s2m[r] + s3p[r] + s3m[r]);
                }
            }
        }
    }
}

static void step_dk_1d(const double *src, double *dst, int N, int q, int stride, int kind, double s0) {
    int blk = stride * q;
    int nblk = N / blk;
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        if (kind == 0) {
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? (q - 1) : c - 1;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) {
                    dc[r] = s0 * (sp[r] + sm[r]);
                }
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
                for (int r = 0; r < stride; r++) {
                    dc[r] = s0 * (s2p[r] + s2m[r] + s3p[r] + s3m[r]);
                }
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
            int p0 = op->adj_ptr[i], p1 = op->adj_ptr[i + 1];
            for (int e = p0; e < p1; e++) acc += x[op->adj_idx[e]];
            y[i] = x[i] + s0 * acc;
        }
        return;
    }
    int n = op->n, q = op->q;
    int stride = 1;
    const double *cur = x;
    double *dst = (n % 2 == 1) ? y : buf;
    for (int j = n - 1; j >= 0; j--) {
        step_k_1d(cur, dst, N, q, stride, op->kind, op->s0);
        cur = dst;
        dst = (cur == y) ? buf : y;
        stride *= q;
    }
}

static void apply_K_and_dK(const OpDesc *op, const double *x, double *g, double *h, double *buf1, double *buf2, double *buf3) {
    int N = op->N;
    if (op->kind == 2) {
        double s0 = op->s0;
        for (int i = 0; i < N; i++) {
            double acc = 0.0;
            int p0 = op->adj_ptr[i], p1 = op->adj_ptr[i + 1];
            for (int e = p0; e < p1; e++) acc += x[op->adj_idx[e]];
            double d = s0 * acc;
            g[i] = x[i] + d;
            h[i] = d;
        }
        return;
    }
    /* Exact prefix-suffix accumulation for h = (s0 d_s K^{ox n}) x = sum_j (ox_{m != j} K_m) (s0 d_s K_j) x */
    int n = op->n, q = op->q;
    int strides[16];
    int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    /* g = K^{ox n} x */
    apply_K(op, x, g, buf1);
    /* Accumulate h */
    memset(h, 0, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        /* buf1 = (s0 d_s K_j) x, then apply K_m for m != j */
        step_dk_1d(x, buf1, N, q, strides[j], op->kind, op->s0);
        const double *cur = buf1;
        double *dst = buf2;
        for (int m = 0; m < n; m++) {
            if (m == j) continue;
            step_k_1d(cur, dst, N, q, strides[m], op->kind, op->s0);
            cur = dst;
            dst = (cur == buf2) ? buf3 : buf2;
        }
        for (int i = 0; i < N; i++) h[i] += cur[i];
    }
}

static void eval_alm(
    const OpDesc *op, const double *p, const double *lam, double rho, double rho_eq,
    double *out_L, double *out_f, double *out_bm, double *out_rk, double *out_rs,
    double *grad, double *g, double *h, double *r, double *u, double *w,
    double *Ku, double *Kw, double *b1, double *b2, double *b3
) {
    int N = op->N;
    int n_eff = (op->kind == 2) ? 1 : op->n;
    apply_K_and_dK(op, p, g, h, b1, b2, b3);
    double f = 0.0, ph = 0.0;
    for (int i = 0; i < N; i++) { f += p[i] * g[i]; ph += p[i] * h[i]; }
    if (f < 1e-30) f = 1e-30;
    double inv_f = 1.0 / f;
    double inv_f2 = inv_f * inv_f;
    double bm = ph / ((double)n_eff * f);

    double pen_in = 0.0, pen_eq = 0.0;
    double rk = -1e30, rs = 0.0;
    double ug = 0.0, wg = 0.0;
    for (int i = 0; i < N; i++) {
        double ri = 1.0 - g[i] * inv_f;
        r[i] = ri;
        if (ri > rk) rk = ri;
        if (p[i] > 1e-12) {
            double ari = fabs(ri);
            if (ari > rs) rs = ari;
        }
        double val = lam[i] + rho * ri;
        if (val > 0.0) {
            u[i] = val;
            pen_in += (val * val - lam[i] * lam[i]);
            ug += val * g[i];
        } else {
            u[i] = 0.0;
            pen_in -= lam[i] * lam[i];
        }
        double wi = p[i] * ri;
        w[i] = wi;
        pen_eq += wi * ri;
        wg += wi * g[i];
    }
    double L = bm + (0.5 / rho) * pen_in + 0.5 * rho_eq * pen_eq;
    *out_L = L; *out_f = f; *out_bm = bm; *out_rk = rk; *out_rs = rs;
    if (grad == NULL) return;

    apply_K(op, u, Ku, b1);
    apply_K(op, w, Kw, b1);
    double inv_nf = 1.0 / ((double)n_eff * f);
    double two_n_bm = 2.0 * (double)n_eff * bm;
    for (int i = 0; i < N; i++) {
        double g_bm = (2.0 * h[i] - two_n_bm * g[i]) * inv_nf;
        double g_in = -Ku[i] * inv_f + 2.0 * ug * inv_f2 * g[i];
        double g_eq = rho_eq * (0.5 * r[i] * r[i] - Kw[i] * inv_f + 2.0 * wg * inv_f2 * g[i]);
        grad[i] = g_bm + g_in + g_eq;
    }
}

static void eval_feas(
    const OpDesc *op, const double *p,
    double *out_F, double *out_f, double *out_rk, double *out_rs,
    double *grad, double *g, double *r, double *u, double *w,
    double *Ku, double *Kw, double *b1
) {
    int N = op->N;
    apply_K(op, p, g, b1);
    double f = 0.0;
    for (int i = 0; i < N; i++) f += p[i] * g[i];
    if (f < 1e-30) f = 1e-30;
    double inv_f = 1.0 / f;
    double inv_f2 = inv_f * inv_f;
    double F = 0.0, rk = -1e30, rs = 0.0, ug = 0.0, wg = 0.0;
    for (int i = 0; i < N; i++) {
        double ri = 1.0 - g[i] * inv_f;
        r[i] = ri;
        if (ri > rk) rk = ri;
        if (p[i] > 1e-12) {
            double ari = fabs(ri);
            if (ari > rs) rs = ari;
        }
        if (ri > 0.0) {
            u[i] = ri;
            F += 0.5 * ri * ri;
            ug += ri * g[i];
        } else {
            u[i] = 0.0;
        }
        double wi = p[i] * ri;
        w[i] = wi;
        F += 0.5 * wi * ri;
        wg += wi * g[i];
    }
    *out_F = F; *out_f = f; *out_rk = rk; *out_rs = rs;
    if (grad == NULL) return;
    apply_K(op, u, Ku, b1);
    apply_K(op, w, Kw, b1);
    for (int i = 0; i < N; i++) {
        double g_in = -Ku[i] * inv_f + 2.0 * ug * inv_f2 * g[i];
        double g_eq = 0.5 * r[i] * r[i] - Kw[i] * inv_f + 2.0 * wg * inv_f2 * g[i];
        grad[i] = g_in + g_eq;
    }
}

void m74a_fd_check_alm(
    int kind, int q, int n, double s0, const int *adj_ptr, const int *adj_idx,
    const double *p, const double *lam, double rho, double rho_eq,
    double *out_L, double *out_bm, double *grad
) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) { for (int j = 0; j < n; j++) N *= q; }
    OpDesc op = {kind, q, n, N, s0, adj_ptr, adj_idx};
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *h = (double *)malloc((size_t)N * sizeof(double));
    double *r = (double *)malloc((size_t)N * sizeof(double));
    double *u = (double *)malloc((size_t)N * sizeof(double));
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *Ku = (double *)malloc((size_t)N * sizeof(double));
    double *Kw = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *b3 = (double *)malloc((size_t)N * sizeof(double));
    double f = 0.0, rk = 0.0, rs = 0.0;
    eval_alm(&op, p, lam, rho, rho_eq, out_L, &f, out_bm, &rk, &rs, grad, g, h, r, u, w, Ku, Kw, b1, b2, b3);
    free(g); free(h); free(r); free(u); free(w); free(Ku); free(Kw); free(b1); free(b2); free(b3);
}

/* 2nd-order feasible tangent curvature check: min d^T K d / ||d||^2 */
static double check_curv(const OpDesc *op, const double *p, uint64_t seed, double *d, double *Kd, double *b1) {
    int N = op->N;
    uint64_t st = seed;
    double mc = 1e30;
    for (int t = 0; t < 100; t++) {
        double sd = 0.0;
        for (int i = 0; i < N; i++) {
            double z = u01(&st) + u01(&st) - 1.0;
            if (p[i] <= 1e-12 && z < 0.0) z = -z;
            d[i] = z;
            sd += z;
        }
        /* Shift only on active support so nonnegativity holds */
        int cnt = 0;
        for (int i = 0; i < N; i++) if (p[i] > 1e-12) cnt++;
        if (cnt == 0) continue;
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

/* Phase I: Multi-seed PG-BB minimizing f(p) = p^T K p over Delta */
void m74a_pgbb_f_batch(
    int kind, int q, int n, double s0, const int *adj_ptr, const int *adj_idx,
    double *p_all, int n_seeds, int max_iters,
    double *out_f, double *out_bm, double *out_rk, double *out_rs,
    int *out_supp, double *out_mc, int *out_it
) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) { for (int j = 0; j < n; j++) N *= q; }
    int n_eff = (kind == 2) ? 1 : n;
    OpDesc op = {kind, q, n, N, s0, adj_ptr, adj_idx};

    #pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < n_seeds; s++) {
        double *p = p_all + (size_t)s * (size_t)N;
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
            if (rk <= 1e-12 && rs <= 1e-12) break;

            double f_ref = f_hist[0];
            for (int k = 1; k < 8; k++) if (f_hist[k] > f_ref) f_ref = f_hist[k];

            double a_try = alpha;
            int acc = 0;
            for (int bt = 0; bt < 20; bt++) {
                /* grad f = 2 g */
                for (int i = 0; i < N; i++) y[i] = p[i] - a_try * (2.0 * g[i]);
                proj_simplex(N, y, p_try, sv, svt);
                double dd = 0.0;
                for (int i = 0; i < N; i++) {
                    double di = p_try[i] - p[i];
                    dd += 2.0 * g[i] * di;
                }
                apply_K(&op, p_try, g_try, b1);
                double f_try = 0.0;
                for (int i = 0; i < N; i++) f_try += p_try[i] * g_try[i];
                if (f_try <= f_ref + 1e-4 * dd || (f_try < f - 1e-15)) {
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
        out_f[s] = ff;
        out_bm[s] = ph / ((double)n_eff * ff);
        out_rk[s] = rk;
        out_rs[s] = rs;
        out_supp[s] = supp;
        out_it[s] = it;
        out_mc[s] = check_curv(&op, p, 0x9E3779B97F4A7C15ULL + (uint64_t)(s * 131 + n * 17), y, h, b1);

        free(g); free(g_prev); free(p_prev); free(p_try); free(g_try);
        free(y); free(h); free(b1); free(b2); free(b3); free(sv); free(svt);
    }
}

/* Phase II: Normalized Hestenes-Powell ALM minimizing bar_mu s.t. exact KKT */
void m74a_alm_barmu_batch(
    int kind, int q, int n, double s0, const int *adj_ptr, const int *adj_idx,
    double *p_all, int n_seeds, int iters_stg, int polish_iters,
    double *out_f, double *out_bm, double *out_rk, double *out_rs,
    int *out_supp, double *out_mc
) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) { for (int j = 0; j < n; j++) N *= q; }
    OpDesc op = {kind, q, n, N, s0, adj_ptr, adj_idx};
    static const double rhos[12] = {
        20.0, 60.0, 200.0, 600.0, 2000.0, 6000.0,
        20000.0, 60000.0, 200000.0, 600000.0, 2000000.0, 6000000.0
    };

    #pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < n_seeds; s++) {
        double *p = p_all + (size_t)s * (size_t)N;
        double *lam = (double *)calloc((size_t)N, sizeof(double));
        double *p_prev = (double *)malloc((size_t)N * sizeof(double));
        double *g_prev = (double *)malloc((size_t)N * sizeof(double));
        double *p_try = (double *)malloc((size_t)N * sizeof(double));
        double *grad = (double *)malloc((size_t)N * sizeof(double));
        double *g_try = (double *)malloc((size_t)N * sizeof(double));
        double *y = (double *)malloc((size_t)N * sizeof(double));
        double *g = (double *)malloc((size_t)N * sizeof(double));
        double *h = (double *)malloc((size_t)N * sizeof(double));
        double *r = (double *)malloc((size_t)N * sizeof(double));
        double *u = (double *)malloc((size_t)N * sizeof(double));
        double *w = (double *)malloc((size_t)N * sizeof(double));
        double *Ku = (double *)malloc((size_t)N * sizeof(double));
        double *Kw = (double *)malloc((size_t)N * sizeof(double));
        double *b1 = (double *)malloc((size_t)N * sizeof(double));
        double *b2 = (double *)malloc((size_t)N * sizeof(double));
        double *b3 = (double *)malloc((size_t)N * sizeof(double));
        double *sv = (double *)malloc((size_t)N * sizeof(double));
        double *svt = (double *)malloc((size_t)N * sizeof(double));
        double *best_p = (double *)malloc((size_t)N * sizeof(double));
        memcpy(best_p, p, (size_t)N * sizeof(double));
        double best_bm = 1e30, best_rk = 1e30, best_rs = 1e30, best_f = 0.0;

        for (int stg = 0; stg < 12; stg++) {
            double rho = rhos[stg];
            double rho_eq = rho;
            double L = 0.0, f = 0.0, bm = 0.0, rk = 0.0, rs = 0.0;
            eval_alm(&op, p, lam, rho, rho_eq, &L, &f, &bm, &rk, &rs, grad, g, h, r, u, w, Ku, Kw, b1, b2, b3);
            double gn = 0.0;
            for (int i = 0; i < N; i++) gn += grad[i] * grad[i];
            gn = sqrt(gn);
            double alpha = (gn > 1e-12) ? (0.05 / gn) : 1e-3;
            if (alpha > 1.0) alpha = 1.0;
            double L_hist[6];
            for (int k = 0; k < 6; k++) L_hist[k] = L;

            for (int it = 0; it < iters_stg; it++) {
                double L_ref = L_hist[0];
                for (int k = 1; k < 6; k++) if (L_hist[k] > L_ref) L_ref = L_hist[k];
                double a_try = alpha;
                int acc = 0;
                for (int bt = 0; bt < 16; bt++) {
                    for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
                    proj_simplex(N, y, p_try, sv, svt);
                    double dd = 0.0;
                    for (int i = 0; i < N; i++) dd += grad[i] * (p_try[i] - p[i]);
                    double Lt = 0.0, ft = 0.0, bmt = 0.0, rkt = 0.0, rst = 0.0;
                    eval_alm(&op, p_try, lam, rho, rho_eq, &Lt, &ft, &bmt, &rkt, &rst, NULL, g, h, r, u, w, Ku, Kw, b1, b2, b3);
                    if (Lt <= L_ref + 1e-4 * dd || Lt < L - 1e-13) {
                        memcpy(p_prev, p, (size_t)N * sizeof(double));
                        memcpy(g_prev, grad, (size_t)N * sizeof(double));
                        memcpy(p, p_try, (size_t)N * sizeof(double));
                        eval_alm(&op, p, lam, rho, rho_eq, &L, &f, &bm, &rk, &rs, grad, g, h, r, u, w, Ku, Kw, b1, b2, b3);
                        L_hist[(it + 1) & 5] = L;
                        double sy = 0.0, ss = 0.0;
                        for (int i = 0; i < N; i++) {
                            double si = p[i] - p_prev[i];
                            double yi = grad[i] - g_prev[i];
                            ss += si * si; sy += si * yi;
                        }
                        if (sy > 1e-24) {
                            alpha = ss / sy;
                            if (alpha > 10.0) alpha = 10.0;
                            if (alpha < 1e-10) alpha = 1e-10;
                        } else {
                            alpha = a_try * 1.4;
                            if (alpha > 10.0) alpha = 10.0;
                        }
                        acc = 1;
                        break;
                    }
                    a_try *= 0.35;
                    if (a_try < 1e-14) break;
                }
                if (!acc) break;
            }
            /* Dual multiplier update */
            eval_alm(&op, p, lam, rho, rho_eq, &L, &f, &bm, &rk, &rs, NULL, g, h, r, u, w, Ku, Kw, b1, b2, b3);
            for (int i = 0; i < N; i++) {
                double nv = lam[i] + rho * r[i];
                if (nv < 0.0) nv = 0.0;
                if (nv > 1e6) nv = 1e6;
                lam[i] = nv;
            }
            /* Track best strictly verified KKT point */
            if (rk <= 1e-9 && rs <= 1e-9 && bm < best_bm) {
                best_bm = bm; best_rk = rk; best_rs = rs; best_f = f;
                memcpy(best_p, p, (size_t)N * sizeof(double));
            }
            if (rk <= 1e-10 && rs <= 1e-10 && stg >= 6) break;
        }

        /* Pure KKT-feasibility polish if not yet at 1e-9 */
        double F = 0.0, f = 0.0, rk = 0.0, rs = 0.0;
        eval_feas(&op, p, &F, &f, &rk, &rs, grad, g, r, u, w, Ku, Kw, b1);
        if (rk > 1e-9 || rs > 1e-9) {
            double gn = 0.0;
            for (int i = 0; i < N; i++) gn += grad[i] * grad[i];
            gn = sqrt(gn);
            double alpha = (gn > 1e-14) ? (0.05 / gn) : 1.0;
            if (alpha > 50.0) alpha = 50.0;
            double F_hist[6];
            for (int k = 0; k < 6; k++) F_hist[k] = F;
            for (int it = 0; it < polish_iters; it++) {
                if (rk <= 1e-11 && rs <= 1e-11) break;
                double F_ref = F_hist[0];
                for (int k = 1; k < 6; k++) if (F_hist[k] > F_ref) F_ref = F_hist[k];
                double a_try = alpha;
                int acc = 0;
                for (int bt = 0; bt < 16; bt++) {
                    for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
                    proj_simplex(N, y, p_try, sv, svt);
                    double Ft = 0.0, ft = 0.0, rkt = 0.0, rst = 0.0;
                    eval_feas(&op, p_try, &Ft, &ft, &rkt, &rst, NULL, g, r, u, w, Ku, Kw, b1);
                    if (Ft < F_ref * (1.0 - 1e-10) || Ft < F - 1e-22) {
                        memcpy(p_prev, p, (size_t)N * sizeof(double));
                        memcpy(g_prev, grad, (size_t)N * sizeof(double));
                        memcpy(p, p_try, (size_t)N * sizeof(double));
                        eval_feas(&op, p, &F, &f, &rk, &rs, grad, g, r, u, w, Ku, Kw, b1);
                        F_hist[(it + 1) & 5] = F;
                        double sy = 0.0, ss = 0.0;
                        for (int i = 0; i < N; i++) {
                            double si = p[i] - p_prev[i];
                            double yi = grad[i] - g_prev[i];
                            ss += si * si; sy += si * yi;
                        }
                        if (sy > 1e-28) {
                            alpha = ss / sy;
                            if (alpha > 1e4) alpha = 1e4;
                            if (alpha < 1e-10) alpha = 1e-10;
                        } else {
                            alpha = a_try * 1.4;
                            if (alpha > 1e4) alpha = 1e4;
                        }
                        acc = 1;
                        break;
                    }
                    a_try *= 0.35;
                    if (a_try < 1e-14) break;
                }
                if (!acc) break;
            }
        }

        /* Keep strictly verified best_p if we found one earlier */
        if (best_bm < 1e20) {
            if (!(rk <= 1e-9 && rs <= 1e-9)) {
                memcpy(p, best_p, (size_t)N * sizeof(double));
            } else {
                double dummy_L = 0.0, bm_now = 0.0, f_now = 0.0, rk_now = 0.0, rs_now = 0.0;
                eval_alm(&op, p, lam, 1.0, 1.0, &dummy_L, &f_now, &bm_now, &rk_now, &rs_now, NULL, g, h, r, u, w, Ku, Kw, b1, b2, b3);
                if (best_bm < bm_now) memcpy(p, best_p, (size_t)N * sizeof(double));
            }
        }

        int n_eff = (op.kind == 2) ? 1 : op.n;
        apply_K_and_dK(&op, p, g, h, b1, b2, b3);
        double ff = 0.0, ph = 0.0;
        for (int i = 0; i < N; i++) { ff += p[i] * g[i]; ph += p[i] * h[i]; }
        double inv_f = 1.0 / ((ff > 1e-30) ? ff : 1e-30);
        rk = -1e30; rs = 0.0;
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
        out_f[s] = ff;
        out_bm[s] = ph / ((double)n_eff * ff);
        out_rk[s] = rk;
        out_rs[s] = rs;
        out_supp[s] = supp;
        out_mc[s] = check_curv(&op, p, 0x517CC1B727220A95ULL + (uint64_t)(s * 97 + n * 31), y, h, b1);

        free(lam); free(p_prev); free(g_prev); free(p_try); free(grad); free(g_try);
        free(y); free(g); free(h); free(r); free(u); free(w); free(Ku); free(Kw);
        free(b1); free(b2); free(b3); free(sv); free(svt); free(best_p);
    }
}

/* 74-A2: Smooth LogSumExp minimax for hole-plugging
 * mode == 0 (nonlinear): r_z = 1 - (K p)_z / f(p), p = (1-tau)*uI + tau*h
 * mode == 1 (linear):    r_z = 1 - ((1-tau)*dI_z + tau*M*(K h)_z)
 */
static double eval_lse(
    const OpDesc *op, const double *uI, const double *gI, double M_val,
    double tau, double beta, int mode, const double *h,
    double *out_max_r, double *out_f, double *out_bm,
    double *grad, double *nu_out,
    double *gh, double *p, double *g, double *r, double *nu, double *Knu,
    double *hd, double *b1, double *b2, double *b3
) {
    int N = op->N;
    int n_eff = (op->kind == 2) ? 1 : op->n;
    apply_K(op, h, gh, b1);
    double om = 1.0 - tau;
    for (int i = 0; i < N; i++) {
        p[i] = om * uI[i] + tau * h[i];
        g[i] = om * gI[i] + tau * gh[i];
    }
    double f = 0.0;
    for (int i = 0; i < N; i++) f += p[i] * g[i];
    if (f < 1e-30) f = 1e-30;
    double inv_f = 1.0 / f;
    double max_r = -1e30;
    for (int i = 0; i < N; i++) {
        double ri = (mode == 0) ? (1.0 - g[i] * inv_f) : (1.0 - M_val * g[i]);
        r[i] = ri;
        if (ri > max_r) max_r = ri;
    }
    double se = 0.0;
    for (int i = 0; i < N; i++) {
        double e = exp(beta * (r[i] - max_r));
        nu[i] = e;
        se += e;
    }
    double inv_se = 1.0 / se;
    double phi = max_r + log(se) / beta;
    double ng = 0.0;
    for (int i = 0; i < N; i++) {
        nu[i] *= inv_se;
        ng += nu[i] * g[i];
    }
    if (nu_out != NULL) memcpy(nu_out, nu, (size_t)N * sizeof(double));
    *out_max_r = max_r;
    *out_f = f;
    if (out_bm != NULL) {
        apply_K_and_dK(op, p, g, hd, b1, b2, b3);
        double ph = 0.0;
        for (int i = 0; i < N; i++) ph += p[i] * hd[i];
        *out_bm = ph / ((double)n_eff * f);
    }
    if (grad != NULL) {
        apply_K(op, nu, Knu, b1);
        if (mode == 0) {
            double c2 = 2.0 * tau * ng / (f * f);
            double c1 = -tau * inv_f;
            for (int i = 0; i < N; i++) grad[i] = c1 * Knu[i] + c2 * g[i];
        } else {
            double c1 = -tau * M_val;
            for (int i = 0; i < N; i++) grad[i] = c1 * Knu[i];
        }
    }
    return phi;
}

void m74a_fd_check_lse(
    int kind, int q, int n, double s0, const int *adj_ptr, const int *adj_idx,
    const double *uI, const double *gI, double M_val, double tau, double beta, int mode,
    const double *h, double *out_phi, double *grad
) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) { for (int j = 0; j < n; j++) N *= q; }
    OpDesc op = {kind, q, n, N, s0, adj_ptr, adj_idx};
    double *gh = (double *)malloc((size_t)N * sizeof(double));
    double *p = (double *)malloc((size_t)N * sizeof(double));
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *r = (double *)malloc((size_t)N * sizeof(double));
    double *nu = (double *)malloc((size_t)N * sizeof(double));
    double *Knu = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double mr = 0.0, f = 0.0;
    *out_phi = eval_lse(&op, uI, gI, M_val, tau, beta, mode, h, &mr, &f, NULL, grad, NULL, gh, p, g, r, nu, Knu, NULL, b1, NULL, NULL);
    free(gh); free(p); free(g); free(r); free(nu); free(Knu); free(b1);
}

void m74a_minimax_plug(
    int kind, int q, int n, double s0, const int *adj_ptr, const int *adj_idx,
    const double *uI, const double *gI, double M_val, double tau, int mode,
    double *h, int iters_per_beta,
    double *out_max_r, double *out_f, double *out_bm, double *out_nu
) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) { for (int j = 0; j < n; j++) N *= q; }
    OpDesc op = {kind, q, n, N, s0, adj_ptr, adj_idx};
    static const double betas[5] = {20.0, 60.0, 150.0, 400.0, 1000.0};
    double *gh = (double *)malloc((size_t)N * sizeof(double));
    double *p = (double *)malloc((size_t)N * sizeof(double));
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *r = (double *)malloc((size_t)N * sizeof(double));
    double *nu = (double *)malloc((size_t)N * sizeof(double));
    double *Knu = (double *)malloc((size_t)N * sizeof(double));
    double *grad = (double *)malloc((size_t)N * sizeof(double));
    double *g_prev = (double *)malloc((size_t)N * sizeof(double));
    double *h_prev = (double *)malloc((size_t)N * sizeof(double));
    double *h_try = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *hd = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *b3 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *best_h = (double *)malloc((size_t)N * sizeof(double));
    memcpy(best_h, h, (size_t)N * sizeof(double));
    double best_mr = 1e30;

    for (int bi = 0; bi < 5; bi++) {
        double beta = betas[bi];
        double mr = 0.0, f = 0.0;
        double phi = eval_lse(&op, uI, gI, M_val, tau, beta, mode, h, &mr, &f, NULL, grad, NULL, gh, p, g, r, nu, Knu, NULL, b1, NULL, NULL);
        if (mr < best_mr) { best_mr = mr; memcpy(best_h, h, (size_t)N * sizeof(double)); }
        double gn = 0.0;
        for (int i = 0; i < N; i++) gn += grad[i] * grad[i];
        gn = sqrt(gn);
        double alpha = (gn > 1e-12) ? (0.1 / gn) : 0.1;
        if (alpha > 10.0) alpha = 10.0;
        for (int it = 0; it < iters_per_beta; it++) {
            double a_try = alpha;
            int acc = 0;
            for (int bt = 0; bt < 16; bt++) {
                for (int i = 0; i < N; i++) y[i] = h[i] - a_try * grad[i];
                proj_simplex(N, y, h_try, sv, svt);
                double dd = 0.0;
                for (int i = 0; i < N; i++) dd += grad[i] * (h_try[i] - h[i]);
                double mrt = 0.0, ft = 0.0;
                double phit = eval_lse(&op, uI, gI, M_val, tau, beta, mode, h_try, &mrt, &ft, NULL, NULL, NULL, gh, p, g, r, nu, Knu, NULL, b1, NULL, NULL);
                if (phit <= phi + 1e-4 * dd || phit < phi - 1e-13) {
                    memcpy(h_prev, h, (size_t)N * sizeof(double));
                    memcpy(g_prev, grad, (size_t)N * sizeof(double));
                    memcpy(h, h_try, (size_t)N * sizeof(double));
                    phi = eval_lse(&op, uI, gI, M_val, tau, beta, mode, h, &mr, &f, NULL, grad, NULL, gh, p, g, r, nu, Knu, NULL, b1, NULL, NULL);
                    if (mr < best_mr) { best_mr = mr; memcpy(best_h, h, (size_t)N * sizeof(double)); }
                    double sy = 0.0, ss = 0.0;
                    for (int i = 0; i < N; i++) {
                        double si = h[i] - h_prev[i];
                        double yi = grad[i] - g_prev[i];
                        ss += si * si; sy += si * yi;
                    }
                    if (sy > 1e-24) {
                        alpha = ss / sy;
                        if (alpha > 100.0) alpha = 100.0;
                        if (alpha < 1e-8) alpha = 1e-8;
                    } else {
                        alpha = a_try * 1.4;
                        if (alpha > 100.0) alpha = 100.0;
                    }
                    acc = 1;
                    break;
                }
                a_try *= 0.35;
                if (a_try < 1e-14) break;
            }
            if (!acc) break;
            if (mr <= -1e-4) break;
        }
        if (best_mr <= -1e-4) break;
    }
    memcpy(h, best_h, (size_t)N * sizeof(double));
    eval_lse(&op, uI, gI, M_val, tau, 1000.0, mode, h, out_max_r, out_f, out_bm, NULL, out_nu, gh, p, g, r, nu, Knu, hd, b1, b2, b3);
    free(gh); free(p); free(g); free(r); free(nu); free(Knu); free(grad); free(g_prev);
    free(h_prev); free(h_try); free(y); free(hd); free(b1); free(b2); free(b3); free(sv); free(svt); free(best_h);
}

void m74a_apply_K_pub(
    int kind, int q, int n, double s0, const int *adj_ptr, const int *adj_idx,
    const double *x, double *y
) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) { for (int j = 0; j < n; j++) N *= q; }
    OpDesc op = {kind, q, n, N, s0, adj_ptr, adj_idx};
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    apply_K(&op, x, y, b1);
    free(b1);
}

/* Exact zero-floor nonlinear KKT-feasibility plug solver:
 *   F(h) = 0.5 * sum [r_z(p)]_+^2 + 0.5 * sum p_z r_z(p)^2,  p = (1 - tau)*uI + tau*h
 *   grad_h F = tau * grad_p F
 */
void m74a_fd_check_nl_plug(
    int kind, int q, int n, double s0, const int *adj_ptr, const int *adj_idx,
    const double *uI, double tau, const double *h, double *out_F, double *grad
) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) { for (int j = 0; j < n; j++) N *= q; }
    OpDesc op = {kind, q, n, N, s0, adj_ptr, adj_idx};
    double *p = (double *)malloc((size_t)N * sizeof(double));
    double om = 1.0 - tau;
    for (int i = 0; i < N; i++) p[i] = om * uI[i] + tau * h[i];
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *r = (double *)malloc((size_t)N * sizeof(double));
    double *u = (double *)malloc((size_t)N * sizeof(double));
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *Ku = (double *)malloc((size_t)N * sizeof(double));
    double *Kw = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double f = 0.0, rk = 0.0, rs = 0.0;
    eval_feas(&op, p, out_F, &f, &rk, &rs, grad, g, r, u, w, Ku, Kw, b1);
    for (int i = 0; i < N; i++) grad[i] *= tau;
    free(p); free(g); free(r); free(u); free(w); free(Ku); free(Kw); free(b1);
}

void m74a_nl_feas_plug(
    int kind, int q, int n, double s0, const int *adj_ptr, const int *adj_idx,
    const double *uI, double tau, double *h, int max_iters,
    double *out_max_r, double *out_f, double *out_bm
) {
    int N = (kind == 2) ? 27 : 1;
    if (kind != 2) { for (int j = 0; j < n; j++) N *= q; }
    int n_eff = (kind == 2) ? 1 : n;
    OpDesc op = {kind, q, n, N, s0, adj_ptr, adj_idx};
    double om = 1.0 - tau;
    double *p = (double *)malloc((size_t)N * sizeof(double));
    double *p_try = (double *)malloc((size_t)N * sizeof(double));
    double *h_try = (double *)malloc((size_t)N * sizeof(double));
    double *h_prev = (double *)malloc((size_t)N * sizeof(double));
    double *g_prev = (double *)malloc((size_t)N * sizeof(double));
    double *grad = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *hd = (double *)malloc((size_t)N * sizeof(double));
    double *r = (double *)malloc((size_t)N * sizeof(double));
    double *u = (double *)malloc((size_t)N * sizeof(double));
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *Ku = (double *)malloc((size_t)N * sizeof(double));
    double *Kw = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *b3 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *best_h = (double *)malloc((size_t)N * sizeof(double));

    for (int i = 0; i < N; i++) p[i] = om * uI[i] + tau * h[i];
    double F = 0.0, f = 0.0, rk = 0.0, rs = 0.0;
    eval_feas(&op, p, &F, &f, &rk, &rs, grad, g, r, u, w, Ku, Kw, b1);
    for (int i = 0; i < N; i++) grad[i] *= tau;
    double best_rk = rk;
    memcpy(best_h, h, (size_t)N * sizeof(double));

    double gn = 0.0;
    for (int i = 0; i < N; i++) gn += grad[i] * grad[i];
    gn = sqrt(gn);
    double alpha = (gn > 1e-14) ? (0.2 / gn) : 1.0;
    if (alpha > 100.0) alpha = 100.0;
    double F_hist[8];
    for (int k = 0; k < 8; k++) F_hist[k] = F;

    for (int it = 0; it < max_iters; it++) {
        if (rk <= 5e-5) break;
        double F_ref = F_hist[0];
        for (int k = 1; k < 8; k++) if (F_hist[k] > F_ref) F_ref = F_hist[k];
        double a_try = alpha;
        int acc = 0;
        for (int bt = 0; bt < 16; bt++) {
            for (int i = 0; i < N; i++) y[i] = h[i] - a_try * grad[i];
            proj_simplex(N, y, h_try, sv, svt);
            for (int i = 0; i < N; i++) p_try[i] = om * uI[i] + tau * h_try[i];
            double Ft = 0.0, ft = 0.0, rkt = 0.0, rst = 0.0;
            eval_feas(&op, p_try, &Ft, &ft, &rkt, &rst, NULL, g, r, u, w, Ku, Kw, b1);
            if (Ft < F_ref * (1.0 - 1e-10) || Ft < F - 1e-22) {
                memcpy(h_prev, h, (size_t)N * sizeof(double));
                memcpy(g_prev, grad, (size_t)N * sizeof(double));
                memcpy(h, h_try, (size_t)N * sizeof(double));
                memcpy(p, p_try, (size_t)N * sizeof(double));
                eval_feas(&op, p, &F, &f, &rk, &rs, grad, g, r, u, w, Ku, Kw, b1);
                for (int i = 0; i < N; i++) grad[i] *= tau;
                F_hist[(it + 1) & 7] = F;
                if (rk < best_rk) { best_rk = rk; memcpy(best_h, h, (size_t)N * sizeof(double)); }
                double sy = 0.0, ss = 0.0;
                for (int i = 0; i < N; i++) {
                    double si = h[i] - h_prev[i];
                    double yi = grad[i] - g_prev[i];
                    ss += si * si; sy += si * yi;
                }
                if (sy > 1e-28) {
                    alpha = ss / sy;
                    if (alpha > 1e5) alpha = 1e5;
                    if (alpha < 1e-10) alpha = 1e-10;
                } else {
                    alpha = a_try * 1.5;
                    if (alpha > 1e5) alpha = 1e5;
                }
                acc = 1;
                break;
            }
            a_try *= 0.35;
            if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }

    memcpy(h, best_h, (size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) p[i] = om * uI[i] + tau * h[i];
    apply_K_and_dK(&op, p, g, hd, b1, b2, b3);
    double ff = 0.0, ph = 0.0;
    for (int i = 0; i < N; i++) { ff += p[i] * g[i]; ph += p[i] * hd[i]; }
    double inv_f = 1.0 / ((ff > 1e-30) ? ff : 1e-30);
    double mr = -1e30;
    for (int i = 0; i < N; i++) {
        double ri = 1.0 - g[i] * inv_f;
        if (ri > mr) mr = ri;
    }
    *out_max_r = mr;
    *out_f = ff;
    *out_bm = ph / ((double)n_eff * ff);

    free(p); free(p_try); free(h_try); free(h_prev); free(g_prev); free(grad);
    free(y); free(g); free(hd); free(r); free(u); free(w); free(Ku); free(Kw);
    free(b1); free(b2); free(b3); free(sv); free(svt); free(best_h);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m74a_engine.c"
    so_path = tmp_dir / "m74a_engine.so"
    c_path.write_text(C_M74A_SRC, encoding="utf-8")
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
    lib.m74a_fd_check_alm.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, iptr,
        dptr, dptr, ctypes.c_double, ctypes.c_double, dptr, dptr, dptr,
    ]
    lib.m74a_pgbb_f_batch.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, iptr,
        dptr, ctypes.c_int, ctypes.c_int, dptr, dptr, dptr, dptr, iptr, dptr, iptr,
    ]
    lib.m74a_alm_barmu_batch.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, iptr,
        dptr, ctypes.c_int, ctypes.c_int, ctypes.c_int, dptr, dptr, dptr, dptr, iptr, dptr,
    ]
    lib.m74a_fd_check_lse.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, iptr,
        dptr, dptr, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        dptr, dptr, dptr,
    ]
    lib.m74a_minimax_plug.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, iptr,
        dptr, dptr, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        dptr, ctypes.c_int, dptr, dptr, dptr, dptr,
    ]
    lib.m74a_apply_K_pub.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, iptr, dptr, dptr,
    ]
    lib.m74a_fd_check_nl_plug.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, iptr,
        dptr, ctypes.c_double, dptr, dptr, dptr,
    ]
    lib.m74a_nl_feas_plug.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, iptr,
        dptr, ctypes.c_double, dptr, ctypes.c_int, dptr, dptr, dptr,
    ]
    return lib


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
    # Find an exact alpha=6 IS of G_27 deterministically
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
    assert len(best_is) == 6, f"Expected alpha(G_27)=6 IS, got {len(best_is)}"
    return np.array(ptr, dtype=np.int32), np.array(idx, dtype=np.int32), best_is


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


def apply_K_py(lib: ctypes.CDLL, kind: int, q: int, n: int, s0: float, ap: np.ndarray, ai: np.ndarray, x: np.ndarray) -> np.ndarray:
    xc = np.ascontiguousarray(x, dtype=np.float64)
    yc = np.zeros_like(xc)
    ap_p = ap.ctypes.data_as(ctypes.POINTER(ctypes.c_int)) if kind == 2 else ctypes.POINTER(ctypes.c_int)()
    ai_p = ai.ctypes.data_as(ctypes.POINTER(ctypes.c_int)) if kind == 2 else ctypes.POINTER(ctypes.c_int)()
    lib.m74a_apply_K_pub(
        kind, q, n, s0, ap_p, ai_p,
        xc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        yc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    return yc


def run_fd_selftests(lib: ctypes.CDLL, ap_g: np.ndarray, ai_g: np.ndarray, rng: np.random.Generator) -> dict:
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    null_i = iptr()
    errs = {}
    # 1. ALM gradient FD check on C_5^2, C_7^2, G_27
    for tag, kind, q, n, s0 in [
        ("C5_2_alm", 0, 5, 2, 0.618),
        ("C7_2_alm", 0, 7, 2, 0.580),
        ("Cbar7_2_alm", 1, 7, 2, 0.580),
        ("G27_alm", 2, 27, 1, 0.250),
    ]:
        N = 27 if kind == 2 else (q ** n)
        pv = rng.exponential(1.0, size=N) + 0.05
        pv /= pv.sum()
        lam = rng.uniform(0.0, 2.0, size=N)
        rho = 50.0
        ap_p = ap_g.ctypes.data_as(iptr) if kind == 2 else null_i
        ai_p = ai_g.ctypes.data_as(iptr) if kind == 2 else null_i
        oL = ctypes.c_double(0.0); obm = ctypes.c_double(0.0)
        gr = np.zeros(N, dtype=np.float64)
        lib.m74a_fd_check_alm(kind, q, n, s0, ap_p, ai_p, pv.ctypes.data_as(dptr), lam.ctypes.data_as(dptr), rho, rho, ctypes.byref(oL), ctypes.byref(obm), gr.ctypes.data_as(dptr))
        mr = 0.0
        for _ in range(8):
            v = rng.standard_normal(N)
            v *= 1e-6 / (math.sqrt(float(np.sum(v * v))) + 1e-30)
            Lp = ctypes.c_double(0.0); bp = ctypes.c_double(0.0); gp = np.zeros(N)
            Lm = ctypes.c_double(0.0); bm = ctypes.c_double(0.0); gm = np.zeros(N)
            lib.m74a_fd_check_alm(kind, q, n, s0, ap_p, ai_p, (pv + v).ctypes.data_as(dptr), lam.ctypes.data_as(dptr), rho, rho, ctypes.byref(Lp), ctypes.byref(bp), gp.ctypes.data_as(dptr))
            lib.m74a_fd_check_alm(kind, q, n, s0, ap_p, ai_p, (pv - v).ctypes.data_as(dptr), lam.ctypes.data_as(dptr), rho, rho, ctypes.byref(Lm), ctypes.byref(bm), gm.ctypes.data_as(dptr))
            fd = (Lp.value - Lm.value) / 2.0
            an = float(np.sum(gr * v))
            rel = abs(fd - an) / max(1e-12, abs(an))
            if rel > mr: mr = rel
        errs[tag] = mr
        assert mr < 1e-7, f"FD FAIL {tag}: {mr}"

    # 2. LSE minimax gradient FD check (nonlinear & linear) on C_7^2
    uI = np.zeros(49, dtype=np.float64)
    for idx in coords_to_idx([(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)], 7):
        uI[idx] = 0.1
    gI = apply_K_py(lib, 0, 7, 2, 0.580, ap_g, ai_g, uI)
    for mode, mtag in ((0, "C7_2_lse_nl"), (1, "C7_2_lse_lin")):
        hv = rng.exponential(1.0, size=49) + 0.05
        hv /= hv.sum()
        op = ctypes.c_double(0.0)
        gr = np.zeros(49, dtype=np.float64)
        lib.m74a_fd_check_lse(0, 7, 2, 0.580, null_i, null_i, uI.ctypes.data_as(dptr), gI.ctypes.data_as(dptr), 10.0, 0.25, 30.0, mode, hv.ctypes.data_as(dptr), ctypes.byref(op), gr.ctypes.data_as(dptr))
        mr = 0.0
        for _ in range(8):
            v = rng.standard_normal(49)
            v *= 1e-6 / (math.sqrt(float(np.sum(v * v))) + 1e-30)
            pp = ctypes.c_double(0.0); pm = ctypes.c_double(0.0); gp = np.zeros(49); gm = np.zeros(49)
            lib.m74a_fd_check_lse(0, 7, 2, 0.580, null_i, null_i, uI.ctypes.data_as(dptr), gI.ctypes.data_as(dptr), 10.0, 0.25, 30.0, mode, (hv + v).ctypes.data_as(dptr), ctypes.byref(pp), gp.ctypes.data_as(dptr))
            lib.m74a_fd_check_lse(0, 7, 2, 0.580, null_i, null_i, uI.ctypes.data_as(dptr), gI.ctypes.data_as(dptr), 10.0, 0.25, 30.0, mode, (hv - v).ctypes.data_as(dptr), ctypes.byref(pm), gm.ctypes.data_as(dptr))
            fd = (pp.value - pm.value) / 2.0
            an = float(np.sum(gr * v))
            rel = abs(fd - an) / max(1e-12, abs(an))
            if rel > mr: mr = rel
        errs[mtag] = mr
        assert mr < 1e-7, f"FD FAIL {mtag}: {mr}"

    # 3. Nonlinear KKT-feasibility plug gradient FD check on C_7^2
    hv = rng.exponential(1.0, size=49) + 0.05
    hv /= hv.sum()
    oF = ctypes.c_double(0.0)
    gr = np.zeros(49, dtype=np.float64)
    lib.m74a_fd_check_nl_plug(0, 7, 2, 0.580, null_i, null_i, uI.ctypes.data_as(dptr), 0.25, hv.ctypes.data_as(dptr), ctypes.byref(oF), gr.ctypes.data_as(dptr))
    mr = 0.0
    for _ in range(8):
        v = rng.standard_normal(49)
        v *= 1e-6 / (math.sqrt(float(np.sum(v * v))) + 1e-30)
        Fp = ctypes.c_double(0.0); Fm = ctypes.c_double(0.0); gp = np.zeros(49); gm = np.zeros(49)
        lib.m74a_fd_check_nl_plug(0, 7, 2, 0.580, null_i, null_i, uI.ctypes.data_as(dptr), 0.25, (hv + v).ctypes.data_as(dptr), ctypes.byref(Fp), gp.ctypes.data_as(dptr))
        lib.m74a_fd_check_nl_plug(0, 7, 2, 0.580, null_i, null_i, uI.ctypes.data_as(dptr), 0.25, (hv - v).ctypes.data_as(dptr), ctypes.byref(Fm), gm.ctypes.data_as(dptr))
        fd = (Fp.value - Fm.value) / 2.0
        an = float(np.sum(gr * v))
        rel = abs(fd - an) / max(1e-12, abs(an))
        if rel > mr: mr = rel
    errs["C7_2_nl_plug"] = mr
    assert mr < 1e-7, f"FD FAIL C7_2_nl_plug: {mr}"
    return errs


def build_dom_is_seed(lib: ctypes.CDLL, kind: int, q: int, n: int, s0: float, ap: np.ndarray, ai: np.ndarray, base_idx: list[int], N: int) -> np.ndarray:
    u = np.zeros(N, dtype=np.float64)
    u[base_idx] = 1.0 / len(base_idx)
    g = apply_K_py(lib, kind, q, n, s0, ap, ai, u)
    f0 = float(np.sum(u * g))
    holes = np.where(g < f0 - 1e-12)[0]
    if len(holes) == 0:
        return u
    # Greedy cover up to min(len(base_idx), 12) additions
    picked = list(base_idx)
    sel = np.zeros(N, dtype=np.float64)
    for idx in picked:
        sel[idx] = 1.0
    for _ in range(min(24, max(4, len(holes) // 4))):
        d = apply_K_py(lib, kind, q, n, s0, ap, ai, sel)
        idx_min = int(np.argmin(d))
        if d[idx_min] >= 1.0:
            break
        sel[idx_min] = 1.0
    sel /= sel.sum()
    return sel


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--a2-only", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m74a] AST check: {ast_info}", flush=True)

    ap_g, ai_g, g27_is = build_g27_csr()
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    rng = np.random.default_rng(74001)

    try:
        fd_errs = run_fd_selftests(lib, ap_g, ai_g, rng)
        print(f"[m74a] FD self-tests PASS: {fd_errs}", flush=True)
        if args.selftest:
            print("[m74a] --selftest complete!", flush=True)
            return

        dptr = ctypes.POINTER(ctypes.c_double)
        iptr = ctypes.POINTER(ctypes.c_int)
        null_i = iptr()

        wits = load_c7_witnesses()
        hp = build_hperp_c7()
        s87 = build_s87_c7()
        p1 = build_p1star_c7()
        m72b_path = REPO / "research/08_open_exploration/2026-12-25_move72-cont-kkt-phase-transition-and-exact-rphi-p4-p5/results_m72b.json"
        p2_best = np.array(json.loads(m72b_path.read_text())["saved_best"]["P2_best"]["p"], dtype=np.float64)
        # Also load Move 72-A saved C_7^2..5 exact KKT vectors!
        m72a_path = REPO / "research/08_open_exploration/2026-12-25_move72-cont-kkt-phase-transition-and-exact-rphi-p4-p5/results_m72a.json"
        m72a_saved = json.loads(m72a_path.read_text())["saved_c7_vecs"]

        i5_pts = [(t, (2 * t) % 5) for t in range(5)]
        i5_sq_pts = [(a[0], a[1], b[0], b[1]) for a in i5_pts for b in i5_pts]
        i5_kf = [tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
        i5_5_def = [(a[0], a[1], a[2], a[3], 0) for a in i5_kf]  # size 25 defect in C_5^5

        def make_seeds(kind: int, q: int, n: int, s0: float, base_idx: list[int] | None, extra: list[tuple[str, np.ndarray]], n_rand: int) -> list[tuple[str, np.ndarray]]:
            N = 27 if kind == 2 else (q ** n)
            seeds: list[tuple[str, np.ndarray]] = []
            unif = np.full(N, 1.0 / N, dtype=np.float64)
            if base_idx is not None:
                p_in = np.zeros(N, dtype=np.float64)
                p_in[base_idx] = 1.0 / len(base_idx)
                seeds.append(("In_exact", p_in))
                for eps in (1e-4, 1e-3, 1e-2, 0.05, 0.2):
                    pj = (1.0 - eps) * p_in + eps * (rng.exponential(1.0, size=N))
                    pj = np.maximum(pj, 0.0); pj /= pj.sum()
                    seeds.append((f"In_jit_{eps:g}", pj))
                # Hole-plug seeds
                gI = apply_K_py(lib, kind, q, n, s0, ap_g, ai_g, p_in)
                fI = float(np.sum(p_in * gI))
                holes = np.where(gI < fI - 1e-12)[0]
                if len(holes) > 0:
                    uh = np.zeros(N, dtype=np.float64)
                    uh[holes] = 1.0 / len(holes)
                    for tau in (0.02, 0.05, 0.10, 0.25, 0.50):
                        ph = (1.0 - tau) * p_in + tau * uh
                        ph /= ph.sum()
                        seeds.append((f"In_hplug_{tau:g}", ph))
                # DomIS seed
                seeds.append(("DomIS", build_dom_is_seed(lib, kind, q, n, s0, ap_g, ai_g, base_idx, N)))
            seeds.extend(extra)
            seeds.append(("unif_jit", (unif + 0.05 * rng.random(N) / N) / (1.0 + 0.05 * float(np.mean(rng.random(N))))))
            for k in range(n_rand):
                rp = rng.exponential(1.0, size=N)
                rp /= rp.sum()
                seeds.append((f"rand_{k}", rp))
            # Normalize all
            out = []
            for nm, v in seeds:
                vc = np.maximum(np.asarray(v, dtype=np.float64), 0.0)
                vc /= vc.sum()
                out.append((nm, vc))
            return out

        def run_a1_case(label: str, kind: int, q: int, n: int, s0: float, seeds: list[tuple[str, np.ndarray]], pg_iters: int, alm_stg_it: int, polish_it: int, alm_cap: int = 24):
            N = 27 if kind == 2 else (q ** n)
            n_eff = 1 if kind == 2 else n
            ap_p = ap_g.ctypes.data_as(iptr) if kind == 2 else null_i
            ai_p = ai_g.ctypes.data_as(iptr) if kind == 2 else null_i

            ns = len(seeds)
            arr1 = np.ascontiguousarray(np.stack([s[1] for s in seeds], axis=0), dtype=np.float64)
            of1 = np.zeros(ns); ob1 = np.zeros(ns); ork1 = np.zeros(ns); ors1 = np.zeros(ns)
            osp1 = np.zeros(ns, dtype=np.int32); omc1 = np.zeros(ns); oit1 = np.zeros(ns, dtype=np.int32)
            lib.m74a_pgbb_f_batch(
                kind, q, n, s0, ap_p, ai_p, arr1.ctypes.data_as(dptr), ns, pg_iters,
                of1.ctypes.data_as(dptr), ob1.ctypes.data_as(dptr), ork1.ctypes.data_as(dptr),
                ors1.ctypes.data_as(dptr), osp1.ctypes.data_as(iptr), omc1.ctypes.data_as(dptr), oit1.ctypes.data_as(iptr),
            )
            basins_map: dict[tuple[float, float], tuple[int, dict]] = {}
            ver1 = []
            for i in range(ns):
                fv = float(of1[i])
                rec = {
                    "phase": "PGBB", "seed": seeds[i][0], "f": fv,
                    "rate": (fv ** (-1.0 / n_eff)) if fv > 0.0 else 0.0,
                    "bar_mu": float(ob1[i]), "rel_kkt": float(ork1[i]), "rel_sp": float(ors1[i]),
                    "supp": int(osp1[i]), "min_curv": float(omc1[i]), "iters": int(oit1[i]),
                    "strict_kkt": bool(ork1[i] <= 1e-9 and ors1[i] <= 1e-9),
                    "relaxed_kkt": bool(ork1[i] <= 1e-4 and ors1[i] <= 1e-4),
                    "local_min_2nd": bool(ork1[i] <= 1e-9 and ors1[i] <= 1e-9 and omc1[i] >= -1e-11),
                }
                if rec["strict_kkt"]:
                    ver1.append((i, rec))
                    key = (round(rec["bar_mu"], 6), round(rec["rate"], 6))
                    if key not in basins_map or rec["bar_mu"] < basins_map[key][1]["bar_mu"]:
                        basins_map[key] = (i, rec)

            # Build Phase II ALM seed pack (prioritize distinct Phase I basins + diverse raw seeds)
            alm_seeds: list[tuple[str, np.ndarray]] = []
            for _, (bi, br) in sorted(basins_map.items(), key=lambda kv: kv[1][1]["bar_mu"])[:8]:
                alm_seeds.append((f"B_{br['seed']}", arr1[bi].copy()))
            used = set(s[0] for s in alm_seeds)
            for nm, sv in seeds:
                if len(alm_seeds) >= alm_cap:
                    break
                if f"B_{nm}" not in used:
                    alm_seeds.append((nm, sv.copy()))

            na = len(alm_seeds)
            arr2 = np.ascontiguousarray(np.stack([s[1] for s in alm_seeds], axis=0), dtype=np.float64)
            of2 = np.zeros(na); ob2 = np.zeros(na); ork2 = np.zeros(na); ors2 = np.zeros(na)
            osp2 = np.zeros(na, dtype=np.int32); omc2 = np.zeros(na)
            lib.m74a_alm_barmu_batch(
                kind, q, n, s0, ap_p, ai_p, arr2.ctypes.data_as(dptr), na, alm_stg_it, polish_it,
                of2.ctypes.data_as(dptr), ob2.ctypes.data_as(dptr), ork2.ctypes.data_as(dptr),
                ors2.ctypes.data_as(dptr), osp2.ctypes.data_as(iptr), omc2.ctypes.data_as(dptr),
            )
            strict_all: list[tuple[np.ndarray, dict]] = [(arr1[i], r) for i, r in ver1]
            relaxed_all: list[tuple[np.ndarray, dict]] = []
            for i in range(na):
                fv = float(of2[i])
                rec = {
                    "phase": "ALM", "seed": alm_seeds[i][0], "f": fv,
                    "rate": (fv ** (-1.0 / n_eff)) if fv > 0.0 else 0.0,
                    "bar_mu": float(ob2[i]), "rel_kkt": float(ork2[i]), "rel_sp": float(ors2[i]),
                    "supp": int(osp2[i]), "min_curv": float(omc2[i]),
                    "strict_kkt": bool(ork2[i] <= 1e-9 and ors2[i] <= 1e-9),
                    "relaxed_kkt": bool(ork2[i] <= 1e-4 and ors2[i] <= 1e-4),
                    "local_min_2nd": bool(ork2[i] <= 1e-9 and ors2[i] <= 1e-9 and omc2[i] >= -1e-11),
                }
                if rec["strict_kkt"]:
                    strict_all.append((arr2[i], rec))
                    key = (round(rec["bar_mu"], 6), round(rec["rate"], 6))
                    if key not in basins_map or rec["bar_mu"] < basins_map[key][1]["bar_mu"]:
                        basins_map[key] = (-1, rec)
                if rec["relaxed_kkt"]:
                    relaxed_all.append((arr2[i], rec))

            best_strict_p, best_strict = (min(strict_all, key=lambda t: t[1]["bar_mu"]) if strict_all else (None, None))
            max_rate_p, max_rate = (max(strict_all, key=lambda t: t[1]["rate"]) if strict_all else (None, None))
            best_rel_p, best_rel = (min(relaxed_all, key=lambda t: t[1]["bar_mu"]) if relaxed_all else (None, None))

            summary = {
                "label": label, "kind": kind, "q": q, "n": n, "s0": s0,
                "n_pgbb_seeds": ns, "n_pgbb_strict": len(ver1),
                "n_alm_seeds": na, "n_strict_total": len(strict_all),
                "n_distinct_basins": len(basins_map),
                "basins": [kv[1][1] for kv in sorted(basins_map.items(), key=lambda kv: kv[1][1]["bar_mu"])[:8]],
                "min_bm_strict": best_strict,
                "max_rate_strict": max_rate,
                "min_bm_relaxed": best_rel,
            }
            return summary, best_strict_p, max_rate_p

        # -----------------------------------------------------------------
        # 1 & 2. Sub-part 74-A1 (skipped if --a2-only)
        # -----------------------------------------------------------------
        if args.a2_only:
            assert OUT_PATH.exists(), f"--a2-only requires existing {OUT_PATH}"
            prev = json.loads(OUT_PATH.read_text(encoding="utf-8"))
            a1_cal = prev["a1_cal"]
            a1_c7 = prev["a1_c7"]
            saved_vecs = prev["saved_vecs"]
            print("[m74a] --a2-only: loaded existing a1_cal, a1_c7, saved_vecs verbatim.", flush=True)
        else:
            a1_cal = {}
            saved_vecs: dict[str, dict] = {}
            for nm, kind, q, n, s0, b_idx in [
                ("C5_2_u1", 0, 5, 2, U1_C5, coords_to_idx(i5_pts, 5)),
                ("C5_2_0.65", 0, 5, 2, 0.650, coords_to_idx(i5_pts, 5)),
                ("C5_4_KF_u1", 0, 5, 4, U1_C5, coords_to_idx(i5_kf, 5)),
                ("C5_4_KF_0.65", 0, 5, 4, 0.650, coords_to_idx(i5_kf, 5)),
                ("C5_5_def_0.618", 0, 5, 5, U1_C5, coords_to_idx(i5_5_def, 5)),
                ("Cbar7_2_0.580", 1, 7, 2, 0.580, None),
                ("Cbar7_2_1.000", 1, 7, 2, 1.000, None),
                ("G27_0.200", 2, 27, 1, 0.200, g27_is),
                ("G27_0.250", 2, 27, 1, 0.250, g27_is),
                ("G27_0.300", 2, 27, 1, 0.300, g27_is),
                ("G27_0.500", 2, 27, 1, 0.500, g27_is),
            ]:
                seeds = make_seeds(kind, q, n, s0, b_idx, [], 12)
                summ, bp, _ = run_a1_case(nm, kind, q, n, s0, seeds, 8000, 180, 2000, alm_cap=16)
                a1_cal[nm] = summ
                if bp is not None and nm in ("C5_2_u1", "C5_4_KF_u1", "C5_4_KF_0.65", "C5_5_def_0.618"):
                    saved_vecs[nm] = {"kind": kind, "q": q, "n": n, "s0": s0, "p": bp.tolist(), "rec": summ["min_bm_strict"]}
                bs = summ["min_bm_strict"]
                print(f"[74-A1 CAL] {nm:15s}: strict={summ['n_strict_total']:2d} basins={summ['n_distinct_basins']:2d} bm={bs['bar_mu'] if bs else -1:.6f} rate={bs['rate'] if bs else -1:.6f} rk={bs['rel_kkt'] if bs else -1:.2e}", flush=True)

            s_grid = [0.560, 0.570, 0.580, 0.5924, 0.600, 0.618034, 0.630, 0.650, 0.700]
            is_map = {2: wits["I10"], 3: wits["I33"], 4: wits["I108"], 5: wits["I367"]}
            a1_c7: dict[str, list[dict]] = {}
            for n in (2, 3, 4, 5):
                N = 7 ** n
                pg_it = 15000 if n <= 4 else 10000
                alm_it = 220 if n <= 3 else (180 if n == 4 else 120)
                pol_it = 2500 if n <= 4 else 1500
                n_rand = 24 if n <= 4 else 16
                alm_cap = 24 if n <= 4 else 16
                rows = []
                for s0 in s_grid:
                    extra: list[tuple[str, np.ndarray]] = []
                    if n == 2:
                        extra.append(("p2star", p2_best.copy()))
                        extra.append(("p1sq", prod_vec(p1, p1)))
                    elif n == 3:
                        extra.append(("Hperp", hp.copy()))
                        extra.append(("S87", s87.copy()))
                        extra.append(("p2_p1", prod_vec(p2_best, p1)))
                    elif n == 4:
                        extra.append(("Hperp_p1", prod_vec(hp, p1)))
                        extra.append(("S87_p1", prod_vec(s87, p1)))
                        extra.append(("p2_sq", prod_vec(p2_best, p2_best)))
                    elif n == 5:
                        extra.append(("Hperp_p2", prod_vec(hp, p2_best)))
                        extra.append(("Hperp_p1sq", prod_vec(hp, prod_vec(p1, p1))))
                        extra.append(("S87_p2", prod_vec(s87, p2_best)))
                        extra.append(("W55555", make_indicator(wits["W55555"], 7, 5)))
                    for mk, mv in m72a_saved.items():
                        if mk.startswith(f"C7_{n}_") and "sparse" not in mk:
                            vec = np.array(mv["p"], dtype=np.float64)
                            if len(vec) == N:
                                extra.append((f"m72a_{mk}", vec))
                    seeds = make_seeds(0, 7, n, s0, coords_to_idx(is_map[n], 7), extra, n_rand)
                    summ, bp, rp = run_a1_case(f"C7_{n}_s{s0:.4f}", 0, 7, n, s0, seeds, pg_it, alm_it, pol_it, alm_cap=alm_cap)
                    rows.append(summ)
                    if bp is not None:
                        if n <= 4 or s0 in (0.580, 0.600, 0.650):
                            if n <= 4:
                                saved_vecs[f"C7_{n}_s{s0:.4f}_minbm"] = {"kind": 0, "q": 7, "n": n, "s0": s0, "p": bp.tolist(), "rec": summ["min_bm_strict"]}
                            else:
                                nz = np.nonzero(bp > 1e-14)[0]
                                saved_vecs[f"C7_{n}_s{s0:.4f}_minbm_sp"] = {
                                    "kind": 0, "q": 7, "n": n, "s0": s0, "N": N,
                                    "idx": [int(i) for i in nz], "val": [float(bp[i]) for i in nz],
                                    "rec": summ["min_bm_strict"],
                                }
                    if rp is not None and s0 in (0.580, 0.600, 0.650) and n <= 4:
                        saved_vecs[f"C7_{n}_s{s0:.4f}_maxrate"] = {"kind": 0, "q": 7, "n": n, "s0": s0, "p": rp.tolist(), "rec": summ["max_rate_strict"]}
                    bs = summ["min_bm_strict"]
                    br = summ["min_bm_relaxed"]
                    print(
                        f"[74-A1 C7^{n}] s0={s0:.4f}: strict={summ['n_strict_total']:2d} basins={summ['n_distinct_basins']:2d} "
                        f"bm={bs['bar_mu'] if bs else -1:.6f} rate={bs['rate'] if bs else -1:.6f} rk={bs['rel_kkt'] if bs else -1:.2e} "
                        f"sp={bs['rel_sp'] if bs else -1:.2e} (rel_bm={br['bar_mu'] if br else -1:.6f})",
                        flush=True,
                    )
                a1_c7[f"n{n}"] = rows

        # -----------------------------------------------------------------
        # 3. Sub-part 74-A2: Exact Hole Anatomy, tau_min & Dual Witnesses
        # -----------------------------------------------------------------
        a2_cases = [
            ("C5_2_I5", 0, 5, 2, i5_pts, [U1_C5, 0.650]),
            ("C5_4_KF", 0, 5, 4, i5_kf, [U1_C5, 0.650]),
            ("C5_5_def", 0, 5, 5, i5_5_def, [U1_C5, 0.650]),
            ("G27_I6", 2, 27, 1, [(v,) for v in g27_is], [0.200, 0.250, 0.300, 0.500]),
            ("C7_2_I10", 0, 7, 2, wits["I10"], [0.560, 0.580, 0.600, 0.618034, 0.650]),
            ("C7_3_I33", 0, 7, 3, wits["I33"], [0.560, 0.580, 0.600, 0.618034, 0.650]),
            ("C7_4_I108", 0, 7, 4, wits["I108"], [0.560, 0.580, 0.600, 0.618034, 0.650]),
            ("C7_5_I367", 0, 7, 5, wits["I367"], [0.560, 0.580, 0.600, 0.618034, 0.650]),
            ("C7_5_W55555", 0, 7, 5, wits["W55555"], [0.560, 0.580, 0.600, 0.618034, 0.650]),
            ("C7_6_I1120", 0, 7, 6, wits["I1120"], [0.560, 0.580, 0.600, 0.618034, 0.650]),
        ]

        a2_results = {}
        a2_halo_wits = {}
        for cname, kind, q, n, pts, s_list in a2_cases:
            N = 27 if kind == 2 else (q ** n)
            M_val = float(len(pts))
            idx_list = [p[0] for p in pts] if kind == 2 else coords_to_idx(pts, q)
            uI = np.zeros(N, dtype=np.float64)
            uI[idx_list] = 1.0 / M_val
            ap_p = ap_g.ctypes.data_as(iptr) if kind == 2 else null_i
            ai_p = ai_g.ctypes.data_as(iptr) if kind == 2 else null_i
            it_beta = 160 if N <= 2401 else (100 if N <= 16807 else 50)
            c_rows = []
            for s0 in s_list:
                gI = apply_K_py(lib, kind, q, n, s0, ap_g, ai_g, uI)
                dI = M_val * gI
                holes = np.where(dI < 1.0 - 1e-12)[0]
                d_min = float(np.min(dI))
                deep = np.where(dI <= d_min + 1e-9)[0]
                d_mean_hole = float(np.mean(dI[holes])) if len(holes) > 0 else 1.0
                # Exact hole self-energy
                if len(holes) > 0:
                    uh = np.zeros(N, dtype=np.float64)
                    uh[holes] = 1.0 / len(holes)
                    K_uh = apply_K_py(lib, kind, q, n, s0, ap_g, ai_g, uh)
                    hole_se = float(np.sum(uh * K_uh))
                else:
                    uh = np.full(N, 1.0 / N, dtype=np.float64)
                    hole_se = 0.0

                unif = np.full(N, 1.0 / N, dtype=np.float64)
                nl_it = 1800 if N <= 2401 else (1200 if N <= 16807 else 600)
                s0_lin_crit = ((27.0 / M_val - 1.0) / 10.0) if kind == 2 else ((q * (M_val ** (-1.0 / n)) - 1.0) / 2.0)

                def solve_nl_plug(tau: float, h_init: np.ndarray | None = None):
                    best = (1e30, 1.0 / M_val, 0.0, unif.copy())
                    inits = [unif]
                    if h_init is not None:
                        inits.append(h_init)
                    else:
                        inits.append(uh)
                    for h0 in inits:
                        hv = np.ascontiguousarray(h0.copy(), dtype=np.float64)
                        omr = ctypes.c_double(0.0); of = ctypes.c_double(0.0); obm = ctypes.c_double(0.0)
                        lib.m74a_nl_feas_plug(
                            kind, q, n, s0, ap_p, ai_p,
                            uI.ctypes.data_as(dptr), tau, hv.ctypes.data_as(dptr), nl_it,
                            ctypes.byref(omr), ctypes.byref(of), ctypes.byref(obm),
                        )
                        if omr.value < best[0]:
                            best = (float(omr.value), float(of.value), float(obm.value), hv)
                        if best[0] <= 1e-4:
                            break
                    return best[0], best[1], best[2], best[3]

                def bisect_nl():
                    if d_min >= 1.0 - 1e-12:
                        return True, 0.0, 0.0, 1.0 / M_val, 0.0, unif.copy()
                    mr1, f1, bm1, h1 = solve_nl_plug(1.0, unif)
                    if mr1 > 1e-4:
                        return False, None, mr1, f1, bm1, h1
                    lo, hi = 0.0, 1.0
                    best_mr, best_f, best_bm, best_h = mr1, f1, bm1, h1
                    for try_hi in (0.15, 0.35, 0.65):
                        mr, f, bm, hv = solve_nl_plug(try_hi, uh)
                        if mr <= 1e-4:
                            hi = try_hi
                            best_mr, best_f, best_bm, best_h = mr, f, bm, hv
                            break
                    for _ in range(12):
                        if hi - lo <= 2e-4:
                            break
                        mid = 0.5 * (lo + hi)
                        mr, f, bm, hv = solve_nl_plug(mid, best_h)
                        if mr <= 1e-4:
                            hi = mid
                            best_mr, best_f, best_bm, best_h = mr, f, bm, hv
                        else:
                            lo = mid
                    return True, hi, best_mr, best_f, best_bm, best_h

                def solve_lin_plug(tau: float, h_init: np.ndarray | None = None):
                    hv = (h_init.copy() if h_init is not None else uh.copy())
                    hv = np.ascontiguousarray(hv, dtype=np.float64)
                    omr = ctypes.c_double(0.0); of = ctypes.c_double(0.0); obm = ctypes.c_double(0.0)
                    onu = np.zeros(N, dtype=np.float64)
                    lib.m74a_minimax_plug(
                        kind, q, n, s0, ap_p, ai_p,
                        uI.ctypes.data_as(dptr), gI.ctypes.data_as(dptr), M_val, tau, 1,
                        hv.ctypes.data_as(dptr), it_beta,
                        ctypes.byref(omr), ctypes.byref(of), ctypes.byref(obm), onu.ctypes.data_as(dptr),
                    )
                    return float(omr.value), float(of.value), float(obm.value), hv, onu

                def bisect_lin():
                    if d_min >= 1.0 - 1e-12:
                        return True, 0.0, 0.0, 1.0 / M_val, 0.0, np.zeros(N), uh.copy()
                    # Exact linear feasibility gate at tau = 1.0 (unif achieves max_z (Kh)_z = ((1+2s0)/q)^n)
                    mr1, f1, bm1, h1, nu1 = solve_lin_plug(1.0, unif)
                    if mr1 > 1e-4 or s0 < s0_lin_crit - 1e-9:
                        return False, None, mr1, f1, bm1, h1, nu1
                    lo, hi = 0.0, 1.0
                    best_mr, best_f, best_bm, best_h, best_nu = mr1, f1, bm1, h1, nu1
                    for try_hi in (0.15, 0.35, 0.65):
                        mr, f, bm, hv, nu = solve_lin_plug(try_hi, best_h)
                        if mr <= 1e-4:
                            hi = try_hi
                            best_mr, best_f, best_bm, best_h, best_nu = mr, f, bm, hv, nu
                            break
                    for _ in range(12):
                        if hi - lo <= 2e-4:
                            break
                        mid = 0.5 * (lo + hi)
                        mr, f, bm, hv, nu = solve_lin_plug(mid, best_h)
                        if mr <= 1e-4:
                            hi = mid
                            best_mr, best_f, best_bm, best_h, best_nu = mr, f, bm, hv, nu
                        else:
                            lo = mid
                    return True, hi, best_mr, best_f, best_bm, best_h, best_nu

                nl_feas, tau_nl, mr_nl, f_nl, bm_nl, h_nl = bisect_nl()
                lin_feas, tau_lin, mr_lin, f_lin, bm_lin, h_lin, nu_lin = bisect_lin()

                # Analytic single-witness lower bounds on tau_min_lin
                def lb_of(nu: np.ndarray) -> float:
                    nd = float(np.sum(nu * dI))
                    if nd >= 1.0:
                        return 0.0
                    Knu = apply_K_py(lib, kind, q, n, s0, ap_g, ai_g, nu)
                    mx = float(M_val * np.max(Knu))
                    if mx <= nd:
                        return 0.0
                    return (1.0 - nd) / (mx - nd)

                ud = np.zeros(N, dtype=np.float64); ud[deep] = 1.0 / len(deep)
                lbs = {
                    "nu_hole": lb_of(uh),
                    "nu_deep": lb_of(ud),
                    "nu_LSE_star": lb_of(nu_lin),
                }
                best_gibbs_beta = 0.0; best_gibbs_lb = 0.0
                for beta in (2.0, 5.0, 10.0, 20.0, 50.0):
                    ex = np.exp(-beta * (dI - d_min))
                    nub = ex / float(np.sum(ex))
                    lv = lb_of(nub)
                    lbs[f"gibbs_{int(beta)}"] = lv
                    if lv > best_gibbs_lb:
                        best_gibbs_lb = lv; best_gibbs_beta = beta
                best_an_name = max(lbs.keys(), key=lambda k: lbs[k])
                best_an_lb = lbs[best_an_name]
                tight_ratio = (best_an_lb / tau_lin) if (lin_feas and tau_lin is not None and tau_lin > 1e-12) else (1.0 if (lin_feas and tau_lin == 0.0) else None)

                qtiles = [float(x) for x in np.quantile(dI, [0.0, 0.05, 0.25, 0.5, 0.75, 1.0])]
                rec = {
                    "s0": s0, "M": int(M_val), "N": N, "s0_lin_crit": s0_lin_crit,
                    "holes": int(len(holes)), "frac_holes": float(len(holes)) / N,
                    "d_min": d_min, "d_mean_hole": d_mean_hole, "n_deep": int(len(deep)),
                    "d_quantiles": qtiles, "hole_self_energy": hole_se,
                    "nl_feasible": nl_feas, "tau_min_nl": tau_nl, "nl_max_r": mr_nl, "nl_f": f_nl,
                    "nl_rate": (f_nl ** (-1.0 / (1 if kind == 2 else n))) if f_nl > 0 else 0.0,
                    "nl_bar_mu": bm_nl,
                    "lin_feasible": lin_feas, "tau_min_lin": tau_lin, "lin_max_r": mr_lin, "lin_bar_mu": bm_lin,
                    "lbs_lin": lbs, "best_gibbs_beta": best_gibbs_beta,
                    "best_an_name": best_an_name, "best_an_lb": best_an_lb,
                    "lb_over_tau_lin": tight_ratio,
                }
                c_rows.append(rec)
                if cname in ("C7_2_I10", "C7_3_I33", "C7_4_I108", "C7_5_I367") and abs(s0 - 0.580) < 1e-6:
                    nz_nl = np.nonzero(h_nl > 1e-12)[0]
                    nz_ln = np.nonzero(h_lin > 1e-12)[0]
                    a2_halo_wits[cname] = {
                        "q": q, "n": n, "s0": s0, "M": int(M_val), "N": N, "s0_lin_crit": s0_lin_crit,
                        "nl_feasible": nl_feas, "tau_min_nl": tau_nl,
                        "lin_feasible": lin_feas, "tau_min_lin": tau_lin,
                        "h_nl_idx": [int(i) for i in nz_nl], "h_nl_val": [float(h_nl[i]) for i in nz_nl],
                        "h_lin_idx": [int(i) for i in nz_ln], "h_lin_val": [float(h_lin[i]) for i in nz_ln],
                        "best_gibbs_beta": best_gibbs_beta,
                        "best_an_lb": best_an_lb,
                    }
                tnl_s = f"{tau_nl:.4f}" if tau_nl is not None else "INFEAS"
                tln_s = f"{tau_lin:.4f}" if tau_lin is not None else "INFEAS"
                tr_s = f"{tight_ratio*100:5.1f}%" if tight_ratio is not None else "  N/A "
                print(
                    f"[74-A2] {cname:11s} s0={s0:.4f} (crit={s0_lin_crit:.4f}): holes={rec['frac_holes']*100:5.2f}% d_min={d_min:.4f} "
                    f"tau_nl={tnl_s:>6s} (mr={mr_nl:.1e},bm={bm_nl:.4f}) tau_lin={tln_s:>6s} "
                    f"best_LB={best_an_name}:{best_an_lb:.4f} ({tr_s})",
                    flush=True,
                )
            a2_results[cname] = c_rows

        meta_out = {
            "campaign": "move74-wiles-exact-kkt-hole-obstruction-and-tilted-rphi",
            "script": Path(__file__).name,
            "ast": ast_info,
            "elapsed_s": time.perf_counter() - t0,
            "fd_errs": fd_errs,
            "threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
        }
        if args.a2_only:
            prev_meta = json.loads(OUT_PATH.read_text(encoding="utf-8"))["meta"]
            meta_out["elapsed_s"] = prev_meta["elapsed_s"]
            meta_out["a2_elapsed_s"] = time.perf_counter() - t0
        out = {
            "meta": meta_out,
            "a1_cal": a1_cal,
            "a1_c7": a1_c7,
            "a2_results": a2_results,
            "a2_halo_wits": a2_halo_wits,
            "saved_vecs": saved_vecs,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m74a] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} bytes) in {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
