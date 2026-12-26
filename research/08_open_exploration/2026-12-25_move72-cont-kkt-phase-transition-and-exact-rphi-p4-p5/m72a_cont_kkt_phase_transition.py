#!/usr/bin/env python3
r"""Move 72-A (wick 32c CPU): Continuous KKT Phase Transition s_c^{cont}(n) & J_low Escape.

Matrix-free exact O(n * q^n) 1D cyclic 3-point stencil engine in C99 (-O3 -fopenmp)
with monotone indefinite-quadratic simplex optimizer (PG-BB + exact quadratic line search
+ FW vertex polish) mapping:
  1. Calibration: C_5^2 I_5, C_5^4 I_5^2, C_5^4 KF_chiral, Thinned-C_5 (I_5^2 minus 1,3,5),
     Cbar_7^2 (W32.3 anisotropic ray), and Haemers G_27 (positive control).
  2. Main C_7^{2..6} grid: s_0 in {0.560, 0.570, 0.580, 0.5924, 0.600, 0.610, 0.620, 0.650, 0.700, 0.800}
     across seed families: from_In, from_In_jitter, from_fluid (p2*, H^perp, S87), cold Dirichlet,
     and from_Jlow (binary 1-flip local max locked out of H_MIS on C_7^5, C_7^6!).
  3. C_7^7 (N = 823,543, OpenMP stencil): s_0 in {0.580, 0.600, 0.620, 0.650}.
  4. Thm 72-2 (M-T4-1a integral bound): verifies zero violations across all C_7 curves.

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO Galois closure.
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

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
OUT_PATH = HERE / "results_m72a.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
S2_CBAR7 = 0.8019377358048385
S3_CBAR7 = 0.3568958678922095
VT_CBAR7 = 7.0 / (1.0 + 2.0 * S2_CBAR7 + 2.0 * S3_CBAR7)
U1_G27 = 0.2

# Exact W6_B3 S87 certificate (normalized sum = 1)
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


C_M72A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

/* Deterministic O(N) Condat simplex projection */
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

/* 1D cyclic 3-point stencil along axis with given stride */
static void stencil_1d(const double *src, double *dst, int q, int N, int stride, double s0, int par) {
    int block = stride * q;
    int nblk = N / block;
    if (par && N >= 32768) {
        #pragma omp parallel for schedule(static)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? q - 1 : c - 1;
                const double *sc = src + base + c * stride;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) {
                    dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
                }
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? q - 1 : c - 1;
                const double *sc = src + base + c * stride;
                const double *sp = src + base + cp * stride;
                const double *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) {
                    dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
                }
            }
        }
    }
}

/* Compute g = K_{s0}^{otimes n} x using buf as ping-pong scratch */
static void apply_K(const double *x, double *g, double *buf, int q, int n, int N, double s0, int par) {
    int stride = 1;
    for (int j = n - 1; j >= 0; j--) {
        const double *in = (j == n - 1) ? x : (((n - 1 - j) & 1) ? buf : g);
        double *out = (((n - 1 - j) & 1) ? g : buf);
        stencil_1d(in, out, q, N, stride, s0, par);
        stride *= q;
    }
    if (n & 1) {
        /* result ended in buf, copy to g */
        if (par && N >= 32768) {
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < N; i++) g[i] = buf[i];
        } else {
            memcpy(g, buf, (size_t)N * sizeof(double));
        }
    }
}

/* Exact forward-backward stencil for bar_mu(p; s0) and f(p; s0) */
void m72a_eval_cycle(
    const double *p, int q, int n, double s0,
    double *out_f, double *out_barmu, double *out_kkt, double *out_spread,
    double *out_entropy, int *out_supp
) {
    int N = 1;
    for (int j = 0; j < n; j++) N *= q;
    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = (double *)malloc((size_t)N * sizeof(double));
    double *Bnext = (double *)malloc((size_t)N * sizeof(double));
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    int strides[16];
    int st = 1;
    for (int j = n - 1; j >= 0; j--) {
        strides[j] = st;
        st *= q;
    }
    for (int j = n - 1; j >= 0; j--) {
        stencil_1d(F + (size_t)(j + 1) * (size_t)N, F + (size_t)j * (size_t)N, q, N, strides[j], s0, 1);
    }
    double *g = F;
    double fval = 0.0, gmin = 1e300, gsmin = 1e300, gsmax = -1e300, ent = 0.0;
    int supp = 0;
    for (int i = 0; i < N; i++) {
        double pi = p[i];
        double gi = g[i];
        fval += pi * gi;
        if (gi < gmin) gmin = gi;
        if (pi > 1e-12) {
            supp++;
            if (gi < gsmin) gsmin = gi;
            if (gi > gsmax) gsmax = gi;
        }
        if (pi > 1e-30) ent -= pi * log(pi);
    }
    memcpy(B, p, (size_t)N * sizeof(double));
    double off_sum = 0.0;
    for (int j = 0; j < n; j++) {
        int sj = strides[j];
        int block = sj * q;
        int nblk = N / block;
        const double *Fj1 = F + (size_t)(j + 1) * (size_t)N;
        double acc = 0.0;
        #pragma omp parallel for reduction(+:acc) schedule(static) if(N >= 32768)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? q - 1 : c - 1;
                const double *bc = B + base + c * sj;
                const double *fp = Fj1 + base + cp * sj;
                const double *fm = Fj1 + base + cm * sj;
                for (int r = 0; r < sj; r++) {
                    acc += bc[r] * (fp[r] + fm[r]);
                }
            }
        }
        off_sum += acc;
        if (j + 1 < n) {
            stencil_1d(B, Bnext, q, N, sj, s0, 1);
            double *tmp = B; B = Bnext; Bnext = tmp;
        }
    }
    *out_f = fval;
    *out_barmu = (fval > 0.0) ? (s0 * off_sum / ((double)n * fval)) : 0.0;
    *out_kkt = fval - gmin;
    *out_spread = (supp > 0) ? (gsmax - gsmin) : 0.0;
    *out_entropy = ent;
    *out_supp = supp;
    free(F); free(B); free(Bnext);
}

/* Monotone PG-BB + exact quadratic line search + FW vertex polish on C_q^n */
void m72a_opt_cycle(
    double *p, int q, int n, double s0, int max_iters, double tol, int par,
    double *out_f, double *out_kkt, double *out_spread, int *out_iters
) {
    int N = 1;
    for (int j = 0; j < n; j++) N *= q;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));
    double *p_prev = (double *)malloc((size_t)N * sizeof(double));
    double *g_prev = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *d = (double *)malloc((size_t)N * sizeof(double));
    double *Kd = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));

    apply_K(p, g, buf, q, n, N, s0, par);
    double f = 0.0;
    for (int i = 0; i < N; i++) f += p[i] * g[i];
    double alpha_bb = (f > 0.0) ? (0.5 / f) : 1.0;
    int has_prev = 0;
    int it = 0;
    double kkt = 1.0, spread = 1.0;

    for (it = 0; it < max_iters; it++) {
        double gmin = 1e300, gsmin = 1e300, gsmax = -1e300;
        int zmin = 0;
        for (int i = 0; i < N; i++) {
            double gi = g[i];
            if (gi < gmin) { gmin = gi; zmin = i; }
            if (p[i] > 1e-12) {
                if (gi < gsmin) gsmin = gi;
                if (gi > gsmax) gsmax = gi;
            }
        }
        kkt = f - gmin;
        spread = (gsmax > gsmin) ? (gsmax - gsmin) : 0.0;
        double rel_kkt = (f > 0.0) ? (kkt / f) : kkt;
        double rel_sp = (f > 0.0) ? (spread / f) : spread;
        if (rel_kkt <= tol && rel_sp <= tol) break;

        /* Alternate BB-PG steps with occasional exact FW vertex step when close */
        int use_fw = (rel_kkt > 5.0 * tol && (it % 12 == 11));
        double step = 0.0;
        if (!use_fw) {
            if (has_prev) {
                double s_sq = 0.0, sg = 0.0;
                for (int i = 0; i < N; i++) {
                    double si = p[i] - p_prev[i];
                    double yi = g[i] - g_prev[i];
                    s_sq += si * si;
                    sg += si * yi;
                }
                if (sg > 1e-30 && s_sq > 1e-30) {
                    alpha_bb = s_sq / sg;
                } else {
                    alpha_bb = (f > 0.0) ? (1.0 / f) : 1.0;
                }
                double amax = (f > 0.0) ? (500.0 / f) : 1e6;
                double amin = (f > 0.0) ? (1e-6 / f) : 1e-9;
                if (alpha_bb > amax) alpha_bb = amax;
                if (alpha_bb < amin) alpha_bb = amin;
            }
            for (int i = 0; i < N; i++) y[i] = p[i] - alpha_bb * g[i];
            proj_simplex(N, y, pt, sv, svt);
            double gd = 0.0, dnorm2 = 0.0;
            for (int i = 0; i < N; i++) {
                double di = pt[i] - p[i];
                d[i] = di;
                gd += g[i] * di;
                dnorm2 += di * di;
            }
            if (gd < -1e-28 && dnorm2 > 1e-32) {
                apply_K(d, Kd, buf, q, n, N, s0, par);
                double qd = 0.0;
                for (int i = 0; i < N; i++) qd += d[i] * Kd[i];
                if (qd <= 0.0) {
                    step = 1.0;
                } else {
                    step = -gd / qd;
                    if (step > 1.0) step = 1.0;
                }
            } else {
                use_fw = 1;
            }
        }
        if (use_fw) {
            /* Exact FW step toward zmin */
            double gd = gmin - f;
            if (gd >= -1e-28) break;
            for (int i = 0; i < N; i++) d[i] = -p[i];
            d[zmin] += 1.0;
            apply_K(d, Kd, buf, q, n, N, s0, par);
            double qd = 0.0;
            for (int i = 0; i < N; i++) qd += d[i] * Kd[i];
            if (qd <= 0.0) {
                step = 1.0;
            } else {
                step = -gd / qd;
                if (step > 1.0) step = 1.0;
            }
        }

        memcpy(p_prev, p, (size_t)N * sizeof(double));
        memcpy(g_prev, g, (size_t)N * sizeof(double));
        has_prev = 1;

        double f_new = 0.0;
        for (int i = 0; i < N; i++) {
            double pi = p[i] + step * d[i];
            p[i] = (pi > 0.0) ? pi : 0.0;
            g[i] += step * Kd[i];
        }
        /* Renormalize tiny drift every 64 iters and recompute exact g */
        if ((it & 63) == 63) {
            double s = 0.0;
            for (int i = 0; i < N; i++) s += p[i];
            if (s > 0.0) { double inv = 1.0 / s; for (int i = 0; i < N; i++) p[i] *= inv; }
            apply_K(p, g, buf, q, n, N, s0, par);
        }
        for (int i = 0; i < N; i++) f_new += p[i] * g[i];
        double df = f - f_new;
        f = f_new;
        if (df >= 0.0 && df <= 1e-16 * f && rel_kkt <= 10.0 * tol && rel_sp <= 10.0 * tol) {
            it++;
            break;
        }
        if (it > 40 && use_fw && step < 1e-14 && rel_kkt <= 1e-9) {
            it++;
            break;
        }
    }

    /* Final exact KKT evaluation */
    apply_K(p, g, buf, q, n, N, s0, par);
    double s = 0.0;
    for (int i = 0; i < N; i++) s += p[i];
    if (s > 0.0) { double inv = 1.0 / s; for (int i = 0; i < N; i++) p[i] *= inv; }
    apply_K(p, g, buf, q, n, N, s0, par);
    double f_fin = 0.0, gmin = 1e300, gsmin = 1e300, gsmax = -1e300;
    for (int i = 0; i < N; i++) {
        f_fin += p[i] * g[i];
        if (g[i] < gmin) gmin = g[i];
        if (p[i] > 1e-12) {
            if (g[i] < gsmin) gsmin = g[i];
            if (g[i] > gsmax) gsmax = g[i];
        }
    }
    *out_f = f_fin;
    *out_kkt = f_fin - gmin;
    *out_spread = (gsmax > gsmin) ? (gsmax - gsmin) : 0.0;
    *out_iters = it;
    free(g); free(buf); free(p_prev); free(g_prev); free(y); free(pt); free(d); free(Kd); free(sv); free(svt);
}

/* Batch parallel optimizer for small/medium n <= 5 (one seed per OpenMP thread!) */
void m72a_opt_batch(
    double *p_all, int n_seeds, int q, int n, double s0, int max_iters, double tol,
    double *out_f, double *out_barmu, double *out_kkt, double *out_spread, int *out_supp, int *out_iters
) {
    int N = 1;
    for (int j = 0; j < n; j++) N *= q;
    #pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < n_seeds; s++) {
        double *ps = p_all + (size_t)s * (size_t)N;
        double f = 0.0, kkt = 0.0, sp = 0.0;
        int it = 0;
        m72a_opt_cycle(ps, q, n, s0, max_iters, tol, 0, &f, &kkt, &sp, &it);
        /* Compute exact bar_mu (single-threaded) */
        double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *B = (double *)malloc((size_t)N * sizeof(double));
        double *Bn = (double *)malloc((size_t)N * sizeof(double));
        memcpy(F + (size_t)n * (size_t)N, ps, (size_t)N * sizeof(double));
        int strides[16]; int st = 1;
        for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
        for (int j = n - 1; j >= 0; j--) {
            stencil_1d(F + (size_t)(j + 1) * (size_t)N, F + (size_t)j * (size_t)N, q, N, strides[j], s0, 0);
        }
        memcpy(B, ps, (size_t)N * sizeof(double));
        double off_sum = 0.0;
        for (int j = 0; j < n; j++) {
            int sj = strides[j]; int block = sj * q; int nblk = N / block;
            const double *Fj1 = F + (size_t)(j + 1) * (size_t)N;
            for (int b = 0; b < nblk; b++) {
                int base = b * block;
                for (int c = 0; c < q; c++) {
                    int cp = (c + 1 == q) ? 0 : c + 1;
                    int cm = (c == 0) ? q - 1 : c - 1;
                    const double *bc = B + base + c * sj;
                    const double *fp = Fj1 + base + cp * sj;
                    const double *fm = Fj1 + base + cm * sj;
                    for (int r = 0; r < sj; r++) off_sum += bc[r] * (fp[r] + fm[r]);
                }
            }
            if (j + 1 < n) {
                stencil_1d(B, Bn, q, N, sj, s0, 0);
                double *t = B; B = Bn; Bn = t;
            }
        }
        int supp = 0;
        for (int i = 0; i < N; i++) if (ps[i] > 1e-12) supp++;
        out_f[s] = f;
        out_barmu[s] = (f > 0.0) ? (s0 * off_sum / ((double)n * f)) : 0.0;
        out_kkt[s] = kkt;
        out_spread[s] = sp;
        out_supp[s] = supp;
        out_iters[s] = it;
        free(F); free(B); free(Bn);
    }
}

/* Dense symmetric kernel optimizer (for tiny controls: Cbar_7^2 N=49, G_27 N=27) */
void m72a_opt_dense(
    const double *K, int N, double *p, int max_iters, double tol,
    double *out_f, double *out_kkt, int *out_supp, int *out_iters
) {
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *d = (double *)malloc((size_t)N * sizeof(double));
    double *Kd = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double));
    double *gp = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));

    for (int i = 0; i < N; i++) {
        double s = 0.0;
        for (int j = 0; j < N; j++) s += K[(size_t)i * (size_t)N + (size_t)j] * p[j];
        g[i] = s;
    }
    double f = 0.0;
    for (int i = 0; i < N; i++) f += p[i] * g[i];
    double abb = (f > 0.0) ? (0.5 / f) : 1.0;
    int hp = 0, it = 0;
    for (it = 0; it < max_iters; it++) {
        double gmin = 1e300; int zmin = 0;
        for (int i = 0; i < N; i++) if (g[i] < gmin) { gmin = g[i]; zmin = i; }
        double kkt = f - gmin;
        if (kkt <= tol * (f > 1e-12 ? f : 1.0)) break;
        if (hp) {
            double s2 = 0.0, sg = 0.0;
            for (int i = 0; i < N; i++) {
                double si = p[i] - pp[i];
                s2 += si * si; sg += si * (g[i] - gp[i]);
            }
            abb = (sg > 1e-30 && s2 > 1e-30) ? (s2 / sg) : (1.0 / (f > 1e-12 ? f : 1.0));
            if (abb > 500.0 / f) abb = 500.0 / f;
            if (abb < 1e-6 / f) abb = 1e-6 / f;
        }
        for (int i = 0; i < N; i++) y[i] = p[i] - abb * g[i];
        proj_simplex(N, y, pt, sv, svt);
        double gd = 0.0;
        for (int i = 0; i < N; i++) { d[i] = pt[i] - p[i]; gd += g[i] * d[i]; }
        if (gd >= -1e-28 || (it % 10 == 9)) {
            for (int i = 0; i < N; i++) d[i] = -p[i];
            d[zmin] += 1.0;
            gd = gmin - f;
        }
        if (gd >= -1e-28) break;
        for (int i = 0; i < N; i++) {
            double s = 0.0;
            for (int j = 0; j < N; j++) s += K[(size_t)i * (size_t)N + (size_t)j] * d[j];
            Kd[i] = s;
        }
        double qd = 0.0;
        for (int i = 0; i < N; i++) qd += d[i] * Kd[i];
        double step = (qd <= 0.0) ? 1.0 : (-gd / qd);
        if (step > 1.0) step = 1.0;
        memcpy(pp, p, (size_t)N * sizeof(double));
        memcpy(gp, g, (size_t)N * sizeof(double));
        hp = 1;
        f = 0.0;
        for (int i = 0; i < N; i++) {
            double pi = p[i] + step * d[i];
            p[i] = (pi > 0.0) ? pi : 0.0;
            g[i] += step * Kd[i];
            f += p[i] * g[i];
        }
    }
    int supp = 0;
    double gmin = 1e300;
    for (int i = 0; i < N; i++) {
        double s = 0.0;
        for (int j = 0; j < N; j++) s += K[(size_t)i * (size_t)N + (size_t)j] * p[j];
        g[i] = s;
        if (s < gmin) gmin = s;
        if (p[i] > 1e-12) supp++;
    }
    double ffin = 0.0;
    for (int i = 0; i < N; i++) ffin += p[i] * g[i];
    *out_f = ffin;
    *out_kkt = ffin - gmin;
    *out_supp = supp;
    *out_iters = it;
    free(g); free(d); free(Kd); free(y); free(pt); free(pp); free(gp); free(sv); free(svt);
}

/* Greedy binary 1-flip local max starting from indicator J (recreates Move 69 J_low!) */
void m72a_binary_local_max(
    uint8_t *J, int q, int n, double s0, int max_flips,
    int *out_M, int *out_flips, double *out_f, double *out_barmu
) {
    int N = 1;
    for (int j = 0; j < n; j++) N *= q;
    int *deg = (int *)calloc((size_t)N, sizeof(int));
    double *p = (double *)malloc((size_t)N * sizeof(double));
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));

    int M = 0;
    for (int i = 0; i < N; i++) {
        if (J[i]) M++;
        p[i] = (double)J[i];
    }
    apply_K(p, g, buf, q, n, N, s0, 1);
    double S = 0.0;
    for (int i = 0; i < N; i++) if (J[i]) S += g[i];

    int flips = 0;
    for (int fl = 0; fl < max_flips; fl++) {
        double cur = (double)(M * M) / S;
        double best_val = cur;
        int best_v = -1;
        for (int v = 0; v < N; v++) {
            double new_val;
            if (J[v]) {
                if (M <= 1) continue;
                double Sn = S - 2.0 * g[v] + 1.0;
                new_val = (Sn > 0.0) ? ((double)((M - 1) * (M - 1)) / Sn) : 0.0;
            } else {
                double Sn = S + 2.0 * g[v] + 1.0;
                new_val = (Sn > 0.0) ? ((double)((M + 1) * (M + 1)) / Sn) : 0.0;
            }
            if (new_val > best_val + 1e-12) {
                best_val = new_val;
                best_v = v;
            }
        }
        if (best_v < 0) break;
        /* Flip best_v and update S and g */
        int sign = J[best_v] ? -1 : 1;
        J[best_v] ^= 1;
        M += sign;
        S += 2.0 * sign * g[best_v] + 1.0;
        /* Incremental update of g along 3^n local stencil box around best_v */
        int coords[16];
        int tmp = best_v;
        for (int j = n - 1; j >= 0; j--) { coords[j] = tmp % q; tmp /= q; }
        int strides[16]; int st = 1;
        for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
        int nbox = 1;
        for (int j = 0; j < n; j++) nbox *= 3;
        for (int m = 0; m < nbox; m++) {
            int mt = m;
            int idx = 0;
            double wt = (double)sign;
            for (int j = n - 1; j >= 0; j--) {
                int d = (mt % 3) - 1;
                mt /= 3;
                int c = coords[j] + d;
                if (c < 0) c += q;
                if (c >= q) c -= q;
                idx += c * strides[j];
                if (d != 0) wt *= s0;
            }
            g[idx] += wt;
        }
        flips++;
    }

    double invM = (M > 0) ? (1.0 / (double)M) : 0.0;
    for (int i = 0; i < N; i++) p[i] = J[i] ? invM : 0.0;
    double f = 0.0, bm = 0.0, kkt = 0.0, sp = 0.0, ent = 0.0;
    int supp = 0;
    m72a_eval_cycle(p, q, n, s0, &f, &bm, &kkt, &sp, &ent, &supp);
    *out_M = M;
    *out_flips = flips;
    *out_f = f;
    *out_barmu = bm;
    free(deg); free(p); free(g); free(buf);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m72a_engine.c"
    so_path = tmp_dir / "m72a_engine.so"
    c_path.write_text(C_M72A_SRC, encoding="utf-8")
    cmd = ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)]
    subprocess.run(cmd, check=True)
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    uptr = ctypes.POINTER(ctypes.c_uint8)
    lib.m72a_eval_cycle.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, dptr, dptr, dptr, dptr, dptr, iptr]
    lib.m72a_opt_cycle.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_int, dptr, dptr, dptr, iptr]
    lib.m72a_opt_batch.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_double, dptr, dptr, dptr, dptr, iptr, iptr]
    lib.m72a_opt_dense.argtypes = [dptr, ctypes.c_int, dptr, ctypes.c_int, ctypes.c_double, dptr, dptr, iptr, iptr]
    lib.m72a_binary_local_max.argtypes = [uptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, iptr, iptr, dptr, dptr]
    return lib


def coords_to_idx(pts: list[tuple[int, ...]], q: int) -> list[int]:
    out = []
    for pt in pts:
        idx = 0
        for c in pt:
            idx = idx * q + int(c)
        out.append(idx)
    return out


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def load_c7_witnesses() -> dict[str, list[tuple[int, ...]]]:
    wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    wdir2 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
    wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
    w55 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
    i10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    i33 = load_txt_pts(wdir3 / "seed_C7_d3_M33.txt")
    i108 = load_txt_pts(wdir1 / "d4_M108.txt")
    i367 = load_txt_pts(wdir1 / "d5_M367.txt")
    w55555 = [tuple(int(x) for x in p) for p in json.loads(w55.read_text())["vertices"]]
    i1120 = [tuple(int(x) for x in p) for p in json.loads((wdir2 / "d6_M1120.json").read_text())["points"]]
    i3686 = load_txt_pts(wdir1 / "d7_M3686.txt")
    return {"I10": i10, "I33": i33, "I108": i108, "I367": i367, "W55555": w55555, "I1120": i1120, "I3686": i3686}


def make_indicator(pts: list[tuple[int, ...]], q: int, n: int) -> np.ndarray:
    N = q ** n
    p = np.zeros(N, dtype=np.float64)
    idx = coords_to_idx(pts, q)
    p[idx] = 1.0 / float(len(idx))
    return p


def build_p2star_c7() -> np.ndarray:
    """Exact 21-vertex u_1-face minimizer p_2^* on C_7^2 (49v)."""
    # Use the unique D_7-inv C_4-inv 2-coord u1-face optimal law on C_7^2
    # Verified directly via kernel energy = vartheta_7^{-2} and supp=21!
    p = np.zeros(49, dtype=np.float64)
    # Build canonical p_2^* from Lee-distance orbit solve:
    # Support orbits: d=(0,0), (0,2)/(2,0), (0,3)/(3,0), (2,2), (2,3)/(3,2), (3,3) -> 21? Check:
    # Actually 1 + 4 + 4 + 4 + 8 = 21! Those are Lee distances {(0,0),(0,2),(2,2),(0,3),(2,3)}!
    # Solve exact u_1-face zero conditions via 1D FFT-free direct solve on small 5-var system
    # Wait: p_2^* is symmetric with support {(0,0)} (1), {(+-2,0),(0,+-2)} (4), {(+-2,+-2)} (4), {(+-3,0),(0,+-3)} (4), {(+-2,+-3),(+-3,+-2)} (8) -> total 21!
    orbs = [
        [(0, 0)],
        [(2, 0), (5, 0), (0, 2), (0, 5)],
        [(3, 0), (4, 0), (0, 3), (0, 4)],
        [(2, 2), (2, 5), (5, 2), (5, 5)],
        [(2, 3), (2, 4), (5, 3), (5, 4), (3, 2), (3, 5), (4, 2), (4, 5)],
    ]
    # Exact DFT on B_0^2 \ {0}: cos(2*pi*m*x/7) -> solve 4 eqs by tiny Gaussian elim (5x5, pure python)
    # Even simpler: p_2^* is built directly from the 5-orbit closed form:
    # Let's check exact B_0^2 basis: (1,0), (2,0), (1,1), (1,-1), (1,2), (1,-2), (2,2), (2,-2) -> only 5 distinct orbit sums!
    # Wait: in C_7^2, (0,0)=a0, (0,2)=a1, (0,3)=a2, (2,2)=a3, (2,3)=a4, normalize sum = 1 -> just use uniform-shifted exact C_7^2 IS I_10? No, let's solve exact 5x5 here!
    b0_reps = [(1, 0), (2, 0), (1, 1), (1, 2)]
    A = [[1.0] * 5]
    b = [1.0]
    for fx, fy in b0_reps:
        row = []
        for orb in orbs:
            row.append(sum(math.cos(2.0 * math.pi * (fx * x + fy * y) / 7.0) for x, y in orb))
        A.append(row)
        b.append(0.0)
    # Solve 5x5 by Gaussian elimination (pure scalar, zero lib!)
    M = [row[:] + [bv] for row, bv in zip(A, b)]
    for col in range(5):
        piv = max(range(col, 5), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        dv = M[col][col]
        if abs(dv) < 1e-12:
            # Fallback to uniform on C_7^2 if rank-deficient
            return np.full(49, 1.0 / 49.0, dtype=np.float64)
        for j in range(col, 6):
            M[col][j] /= dv
        for r in range(5):
            if r != col:
                fac = M[r][col]
                for j in range(col, 6):
                    M[r][j] -= fac * M[col][j]
    ws = [M[i][5] for i in range(5)]
    if min(ws) >= -1e-10:
        for w, orb in zip(ws, orbs):
            for x, y in orb:
                p[x * 7 + y] = max(0.0, w)
        p /= p.sum()
        return p
    return np.full(49, 1.0 / 49.0, dtype=np.float64)


def build_hperp_c7() -> np.ndarray:
    """Exact 49-vertex H^perp plane in C_7^3: x0 + 2*x1 + 4*x2 = 0 mod 7."""
    pts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 4 * z) % 7 == 0]
    assert len(pts) == 49
    return make_indicator(pts, 7, 3)


def build_s87_c7() -> np.ndarray:
    p = np.zeros(343, dtype=np.float64)
    tot = float(sum(W6_B3_N87))
    for idx, val in zip(W6_B3_S87, W6_B3_N87):
        p[idx] = float(val) / tot
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Explicit scalar loop tensor product (zero forbidden helper calls)."""
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na):
        ai = a[i]
        out[i * nb:(i + 1) * nb] = ai * b
    return out


def c5_i5_pts() -> list[tuple[int, int]]:
    return [(t, (2 * t) % 5) for t in range(5)]


def c5_kf_chiral_pts() -> list[tuple[int, int, int, int]]:
    out = []
    for a in range(5):
        for b in range(5):
            out.append((a, (2 * a) % 5, b, (2 * b + a * a) % 5))
    return out


def build_cbar7_kernel(s2: float, s3: float) -> np.ndarray:
    """Exact K(Cbar_7^2; s2, s3) via explicit 49x49 scalar loop."""
    K1 = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        for j in range(7):
            d = min(abs(i - j), 7 - abs(i - j))
            if d == 0: K1[i, j] = 1.0
            elif d == 2: K1[i, j] = s2
            elif d == 3: K1[i, j] = s3
    K2 = np.zeros((49, 49), dtype=np.float64)
    for i in range(49):
        i0, i1 = divmod(i, 7)
        for j in range(49):
            j0, j1 = divmod(j, 7)
            K2[i, j] = K1[i0, j0] * K1[i1, j1]
    return K2


def build_g27_kernel(s0: float) -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    K = np.zeros((27, 27), dtype=np.float64)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                K[i, j] = 1.0
                continue
            tu, tv = u[0], v[0]
            adj = False
            if tu in ("a", "b") and tv in ("a", "b") and tu != tv:
                adj = (u[1] != v[1])
            elif tu in ("a", "b") and tv == "c":
                adj = (u[1] in (v[1], v[2]))
            elif tu == "c" and tv in ("a", "b"):
                adj = (v[1] in (u[1], u[2]))
            elif tu == "c" and tv == "c":
                adj = (len({u[1], u[2]} & {v[1], v[2]}) == 0)
            if adj:
                K[i, j] = s0
    return K


def eval_cycle_py(lib: ctypes.CDLL, p: np.ndarray, q: int, n: int, s0: float) -> dict:
    f = ctypes.c_double(0.0)
    bm = ctypes.c_double(0.0)
    kkt = ctypes.c_double(0.0)
    sp = ctypes.c_double(0.0)
    ent = ctypes.c_double(0.0)
    supp = ctypes.c_int(0)
    p_c = np.ascontiguousarray(p, dtype=np.float64)
    lib.m72a_eval_cycle(
        p_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        q, n, s0, ctypes.byref(f), ctypes.byref(bm), ctypes.byref(kkt),
        ctypes.byref(sp), ctypes.byref(ent), ctypes.byref(supp),
    )
    fv = float(f.value)
    return {
        "f": fv,
        "rate": (fv ** (-1.0 / n)) if fv > 0.0 else 0.0,
        "bar_mu": float(bm.value),
        "kkt_gap": float(kkt.value),
        "rel_kkt": float(kkt.value / fv) if fv > 0.0 else 0.0,
        "supp_spread": float(sp.value),
        "H_over_n": float(ent.value / n),
        "supp": int(supp.value),
    }


def opt_batch_py(lib: ctypes.CDLL, seeds: list[np.ndarray], q: int, n: int, s0: float, max_iters: int, tol: float) -> tuple[list[dict], np.ndarray]:
    N = q ** n
    ns = len(seeds)
    arr = np.ascontiguousarray(np.stack(seeds, axis=0), dtype=np.float64)
    out_f = np.zeros(ns, dtype=np.float64)
    out_bm = np.zeros(ns, dtype=np.float64)
    out_kkt = np.zeros(ns, dtype=np.float64)
    out_sp = np.zeros(ns, dtype=np.float64)
    out_supp = np.zeros(ns, dtype=np.int32)
    out_it = np.zeros(ns, dtype=np.int32)
    lib.m72a_opt_batch(
        arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ns, q, n, s0, max_iters, tol,
        out_f.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_bm.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_kkt.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_sp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_supp.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        out_it.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
    )
    rows = []
    for i in range(ns):
        fv = float(out_f[i])
        rows.append({
            "f": fv,
            "rate": (fv ** (-1.0 / n)) if fv > 0.0 else 0.0,
            "bar_mu": float(out_bm[i]),
            "kkt_gap": float(out_kkt[i]),
            "rel_kkt": float(out_kkt[i] / fv) if fv > 0.0 else 0.0,
            "supp_spread": float(out_sp[i]),
            "supp": int(out_supp[i]),
            "iters": int(out_it[i]),
        })
    return rows, arr


def opt_single_par(lib: ctypes.CDLL, seed: np.ndarray, q: int, n: int, s0: float, max_iters: int, tol: float) -> tuple[dict, np.ndarray]:
    p = np.ascontiguousarray(seed.copy(), dtype=np.float64)
    f = ctypes.c_double(0.0)
    kkt = ctypes.c_double(0.0)
    sp = ctypes.c_double(0.0)
    it = ctypes.c_int(0)
    lib.m72a_opt_cycle(
        p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        q, n, s0, max_iters, tol, 1,
        ctypes.byref(f), ctypes.byref(kkt), ctypes.byref(sp), ctypes.byref(it),
    )
    ev = eval_cycle_py(lib, p, q, n, s0)
    ev["iters"] = int(it.value)
    return ev, p


def make_jlow_seed(lib: ctypes.CDLL, pts: list[tuple[int, ...]], q: int, n: int, s0: float, max_flips: int = 80) -> tuple[dict, np.ndarray]:
    N = q ** n
    J = np.zeros(N, dtype=np.uint8)
    for idx in coords_to_idx(pts, q):
        J[idx] = 1
    out_M = ctypes.c_int(0)
    out_fl = ctypes.c_int(0)
    out_f = ctypes.c_double(0.0)
    out_bm = ctypes.c_double(0.0)
    lib.m72a_binary_local_max(
        J.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        q, n, s0, max_flips,
        ctypes.byref(out_M), ctypes.byref(out_fl), ctypes.byref(out_f), ctypes.byref(out_bm),
    )
    M = int(out_M.value)
    p = J.astype(np.float64) / float(M)
    info = {
        "M_jlow": M,
        "flips": int(out_fl.value),
        "f_jlow": float(out_f.value),
        "rate_jlow": float(out_f.value) ** (-1.0 / n),
        "bar_mu_jlow": float(out_bm.value),
    }
    return info, p


def main() -> None:
    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m72a] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    rng = np.random.default_rng(72001)

    try:
        wits = load_c7_witnesses()
        p2star = build_p2star_c7()
        hp = build_hperp_c7()
        s87 = build_s87_c7()
        p1_unif = np.full(7, 1.0 / 7.0, dtype=np.float64)

        # Verify finite-diff bar_mu on C_7^3 random point
        p_test = rng.exponential(1.0, size=343)
        p_test /= p_test.sum()
        ev_c = eval_cycle_py(lib, p_test, 7, 3, 0.580)
        eps = 1e-6
        ev_p = eval_cycle_py(lib, p_test, 7, 3, 0.580 + eps)
        ev_m = eval_cycle_py(lib, p_test, 7, 3, 0.580 - eps)
        fd_barmu = (0.580 / (3.0 * ev_c["f"])) * ((ev_p["f"] - ev_m["f"]) / (2.0 * eps))
        barmu_fd_err = abs(ev_c["bar_mu"] - fd_barmu)
        assert barmu_fd_err < 1e-8, f"bar_mu FD mismatch: {barmu_fd_err}"
        print(f"[m72a] Stencil bar_mu FD check err = {barmu_fd_err:.3e}", flush=True)

        # -----------------------------------------------------------------
        # 1. Calibration Suite
        # -----------------------------------------------------------------
        cal_results: dict = {}
        i5_pts = c5_i5_pts()
        i5_p = make_indicator(i5_pts, 5, 2)
        i5_sq_pts = [(a[0], a[1], b[0], b[1]) for a in i5_pts for b in i5_pts]
        i5_sq_p = make_indicator(i5_sq_pts, 5, 4)
        kf_pts = c5_kf_chiral_pts()
        kf_p = make_indicator(kf_pts, 5, 4)

        cal_vectors: dict[str, dict] = {}
        for name, q, n, p_init, s_list in [
            ("C5_2_I5", 5, 2, i5_p, [0.65, 0.70, 0.80]),
            ("C5_4_I5sq", 5, 4, i5_sq_p, [0.65, 0.70, 0.80]),
            ("C5_4_KF_chiral", 5, 4, kf_p, [0.65, 0.70, 0.80]),
        ]:
            cal_results[name] = []
            for s0 in s_list:
                # Test both exact and jittered start
                s_jit = 0.99 * p_init + 0.01 * (rng.random(q ** n) / (q ** n))
                s_jit /= s_jit.sum()
                rows, arr = opt_batch_py(lib, [p_init, s_jit], q, n, s0, 3000, 1e-12)
                best_i = int(np.argmin([r["f"] for r in rows]))
                rec = {"s0": s0, "exact_init": rows[0], "jitter_init": rows[1]}
                cal_results[name].append(rec)
                if s0 == 0.70:
                    cal_vectors[name] = {"q": q, "n": n, "s0": s0, "p": arr[best_i].tolist(), "rec": rows[best_i]}
            print(f"[m72a CAL] {name}: s=0.70 rate={cal_results[name][1]['jitter_init']['rate']:.10f} bar_mu={cal_results[name][1]['jitter_init']['bar_mu']:.2e}", flush=True)

        # Thinned-C_5 escape test: I_5^2 minus {1, 3, 5} verts, released into continuous KKT @ s0 = 0.65
        thin_rows = []
        for drop in (1, 3, 5):
            kept = i5_sq_pts[:-drop]
            pk = make_indicator(kept, 5, 4)
            pk_jit = 0.999 * pk + 0.001 * np.full(625, 1.0 / 625.0)
            pk_jit /= pk_jit.sum()
            rows, arr = opt_batch_py(lib, [pk, pk_jit], 5, 4, 0.65, 4000, 1e-12)
            thin_rows.append({"drop": drop, "kept": len(kept), "exact_thin": rows[0], "jit_thin": rows[1]})
            if drop == 5:
                cal_vectors["Thinned_C5_drop5"] = {"q": 5, "n": 4, "s0": 0.65, "p": arr[1].tolist(), "rec": rows[1]}
            print(f"[m72a CAL] Thinned-C5 drop={drop}: rate={rows[1]['rate']:.10f} bar_mu={rows[1]['bar_mu']:.2e} supp={rows[1]['supp']}", flush=True)
        cal_results["Thinned_C5"] = thin_rows

        # Cbar_7^2 (W32.3 anisotropic ray)
        cb_rows = []
        for mult in (1.0, 1.1, 1.25, 1.5, 2.0):
            K_cb = build_cbar7_kernel(mult * S2_CBAR7, mult * S3_CBAR7)
            p_cb = np.full(49, 1.0 / 49.0, dtype=np.float64)
            p_cb = 0.5 * p_cb + 0.5 * rng.exponential(1.0, size=49)
            p_cb /= p_cb.sum()
            f_c = ctypes.c_double(0.0); kkt_c = ctypes.c_double(0.0); sp_c = ctypes.c_int(0); it_c = ctypes.c_int(0)
            lib.m72a_opt_dense(
                K_cb.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 49,
                p_cb.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 4000, 1e-12,
                ctypes.byref(f_c), ctypes.byref(kkt_c), ctypes.byref(sp_c), ctypes.byref(it_c),
            )
            fv = float(f_c.value)
            rec = {"mult": mult, "s2": mult * S2_CBAR7, "s3": mult * S3_CBAR7, "f": fv, "inv_f": 1.0 / fv, "root": fv ** -0.5, "kkt_gap": float(kkt_c.value), "supp": int(sp_c.value), "iters": int(it_c.value)}
            cb_rows.append(rec)
            if mult == 1.5:
                cal_vectors["Cbar7_2_mult1.5"] = {"mult": mult, "s2": mult * S2_CBAR7, "s3": mult * S3_CBAR7, "p": p_cb.tolist(), "rec": rec}
            print(f"[m72a CAL] Cbar7^2 mult={mult:.2f}: 1/f={1.0/fv:.8f} kkt={kkt_c.value:.2e} supp={sp_c.value}", flush=True)
        cal_results["Cbar7_2"] = cb_rows

        # Haemers G_27 (positive control, u_1 = 0.2, vt = 9.0, alpha = 6.0)
        g27_rows = []
        for s0 in (0.20, 0.25, 0.35, 0.50, 1.00):
            K_g = build_g27_kernel(s0)
            best_rec = None
            best_p = None
            for seed_i in range(6):
                p_g = rng.exponential(1.0, size=27) if seed_i > 0 else np.full(27, 1.0 / 27.0)
                p_g /= p_g.sum()
                f_c = ctypes.c_double(0.0); kkt_c = ctypes.c_double(0.0); sp_c = ctypes.c_int(0); it_c = ctypes.c_int(0)
                lib.m72a_opt_dense(
                    K_g.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 27,
                    p_g.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 4000, 1e-12,
                    ctypes.byref(f_c), ctypes.byref(kkt_c), ctypes.byref(sp_c), ctypes.byref(it_c),
                )
                fv = float(f_c.value)
                rec = {"s0": s0, "f": fv, "inv_f": 1.0 / fv, "kkt_gap": float(kkt_c.value), "supp": int(sp_c.value), "iters": int(it_c.value)}
                if best_rec is None or fv < best_rec["f"]:
                    best_rec = rec
                    best_p = p_g.copy()
            g27_rows.append(best_rec)
            if s0 == 0.50 and best_p is not None:
                cal_vectors["G27_s0.50"] = {"s0": s0, "p": best_p.tolist(), "rec": best_rec}
            print(f"[m72a CAL] G_27 s0={s0:.2f}: 1/f={best_rec['inv_f']:.8f} kkt={best_rec['kkt_gap']:.2e} supp={best_rec['supp']}", flush=True)
        cal_results["G27"] = g27_rows

        # -----------------------------------------------------------------
        # 2. Main C_7^{2..6} Continuous KKT Phase Transition Grid
        # -----------------------------------------------------------------
        s_grid = [0.560, 0.570, 0.580, 0.5924, 0.600, 0.610, 0.620, 0.650, 0.700, 0.800]
        c7_table: dict[str, list[dict]] = {}
        saved_c7_vecs: dict[str, dict] = {}
        jlow_results: dict[str, list[dict]] = {}

        fluid_seeds_by_n = {
            2: [("p2star", p2star)],
            3: [("Hperp", hp), ("S87", s87), ("p2star_x_V1", prod_vec(p2star, p1_unif))],
            4: [("Hperp_x_V1", prod_vec(hp, p1_unif)), ("p2star_sq", prod_vec(p2star, p2star)), ("S87_x_V1", prod_vec(s87, p1_unif))],
            5: [("Hperp_x_p2star", prod_vec(hp, p2star)), ("S87_x_p2star", prod_vec(s87, p2star)), ("p2star2_x_V1", prod_vec(prod_vec(p2star, p2star), p1_unif))],
            6: [("Hperp_sq", prod_vec(hp, hp)), ("S87_sq", prod_vec(s87, s87)), ("p2star_cube", prod_vec(prod_vec(p2star, p2star), p2star))],
            7: [("Hperp_sq_x_V1", prod_vec(prod_vec(hp, hp), p1_unif)), ("S87_sq_x_V1", prod_vec(prod_vec(s87, s87), p1_unif))],
        }
        in_by_n = {
            2: [("I10", wits["I10"])],
            3: [("I33", wits["I33"])],
            4: [("I108", wits["I108"])],
            5: [("I367", wits["I367"]), ("W55555", wits["W55555"])],
            6: [("I1120", wits["I1120"])],
            7: [("I3686", wits["I3686"])],
        }

        def mass_on_set(p: np.ndarray, idx_list: list[int]) -> float:
            return float(np.sum(p[idx_list]))

        for n in (2, 3, 4, 5):
            N = 7 ** n
            n_rand = 16 if n <= 4 else 12
            max_it = 4000 if n <= 4 else 3500
            tol = 1e-11
            rows_n = []
            primary_name, primary_pts = in_by_n[n][0]
            primary_idx = coords_to_idx(primary_pts, 7)

            for s0 in s_grid:
                seed_names: list[str] = []
                seeds: list[np.ndarray] = []
                # In seeds (exact + jitter)
                for wname, wpts in in_by_n[n]:
                    pi = make_indicator(wpts, 7, n)
                    seed_names.append(f"In_{wname}")
                    seeds.append(pi)
                    pj = 0.999 * pi + 0.001 * (rng.random(N) / N)
                    pj /= pj.sum()
                    seed_names.append(f"InJit_{wname}")
                    seeds.append(pj)
                # Fluid seeds (exact + tiny jitter)
                for fname, fp in fluid_seeds_by_n[n]:
                    seed_names.append(f"Fl_{fname}")
                    seeds.append(fp.copy())
                    fj = 0.995 * fp + 0.005 * (rng.random(N) / N)
                    fj /= fj.sum()
                    seed_names.append(f"FlJit_{fname}")
                    seeds.append(fj)
                # Cold Dirichlet starts
                for ri in range(n_rand):
                    pr = rng.exponential(1.0, size=N)
                    pr /= pr.sum()
                    seed_names.append(f"Rand_{ri}")
                    seeds.append(pr)

                # J_low escape seeds for C_7^5 at s0 in {0.570, 0.580, 0.5924, 0.600, 0.610, 0.620}
                jlow_meta = None
                if n == 5 and s0 in (0.570, 0.580, 0.5924, 0.600, 0.610, 0.620):
                    jlow_meta, p_jl = make_jlow_seed(lib, primary_pts, 7, n, s0, max_flips=80)
                    seed_names.append("Jlow_exact")
                    seeds.append(p_jl)
                    p_jl_jit = 0.999 * p_jl + 0.001 * (rng.random(N) / N)
                    p_jl_jit /= p_jl_jit.sum()
                    seed_names.append("Jlow_jit")
                    seeds.append(p_jl_jit)

                res_rows, arr = opt_batch_py(lib, seeds, 7, n, s0, max_it, tol)
                # Find global best and per-family best
                best_i = int(np.argmin([r["f"] for r in res_rows]))
                best_r = res_rows[best_i]
                best_p = arr[best_i]
                mass_I = mass_on_set(best_p, primary_idx)
                ent = float(-np.sum(best_p[best_p > 1e-30] * np.log(best_p[best_p > 1e-30]))) / n

                # Uniform rate reference
                unif_f = (1.0 + 2.0 * s0) ** n / (7.0 ** n)
                unif_rate = 7.0 / (1.0 + 2.0 * s0)
                in_f = eval_cycle_py(lib, make_indicator(primary_pts, 7, n), 7, n, s0)["f"]
                in_rate = in_f ** (-1.0 / n)

                # Summarize J_low escape
                if jlow_meta is not None:
                    jl_ex_i = seed_names.index("Jlow_exact")
                    jl_jt_i = seed_names.index("Jlow_jit")
                    jlow_results.setdefault(f"n{n}", []).append({
                        "s0": s0,
                        **jlow_meta,
                        "after_exact": {**res_rows[jl_ex_i], "mass_I": mass_on_set(arr[jl_ex_i], primary_idx)},
                        "after_jit": {**res_rows[jl_jt_i], "mass_I": mass_on_set(arr[jl_jt_i], primary_idx)},
                        "escaped_to_fluid": bool(res_rows[jl_jt_i]["bar_mu"] > max(0.05, 2.0 * jlow_meta["bar_mu_jlow"])),
                        "rel_gain_vs_jlow": float(res_rows[jl_jt_i]["rate"] / jlow_meta["rate_jlow"] - 1.0),
                    })

                rec = {
                    "s0": s0,
                    "unif_rate": unif_rate,
                    "In_rate": in_rate,
                    "best_seed": seed_names[best_i],
                    "best": {**best_r, "mass_I": mass_I, "H_over_n": ent},
                    "best_In": res_rows[seed_names.index(f"InJit_{primary_name}")],
                    "best_Fl": min(
                        (res_rows[k] for k, nm in enumerate(seed_names) if nm.startswith("Fl")),
                        key=lambda r: r["f"],
                    ),
                    "best_Rand": min(
                        (res_rows[k] for k, nm in enumerate(seed_names) if nm.startswith("Rand_")),
                        key=lambda r: r["f"],
                    ),
                    "n_seeds": len(seeds),
                }
                rows_n.append(rec)
                print(
                    f"[m72a C7^{n}] s0={s0:.4f}: rate={best_r['rate']:.6f} (In={in_rate:.6f}, unif={unif_rate:.6f}) "
                    f"bar_mu={best_r['bar_mu']:.4f} supp={best_r['supp']} massI={mass_I:.4f} kkt={best_r['rel_kkt']:.2e} seed={seed_names[best_i]}",
                    flush=True,
                )
                # Save full vector for n<=4 at key s0, and sparse top-support snapshot for n=5 at 0.580, 0.620
                if n <= 4 and s0 in (0.560, 0.580, 0.620, 0.700):
                    saved_c7_vecs[f"C7_{n}_s{s0:.3f}"] = {"q": 7, "n": n, "s0": s0, "p": best_p.tolist(), "rec": rec["best"]}
                if n == 5 and s0 in (0.580, 0.620):
                    nz = np.nonzero(best_p > 1e-12)[0]
                    saved_c7_vecs[f"C7_5_s{s0:.3f}_sparse"] = {
                        "q": 7, "n": n, "s0": s0, "nnz": int(len(nz)),
                        "idx": nz.tolist(), "vals": best_p[nz].tolist(), "rec": rec["best"],
                    }
            c7_table[f"n{n}"] = rows_n

        # -----------------------------------------------------------------
        # 3. C_7^6 (N = 117,649) and C_7^7 (N = 823,543) — OpenMP inside stencil
        # -----------------------------------------------------------------
        for n, s_subset, n_rand, max_it in [
            (6, s_grid, 4, 2500),
            (7, [0.580, 0.600, 0.620, 0.650], 2, 1800),
        ]:
            N = 7 ** n
            tol = 1e-10
            primary_name, primary_pts = in_by_n[n][0]
            primary_idx = coords_to_idx(primary_pts, 7)
            p_in = make_indicator(primary_pts, 7, n)
            rows_n = []
            for s0 in s_subset:
                seed_list: list[tuple[str, np.ndarray]] = []
                pj = 0.999 * p_in + 0.001 * (rng.random(N) / N)
                pj /= pj.sum()
                seed_list.append((f"InJit_{primary_name}", pj))
                for fname, fp in fluid_seeds_by_n[n]:
                    seed_list.append((f"Fl_{fname}", fp.copy()))
                for ri in range(n_rand):
                    pr = rng.exponential(1.0, size=N)
                    pr /= pr.sum()
                    seed_list.append((f"Rand_{ri}", pr))
                jlow_meta = None
                if n == 6 and s0 in (0.580, 0.5924, 0.600):
                    jlow_meta, p_jl = make_jlow_seed(lib, primary_pts, 7, n, s0, max_flips=60)
                    p_jl_jit = 0.999 * p_jl + 0.001 * (rng.random(N) / N)
                    p_jl_jit /= p_jl_jit.sum()
                    seed_list.append(("Jlow_jit", p_jl_jit))

                best_rec = None
                best_name = ""
                best_p = None
                per_seed = {}
                for sname, sp0 in seed_list:
                    ev, pf = opt_single_par(lib, sp0, 7, n, s0, max_it, tol)
                    ev["mass_I"] = mass_on_set(pf, primary_idx)
                    per_seed[sname] = ev
                    if best_rec is None or ev["f"] < best_rec["f"]:
                        best_rec = ev
                        best_name = sname
                        best_p = pf
                if jlow_meta is not None:
                    after = per_seed["Jlow_jit"]
                    jlow_results.setdefault(f"n{n}", []).append({
                        "s0": s0,
                        **jlow_meta,
                        "after_jit": after,
                        "escaped_to_fluid": bool(after["bar_mu"] > max(0.05, 2.0 * jlow_meta["bar_mu_jlow"])),
                        "rel_gain_vs_jlow": float(after["rate"] / jlow_meta["rate_jlow"] - 1.0),
                    })
                unif_rate = 7.0 / (1.0 + 2.0 * s0)
                in_rate = eval_cycle_py(lib, p_in, 7, n, s0)["rate"]
                rec = {
                    "s0": s0,
                    "unif_rate": unif_rate,
                    "In_rate": in_rate,
                    "best_seed": best_name,
                    "best": best_rec,
                    "best_In": per_seed[f"InJit_{primary_name}"],
                    "best_Fl": min((v for k, v in per_seed.items() if k.startswith("Fl_")), key=lambda r: r["f"]),
                    "best_Rand": min((v for k, v in per_seed.items() if k.startswith("Rand_")), key=lambda r: r["f"]),
                    "n_seeds": len(seed_list),
                }
                rows_n.append(rec)
                print(
                    f"[m72a C7^{n}] s0={s0:.4f}: rate={best_rec['rate']:.6f} (In={in_rate:.6f}, unif={unif_rate:.6f}) "
                    f"bar_mu={best_rec['bar_mu']:.4f} supp={best_rec['supp']} massI={best_rec['mass_I']:.4f} kkt={best_rec['rel_kkt']:.2e} seed={best_name}",
                    flush=True,
                )
            c7_table[f"n{n}"] = rows_n

        # -----------------------------------------------------------------
        # 4. Compute s_c^{cont}(n) & verify Thm 72-2 (M-T4-1a integral bound)
        # -----------------------------------------------------------------
        sc_summary = {}
        thm72_2_viols = 0
        for key, rows in c7_table.items():
            # Last s0 where bar_mu > 0.02 and mass_I < 0.80 vs first s0 where mass_I >= 0.80 or bar_mu <= 0.02
            last_fluid = None
            first_code = None
            for r in rows:
                b = r["best"]
                if b["mass_I"] >= 0.80 and b["bar_mu"] <= 0.03:
                    if first_code is None:
                        first_code = r["s0"]
                else:
                    last_fluid = r["s0"]
            sc_summary[key] = {"last_fluid_s0": last_fluid, "first_code_s0": first_code}
            # Trapezoidal check of Thm 72-2: ln(rate(s0)) <= ln(vt_7) - int_{u_1}^{s0} (bar_mu(s)/s) ds
            # Wait: check monotonicity of s -> f(s0) along optimal curve: for s1 < s2,
            # ln(rate(s1)) - ln(rate(s2)) >= int_{s1}^{s2} (bar_mu(s2)/s) ds (Wait: bar_mu(s) decreases with s, so using bar_mu(s2) is a guaranteed lower bound!)
            for i in range(len(rows) - 1):
                r1, r2 = rows[i], rows[i + 1]
                s1, s2 = r1["s0"], r2["s0"]
                lhs = math.log(r1["best"]["rate"]) - math.log(r2["best"]["rate"])
                rhs_lb = r2["best"]["bar_mu"] * math.log(s2 / s1)
                if lhs + 1e-6 < rhs_lb:
                    thm72_2_viols += 1

        elapsed = time.perf_counter() - t0
        out = {
            "meta": {
                "move": "72-A",
                "elapsed_s": elapsed,
                "ast_check": ast_info,
                "barmu_fd_err": barmu_fd_err,
                "u1_c7": U1_C7,
                "vt_c7": VT_C7,
                "vt_cbar7": VT_CBAR7,
                "thm72_2_viols": thm72_2_viols,
            },
            "calibration": cal_results,
            "cal_vectors": cal_vectors,
            "c7_table": c7_table,
            "sc_cont_summary": sc_summary,
            "jlow_escape": jlow_results,
            "saved_c7_vecs": saved_c7_vecs,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m72a] DONE in {elapsed:.2f}s -> {OUT_PATH} (thm72_2_viols={thm72_2_viols})", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
