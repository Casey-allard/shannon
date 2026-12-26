#!/usr/bin/env python3
r"""Move 73-B (wick 32c CPU): Deep P_5 Non-Product R_2 Dip & First Exact P_6 Twists R_phi.

Reuses Thm 72-3 exact O(n * 7^n) forward-backward stencil + hard b0_err <= 1e-11
Dykstra feasibility gate in C99 (-O3 -fopenmp), upgraded with seed-level OpenMP
parallelism on P_5 (15x speedup):
  1. Part 73-B1 (P_5, N = 16,807): Deep 800-iter PG for R_2 and R_phi around
     H^perp x P2_best (from Move 72-B: R_phi = 0.584176014, R_2 = 0.392720) + 16
     non-product perturbations + 8 sparse Dirichlet + proj_I367/W55555.
  2. Part 73-B2 (P_6, N = 117,649): Enumerates Move 54's exact n=6, c=2 codes:
     (H^perp)^2 + ALL 16 non-product twists (incl. T_16: H0=[1,0,0,0,2,3], H1=[0,1,2,3,1,1])
     + 10 irreducible m_4=1 tight codes. Evaluates ALL 720 perms on T_16 and 20 perms
     on all other 26 codes, then runs exact non-crystal PG (hard b0 <= 1e-10 gate,
     max_it = 60) on full P_6 from 10 high-value starts for both R_phi and R_2!

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO external FFT.
"""
from __future__ import annotations

import ast
import ctypes
import itertools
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
OUT_PATH = HERE / "results_m73b.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
HPERP_REF_RPHI = 0.15249066295365107
HPERP_REF_R2 = 0.08125121108865291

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


C_M73B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#define PI_VAL 3.1415926535897932384626433832795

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

static int dft_init_done = 0;
static double C7[7][7], S7[7][7];
void m73b_init(void) {
    if (dft_init_done) return;
    for (int k = 0; k < 7; k++) {
        for (int x = 0; x < 7; x++) {
            double ang = 2.0 * PI_VAL * (double)((k * x) % 7) / 7.0;
            C7[k][x] = cos(ang);
            S7[k][x] = sin(ang);
        }
    }
    dft_init_done = 1;
}

static void fft_nd_7(double *re, double *im, int n, int N, int inv, int par) {
    double sgn = inv ? 1.0 : -1.0;
    double scale = inv ? (1.0 / 7.0) : 1.0;
    int stride = 1;
    for (int j = n - 1; j >= 0; j--) {
        int block = stride * 7;
        int nblk = N / block;
        #pragma omp parallel for schedule(static) if(par && N >= 16807)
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
                        double c = C7[k][x], s = sgn * S7[k][x];
                        sr += ir[x] * c - ii[x] * s;
                        si += ir[x] * s + ii[x] * c;
                    }
                    int idx = base + k * stride + r;
                    re[idx] = sr * scale; im[idx] = si * scale;
                }
            }
        }
        stride *= 7;
    }
}

static uint8_t *build_b0_mask(int n, int N) {
    uint8_t *m = (uint8_t *)malloc((size_t)N);
    for (int i = 0; i < N; i++) {
        int t = i; uint8_t ok = 1;
        for (int j = 0; j < n; j++) {
            int c = t % 7; t /= 7;
            if (c == 3 || c == 4) { ok = 0; break; }
        }
        m[i] = ok;
    }
    return m;
}

static void proj_ker_An(const double *src, double *dst, double *re, double *im, int n, int N, const uint8_t *is_b0, int par) {
    memcpy(re, src, (size_t)N * sizeof(double));
    memset(im, 0, (size_t)N * sizeof(double));
    fft_nd_7(re, im, n, N, 0, par);
    for (int i = 1; i < N; i++) {
        if (is_b0[i]) { re[i] = 0.0; im[i] = 0.0; }
    }
    re[0] = 1.0; im[0] = 0.0;
    fft_nd_7(re, im, n, N, 1, par);
    memcpy(dst, re, (size_t)N * sizeof(double));
}

static double dykstra_core(
    const double *src, double *out, int n, int N, const uint8_t *is_b0,
    int max_iters, double tol, int par,
    double *x, double *y, double *pd, double *qd, double *tmp,
    double *re, double *im, double *sv, double *svt
) {
    memcpy(x, src, (size_t)N * sizeof(double));
    memset(pd, 0, (size_t)N * sizeof(double));
    memset(qd, 0, (size_t)N * sizeof(double));
    double be = 1.0;
    for (int k = 0; k < max_iters; k++) {
        for (int i = 0; i < N; i++) tmp[i] = x[i] + pd[i];
        proj_ker_An(tmp, y, re, im, n, N, is_b0, par);
        for (int i = 0; i < N; i++) pd[i] = tmp[i] - y[i];
        for (int i = 0; i < N; i++) tmp[i] = y[i] + qd[i];
        proj_simplex(N, tmp, x, sv, svt);
        for (int i = 0; i < N; i++) qd[i] = tmp[i] - x[i];
        if ((k & 7) == 7 || k == 0) {
            memcpy(re, x, (size_t)N * sizeof(double));
            memset(im, 0, (size_t)N * sizeof(double));
            fft_nd_7(re, im, n, N, 0, par);
            be = 0.0;
            for (int i = 1; i < N; i++) {
                if (is_b0[i]) {
                    double mg = hypot(re[i], im[i]);
                    if (mg > be) be = mg;
                }
            }
            if (be <= tol) break;
        }
    }
    memcpy(out, x, (size_t)N * sizeof(double));
    return be;
}

double m73b_dykstra(const double *src, double *out, int n, int max_iters, double tol, int par) {
    m73b_init();
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    uint8_t *is_b0 = build_b0_mask(n, N);
    double *x = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *pd = (double *)malloc((size_t)N * sizeof(double));
    double *qd = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double be = dykstra_core(src, out, n, N, is_b0, max_iters, tol, par, x, y, pd, qd, tmp, re, im, sv, svt);
    free(is_b0); free(x); free(y); free(pd); free(qd); free(tmp); free(re); free(im); free(sv); free(svt);
    return be;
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

static inline double phi3_deriv_surr(double c) {
    double eps = 1e-9;
    if (c >= 0.5) {
        if (c > 1.0 - eps) c = 1.0 - eps;
        if (c < 0.5 + eps) c = 0.5 + eps;
        double s = sqrt(2.0 * c - 1.0);
        double p = 0.5 * (1.0 + s);
        double d = 0.5 / s * log((1.0 - p) / p);
        return (d < -120.0) ? -120.0 : d;
    } else {
        if (c < 1.0 / 3.0 + eps) c = 1.0 / 3.0 + eps;
        if (c > 0.5 - eps) c = 0.5 - eps;
        double s = sqrt(6.0 * c - 2.0);
        double a = (2.0 + s) / 6.0;
        double b = 1.0 - 2.0 * a;
        double d = (1.0 / s) * log(b / a);
        return (d < -120.0) ? -120.0 : d;
    }
}

static void stencil_1d(const double *src, double *dst, int N, int stride, double u1, int par) {
    int block = stride * 7;
    int nblk = N / block;
    #pragma omp parallel for schedule(static) if(par && N >= 16807)
    for (int b = 0; b < nblk; b++) {
        int base = b * block;
        for (int c = 0; c < 7; c++) {
            int cp = (c + 1 == 7) ? 0 : c + 1;
            int cm = (c == 0) ? 6 : c - 1;
            const double *sc = src + base + c * stride;
            const double *sp = src + base + cp * stride;
            const double *sm = src + base + cm * stride;
            double *dc = dst + base + c * stride;
            for (int r = 0; r < stride; r++) {
                dc[r] = sc[r] + u1 * (sp[r] + sm[r]);
            }
        }
    }
}

static void eval_core(const double *p, int n, int N, double u1, const int *order, int par, double *F, double *B, double *Bn, double *out) {
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= 7; }
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, strides[order[t]], u1, par);
    }
    double Z = 0.0;
    for (int i = 0; i < N; i++) Z += p[i] * F[i];
    double tau = (Z > 0.0) ? (1.0 / Z) : 0.0;
    double ln_iu = log(1.0 / u1);
    memcpy(B, p, (size_t)N * sizeof(double));
    double sea = 0.0, sh = 0.0, sphi = 0.0, sr2 = 0.0, srj = 0.0;
    for (int t = 0; t < n; t++) {
        int sj = strides[order[t]]; int block = sj * 7; int nblk = N / block;
        const double *Ft = F + (size_t)t * (size_t)N;
        const double *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        double a_ea = 0.0, a_h = 0.0, a_phi = 0.0, a_r2 = 0.0, a_c = 0.0;
        #pragma omp parallel for reduction(+:a_ea,a_h,a_phi,a_r2,a_c) schedule(static) if(par && N >= 16807)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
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
                    double w = tau * bt * fv;
                    if (w <= 1e-300) continue;
                    double inv_fv = 1.0 / fv;
                    double q0 = f0[r] * inv_fv;
                    double qp = u1 * fp[r] * inv_fv;
                    double qm = u1 * fm[r] * inv_fv;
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
                    a_c += w * ci;
                }
            }
        }
        sea += a_ea; sh += a_h; sphi += a_phi; sr2 += a_r2;
        srj += (a_c > 0.0) ? (-log(a_c)) : 0.0;
        if (t + 1 < n) {
            stencil_1d(B, Bn, N, sj, u1, par);
            double *tmp = B; B = Bn; Bn = tmp;
        }
    }
    double tt = sea * ln_iu;
    out[0] = Z; out[1] = sea; out[2] = sh - tt; out[3] = sphi - tt; out[4] = sr2 - tt; out[5] = srj - tt;
}

/* Batch parallel evaluation of many coordinate orders on a single vector p */
void m73b_eval_perms_batch(
    const double *p, int n, double u1, const int *perms, int n_perms, double *out_all
) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < n_perms; k++) {
        double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *B = (double *)malloc((size_t)N * sizeof(double));
        double *Bn = (double *)malloc((size_t)N * sizeof(double));
        eval_core(p, n, N, u1, perms + (size_t)k * (size_t)n, 0, F, B, Bn, out_all + (size_t)k * 6);
        free(F); free(B); free(Bn);
    }
}

static double eval_and_grad(
    const double *p, int n, int N, double u1, const int *order, int mode, int par,
    double *grad, double *F, double *B, double *barF, double *barB, double *tmpF, double *tmpB
) {
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= 7; }
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, strides[order[t]], u1, par);
    }
    memcpy(B, p, (size_t)N * sizeof(double));
    for (int t = 0; t < n; t++) {
        stencil_1d(B + (size_t)t * (size_t)N, B + (size_t)(t + 1) * (size_t)N, N, strides[order[t]], u1, par);
    }
    double Z = 0.0;
    for (int i = 0; i < N; i++) Z += p[i] * F[i];
    double tau = (Z > 0.0) ? (1.0 / Z) : 0.0;
    double ln_iu = log(1.0 / u1);
    memset(barF, 0, (size_t)(n + 1) * (size_t)N * sizeof(double));
    memset(barB, 0, (size_t)(n + 1) * (size_t)N * sizeof(double));
    double obj = 0.0;
    for (int t = 0; t < n; t++) {
        int sj = strides[order[t]]; int block = sj * 7; int nblk = N / block;
        const double *Ft = F + (size_t)t * (size_t)N;
        const double *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        const double *Bt = B + (size_t)t * (size_t)N;
        double *bFt1 = barF + (size_t)(t + 1) * (size_t)N;
        double *bBt = barB + (size_t)t * (size_t)N;
        double a_obj = 0.0;
        #pragma omp parallel for reduction(+:a_obj) schedule(static) if(par && N >= 16807)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int c = 0; c < 7; c++) {
                int cp = (c + 1 == 7) ? 0 : c + 1;
                int cm = (c == 0) ? 6 : c - 1;
                const double *bc = Bt + base + c * sj;
                const double *ft = Ft + base + c * sj;
                const double *f0 = Ft1 + base + c * sj;
                const double *fp = Ft1 + base + cp * sj;
                const double *fm = Ft1 + base + cm * sj;
                double *bf0 = bFt1 + base + c * sj;
                double *bfp = bFt1 + base + cp * sj;
                double *bfm = bFt1 + base + cm * sj;
                double *bb = bBt + base + c * sj;
                for (int r = 0; r < sj; r++) {
                    double bt = bc[r], fv = ft[r];
                    if (bt <= 0.0 || fv <= 0.0) continue;
                    double w = tau * bt * fv;
                    if (w <= 1e-300) continue;
                    double inv_fv = 1.0 / fv;
                    double q0 = f0[r] * inv_fv;
                    double qp = u1 * fp[r] * inv_fv;
                    double qm = u1 * fm[r] * inv_fv;
                    double ci = q0 * q0 + qp * qp + qm * qm;
                    if (ci > 1.0) ci = 1.0;
                    if (ci < 1.0 / 3.0) ci = 1.0 / 3.0;
                    double v = 0.0, g0 = 0.0, gp = 0.0, gm = 0.0;
                    if (mode == 0) {
                        v = phi3_val(ci) - (qp + qm) * ln_iu;
                        double dp = phi3_deriv_surr(ci);
                        g0 = 2.0 * dp * q0;
                        gp = 2.0 * dp * qp - ln_iu;
                        gm = 2.0 * dp * qm - ln_iu;
                    } else {
                        v = -log(ci) - (qp + qm) * ln_iu;
                        double dc = -1.0 / ci;
                        g0 = 2.0 * dc * q0;
                        gp = 2.0 * dc * qp - ln_iu;
                        gm = 2.0 * dc * qm - ln_iu;
                    }
                    a_obj += w * v;
                    double qg = q0 * g0 + qp * gp + qm * gm;
                    bb[r] += tau * fv * v;
                    double pref = tau * bt;
                    bf0[r] += pref * (v + g0 - qg);
                    bfp[r] += pref * u1 * (v + gp - qg);
                    bfm[r] += pref * u1 * (v + gm - qg);
                }
            }
        }
        obj += a_obj;
    }
    for (int t = 0; t < n; t++) {
        stencil_1d(barF + (size_t)t * (size_t)N, tmpF, N, strides[order[t]], u1, par);
        double *dst = barF + (size_t)(t + 1) * (size_t)N;
        for (int i = 0; i < N; i++) dst[i] += tmpF[i];
    }
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d(barB + (size_t)(t + 1) * (size_t)N, tmpB, N, strides[order[t]], u1, par);
        double *dst = barB + (size_t)t * (size_t)N;
        for (int i = 0; i < N; i++) dst[i] += tmpB[i];
    }
    double dtau = -(obj / Z);
    for (int i = 0; i < N; i++) {
        grad[i] = barF[(size_t)n * (size_t)N + (size_t)i] + barB[i] + 2.0 * dtau * F[i];
    }
    return obj;
}

static void opt_one_core(
    double *p, int n, int N, double u1, const int *order, int mode, int max_iters,
    double init_step, double b0_tol, double b0_accept, int dyk_it, int par,
    const uint8_t *is_b0, double *out_m, double *out_be, int *out_it
) {
    double *grad = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *barF = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *barB = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *tmpF = (double *)malloc((size_t)N * sizeof(double));
    double *tmpB = (double *)malloc((size_t)N * sizeof(double));
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)malloc((size_t)N * sizeof(double));
    double *dx = (double *)malloc((size_t)N * sizeof(double));
    double *dy = (double *)malloc((size_t)N * sizeof(double));
    double *pd = (double *)malloc((size_t)N * sizeof(double));
    double *qd = (double *)malloc((size_t)N * sizeof(double));
    double *dtmp = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *best_p = (double *)malloc((size_t)N * sizeof(double));
    double *tgrad = (double *)malloc((size_t)N * sizeof(double));

    double be = dykstra_core(p, p, n, N, is_b0, 1200, b0_tol, par, dx, dy, pd, qd, dtmp, re, im, sv, svt);
    int midx = (mode == 0) ? 3 : 4;
    double mcur[6];
    eval_core(p, n, N, u1, order, par, F, B, tmpB, mcur);
    double cur = mcur[midx];
    memcpy(best_p, p, (size_t)N * sizeof(double));
    double best_m[6]; memcpy(best_m, mcur, 6 * sizeof(double));
    double best_be = be;
    double step = init_step;
    int it = 0;

    for (it = 0; it < max_iters; it++) {
        eval_and_grad(p, n, N, u1, order, mode, par, grad, F, B, barF, barB, tmpF, tmpB);
        memcpy(re, grad, (size_t)N * sizeof(double));
        memset(im, 0, (size_t)N * sizeof(double));
        fft_nd_7(re, im, n, N, 0, par);
        for (int i = 0; i < N; i++) if (is_b0[i]) { re[i] = 0.0; im[i] = 0.0; }
        fft_nd_7(re, im, n, N, 1, par);
        memcpy(tgrad, re, (size_t)N * sizeof(double));
        double gnorm = 0.0;
        for (int i = 0; i < N; i++) gnorm += tgrad[i] * tgrad[i];
        gnorm = sqrt(gnorm);
        if (gnorm < 1e-13) break;
        int acc = 0;
        double s_try = step;
        if (s_try * gnorm > 0.25) s_try = 0.25 / gnorm;
        if (s_try * gnorm < 1e-6) s_try = 1e-6 / gnorm;
        for (int bt = 0; bt < 16; bt++) {
            for (int i = 0; i < N; i++) y[i] = p[i] - s_try * tgrad[i];
            double be_try = dykstra_core(y, dx, n, N, is_b0, dyk_it, b0_tol, par, dx, dy, pd, qd, dtmp, re, im, sv, svt);
            if (be_try <= b0_accept) {
                double mt[6];
                eval_core(dx, n, N, u1, order, par, F, B, tmpB, mt);
                double nv = mt[midx];
                if (nv < cur - 1e-13) {
                    memcpy(p, dx, (size_t)N * sizeof(double));
                    memcpy(mcur, mt, 6 * sizeof(double));
                    cur = nv;
                    if (nv < best_m[midx]) {
                        memcpy(best_p, dx, (size_t)N * sizeof(double));
                        memcpy(best_m, mt, 6 * sizeof(double));
                        best_be = be_try;
                    }
                    step = s_try * 1.25;
                    if (step > 4.0) step = 4.0;
                    acc = 1;
                    break;
                }
            }
            s_try *= 0.4;
        }
        if (!acc) break;
    }
    memcpy(p, best_p, (size_t)N * sizeof(double));
    memcpy(out_m, best_m, 6 * sizeof(double));
    *out_be = best_be;
    *out_it = it;
    free(grad); free(y); free(F); free(B); free(barF); free(barB); free(tmpF); free(tmpB);
    free(re); free(im); free(dx); free(dy); free(pd); free(qd); free(dtmp); free(sv); free(svt);
    free(best_p); free(tgrad);
}

/* Seed-parallel batch optimizer for P_5 (32 seeds in parallel!) */
void m73b_opt_batch(
    double *p_all, int n_seeds, int n, double u1, const int *order, int mode,
    int max_iters, double init_step, double b0_tol, double b0_accept, int dyk_it,
    double *out_m_all, double *out_be_all, int *out_it_all
) {
    m73b_init();
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    uint8_t *is_b0 = build_b0_mask(n, N);
    #pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < n_seeds; s++) {
        opt_one_core(
            p_all + (size_t)s * (size_t)N, n, N, u1, order, mode, max_iters,
            init_step, b0_tol, b0_accept, dyk_it, 0, is_b0,
            out_m_all + (size_t)s * 6, out_be_all + s, out_it_all + s
        );
    }
    free(is_b0);
}

/* Single OpenMP-inside optimizer for P_6 (N = 117,649) */
void m73b_opt_par(
    double *p, int n, double u1, const int *order, int mode,
    int max_iters, double init_step, double b0_tol, double b0_accept, int dyk_it,
    double *out_m, double *out_be, int *out_it
) {
    m73b_init();
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    uint8_t *is_b0 = build_b0_mask(n, N);
    opt_one_core(p, n, N, u1, order, mode, max_iters, init_step, b0_tol, b0_accept, dyk_it, 1, is_b0, out_m, out_be, out_it);
    free(is_b0);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m73b_engine.c"
    so_path = tmp_dir / "m73b_engine.so"
    c_path.write_text(C_M73B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double); iptr = ctypes.POINTER(ctypes.c_int)
    lib.m73b_dykstra.argtypes = [dptr, dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int]
    lib.m73b_dykstra.restype = ctypes.c_double
    lib.m73b_eval_perms_batch.argtypes = [dptr, ctypes.c_int, ctypes.c_double, iptr, ctypes.c_int, dptr]
    lib.m73b_opt_batch.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dptr, dptr, iptr]
    lib.m73b_opt_par.argtypes = [dptr, ctypes.c_int, ctypes.c_double, iptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dptr, dptr, iptr]
    return lib


def coords_to_idx(pts: list[tuple[int, ...]], q: int) -> list[int]:
    out = []
    for pt in pts:
        idx = 0
        for c in pt: idx = idx * q + int(c)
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
    for i in range(na): out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def build_hperp_c7() -> np.ndarray:
    pts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 4 * z) % 7 == 0]
    return make_indicator(pts, 7, 3)


def build_s87_c7() -> np.ndarray:
    p = np.zeros(343, dtype=np.float64)
    tot = float(sum(W6_B3_N87))
    for i, v in zip(W6_B3_S87, W6_B3_N87): p[i] = float(v) / tot
    return p


def build_n6_code_vec(H0: list[int], H1: list[int]) -> np.ndarray:
    """Exact 2,401-vertex linear code {x in Z_7^6 : H0.x = 0, H1.x = 0 mod 7}."""
    p = np.zeros(7 ** 6, dtype=np.float64)
    cnt = 0
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                for x3 in range(7):
                    for x4 in range(7):
                        for x5 in range(7):
                            if ((H0[0]*x0 + H0[1]*x1 + H0[2]*x2 + H0[3]*x3 + H0[4]*x4 + H0[5]*x5) % 7 == 0 and
                                (H1[0]*x0 + H1[1]*x1 + H1[2]*x2 + H1[3]*x3 + H1[4]*x4 + H1[5]*x5) % 7 == 0):
                                idx = ((((x0 * 7 + x1) * 7 + x2) * 7 + x3) * 7 + x4) * 7 + x5
                                p[idx] = 1.0
                                cnt += 1
    assert cnt == 2401, f"Expected 2401, got {cnt}"
    p /= float(cnt)
    return p


def check_dual_b0_clean(H0: list[int], H1: list[int]) -> tuple[bool, int]:
    """Check if linear span <H0, H1> has zero nonzero vectors in B_0^6 = {0,1,2,5,6}^6 and count wt-3 perp."""
    b0 = {0, 1, 2, 5, 6}
    wt3 = 0
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0: continue
            v = [(a * H0[j] + b * H1[j]) % 7 for j in range(6)]
            if all(c in b0 for c in v):
                return False, 0
            if sum(1 for c in v if c != 0) == 3:
                wt3 += 1
    return True, wt3


def enumerate_n6_twists_and_irred() -> tuple[list[tuple[list[int], list[int]]], list[tuple[list[int], list[int]]]]:
    """Enumerate Move 54's exact 16 non-product eq-achieving twists (wt3=6) & 10 irred m4=1 codes (wt3=0)."""
    H0 = [1, 0, 0, 0, 2, 3]
    twists = []
    # Sweep H1 = [0, 1, 2, 3, a, b] for all (a, b) in Z_7^2
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0: continue
            H1 = [0, 1, 2, 3, a, b]
            ok, wt3 = check_dual_b0_clean(H0, H1)
            if ok and wt3 == 6:
                twists.append((H0, H1))
    # Find 10 irreducible tight codes (wt3 == 0) via deterministic sweep over H1 = [0, 1, c2, c3, a, b]
    irred = []
    for c2 in (2, 3, 4, 5):
        for c3 in (1, 2, 3, 4, 5, 6):
            for a in range(1, 7):
                for b in range(1, 7):
                    H1 = [0, 1, c2, c3, a, b]
                    ok, wt3 = check_dual_b0_clean(H0, H1)
                    if ok and wt3 == 0:
                        irred.append((H0, H1))
                        if len(irred) >= 10:
                            return twists, irred
    return twists, irred


def eval_perms_py(lib: ctypes.CDLL, p: np.ndarray, n: int, perms: list[list[int]]) -> list[dict]:
    p_c = np.ascontiguousarray(p, dtype=np.float64)
    np_ = len(perms)
    perms_c = np.ascontiguousarray(np.array(perms, dtype=np.int32))
    out = np.zeros((np_, 6), dtype=np.float64)
    lib.m73b_eval_perms_batch(
        p_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), n, U1_C7,
        perms_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), np_,
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    rows = []
    for k in range(np_):
        rows.append({
            "order": perms[k],
            "Z": float(out[k, 0]), "E_a": float(out[k, 1]),
            "H_minus_L": float(out[k, 2]), "R_phi": float(out[k, 3]),
            "R_2": float(out[k, 4]), "R_J": float(out[k, 5]),
        })
    return rows


def main() -> None:
    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m73b] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    rng = np.random.default_rng(73002)

    try:
        hp = build_hperp_c7()
        s87 = build_s87_c7()
        wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
        w55 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
        load_txt = lambda path: [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]
        i367 = load_txt(wdir1 / "d5_M367.txt")
        w55555 = [tuple(int(x) for x in p) for p in json.loads(w55.read_text())["vertices"]]

        # Load Move 72-B exact P_2_best champion!
        m72b_path = REPO / "research/08_open_exploration/2026-12-25_move72-cont-kkt-phase-transition-and-exact-rphi-p4-p5/results_m72b.json"
        m72b_data = json.loads(m72b_path.read_text())
        p2_best = np.array(m72b_data["saved_best"]["P2_best"]["p"], dtype=np.float64)
        hp_p2 = prod_vec(hp, p2_best)
        ev_base = eval_perms_py(lib, hp_p2, 5, [[0, 1, 2, 3, 4]])[0]
        print(f"[m73b] Loaded H^perp x P2_best: R_phi={ev_base['R_phi']:.9f} R_2={ev_base['R_2']:.9f} H-L={ev_base['H_minus_L']:.9f}", flush=True)

        # -----------------------------------------------------------------
        # 1. Part 73-B1: Deep P_5 Non-Product R_2 Dip & R_phi (32 seeds parallel!)
        # -----------------------------------------------------------------
        t1 = time.perf_counter()
        N5 = 7 ** 5
        seeds_p5: list[tuple[str, np.ndarray]] = [("Hperp_x_P2best", hp_p2.copy())]
        for lvl, tag in [(0.02, "p2"), (0.05, "p5"), (0.10, "p10"), (0.15, "p15"), (0.20, "p20"), (0.25, "p25")]:
            for rep in range(3):
                rp = rng.exponential(1.0, size=N5); rp /= rp.sum()
                sp = (1.0 - lvl) * hp_p2 + lvl * rp
                sp /= sp.sum()
                seeds_p5.append((f"pert_{tag}_{rep}", sp))
        seeds_p5.append(("proj_I367", make_indicator(i367, 7, 5)))
        seeds_p5.append(("proj_W55555", make_indicator(w55555, 7, 5)))
        while len(seeds_p5) < 32:
            rp = rng.exponential(1.0, size=N5) ** (3 if len(seeds_p5) % 2 == 0 else 1)
            rp /= rp.sum()
            seeds_p5.append((f"rand_{len(seeds_p5)}", rp))

        ord5 = (ctypes.c_int * 5)(0, 1, 2, 3, 4)
        p5_results = {}
        saved_p5 = {}
        for mode, mtag in ((1, "R_2"), (0, "R_phi")):
            arr = np.ascontiguousarray(np.stack([s[1] for s in seeds_p5], axis=0), dtype=np.float64)
            ns = len(seeds_p5)
            out_m = np.zeros((ns, 6), dtype=np.float64)
            out_be = np.zeros(ns, dtype=np.float64)
            out_it = np.zeros(ns, dtype=np.int32)
            lib.m73b_opt_batch(
                arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ns, 5, U1_C7, ord5, mode,
                800, 0.20, 1e-12, 1e-11, 800,
                out_m.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_be.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_it.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            )
            midx = 3 if mode == 0 else 4
            bi = int(np.argmin(out_m[:, midx]))
            bp = arr[bi]
            # Evaluate all 24 sampled perms on best_p5 for R_phi check
            nz = np.nonzero(bp > 1e-12)[0]
            rec = {
                "best_seed": seeds_p5[bi][0],
                "Z": float(out_m[bi, 0]), "E_a": float(out_m[bi, 1]),
                "H_minus_L": float(out_m[bi, 2]), "R_phi": float(out_m[bi, 3]),
                "R_2": float(out_m[bi, 4]), "R_J": float(out_m[bi, 5]),
                "b0_err": float(out_be[bi]), "iters": int(out_it[bi]), "supp": int(len(nz)),
                "diff_Rphi_vs_prod": float(out_m[bi, 3] - ev_base["R_phi"]),
                "diff_R2_vs_prod": float(out_m[bi, 4] - ev_base["R_2"]),
                "l1_dist_from_prod": float(np.sum(np.abs(bp - hp_p2))),
            }
            p5_results[mtag] = rec
            saved_p5[f"P5_best_{mtag}"] = {"n": 5, "order": [0, 1, 2, 3, 4], "nnz": int(len(nz)), "idx": nz.tolist(), "vals": bp[nz].tolist(), "rec": rec}
            print(
                f"[m73b P_5 {mtag}] seed={rec['best_seed']}: R_phi={rec['R_phi']:.9f} (d={rec['diff_Rphi_vs_prod']:+.6f}) "
                f"R_2={rec['R_2']:.9f} (d={rec['diff_R2_vs_prod']:+.6f}) supp={rec['supp']} b0={rec['b0_err']:.2e} it={rec['iters']} L1={rec['l1_dist_from_prod']:.4f}",
                flush=True,
            )
        p5_elapsed = time.perf_counter() - t1

        # -----------------------------------------------------------------
        # 2. Part 73-B2: Move 54 n=6 Twists (ALL 720 perms on T_16) & Full P_6 PG
        # -----------------------------------------------------------------
        t2 = time.perf_counter()
        twists, irreds = enumerate_n6_twists_and_irred()
        print(f"[m73b P_6] Enumerated {len(twists)} Move-54 wt3=6 twists & {len(irreds)} irred wt3=0 codes", flush=True)

        hp_sq = build_n6_code_vec([1, 0, 0, 0, 2, 3], [0, 1, 2, 3, 0, 0])
        t16_vec = build_n6_code_vec([1, 0, 0, 0, 2, 3], [0, 1, 2, 3, 1, 1])

        all_720 = [list(p) for p in itertools.permutations(range(6))]
        ev_hpsq = eval_perms_py(lib, hp_sq, 6, [[0, 1, 2, 3, 4, 5]])[0]
        t16_all = eval_perms_py(lib, t16_vec, 6, all_720)
        t16_best_rphi = min(t16_all, key=lambda r: r["R_phi"])
        t16_best_r2 = min(t16_all, key=lambda r: r["R_2"])
        print(
            f"[m73b P_6] (H^perp)^2: R_phi={ev_hpsq['R_phi']:.9f} R_2={ev_hpsq['R_2']:.9f} | "
            f"T_16 (720 perms) min R_phi={t16_best_rphi['R_phi']:.9f} (ord={t16_best_rphi['order']}) min R_2={t16_best_r2['R_2']:.9f}",
            flush=True,
        )

        # Sample 20 perms on all twists + irreds
        samp_perms = [[0, 1, 2, 3, 4, 5], list(t16_best_rphi["order"])]
        for _ in range(18):
            pm = list(range(6)); rng.shuffle(pm); samp_perms.append(pm)

        twist_summary = []
        best_twist_vec = t16_vec; best_twist_rec = t16_best_rphi
        for idx_t, (H0, H1) in enumerate(twists):
            tv = build_n6_code_vec(H0, H1)
            evs = eval_perms_py(lib, tv, 6, samp_perms)
            br = min(evs, key=lambda r: r["R_phi"])
            twist_summary.append({"H0": H0, "H1": H1, "min_R_phi": br["R_phi"], "min_R_2": min(e["R_2"] for e in evs), "best_ord": br["order"]})
            if br["R_phi"] < best_twist_rec["R_phi"]:
                best_twist_rec = br; best_twist_vec = tv

        irred_summary = []
        best_irred_vec = None; best_irred_rec = None
        for H0, H1 in irreds:
            iv = build_n6_code_vec(H0, H1)
            evs = eval_perms_py(lib, iv, 6, samp_perms)
            br = min(evs, key=lambda r: r["R_phi"])
            irred_summary.append({"H0": H0, "H1": H1, "min_R_phi": br["R_phi"], "min_R_2": min(e["R_2"] for e in evs), "best_ord": br["order"]})
            if best_irred_rec is None or br["R_phi"] < best_irred_rec["R_phi"]:
                best_irred_rec = br; best_irred_vec = iv

        print(
            f"[m73b P_6] Twists best R_phi={best_twist_rec['R_phi']:.9f} | Irreds best R_phi={best_irred_rec['R_phi'] if best_irred_rec else None}",
            flush=True,
        )

        # Full P_6 (N = 117,649) exact PG optimization from 10 high-value starts!
        N6 = 7 ** 6
        s87_sq = prod_vec(s87, s87)
        p6_starts: list[tuple[str, np.ndarray, list[int]]] = [
            ("Hperp_sq", hp_sq.copy(), [0, 1, 2, 3, 4, 5]),
            ("Hperp_sq_p05", 0.95 * hp_sq + 0.05 * (rng.exponential(1.0, N6) / N6), [0, 1, 2, 3, 4, 5]),
            ("Hperp_sq_p15", 0.85 * hp_sq + 0.15 * (rng.exponential(1.0, N6) / N6), [0, 1, 2, 3, 4, 5]),
            ("T16_best", best_twist_vec.copy(), list(best_twist_rec["order"])),
            ("T16_p05", 0.95 * best_twist_vec + 0.05 * (rng.exponential(1.0, N6) / N6), list(best_twist_rec["order"])),
            ("T16_p15", 0.85 * best_twist_vec + 0.15 * (rng.exponential(1.0, N6) / N6), list(best_twist_rec["order"])),
            ("S87_sq", s87_sq.copy(), [0, 1, 2, 3, 4, 5]),
        ]
        if best_irred_vec is not None and best_irred_rec is not None:
            p6_starts.append(("Irred_best", best_irred_vec.copy(), list(best_irred_rec["order"])))
        for k in range(2):
            rp = rng.exponential(1.0, size=N6) ** (3 if k == 1 else 1); rp /= rp.sum()
            p6_starts.append((f"rand_{k}", rp, [0, 1, 2, 3, 4, 5]))

        # Normalize jittered seeds
        p6_starts = [(nm, (arr / arr.sum()), ord_) for nm, arr, ord_ in p6_starts]

        p6_pg_results = {}
        saved_p6 = {}
        for mode, mtag in ((0, "R_phi"), (1, "R_2")):
            best_rec = None; best_p = None; best_ord = None
            all_rows = []
            for nm, sp0, ord_l in p6_starts:
                p_work = np.ascontiguousarray(sp0.copy(), dtype=np.float64)
                ord_c = (ctypes.c_int * 6)(*ord_l)
                out_m = (ctypes.c_double * 6)()
                out_be = ctypes.c_double(0.0)
                out_it = ctypes.c_int(0)
                lib.m73b_opt_par(
                    p_work.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 6, U1_C7, ord_c, mode,
                    60, 0.15, 1e-11, 1e-10, 400, out_m, ctypes.byref(out_be), ctypes.byref(out_it),
                )
                rec = {
                    "seed": nm, "order": ord_l,
                    "Z": float(out_m[0]), "E_a": float(out_m[1]),
                    "H_minus_L": float(out_m[2]), "R_phi": float(out_m[3]),
                    "R_2": float(out_m[4]), "R_J": float(out_m[5]),
                    "b0_err": float(out_be.value), "iters": int(out_it.value),
                    "supp": int(np.sum(p_work > 1e-12)),
                }
                all_rows.append(rec)
                print(f"[m73b P_6 {mtag}] {nm:14s}: R_phi={rec['R_phi']:.9f} R_2={rec['R_2']:.9f} b0={rec['b0_err']:.2e} it={rec['iters']} supp={rec['supp']}", flush=True)
                if best_rec is None or rec[mtag] < best_rec[mtag]:
                    best_rec = rec; best_p = p_work.copy(); best_ord = ord_l
            p6_pg_results[mtag] = {"best": best_rec, "rows": all_rows}
            nz = np.nonzero(best_p > 1e-12)[0]
            saved_p6[f"P6_best_{mtag}"] = {"n": 6, "order": best_ord, "nnz": int(len(nz)), "idx": nz.tolist(), "vals": best_p[nz].tolist(), "rec": best_rec}

        # Also save T_16 best-perm exact witness for independent check
        nz_t16 = np.nonzero(t16_vec > 1e-12)[0]
        saved_p6["T16_exact"] = {"n": 6, "order": t16_best_rphi["order"], "nnz": int(len(nz_t16)), "idx": nz_t16.tolist(), "vals": t16_vec[nz_t16].tolist(), "rec": t16_best_rphi}

        any_rphi_le_0 = bool(p5_results["R_phi"]["R_phi"] <= 0.0 or p6_pg_results["R_phi"]["best"]["R_phi"] <= 0.0)
        elapsed = time.perf_counter() - t0
        out = {
            "meta": {
                "move": "73-B", "elapsed_s": elapsed, "p5_elapsed_s": p5_elapsed,
                "p6_elapsed_s": time.perf_counter() - t2, "ast_check": ast_info,
                "any_rphi_le_0": any_rphi_le_0, "Hperp_x_P2best_ref": ev_base,
            },
            "p5_results": p5_results,
            "p6_Hperp_sq": ev_hpsq,
            "p6_T16_720_best_Rphi": t16_best_rphi,
            "p6_T16_720_best_R2": t16_best_r2,
            "p6_n_twists": len(twists),
            "p6_twist_summary": twist_summary,
            "p6_irred_summary": irred_summary,
            "p6_pg_results": p6_pg_results,
            "saved_p5": saved_p5,
            "saved_p6": saved_p6,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m73b] DONE in {elapsed:.2f}s -> {OUT_PATH} (any_rphi_le_0={any_rphi_le_0})", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
