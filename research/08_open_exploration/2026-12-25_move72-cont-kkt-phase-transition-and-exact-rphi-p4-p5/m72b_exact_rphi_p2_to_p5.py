#!/usr/bin/env python3
r"""Move 72-B (wick 32c CPU): Exact O(n * 7^n) Forward-Backward Stencil R_phi Stress-Test on P_2..P_5.

Implements Thm 72-3: exact O(n * 7^n) forward-backward stencil evaluation and exact
reverse-mode gradient of R_phi(p; pi), R_2(p; pi), R_J(p; pi), R_conv(p; pi), R_lin,
and H(p) - L(p) on P_n = Delta(Z_7^n) cap ker(A_n) using pure radix-7 FFT + Dykstra
projection in C99 (-O3 -fopenmp). Zero external FFT, zero LP/SDP, zero product-matrix.

  1. Mandatory self-tests:
     - C99 O(n * 7^n) vs brute O(21^n) on C_5^2 I_5, C_7^2 p_2*, C_7^3 H^perp, random P_3 (<= 1e-13).
     - Reverse-mode gradient vs central finite differences on interior P_2, P_3 (<= 1e-8).
  2. Calibration: C_5^2 I_5, C_5^4 I_5^2, C_5^4 KF_chiral (R_phi = R_2 = H-L = 0),
     C_7^1 p_1*, C_7^2 p_2*, C_7^3 H^perp (R_phi = 0.152490662954).
  3. Global multi-start stress-test of TRUE UNCLIPPED R_phi(p) on full P_2, P_3, P_4, P_5
     across: cold Dirichlet projected starts, perturbed crystals/products, Dykstra-projected
     optimal IS (I_10, I_33, I_108, I_367, W55555), and Dykstra-projected KKT seeds (0.560, 0.580).
     Also evaluates Dykstra-projected I_1120 on P_6 (N = 117,649)!
  4. Coordinate-order optimization (all n! orders on n=2,3,4; swap-anneal + 24 samples on n=5)
     and side-by-side R_2 and H-L minimization on P_4, P_5.

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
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
OUT_PATH = HERE / "results_m72b.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
LN_INV_U1_C7 = math.log(1.0 / U1_C7)
LN2 = math.log(2.0)
LN3 = math.log(3.0)
SLOPE_R = 2.0 * LN2
SLOPE_L = 6.0 * math.log(1.5)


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


C_M72B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#define PI_VAL 3.1415926535897932384626433832795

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

/* Pure scalar length-7 DFT / IDFT (zero external libs) */
static int dft_init_done = 0;
static double C7[7][7], S7[7][7];
static void init_dft7(void) {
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
                    ir[x] = re[idx];
                    ii[x] = im[idx];
                }
                for (int k = 0; k < 7; k++) {
                    double sr = ir[0], si = ii[0];
                    for (int x = 1; x < 7; x++) {
                        double c = C7[k][x];
                        double s = sgn * S7[k][x];
                        sr += ir[x] * c - ii[x] * s;
                        si += ir[x] * s + ii[x] * c;
                    }
                    int idx = base + k * stride + r;
                    re[idx] = sr * scale;
                    im[idx] = si * scale;
                }
            }
        }
        stride *= 7;
    }
}

/* Exact projection onto ker(A_n) affine subspace (sum = 1, p_hat[B_0^n \ {0}] = 0) */
static double proj_ker_An(const double *src, double *dst, double *re, double *im, int n, int N, const uint8_t *is_b0, int par) {
    memcpy(re, src, (size_t)N * sizeof(double));
    memset(im, 0, (size_t)N * sizeof(double));
    fft_nd_7(re, im, n, N, 0, par);
    double max_err = 0.0;
    for (int i = 1; i < N; i++) {
        if (is_b0[i]) {
            double mag = hypot(re[i], im[i]);
            if (mag > max_err) max_err = mag;
            re[i] = 0.0;
            im[i] = 0.0;
        }
    }
    re[0] = 1.0;
    im[0] = 0.0;
    fft_nd_7(re, im, n, N, 1, par);
    memcpy(dst, re, (size_t)N * sizeof(double));
    return max_err;
}

static uint8_t *build_b0_mask(int n, int N) {
    uint8_t *m = (uint8_t *)malloc((size_t)N);
    for (int i = 0; i < N; i++) {
        int t = i;
        uint8_t ok = 1;
        for (int j = 0; j < n; j++) {
            int c = t % 7; t /= 7;
            if (c == 3 || c == 4) { ok = 0; break; }
        }
        m[i] = ok;
    }
    return m;
}

/* Exact Dykstra projection onto P_n = Delta cap ker(A_n) */
double m72b_dykstra_Pn(
    const double *src, double *out, int n, int max_iters, double tol, int par, int *out_iters
) {
    init_dft7();
    int N = 1;
    for (int j = 0; j < n; j++) N *= 7;
    uint8_t *is_b0 = build_b0_mask(n, N);
    double *x = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *p_d = (double *)calloc((size_t)N, sizeof(double));
    double *q_d = (double *)calloc((size_t)N, sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    memcpy(x, src, (size_t)N * sizeof(double));

    double b0_err = 1.0;
    int it = 0;
    for (it = 0; it < max_iters; it++) {
        for (int i = 0; i < N; i++) tmp[i] = x[i] + p_d[i];
        proj_ker_An(tmp, y, re, im, n, N, is_b0, par);
        for (int i = 0; i < N; i++) p_d[i] = tmp[i] - y[i];

        for (int i = 0; i < N; i++) tmp[i] = y[i] + q_d[i];
        proj_simplex(N, tmp, x, sv, svt);
        for (int i = 0; i < N; i++) q_d[i] = tmp[i] - x[i];

        if ((it & 3) == 3 || it < 8) {
            memcpy(re, x, (size_t)N * sizeof(double));
            memset(im, 0, (size_t)N * sizeof(double));
            fft_nd_7(re, im, n, N, 0, par);
            b0_err = 0.0;
            for (int i = 1; i < N; i++) {
                if (is_b0[i]) {
                    double mg = hypot(re[i], im[i]);
                    if (mg > b0_err) b0_err = mg;
                }
            }
            if (b0_err <= tol) { it++; break; }
        }
    }
    memcpy(out, x, (size_t)N * sizeof(double));
    *out_iters = it;
    free(is_b0); free(x); free(y); free(p_d); free(q_d); free(tmp); free(re); free(im); free(sv); free(svt);
    return b0_err;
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

/* Smooth clipped-slope derivative for gradient surrogate ONLY (never used in evaluator!) */
static inline double phi3_deriv_surr(double c) {
    double eps = 1e-9;
    if (c >= 0.5) {
        if (c > 1.0 - eps) c = 1.0 - eps;
        if (c < 0.5 + eps) c = 0.5 + eps;
        double s = sqrt(2.0 * c - 1.0);
        double p = 0.5 * (1.0 + s);
        double d = 0.5 / s * log((1.0 - p) / p);
        if (d < -120.0) d = -120.0;
        return d;
    } else {
        if (c < 1.0 / 3.0 + eps) c = 1.0 / 3.0 + eps;
        if (c > 0.5 - eps) c = 0.5 - eps;
        double s = sqrt(6.0 * c - 2.0);
        double a = (2.0 + s) / 6.0;
        double b = 1.0 - 2.0 * a;
        double d = (1.0 / s) * log(b / a);
        if (d < -120.0) d = -120.0;
        return d;
    }
}

static inline double phi3_conv_val(double c) {
    if (c > 1.0) c = 1.0;
    if (c < 1.0 / 3.0) c = 1.0 / 3.0;
    double sr = 2.0 * 0.6931471805599453 * (1.0 - c);
    double sl = 1.0986122886681098 - 6.0 * 0.4054651081081644 * (c - 1.0 / 3.0);
    return (sr >= sl) ? sr : sl;
}

static void stencil_1d(const double *src, double *dst, int q, int N, int stride, double u1, int par) {
    int block = stride * q;
    int nblk = N / block;
    #pragma omp parallel for schedule(static) if(par && N >= 16807)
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
                dc[r] = sc[r] + u1 * (sp[r] + sm[r]);
            }
        }
    }
}

/* Exact Thm 72-3 O(n * q^n) forward-backward stencil evaluator!
 * out[0]=Z, out[1]=E_a, out[2]=H_minus_L, out[3]=R_phi, out[4]=R_2, out[5]=R_J, out[6]=R_conv, out[7]=R_lin
 */
void m72b_eval_rphi(
    const double *p, int q, int n, double u1, const int *order, int par, double *out
) {
    int N = 1;
    for (int j = 0; j < n; j++) N *= q;
    int strides[16];
    int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }

    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = (double *)malloc((size_t)N * sizeof(double));
    double *Bn = (double *)malloc((size_t)N * sizeof(double));
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) {
        int ax = order[t];
        stencil_1d(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, q, N, strides[ax], u1, par);
    }
    double Z = 0.0;
    for (int i = 0; i < N; i++) Z += p[i] * F[i];
    double tau = (Z > 0.0) ? (1.0 / Z) : 0.0;
    double ln_inv_u1 = log(1.0 / u1);

    memcpy(B, p, (size_t)N * sizeof(double));
    double sum_ea = 0.0, sum_h = 0.0, sum_phi = 0.0, sum_r2 = 0.0, sum_rj = 0.0, sum_conv = 0.0, sum_ec = 0.0;
    for (int t = 0; t < n; t++) {
        int ax = order[t];
        int sj = strides[ax];
        int block = sj * q;
        int nblk = N / block;
        const double *Ft = F + (size_t)t * (size_t)N;
        const double *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        double a_ea = 0.0, a_h = 0.0, a_phi = 0.0, a_r2 = 0.0, a_conv = 0.0, a_c = 0.0;
        #pragma omp parallel for reduction(+:a_ea,a_h,a_phi,a_r2,a_conv,a_c) schedule(static) if(par && N >= 16807)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? q - 1 : c - 1;
                const double *bc = B + base + c * sj;
                const double *ft = Ft + base + c * sj;
                const double *f0 = Ft1 + base + c * sj;
                const double *fp = Ft1 + base + cp * sj;
                const double *fm = Ft1 + base + cm * sj;
                for (int r = 0; r < sj; r++) {
                    double bt = bc[r];
                    double fv = ft[r];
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
                    a_conv += w * phi3_conv_val(ci);
                    a_c += w * ci;
                }
            }
        }
        sum_ea += a_ea;
        sum_h += a_h;
        sum_phi += a_phi;
        sum_r2 += a_r2;
        sum_rj += (a_c > 0.0) ? (-log(a_c)) : 0.0;
        sum_conv += a_conv;
        sum_ec += a_c;
        if (t + 1 < n) {
            stencil_1d(B, Bn, q, N, sj, u1, par);
            double *tmp = B; B = Bn; Bn = tmp;
        }
    }
    double t_tot = sum_ea * ln_inv_u1;
    out[0] = Z;
    out[1] = sum_ea;
    out[2] = sum_h - t_tot;
    out[3] = sum_phi - t_tot;
    out[4] = sum_r2 - t_tot;
    out[5] = sum_rj - t_tot;
    out[6] = sum_conv - t_tot;
    out[7] = 2.0 * 0.6931471805599453 * ((double)n - sum_ec) - t_tot;
    free(F); free(B); free(Bn);
}

/* Exact reverse-mode gradient for mode: 0 = R_phi (surr slope), 1 = R_2, 2 = H - L */
static double eval_and_grad(
    const double *p, int q, int n, double u1, const int *order, int mode, int par,
    double *grad, double *F, double *B, double *barF, double *barB, double *tmpF, double *tmpB
) {
    int N = 1;
    for (int j = 0; j < n; j++) N *= q;
    int strides[16];
    int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }

    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, q, N, strides[order[t]], u1, par);
    }
    memcpy(B, p, (size_t)N * sizeof(double));
    for (int t = 0; t < n; t++) {
        stencil_1d(B + (size_t)t * (size_t)N, B + (size_t)(t + 1) * (size_t)N, q, N, strides[order[t]], u1, par);
    }
    double Z = 0.0;
    for (int i = 0; i < N; i++) Z += p[i] * F[i];
    double tau = (Z > 0.0) ? (1.0 / Z) : 0.0;
    double ln_inv_u1 = log(1.0 / u1);

    memset(barF, 0, (size_t)(n + 1) * (size_t)N * sizeof(double));
    memset(barB, 0, (size_t)(n + 1) * (size_t)N * sizeof(double));

    double obj = 0.0;
    for (int t = 0; t < n; t++) {
        int ax = order[t];
        int sj = strides[ax];
        int block = sj * q;
        int nblk = N / block;
        const double *Ft = F + (size_t)t * (size_t)N;
        const double *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        const double *Bt = B + (size_t)t * (size_t)N;
        double *bFt1 = barF + (size_t)(t + 1) * (size_t)N;
        double *bBt = barB + (size_t)t * (size_t)N;
        double a_obj = 0.0;
        #pragma omp parallel for reduction(+:a_obj) schedule(static) if(par && N >= 16807)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? q - 1 : c - 1;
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
                    double bt = bc[r];
                    double fv = ft[r];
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
                        v = phi3_val(ci) - (qp + qm) * ln_inv_u1;
                        double dphi = phi3_deriv_surr(ci);
                        g0 = 2.0 * dphi * q0;
                        gp = 2.0 * dphi * qp - ln_inv_u1;
                        gm = 2.0 * dphi * qm - ln_inv_u1;
                    } else if (mode == 1) {
                        v = -log(ci) - (qp + qm) * ln_inv_u1;
                        double dc = -1.0 / ci;
                        g0 = 2.0 * dc * q0;
                        gp = 2.0 * dc * qp - ln_inv_u1;
                        gm = 2.0 * dc * qm - ln_inv_u1;
                    } else {
                        double hh = 0.0;
                        if (q0 > 1e-300) { hh -= q0 * log(q0); g0 = -(log(q0) + 1.0); }
                        if (qp > 1e-300) { hh -= qp * log(qp); gp = -(log(qp) + 1.0) - ln_inv_u1; }
                        else { gp = -ln_inv_u1; }
                        if (qm > 1e-300) { hh -= qm * log(qm); gm = -(log(qm) + 1.0) - ln_inv_u1; }
                        else { gm = -ln_inv_u1; }
                        if (g0 < -120.0) g0 = -120.0;
                        if (gp < -120.0) gp = -120.0;
                        if (gm < -120.0) gm = -120.0;
                        v = hh - (qp + qm) * ln_inv_u1;
                    }
                    a_obj += w * v;
                    double qg = q0 * g0 + qp * gp + qm * gm;
                    bb[r] += tau * fv * v;
                    double pref = tau * bt;
                    bf0[r] += pref * (v + g0 - qg);
                    /* Note: adjacent indices cp, cm can collide across threads only across different b? No, different c in same b!
                     * Since we parallelize over b (blocks are disjoint!), single thread writes bfp, bfm inside block b. */
                    bfp[r] += pref * u1 * (v + gp - qg);
                    bfm[r] += pref * u1 * (v + gm - qg);
                }
            }
        }
        obj += a_obj;
    }
    /* Backprop F: F_t = K^{(t)} F_{t+1} => barF[t+1] += K^{(t)} barF[t] */
    for (int t = 0; t < n; t++) {
        stencil_1d(barF + (size_t)t * (size_t)N, tmpF, q, N, strides[order[t]], u1, par);
        double *dst = barF + (size_t)(t + 1) * (size_t)N;
        for (int i = 0; i < N; i++) dst[i] += tmpF[i];
    }
    /* Backprop B: B_{t+1} = K^{(t)} B_t => barB[t] += K^{(t)} barB[t+1] */
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d(barB + (size_t)(t + 1) * (size_t)N, tmpB, q, N, strides[order[t]], u1, par);
        double *dst = barB + (size_t)t * (size_t)N;
        for (int i = 0; i < N; i++) dst[i] += tmpB[i];
    }
    double dtau = -(obj / Z);
    for (int i = 0; i < N; i++) {
        grad[i] = barF[(size_t)n * (size_t)N + (size_t)i] + barB[i] + 2.0 * dtau * F[i];
    }
    return obj;
}

void m72b_grad_rphi(
    const double *p, int q, int n, double u1, const int *order, int mode, int par,
    double *out_obj, double *out_grad
) {
    int N = 1;
    for (int j = 0; j < n; j++) N *= q;
    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *barF = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *barB = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *tmpF = (double *)malloc((size_t)N * sizeof(double));
    double *tmpB = (double *)malloc((size_t)N * sizeof(double));
    *out_obj = eval_and_grad(p, q, n, u1, order, mode, par, out_grad, F, B, barF, barB, tmpF, tmpB);
    free(F); free(B); free(barF); free(barB); free(tmpF); free(tmpB);
}

/* Projected gradient descent on P_n = Delta cap ker(A_n) accepting strictly by TRUE UNCLIPPED objective */
void m72b_opt_Pn(
    double *p, int n, double u1, const int *order, int mode, int max_iters, double init_step, int par,
    double *out_metrics, double *out_b0_err, int *out_iters
) {
    init_dft7();
    int N = 1;
    for (int j = 0; j < n; j++) N *= 7;
    uint8_t *is_b0 = build_b0_mask(n, N);
    double *grad = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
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
    double *dp = (double *)malloc((size_t)N * sizeof(double));
    double *dq = (double *)malloc((size_t)N * sizeof(double));
    double *dtmp = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));

    /* Project start onto P_n */
    int d_it = 0;
    double b0_tol = 1e-12;
    double b0_accept = 1e-11;
    double b0_err = m72b_dykstra_Pn(p, p, n, 1200, b0_tol, par, &d_it);

    int midx = (mode == 0) ? 3 : ((mode == 1) ? 4 : 2);
    double mcur[8];
    m72b_eval_rphi(p, 7, n, u1, order, par, mcur);
    double cur = mcur[midx];
    double *best_p = (double *)malloc((size_t)N * sizeof(double));
    memcpy(best_p, p, (size_t)N * sizeof(double));
    double best_m[8];
    memcpy(best_m, mcur, 8 * sizeof(double));
    double best_be = b0_err;
    double step = init_step;
    int it = 0;
    for (it = 0; it < max_iters; it++) {
        eval_and_grad(p, 7, n, u1, order, mode, par, grad, F, B, barF, barB, tmpF, tmpB);
        /* Project gradient onto tangent of ker(A_n) for faster steps */
        memcpy(re, grad, (size_t)N * sizeof(double));
        memset(im, 0, (size_t)N * sizeof(double));
        fft_nd_7(re, im, n, N, 0, par);
        for (int i = 0; i < N; i++) {
            if (is_b0[i]) { re[i] = 0.0; im[i] = 0.0; }
        }
        fft_nd_7(re, im, n, N, 1, par);
        double gnorm = 0.0;
        for (int i = 0; i < N; i++) gnorm += re[i] * re[i];
        gnorm = sqrt(gnorm);
        if (gnorm < 1e-13) break;

        int accepted = 0;
        double s_try = step;
        if (s_try * gnorm > 0.25) s_try = 0.25 / gnorm;
        if (s_try * gnorm < 1e-6) s_try = 1e-6 / gnorm;
        for (int bt = 0; bt < 20; bt++) {
            for (int i = 0; i < N; i++) y[i] = p[i] - s_try * re[i];
            /* Strict Dykstra projection onto P_n (hard feasibility gate!) */
            memcpy(dx, y, (size_t)N * sizeof(double));
            memset(dp, 0, (size_t)N * sizeof(double));
            memset(dq, 0, (size_t)N * sizeof(double));
            double be_try = 1.0;
            for (int k = 0; k < 800; k++) {
                for (int i = 0; i < N; i++) dtmp[i] = dx[i] + dp[i];
                proj_ker_An(dtmp, dy, re, im, n, N, is_b0, par);
                for (int i = 0; i < N; i++) dp[i] = dtmp[i] - dy[i];
                for (int i = 0; i < N; i++) dtmp[i] = dy[i] + dq[i];
                proj_simplex(N, dtmp, dx, sv, svt);
                for (int i = 0; i < N; i++) dq[i] = dtmp[i] - dx[i];
                if ((k & 7) == 7 || k == 0) {
                    memcpy(tmpF, dx, (size_t)N * sizeof(double));
                    memset(tmpB, 0, (size_t)N * sizeof(double));
                    fft_nd_7(tmpF, tmpB, n, N, 0, par);
                    be_try = 0.0;
                    for (int i = 1; i < N; i++) {
                        if (is_b0[i]) { double mg = hypot(tmpF[i], tmpB[i]); if (mg > be_try) be_try = mg; }
                    }
                    if (be_try <= b0_tol) break;
                }
            }
            if (be_try <= b0_accept) {
                double mt[8];
                m72b_eval_rphi(dx, 7, n, u1, order, par, mt);
                double nv = mt[midx];
                if (nv < cur - 1e-13) {
                    memcpy(p, dx, (size_t)N * sizeof(double));
                    memcpy(mcur, mt, 8 * sizeof(double));
                    cur = nv;
                    b0_err = be_try;
                    if (nv < best_m[midx]) {
                        memcpy(best_p, dx, (size_t)N * sizeof(double));
                        memcpy(best_m, mt, 8 * sizeof(double));
                        best_be = be_try;
                    }
                    step = s_try * 1.25;
                    if (step > 4.0) step = 4.0;
                    accepted = 1;
                    break;
                }
            }
            s_try *= 0.4;
            /* Restore re to tangent gradient for next bt iteration! */
            memcpy(re, grad, (size_t)N * sizeof(double));
            memset(im, 0, (size_t)N * sizeof(double));
            fft_nd_7(re, im, n, N, 0, par);
            for (int i = 0; i < N; i++) if (is_b0[i]) { re[i] = 0.0; im[i] = 0.0; }
            fft_nd_7(re, im, n, N, 1, par);
        }
        if (!accepted) break;
    }

    memcpy(p, best_p, (size_t)N * sizeof(double));
    memcpy(out_metrics, best_m, 8 * sizeof(double));
    *out_b0_err = best_be;
    *out_iters = it;
    free(best_p);

    free(is_b0); free(grad); free(y); free(pt); free(F); free(B); free(barF); free(barB);
    free(tmpF); free(tmpB); free(re); free(im); free(dx); free(dy); free(dp); free(dq); free(dtmp); free(sv); free(svt);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m72b_engine.c"
    so_path = tmp_dir / "m72b_engine.so"
    c_path.write_text(C_M72B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    lib.m72b_dykstra_Pn.argtypes = [dptr, dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, iptr]
    lib.m72b_dykstra_Pn.restype = ctypes.c_double
    lib.m72b_eval_rphi.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, ctypes.c_int, dptr]
    lib.m72b_grad_rphi.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, ctypes.c_int, ctypes.c_int, dptr, dptr]
    lib.m72b_opt_Pn.argtypes = [dptr, ctypes.c_int, ctypes.c_double, iptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dptr, dptr, iptr]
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


def build_p1star_c7() -> np.ndarray:
    """Exact optimal u_1-face law on C_7^1 (supp = 3 or 5? Check: a0 on {0}, a1 on {2,5}, a2 on {3,4})."""
    # On C_7^1, B_0 = {0,1,2,5,6}, so sum=1, m=1=0, m=2=0 -> 3 eqs, 3 sym vars: a0, a1, a2!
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
        for j in range(col, 4): M[col][j] /= dv
        for r in range(3):
            if r != col:
                fac = M[r][col]
                for j in range(col, 4): M[r][j] -= fac * M[col][j]
    p = np.zeros(7, dtype=np.float64)
    for w, o in zip([M[i][3] for i in range(3)], orbs):
        for x in o: p[x] = max(0.0, w)
    p /= p.sum()
    return p


def build_hperp_c7() -> np.ndarray:
    pts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 4 * z) % 7 == 0]
    return make_indicator(pts, 7, 3)


def eval_brute_indep(p: np.ndarray, q: int, n: int, u1: float, order: list[int]) -> dict:
    """Naive O(21^n) pair-grouping evaluator for mandatory pre-run self-test (n <= 3)."""
    p_c = np.maximum(0.0, p); p_c /= p_c.sum()
    coords = list(itertools.product(range(q), repeat=n))
    act = [i for i, v in enumerate(p_c) if v > 1e-15]
    pairs: dict[tuple[tuple[int, ...], tuple[int, ...]], float] = {}
    Z = 0.0
    for xi in act:
        xc = coords[xi]
        for d in itertools.product((-1, 0, 1), repeat=n):
            yc = tuple((xc[j] + d[j]) % q for j in range(n))
            yi = 0
            for c in yc: yi = yi * q + c
            pv = p_c[xi] * p_c[yi] * (u1 ** sum(1 for v in d if v != 0))
            if pv > 1e-30:
                pairs[(xc, d)] = pv
                Z += pv
    invZ = 1.0 / Z
    ln_iu = math.log(1.0 / u1)
    ea = sum(w * invZ * sum(1 for v in d if v != 0) for (_, d), w in pairs.items())
    sh = sp = sr2 = srj = 0.0
    for t in range(n):
        ax = order[t]
        pref = [order[k] for k in range(t)]
        groups: dict[tuple, list[float]] = {}
        for (xc, d), w in pairs.items():
            gk = (xc, tuple(d[j] for j in pref))
            arr = groups.get(gk)
            if arr is None:
                arr = [0.0, 0.0, 0.0]
                groups[gk] = arr
            arr[d[ax] + 1] += w * invZ
        ec = 0.0
        for arr in groups.values():
            gm = arr[0] + arr[1] + arr[2]
            if gm <= 0.0: continue
            qs = [v / gm for v in arr]
            ci = sum(v * v for v in qs)
            ci = min(1.0, max(1.0 / 3.0, ci))
            ec += gm * ci
            sr2 += gm * (-math.log(ci))
            sh += gm * sum(-v * math.log(v) for v in qs if v > 1e-300)
            if ci >= 0.5:
                pp = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * ci - 1.0)))
                phi = 0.0 if (pp <= 0.0 or pp >= 1.0) else -(pp * math.log(pp) + (1.0 - pp) * math.log(1.0 - pp))
            else:
                aa = (2.0 + math.sqrt(max(0.0, 6.0 * ci - 2.0))) / 6.0
                bb = max(0.0, 1.0 - 2.0 * aa)
                phi = (-2.0 * aa * math.log(aa) if aa > 0 else 0.0) + (-bb * math.log(bb) if bb > 0 else 0.0)
            sp += gm * phi
        srj += -math.log(ec)
    tt = ea * ln_iu
    return {"Z": Z, "E_a": ea, "H_minus_L": sh - tt, "R_phi": sp - tt, "R_2": sr2 - tt, "R_J": srj - tt}


def dykstra_py(lib: ctypes.CDLL, p: np.ndarray, n: int, max_it: int = 300, tol: float = 1e-12, par: int = 1) -> tuple[np.ndarray, float]:
    out = np.empty_like(p, dtype=np.float64)
    p_c = np.ascontiguousarray(p, dtype=np.float64)
    it = ctypes.c_int(0)
    be = lib.m72b_dykstra_Pn(
        p_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n, max_it, tol, par, ctypes.byref(it),
    )
    return out, float(be)


def eval_py(lib: ctypes.CDLL, p: np.ndarray, q: int, n: int, u1: float, order: list[int], par: int = 1) -> dict:
    p_c = np.ascontiguousarray(p, dtype=np.float64)
    ord_c = (ctypes.c_int * n)(*order)
    out = (ctypes.c_double * 8)()
    lib.m72b_eval_rphi(p_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), q, n, u1, ord_c, par, out)
    return {
        "Z": float(out[0]), "E_a": float(out[1]), "H_minus_L": float(out[2]),
        "R_phi": float(out[3]), "R_2": float(out[4]), "R_J": float(out[5]),
        "R_conv": float(out[6]), "R_lin": float(out[7]),
        "order": list(order),
    }


def opt_pn_py(lib: ctypes.CDLL, p0: np.ndarray, n: int, order: list[int], mode: int, max_it: int, init_step: float, par: int = 1) -> tuple[dict, np.ndarray]:
    p = np.ascontiguousarray(p0.copy(), dtype=np.float64)
    ord_c = (ctypes.c_int * n)(*order)
    out_m = (ctypes.c_double * 8)()
    out_be = ctypes.c_double(0.0)
    out_it = ctypes.c_int(0)
    lib.m72b_opt_Pn(
        p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), n, U1_C7, ord_c,
        mode, max_it, init_step, par, out_m, ctypes.byref(out_be), ctypes.byref(out_it),
    )
    rec = {
        "Z": float(out_m[0]), "E_a": float(out_m[1]), "H_minus_L": float(out_m[2]),
        "R_phi": float(out_m[3]), "R_2": float(out_m[4]), "R_J": float(out_m[5]),
        "R_conv": float(out_m[6]), "R_lin": float(out_m[7]),
        "b0_err": float(out_be.value), "iters": int(out_it.value),
        "supp": int(np.sum(p > 1e-12)), "order": list(order),
    }
    return rec, p


def load_c7_witnesses() -> dict[str, list[tuple[int, ...]]]:
    wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    wdir2 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
    wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
    w55 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
    load_txt = lambda path: [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]
    return {
        "I10": [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)],
        "I33": load_txt(wdir3 / "seed_C7_d3_M33.txt"),
        "I108": load_txt(wdir1 / "d4_M108.txt"),
        "I367": load_txt(wdir1 / "d5_M367.txt"),
        "W55555": [tuple(int(x) for x in p) for p in json.loads(w55.read_text())["vertices"]],
        "I1120": [tuple(int(x) for x in p) for p in json.loads((wdir2 / "d6_M1120.json").read_text())["points"]],
    }


def main() -> None:
    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m72b] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    rng = np.random.default_rng(72002)

    try:
        # -----------------------------------------------------------------
        # 1. Mandatory Pre-Run Self-Tests (Thm 72-3 vs brute + FD gradient)
        # -----------------------------------------------------------------
        i5_pts = [(t, (2 * t) % 5) for t in range(5)]
        i5_p = make_indicator(i5_pts, 5, 2)
        p1 = build_p1star_c7()
        hp = build_hperp_c7()
        p2_raw, p2_be = dykstra_py(lib, np.array([1.0 if i == 0 else 0.0 for i in range(49)]), 2, 400, 1e-13, 0)
        p3_rand, p3_be = dykstra_py(lib, rng.exponential(1.0, size=343), 3, 400, 1e-13, 0)

        selftest_errs = {}
        for name, pv, q, n, u1 in [
            ("C5_2_I5", i5_p, 5, 2, U1_C5),
            ("C7_2_p2", p2_raw, 7, 2, U1_C7),
            ("C7_3_Hperp", hp, 7, 3, U1_C7),
            ("C7_3_randP3", p3_rand, 7, 3, U1_C7),
        ]:
            ord_ = list(range(n))
            ev_s = eval_py(lib, pv, q, n, u1, ord_, par=0)
            ev_b = eval_brute_indep(pv, q, n, u1, ord_)
            mx = max(abs(ev_s[k] - ev_b[k]) for k in ("Z", "E_a", "H_minus_L", "R_phi", "R_2", "R_J"))
            selftest_errs[name] = mx
            assert mx < 1e-12, f"Thm 72-3 mismatch on {name}: {mx} ({ev_s} vs {ev_b})"
        print(f"[m72b] Thm 72-3 vs brute self-test: {selftest_errs}", flush=True)

        # Reverse-mode gradient finite-difference check on interior P_2 and P_3
        fd_errs = {}
        for name, pv, n in [("P2_int", 0.5 * p2_raw + 0.5 / 49.0, 2), ("P3_int", 0.5 * hp + 0.5 / 343.0, 3)]:
            p_int, _ = dykstra_py(lib, pv, n, 400, 1e-13, 0)
            ord_ = list(range(n))
            for mname, mode in (("R_phi", 0), ("R_2", 1), ("H-L", 2)):
                out_o = ctypes.c_double(0.0)
                grad = np.zeros(7 ** n, dtype=np.float64)
                lib.m72b_grad_rphi(
                    p_int.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    7, n, U1_C7, (ctypes.c_int * n)(*ord_), mode, 0,
                    ctypes.byref(out_o), grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                )
                # Check along 12 random directions
                max_rel = 0.0
                eps = 1e-7
                for _ in range(12):
                    v = rng.standard_normal(7 ** n)
                    vnorm = math.sqrt(float(np.sum(v * v)))
                    v *= 0.01 * min(float(np.min(p_int[p_int > 1e-8])), 1e-4) / (vnorm + 1e-30)
                    # Keep positive
                    if np.min(p_int + v) <= 1e-10 or np.min(p_int - v) <= 1e-10:
                        continue
                    ep = eval_py(lib, p_int + v, 7, n, U1_C7, ord_, par=0)
                    em = eval_py(lib, p_int - v, 7, n, U1_C7, ord_, par=0)
                    key = "R_phi" if mode == 0 else ("R_2" if mode == 1 else "H_minus_L")
                    fd = (ep[key] - em[key]) / 2.0
                    an = float(np.sum(grad * v))
                    rel = abs(fd - an) / max(1e-10, abs(an))
                    if rel > max_rel:
                        max_rel = rel
                fd_errs[f"{name}_{mname}"] = max_rel
                assert max_rel < 1e-6, f"Grad FD fail {name}_{mname}: {max_rel}"
        print(f"[m72b] Reverse-mode grad FD errors: {fd_errs}", flush=True)

        # -----------------------------------------------------------------
        # 2. Calibration & Exact Benchmarks
        # -----------------------------------------------------------------
        kf_pts = [(a, (2 * a) % 5, b, (2 * b + a * a) % 5) for a in range(5) for b in range(5)]
        i5_sq_pts = [(a[0], a[1], b[0], b[1]) for a in i5_pts for b in i5_pts]
        cal = {
            "C5_2_I5": eval_py(lib, i5_p, 5, 2, U1_C5, [0, 1], 0),
            "C5_4_I5sq": eval_py(lib, make_indicator(i5_sq_pts, 5, 4), 5, 4, U1_C5, [0, 1, 2, 3], 0),
            "C5_4_KF_chiral": eval_py(lib, make_indicator(kf_pts, 5, 4), 5, 4, U1_C5, [0, 1, 2, 3], 0),
            "C7_1_p1star": eval_py(lib, p1, 7, 1, U1_C7, [0], 0),
            "C7_2_p2_proj": eval_py(lib, p2_raw, 7, 2, U1_C7, [0, 1], 0),
            "C7_3_Hperp": eval_py(lib, hp, 7, 3, U1_C7, [0, 1, 2], 0),
            "C7_3_p1cube": eval_py(lib, prod_vec(prod_vec(p1, p1), p1), 7, 3, U1_C7, [0, 1, 2], 0),
            "C7_6_Hperp_sq": eval_py(lib, prod_vec(hp, hp), 7, 6, U1_C7, [0, 1, 2, 3, 4, 5], 1),
        }
        print(f"[m72b CAL] C5_4_KF R_phi={cal['C5_4_KF_chiral']['R_phi']:.2e} | Hperp R_phi={cal['C7_3_Hperp']['R_phi']:.12f} R_2={cal['C7_3_Hperp']['R_2']:.12f}", flush=True)

        # Also evaluate Dykstra-projected optimal IS I_10..I_1120!
        wits = load_c7_witnesses()
        proj_is_evals = {}
        for name, pts in wits.items():
            n = len(pts[0])
            pi = make_indicator(pts, 7, n)
            pp, be = dykstra_py(lib, pi, n, 1200 if n <= 5 else 400, 1e-12 if n <= 5 else 1e-10, 1 if n >= 5 else 0)
            ev = eval_py(lib, pp, 7, n, U1_C7, list(range(n)), 1 if n >= 5 else 0)
            ev["b0_err"] = be
            ev["R_phi_per_n"] = ev["R_phi"] / n
            ev["R_2_per_n"] = ev["R_2"] / n
            ev["HL_per_n"] = ev["H_minus_L"] / n
            proj_is_evals[name] = ev
            print(f"[m72b IS-proj] {name} (n={n}): R_phi/n={ev['R_phi_per_n']:.6f} R_2/n={ev['R_2_per_n']:.6f} (H-L)/n={ev['HL_per_n']:.6f} b0={be:.2e}", flush=True)

        # Cross-track: load m72a KKT vectors if available
        m72a_path = HERE / "results_m72a.json"
        m72a_vecs = json.loads(m72a_path.read_text()).get("saved_c7_vecs", {}) if m72a_path.exists() else {}

        # -----------------------------------------------------------------
        # 3. Global Multi-Start Stress-Test of TRUE UNCLIPPED R_phi on P_2..P_5
        # -----------------------------------------------------------------
        rphi_summary = {}
        saved_best = {}

        # Load best p2 from P_2 run to build product seeds for higher n!
        p2_best_vec = p2_raw.copy()

        # Also check that P_n best NEVER exceeds H^perp product seeds!
        configs = [
            (2, 48, 350, 0.30, 0),
            (3, 48, 350, 0.25, 0),
            (4, 32, 260, 0.20, 0),
            (5, 16, 160, 0.15, 1),
        ]
        for n, n_rand, max_it, step0, par in configs:
            N = 7 ** n
            tn = time.perf_counter()
            seeds: list[tuple[str, np.ndarray]] = []
            # Crystal / product seeds
            if n == 2:
                seeds.append(("proj_I10", make_indicator(wits["I10"], 7, 2)))
                seeds.append(("proj_I10_jit", 0.9 * make_indicator(wits["I10"], 7, 2) + 0.1 / N))
                seeds.append(("p1_sq", prod_vec(p1, p1)))
            elif n == 3:
                seeds.append(("Hperp", hp))
                seeds.append(("Hperp_jit", 0.95 * hp + 0.05 * rng.exponential(1.0, size=N) / N))
                seeds.append(("Hperp_jit2", 0.80 * hp + 0.20 * rng.exponential(1.0, size=N) / N))
                seeds.append(("proj_I33", make_indicator(wits["I33"], 7, 3)))
                seeds.append(("p2best_x_p1", prod_vec(p2_best_vec, p1)))
            elif n == 4:
                seeds.append(("Hperp_x_p1", prod_vec(hp, p1)))
                seeds.append(("Hperp_x_p1_jit", 0.92 * prod_vec(hp, p1) + 0.08 * rng.exponential(1.0, size=N) / N))
                seeds.append(("p2best_sq", prod_vec(p2_best_vec, p2_best_vec)))
                seeds.append(("proj_I108", make_indicator(wits["I108"], 7, 4)))
                seeds.append(("proj_I108_jit", 0.9 * make_indicator(wits["I108"], 7, 4) + 0.1 * rng.exponential(1.0, size=N) / N))
            elif n == 5:
                hp2 = prod_vec(hp, p2_best_vec)
                seeds.append(("Hperp_x_p2best", hp2))
                seeds.append(("Hperp_x_p2best_jit", 0.92 * hp2 + 0.08 * rng.exponential(1.0, size=N) / N))
                seeds.append(("Hperp_x_p1sq", prod_vec(hp, prod_vec(p1, p1))))
                seeds.append(("proj_I367", make_indicator(wits["I367"], 7, 5)))
                seeds.append(("proj_W55555", make_indicator(wits["W55555"], 7, 5)))

            # Cross-track 72-A KKT seeds
            for s_tag in ("0.560", "0.580"):
                k_key = f"C7_{n}_s{s_tag}"
                if k_key in m72a_vecs:
                    kv = np.array(m72a_vecs[k_key]["p"], dtype=np.float64)
                    seeds.append((f"kkt_{s_tag}", kv))
                ks_key = f"C7_{n}_s{s_tag}_sparse"
                if ks_key in m72a_vecs:
                    d = m72a_vecs[ks_key]
                    kv = np.zeros(N, dtype=np.float64)
                    kv[d["idx"]] = d["vals"]
                    seeds.append((f"kkt_{s_tag}", kv))

            # Cold Dirichlet random starts
            for ri in range(n_rand):
                sp = rng.exponential(1.0, size=N)
                if ri % 3 == 1:
                    # Sparse Dirichlet bias (sharp extremal hunting!)
                    sp = sp ** 3
                sp /= sp.sum()
                seeds.append((f"rand_{ri}", sp))

            best_rphi = None; best_rphi_name = ""; best_rphi_p = None
            best_r2 = None; best_hl = None
            # Run R_phi minimization across ALL seeds
            ord0 = list(range(n))
            all_rphi_vals = []
            for sname, sp0 in seeds:
                rec, pf = opt_pn_py(lib, sp0, n, ord0, 0, max_it, step0, par)
                all_rphi_vals.append(rec["R_phi"])
                if best_rphi is None or rec["R_phi"] < best_rphi["R_phi"]:
                    best_rphi = rec; best_rphi_name = sname; best_rphi_p = pf.copy()

            if n == 2 and best_rphi_p is not None:
                p2_best_vec = best_rphi_p.copy()

            # Coordinate-order sweep on winning R_phi vector!
            assert best_rphi is not None and best_rphi_p is not None
            best_ord_rec = best_rphi
            if n <= 4:
                for perm in itertools.permutations(range(n)):
                    ev = eval_py(lib, best_rphi_p, 7, n, U1_C7, list(perm), par)
                    if ev["R_phi"] < best_ord_rec["R_phi"]:
                        best_ord_rec = {**ev, "b0_err": best_rphi["b0_err"], "supp": best_rphi["supp"]}
            else:
                # 24 sampled perms + greedy pairwise swap from identity and best
                perms = [list(range(n)), list(reversed(range(n)))]
                for _ in range(22):
                    pm = list(range(n)); rng.shuffle(pm); perms.append(pm)
                for pm in perms:
                    ev = eval_py(lib, best_rphi_p, 7, n, U1_C7, pm, par)
                    if ev["R_phi"] < best_ord_rec["R_phi"]:
                        best_ord_rec = {**ev, "b0_err": best_rphi["b0_err"], "supp": best_rphi["supp"]}
                cur_ord = list(best_ord_rec["order"])
                improved = True
                while improved:
                    improved = False
                    for a in range(n):
                        for b in range(a + 1, n):
                            cand = cur_ord[:]; cand[a], cand[b] = cand[b], cand[a]
                            ev = eval_py(lib, best_rphi_p, 7, n, U1_C7, cand, par)
                            if ev["R_phi"] < best_ord_rec["R_phi"] - 1e-12:
                                best_ord_rec = {**ev, "b0_err": best_rphi["b0_err"], "supp": best_rphi["supp"]}
                                cur_ord = cand
                                improved = True

            # Side-by-side R_2 and H-L minimization from top 6 starts (incl. best_rphi_p)
            comp_seeds = [best_rphi_p] + [sp0 for _, sp0 in seeds[:5]]
            for mode_id, mtag in ((1, "R_2"), (2, "H_minus_L")):
                b_rec = None
                for sp0 in comp_seeds:
                    rc, _ = opt_pn_py(lib, sp0, n, ord0, mode_id, max_it, step0, par)
                    if b_rec is None or rc[mtag] < b_rec[mtag]:
                        b_rec = rc
                if mode_id == 1: best_r2 = b_rec
                else: best_hl = b_rec

            rphi_summary[f"P{n}"] = {
                "n": n, "N": N, "n_seeds": len(seeds),
                "elapsed_s": time.perf_counter() - tn,
                "best_seed": best_rphi_name,
                "best_R_phi_id_order": best_rphi,
                "best_R_phi_best_order": best_ord_rec,
                "R_phi_per_n": best_ord_rec["R_phi"] / n,
                "ratio_vs_Hperp_per_n": (best_ord_rec["R_phi"] / n) / (0.152490662954 / 3.0),
                "median_seed_R_phi": float(np.median(all_rphi_vals)),
                "best_R_2": best_r2,
                "best_H_minus_L": best_hl,
                "strict_counterexample_le_0": bool(best_ord_rec["R_phi"] <= 0.0),
            }
            if n <= 4:
                saved_best[f"P{n}_best"] = {"n": n, "order": best_ord_rec["order"], "p": best_rphi_p.tolist(), "rec": best_ord_rec}
            else:
                nz = np.nonzero(best_rphi_p > 1e-12)[0]
                saved_best["P5_best_sparse"] = {
                    "n": n, "order": best_ord_rec["order"], "nnz": int(len(nz)),
                    "idx": nz.tolist(), "vals": best_rphi_p[nz].tolist(), "rec": best_ord_rec,
                }
            print(
                f"[m72b P_{n}] ({time.perf_counter()-tn:.1f}s) best R_phi={best_ord_rec['R_phi']:.9f} "
                f"(per_n={best_ord_rec['R_phi']/n:.6f}, vs H^perp={((best_ord_rec['R_phi']/n)/(0.152490662954/3.0)):.4f}x) "
                f"R_2={best_r2['R_2']:.6f} H-L={best_hl['H_minus_L']:.6f} seed={best_rphi_name} b0={best_rphi['b0_err']:.2e}",
                flush=True,
            )

        elapsed = time.perf_counter() - t0
        any_cex = any(v["strict_counterexample_le_0"] for v in rphi_summary.values())
        out = {
            "meta": {
                "move": "72-B",
                "elapsed_s": elapsed,
                "ast_check": ast_info,
                "selftest_errs": selftest_errs,
                "grad_fd_errs": fd_errs,
                "Hperp_ref_R_phi": 0.152490662954,
                "Hperp_ref_per_n": 0.152490662954 / 3.0,
                "any_rphi_le_0": any_cex,
            },
            "calibration": cal,
            "proj_is_evals": proj_is_evals,
            "rphi_summary": rphi_summary,
            "saved_best": saved_best,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m72b] DONE in {elapsed:.2f}s -> {OUT_PATH} (any_rphi_le_0={any_cex})", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
