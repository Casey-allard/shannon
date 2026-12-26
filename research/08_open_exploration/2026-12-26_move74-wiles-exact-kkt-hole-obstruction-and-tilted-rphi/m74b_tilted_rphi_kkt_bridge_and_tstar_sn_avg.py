#!/usr/bin/env python3
r"""Move 74-B (wick 32c CPU): KKT-Exact s_0-Tilted R_phi(p; s_0) Bridge (Thm 74-1) & Exact S_6-Avg of T*.

100% Wiles proof-by-contradiction attack on Seam S1 (OBSTRUCTION_MATRIX Hook #3):
  Executes the exact KKT marginal-preservation theorem (Thm 74-1):
    For any p in Delta(Z_q^n) and any s_0 in (0, 1], let
      q_{s_0}(x, y) := p(x) s_0^{d_H(x,y)} p(y) / Z(p; s_0),  Z = p^T K_{s_0}^{ox n} p,
      q_X(x) := p(x) (K_{s_0}^{ox n} p)(x) / Z,  bar_mu := E_{q}[d_H(X, Y)] / n.
    Then identically for ALL p:
      H(Y | X) = H(q_X) + 2 D_KL(q_X || p) - ln(1/Z) + n * bar_mu * ln(1/s_0).
    When p is an exact KKT point (q_X == p, D_KL == 0) -- WITHOUT needing p in P_n --
      H(p) - ln(1/Z) = H(Y | X) - n * bar_mu * ln(1/s_0) >= R_phi(p; s_0) >= R_2(p; s_0).

Sub-part 74-B1:
  - Evaluates Thm 74-1 & R_phi(p; s_0) on all saved exact KKT witnesses from m74a_out.json
    (C_5^2, C_5^4 KF_chiral, C_5^5 defect, C_7^{2..5} across s_0 in [0.560..0.700]), plus
    I_10..I_367, H^perp-products, p_2*-products, and size-matched RAND controls at s_0 = 0.580.
  - Runs adversarial KKT-constrained ALM minimization of R_phi(p; s_0) on C_7^{2,3,4} at
    s_0 in {0.580, 0.600, 0.650} starting from 74-A1 verified KKT basins.

Sub-part 74-B2:
  - Exact S_6-averaging (720/720 perms) & s_0-deformation (s_0 in {u_1, 0.580, 0.600}) of
    (H^perp)^2 vs Move 73's T* ([0,1,2,3,0,3]) and 3 other wt3=6 twists (T_01, T_02, T_16).

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO external FFT.
"""
from __future__ import annotations

import argparse
import ast
import ctypes
import itertools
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

IN_M74A = HERE / "m74a_out.json"
OUT_PATH = HERE / "m74b_out.json"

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


C_M74B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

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

static void stencil_1d_q(const double *src, double *dst, int N, int q, int stride, double s0) {
    int block = stride * q;
    int nblk = N / block;
    for (int b = 0; b < nblk; b++) {
        int base = b * block;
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
    }
}

static void apply_K_q(const double *src, double *dst, int q, int n, int N, double s0, double *buf) {
    int stride = 1;
    const double *cur = src;
    double *out = (n % 2 == 1) ? dst : buf;
    for (int j = n - 1; j >= 0; j--) {
        stencil_1d_q(cur, out, N, q, stride, s0);
        cur = out;
        out = (cur == dst) ? buf : dst;
        stride *= q;
    }
}

/* out[10]: Z, E_a, H_minus_L_tilted, R_phi, R_2, R_J, H_Y_given_X, sum_phi, H_qX, D_KL_qX_p */
static void eval_core_q(
    const double *p, int q, int n, int N, double s0, const int *order,
    double *F, double *B, double *Bn, double *out
) {
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d_q(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, q, strides[order[t]], s0);
    }
    double Z = 0.0;
    for (int i = 0; i < N; i++) Z += p[i] * F[i];
    double tau = (Z > 0.0) ? (1.0 / Z) : 0.0;
    double H_qX = 0.0, D_KL = 0.0;
    for (int i = 0; i < N; i++) {
        double qx = p[i] * F[i] * tau;
        if (qx > 1e-300) {
            H_qX -= qx * log(qx);
            if (p[i] > 1e-300) D_KL += qx * log(qx / p[i]);
        }
    }
    double ln_is = log(1.0 / s0);
    memcpy(B, p, (size_t)N * sizeof(double));
    double sea = 0.0, sh = 0.0, sphi = 0.0, sr2 = 0.0, srj = 0.0;
    for (int t = 0; t < n; t++) {
        int sj = strides[order[t]]; int block = sj * q; int nblk = N / block;
        const double *Ft = F + (size_t)t * (size_t)N;
        const double *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        double a_ea = 0.0, a_h = 0.0, a_phi = 0.0, a_r2 = 0.0, a_c = 0.0;
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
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
                    double w = tau * bt * fv;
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
                    a_c += w * ci;
                }
            }
        }
        sea += a_ea; sh += a_h; sphi += a_phi; sr2 += a_r2;
        srj += (a_c > 0.0) ? (-log(a_c)) : 0.0;
        if (t + 1 < n) {
            stencil_1d_q(B, Bn, N, q, sj, s0);
            double *tmp = B; B = Bn; Bn = tmp;
        }
    }
    double tt = sea * ln_is;
    out[0] = Z;
    out[1] = sea;
    out[2] = sh - tt;
    out[3] = sphi - tt;
    out[4] = sr2 - tt;
    out[5] = srj - tt;
    out[6] = sh;
    out[7] = sphi;
    out[8] = H_qX;
    out[9] = D_KL;
}

void m74b_eval_perms_batch(
    const double *p, int q, int n, double s0, const int *perms, int n_perms, double *out_all
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < n_perms; k++) {
        double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *B = (double *)malloc((size_t)N * sizeof(double));
        double *Bn = (double *)malloc((size_t)N * sizeof(double));
        eval_core_q(p, q, n, N, s0, perms + (size_t)k * (size_t)n, F, B, Bn, out_all + (size_t)k * 10);
        free(F); free(B); free(Bn);
    }
}

static double eval_and_grad_rphi_q(
    const double *p, int q, int n, int N, double s0, const int *order,
    double *grad, double *F, double *B, double *barF, double *barB, double *tmpF, double *tmpB
) {
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d_q(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, q, strides[order[t]], s0);
    }
    memcpy(B, p, (size_t)N * sizeof(double));
    for (int t = 0; t < n; t++) {
        stencil_1d_q(B + (size_t)t * (size_t)N, B + (size_t)(t + 1) * (size_t)N, N, q, strides[order[t]], s0);
    }
    double Z = 0.0;
    for (int i = 0; i < N; i++) Z += p[i] * F[i];
    double tau = (Z > 0.0) ? (1.0 / Z) : 0.0;
    double ln_is = log(1.0 / s0);
    memset(barF, 0, (size_t)(n + 1) * (size_t)N * sizeof(double));
    memset(barB, 0, (size_t)(n + 1) * (size_t)N * sizeof(double));
    double obj = 0.0;
    for (int t = 0; t < n; t++) {
        int sj = strides[order[t]]; int block = sj * q; int nblk = N / block;
        const double *Ft = F + (size_t)t * (size_t)N;
        const double *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        const double *Bt = B + (size_t)t * (size_t)N;
        double *bFt1 = barF + (size_t)(t + 1) * (size_t)N;
        double *bBt = barB + (size_t)t * (size_t)N;
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? (q - 1) : c - 1;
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
                    double qp = s0 * fp[r] * inv_fv;
                    double qm = s0 * fm[r] * inv_fv;
                    double ci = q0 * q0 + qp * qp + qm * qm;
                    if (ci > 1.0) ci = 1.0;
                    if (ci < 1.0 / 3.0) ci = 1.0 / 3.0;
                    double v = phi3_val(ci) - (qp + qm) * ln_is;
                    double dp = phi3_deriv_surr(ci);
                    double g0 = 2.0 * dp * q0;
                    double gp = 2.0 * dp * qp - ln_is;
                    double gm = 2.0 * dp * qm - ln_is;
                    obj += w * v;
                    double qg = q0 * g0 + qp * gp + qm * gm;
                    bb[r] += tau * fv * v;
                    double pref = tau * bt;
                    bf0[r] += pref * (v + g0 - qg);
                    bfp[r] += pref * s0 * (v + gp - qg);
                    bfm[r] += pref * s0 * (v + gm - qg);
                }
            }
        }
    }
    for (int t = 0; t < n; t++) {
        stencil_1d_q(barF + (size_t)t * (size_t)N, tmpF, N, q, strides[order[t]], s0);
        double *dst = barF + (size_t)(t + 1) * (size_t)N;
        for (int i = 0; i < N; i++) dst[i] += tmpF[i];
    }
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d_q(barB + (size_t)(t + 1) * (size_t)N, tmpB, N, q, strides[order[t]], s0);
        double *dst = barB + (size_t)t * (size_t)N;
        for (int i = 0; i < N; i++) dst[i] += tmpB[i];
    }
    double dtau = -(obj / Z);
    for (int i = 0; i < N; i++) {
        grad[i] = barF[(size_t)n * (size_t)N + (size_t)i] + barB[i] + 2.0 * dtau * F[i];
    }
    return obj;
}

void m74b_fd_check_rphi_grad(
    const double *p, int q, int n, double s0, const int *order, double *out_val, double *grad
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *barF = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *barB = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *tmpF = (double *)malloc((size_t)N * sizeof(double));
    double *tmpB = (double *)malloc((size_t)N * sizeof(double));
    *out_val = eval_and_grad_rphi_q(p, q, n, N, s0, order, grad, F, B, barF, barB, tmpF, tmpB);
    free(F); free(B); free(barF); free(barB); free(tmpF); free(tmpB);
}

/* Adversarial ALM minimizing R_phi(p; s0) subject to exact KKT (r_z <= 0, p_z r_z = 0) */
void m74b_alm_rphi_batch(
    int q, int n, double s0, const int *order,
    double *p_all, int n_seeds, int iters_stg,
    double *out_rphi, double *out_r2, double *out_Z, double *out_bm,
    double *out_rk, double *out_rs, double *out_ex, int *out_supp
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    static const double rhos[8] = {50.0, 200.0, 800.0, 3000.0, 12000.0, 50000.0, 200000.0, 1000000.0};

    #pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < n_seeds; s++) {
        double *p = p_all + (size_t)s * (size_t)N;
        double *lam = (double *)calloc((size_t)N, sizeof(double));
        double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *B = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *barF = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *barB = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *tmpF = (double *)malloc((size_t)N * sizeof(double));
        double *tmpB = (double *)malloc((size_t)N * sizeof(double));
        double *grad = (double *)malloc((size_t)N * sizeof(double));
        double *g = (double *)malloc((size_t)N * sizeof(double));
        double *r = (double *)malloc((size_t)N * sizeof(double));
        double *u = (double *)malloc((size_t)N * sizeof(double));
        double *w = (double *)malloc((size_t)N * sizeof(double));
        double *Ku = (double *)malloc((size_t)N * sizeof(double));
        double *Kw = (double *)malloc((size_t)N * sizeof(double));
        double *y = (double *)malloc((size_t)N * sizeof(double));
        double *p_try = (double *)malloc((size_t)N * sizeof(double));
        double *sv = (double *)malloc((size_t)N * sizeof(double));
        double *svt = (double *)malloc((size_t)N * sizeof(double));
        double *best_p = (double *)malloc((size_t)N * sizeof(double));
        memcpy(best_p, p, (size_t)N * sizeof(double));
        double best_rphi = 1e30;
        double met[10];

        for (int stg = 0; stg < 8; stg++) {
            double rho = rhos[stg];
            double step = 0.05;
            for (int it = 0; it < iters_stg; it++) {
                double rp = eval_and_grad_rphi_q(p, q, n, N, s0, order, grad, F, B, barF, barB, tmpF, tmpB);
                apply_K_q(p, g, q, n, N, s0, tmpF);
                double f = 0.0; for (int i = 0; i < N; i++) f += p[i] * g[i];
                double inv_f = 1.0 / ((f > 1e-30) ? f : 1e-30);
                double inv_f2 = inv_f * inv_f;
                double pen_in = 0.0, pen_eq = 0.0, ug = 0.0, wg = 0.0;
                double rk = -1e30, rs = 0.0;
                for (int i = 0; i < N; i++) {
                    double ri = 1.0 - g[i] * inv_f;
                    r[i] = ri;
                    if (ri > rk) rk = ri;
                    if (p[i] > 1e-12 && fabs(ri) > rs) rs = fabs(ri);
                    double val = lam[i] + rho * ri;
                    if (val > 0.0) { u[i] = val; pen_in += val * val - lam[i] * lam[i]; ug += val * g[i]; }
                    else { u[i] = 0.0; pen_in -= lam[i] * lam[i]; }
                    double wi = p[i] * ri;
                    w[i] = wi; pen_eq += wi * ri; wg += wi * g[i];
                }
                double L = rp + (0.5 / rho) * pen_in + 0.5 * rho * pen_eq;
                if (rk <= 1e-9 && rs <= 1e-9 && rp < best_rphi) {
                    best_rphi = rp; memcpy(best_p, p, (size_t)N * sizeof(double));
                }
                apply_K_q(u, Ku, q, n, N, s0, tmpF);
                apply_K_q(w, Kw, q, n, N, s0, tmpF);
                for (int i = 0; i < N; i++) {
                    grad[i] += -Ku[i] * inv_f + 2.0 * ug * inv_f2 * g[i]
                             + rho * (0.5 * r[i] * r[i] - Kw[i] * inv_f + 2.0 * wg * inv_f2 * g[i]);
                }
                double gn = 0.0; for (int i = 0; i < N; i++) gn += grad[i] * grad[i];
                gn = sqrt(gn);
                if (gn < 1e-13) break;
                double s_try = step;
                if (s_try * gn > 0.2) s_try = 0.2 / gn;
                int acc = 0;
                for (int bt = 0; bt < 14; bt++) {
                    for (int i = 0; i < N; i++) y[i] = p[i] - s_try * grad[i];
                    proj_simplex(N, y, p_try, sv, svt);
                    eval_core_q(p_try, q, n, N, s0, order, F, B, tmpB, met);
                    double rpt = met[3];
                    apply_K_q(p_try, g, q, n, N, s0, tmpF);
                    double ft = 0.0; for (int i = 0; i < N; i++) ft += p_try[i] * g[i];
                    double inv_ft = 1.0 / ((ft > 1e-30) ? ft : 1e-30);
                    double pin = 0.0, peq = 0.0;
                    for (int i = 0; i < N; i++) {
                        double ri = 1.0 - g[i] * inv_ft;
                        double val = lam[i] + rho * ri;
                        if (val > 0.0) pin += val * val - lam[i] * lam[i];
                        else pin -= lam[i] * lam[i];
                        double wi = p_try[i] * ri;
                        peq += wi * ri;
                    }
                    double Lt = rpt + (0.5 / rho) * pin + 0.5 * rho * peq;
                    if (Lt < L - 1e-13) {
                        memcpy(p, p_try, (size_t)N * sizeof(double));
                        step = s_try * 1.25;
                        if (step > 2.0) step = 2.0;
                        acc = 1;
                        break;
                    }
                    s_try *= 0.35;
                }
                if (!acc) break;
            }
            apply_K_q(p, g, q, n, N, s0, tmpF);
            double f = 0.0; for (int i = 0; i < N; i++) f += p[i] * g[i];
            double inv_f = 1.0 / ((f > 1e-30) ? f : 1e-30);
            for (int i = 0; i < N; i++) {
                double nv = lam[i] + rho * (1.0 - g[i] * inv_f);
                if (nv < 0.0) nv = 0.0;
                if (nv > 1e6) nv = 1e6;
                lam[i] = nv;
            }
        }
        if (best_rphi < 1e20) memcpy(p, best_p, (size_t)N * sizeof(double));
        eval_core_q(p, q, n, N, s0, order, F, B, tmpB, met);
        apply_K_q(p, g, q, n, N, s0, tmpF);
        double f = met[0];
        double inv_f = 1.0 / ((f > 1e-30) ? f : 1e-30);
        double rk = -1e30, rs = 0.0, hp = 0.0;
        int supp = 0;
        for (int i = 0; i < N; i++) {
            double ri = 1.0 - g[i] * inv_f;
            if (ri > rk) rk = ri;
            if (p[i] > 1e-12) { supp++; if (fabs(ri) > rs) rs = fabs(ri); }
            if (p[i] > 1e-300) hp -= p[i] * log(p[i]);
        }
        out_rphi[s] = met[3];
        out_r2[s] = met[4];
        out_Z[s] = met[0];
        out_bm[s] = met[1] / (double)n;
        out_rk[s] = rk;
        out_rs[s] = rs;
        out_ex[s] = hp - log(1.0 / met[0]);
        out_supp[s] = supp;

        free(lam); free(F); free(B); free(barF); free(barB); free(tmpF); free(tmpB);
        free(grad); free(g); free(r); free(u); free(w); free(Ku); free(Kw);
        free(y); free(p_try); free(sv); free(svt); free(best_p);
    }
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m74b_engine.c"
    so_path = tmp_dir / "m74b_engine.so"
    c_path.write_text(C_M74B_SRC, encoding="utf-8")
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
    lib.m74b_eval_perms_batch.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, ctypes.c_int, dptr]
    lib.m74b_fd_check_rphi_grad.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, dptr, dptr]
    lib.m74b_alm_rphi_batch.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, dptr, ctypes.c_int, ctypes.c_int,
        dptr, dptr, dptr, dptr, dptr, dptr, dptr, iptr,
    ]
    return lib


def phi3_py(c: float) -> float:
    if c >= 1.0: return 0.0
    if c <= 1.0 / 3.0: return math.log(3.0)
    if c >= 0.5:
        p = 0.5 * (1.0 + math.sqrt(2.0 * c - 1.0))
        if p <= 0.0 or p >= 1.0: return 0.0
        return -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))
    a = (2.0 + math.sqrt(6.0 * c - 2.0)) / 6.0
    b = max(0.0, 1.0 - 2.0 * a)
    s = 0.0
    if a > 0.0: s -= 2.0 * a * math.log(a)
    if b > 0.0: s -= b * math.log(b)
    return s


def brute_rphi_tilted(p: np.ndarray, q: int, n: int, s0: float, order: list[int]) -> dict:
    """Naive O((3q)^n) enumeration of q_{s0}(x, y) verifying Thm 74-1 and stencil exactness."""
    N = q ** n
    p_nd = p.reshape((q,) * n)
    # Build exact joint distribution
    joint: dict[tuple[tuple[int, ...], tuple[int, ...]], float] = {}
    Z = 0.0
    qX = np.zeros(N, dtype=np.float64)
    ea = 0.0
    for ix in range(N):
        px = float(p[ix])
        if px <= 0.0: continue
        # decode x
        x = [0] * n; t = ix
        for j in range(n - 1, -1, -1): x[j] = t % q; t //= q
        xt = tuple(x)
        for d in itertools.product((-1, 0, 1), repeat=n):
            dh = sum(1 for c in d if c != 0)
            y = [(x[j] + d[j]) % q for j in range(n)]
            iy = 0
            for c in y: iy = iy * q + c
            py = float(p[iy])
            if py <= 0.0: continue
            val = px * (s0 ** dh) * py
            joint[(xt, tuple(y))] = val
            Z += val
            qX[ix] += val
            ea += val * dh
    inv_Z = 1.0 / Z
    qX *= inv_Z
    ea *= inv_Z
    H_qX = -sum(float(v) * math.log(float(v)) for v in qX if v > 1e-300)
    D_KL = sum(float(qX[i]) * math.log(float(qX[i]) / float(p[i])) for i in range(N) if qX[i] > 1e-300 and p[i] > 1e-300)
    H_p = -sum(float(v) * math.log(float(v)) for v in p if v > 1e-300)
    # Sequential conditionals in order
    sum_h = 0.0; sum_phi = 0.0; sum_r2 = 0.0
    for t_idx in range(n):
        j_cur = order[t_idx]
        pref = order[:t_idx]
        buckets: dict[tuple[tuple[int, ...], tuple[int, ...]], list[float]] = {}
        for (xt, yt), raw in joint.items():
            key = (xt, tuple(yt[k] for k in pref))
            b = buckets.get(key)
            if b is None:
                b = [0.0, 0.0, 0.0]
                buckets[key] = b
            diff = (yt[j_cur] - xt[j_cur]) % q
            if diff == 0: b[0] += raw * inv_Z
            elif diff == 1: b[1] += raw * inv_Z
            else: b[2] += raw * inv_Z
        for b in buckets.values():
            w = b[0] + b[1] + b[2]
            if w <= 1e-300: continue
            qs = (b[0] / w, b[1] / w, b[2] / w)
            ci = max(1.0 / 3.0, min(1.0, qs[0] * qs[0] + qs[1] * qs[1] + qs[2] * qs[2]))
            sum_h += w * (-sum(v * math.log(v) for v in qs if v > 1e-300))
            sum_phi += w * phi3_py(ci)
            sum_r2 += w * (-math.log(ci))
    tt = ea * math.log(1.0 / s0)
    thm_lhs = sum_h
    thm_rhs = H_qX + 2.0 * D_KL - math.log(1.0 / Z) + tt
    return {
        "Z": Z, "E_a": ea, "H_Y_given_X": sum_h, "H_qX": H_qX, "D_KL": D_KL, "H_p": H_p,
        "R_phi": sum_phi - tt, "R_2": sum_r2 - tt, "H_minus_L_tilted": sum_h - tt,
        "thm74_1_err": abs(thm_lhs - thm_rhs),
        "excess_ent": H_p - math.log(1.0 / Z),
    }


def eval_perms_py(lib: ctypes.CDLL, p: np.ndarray, q: int, n: int, s0: float, perms: list[list[int]]) -> dict:
    pc = np.ascontiguousarray(p, dtype=np.float64)
    np_ = len(perms)
    perms_c = np.ascontiguousarray(np.array(perms, dtype=np.int32))
    out = np.zeros((np_, 10), dtype=np.float64)
    lib.m74b_eval_perms_batch(
        pc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), q, n, s0,
        perms_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), np_,
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    Z = float(out[0, 0])
    ea = float(out[0, 1])
    hyx = float(out[0, 6])
    hqx = float(out[0, 8])
    dkl = float(out[0, 9])
    hp = float(-np.sum(np.where(pc > 1e-300, pc * np.log(np.maximum(pc, 1e-300)), 0.0)))
    rphis = out[:, 3]
    r2s = out[:, 4]
    sphis = out[:, 7]
    i_min_rp = int(np.argmin(rphis))
    i_min_r2 = int(np.argmin(r2s))
    thm_err = abs(hyx - (hqx + 2.0 * dkl - math.log(1.0 / Z) + ea * math.log(1.0 / s0)))
    ex_ent = hp - math.log(1.0 / Z)
    return {
        "n_perms": np_,
        "Z": Z, "rate": Z ** (-1.0 / n), "bar_mu": ea / n,
        "H_p": hp, "H_qX": hqx, "D_KL_qX_p": dkl,
        "excess_ent": ex_ent, "H_Y_given_X": hyx,
        "thm74_1_err": thm_err,
        "min_R_phi": float(rphis[i_min_rp]), "best_ord_R_phi": perms[i_min_rp],
        "avg_R_phi": float(np.mean(rphis)), "max_R_phi": float(np.max(rphis)),
        "min_R_2": float(r2s[i_min_r2]), "best_ord_R_2": perms[i_min_r2],
        "avg_R_2": float(np.mean(r2s)),
        "sum_phi_over_HYX": float(np.mean(sphis) / hyx) if hyx > 1e-15 else 1.0,
        "bound_slack": float(ex_ent - float(np.max(rphis))),
    }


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


def build_n6_code_vec(H0: list[int], H1: list[int]) -> np.ndarray:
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


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def sample_perms(n: int, rng: np.random.Generator) -> list[list[int]]:
    if n <= 4:
        return [list(p) for p in itertools.permutations(range(n))]
    out = [list(range(n))]
    seen = {tuple(out[0])}
    while len(out) < 24:
        pm = list(int(x) for x in rng.permutation(n))
        tp = tuple(pm)
        if tp not in seen:
            seen.add(tp); out.append(pm)
    return out


def run_selftests(lib: ctypes.CDLL, rng: np.random.Generator) -> dict:
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    brute_errs = {}
    for tag, q, n, s0, ord_ in [
        ("C5_2_u1", 5, 2, U1_C5, [1, 0]),
        ("C7_2_u1", 7, 2, U1_C7, [0, 1]),
        ("C7_2_0.58", 7, 2, 0.580, [1, 0]),
        ("C7_2_0.65", 7, 2, 0.650, [0, 1]),
        ("C7_3_0.58", 7, 3, 0.580, [2, 0, 1]),
    ]:
        N = q ** n
        pv = rng.exponential(1.0, size=N) + 0.05
        pv /= pv.sum()
        br = brute_rphi_tilted(pv, q, n, s0, ord_)
        ev = eval_perms_py(lib, pv, q, n, s0, [ord_])
        err = max(
            abs(br["Z"] - ev["Z"]),
            abs(br["E_a"] / n - ev["bar_mu"]),
            abs(br["R_phi"] - ev["min_R_phi"]),
            abs(br["R_2"] - ev["min_R_2"]),
            abs(br["H_qX"] - ev["H_qX"]),
            abs(br["D_KL"] - ev["D_KL_qX_p"]),
            br["thm74_1_err"],
            ev["thm74_1_err"],
        )
        brute_errs[tag] = err
        assert err < 1e-12, f"Brute mismatch {tag}: {err}"

    # FD check for grad R_phi(p; s0)
    fd_errs = {}
    for tag, q, n, s0, ord_ in [
        ("C5_2_rphi_fd", 5, 2, 0.618, [0, 1]),
        ("C7_2_rphi_fd", 7, 2, 0.580, [1, 0]),
        ("C7_3_rphi_fd", 7, 3, 0.580, [2, 0, 1]),
    ]:
        N = q ** n
        pv = rng.exponential(1.0, size=N) + 0.2
        pv /= pv.sum()
        oc = np.array(ord_, dtype=np.int32)
        ov = ctypes.c_double(0.0)
        gr = np.zeros(N, dtype=np.float64)
        lib.m74b_fd_check_rphi_grad(pv.ctypes.data_as(dptr), q, n, s0, oc.ctypes.data_as(iptr), ctypes.byref(ov), gr.ctypes.data_as(dptr))
        gn = math.sqrt(float(np.sum(gr * gr)))
        mr = 0.0
        for _ in range(8):
            v = rng.standard_normal(N)
            v *= 1e-7 / (math.sqrt(float(np.sum(v * v))) + 1e-30)
            vp = ctypes.c_double(0.0); vm = ctypes.c_double(0.0); gp = np.zeros(N); gm = np.zeros(N)
            lib.m74b_fd_check_rphi_grad((pv + v).ctypes.data_as(dptr), q, n, s0, oc.ctypes.data_as(iptr), ctypes.byref(vp), gp.ctypes.data_as(dptr))
            lib.m74b_fd_check_rphi_grad((pv - v).ctypes.data_as(dptr), q, n, s0, oc.ctypes.data_as(iptr), ctypes.byref(vm), gm.ctypes.data_as(dptr))
            fd = (vp.value - vm.value) / 2.0
            an = float(np.sum(gr * v))
            rel = abs(fd - an) / max(1e-12, abs(an), gn * 1e-8)
            if rel > mr: mr = rel
        fd_errs[tag] = mr
        assert mr < 1e-7, f"grad R_phi FD fail {tag}: {mr}"
    return {"brute_errs": brute_errs, "fd_errs": fd_errs}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m74b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    rng = np.random.default_rng(74002)

    try:
        st_info = run_selftests(lib, rng)
        print(f"[m74b] Self-tests PASS: {st_info}", flush=True)
        if args.selftest:
            print("[m74b] --selftest complete!", flush=True)
            return

        assert IN_M74A.exists(), f"Missing {IN_M74A}; run m74a first!"
        m74a = json.loads(IN_M74A.read_text(encoding="utf-8"))
        saved_vecs = m74a["saved_vecs"]

        # -----------------------------------------------------------------
        # 1. Sub-part 74-B1: Thm 74-1 Bridge on Saved Exact KKT Witnesses
        # -----------------------------------------------------------------
        b1_kkt_rows = []
        any_bound_viol = False
        any_kkt_rphi_le_0 = False
        for k in sorted(saved_vecs.keys()):
            obj = saved_vecs[k]
            if obj["kind"] != 0:
                continue
            q, n, s0 = int(obj["q"]), int(obj["n"]), float(obj["s0"])
            if "p" in obj:
                pv = np.array(obj["p"], dtype=np.float64)
            else:
                pv = np.zeros(int(obj["N"]), dtype=np.float64)
                pv[obj["idx"]] = obj["val"]
            pv = np.maximum(pv, 0.0); pv /= pv.sum()
            perms = sample_perms(n, rng)
            ev = eval_perms_py(lib, pv, q, n, s0, perms)
            rec = obj["rec"]
            ev["label"] = k
            ev["q"] = q; ev["n"] = n; ev["s0"] = s0
            ev["rel_kkt"] = rec["rel_kkt"]
            ev["rel_sp"] = rec["rel_sp"]
            ev["supp"] = rec["supp"]
            ev["strict_kkt"] = rec["strict_kkt"]
            b1_kkt_rows.append(ev)
            if rec["strict_kkt"] and ev["bound_slack"] < -1e-8:
                any_bound_viol = True
            if rec["strict_kkt"] and q == 7 and s0 <= 0.600 and ev["min_R_phi"] <= 0.0:
                any_kkt_rphi_le_0 = True
            print(
                f"[74-B1 KKT] {k:24s}: bm={ev['bar_mu']:.5f} DKL={ev['D_KL_qX_p']:.2e} "
                f"ex={ev['excess_ent']:.5f} Rphi=[{ev['min_R_phi']:.5f},{ev['avg_R_phi']:.5f}] "
                f"R2={ev['min_R_2']:.5f} tight={ev['sum_phi_over_HYX']:.4f} slack={ev['bound_slack']:.2e}",
                flush=True,
            )

        # Reference families: I_n, H^perp-prods, p2*-prods, and size-matched RAND at s0=0.580
        wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
        wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
        i10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
        i33 = load_txt_pts(wdir3 / "seed_C7_d3_M33.txt")
        i108 = load_txt_pts(wdir1 / "d4_M108.txt")
        i367 = load_txt_pts(wdir1 / "d5_M367.txt")
        hp = build_hperp_c7()
        p1 = build_p1star_c7()
        m72b_path = REPO / "research/08_open_exploration/2026-12-25_move72-cont-kkt-phase-transition-and-exact-rphi-p4-p5/results_m72b.json"
        p2_best = np.array(json.loads(m72b_path.read_text())["saved_best"]["P2_best"]["p"], dtype=np.float64)

        ref_specs = [
            ("I10_0.580", make_indicator(i10, 7, 2), 7, 2, 0.580),
            ("I33_0.580", make_indicator(i33, 7, 3), 7, 3, 0.580),
            ("I108_0.580", make_indicator(i108, 7, 4), 7, 4, 0.580),
            ("I367_0.580", make_indicator(i367, 7, 5), 7, 5, 0.580),
            ("P2best_u1", p2_best, 7, 2, U1_C7),
            ("P2best_0.580", p2_best, 7, 2, 0.580),
            ("Hperp_u1", hp, 7, 3, U1_C7),
            ("Hperp_0.580", hp, 7, 3, 0.580),
            ("Hperp_x_p1_0.580", prod_vec(hp, p1), 7, 4, 0.580),
            ("Hperp_x_P2best_0.580", prod_vec(hp, p2_best), 7, 5, 0.580),
            ("RAND_10_0.580", make_indicator([tuple(int(x) for x in rng.integers(0, 7, 2)) for _ in range(10)], 7, 2), 7, 2, 0.580),
            ("RAND_33_0.580", make_indicator([tuple(int(x) for x in rng.integers(0, 7, 3)) for _ in range(33)], 7, 3), 7, 3, 0.580),
            ("RAND_108_0.580", make_indicator([tuple(int(x) for x in rng.integers(0, 7, 4)) for _ in range(108)], 7, 4), 7, 4, 0.580),
            ("RAND_367_0.580", make_indicator([tuple(int(x) for x in rng.integers(0, 7, 5)) for _ in range(367)], 7, 5), 7, 5, 0.580),
        ]
        b1_ref_rows = []
        for nm, pv, q, n, s0 in ref_specs:
            ev = eval_perms_py(lib, pv, q, n, s0, sample_perms(n, rng))
            ev["label"] = nm; ev["q"] = q; ev["n"] = n; ev["s0"] = s0
            b1_ref_rows.append(ev)
            print(f"[74-B1 REF] {nm:22s}: rate={ev['rate']:.4f} bm={ev['bar_mu']:.4f} DKL={ev['D_KL_qX_p']:.4f} ex={ev['excess_ent']:.4f} Rphi_min={ev['min_R_phi']:.4f}", flush=True)

        # -----------------------------------------------------------------
        # 2. Sub-part 74-B1b: Adversarial KKT-Constrained min R_phi(p; s0) ALM
        # -----------------------------------------------------------------
        b1_adv_rows = []
        dptr = ctypes.POINTER(ctypes.c_double)
        iptr = ctypes.POINTER(ctypes.c_int)
        for n in (2, 3, 4):
            N = 7 ** n
            ord_c = np.arange(n, dtype=np.int32)
            for s0 in (0.580, 0.600, 0.650):
                seeds = []
                # Start from m74a saved KKT vectors
                for mk in (f"C7_{n}_s{s0:.4f}_minbm", f"C7_{n}_s{s0:.4f}_maxrate"):
                    if mk in saved_vecs:
                        seeds.append((mk, np.array(saved_vecs[mk]["p"], dtype=np.float64)))
                # Plus I_n + jitter, H^perp-prods, uniform+jit, and random starts
                p_in = make_indicator({2: i10, 3: i33, 4: i108}[n], 7, n)
                seeds.append(("In_jit", 0.9 * p_in + 0.1 * rng.exponential(1.0, N) / N))
                if n == 2: seeds.append(("p2best", p2_best.copy()))
                if n == 3: seeds.append(("Hperp", hp.copy()))
                if n == 4: seeds.append(("Hperp_p1", prod_vec(hp, p1)))
                for k in range(6):
                    rp = rng.exponential(1.0, size=N); rp /= rp.sum()
                    seeds.append((f"rand_{k}", rp))
                arr = np.ascontiguousarray(np.stack([np.maximum(s[1], 0.0) / np.sum(np.maximum(s[1], 0.0)) for s in seeds], axis=0))
                ns = len(seeds)
                orp = np.zeros(ns); or2 = np.zeros(ns); oZ = np.zeros(ns); obm = np.zeros(ns)
                ork = np.zeros(ns); ors = np.zeros(ns); oex = np.zeros(ns); osp = np.zeros(ns, dtype=np.int32)
                iters_stg = 120 if n <= 3 else 70
                lib.m74b_alm_rphi_batch(
                    7, n, s0, ord_c.ctypes.data_as(iptr), arr.ctypes.data_as(dptr), ns, iters_stg,
                    orp.ctypes.data_as(dptr), or2.ctypes.data_as(dptr), oZ.ctypes.data_as(dptr),
                    obm.ctypes.data_as(dptr), ork.ctypes.data_as(dptr), ors.ctypes.data_as(dptr),
                    oex.ctypes.data_as(dptr), osp.ctypes.data_as(iptr),
                )
                ver = []
                for i in range(ns):
                    r = {
                        "seed": seeds[i][0], "R_phi": float(orp[i]), "R_2": float(or2[i]),
                        "Z": float(oZ[i]), "bar_mu": float(obm[i]), "rel_kkt": float(ork[i]),
                        "rel_sp": float(ors[i]), "excess_ent": float(oex[i]), "supp": int(osp[i]),
                        "strict_kkt": bool(ork[i] <= 1e-9 and ors[i] <= 1e-9),
                    }
                    if r["strict_kkt"]:
                        ver.append((i, r))
                        if s0 <= 0.600 and r["R_phi"] <= 0.0:
                            any_kkt_rphi_le_0 = True
                        if r["R_phi"] > r["excess_ent"] + 1e-8:
                            any_bound_viol = True
                best_r = min(ver, key=lambda t: t[1]["R_phi"])[1] if ver else None
                b1_adv_rows.append({"n": n, "s0": s0, "n_seeds": ns, "n_strict": len(ver), "best_strict": best_r})
                print(
                    f"[74-B1 ADV] C7^{n} s0={s0:.3f}: strict={len(ver):2d}/{ns:2d} "
                    f"min_Rphi={best_r['R_phi'] if best_r else -999:.6f} bm={best_r['bar_mu'] if best_r else -1:.5f} "
                    f"ex={best_r['excess_ent'] if best_r else -1:.5f} seed={best_r['seed'] if best_r else 'none'}",
                    flush=True,
                )

        # -----------------------------------------------------------------
        # 3. Sub-part 74-B2: Exact S_6-Avg (720/720 Perms) of T* & Twists
        # -----------------------------------------------------------------
        all_720 = [list(p) for p in itertools.permutations(range(6))]
        H0 = [1, 0, 0, 0, 2, 3]
        codes = [
            ("Hperp_sq", prod_vec(hp, hp), None, None),
            ("T_star_03", build_n6_code_vec(H0, [0, 1, 2, 3, 0, 3]), H0, [0, 1, 2, 3, 0, 3]),
            ("T_01", build_n6_code_vec(H0, [0, 1, 2, 3, 0, 1]), H0, [0, 1, 2, 3, 0, 1]),
            ("T_02", build_n6_code_vec(H0, [0, 1, 2, 3, 0, 2]), H0, [0, 1, 2, 3, 0, 2]),
            ("T_16_66", build_n6_code_vec(H0, [0, 1, 2, 3, 6, 6]), H0, [0, 1, 2, 3, 6, 6]),
        ]
        b2_rows = []
        for nm, pv, h0, h1 in codes:
            for s0 in (U1_C7, 0.580, 0.600):
                ev = eval_perms_py(lib, pv, 7, 6, s0, all_720)
                ev["label"] = nm; ev["s0"] = s0; ev["H0"] = h0; ev["H1"] = h1
                ev["avg_R_phi_per_c"] = ev["avg_R_phi"] / 6.0
                ev["min_R_phi_per_c"] = ev["min_R_phi"] / 6.0
                b2_rows.append(ev)
                print(
                    f"[74-B2 S6] {nm:10s} s0={s0:.4f}: Rphi=[{ev['min_R_phi']:.6f}, avg={ev['avg_R_phi']:.6f}, max={ev['max_R_phi']:.6f}] "
                    f"R2=[{ev['min_R_2']:.6f}, avg={ev['avg_R_2']:.6f}] bm={ev['bar_mu']:.5f} DKL={ev['D_KL_qX_p']:.2e}",
                    flush=True,
                )

        out = {
            "meta": {
                "campaign": "move74-wiles-exact-kkt-hole-obstruction-and-tilted-rphi",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "selftests": st_info,
                "threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
                "any_bound_viol": any_bound_viol,
                "any_kkt_rphi_le_0": any_kkt_rphi_le_0,
            },
            "b1_kkt_rows": b1_kkt_rows,
            "b1_ref_rows": b1_ref_rows,
            "b1_adv_rows": b1_adv_rows,
            "b2_s6_rows": b2_rows,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m74b] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} bytes) in {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
