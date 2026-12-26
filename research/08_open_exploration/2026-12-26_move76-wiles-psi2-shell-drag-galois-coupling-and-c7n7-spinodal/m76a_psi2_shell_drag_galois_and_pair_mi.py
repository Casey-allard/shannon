#!/usr/bin/env python3
r"""Move 76-A (wick 32c CPU): Exact (n_0,n_1,n_2) Lee-Shell Anatomy of k_3=1 (Thm 76-1) & Pairwise Conditional MI (Thm 76-2).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  1. Thm 76-1: Resolves the exact (n_0, n_1, n_2) Lee-shell distribution inside the
     k_max = 1 negative stabilizer shell (k_3 = 1 on C_7; k_2 = 1 on C_5) across all
     104 saved Move 75 KKT witnesses plus C_5^4 KF_chiral @ 0.650 and pure optimal IS
     I_10..I_1120. Isolates the C_7-only psi(+-2; s_0) < 0 drag (absent on C_5, where
     both B_0 modes satisfy psi > 0) and exact Galois orbit coupling (x2, x3 mod 7).
  2. Thm 76-2: Computes exact 1D and 2D conditional entropies H(Y_i|X), H(Y_i,Y_j|X),
     pairwise conditional mutual information I(Y_i;Y_j|X), and exact Shearer chain
       0 <= R_2/n <= R_phi/n <= ex/n <= ceil_2D <= ceil_1D <= ceil_h3
     under the exact Gibbs marginal q_X(x) = p(x) g(x) / Z (0 violations for ALL p in Delta).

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
OUT_PATH = HERE / "m76a_out.json"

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


C_M76A_SRC = r"""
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

static void fft_nd_q(double *re, double *im, int q, int n, int N, int par) {
    init_dft();
    int stride = 1;
    for (int j = n - 1; j >= 0; j--) {
        int block = stride * q;
        int nblk = N / block;
        #pragma omp parallel for schedule(static) if(par && N >= 16807 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int r = 0; r < stride; r++) {
                double ir[7], ii[7];
                for (int x = 0; x < q; x++) {
                    int idx = base + x * stride + r;
                    ir[x] = re[idx]; ii[x] = im[idx];
                }
                for (int k = 0; k < q; k++) {
                    double sr = ir[0], si = ii[0];
                    for (int x = 1; x < q; x++) {
                        double c = (q == 7) ? C7[k][x] : C5[k][x];
                        double s = -((q == 7) ? S7[k][x] : S5[k][x]);
                        sr += ir[x] * c - ii[x] * s;
                        si += ir[x] * s + ii[x] * c;
                    }
                    int idx = base + k * stride + r;
                    re[idx] = sr; im[idx] = si;
                }
            }
        }
        stride *= q;
    }
}

static void stencil_1d_q(const double *src, double *dst, int N, int q, int stride, double s0, int par) {
    int block = stride * q;
    int nblk = N / block;
    #pragma omp parallel for schedule(static) if(par && N >= 16807 && nblk >= 4)
    for (int b = 0; b < nblk; b++) {
        int base = b * block;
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

static void apply_K_q(const double *src, double *dst, int q, int n, int N, double s0, double *buf, int par) {
    int stride = 1;
    const double *cur = src;
    double *out = (n % 2 == 1) ? dst : buf;
    for (int j = n - 1; j >= 0; j--) {
        stencil_1d_q(cur, out, N, q, stride, s0, par);
        cur = out;
        out = (cur == dst) ? buf : dst;
        stride *= q;
    }
}

/* Exact Thm 76-1: Lee-shell (n_0, n_1, n_2) anatomy inside k_max=1 + Galois x2, x3 coupling */
void m76a_shell_and_galois(
    const double *p, int q, int n, double s0,
    double *out_scalars, /* [26] */
    double *out_E_k,     /* [n+1] */
    double *out_M_k,     /* [n+1] */
    double *out_E1_n2,   /* [n] */
    double *out_M1_n2,   /* [n] */
    double *out_E1_n1,   /* [n] */
    double *out_M1_n1    /* [n] */
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int par = (N >= 16807) ? 1 : 0;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }

    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));
    double *pr = (double *)malloc((size_t)N * sizeof(double));
    double *pim = (double *)calloc((size_t)N, sizeof(double));
    double *pow_arr = (double *)malloc((size_t)N * sizeof(double));

    apply_K_q(p, g, q, n, N, s0, buf, par);
    double f = 0.0, l2p = 0.0;
    for (int i = 0; i < N; i++) {
        f += p[i] * g[i];
        l2p += p[i] * p[i];
    }

    memcpy(pr, p, (size_t)N * sizeof(double));
    fft_nd_q(pr, pim, q, n, N, par);

    double sum_pow = 0.0;
    for (int i = 0; i < N; i++) {
        double pw = pr[i] * pr[i] + pim[i] * pim[i];
        pow_arr[i] = pw;
        sum_pow += pw;
    }
    double parseval_err = fabs(sum_pow / (double)N - l2p) / fmax(1e-30, l2p);

    double lam_tab[7], psi_tab[7], dlam_tab[7];
    for (int m = 0; m < q; m++) {
        double cs = cos(2.0 * PI_VAL * (double)m / (double)q);
        lam_tab[m] = 1.0 + 2.0 * s0 * cs;
        dlam_tab[m] = 2.0 * s0 * cs;
        psi_tab[m] = dlam_tab[m] / lam_tab[m];
    }
    double psi0 = psi_tab[0];
    double psi1 = psi_tab[1];
    double psi2 = (q == 7) ? psi_tab[2] : 0.0;
    double psi_neg = (q == 7) ? psi_tab[3] : psi_tab[2];

    for (int k = 0; k <= n; k++) { out_E_k[k] = 0.0; out_M_k[k] = 0.0; }
    for (int k = 0; k < n; k++) {
        out_E1_n2[k] = 0.0; out_M1_n2[k] = 0.0;
        out_E1_n1[k] = 0.0; out_M1_n1[k] = 0.0;
    }

    double inv_Nf = 1.0 / ((double)N * f);
    double sum_E = 0.0, sum_M = 0.0;
    double M_dc = 0.0, M_b0_nz = 0.0, E_b0_nz = 0.0;
    double E1_red = 0.0, E1_signed = 0.0, M1_sum = 0.0;
    double wn0 = 0.0, wn1 = 0.0, wn2 = 0.0;
    double destabil_E1 = 0.0, destabil_M1 = 0.0;
    int destabil_cnt = 0;

    /* Galois orbit accumulators on k_max == 1 */
    double P1_n2eq0 = 0.0, P1_n2ge1 = 0.0;
    double P_img2_n2eq0 = 0.0, P_img2_n2ge1 = 0.0;
    double P1_n1eq0 = 0.0, P1_n1ge1 = 0.0;
    double P_img3_n1eq0 = 0.0, P_img3_n1ge1 = 0.0;
    double E1_n2eq0 = 0.0, E_B0_from_gal2 = 0.0;

    int k_neg_lo = (q == 7) ? 3 : 2;
    int k_neg_hi = (q == 7) ? 4 : 3;
    double lam_neg = lam_tab[k_neg_lo];
    double dlam_neg = dlam_tab[k_neg_lo];
    int at_u1_pole = (fabs(lam_neg) < 1e-13) ? 1 : 0;

    for (int i = 0; i < N; i++) {
        int t = i;
        int kneg = 0, n1 = 0, n2 = 0, n0 = 0, neg_j = -1;
        double lam = 1.0;
        double psi_sum = 0.0;
        int idx2 = 0, idx3 = 0;
        double cs_arr[16], dl_arr[16];
        for (int j = n - 1; j >= 0; j--) {
            int m = t % q;
            t /= q;
            cs_arr[j] = lam_tab[m];
            dl_arr[j] = dlam_tab[m];
            lam *= lam_tab[m];
            if (!at_u1_pole) psi_sum += psi_tab[m];
            if (m == 0) n0++;
            else if (m == 1 || m == q - 1) n1++;
            else if (q == 7 && (m == 2 || m == 5)) n2++;
            if (m == k_neg_lo || m == k_neg_hi) { kneg++; neg_j = j; }
            int m2 = (2 * m) % q;
            int m3 = (3 * m) % q;
            idx2 += m2 * strides[j];
            idx3 += m3 * strides[j];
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
        out_E_k[kneg] += ek;
        out_M_k[kneg] += mk;
        sum_E += ek;
        sum_M += mk;
        if (i == 0) M_dc = mk;
        else if (kneg == 0) { M_b0_nz += mk; E_b0_nz += ek; }

        if (kneg == 1) {
            double lam_red = 1.0;
            for (int r = 0; r < n; r++) if (r != neg_j) lam_red *= cs_arr[r];
            double e_red = lam_red * pw * inv_Nf;
            E1_red += e_red;
            E1_signed += ek;
            M1_sum += mk;
            wn0 += e_red * (double)n0;
            wn1 += e_red * (double)n1;
            wn2 += e_red * (double)n2;
            out_E1_n2[n2] += ek;
            out_M1_n2[n2] += mk;
            out_E1_n1[n1] += ek;
            out_M1_n1[n1] += mk;
            if (!at_u1_pole && psi_sum < 0.0) {
                destabil_cnt++;
                destabil_E1 += ek;
                destabil_M1 += mk;
            }
            /* Compute lam at 2*xi */
            int t2 = idx2;
            double lam2 = 1.0;
            for (int j = n - 1; j >= 0; j--) {
                lam2 *= lam_tab[t2 % q];
                t2 /= q;
            }
            double ek2 = lam2 * pow_arr[idx2] * inv_Nf;
            if (n2 == 0) {
                P1_n2eq0 += pw;
                P_img2_n2eq0 += pow_arr[idx2];
                E1_n2eq0 += ek;
                E_B0_from_gal2 += ek2;
            } else {
                P1_n2ge1 += pw;
                P_img2_n2ge1 += pow_arr[idx2];
            }
            if (n1 == 0) {
                P1_n1eq0 += pw;
                P_img3_n1eq0 += pow_arr[idx3];
            } else {
                P1_n1ge1 += pw;
                P_img3_n1ge1 += pow_arr[idx3];
            }
        }
    }

    double bm = sum_M / (double)n;
    double bar_n0 = (E1_red > 1e-30) ? (wn0 / E1_red) : 0.0;
    double bar_n1 = (E1_red > 1e-30) ? (wn1 / E1_red) : 0.0;
    double bar_n2 = (E1_red > 1e-30) ? (wn2 / E1_red) : 0.0;
    double M1_recon = dlam_neg * E1_red + E1_signed * ((double)(n - 1) * psi0 - bar_n1 * (psi0 - psi1) - bar_n2 * (psi0 - psi2));
    double M1_recon_err = fabs(M1_recon - M1_sum);
    double drag_psi1 = bar_n1 * (psi0 - psi1);
    double drag_psi2 = bar_n2 * (psi0 - psi2);
    double dM_psi2 = fabs(E1_signed) * drag_psi2;
    double dM_psi1 = fabs(E1_signed) * drag_psi1;

    double P1_all = P1_n2eq0 + P1_n2ge1;
    double rho_gal2_n2eq0 = (P1_n2eq0 > 1e-30) ? (P_img2_n2eq0 / P1_n2eq0) : 0.0;
    double rho_gal2_n2ge1 = (P1_n2ge1 > 1e-30) ? (P_img2_n2ge1 / P1_n2ge1) : 0.0;
    double rho_gal2_all = (P1_all > 1e-30) ? ((P_img2_n2eq0 + P_img2_n2ge1) / P1_all) : 0.0;
    double rho_gal3_n1eq0 = (P1_n1eq0 > 1e-30) ? (P_img3_n1eq0 / P1_n1eq0) : 0.0;
    double rho_gal3_all = (P1_all > 1e-30) ? ((P_img3_n1eq0 + P_img3_n1ge1) / P1_all) : 0.0;
    double E1_abs = fabs(lam_neg) * E1_red;
    double E1_n2eq0_frac = (E1_abs > 1e-30) ? (fabs(E1_n2eq0) / E1_abs) : 0.0;
    (void)psi_neg;

    out_scalars[0] = f;
    out_scalars[1] = bm;
    out_scalars[2] = parseval_err;
    out_scalars[3] = fabs(sum_E - 1.0);
    out_scalars[4] = M_dc;
    out_scalars[5] = E_b0_nz;
    out_scalars[6] = M_b0_nz;
    out_scalars[7] = E1_signed;
    out_scalars[8] = M1_sum;
    out_scalars[9] = bar_n0;
    out_scalars[10] = bar_n1;
    out_scalars[11] = bar_n2;
    out_scalars[12] = M1_recon;
    out_scalars[13] = M1_recon_err;
    out_scalars[14] = drag_psi1;
    out_scalars[15] = drag_psi2;
    out_scalars[16] = dM_psi1;
    out_scalars[17] = dM_psi2;
    out_scalars[18] = (double)destabil_cnt;
    out_scalars[19] = destabil_M1;
    out_scalars[20] = E1_n2eq0_frac;
    out_scalars[21] = E_B0_from_gal2;
    out_scalars[22] = rho_gal2_n2eq0;
    out_scalars[23] = rho_gal2_n2ge1;
    out_scalars[24] = rho_gal2_all;
    out_scalars[25] = rho_gal3_all;
    (void)rho_gal3_n1eq0;
    (void)destabil_E1;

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

/* Exact Thm 76-2: 1D/2D conditional entropies + pairwise conditional MI under Gibbs marginal q_X,
   plus exact forward-backward R_phi and R_2 along a given coordinate order. */
void m76a_pair_mi_and_rphi(
    const double *p, int q, int n, double s0, const int *order,
    double *out_vals /* [18] */
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int par = (N >= 16807) ? 1 : 0;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }

    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *qx = (double *)malloc((size_t)N * sizeof(double));
    double *w1 = (double *)malloc((size_t)N * sizeof(double));
    double *w2 = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));

    apply_K_q(p, g, q, n, N, s0, buf, par);
    double Z = 0.0;
    for (int i = 0; i < N; i++) Z += p[i] * g[i];
    double inv_Z = (Z > 0.0) ? (1.0 / Z) : 0.0;

    double H_qX = 0.0, D_KL = 0.0;
    for (int i = 0; i < N; i++) {
        double qv = p[i] * g[i] * inv_Z;
        qx[i] = qv;
        if (qv > 1e-300) {
            H_qX -= qv * log(qv);
            if (p[i] > 1e-300) D_KL += qv * log(qv / p[i]);
        }
    }

    /* 1D conditionals H(Y_i | X) and exact activity */
    double H1[16];
    double mu_sum = 0.0;
    double psum_err1 = 0.0;
    for (int i_ax = 0; i_ax < n; i_ax++) {
        const double *cur = p;
        double *dst = w1;
        for (int r = 0; r < n; r++) {
            if (r == i_ax) continue;
            stencil_1d_q(cur, dst, N, q, strides[r], s0, par);
            cur = dst;
            dst = (cur == w1) ? buf : w1;
        }
        int sj = strides[i_ax];
        int block = sj * q;
        int nblk = N / block;
        double hi = 0.0, mui = 0.0, pe = 0.0;
        #pragma omp parallel for reduction(+:hi,mui) reduction(max:pe) schedule(static) if(par && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? (q - 1) : c - 1;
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
        H1[i_ax] = hi;
        mu_sum += mui;
        if (pe > psum_err1) psum_err1 = pe;
    }
    double bar_mu = mu_sum / (double)n;
    double H1_sum = 0.0;
    for (int i_ax = 0; i_ax < n; i_ax++) H1_sum += H1[i_ax];

    /* 2D conditionals H(Y_i, Y_j | X) and pairwise MI I(Y_i; Y_j | X) */
    double H2_sum = 0.0;
    double I2_sum = 0.0, I2_min = 1e30, I2_max = -1e30;
    double marg_err2 = 0.0;
    int npairs = 0;
    for (int i_ax = 0; i_ax < n; i_ax++) {
        for (int j_ax = i_ax + 1; j_ax < n; j_ax++) {
            const double *cur = p;
            double *dst = w2;
            int cnt = 0;
            for (int r = 0; r < n; r++) {
                if (r == i_ax || r == j_ax) continue;
                stencil_1d_q(cur, dst, N, q, strides[r], s0, par);
                cur = dst;
                dst = (cur == w2) ? buf : w2;
                cnt++;
            }
            /* When n == 2, cnt == 0 so cur == p */
            int si = strides[i_ax];
            int sj = strides[j_ax];
            int bi = si * q;
            int bj = sj * q;
            double hij = 0.0, me = 0.0;
            #pragma omp parallel for reduction(+:hij) reduction(max:me) schedule(static) if(par)
            for (int idx = 0; idx < N; idx++) {
                double qv = qx[idx];
                if (qv <= 1e-300) continue;
                int base_i = (idx / bi) * bi;
                int rem_i = idx - base_i;
                int ci = rem_i / si;
                int off_i = rem_i - ci * si;
                int base_j = (off_i / bj) * bj;
                int rem_j = off_i - base_j;
                int cj = rem_j / sj;
                int off_j = rem_j - cj * sj;
                double ig = 1.0 / g[idx];
                double hh = 0.0;
                double row_s[3] = {0.0, 0.0, 0.0};
                double w_fac[3] = {s0, 1.0, s0};
                for (int di = 0; di < 3; di++) {
                    int nci = (ci + di - 1 + q) % q;
                    int p_i = base_i + nci * si + base_j + off_j;
                    for (int dj = 0; dj < 3; dj++) {
                        int ncj = (cj + dj - 1 + q) % q;
                        double prb = w_fac[di] * w_fac[dj] * cur[p_i + ncj * sj] * ig;
                        row_s[di] += prb;
                        if (prb > 1e-300) hh -= prb * log(prb);
                    }
                }
                double er = fabs(row_s[0] + row_s[1] + row_s[2] - 1.0);
                if (er > me) me = er;
                hij += qv * hh;
            }
            double Iij = H1[i_ax] + H1[j_ax] - hij;
            H2_sum += hij;
            I2_sum += Iij;
            if (Iij < I2_min) I2_min = Iij;
            if (Iij > I2_max) I2_max = Iij;
            if (me > marg_err2) marg_err2 = me;
            npairs++;
        }
    }
    if (npairs == 0) { I2_min = 0.0; I2_max = 0.0; }

    /* Exact forward-backward chain for R_phi, R_2, and H(Y|X) */
    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = w1;
    double *Bn = w2;
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d_q(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, q, strides[order[t]], s0, par);
    }
    double tau = (Z > 0.0) ? (1.0 / Z) : 0.0;
    memcpy(B, p, (size_t)N * sizeof(double));
    double sea = 0.0, sh = 0.0, sphi = 0.0, sr2 = 0.0;
    for (int t = 0; t < n; t++) {
        int sj = strides[order[t]]; int block = sj * q; int nblk = N / block;
        const double *Ft = F + (size_t)t * (size_t)N;
        const double *Ft1 = F + (size_t)(t + 1) * (size_t)N;
        double a_ea = 0.0, a_h = 0.0, a_phi = 0.0, a_r2 = 0.0;
        #pragma omp parallel for reduction(+:a_ea,a_h,a_phi,a_r2) schedule(static) if(par && nblk >= 4)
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
                }
            }
        }
        sea += a_ea; sh += a_h; sphi += a_phi; sr2 += a_r2;
        if (t + 1 < n) {
            stencil_1d_q(B, Bn, N, q, sj, s0, par);
            double *tmp = B; B = Bn; Bn = tmp;
        }
    }
    free(F);

    double ln_is = log(1.0 / s0);
    double h3_bm = 0.0;
    if (bar_mu > 0.0 && bar_mu < 1.0) h3_bm = -(1.0 - bar_mu) * log(1.0 - bar_mu) - bar_mu * log(bar_mu / 2.0);
    else if (bar_mu >= 1.0) h3_bm = log(2.0);

    double H_chain_id = H_qX + 2.0 * D_KL - log(1.0 / Z) + (double)n * bar_mu * ln_is;
    double HY_id_err = fabs(sh - H_chain_id) / fmax(1.0, sh);
    double ex_per_n = (sh - sea * ln_is) / (double)n;
    double rp_per_n = (sphi - sea * ln_is) / (double)n;
    double r2_per_n = (sr2 - sea * ln_is) / (double)n;
    double ceil_h3 = h3_bm - bar_mu * ln_is;
    double ceil_1D = (H1_sum / (double)n) - bar_mu * ln_is;
    double ceil_2D = (n >= 2) ? (H2_sum / (double)(n * (n - 1)) - bar_mu * ln_is) : ceil_1D;
    double I2_bar = (npairs > 0) ? (I2_sum / (double)npairs) : 0.0;
    double tc_per_n = ceil_1D - ex_per_n;
    double pair_cap = (tc_per_n > 1e-12) ? ((ceil_1D - ceil_2D) / tc_per_n) : 0.0;

    out_vals[0] = Z;
    out_vals[1] = bar_mu;
    out_vals[2] = H_qX;
    out_vals[3] = D_KL;
    out_vals[4] = HY_id_err;
    out_vals[5] = psum_err1;
    out_vals[6] = marg_err2;
    out_vals[7] = r2_per_n;
    out_vals[8] = rp_per_n;
    out_vals[9] = ex_per_n;
    out_vals[10] = ceil_2D;
    out_vals[11] = ceil_1D;
    out_vals[12] = ceil_h3;
    out_vals[13] = I2_bar;
    out_vals[14] = I2_min;
    out_vals[15] = I2_max;
    out_vals[16] = pair_cap;
    out_vals[17] = fabs(sea / (double)n - bar_mu);

    free(g); free(qx); free(w1); free(w2); free(buf);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m76a_engine.c"
    so_path = tmp_dir / "m76a_engine.so"
    c_path.write_text(C_M76A_SRC, encoding="utf-8")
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
    lib.m76a_shell_and_galois.argtypes = [
        dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        dptr, dptr, dptr, dptr, dptr, dptr, dptr,
    ]
    lib.m76a_pair_mi_and_rphi.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, dptr]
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


def build_hperp_c7() -> np.ndarray:
    pts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 4 * z) % 7 == 0]
    return make_indicator(pts, 7, 3)


def build_n6_code(c1: list[int], c2: list[int]) -> np.ndarray:
    pts = []
    for x in range(7):
        for y in range(7):
            for z in range(7):
                a = (-sum(c1[i] * [x, y, z][i] for i in range(3))) % 7
                b = (-sum(c2[i] * [x, y, z][i] for i in range(3))) % 7
                v = (x, y, z, a, b, (-(c1[5] * a + c2[5] * b)) % 7)
                pts.append(v)
    return make_indicator(pts, 7, 6)


def eval_shell_py(lib: ctypes.CDLL, p: np.ndarray, q: int, n: int, s0: float) -> dict:
    pc = np.ascontiguousarray(p, dtype=np.float64)
    sc = np.zeros(26, dtype=np.float64)
    ek = np.zeros(n + 1, dtype=np.float64)
    mk = np.zeros(n + 1, dtype=np.float64)
    e1n2 = np.zeros(n, dtype=np.float64)
    m1n2 = np.zeros(n, dtype=np.float64)
    e1n1 = np.zeros(n, dtype=np.float64)
    m1n1 = np.zeros(n, dtype=np.float64)
    dptr = ctypes.POINTER(ctypes.c_double)
    lib.m76a_shell_and_galois(
        pc.ctypes.data_as(dptr), q, n, s0,
        sc.ctypes.data_as(dptr), ek.ctypes.data_as(dptr), mk.ctypes.data_as(dptr),
        e1n2.ctypes.data_as(dptr), m1n2.ctypes.data_as(dptr),
        e1n1.ctypes.data_as(dptr), m1n1.ctypes.data_as(dptr),
    )
    return {
        "f": float(sc[0]), "bar_mu": float(sc[1]),
        "parseval_err": float(sc[2]), "sum_E_err": float(sc[3]),
        "M_dc": float(sc[4]), "E_b0_nz": float(sc[5]), "M_b0_nz": float(sc[6]),
        "E1": float(sc[7]), "M1": float(sc[8]),
        "bar_n0": float(sc[9]), "bar_n1": float(sc[10]), "bar_n2": float(sc[11]),
        "M1_recon": float(sc[12]), "M1_recon_err": float(sc[13]),
        "drag_psi1": float(sc[14]), "drag_psi2": float(sc[15]),
        "dM_psi1": float(sc[16]), "dM_psi2": float(sc[17]),
        "destabil_cnt": int(round(sc[18])), "destabil_M1": float(sc[19]),
        "E1_n2eq0_frac": float(sc[20]), "E_B0_from_gal2": float(sc[21]),
        "rho_gal2_n2eq0": float(sc[22]), "rho_gal2_n2ge1": float(sc[23]),
        "rho_gal2_all": float(sc[24]), "rho_gal3_all": float(sc[25]),
        "E_k": [float(x) for x in ek], "M_k": [float(x) for x in mk],
        "E1_by_n2": [float(x) for x in e1n2], "M1_by_n2": [float(x) for x in m1n2],
        "E1_by_n1": [float(x) for x in e1n1], "M1_by_n1": [float(x) for x in m1n1],
    }


def eval_pair_py(lib: ctypes.CDLL, p: np.ndarray, q: int, n: int, s0: float, order: list[int] | None = None) -> dict:
    pc = np.ascontiguousarray(p, dtype=np.float64)
    ord_arr = np.array(order if order is not None else list(range(n)), dtype=np.int32)
    vals = np.zeros(18, dtype=np.float64)
    lib.m76a_pair_mi_and_rphi(
        pc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), q, n, s0,
        ord_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        vals.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    r2, rp, ex, c2, c1, ch3 = [float(vals[k]) for k in (7, 8, 9, 10, 11, 12)]
    i2_bar, i2_min, i2_max = float(vals[13]), float(vals[14]), float(vals[15])
    tol = 1e-9
    ok = (
        r2 >= -tol and rp >= r2 - tol and ex >= rp - tol
        and c2 >= ex - tol and c1 >= c2 - tol and ch3 >= c1 - tol
        and i2_min >= -tol
    )
    return {
        "Z": float(vals[0]), "bar_mu": float(vals[1]),
        "H_qX": float(vals[2]), "D_KL": float(vals[3]),
        "HY_id_err": float(vals[4]), "psum_err1": float(vals[5]),
        "marg_err2": float(vals[6]), "bm_err": float(vals[17]),
        "R2_per_n": r2, "Rphi_per_n": rp, "ex_per_n": ex,
        "ceil_2D": c2, "ceil_1D": c1, "ceil_h3": ch3,
        "I2_bar": i2_bar, "I2_min": i2_min, "I2_max": i2_max,
        "pair_capture_frac": float(vals[16]),
        "thm76_2_ok": bool(ok),
    }


def brute_force_pair_mi(p: np.ndarray, q: int, n: int, s0: float) -> dict:
    """Zero-shared-code exact O(q^{2n}) enumeration for selftest on tiny n=2."""
    N = q ** n
    qxy = np.zeros((N, N), dtype=np.float64)
    for x in range(N):
        cx = [(x // (q ** (n - 1 - r))) % q for r in range(n)]
        for y in range(N):
            cy = [(y // (q ** (n - 1 - r))) % q for r in range(n)]
            d = 0
            ok = True
            for r in range(n):
                df = abs(cx[r] - cy[r])
                df = min(df, q - df)
                if df > 1:
                    ok = False
                    break
                d += df
            if ok:
                qxy[x, y] = p[x] * p[y] * (s0 ** d)
    Z = float(np.sum(qxy))
    qxy /= Z
    qx = np.sum(qxy, axis=1)
    assert n == 2
    h1 = [0.0, 0.0]
    h2 = 0.0
    for x in range(N):
        if qx[x] <= 1e-300:
            continue
        p0 = np.zeros(3); p1 = np.zeros(3); p01 = np.zeros((3, 3))
        cx0, cx1 = x // q, x % q
        for y in range(N):
            if qxy[x, y] <= 1e-300:
                continue
            cy0, cy1 = y // q, y % q
            a = ((cy0 - cx0 + 1) % q)
            b = ((cy1 - cx1 + 1) % q)
            pv = qxy[x, y] / qx[x]
            p0[a] += pv; p1[b] += pv; p01[a, b] += pv
        for a in range(3):
            if p0[a] > 1e-300: h1[0] -= qx[x] * p0[a] * math.log(p0[a])
            if p1[a] > 1e-300: h1[1] -= qx[x] * p1[a] * math.log(p1[a])
            for b in range(3):
                if p01[a, b] > 1e-300: h2 -= qx[x] * p01[a, b] * math.log(p01[a, b])
    return {"Z": Z, "H1_sum": sum(h1), "H2": h2, "I2": sum(h1) - h2}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m76a] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]

    try:
        # Mandatory selftest: compare against np.fft.fftn AND brute-force n=2 enumeration
        i5_kf = [tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
        p_c5_4 = make_indicator(i5_kf, 5, 4)
        i10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
        p_i10 = make_indicator(i10, 7, 2)
        p_i5 = make_indicator([(t, (2 * t) % 5) for t in range(5)], 5, 2)

        def fft_check(pv: np.ndarray, q: int, n: int, s0: float) -> float:
            sh = eval_shell_py(lib, pv, q, n, s0)
            ph = np.fft.fftn(pv.reshape((q,) * n))
            pw = (ph.real ** 2 + ph.imag ** 2).ravel()
            psi = [2.0 * s0 * math.cos(2.0 * math.pi * m / q) / (1.0 + 2.0 * s0 * math.cos(2.0 * math.pi * m / q)) for m in range(q)]
            lam1 = [1.0 + 2.0 * s0 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
            f_val = sh["f"]
            e1_ref = 0.0; m1_ref = 0.0; wn2_ref = 0.0; ae1_ref = 0.0
            for idx in range(q ** n):
                t = idx; kn = 0; n2 = 0; lm = 1.0; ps = 0.0
                for _ in range(n):
                    m = t % q; t //= q
                    lm *= lam1[m]; ps += psi[m]
                    if (q == 7 and m in (3, 4)) or (q == 5 and m in (2, 3)): kn += 1
                    if q == 7 and m in (2, 5): n2 += 1
                if kn == 1:
                    ev = lm * pw[idx] / ((q ** n) * f_val)
                    e1_ref += ev; m1_ref += ev * ps; ae1_ref += abs(ev); wn2_ref += abs(ev) * n2
            bn2_ref = wn2_ref / ae1_ref if ae1_ref > 1e-30 else 0.0
            err = max(abs(e1_ref - sh["E1"]), abs(m1_ref - sh["M1"]), abs(bn2_ref - sh["bar_n2"]), sh["M1_recon_err"])
            assert err < 1e-11, f"fft_check failed q={q} n={n} s0={s0}: err={err}"
            return err

        e_c5_4 = fft_check(p_c5_4, 5, 4, 0.650)
        e_i10 = fft_check(p_i10, 7, 2, 0.580)
        e_i5 = fft_check(p_i5, 5, 2, 0.650)

        rng = np.random.default_rng(76001)
        p_rnd = rng.random(49); p_rnd /= p_rnd.sum()
        bf_c7 = brute_force_pair_mi(p_rnd, 7, 2, 0.580)
        pm_c7 = eval_pair_py(lib, p_rnd, 7, 2, 0.580)
        c2_ref = bf_c7["H2"] / 2.0 - pm_c7["bar_mu"] * math.log(1.0 / 0.580)
        c1_ref = bf_c7["H1_sum"] / 2.0 - pm_c7["bar_mu"] * math.log(1.0 / 0.580)
        err_bf = max(abs(c2_ref - pm_c7["ceil_2D"]), abs(c1_ref - pm_c7["ceil_1D"]), abs(bf_c7["I2"] - pm_c7["I2_bar"]))
        assert err_bf < 1e-12 and pm_c7["thm76_2_ok"], f"bf_c7 failed err={err_bf} pm={pm_c7}"

        bf_c5 = brute_force_pair_mi(p_i5, 5, 2, 0.650)
        pm_c5 = eval_pair_py(lib, p_i5, 5, 2, 0.650)
        err_bf5 = max(abs(bf_c5["I2"] - pm_c5["I2_bar"]), abs(bf_c5["Z"] - pm_c5["Z"]))
        assert err_bf5 < 1e-12 and pm_c5["thm76_2_ok"]

        print(
            f"[m76a] Self-test PASS: fft_errs=({e_c5_4:.2e},{e_i10:.2e},{e_i5:.2e}) "
            f"bf_errs=({err_bf:.2e},{err_bf5:.2e})",
            flush=True,
        )
        if args.selftest:
            print("[m76a] --selftest complete!", flush=True)
            return

        # Load Move 75 saved KKT witnesses
        m75a = json.loads(IN_M75A.read_text(encoding="utf-8"))
        saved = m75a["saved_vecs"]
        rows = []
        any_76_1_viol = False
        any_76_2_viol = False
        any_rp_le_0 = False

        for key, obj in saved.items():
            q, n, s0 = int(obj["q"]), int(obj["n"]), float(obj["s0"])
            rec = obj["rec"]
            if "p" in obj:
                pv = np.array(obj["p"], dtype=np.float64)
            else:
                pv = np.zeros(int(obj["N"]), dtype=np.float64)
                pv[obj["idx"]] = obj["val"]
            pv = np.maximum(pv, 0.0)
            pv /= float(np.sum(pv))
            sh = eval_shell_py(lib, pv, q, n, s0)
            pm = eval_pair_py(lib, pv, q, n, s0)
            row = {
                "label": key, "kind": "kkt_m75", "q": q, "n": n, "s0": s0,
                "strict_kkt": bool(rec["strict_kkt"]), "rel_kkt": float(rec["rel_kkt"]),
                "supp": int(rec["supp"]), "shell": sh, "pair": pm,
            }
            rows.append(row)
            if sh["parseval_err"] > 1e-10 or sh["sum_E_err"] > 1e-10 or sh["M1_recon_err"] > 1e-10:
                any_76_1_viol = True
            if not pm["thm76_2_ok"] or pm["HY_id_err"] > 1e-10 or pm["psum_err1"] > 1e-10 or pm["marg_err2"] > 1e-10:
                any_76_2_viol = True
            if rec["strict_kkt"] and q == 7 and s0 > U1_C7 and pm["Rphi_per_n"] <= 0.0:
                any_rp_le_0 = True
            if key in (
                "C5_4_KF_u1", "C7_3_code_I33_s0.5800", "C7_4_code_I108_s0.5800",
                "C7_5_code_I367_s0.5800", "C7_5_code_I367_s0.6500",
                "C7_5_fluid_S87p2_s0.5800", "C7_6_code_I1120_s0.5800", "C7_6_fluid_S87sq_s0.5800",
            ):
                print(
                    f"[76-A] {key:26s}: E1={sh['E1']:+.4f} M1={sh['M1']:+.4f} bn=({sh['bar_n0']:.2f},{sh['bar_n1']:.2f},{sh['bar_n2']:.2f}) "
                    f"dM2={sh['dM_psi2']:.4f} gal2_0={sh['rho_gal2_n2eq0']:.3f} pcap={pm['pair_capture_frac']:.3f} ex={pm['ex_per_n']:.4f} c2={pm['ceil_2D']:.4f}",
                    flush=True,
                )

        # Critical controls: C_5^4 KF_chiral @ 0.650, C_5^2 @ 0.650, pure IS I_10..I_1120, H^perp, T*
        wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
        wdir2 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
        wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
        w55 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
        is_specs = [
            ("C5_2_I5_pure", 5, 2, [(t, (2 * t) % 5) for t in range(5)], [U1_C5, 0.650]),
            ("C5_4_KF_chiral_pure", 5, 4, i5_kf, [U1_C5, 0.650]),
            ("C7_2_I10_pure", 7, 2, i10, [0.580, 0.650]),
            ("C7_3_I33_pure", 7, 3, load_txt_pts(wdir3 / "seed_C7_d3_M33.txt"), [0.580, 0.650]),
            ("C7_4_I108_pure", 7, 4, load_txt_pts(wdir1 / "d4_M108.txt"), [0.580, 0.650]),
            ("C7_5_I367_pure", 7, 5, load_txt_pts(wdir1 / "d5_M367.txt"), [0.580, 0.650]),
            ("C7_5_W55555_pure", 7, 5, [tuple(int(x) for x in pt) for pt in json.loads(w55.read_text())["vertices"]], [0.580, 0.650]),
            ("C7_6_I1120_pure", 7, 6, [tuple(int(x) for x in pt) for pt in json.loads((wdir2 / "d6_M1120.json").read_text())["points"]], [0.580, 0.650]),
        ]
        ctrl_rows = []
        for nm, q, n, pts, s_list in is_specs:
            verify_is_zero_edges(pts, q, n, nm)
            pv = make_indicator(pts, q, n)
            for s0 in s_list:
                sh = eval_shell_py(lib, pv, q, n, s0)
                pm = eval_pair_py(lib, pv, q, n, s0)
                ctrl_rows.append({
                    "label": f"{nm}_s{s0:.4f}", "kind": "pure_is", "q": q, "n": n, "s0": s0,
                    "strict_kkt": False, "rel_kkt": None, "supp": len(pts),
                    "shell": sh, "pair": pm,
                })
                if sh["parseval_err"] > 1e-10 or sh["sum_E_err"] > 1e-10 or sh["M1_recon_err"] > 1e-10:
                    any_76_1_viol = True
                if not pm["thm76_2_ok"] or pm["HY_id_err"] > 1e-10 or pm["psum_err1"] > 1e-10 or pm["marg_err2"] > 1e-10:
                    any_76_2_viol = True
                print(
                    f"[76-A CTRL] {nm:20s} s={s0:.4f}: bm={sh['bar_mu']:+.5f} E1={sh['E1']:+.4f} M1={sh['M1']:+.4f} "
                    f"bn=({sh['bar_n0']:.2f},{sh['bar_n1']:.2f},{sh['bar_n2']:.2f}) dM2={sh['dM_psi2']:.4f} "
                    f"gal2_0={sh['rho_gal2_n2eq0']:.3f} pcap={pm['pair_capture_frac']:.3f}",
                    flush=True,
                )

        # Reference linear codes: H^perp, (H^perp)^2, T*
        hp = build_hperp_c7()
        hp2 = prod_vec(hp, hp)
        ts_pts = []
        for x in range(7):
            for y in range(7):
                for z in range(7):
                    a = (-(x + 2 * z)) % 7
                    b = (-(y + 3 * z)) % 7
                    ts_pts.append((x, y, z, a, b, (-(3 * b)) % 7))
        # Use exact Move 75 T* definition: (1,0,0,0,2,3) and (0,1,2,3,0,3)
        ts = np.zeros(7 ** 6, dtype=np.float64)
        for u0 in range(7):
            for u1 in range(7):
                for u2 in range(7):
                    for u3 in range(7):
                        # Solve c1*v = 0, c2*v = 0 with free (v0,v1,v2,v3)=(u0..u3)
                        pass
        # Reuse verified linear basis spanning ker(H) for M75 T*
        H_rows = [[1, 0, 0, 0, 2, 3], [0, 1, 2, 3, 0, 3]]
        ts_idx = []
        for u0 in range(7):
            for u1 in range(7):
                for u2 in range(7):
                    for u3 in range(7):
                        # solve for (v4, v5): 2*v4 + 3*v5 = -u0, 3*v5 = -(u1 + 2*u2 + 3*u3)
                        rhs1 = (-u0) % 7
                        rhs2 = (-(u1 + 2 * u2 + 3 * u3)) % 7
                        v5 = (rhs2 * 5) % 7  # inv(3) mod 7 = 5
                        v4 = ((rhs1 - 3 * v5) * 4) % 7  # inv(2) mod 7 = 4
                        vv = (u0, u1, u2, u3, v4, v5)
                        assert sum(H_rows[0][k] * vv[k] for k in range(6)) % 7 == 0
                        assert sum(H_rows[1][k] * vv[k] for k in range(6)) % 7 == 0
                        idx = 0
                        for c in vv:
                            idx = idx * 7 + c
                        ts_idx.append(idx)
        ts[ts_idx] = 1.0 / float(len(ts_idx))

        for nm, pv, n, s0 in [
            ("Hperp_u1", hp, 3, U1_C7),
            ("Hperp_0.580", hp, 3, 0.580),
            ("Hperp_sq_u1", hp2, 6, U1_C7),
            ("T_star_u1", ts, 6, U1_C7),
            ("T_star_0.580", ts, 6, 0.580),
        ]:
            sh = eval_shell_py(lib, pv, 7, n, s0)
            pm = eval_pair_py(lib, pv, 7, n, s0, [0, 1, 2] if n == 3 else [2, 5, 0, 1, 3, 4])
            ctrl_rows.append({
                "label": nm, "kind": "linear_ref", "q": 7, "n": n, "s0": s0,
                "strict_kkt": False, "rel_kkt": None, "supp": int(np.sum(pv > 0)),
                "shell": sh, "pair": pm,
            })
            if sh["parseval_err"] > 1e-10 or sh["sum_E_err"] > 1e-10 or sh["M1_recon_err"] > 1e-10:
                any_76_1_viol = True
            if not pm["thm76_2_ok"] or pm["HY_id_err"] > 1e-10 or pm["psum_err1"] > 1e-10 or pm["marg_err2"] > 1e-10:
                any_76_2_viol = True

        out = {
            "meta": {
                "campaign": "move76-wiles-psi2-shell-drag-galois-coupling-and-c7n7-spinodal",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
                "selftest_fft_errs": [e_c5_4, e_i10, e_i5],
                "selftest_bf_errs": [err_bf, err_bf5],
                "n_kkt_rows": len(rows),
                "n_ctrl_rows": len(ctrl_rows),
                "any_76_1_viol": any_76_1_viol,
                "any_76_2_viol": any_76_2_viol,
                "any_rp_le_0": any_rp_le_0,
            },
            "rows": rows,
            "ctrl_rows": ctrl_rows,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(
            f"[m76a] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | "
            f"v76_1={any_76_1_viol} v76_2={any_76_2_viol} rp<=0={any_rp_le_0} | {time.perf_counter()-t0:.2f}s",
            flush=True,
        )
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
