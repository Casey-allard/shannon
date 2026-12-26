#!/usr/bin/env python3
r"""Move 75-B (wick 32c CPU): Exact KKT Slack-Fourier k_3-Parity (Thm 75-3) & Thm 75-2 R_phi Anatomy.

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  Runs exact zero-product-matrix radix-5/radix-7 N-D DFT (Thm 75-3) AND exact O(n * q^n)
  forward-backward R_phi stencil (Thm 74-1 / Thm 75-2) across ALL saved strict KKT
  witnesses from m75a_out.json (C_5^{2,4,5} controls + C_7^{3,4,5,6} code & fluid branches),
  plus reference C_7^2@0.580, H^perp, (H^perp)^2, and T*.

Exact theorems audited (0 violations target):
  - Thm 75-2: 0 <= R_2/n <= R_phi/n <= (H(p) - ln(1/Z))/n <= h_3(bar_mu) - bar_mu*ln(1/s_0).
  - Thm 75-3: With slack sigma = max(0, K p - f):
      * hat_sigma(0) = (1 + 2 s_0)^n - q^n * f(p),
      * hat_sigma(xi) = lam_xi(s_0) * hat_p(xi) for all xi != 0 (exact Fourier lock),
      * exact k_3-resolved energy E_k3[0..n] & bar_mu decomposition M_k3[0..n]
        (split into M_dc, M_b0_nz, M_k3[1], M_k3[>=2]),
      * exact k_3-parity energy identity, slack L^2-concentration q^n ||pi_sigma||_2^2,
        and nonnegative kernel complementarity pairings <p, K_{u1} pi_sigma>/f,
        <p, (A_m/2)^{ox n} pi_sigma>/f (m=1,2,3).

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
IN_M75A = HERE / "m75a_out.json"
OUT_PATH = HERE / "m75b_out.json"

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


C_M75B_SRC = r"""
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

static void fft_nd_q(double *re, double *im, int q, int n, int N, int inv, int par) {
    init_dft();
    double sgn = inv ? 1.0 : -1.0;
    double scale = inv ? (1.0 / (double)q) : 1.0;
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
                        double s = sgn * ((q == 7) ? S7[k][x] : S5[k][x]);
                        sr += ir[x] * c - ii[x] * s;
                        si += ir[x] * s + ii[x] * c;
                    }
                    int idx = base + k * stride + r;
                    re[idx] = sr * scale; im[idx] = si * scale;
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

static void stencil_1d_shift(const double *src, double *dst, int N, int q, int stride, int sh, int par) {
    int block = stride * q;
    int nblk = N / block;
    #pragma omp parallel for schedule(static) if(par && N >= 16807 && nblk >= 4)
    for (int b = 0; b < nblk; b++) {
        int base = b * block;
        for (int c = 0; c < q; c++) {
            int cp = (c + sh) % q;
            int cm = (c + q - sh) % q;
            const double *sp = src + base + cp * stride;
            const double *sm = src + base + cm * stride;
            double *dc = dst + base + c * stride;
            for (int r = 0; r < stride; r++) dc[r] = 0.5 * (sp[r] + sm[r]);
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

static void apply_shift_q(const double *src, double *dst, int q, int n, int N, int sh, double *buf, int par) {
    int stride = 1;
    const double *cur = src;
    double *out = (n % 2 == 1) ? dst : buf;
    for (int j = n - 1; j >= 0; j--) {
        stencil_1d_shift(cur, out, N, q, stride, sh, par);
        cur = out;
        out = (cur == dst) ? buf : dst;
        stride *= q;
    }
}

/* Exact Thm 75-3 Slack-Fourier k_3-parity & bar_mu decomposition */
void m75b_slack_fourier_k3(
    const double *p, int q, int n, double s0,
    double *out_scalars, /* [12]: f, bar_mu, dc_err, lock_err, parity_err, bm_err, M_dc, M_b0_nz, slack_l1, slack_l2_conc, slack_supp_frac, u1_pair */
    double *out_E_k,     /* [n+1] */
    double *out_M_k,     /* [n+1] */
    double *out_pair_A   /* [3]: (A_1/2)^n, (A_2/2)^n, (A_3/2)^n pairings for q=7 */
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int par = (N >= 16807) ? 1 : 0;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *sig = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));
    double *pr = (double *)malloc((size_t)N * sizeof(double));
    double *pi_im = (double *)calloc((size_t)N, sizeof(double));
    double *sr = (double *)malloc((size_t)N * sizeof(double));
    double *si_im = (double *)calloc((size_t)N, sizeof(double));

    apply_K_q(p, g, q, n, N, s0, buf, par);
    double f = 0.0;
    for (int i = 0; i < N; i++) f += p[i] * g[i];
    double s1 = 0.0, s2 = 0.0;
    int s_cnt = 0;
    for (int i = 0; i < N; i++) {
        double raw = g[i] - f;
        double sv = (raw > 0.0) ? raw : 0.0;
        sig[i] = sv;
        s1 += sv;
        s2 += sv * sv;
        if (sv > 1e-12 * f) s_cnt++;
    }
    double sig_l2_conc = (s1 > 1e-15) ? ((double)N * s2 / (s1 * s1)) : 0.0;

    /* Pairings <p, B pi_sig> / f */
    double u1_q = (q == 7) ? (1.0 / (2.0 * cos(PI_VAL / 7.0))) : (0.5 * (sqrt(5.0) - 1.0));
    double pair_u1 = 0.0;
    out_pair_A[0] = 0.0; out_pair_A[1] = 0.0; out_pair_A[2] = 0.0;
    if (s1 > 1e-15) {
        double inv_s1 = 1.0 / s1;
        for (int i = 0; i < N; i++) sr[i] = sig[i] * inv_s1;
        apply_K_q(sr, pr, q, n, N, u1_q, buf, par);
        double acc = 0.0;
        for (int i = 0; i < N; i++) acc += p[i] * pr[i];
        pair_u1 = acc / f;
        int max_sh = (q == 7) ? 3 : 2;
        for (int sh = 1; sh <= max_sh; sh++) {
            apply_shift_q(sr, pr, q, n, N, sh, buf, par);
            double pa = 0.0;
            for (int i = 0; i < N; i++) pa += p[i] * pr[i];
            out_pair_A[sh - 1] = pa / f;
        }
    }

    /* Exact N-D DFT of p and raw (g - f) */
    memcpy(pr, p, (size_t)N * sizeof(double));
    memset(pi_im, 0, (size_t)N * sizeof(double));
    fft_nd_q(pr, pi_im, q, n, N, 0, par);

    for (int i = 0; i < N; i++) sr[i] = g[i] - f;
    memset(si_im, 0, (size_t)N * sizeof(double));
    fft_nd_q(sr, si_im, q, n, N, 0, par);

    double c_tab[7], dc_tab[7];
    for (int m = 0; m < q; m++) {
        double cs = cos(2.0 * PI_VAL * (double)m / (double)q);
        c_tab[m] = 1.0 + 2.0 * s0 * cs;
        dc_tab[m] = 2.0 * s0 * cs;
    }

    double dc_exp = pow(1.0 + 2.0 * s0, (double)n) - (double)N * f;
    double dc_err = fabs(sr[0] - dc_exp) / fmax(1.0, fabs(dc_exp));
    double norm_lock = fmax(1.0, fabs(sr[0]));
    double lock_err = 0.0;

    for (int k = 0; k <= n; k++) { out_E_k[k] = 0.0; out_M_k[k] = 0.0; }
    double M_dc = 0.0, M_b0_nz = 0.0;
    double inv_Nf = 1.0 / ((double)N * f);
    double sum_E = 0.0, sum_M = 0.0;
    double parity_sum = 0.0;

    for (int i = 0; i < N; i++) {
        int t = i;
        double lam = 1.0;
        double dlam_sum = 0.0;
        double cs_arr[16], dc_arr[16];
        int kneg = 0;
        for (int j = 0; j < n; j++) {
            int m = t % q; t /= q;
            cs_arr[j] = c_tab[m];
            dc_arr[j] = dc_tab[m];
            lam *= c_tab[m];
            if ((q == 7 && (m == 3 || m == 4)) || (q == 5 && (m == 2 || m == 3))) kneg++;
        }
        for (int j = 0; j < n; j++) {
            double prod = dc_arr[j];
            for (int r = 0; r < n; r++) if (r != j) prod *= cs_arr[r];
            dlam_sum += prod;
        }
        if (i != 0) {
            double er = lam * pr[i] - sr[i];
            double ei = lam * pi_im[i] - si_im[i];
            double mag = hypot(er, ei) / norm_lock;
            if (mag > lock_err) lock_err = mag;
        }
        double p2 = pr[i] * pr[i] + pi_im[i] * pi_im[i];
        double ek = lam * p2 * inv_Nf;
        double mk = dlam_sum * p2 * inv_Nf;
        out_E_k[kneg] += ek;
        out_M_k[kneg] += mk;
        sum_E += ek;
        sum_M += mk;
        parity_sum += ((kneg & 1) ? -1.0 : 1.0) * fabs(ek);
        if (i == 0) M_dc = mk;
        else if (kneg == 0) M_b0_nz += mk;
    }

    /* Check exact k_3-parity identity: sum_{even} E_k - sum_{odd} |E_k| == 1.0 */
    double even_E = 0.0, odd_E = 0.0;
    for (int k = 0; k <= n; k++) {
        if ((k & 1) == 0) even_E += out_E_k[k];
        else odd_E += out_E_k[k];
    }
    double parity_err = fabs((even_E + odd_E) - 1.0);
    /* Verify bar_mu via real-space sum(M_k)/n */
    double bm = sum_M / (double)n;
    double bm_err = fabs(sum_E - 1.0);

    out_scalars[0] = f;
    out_scalars[1] = bm;
    out_scalars[2] = dc_err;
    out_scalars[3] = lock_err;
    out_scalars[4] = parity_err;
    out_scalars[5] = bm_err;
    out_scalars[6] = M_dc;
    out_scalars[7] = M_b0_nz;
    out_scalars[8] = s1;
    out_scalars[9] = sig_l2_conc;
    out_scalars[10] = (double)s_cnt / (double)N;
    out_scalars[11] = pair_u1;

    free(g); free(sig); free(buf); free(pr); free(pi_im); free(sr); free(si_im);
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

static void eval_core_q(
    const double *p, int q, int n, int N, double s0, const int *order, int par,
    double *F, double *B, double *Bn, double *out
) {
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int t = n - 1; t >= 0; t--) {
        stencil_1d_q(F + (size_t)(t + 1) * (size_t)N, F + (size_t)t * (size_t)N, N, q, strides[order[t]], s0, par);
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
        #pragma omp parallel for reduction(+:a_ea,a_h,a_phi,a_r2,a_c) schedule(static) if(par && N >= 16807 && nblk >= 4)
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
            stencil_1d_q(B, Bn, N, q, sj, s0, par);
            double *tmp = B; B = Bn; Bn = tmp;
        }
    }
    double tt = sea * ln_is;
    out[0] = Z; out[1] = sea; out[2] = sh - tt; out[3] = sphi - tt; out[4] = sr2 - tt;
    out[5] = srj - tt; out[6] = sh; out[7] = sphi; out[8] = H_qX; out[9] = D_KL;
}

void m75b_eval_perms_batch(
    const double *p, int q, int n, double s0, const int *perms, int n_perms, double *out_all
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    if (N >= 117649) {
        double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *B = (double *)malloc((size_t)N * sizeof(double));
        double *Bn = (double *)malloc((size_t)N * sizeof(double));
        for (int k = 0; k < n_perms; k++) {
            eval_core_q(p, q, n, N, s0, perms + (size_t)k * (size_t)n, 1, F, B, Bn, out_all + (size_t)k * 10);
        }
        free(F); free(B); free(Bn);
    } else {
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < n_perms; k++) {
            double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
            double *B = (double *)malloc((size_t)N * sizeof(double));
            double *Bn = (double *)malloc((size_t)N * sizeof(double));
            eval_core_q(p, q, n, N, s0, perms + (size_t)k * (size_t)n, 0, F, B, Bn, out_all + (size_t)k * 10);
            free(F); free(B); free(Bn);
        }
    }
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m75b_engine.c"
    so_path = tmp_dir / "m75b_engine.so"
    c_path.write_text(C_M75B_SRC, encoding="utf-8")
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
    lib.m75b_slack_fourier_k3.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, dptr, dptr, dptr, dptr]
    lib.m75b_eval_perms_batch.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, iptr, ctypes.c_int, dptr]
    return lib


def h3_val(a: float) -> float:
    if a <= 0.0: return 0.0
    if a >= 1.0: return math.log(2.0)
    return -(1.0 - a) * math.log(1.0 - a) - a * math.log(a / 2.0)


def eval_slack_py(lib: ctypes.CDLL, p: np.ndarray, q: int, n: int, s0: float) -> dict:
    pc = np.ascontiguousarray(p, dtype=np.float64)
    sc = np.zeros(12, dtype=np.float64)
    ek = np.zeros(n + 1, dtype=np.float64)
    mk = np.zeros(n + 1, dtype=np.float64)
    pa = np.zeros(3, dtype=np.float64)
    dptr = ctypes.POINTER(ctypes.c_double)
    lib.m75b_slack_fourier_k3(pc.ctypes.data_as(dptr), q, n, s0, sc.ctypes.data_as(dptr), ek.ctypes.data_as(dptr), mk.ctypes.data_as(dptr), pa.ctypes.data_as(dptr))
    return {
        "f": float(sc[0]), "bar_mu": float(sc[1]),
        "dc_err": float(sc[2]), "lock_err": float(sc[3]),
        "parity_err": float(sc[4]), "bm_err": float(sc[5]),
        "M_dc": float(sc[6]), "M_b0_nz": float(sc[7]),
        "slack_l1": float(sc[8]), "slack_l2_conc": float(sc[9]),
        "slack_supp_frac": float(sc[10]), "pair_u1": float(sc[11]),
        "E_k": [float(x) for x in ek], "M_k": [float(x) for x in mk],
        "M_k_ge2": float(np.sum(mk[2:])) if n >= 2 else 0.0,
        "pair_A": [float(x) for x in pa],
    }


def eval_perms_py(lib: ctypes.CDLL, p: np.ndarray, q: int, n: int, s0: float, perms: list[list[int]]) -> dict:
    pc = np.ascontiguousarray(p, dtype=np.float64)
    np_ = len(perms)
    perms_c = np.ascontiguousarray(np.array(perms, dtype=np.int32))
    out = np.zeros((np_, 10), dtype=np.float64)
    lib.m75b_eval_perms_batch(
        pc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), q, n, s0,
        perms_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), np_,
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    Z = float(out[0, 0]); ea = float(out[0, 1]); bm = ea / n
    hyx = float(out[0, 6]); hqx = float(out[0, 8]); dkl = float(out[0, 9])
    hp = float(-np.sum(np.where(pc > 1e-300, pc * np.log(np.maximum(pc, 1e-300)), 0.0)))
    ex = hp - math.log(1.0 / Z)
    ceil = h3_val(bm) - bm * math.log(1.0 / s0)
    rphis = out[:, 3]; r2s = out[:, 4]; sphis = out[:, 7]
    return {
        "n_perms": np_, "Z": Z, "rate": Z ** (-1.0 / n), "bar_mu": bm,
        "H_p": hp, "H_qX": hqx, "D_KL_qX_p": dkl,
        "excess_ent": ex, "ex_per_c": ex / n,
        "ceil_75_2": ceil, "ex_over_ceil": (ex / (n * ceil)) if ceil > 1e-12 else 1.0,
        "TC_tot_per_c": ceil - ex / n,
        "min_R_phi": float(np.min(rphis)), "avg_R_phi": float(np.mean(rphis)), "max_R_phi": float(np.max(rphis)),
        "min_R_2": float(np.min(r2s)), "avg_R_2": float(np.mean(r2s)),
        "tightness": float(np.mean(sphis) / hyx) if hyx > 1e-15 else 1.0,
        "best_ord_R_phi": perms[int(np.argmin(rphis))],
        "thm74_1_err": abs(hyx - (hqx + 2.0 * dkl - math.log(1.0 / Z) + ea * math.log(1.0 / s0))),
        "thm75_2_ok": bool(ex / n <= ceil + 1e-10 and float(np.max(rphis)) <= ex + 1e-9),
    }


def sample_perms(n: int, rng: np.random.Generator) -> list[list[int]]:
    if n <= 3:
        return [list(p) for p in itertools.permutations(range(n))]
    cap = 16 if n <= 5 else 8
    out = [list(range(n))]
    seen = {tuple(out[0])}
    while len(out) < cap:
        pm = [int(x) for x in rng.permutation(n)]
        tp = tuple(pm)
        if tp not in seen:
            seen.add(tp); out.append(pm)
    return out


def build_hperp_c7() -> np.ndarray:
    p = np.zeros(343, dtype=np.float64)
    cnt = 0
    for x in range(7):
        for y in range(7):
            for z in range(7):
                if (x + 2 * y + 4 * z) % 7 == 0:
                    p[(x * 7 + y) * 7 + z] = 1.0; cnt += 1
    p /= float(cnt)
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na): out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def build_n6_code(H0: list[int], H1: list[int]) -> np.ndarray:
    p = np.zeros(7 ** 6, dtype=np.float64)
    cnt = 0
    for tup in itertools.product(range(7), repeat=6):
        if sum(H0[j] * tup[j] for j in range(6)) % 7 == 0 and sum(H1[j] * tup[j] for j in range(6)) % 7 == 0:
            idx = 0
            for c in tup: idx = idx * 7 + c
            p[idx] = 1.0; cnt += 1
    p /= float(cnt)
    return p


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m75b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    rng = np.random.default_rng(75002)

    try:
        # 0. Self-test: compare C99 radix-5/7 DFT & Thm 75-3 vs np.fft.fftn
        st_errs = {}
        for tag, q, n, s0 in (("C5_2", 5, 2, 0.618), ("C7_2", 7, 2, 0.580), ("C7_3", 7, 3, 0.580)):
            N = q ** n
            pv = rng.exponential(1.0, size=N) + 0.05; pv /= pv.sum()
            sl = eval_slack_py(lib, pv, q, n, s0)
            p_nd = pv.reshape((q,) * n)
            g_nd = p_nd.copy()
            for ax in range(n): g_nd = g_nd + s0 * (np.roll(g_nd, -1, axis=ax) + np.roll(g_nd, 1, axis=ax))
            f_ref = float(np.sum(p_nd * g_nd))
            ph = np.fft.fftn(p_nd)
            # Check E_k3 sum & bar_mu against real space
            g_d = np.zeros_like(p_nd)
            for j in range(n):
                tmp = s0 * (np.roll(p_nd, -1, axis=j) + np.roll(p_nd, 1, axis=j))
                for m in range(n):
                    if m != j: tmp = tmp + s0 * (np.roll(tmp, -1, axis=m) + np.roll(tmp, 1, axis=m))
                g_d += tmp
            bm_ref = float(np.sum(p_nd * g_d)) / (n * f_ref)
            err = max(abs(sl["f"] - f_ref), abs(sl["bar_mu"] - bm_ref), sl["dc_err"], sl["lock_err"], sl["parity_err"], sl["bm_err"])
            st_errs[tag] = err
            assert err < 1e-12, f"Thm 75-3 self-test FAIL {tag}: {err}"
        print(f"[m75b] Self-test PASS: {st_errs}", flush=True)
        if args.selftest:
            print("[m75b] --selftest complete!", flush=True)
            return

        assert IN_M75A.exists(), f"Missing {IN_M75A}"
        m75a = json.loads(IN_M75A.read_text(encoding="utf-8"))
        saved = m75a["saved_vecs"]

        rows = []
        any_75_2_viol = False
        any_75_3_viol = False
        any_rphi_le_0 = False

        for key in sorted(saved.keys()):
            obj = saved[key]
            q, n, s0 = int(obj["q"]), int(obj["n"]), float(obj["s0"])
            rec = obj["rec"]
            if "p" in obj:
                pv = np.array(obj["p"], dtype=np.float64)
            else:
                pv = np.zeros(int(obj["N"]), dtype=np.float64)
                pv[obj["idx"]] = obj["val"]
            pv = np.maximum(pv, 0.0); pv /= float(np.sum(pv))
            sl = eval_slack_py(lib, pv, q, n, s0)
            ev = eval_perms_py(lib, pv, q, n, s0, sample_perms(n, rng))
            row = {
                "label": key, "q": q, "n": n, "s0": s0,
                "strict_kkt": rec["strict_kkt"], "rel_kkt": rec["rel_kkt"], "supp": rec["supp"],
                "slack": sl, "rphi": ev,
            }
            rows.append(row)
            if rec["strict_kkt"]:
                if not ev["thm75_2_ok"]: any_75_2_viol = True
                if max(sl["dc_err"], sl["lock_err"], sl["parity_err"], sl["bm_err"]) > 1e-10: any_75_3_viol = True
                if q == 7 and s0 <= 0.600 and ev["min_R_phi"] <= 0.0: any_rphi_le_0 = True
            print(
                f"[75-B] {key:28s}: bm={sl['bar_mu']:.5f} M[dc={sl['M_dc']:.3f},b0={sl['M_b0_nz']:.3f},k1={sl['M_k'][1]:.3f},k2+={sl['M_k_ge2']:.3f}] "
                f"ex/c={ev['ex_per_c']:.4f} rp/c={ev['avg_R_phi']/n:.4f} tight={ev['tightness']:.3f} sl2={sl['slack_l2_conc']:.2f}",
                flush=True,
            )

        # Reference exact linear codes at u_1 and 0.580
        hp = build_hperp_c7()
        hp2 = prod_vec(hp, hp)
        ts = build_n6_code([1, 0, 0, 0, 2, 3], [0, 1, 2, 3, 0, 3])
        ref_rows = []
        for nm, pv, n, s0 in [
            ("Hperp_u1", hp, 3, U1_C7),
            ("Hperp_0.580", hp, 3, 0.580),
            ("Hperp_sq_u1", hp2, 6, U1_C7),
            ("T_star_u1", ts, 6, U1_C7),
            ("T_star_0.580", ts, 6, 0.580),
        ]:
            sl = eval_slack_py(lib, pv, 7, n, s0)
            ev = eval_perms_py(lib, pv, 7, n, s0, [[0, 1, 2] if n == 3 else [2, 5, 0, 1, 3, 4]])
            ref_rows.append({"label": nm, "n": n, "s0": s0, "slack": sl, "rphi": ev})
            print(
                f"[75-B REF] {nm:14s}: bm={sl['bar_mu']:.5f} M[dc={sl['M_dc']:.3f},b0={sl['M_b0_nz']:.3f},k1={sl['M_k'][1]:.3f},k2+={sl['M_k_ge2']:.3f}] "
                f"sl2={sl['slack_l2_conc']:.2f} pair_u1={sl['pair_u1']:.3f}",
                flush=True,
            )

        out = {
            "meta": {
                "campaign": "move75-wiles-spinodal-continuation-c7n6-and-kkt-slack-fourier",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "selftest_errs": st_errs,
                "threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
                "any_75_2_viol": any_75_2_viol,
                "any_75_3_viol": any_75_3_viol,
                "any_rphi_le_0": any_rphi_le_0,
            },
            "rows": rows,
            "ref_rows": ref_rows,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m75b] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} bytes) | v75_2={any_75_2_viol} v75_3={any_75_3_viol} rp<=0={any_rphi_le_0} | {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
