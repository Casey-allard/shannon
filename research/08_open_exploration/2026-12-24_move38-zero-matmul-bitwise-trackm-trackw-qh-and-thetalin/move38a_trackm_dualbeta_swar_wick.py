#!/usr/bin/env python3
r"""Move 38A (M38-TM, wick 32c — STRICTLY ZERO-MATMUL Dual-beta Track M d=2..7):
  - Scope: Unrestricted Theta(C_7) < vartheta (Seam S1 x Seam S6 Track M).
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS in embedded C99/OpenMP.
  - Uses exact radix-7 Rader-7 butterfly (g=3 mod 7: 1,3,2,6,4,5) in C99/OpenMP
    for monotone-restarted projected gradient / FISTA on M_{d,k}^beta, plus
    exact K1/K3 uint64 8-lane SWAR 7-bit ring shift-XOR-AND-popcount evaluator!
  - Runs BOTH beta = 1.0 and beta = 100.0 (proxy for beta=inf, tracking n_cross!)
    for all d = 2..6 (k=1..d) AND d = 7 (k=1,2,3; N = 823,543), seeded with:
      (1) ALL Fekete products (d1, k1) x (d2, k2) from solved smaller pairs,
      (2) Exact Unif(Z_7^{d-k}) x Unif(I_k) (Thm T2-M2),
      (3) P_4-fiber + Z_7 phase-shift perturbations,
      (4) Lean I_d (d<=6) + sparse/dense random starts.
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import re
import subprocess
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = Path("/home/callard/shannon")
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_VT7 = math.log(VT_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)

C_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static const double PI = 3.1415926535897932384626433832795;

/* Exact 7-point DFT using Rader's algorithm (generator g=3 mod 7: 1,3,2,6,4,5) */
/* Precomputed constants for dir = -1 (fwd) and dir = +1 (inv, unscaled) */
static double W6_RE_F[6], W6_IM_F[6];
static double W6_RE_I[6], W6_IM_I[6];
static const int RADER_P[6] = {1, 3, 2, 6, 4, 5};
static const int RADER_Q[6] = {1, 5, 4, 6, 2, 3}; /* g^-k mod 7 */
static int g_init = 0;

void init_rader7(void) {
    if (g_init) return;
    double cr[6], ci[6], c_ir[6], c_ii[6];
    for (int j = 0; j < 6; j++) {
        double af = -2.0 * PI * RADER_P[j] / 7.0;
        double ai =  2.0 * PI * RADER_P[j] / 7.0;
        cr[j] = cos(af); ci[j] = sin(af);
        c_ir[j] = cos(ai); c_ii[j] = sin(ai);
    }
    /* 6-point DFT of cr+i*ci and c_ir+i*c_ii */
    for (int k = 0; k < 6; k++) {
        double sfr = 0, sfi = 0, sir = 0, sii = 0;
        for (int j = 0; j < 6; j++) {
            double ang = -2.0 * PI * k * j / 6.0;
            double wr = cos(ang), wi = sin(ang);
            sfr += cr[j] * wr - ci[j] * wi;
            sfi += cr[j] * wi + ci[j] * wr;
            sir += c_ir[j] * wr - c_ii[j] * wi;
            sii += c_ir[j] * wi + c_ii[j] * wr;
        }
        W6_RE_F[k] = sfr / 6.0; W6_IM_F[k] = sfi / 6.0;
        W6_RE_I[k] = sir / 6.0; W6_IM_I[k] = sii / 6.0;
    }
    g_init = 1;
}

static inline void dft6_inplace(double *ar, double *ai, int inv) {
    double br[6], bi[6];
    const double sgn = inv ? 1.0 : -1.0;
    const double s3 = 0.86602540378443864676372317075294;
    for (int k = 0; k < 6; k++) {
        /* Exact 3x2 radix split: even + odd */
        double sr = 0.0, si = 0.0;
        /* Use exact angle cos/sin constants folded via butterfly */
        double r0 = ar[0] + ar[3], i0 = ai[0] + ai[3];
        double r1 = ar[1] + ar[4], i1 = ai[1] + ai[4];
        double r2 = ar[2] + ar[5], i2 = ai[2] + ai[5];
        double d0 = ar[0] - ar[3], e0 = ai[0] - ai[3];
        double d1 = ar[1] - ar[4], e1 = ai[1] - ai[4];
        double d2 = ar[2] - ar[5], e2 = ai[2] - ai[5];
        if (k == 0) { sr = r0 + r1 + r2; si = i0 + i1 + i2; }
        else if (k == 2) {
            double tr = r0 - 0.5*(r1+r2), ti = i0 - 0.5*(i1+i2);
            double qr = sgn*s3*(r1-r2), qi = sgn*s3*(i1-i2);
            sr = tr - qi; si = ti + qr;
        } else if (k == 4) {
            double tr = r0 - 0.5*(r1+r2), ti = i0 - 0.5*(i1+i2);
            double qr = sgn*s3*(r1-r2), qi = sgn*s3*(i1-i2);
            sr = tr + qi; si = ti - qr;
        } else if (k == 1) {
            double tr = d0 + 0.5*(d1-d2), ti = e0 + 0.5*(e1-e2);
            double qr = sgn*s3*(d1+d2), qi = sgn*s3*(e1+e2);
            sr = tr - qi; si = ti + qr;
        } else if (k == 3) {
            sr = d0 - d1 + d2; si = e0 - e1 + e2;
        } else {
            double tr = d0 + 0.5*(d1-d2), ti = e0 + 0.5*(e1-e2);
            double qr = sgn*s3*(d1+d2), qi = sgn*s3*(e1+e2);
            sr = tr + qi; si = ti - qr;
        }
        br[k] = sr; bi[k] = si;
    }
    for (int k = 0; k < 6; k++) { ar[k] = br[k]; ai[k] = bi[k]; }
}

static inline void dft7_stride(double *re, double *im, int64_t base, int64_t stride, int inv) {
    double x0r = re[base], x0i = im[base];
    double ar[6], ai[6];
    double sumr = x0r, sumi = x0i;
    for (int j = 0; j < 6; j++) {
        int64_t idx = base + (int64_t)RADER_Q[j] * stride;
        ar[j] = re[idx]; ai[j] = im[idx];
        sumr += ar[j]; sumi += ai[j];
    }
    dft6_inplace(ar, ai, 0);
    const double *wr = inv ? W6_RE_I : W6_RE_F;
    const double *wi = inv ? W6_IM_I : W6_IM_F;
    for (int k = 0; k < 6; k++) {
        double tr = ar[k] * wr[k] - ai[k] * wi[k];
        double ti = ar[k] * wi[k] + ai[k] * wr[k];
        ar[k] = tr; ai[k] = ti;
    }
    dft6_inplace(ar, ai, 1);
    re[base] = sumr; im[base] = sumi;
    for (int j = 0; j < 6; j++) {
        int64_t idx = base + (int64_t)RADER_P[j] * stride;
        re[idx] = x0r + ar[j];
        im[idx] = x0i + ai[j];
    }
}

/* Full d-dimensional radix-7 Rader FFT in-place (inv=0 fwd, inv=1 unscaled inv) */
void fft7nd(double *re, double *im, int d, int inv) {
    init_rader7();
    int64_t N = 1;
    for (int j = 0; j < d; j++) N *= 7;
    int64_t stride = 1;
    for (int axis = d - 1; axis >= 0; axis--) {
        int64_t block = stride * 7;
        int64_t n_groups = N / block;
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int64_t g = 0; g < n_groups; g++) {
            int64_t gbase = g * block;
            for (int64_t off = 0; off < stride; off++) {
                dft7_stride(re, im, gbase + off, stride, inv);
            }
        }
        stride = block;
    }
    if (inv) {
        double invN = 1.0 / (double)N;
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) {
            re[i] *= invN;
            im[i] *= invN;
        }
    }
}

/* Exact Euclidean projection onto probability simplex Delta_N (Duchi et al. sort-free threshold? Use qsort) */
static int cmp_desc(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) - (da > db);
}

static void proj_simplex(const double *v, double *out, double *tmp, int64_t N) {
    /* Fast active-set filter: only sort positive entries shifted by max-1! */
    double mx = v[0];
    for (int64_t i = 1; i < N; i++) if (v[i] > mx) mx = v[i];
    int64_t cnt = 0;
    double lo = mx - 1.0;
    for (int64_t i = 0; i < N; i++) {
        if (v[i] > lo) tmp[cnt++] = v[i];
    }
    qsort(tmp, (size_t)cnt, sizeof(double), cmp_desc);
    double cs = 0.0, theta = 0.0;
    for (int64_t i = 0; i < cnt; i++) {
        cs += tmp[i];
        double t = (cs - 1.0) / (double)(i + 1);
        if (tmp[i] > t) theta = t;
    }
    double s = 0.0;
    #pragma omp parallel for reduction(+:s) schedule(static) if(N >= 16807)
    for (int64_t i = 0; i < N; i++) {
        double val = v[i] - theta;
        out[i] = val > 0.0 ? val : 0.0;
        s += out[i];
    }
    if (s > 0.0) {
        double invs = 1.0 / s;
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) out[i] *= invs;
    }
}

/* Monotone-restarted pure Rader-7 FISTA on p^T (W_tot) p over Delta_N */
int fista_rader7(
    int d, const double *W_L, const double *W_M, double *p,
    int max_iter, double tol,
    double *out_fL, double *out_fM, double *out_kkt, int *out_iters
) {
    init_rader7();
    int64_t N = 1;
    for (int j = 0; j < d; j++) N *= 7;
    double L_lip = 1e-8;
    for (int64_t i = 0; i < N; i++) {
        double a = fabs(W_M[i]);
        if (2.0 * a > L_lip) L_lip = 2.0 * a;
    }
    double step = 0.95 / L_lip;

    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *pn = (double *)malloc((size_t)N * sizeof(double));
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)malloc((size_t)N * sizeof(double));
    double *re_p = (double *)malloc((size_t)N * sizeof(double));
    double *im_p = (double *)malloc((size_t)N * sizeof(double));
    double *gbuf = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    if (!y || !pn || !re || !im || !re_p || !im_p || !gbuf || !tmp) {
        free(y); free(pn); free(re); free(im); free(re_p); free(im_p); free(gbuf); free(tmp);
        return -1;
    }

    memcpy(y, p, (size_t)N * sizeof(double));
    memcpy(re_p, p, (size_t)N * sizeof(double));
    memset(im_p, 0, (size_t)N * sizeof(double));
    fft7nd(re_p, im_p, d, 0);
    double f_cur = 0.0, fL_cur = 0.0;
    for (int64_t i = 0; i < N; i++) {
        double pw = re_p[i] * re_p[i] + im_p[i] * im_p[i];
        f_cur += W_M[i] * pw;
        fL_cur += W_L[i] * pw;
    }
    memcpy(re, re_p, (size_t)N * sizeof(double));
    memcpy(im, im_p, (size_t)N * sizeof(double));
    double t_f = 1.0;
    int it = 0;

    for (it = 0; it < max_iter; it++) {
        /* grad at y -> stored in re */
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) {
            re[i] *= W_M[i];
            im[i] *= W_M[i];
        }
        fft7nd(re, im, d, 1);
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) gbuf[i] = y[i] - step * 2.0 * re[i];
        proj_simplex(gbuf, pn, tmp, N);

        memcpy(re, pn, (size_t)N * sizeof(double));
        memset(im, 0, (size_t)N * sizeof(double));
        fft7nd(re, im, d, 0);
        double f_new = 0.0, fL_new = 0.0;
        #pragma omp parallel for reduction(+:f_new,fL_new) schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) {
            double pw = re[i] * re[i] + im[i] * im[i];
            f_new += W_M[i] * pw;
            fL_new += W_L[i] * pw;
        }

        if (f_new > f_cur + 1e-15) {
            /* Monotone restart from p */
            #pragma omp parallel for schedule(static) if(N >= 16807)
            for (int64_t i = 0; i < N; i++) {
                re[i] = re_p[i] * W_M[i];
                im[i] = im_p[i] * W_M[i];
            }
            fft7nd(re, im, d, 1);
            #pragma omp parallel for schedule(static) if(N >= 16807)
            for (int64_t i = 0; i < N; i++) gbuf[i] = p[i] - step * 2.0 * re[i];
            proj_simplex(gbuf, pn, tmp, N);
            memcpy(re, pn, (size_t)N * sizeof(double));
            memset(im, 0, (size_t)N * sizeof(double));
            fft7nd(re, im, d, 0);
            double f_fb = 0.0, fL_fb = 0.0;
            #pragma omp parallel for reduction(+:f_fb,fL_fb) schedule(static) if(N >= 16807)
            for (int64_t i = 0; i < N; i++) {
                double pw = re[i] * re[i] + im[i] * im[i];
                f_fb += W_M[i] * pw;
                fL_fb += W_L[i] * pw;
            }
            if (f_fb <= f_cur) {
                double diff = 0.0;
                for (int64_t i = 0; i < N; i++) {
                    double df = fabs(pn[i] - p[i]);
                    if (df > diff) diff = df;
                }
                memcpy(p, pn, (size_t)N * sizeof(double));
                memcpy(y, pn, (size_t)N * sizeof(double));
                memcpy(re_p, re, (size_t)N * sizeof(double));
                memcpy(im_p, im, (size_t)N * sizeof(double));
                f_cur = f_fb; fL_cur = fL_fb; t_f = 1.0;
                if (diff < tol) { it++; break; }
            } else {
                break;
            }
        } else {
            double diff = 0.0;
            for (int64_t i = 0; i < N; i++) {
                double df = fabs(pn[i] - p[i]);
                if (df > diff) diff = df;
            }
            double t_new = 0.5 * (1.0 + sqrt(1.0 + 4.0 * t_f * t_f));
            double beta = (t_f - 1.0) / t_new;
            #pragma omp parallel for schedule(static) if(N >= 16807)
            for (int64_t i = 0; i < N; i++) {
                y[i] = pn[i] + beta * (pn[i] - p[i]);
                p[i] = pn[i];
            }
            memcpy(re_p, re, (size_t)N * sizeof(double));
            memcpy(im_p, im, (size_t)N * sizeof(double));
            f_cur = f_new; fL_cur = fL_new; t_f = t_new;
            memcpy(re, y, (size_t)N * sizeof(double));
            memset(im, 0, (size_t)N * sizeof(double));
            fft7nd(re, im, d, 0);
            if (diff < tol && it >= 25) { it++; break; }
        }
    }

    /* Exact KKT residual at final p */
    #pragma omp parallel for schedule(static) if(N >= 16807)
    for (int64_t i = 0; i < N; i++) {
        re[i] = re_p[i] * W_M[i];
        im[i] = im_p[i] * W_M[i];
    }
    fft7nd(re, im, d, 1);
    double pg = 0.0, gmin = 1e300;
    for (int64_t i = 0; i < N; i++) {
        double gi = 2.0 * re[i];
        pg += p[i] * gi;
        if (gi < gmin) gmin = gi;
    }
    *out_fL = fL_cur;
    *out_fM = f_cur;
    *out_kkt = pg - gmin;
    *out_iters = it;

    free(y); free(pn); free(re); free(im); free(re_p); free(im_p); free(gbuf); free(tmp);
    return 0;
}

/* Exact K1/K3 8-lane SWAR uint64 7-bit ring evaluator on sparse support */
static inline int swar_eval_pair(uint64_t w1, uint64_t w2, int n_lanes) {
    const uint64_t MASK7 = 0x7F7F7F7F7F7F7F7FULL;
    const uint64_t MASK1 = 0x0101010101010101ULL;
    const uint64_t MASK6 = 0x4040404040404040ULL;
    const uint64_t MASKH = 0x8080808080808080ULL;
    uint64_t l1 = ((w1 << 1) | ((w1 >> 6) & MASK1)) & MASK7;
    uint64_t r1 = ((w1 >> 1) | ((w1 << 6) & MASK6)) & MASK7;
    uint64_t closed = (w1 | l1 | r1) & w2;
    uint64_t eq = (w1 & w2);
    uint64_t nz_closed = ((closed + MASK7) | closed) & MASKH;
    int n_closed = __builtin_popcountll(nz_closed);
    if (n_closed != n_lanes) return -1;
    uint64_t nz_eq = ((eq + MASK7) | eq) & MASKH;
    return n_lanes - __builtin_popcountll(nz_eq); /* exact # adjacent coords */
}

void swar_eval_support(
    int ns, int nL, int nQ,
    const uint64_t *wL, const uint64_t *wQ, const double *vals,
    const double *lut_u1, const double *lut_beta,
    double scale_L, double scale_M,
    double *out_fL, double *out_fM, int64_t *out_n_cross
) {
    double sL = 0.0, sM = 0.0;
    int64_t nc = 0;
    #pragma omp parallel for reduction(+:sL,sM,nc) schedule(dynamic, 32) if(ns >= 256)
    for (int i = 0; i < ns; i++) {
        double vi = vals[i];
        sL += vi * vi;
        sM += vi * vi;
        for (int j = i + 1; j < ns; j++) {
            int aL = swar_eval_pair(wL[i], wL[j], nL);
            if (aL < 0) continue;
            int aQ = swar_eval_pair(wQ[i], wQ[j], nQ);
            if (aQ < 0) continue;
            double wt = 2.0 * vi * vals[j];
            sL += wt * lut_u1[aL + aQ];
            sM += wt * lut_u1[aL] * lut_beta[aQ];
            if (aQ > 0) nc++;
        }
    }
    *out_fL = sL * scale_L;
    *out_fM = sM * scale_M;
    *out_n_cross = nc;
}
"""


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.MatMult):
            bad.append(f"MatMult@{node.lineno}")
        elif isinstance(node, ast.Attribute) and node.attr in forbid:
            bad.append(f".{node.attr}@{node.lineno}")
    src_low = C_SRC.lower()
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in src_low:
            bad.append(f"C_SRC:{tok}")
    assert not bad, f"ZERO-MATMUL GATE FAILED: {bad}"


def pack_swar7(pts: np.ndarray, nL: int, nQ: int) -> tuple[np.ndarray, np.ndarray]:
    ns = len(pts)
    wL = np.zeros(ns, dtype=np.uint64)
    wQ = np.zeros(ns, dtype=np.uint64)
    for j in range(nL):
        wL |= (np.uint64(1) << pts[:, j].astype(np.uint64)) << np.uint64(8 * j)
    for j in range(nQ):
        wQ |= (np.uint64(1) << pts[:, nL + j].astype(np.uint64)) << np.uint64(8 * j)
    return wL, wQ


def parse_lean_trie(text: str, name: str, dim: int) -> np.ndarray:
    m = re.search(rf"def {name}\s*:\s*Trie7\s+{dim}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {name}"
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = 0
    def rd():
        nonlocal pos
        t = toks[pos]; pos += 1
        if t == "(":
            v = rd(); assert toks[pos] == ")"; pos += 1; return v
        if t == ".empty": return None
        if t == ".leaf": return "L"
        if t == ".node": return [rd() for _ in range(7)]
        raise ValueError(t)
    pts = []
    def walk(node, pre):
        if node is None: return
        if node == "L": pts.append(pre); return
        for i, ch in enumerate(node):
            walk(ch, pre + (i,))
    walk(rd(), ())
    return np.array(pts, dtype=np.uint8)


def load_lean_sets() -> dict[int, np.ndarray]:
    sets: dict[int, np.ndarray] = {}
    sets[1] = np.array([[0], [2], [4]], dtype=np.uint8)
    sets[2] = np.array([(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.uint8)
    sp = (REPO / "ShannonC7/SmallPowers.lean").read_text()
    sets[3] = parse_lean_trie(sp, "c7Pow3Trie", 3)
    sets[4] = parse_lean_trie(sp, "c7Pow4Trie", 4)
    p5 = [np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
          for i in range(7) for sl in [parse_lean_trie(sp, f"ps367Slice{i}", 4)]]
    sets[5] = np.vstack(p5)
    p6txt = (REPO / "ShannonC7/Pow6Lower.lean").read_text()
    p6 = [np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
          for i in range(7) for sl in [parse_lean_trie(p6txt, f"d6_1109_Slice{i}", 5)]]
    sets[6] = np.vstack(p6)
    return sets


def build_W_scalar(d: int, k: int, beta: float) -> tuple[np.ndarray, np.ndarray]:
    lL = [1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi * j / 7.0) for j in range(7)]
    lL[3] = lL[4] = 0.0
    lQ = [1.0 + 2.0 * beta * math.cos(2.0 * math.pi * j / 7.0) for j in range(7)]
    wL = np.array([1.0], dtype=np.float64)
    wM = np.array([1.0], dtype=np.float64)
    for j in range(d):
        fL = np.array(lL, dtype=np.float64)
        fQ = np.array(lQ if j >= d - k else lL, dtype=np.float64)
        wL = (wL[:, None] * fL[None, :]).ravel()
        wM = (wM[:, None] * fQ[None, :]).ravel()
    sc = (VT_C7 / 7.0) ** d
    return np.ascontiguousarray(wL * sc), np.ascontiguousarray(wM * sc)


def idx_to_pts(idxs: np.ndarray, d: int) -> np.ndarray:
    pts = np.empty((len(idxs), d), dtype=np.uint8)
    rem = idxs.astype(np.int64).copy()
    for j in range(d - 1, -1, -1):
        pts[:, j] = (rem % 7).astype(np.uint8)
        rem //= 7
    return pts


def pts_to_idx(pts: np.ndarray) -> np.ndarray:
    idx = np.zeros(len(pts), dtype=np.int64)
    for j in range(pts.shape[1]):
        idx = idx * 7 + pts[:, j].astype(np.int64)
    return idx


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m38a_rader7.c"
    so_path = HERE / "m38a_rader7.so"
    c_path.write_text(C_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.fft7nd.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_int]
    lib.fista_rader7.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
    ]
    lib.swar_eval_support.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int64),
    ]

    # 1. Self-test Rader-7 vs brute-force 2D DFT (< 1e-13)
    rng = np.random.default_rng(3801)
    xr = rng.random(49).astype(np.float64)
    xi = np.zeros(49, dtype=np.float64)
    xr_c = xr.copy(); xi_c = xi.copy()
    lib.fft7nd(xr_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), xi_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 2, 0)
    max_dft_err = 0.0
    for f0 in range(7):
        for f1 in range(7):
            sr = 0.0; si = 0.0
            for x0 in range(7):
                for x1 in range(7):
                    ang = -2.0 * math.pi * (f0 * x0 + f1 * x1) / 7.0
                    sr += xr[x0 * 7 + x1] * math.cos(ang)
                    si += xr[x0 * 7 + x1] * math.sin(ang)
            max_dft_err = max(max_dft_err, abs(xr_c[f0 * 7 + f1] - sr), abs(xi_c[f0 * 7 + f1] - si))
    assert max_dft_err < 1e-12, f"Rader-7 err={max_dft_err}"
    # Round-trip inv check
    lib.fft7nd(xr_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), xi_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 2, 1)
    rt_err = float(np.max(np.abs(xr_c - xr)))
    assert rt_err < 1e-13, f"Rader-7 rt err={rt_err}"
    print(f"[Self-test Rader-7 2D] max_dft_err={max_dft_err:.2e}, rt_err={rt_err:.2e}", flush=True)

    # 2. Calibration Compass: C_5^4 keyed-flat (scalar zero-matmul!)
    c5_kf = [(a, (2 * a) % 5, (b + a * a) % 5, (2 * b) % 5) for a in range(5) for b in range(5)]
    c5_kf_err = 0.0
    for k_c5 in range(5):
        s_tot = 0.0
        for p1 in c5_kf:
            for p2 in c5_kf:
                ok = True; aL = 0; aQ = 0
                for j in range(4):
                    dd = min((p1[j] - p2[j]) % 5, (p2[j] - p1[j]) % 5)
                    if dd > 1:
                        ok = False; break
                    if dd == 1:
                        if j < 4 - k_c5: aL += 1
                        else: aQ += 1
                if ok:
                    s_tot += (U1_C5 ** aL) * (1.0 ** aQ)
        val = ((VT_C5 ** 4) / (25.0 * 25.0)) * s_tot
        c5_kf_err = max(c5_kf_err, abs(val - 1.0))
    assert c5_kf_err < 1e-12, f"C_5^4 KF err={c5_kf_err}"
    print(f"[Calibration C_5^4 KF] max_err={c5_kf_err:.2e}", flush=True)

    # 3. K1 SWAR self-test on C_7^2 (49/49) + random d=7 (2000/2000)
    lut_u1 = np.array([U1_C7 ** j for j in range(9)], dtype=np.float64)
    def swar_check(d: int, n_trials: int) -> None:
        pts_a = rng.integers(0, 7, size=(n_trials, d), dtype=np.uint8)
        pts_b = rng.integers(0, 7, size=(n_trials, d), dtype=np.uint8)
        wa, _ = pack_swar7(pts_a, d, 0)
        wb, _ = pack_swar7(pts_b, d, 0)
        M7 = np.uint64(0x7F7F7F7F7F7F7F7F)
        M1 = np.uint64(0x0101010101010101)
        M6 = np.uint64(0x4040404040404040)
        MH = np.uint64(0x8080808080808080)
        for i in range(n_trials):
            w1 = int(wa[i]); w2 = int(wb[i])
            l1 = ((w1 << 1) | ((w1 >> 6) & int(M1))) & int(M7)
            r1 = ((w1 >> 1) | ((w1 << 6) & int(M6))) & int(M7)
            cl = (w1 | l1 | r1) & w2
            nc = (((cl + int(M7)) | cl) & int(MH)).bit_count()
            ref = all(min((int(pts_a[i, j]) - int(pts_b[i, j])) % 7, (int(pts_b[i, j]) - int(pts_a[i, j])) % 7) <= 1 for j in range(d))
            assert (nc == d) == ref
    swar_check(2, 200); swar_check(6, 2000); swar_check(7, 2000)
    print("[Self-test K1 SWAR] d=2 (200), d=6 (2000), d=7 (2000) EXACT", flush=True)

    lean = load_lean_sets()
    # Best-known (d, k) probabilities per beta for Fekete product seeding!
    # Also include k = 0 (Unif(Z_7^d) has exact Psi_{d,0} = vt_7^d!).
    def run_beta(beta: float) -> list[dict]:
        lut_beta = np.array([beta ** j for j in range(9)], dtype=np.float64)
        best_p: dict[tuple[int, int], np.ndarray] = {}
        best_psi: dict[tuple[int, int], float] = {}
        for d0 in range(1, 7):
            p_unif = np.full(7 ** d0, 1.0 / (7 ** d0), dtype=np.float64)
            best_p[(d0, 0)] = p_unif
            best_psi[(d0, 0)] = VT_C7 ** d0
        # Also (1, 1): Unif(I_1) = {0,2,4}
        p11 = np.zeros(7, dtype=np.float64); p11[[0, 2, 4]] = 1.0 / 3.0
        best_p[(1, 1)] = p11; best_psi[(1, 1)] = 3.0

        # Canonical P_4 seed for (1,1)? On Z_7, P_4 = {0,1,2,3}: p = [1, 1, ..., 1]? Use exact u_1-face P_4 weights!
        _den = 1.0 + U1_C7 - U1_C7 * U1_C7
        p_p4 = np.array([1.0, 0.0, 1.0 / _den, (1.0 - U1_C7) / _den, (1.0 - U1_C7) / _den, 1.0 / _den, 0.0], dtype=np.float64) / VT_C7

        results = []
        pairs = [(d, k) for d in range(2, 7) for k in range(1, d + 1)] + [(7, 1), (7, 2), (7, 3)]
        for (d, k) in pairs:
            N = 7 ** d
            wL, wM = build_W_scalar(d, k, beta)
            seeds: list[tuple[str, np.ndarray]] = []
            # 1. Exact Unif(Z_7^{d-k}) x Unif(I_k) (Thm T2-M2!)
            if k in lean:
                p_ik = np.zeros(7 ** k, dtype=np.float64)
                p_ik[pts_to_idx(lean[k])] = 1.0 / len(lean[k])
                p_u = np.full(7 ** (d - k), 1.0 / (7 ** (d - k)), dtype=np.float64)
                seeds.append(("unif_x_Ik", (p_u[:, None] * p_ik[None, :]).ravel()))
            # 2. ALL Fekete products (d1, k1) x (d2, k2) = (d, k)
            for d1 in range(1, d):
                d2 = d - d1
                for k1 in range(0, min(k, d1) + 1):
                    k2 = k - k1
                    if 0 <= k2 <= d2 and (d1, k1) in best_p and (d2, k2) in best_p:
                        # Place L coords first, Q coords last by outer product permutation
                        p1 = best_p[(d1, k1)].reshape((7,) * d1)
                        p2 = best_p[(d2, k2)].reshape((7,) * d2)
                        P_full = (p1.ravel()[:, None] * p2.ravel()[None, :]).reshape(p1.shape + p2.shape)  # axes: L1(d1-k1), Q1(k1), L2(d2-k2), Q2(k2)
                        perm = list(range(0, d1 - k1)) + list(range(d1, d1 + d2 - k2)) + list(range(d1 - k1, d1)) + list(range(d1 + d2 - k2, d))
                        pv = np.transpose(P_full, perm).ravel().copy()
                        seeds.append((f"fek_{d1}_{k1}x{d2}_{k2}", pv))
            # 3. Lean I_d (if available) + P_4-fiber seed
            if d in lean:
                pid = np.zeros(N, dtype=np.float64)
                pid[pts_to_idx(lean[d])] = 1.0 / len(lean[d])
                seeds.append((f"lean_I{len(lean[d])}", pid))
            if k == 1 and d <= 6:
                p_u = np.full(7 ** (d - 1), 1.0 / (7 ** (d - 1)), dtype=np.float64)
                seeds.append(("unif_x_p4", (p_u[:, None] * p_p4[None, :]).ravel()))
            # 4. Sparse/noisy perturbations of top seeds & random starts
            n_rand = 12 if d <= 5 else (6 if d == 6 else 2)
            for r in range(n_rand):
                pv = rng.exponential(1.0, size=N).astype(np.float64)
                if r % 2 == 0 and d >= 4:
                    keep = rng.random(N) < min(1.0, 2000.0 / N)
                    if np.any(keep):
                        pv *= keep
                pv /= float(np.sum(pv))
                seeds.append((f"rand_{r}", pv))
            # Deduplicate seeds slightly when too many Fekete products at d=6,7 (keep top 16 by initial fM!)
            scored = []
            for sname, pv in seeds:
                if sname.startswith("fek_") or sname == "unif_x_Ik":
                    scored.append((0.0, sname, pv))
                else:
                    scored.append((1.0, sname, pv))
            # For d==7 keep lean/unif/top Fekete + 2 rand (cap runtime cleanly)
            if d == 7:
                keep_names = {"unif_x_Ik", "rand_0", "rand_1"}
                fek_s = [(sn, pv) for _, sn, pv in scored if sn.startswith("fek_")]
                fek_s.sort(key=lambda x: -best_psi[(int(x[0].split("_")[1]), int(x[0].split("_")[2].split("x")[0]))] * best_psi[(int(x[0].split("x")[1].split("_")[0]), int(x[0].split("x")[1].split("_")[1]))])
                run_list = [(sn, pv) for _, sn, pv in scored if sn in keep_names] + fek_s[:6]
            else:
                run_list = [(sn, pv) for _, sn, pv in scored]

            max_it = 1200 if d <= 5 else (450 if d == 6 else 180)
            best_rec = None
            best_vec = None
            for sname, pv in run_list:
                p_opt = np.ascontiguousarray(pv, dtype=np.float64)
                out_fL = ctypes.c_double(0.0); out_fM = ctypes.c_double(0.0)
                out_kkt = ctypes.c_double(0.0); out_it = ctypes.c_int(0)
                rc = lib.fista_rader7(
                    d,
                    wL.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    wM.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    p_opt.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    max_it, 1e-11 if d <= 5 else 1e-9,
                    ctypes.byref(out_fL), ctypes.byref(out_fM), ctypes.byref(out_kkt), ctypes.byref(out_it),
                )
                assert rc == 0
                fM = out_fM.value
                psi = (VT_C7 ** d) / max(fM, 1e-30)
                if best_rec is None or psi > best_rec["psi"]:
                    best_rec = {
                        "d": d, "k": k, "beta": beta, "theta": k / float(d),
                        "psi": psi, "fL": out_fL.value, "fM": fM,
                        "E_dk": fM - out_fL.value,
                        "log_psi_rt": math.log(psi) / d,
                        "log_tot_rt": LN_VT7 - math.log(psi) / d,
                        "log_del_rt": math.log(max(out_fL.value, 1e-30)) / d,
                        "kkt": out_kkt.value, "iters": out_it.value,
                        "best_seed": sname,
                        "n_supp": int(np.sum(p_opt > 1e-9)),
                    }
                    best_vec = p_opt
            # Independent K1/K3 SWAR exact verification on best support (if n_supp <= 12,000!)
            supp_idx = np.where(best_vec > 1e-9)[0]
            if len(supp_idx) <= 12000:
                pts_s = idx_to_pts(supp_idx, d)
                vals_s = best_vec[supp_idx].astype(np.float64)
                vals_s /= float(np.sum(vals_s))
                wL_s, wQ_s = pack_swar7(pts_s, d - k, k)
                s_fL = ctypes.c_double(0.0); s_fM = ctypes.c_double(0.0); s_nc = ctypes.c_int64(0)
                lib.swar_eval_support(
                    len(supp_idx), d - k, k,
                    wL_s.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
                    wQ_s.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
                    vals_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    lut_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    lut_beta.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    VT_C7 ** d, VT_C7 ** d,
                    ctypes.byref(s_fL), ctypes.byref(s_fM), ctypes.byref(s_nc),
                )
                best_rec["swar_fM"] = s_fM.value
                best_rec["swar_psi"] = (VT_C7 ** d) / max(s_fM.value, 1e-30)
                best_rec["swar_n_cross"] = int(s_nc.value)
                best_rec["swar_err"] = abs(s_fM.value - best_rec["fM"])
            else:
                best_rec["swar_n_cross"] = -1
            # Check Unif(Z_7^{d-k}) x I_k baseline ratio
            if k in lean:
                best_rec["ratio_vs_unif_Ik"] = best_rec["psi"] / (len(lean[k]) * (VT_C7 ** (d - k)))
            best_p[(d, k)] = best_vec
            best_psi[(d, k)] = best_rec["psi"]
            results.append(best_rec)
            print(f"  [b={beta:5.1f} ({d},{k})] Psi={best_rec['psi']:.4f} log_tot_rt={best_rec['log_tot_rt']:.6f} E={best_rec['E_dk']:.2e} n_cross={best_rec['swar_n_cross']} supp={best_rec['n_supp']} seed={best_rec['best_seed']}", flush=True)
        # Verify Fekete consistency across all pairs!
        max_fek_viol = 0.0
        for r in results:
            d, k = r["d"], r["k"]
            for d1 in range(1, d):
                d2 = d - d1
                for k1 in range(0, min(k, d1) + 1):
                    k2 = k - k1
                    if (d1, k1) in best_psi and (d2, k2) in best_psi:
                        prod = best_psi[(d1, k1)] * best_psi[(d2, k2)]
                        if prod > r["psi"] + 1e-3:
                            max_fek_viol = max(max_fek_viol, prod - r["psi"])
        print(f"  [Fekete check b={beta}] max_viol={max_fek_viol:.2e}", flush=True)
        return results

    res_b1 = run_beta(1.0)
    res_b100 = run_beta(100.0)
    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "VT_C7": VT_C7, "LN_VT7": LN_VT7,
        "rader7_dft_err": max_dft_err, "rader7_rt_err": rt_err,
        "c5_4_kf_err": c5_kf_err,
        "beta_1": res_b1,
        "beta_100": res_b100,
    }
    (HERE / "move38a_trackm_dualbeta_swar_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 38A complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
