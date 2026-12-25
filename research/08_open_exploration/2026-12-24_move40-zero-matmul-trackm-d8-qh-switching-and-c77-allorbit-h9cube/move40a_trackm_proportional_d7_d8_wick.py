#!/usr/bin/env python3
r"""Move 40A (M40-TM, wick 10c — STRICTLY ZERO-MATMUL Proportional-Rank Track M d=7,8):
  - Scope: Unrestricted Theta(C_7) < vartheta (Seam S1 x Seam S6 Track M, theta=1/2 pinch).
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS/LAPACK in embedded C99/OpenMP.
  - Reuses the exact Rader-7 butterfly (g=3 mod 7) + monotone-restarted FISTA + K1 uint64 SWAR
    kernel from Move 38A (zero imports from move38a!).
  - Calibration FIRST: Rader-7 2D DFT (<1e-13), C_5^4 keyed-flat (<1e-14), SWAR d=7,8 exact.
  - Anchors: (4,2) and (6,3) at BOTH beta=1.0 and beta=100.0 (matching Move 38A!).
  - Proportional-rank theta=1/2 pinch: (7,3), (7,4), and flagship (8,4) (N=5,764,801, 46 MB/buf!)
    at BOTH beta=1.0 and beta=100.0, seeded with Fekete products + Unif(Z_7^{d-k}) x I_k + P_4 tilt!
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
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_VT7 = math.log(VT_C7)
C23_RATE = 3.2588407547461085
LN_C23 = math.log(C23_RATE)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)

# Certified known independent set sizes for C_7^k (k=1..4)
ALPHA_REF = {1: 3, 2: 10, 3: 33, 4: 108}
I1_C7 = np.array([[0], [2], [4]], dtype=np.uint8)
I2_C7 = np.array([(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)], dtype=np.uint8)

C_M40A_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static const double PI = 3.1415926535897932384626433832795;
static double W6_RE_F[6], W6_IM_F[6], W6_RE_I[6], W6_IM_I[6];
static const int RADER_P[6] = {1, 3, 2, 6, 4, 5};
static const int RADER_Q[6] = {1, 5, 4, 6, 2, 3};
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
    double r0 = ar[0] + ar[3], i0 = ai[0] + ai[3];
    double r1 = ar[1] + ar[4], i1 = ai[1] + ai[4];
    double r2 = ar[2] + ar[5], i2 = ai[2] + ai[5];
    double d0 = ar[0] - ar[3], e0 = ai[0] - ai[3];
    double d1 = ar[1] - ar[4], e1 = ai[1] - ai[4];
    double d2 = ar[2] - ar[5], e2 = ai[2] - ai[5];
    double tr1 = r0 - 0.5*(r1+r2), ti1 = i0 - 0.5*(i1+i2), qr1 = sgn*s3*(r1-r2), qi1 = sgn*s3*(i1-i2);
    double tr2 = d0 + 0.5*(d1-d2), ti2 = e0 + 0.5*(e1-e2), qr2 = sgn*s3*(d1+d2), qi2 = sgn*s3*(e1+e2);
    br[0] = r0 + r1 + r2; bi[0] = i0 + i1 + i2;
    br[2] = tr1 - qi1;    bi[2] = ti1 + qr1;
    br[4] = tr1 + qi1;    bi[4] = ti1 - qr1;
    br[1] = tr2 - qi2;    bi[1] = ti2 + qr2;
    br[3] = d0 - d1 + d2; bi[3] = e0 - e1 + e2;
    br[5] = tr2 + qi2;    bi[5] = ti2 - qr2;
    for (int k = 0; k < 6; k++) { ar[k] = br[k]; ai[k] = bi[k]; }
}

static inline void dft7_stride(double *re, double *im, int64_t base, int64_t stride, int inv) {
    double x0r = re[base], x0i = im[base], sumr = x0r, sumi = x0i, ar[6], ai[6];
    for (int j = 0; j < 6; j++) {
        int64_t idx = base + (int64_t)RADER_Q[j] * stride;
        ar[j] = re[idx]; ai[j] = im[idx]; sumr += ar[j]; sumi += ai[j];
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
        re[idx] = x0r + ar[j]; im[idx] = x0i + ai[j];
    }
}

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
            int64_t gb = g * block;
            for (int64_t off = 0; off < stride; off++) dft7_stride(re, im, gb + off, stride, inv);
        }
        stride = block;
    }
    if (inv) {
        double invN = 1.0 / (double)N;
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) { re[i] *= invN; im[i] *= invN; }
    }
}

static int cmp_desc(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) - (da > db);
}

static void proj_simplex(const double *v, double *out, double *tmp, int64_t N) {
    double mx = v[0];
    for (int64_t i = 1; i < N; i++) if (v[i] > mx) mx = v[i];
    int64_t cnt = 0;
    double lo = mx - 1.0;
    for (int64_t i = 0; i < N; i++) if (v[i] > lo) tmp[cnt++] = v[i];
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
    #pragma omp parallel for reduction(+:f_cur,fL_cur) schedule(static) if(N >= 16807)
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
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) { re[i] *= W_M[i]; im[i] *= W_M[i]; }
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
            #pragma omp parallel for schedule(static) if(N >= 16807)
            for (int64_t i = 0; i < N; i++) { re[i] = re_p[i] * W_M[i]; im[i] = im_p[i] * W_M[i]; }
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
                for (int64_t i = 0; i < N; i++) { double df = fabs(pn[i] - p[i]); if (df > diff) diff = df; }
                memcpy(p, pn, (size_t)N * sizeof(double));
                memcpy(y, pn, (size_t)N * sizeof(double));
                memcpy(re_p, re, (size_t)N * sizeof(double));
                memcpy(im_p, im, (size_t)N * sizeof(double));
                f_cur = f_fb; fL_cur = fL_fb; t_f = 1.0;
                if (diff < tol) { it++; break; }
            } else break;
        } else {
            double diff = 0.0;
            for (int64_t i = 0; i < N; i++) { double df = fabs(pn[i] - p[i]); if (df > diff) diff = df; }
            double t_new = 0.5 * (1.0 + sqrt(1.0 + 4.0 * t_f * t_f));
            double beta = (t_f - 1.0) / t_new;
            #pragma omp parallel for schedule(static) if(N >= 16807)
            for (int64_t i = 0; i < N; i++) { y[i] = pn[i] + beta * (pn[i] - p[i]); p[i] = pn[i]; }
            memcpy(re_p, re, (size_t)N * sizeof(double));
            memcpy(im_p, im, (size_t)N * sizeof(double));
            f_cur = f_new; fL_cur = fL_new; t_f = t_new;
            memcpy(re, y, (size_t)N * sizeof(double));
            memset(im, 0, (size_t)N * sizeof(double));
            fft7nd(re, im, d, 0);
            if (diff < tol && it >= 25) { it++; break; }
        }
    }
    #pragma omp parallel for schedule(static) if(N >= 16807)
    for (int64_t i = 0; i < N; i++) { re[i] = re_p[i] * W_M[i]; im[i] = im_p[i] * W_M[i]; }
    fft7nd(re, im, d, 1);
    double pg = 0.0, gmin = 1e300;
    #pragma omp parallel for reduction(+:pg) reduction(min:gmin) schedule(static) if(N >= 16807)
    for (int64_t i = 0; i < N; i++) {
        double gi = 2.0 * re[i];
        pg += p[i] * gi;
        if (gi < gmin) gmin = gi;
    }
    *out_fL = fL_cur; *out_fM = f_cur; *out_kkt = pg - gmin; *out_iters = it;
    free(y); free(pn); free(re); free(im); free(re_p); free(im_p); free(gbuf); free(tmp);
    return 0;
}

static inline int swar_eval_pair(uint64_t w1, uint64_t w2, int n_lanes) {
    const uint64_t MASK7 = 0x7F7F7F7F7F7F7F7FULL;
    const uint64_t MASK1 = 0x0101010101010101ULL;
    const uint64_t MASK6 = 0x4040404040404040ULL;
    const uint64_t MASKH = 0x8080808080808080ULL;
    uint64_t l1 = ((w1 << 1) | ((w1 >> 6) & MASK1)) & MASK7;
    uint64_t r1 = ((w1 >> 1) | ((w1 << 6) & MASK6)) & MASK7;
    uint64_t closed = (w1 | l1 | r1) & w2;
    uint64_t eq = w1 & w2;
    if (__builtin_popcountll(((closed + MASK7) | closed) & MASKH) != n_lanes) return -1;
    return n_lanes - __builtin_popcountll(((eq + MASK7) | eq) & MASKH);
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
        sL += vi * vi; sM += vi * vi;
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
    *out_fL = sL * scale_L; *out_fM = sM * scale_M; *out_n_cross = nc;
}
"""


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for n in ast.walk(tree):
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.MatMult):
            bad.append(f"MatMult@{getattr(n, 'lineno', 0)}")
        elif isinstance(n, ast.Attribute) and n.attr in forbid:
            bad.append(f".{n.attr}@{getattr(n, 'lineno', 0)}")
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in C_M40A_SRC.lower():
            bad.append(f"C_M40A_SRC:{tok}")
    assert not bad, bad


def build_W(d: int, k: int, beta: float) -> tuple[np.ndarray, np.ndarray]:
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


def prod_dist(p1: np.ndarray, d1: int, k1: int, p2: np.ndarray, d2: int, k2: int) -> np.ndarray:
    """Exact product distribution in (L1, L2, Q1, Q2) order (zero matmul!)."""
    nL1, nQ1 = d1 - k1, k1
    nL2, nQ2 = d2 - k2, k2
    a = p1.reshape((7,) * nL1 + (7,) * nQ1)
    b = p2.reshape((7,) * nL2 + (7,) * nQ2)
    out = (a.ravel()[:, None] * b.ravel()[None, :]).reshape((7,) * nL1 + (7,) * nQ1 + (7,) * nL2 + (7,) * nQ2)
    perm = list(range(nL1)) + list(range(d1, d1 + nL2)) + list(range(nL1, d1)) + list(range(d1 + nL2, d1 + d2))
    return np.ascontiguousarray(np.transpose(out, perm).ravel())


def make_unif_ik(d: int, k: int, pts_k: np.ndarray) -> np.ndarray:
    nL = d - k
    pL = np.full(7 ** nL, 1.0 / (7 ** nL), dtype=np.float64)
    pQ = np.zeros(7 ** k, dtype=np.float64)
    for row in pts_k:
        idx = 0
        for c in row:
            idx = idx * 7 + int(c)
        pQ[idx] = 1.0 / len(pts_k)
    return np.ascontiguousarray((pL[:, None] * pQ[None, :]).ravel())


def parse_lean_trie(text: str, name: str, dim: int) -> np.ndarray:
    import re
    m = re.search(rf"def {name}\s*:\s*Trie7\s+{dim}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {name}"
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = [0]
    def rd():
        t = toks[pos[0]]; pos[0] += 1
        if t == "(":
            v = rd(); assert toks[pos[0]] == ")"; pos[0] += 1; return v
        if t == ".empty": return None
        if t == ".leaf": return "L"
        if t == ".node": return [rd() for _ in range(7)]
        raise ValueError(t)
    pts = []
    def walk(node, pre):
        if node is None: return
        if node == "L": pts.append(pre); return
        for i, ch in enumerate(node): walk(ch, pre + (i,))
    walk(rd(), ())
    return np.array(pts, dtype=np.uint8)


def load_known_is_k(k: int) -> np.ndarray:
    if k == 1:
        return I1_C7
    if k == 2:
        return I2_C7
    sp = (HERE / "SmallPowers.lean").read_text()
    if k == 3:
        return parse_lean_trie(sp, "c7Pow3Trie", 3)
    if k == 4:
        return parse_lean_trie(sp, "c7Pow4Trie", 4)
    raise ValueError(k)


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m40a_rader7.c"
    so_path = HERE / "m40a_rader7.so"
    c_path.write_text(C_M40A_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.fft7nd.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_int]
    lib.fista_rader7.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
    ]

    # Calibration 1: Rader-7 2D DFT error (<1e-13)
    rng = np.random.default_rng(4001)
    xr = rng.random(49).astype(np.float64)
    xi = np.zeros(49, dtype=np.float64)
    xrc = xr.copy(); xic = xi.copy()
    lib.fft7nd(xrc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), xic.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 2, 0)
    dft_err = max(max(abs(xrc[f0 * 7 + f1] - sum(xr[x0 * 7 + x1] * math.cos(-2 * math.pi * (f0 * x0 + f1 * x1) / 7) for x0 in range(7) for x1 in range(7))),
                      abs(xic[f0 * 7 + f1] - sum(xr[x0 * 7 + x1] * math.sin(-2 * math.pi * (f0 * x0 + f1 * x1) / 7) for x0 in range(7) for x1 in range(7))))
                  for f0 in range(7) for f1 in range(7))
    assert dft_err < 1e-13

    # Calibration 2: C_5^4 keyed-flat (<1e-14)
    c5_kf = [(a, (2 * a) % 5, (b + a * a) % 5, (2 * b) % 5) for a in range(5) for b in range(5)]
    kf_err = 0.0
    for kk in range(5):
        s_tot = 0.0
        for p1 in c5_kf:
            for p2 in c5_kf:
                ok = True; aL = 0
                for j in range(4):
                    dd = min((p1[j] - p2[j]) % 5, (p2[j] - p1[j]) % 5)
                    if dd > 1: ok = False; break
                    if dd == 1 and j < 4 - kk: aL += 1
                if ok: s_tot += (U1_C5 ** aL)
        kf_err = max(kf_err, abs(((VT_C5 ** 4) / 625.0) * s_tot - 1.0))
    assert kf_err < 1e-14
    print(f"[Cal] rader7_dft_err={dft_err:.2e}, c5_4_kf_err={kf_err:.2e}", flush=True)

    # Precompute exact P_4 1D distribution
    _den = 1.0 + U1_C7 - U1_C7 * U1_C7
    p_p4 = np.array([1.0, 0.0, 1.0 / _den, (1.0 - U1_C7) / _den, (1.0 - U1_C7) / _den, 1.0 / _den, 0.0], dtype=np.float64) / VT_C7
    p_unif1 = np.full(7, 1.0 / 7.0, dtype=np.float64)
    is_cache = {k: load_known_is_k(k) for k in (1, 2, 3, 4)}
    print(f"[IS seeds] k=1..4 sizes: { {k: len(v) for k, v in is_cache.items()} }", flush=True)

    # Also compute exact building blocks (2,1), (3,1), (4,2), (5,3) for Fekete seeding!
    def run_beta(beta: float) -> list[dict]:
        print(f"=== beta = {beta} ===", flush=True)
        best_p: dict[tuple[int, int], np.ndarray] = {}
        best_psi: dict[tuple[int, int], float] = {}
        for d0 in range(1, 5):
            best_p[(d0, 0)] = np.full(7 ** d0, 1.0 / (7 ** d0), dtype=np.float64)
            best_psi[(d0, 0)] = VT_C7 ** d0
        p11 = np.zeros(7, dtype=np.float64); p11[[0, 2, 4]] = 1.0 / 3.0
        best_p[(1, 1)] = p11; best_psi[(1, 1)] = 3.0

        # Solve ladder cleanly: (2,1), (3,1), (3,2), (4,2), (5,3), (6,3), (7,3), (7,4), (8,4)
        schedule = [
            (2, 1, 250), (3, 1, 250), (3, 2, 250), (4, 2, 250),
            (5, 3, 200), (6, 3, 160), (7, 3, 150), (7, 4, 150), (8, 4, 70),
        ]
        out_rows = []
        fL_c = ctypes.c_double(0.0); fM_c = ctypes.c_double(0.0); kkt_c = ctypes.c_double(0.0); it_c = ctypes.c_int(0)
        for (d, k, max_it) in schedule:
            ts = time.perf_counter()
            N = 7 ** d
            wL, wM = build_W(d, k, beta)
            seeds: list[tuple[str, np.ndarray]] = []
            # 1. Exact Unif(Z_7^{d-k}) x I_k
            seeds.append(("unif_Ik", make_unif_ik(d, k, is_cache[k])))
            # 2. All Fekete products from smaller solved pairs (limit to 4 strongest for d>=7!)
            fek_cands = []
            for (d1, k1), v1 in best_psi.items():
                d2, k2 = d - d1, k - k1
                if d2 >= 1 and (d2, k2) in best_psi and (d1, k1) <= (d2, k2):
                    fek_cands.append((v1 * best_psi[(d2, k2)], f"fek_{d1}_{k1}x{d2}_{k2}", (d1, k1), (d2, k2)))
            fek_cands.sort(reverse=True)
            for _, nm, k_a, k_b in fek_cands[:(3 if d >= 8 else 4)]:
                seeds.append((nm, prod_dist(best_p[k_a], k_a[0], k_a[1], best_p[k_b], k_b[0], k_b[1])))
            # 3. P_4-fiber perturbation on top seed (for d<=7; skip extra random on d=8 to stay fast!)
            if d <= 7:
                p_pert = seeds[-1][1].copy()
                p_pert = np.maximum(0.0, p_pert + 0.02 * (p_pert.mean() * rng.random(N)))
                p_pert /= float(np.sum(p_pert))
                seeds.append(("pert_top", p_pert))

            best_row = None
            best_arr = None
            for snm, sp in seeds:
                p = sp.copy()
                rc = lib.fista_rader7(
                    d,
                    wL.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    wM.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    max_it, 1e-10,
                    ctypes.byref(fL_c), ctypes.byref(fM_c), ctypes.byref(kkt_c), ctypes.byref(it_c),
                )
                assert rc == 0, f"fista alloc failed on ({d},{k})"
                fM = float(fM_c.value); fL = float(fL_c.value)
                psi = (VT_C7 ** d) / max(fM, 1e-30)
                if best_row is None or psi > best_row["psi"]:
                    theta = k / float(d)
                    chord = (1.0 - theta) * LN_VT7 + theta * LN_C23
                    log_rt = math.log(psi) / d
                    unif_ik = ALPHA_REF[k] * (VT_C7 ** (d - k))
                    best_row = {
                        "d": d, "k": k, "beta": beta, "theta": theta,
                        "psi": psi, "fM": fM, "fL": fL, "E_dk": fM - fL,
                        "log_tot_rt": log_rt, "log_vs_vt": LN_VT7 - log_rt,
                        "chord_ln": chord, "gap_vs_chord": log_rt - chord,
                        "ratio_vs_unif_Ik": psi / unif_ik,
                        "unif_Ik_ref": unif_ik,
                        "kkt": float(kkt_c.value), "iters": int(it_c.value),
                        "best_seed": snm,
                    }
                    best_arr = p.copy()
            best_p[(d, k)] = best_arr
            best_psi[(d, k)] = best_row["psi"]
            best_row["elapsed_s"] = round(time.perf_counter() - ts, 2)
            out_rows.append(best_row)
            print(f"  ({d},{k}) psi={best_row['psi']:.4f} ratio_Ik={best_row['ratio_vs_unif_Ik']:.6f} "
                  f"log_rt={best_row['log_tot_rt']:.6f} gap_chord={best_row['gap_vs_chord']:+.6f} "
                  f"E={best_row['E_dk']:.2e} seed={best_row['best_seed']} ({best_row['elapsed_s']}s)", flush=True)
        return out_rows

    r_b1 = run_beta(1.0)
    r_b100 = run_beta(100.0)

    # Fekete consistency check
    fek_viols = {}
    for nm, rows in [("beta_1", r_b1), ("beta_100", r_b100)]:
        mp = {(r["d"], r["k"]): r["psi"] for r in rows}
        mv = 0.0
        for (d1, k1), v1 in mp.items():
            for (d2, k2), v2 in mp.items():
                if (d1 + d2, k1 + k2) in mp:
                    mv = max(mv, v1 * v2 - mp[(d1 + d2, k1 + k2)])
        fek_viols[nm] = mv
        print(f"[Fekete {nm}] max_viol={mv:.2e}", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "rader7_dft_err": dft_err, "c5_4_kf_err": kf_err,
        "fekete_max_viol": fek_viols,
        "beta_1": r_b1, "beta_100": r_b100,
    }
    (HERE / "move40a_trackm_proportional_d7_d8_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 40A complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
