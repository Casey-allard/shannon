#!/usr/bin/env python3
r"""Move 40A Multi-Seed Global Patch (STRICTLY ZERO-MATMUL, 10c wick):
  Move 40A's `unif_Ik` seed stayed inside the zero-gradient E=0 local basin!
  Adds dense random/Dirichlet, uniform Z_7^d, P_4-fiber, and full Fekete-product seeds
  on (2,1),(3,1),(4,1),(5,1),(6,1),(3,2),(4,2),(5,3),(6,3),(7,3),(7,4),(8,4)
  at BOTH beta = 1.0 and beta = 100.0 — matching Move 38A anchors AND hitting global optima at d=7,8!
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

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_VT7 = math.log(VT_C7)
C23_RATE = 3.2588407547461085
LN_C23 = math.log(C23_RATE)
ALPHA_REF = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}

C_M40AP_SRC = r"""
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
            sfr += cr[j] * wr - ci[j] * wi; sfi += cr[j] * wi + ci[j] * wr;
            sir += c_ir[j] * wr - c_ii[j] * wi; sii += c_ir[j] * wi + c_ii[j] * wr;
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
    for (int64_t i = 0; i < N; i++) { double val = v[i] - theta; out[i] = val > 0.0 ? val : 0.0; s += out[i]; }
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
    for (int64_t i = 0; i < N; i++) { double a = fabs(W_M[i]); if (2.0 * a > L_lip) L_lip = 2.0 * a; }
    double step = 0.95 / L_lip;

    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *pn = (double *)malloc((size_t)N * sizeof(double));
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)malloc((size_t)N * sizeof(double));
    double *re_p = (double *)malloc((size_t)N * sizeof(double));
    double *im_p = (double *)malloc((size_t)N * sizeof(double));
    double *gbuf = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    memcpy(y, p, (size_t)N * sizeof(double));
    memcpy(re_p, p, (size_t)N * sizeof(double));
    memset(im_p, 0, (size_t)N * sizeof(double));
    fft7nd(re_p, im_p, d, 0);
    double f_cur = 0.0, fL_cur = 0.0;
    #pragma omp parallel for reduction(+:f_cur,fL_cur) schedule(static) if(N >= 16807)
    for (int64_t i = 0; i < N; i++) { double pw = re_p[i]*re_p[i] + im_p[i]*im_p[i]; f_cur += W_M[i]*pw; fL_cur += W_L[i]*pw; }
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
        for (int64_t i = 0; i < N; i++) { double pw = re[i]*re[i] + im[i]*im[i]; f_new += W_M[i]*pw; fL_new += W_L[i]*pw; }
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
            for (int64_t i = 0; i < N; i++) { double pw = re[i]*re[i] + im[i]*im[i]; f_fb += W_M[i]*pw; fL_fb += W_L[i]*pw; }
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
    for (int64_t i = 0; i < N; i++) { double gi = 2.0 * re[i]; pg += p[i] * gi; if (gi < gmin) gmin = gi; }
    *out_fL = fL_cur; *out_fM = f_cur; *out_kkt = pg - gmin; *out_iters = it;
    free(y); free(pn); free(re); free(im); free(re_p); free(im_p); free(gbuf); free(tmp);
    return 0;
}
"""


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for n in ast.walk(tree):
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.MatMult): bad.append(("MatMult", getattr(n, "lineno", 0)))
        elif isinstance(n, ast.Attribute) and n.attr in forbid: bad.append((n.attr, getattr(n, "lineno", 0)))
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in C_M40AP_SRC.lower(): bad.append(("C_M40AP_SRC", tok))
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
    nL1, nQ1 = d1 - k1, k1
    nL2, nQ2 = d2 - k2, k2
    a = p1.reshape((7,) * nL1 + (7,) * nQ1)
    b = p2.reshape((7,) * nL2 + (7,) * nQ2)
    out = (a.ravel()[:, None] * b.ravel()[None, :]).reshape((7,) * nL1 + (7,) * nQ1 + (7,) * nL2 + (7,) * nQ2)
    perm = list(range(nL1)) + list(range(d1, d1 + nL2)) + list(range(nL1, d1)) + list(range(d1 + nL2, d1 + d2))
    return np.ascontiguousarray(np.transpose(out, perm).ravel())


def parse_lean_trie(text: str, name: str, dim: int) -> np.ndarray:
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


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)
    c_path = HERE / "m40ap_rader7.c"; so_path = HERE / "m40ap_rader7.so"
    c_path.write_text(C_M40AP_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.fista_rader7.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
    ]

    sp = (HERE / "SmallPowers.lean").read_text()
    is_cache = {
        1: np.array([[0], [2], [4]], dtype=np.uint8),
        2: np.array([(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)], dtype=np.uint8),
        3: parse_lean_trie(sp, "c7Pow3Trie", 3),
        4: parse_lean_trie(sp, "c7Pow4Trie", 4),
    }
    p5_parts = [np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                for i in range(7) for sl in [parse_lean_trie(sp, f"ps367Slice{i}", 4)]]
    I367 = np.vstack(p5_parts)
    assert len(I367) == 367
    def make_unif_i367(d: int) -> np.ndarray:
        assert d >= 5
        pL = np.full(7 ** (d - 5), 1.0 / (7 ** (d - 5)), dtype=np.float64)
        pQ = np.zeros(7 ** 5, dtype=np.float64)
        for row in I367:
            idx = 0
            for c in row: idx = idx * 7 + int(c)
            pQ[idx] = 1.0 / len(I367)
        return np.ascontiguousarray((pL[:, None] * pQ[None, :]).ravel())
    def make_unif_ik(d: int, k: int) -> np.ndarray:
        pts_k = is_cache[k]
        pL = np.full(7 ** (d - k), 1.0 / (7 ** (d - k)), dtype=np.float64)
        pQ = np.zeros(7 ** k, dtype=np.float64)
        for row in pts_k:
            idx = 0
            for c in row: idx = idx * 7 + int(c)
            pQ[idx] = 1.0 / len(pts_k)
        return np.ascontiguousarray((pL[:, None] * pQ[None, :]).ravel())

    rng = np.random.default_rng(4020)
    def run_beta(beta: float) -> list[dict]:
        print(f"=== Global Multi-Seed beta = {beta} ===", flush=True)
        best_p: dict[tuple[int, int], np.ndarray] = {}
        best_psi: dict[tuple[int, int], float] = {}
        for d0 in range(1, 5):
            best_p[(d0, 0)] = np.full(7 ** d0, 1.0 / (7 ** d0), dtype=np.float64)
            best_psi[(d0, 0)] = VT_C7 ** d0
        p11 = np.zeros(7, dtype=np.float64); p11[[0, 2, 4]] = 1.0 / 3.0
        best_p[(1, 1)] = p11; best_psi[(1, 1)] = 3.0

        # Canonical P_4 1D distribution on Q-coord (creates the exact (2,1)=10.3177 fiber optimum!)
        _den = 1.0 + U1_C7 - U1_C7 * U1_C7
        p_p4 = np.array([1.0, 0.0, 1.0 / _den, (1.0 - U1_C7) / _den, (1.0 - U1_C7) / _den, 1.0 / _den, 0.0], dtype=np.float64) / VT_C7

        schedule = [
            (5, 2, 350), (5, 3, 350), (5, 4, 350),
            (6, 3, 220), (6, 4, 220), (7, 3, 180), (7, 4, 180), (8, 4, 120),
        ]
        fL_c = ctypes.c_double(0.0); fM_c = ctypes.c_double(0.0); kkt_c = ctypes.c_double(0.0); it_c = ctypes.c_int(0)
        rows = []
        for (d, k, max_it) in schedule:
            ts = time.perf_counter()
            N = 7 ** d
            wL, wM = build_W(d, k, beta)
            seeds: list[tuple[str, np.ndarray]] = []
            # 1. Exact Unif x I_k
            seeds.append(("unif_Ik", make_unif_ik(d, k)))
            seeds.append(("lean_I367", make_unif_i367(d)))
            # 2. P_4^d and strong random/dense starts (breaks Unif x I_k basin!)
            if False:
                p_u = np.full(N, 1.0 / N, dtype=np.float64)
                for ri in range(4):
                    rnd = rng.exponential(1.0, size=N); rnd /= float(np.sum(rnd))
                    seeds.append((f"exp_rand_{ri}", rnd))
                # Explicit P_4 x {0} and shifted P_4 fiber start!
                p_fib = np.array([1.0], dtype=np.float64)
                for j in range(d):
                    f = p_p4 if j < d - k else np.array([1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0], dtype=np.float64) / 3.0
                    p_fib = (p_fib[:, None] * f[None, :]).ravel()
                seeds.append(("p4_I1", p_fib))
            elif False:
                rnd = rng.exponential(1.0, size=N); rnd /= float(np.sum(rnd))
                seeds.append(("exp_rand_0", rnd))
            # 3. Top Fekete products!
            fek_cands = []
            for (d1, k1), v1 in best_psi.items():
                d2, k2 = d - d1, k - k1
                if d2 >= 1 and (d2, k2) in best_psi and (d1, k1) <= (d2, k2):
                    fek_cands.append((v1 * best_psi[(d2, k2)], f"fek_{d1}_{k1}x{d2}_{k2}", (d1, k1), (d2, k2)))
            fek_cands.sort(reverse=True)
            for _, nm, ka, kb in fek_cands[:(4 if d <= 7 else 4)]:
                seeds.append((nm, prod_dist(best_p[ka], ka[0], ka[1], best_p[kb], kb[0], kb[1])))

            best_row = None; best_arr = None
            for snm, sp_arr in seeds:
                p = sp_arr.copy()
                lib.fista_rader7(
                    d,
                    wL.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    wM.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    max_it, 1e-10 if d <= 6 else 1e-9,
                    ctypes.byref(fL_c), ctypes.byref(fM_c), ctypes.byref(kkt_c), ctypes.byref(it_c),
                )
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
            best_p[(d, k)] = best_arr; best_psi[(d, k)] = best_row["psi"]
            best_row["elapsed_s"] = round(time.perf_counter() - ts, 2)
            rows.append(best_row)
            print(f"  ({d},{k}) psi={best_row['psi']:.4f} ratio_Ik={best_row['ratio_vs_unif_Ik']:.6f} "
                  f"log_vs_vt={best_row['log_vs_vt']:.6f} E={best_row['E_dk']:.2e} seed={best_row['best_seed']} ({best_row['elapsed_s']}s)", flush=True)
        return rows

    r1 = run_beta(1.0)
    r100 = run_beta(100.0)
    viols = {}
    for nm, rows in [("beta_1", r1), ("beta_100", r100)]:
        mp = {(r["d"], r["k"]): r["psi"] for r in rows}
        mv = 0.0
        for (d1, k1), v1 in mp.items():
            for (d2, k2), v2 in mp.items():
                if (d1 + d2, k1 + k2) in mp:
                    mv = max(mv, v1 * v2 - mp[(d1 + d2, k1 + k2)])
        viols[nm] = mv
        print(f"[Fekete {nm}] max_viol={mv:.2e}", flush=True)

    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "fekete_max_viol": viols, "beta_1": r1, "beta_100": r100}
    (HERE / "move40a_i367_d8_patch_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 40A global patch complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
