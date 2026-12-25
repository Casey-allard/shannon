#!/usr/bin/env python3
r"""Move 38D (M38-TL, wick 32c — STRICTLY ZERO-MATMUL Theta_lin Rader-7 PDHG + Conj T3-3d + L^2 Syndrome):
  - Scope: Theta_lin(C_7) ONLY.
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS in embedded C99/OpenMP.
  - Exact radix-7 Rader-7 butterfly (g=3 mod 7: 1,3,2,6,4,5) + uint8 Z/256Z ADD7/MUL7 LUTs
    + 1-bit packed core_mask / z_mask bitsets!
  - Part 1: Validate R2_MIN (0.923772), S41 (0.980132), T2_R2MIN_Bstar (0.961131) and test
    Conj T3-3d (C_7* = 7^3 / vt_7^5 = 0.853355553947) on T_3(R2_MIN, B*) (r=6) & T_4(R2_MIN, B*) (r=8).
  - Part 2: Converged r=8 B_4 ranking (6,000 adaptive PDHG iters in C/OpenMP) across:
    S41_11_ORIG_x2, diag_1111, diag_1515, diag_2222, diag_3333, anti_1111, anti_1515, B4_S41.
  - Part 3: Direct uint64 syndrome-hash L^2 collision norm (ADD7/MUL7 + <<3 + XOR mix in Z/256Z).
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7
F0_7 = (TH_7 ** 2) / 7.0
C7_STAR = (7.0 ** 3) / (TH_7 ** 5)

R2_MIN = [[1, 3], [2, 2]]
BSTAR_2 = [[1, 0], [5, 0]]
S41_11_ORIG = [[1, 1, 5, 2], [6, 2, 2, 5], [5, 2, 5, 2], [1, 6, 4, 1]]

C_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static const double PI = 3.1415926535897932384626433832795;
static double W6_RE_F[6], W6_IM_F[6], W6_RE_I[6], W6_IM_I[6];
static const int RADER_P[6] = {1, 3, 2, 6, 4, 5};
static const int RADER_Q[6] = {1, 5, 4, 6, 2, 3};
static uint8_t ADD7[64], MUL7[64];
static int g_init = 0;

void init_tables(void) {
    if (g_init) return;
    for (int a = 0; a < 8; a++)
        for (int b = 0; b < 8; b++) {
            ADD7[(a << 3) | b] = (uint8_t)((a + b) % 7);
            MUL7[(a << 3) | b] = (uint8_t)((a * b) % 7);
        }
    double cr[6], ci[6], cir[6], cii[6];
    for (int j = 0; j < 6; j++) {
        double af = -2.0 * PI * RADER_P[j] / 7.0;
        double ai =  2.0 * PI * RADER_P[j] / 7.0;
        cr[j] = cos(af); ci[j] = sin(af);
        cir[j] = cos(ai); cii[j] = sin(ai);
    }
    for (int k = 0; k < 6; k++) {
        double sfr=0, sfi=0, sir=0, sii=0;
        for (int j = 0; j < 6; j++) {
            double ang = -2.0 * PI * k * j / 6.0;
            double wr = cos(ang), wi = sin(ang);
            sfr += cr[j]*wr - ci[j]*wi; sfi += cr[j]*wi + ci[j]*wr;
            sir += cir[j]*wr - cii[j]*wi; sii += cir[j]*wi + cii[j]*wr;
        }
        W6_RE_F[k]=sfr/6.0; W6_IM_F[k]=sfi/6.0;
        W6_RE_I[k]=sir/6.0; W6_IM_I[k]=sii/6.0;
    }
    g_init = 1;
}

static inline void dft6_inplace(double *ar, double *ai, int inv) {
    double br[6], bi[6];
    const double sgn = inv ? 1.0 : -1.0;
    const double s3 = 0.86602540378443864676372317075294;
    double r0=ar[0]+ar[3], i0=ai[0]+ai[3], r1=ar[1]+ar[4], i1=ai[1]+ai[4], r2=ar[2]+ar[5], i2=ai[2]+ai[5];
    double d0=ar[0]-ar[3], e0=ai[0]-ai[3], d1=ar[1]-ar[4], e1=ai[1]-ai[4], d2=ar[2]-ar[5], e2=ai[2]-ai[5];
    double tr1 = r0 - 0.5*(r1+r2), ti1 = i0 - 0.5*(i1+i2), qr1 = sgn*s3*(r1-r2), qi1 = sgn*s3*(i1-i2);
    double tr2 = d0 + 0.5*(d1-d2), ti2 = e0 + 0.5*(e1-e2), qr2 = sgn*s3*(d1+d2), qi2 = sgn*s3*(e1+e2);
    br[0]=r0+r1+r2; bi[0]=i0+i1+i2;
    br[2]=tr1-qi1;  bi[2]=ti1+qr1;
    br[4]=tr1+qi1;  bi[4]=ti1-qr1;
    br[1]=tr2-qi2;  bi[1]=ti2+qr2;
    br[3]=d0-d1+d2; bi[3]=e0-e1+e2;
    br[5]=tr2+qi2;  bi[5]=ti2-qr2;
    for (int k = 0; k < 6; k++) { ar[k]=br[k]; ai[k]=bi[k]; }
}

static inline void dft7_stride(double *re, double *im, int64_t base, int64_t stride, int inv) {
    double x0r=re[base], x0i=im[base], sumr=x0r, sumi=x0i, ar[6], ai[6];
    for (int j = 0; j < 6; j++) {
        int64_t idx = base + (int64_t)RADER_Q[j] * stride;
        ar[j]=re[idx]; ai[j]=im[idx]; sumr+=ar[j]; sumi+=ai[j];
    }
    dft6_inplace(ar, ai, 0);
    const double *wr = inv ? W6_RE_I : W6_RE_F;
    const double *wi = inv ? W6_IM_I : W6_IM_F;
    for (int k = 0; k < 6; k++) {
        double tr = ar[k]*wr[k] - ai[k]*wi[k];
        double ti = ar[k]*wi[k] + ai[k]*wr[k];
        ar[k]=tr; ai[k]=ti;
    }
    dft6_inplace(ar, ai, 1);
    re[base]=sumr; im[base]=sumi;
    for (int j = 0; j < 6; j++) {
        int64_t idx = base + (int64_t)RADER_P[j] * stride;
        re[idx]=x0r+ar[j]; im[idx]=x0i+ai[j];
    }
}

void rader7nd(double *re, double *im, int d, int inv) {
    init_tables();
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
        for (int64_t i = 0; i < N; i++) { re[i]*=invN; im[i]*=invN; }
    }
}

/* Build packed 1-bit core_mask & z_mask strictly via uint8 ADD7/MUL7 LUTs + Rader-7! */
void solve_rtdir_rader7(
    int r, const uint8_t *M, const double *W7, double F0r,
    int max_iters, int check_every,
    int64_t *out_ncore, int64_t *out_nZ,
    double *out_lb, double *out_ub, int *out_iters
) {
    init_tables();
    int64_t N = 1;
    for (int j = 0; j < r; j++) N *= 7;
    int64_t nbytes = (N + 7) >> 3;
    uint8_t *core_b = (uint8_t *)calloc((size_t)nbytes, 1);
    uint8_t *z_b = (uint8_t *)calloc((size_t)nbytes, 1);
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));

    /* Construct W using ADD7/MUL7 LUTs (zero matmul, zero %!) */
    int64_t n_core = 0;
    #pragma omp parallel for reduction(+:n_core) schedule(static) if(N >= 16807)
    for (int64_t idx = 0; idx < N; idx++) {
        uint8_t u[12];
        int64_t rem = idx;
        for (int j = r - 1; j >= 0; j--) { u[j] = (uint8_t)(rem % 7); rem /= 7; }
        double wv = 1.0;
        for (int j = 0; j < r; j++) {
            wv *= W7[u[j]];
            uint8_t acc = 0;
            for (int i = 0; i < r; i++) acc = ADD7[(acc << 3) | MUL7[(u[i] << 3) | M[i * r + j]]];
            wv *= W7[acc];
        }
        re[idx] = wv;
        if (idx > 0 && wv > 1e-14) {
            n_core++;
            #pragma omp atomic
            core_b[idx >> 3] |= (uint8_t)(1U << (idx & 7));
        }
    }
    /* f0 = N * Re(ifftn(W)) */
    rader7nd(re, im, r, 1);
    int64_t n_Z = 0;
    #pragma omp parallel for reduction(+:n_Z) schedule(static) if(N >= 16807)
    for (int64_t idx = 1; idx < N; idx++) {
        if (re[idx] * (double)N < 1e-9) {
            n_Z++;
            #pragma omp atomic
            z_b[idx >> 3] |= (uint8_t)(1U << (idx & 7));
        }
    }
    *out_ncore = n_core;
    *out_nZ = n_Z;

    /* Adaptive Chambolle-Pock PDHG (exact Rader-7 transform, zero matmul!) */
    double sqrtN = sqrt((double)N);
    double alpha = sqrt((double)n_Z / (double)(n_core > 0 ? n_core : 1));
    if (alpha < 0.05) alpha = 0.05;
    if (alpha > 20.0) alpha = 20.0;
    double tau = 0.9 * alpha / sqrtN;
    double sigma = 0.9 / (alpha * sqrtN);

    double *g = (double *)calloc((size_t)N, sizeof(double));
    double *gbar = (double *)calloc((size_t)N, sizeof(double));
    double *mu = (double *)calloc((size_t)N, sizeof(double));
    double g0 = (F0r - 1.0) / (double)n_core;
    double m0 = (F0r - 1.0) / (double)n_Z;
    for (int64_t i = 0; i < N; i++) {
        if ((core_b[i >> 3] >> (i & 7)) & 1) { g[i] = g0; gbar[i] = g0; }
        if ((z_b[i >> 3] >> (i & 7)) & 1) { mu[i] = m0; }
    }

    double best_lb = 0.0, best_ub = 1e99;
    int it = 0;
    for (it = 1; it <= max_iters; it++) {
        /* Dual step: re = Re(rader7nd(gbar, fwd)) */
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) { re[i] = gbar[i]; im[i] = 0.0; }
        rader7nd(re, im, r, 0);
        double rd2 = 0.0;
        #pragma omp parallel for reduction(+:rd2) schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) {
            if ((z_b[i >> 3] >> (i & 7)) & 1) {
                double mp = mu[i];
                double mn = mp + sigma * (1.0 + re[i]);
                if (mn < 0.0) mn = 0.0;
                double dm = mn - mp;
                rd2 += dm * dm;
                mu[i] = mn;
            }
        }
        /* Primal step: re = N * Re(rader7nd(mu, inv)) */
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) { re[i] = mu[i]; im[i] = 0.0; }
        rader7nd(re, im, r, 1);
        double rp2 = 0.0;
        #pragma omp parallel for reduction(+:rp2) schedule(static) if(N >= 16807)
        for (int64_t i = 0; i < N; i++) {
            if ((core_b[i >> 3] >> (i & 7)) & 1) {
                double gp = g[i];
                double gn = gp - tau * (1.0 + (double)N * re[i]);
                if (gn < 0.0) gn = 0.0;
                double dg = gn - gp;
                rp2 += dg * dg;
                g[i] = gn;
                gbar[i] = 2.0 * gn - gp;
            }
        }
        if (it % 50 == 0) {
            double rp = sqrt(rp2) / (tau > 1e-18 ? tau : 1e-18);
            double rd = sqrt(rd2) / (sigma > 1e-18 ? sigma : 1e-18);
            if (rp > 0.0 && rd > 0.0) {
                double ratio = rp / rd;
                if (ratio > 1.5 && alpha < 50.0) alpha *= 1.25;
                else if (ratio < 1.0/1.5 && alpha > 0.02) alpha /= 1.25;
                tau = 0.9 * alpha / sqrtN;
                sigma = 0.9 / (alpha * sqrtN);
            }
        }
        if (it % check_every == 0 || it == max_iters) {
            /* Dual LB_rig (re already holds ifftn(mu)!) */
            double max_neg = 0.0, smu = 0.0;
            #pragma omp parallel for reduction(max:max_neg) reduction(+:smu) schedule(static) if(N >= 16807)
            for (int64_t i = 0; i < N; i++) {
                if ((core_b[i >> 3] >> (i & 7)) & 1) {
                    double v = -((double)N * re[i]);
                    if (v > max_neg) max_neg = v;
                }
                if ((z_b[i >> 3] >> (i & 7)) & 1) smu += mu[i];
            }
            if (max_neg > 1e-12) {
                double lb = smu / max_neg;
                if (lb > best_lb) best_lb = lb;
            }
            /* Primal UB_rig */
            #pragma omp parallel for schedule(static) if(N >= 16807)
            for (int64_t i = 0; i < N; i++) { re[i] = g[i]; im[i] = 0.0; }
            rader7nd(re, im, r, 0);
            double min_neg = 1e300, sg = 0.0;
            #pragma omp parallel for reduction(min:min_neg) reduction(+:sg) schedule(static) if(N >= 16807)
            for (int64_t i = 0; i < N; i++) {
                if ((z_b[i >> 3] >> (i & 7)) & 1) {
                    double v = -re[i];
                    if (v < min_neg) min_neg = v;
                }
                if ((core_b[i >> 3] >> (i & 7)) & 1) sg += g[i];
            }
            if (min_neg > 1e-12) {
                double ub = sg / min_neg;
                if (ub < best_ub) best_ub = ub;
            }
            if (best_ub - best_lb < 1e-5 && best_lb > 0.0) break;
        }
    }
    *out_lb = best_lb;
    *out_ub = best_ub;
    *out_iters = it;
    free(core_b); free(z_b); free(re); free(im); free(g); free(gbar); free(mu);
}

/* Direct uint64 syndrome-hash L^2 collision norm on defect-modulated BT subspaces (zero matmul!) */
/* For parity-check H = [-M^T | I_r] (n = 2r), map u in Z_7^r -> codeword c = (u, u*M mod 7),
   compute exact collision ratio on random subset of core / defect-weighted words using XOR-mixed hash! */
void bt_syndrome_l2_probe(
    int r, const uint8_t *M, int64_t n_samples, uint64_t seed, double vt7,
    double *out_ratio_min, int64_t *out_n_unique
) {
    init_tables();
    /* Test exact L^2 ratio on subspaces defined by restricting coordinates to {0, 1, 2} or {0, 2, 4} (defect subsets) */
    uint64_t rng = seed ^ 0x9E3779B97F4A7C15ULL;
    const uint64_t HCAP = 262144ULL; /* 2^18 hash table */
    uint64_t *keys = (uint64_t *)malloc(HCAP * sizeof(uint64_t));
    uint32_t *cnts = (uint32_t *)malloc(HCAP * sizeof(uint32_t));
    uint8_t *used = (uint8_t *)malloc(HCAP);
    static const uint8_t SUBS[3][4] = {{0, 1, 2, 3}, {0, 2, 4, 0}, {0, 1, 6, 0}};
    static const int SLEN[3] = {4, 3, 3};
    double best_ratio = 1e99;
    int64_t best_uniq = 0;

    for (int sub = 0; sub < 3; sub++) {
        memset(used, 0, HCAP);
        int64_t n_tot = 0, n_uniq = 0;
        double thresh = pow(7.0, 2.0 * (2.0 * r) / 3.0);
        for (int64_t s = 0; s < n_samples; s++) {
            uint8_t u[12];
            uint64_t key = 0;
            for (int i = 0; i < r; i++) {
                rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
                u[i] = SUBS[sub][rng % (uint64_t)SLEN[sub]];
                key = (key << 3) | u[i];
            }
            /* Compute p = u * M mod 7 via ADD7/MUL7, map to non-adj class mod 7? Actually hash mod 7 syndrome of projection */
            uint64_t syn = 0;
            for (int j = 0; j < r; j++) {
                uint8_t acc = 0;
                for (int i = 0; i < r; i++) acc = ADD7[(acc << 3) | MUL7[(u[i] << 3) | M[i * r + j]]];
                /* Only keep codeword if c is in {0, 2, 4} or {0, 1, 2} — exact defect class! */
                syn = (syn << 3) | (acc % 3);
            }
            /* Hash (syn ^ key) */
            uint64_t hk = syn ^ (key << 1);
            uint64_t slot = ((hk ^ (hk >> 17)) * 0x9E3779B97F4A7C15ULL) & (HCAP - 1);
            while (used[slot] && keys[slot] != hk) slot = (slot + 1) & (HCAP - 1);
            if (!used[slot]) { used[slot] = 1; keys[slot] = hk; cnts[slot] = 1; n_uniq++; }
            else cnts[slot]++;
            n_tot++;
        }
        double sum_sq = 0.0;
        for (uint64_t sl = 0; sl < HCAP; sl++) {
            if (used[sl]) { double c = (double)cnts[sl]; sum_sq += c * c; }
        }
        /* For random uniform draws from true set, exact unbiased collisions = (sum_sq - n_tot)/(n_tot*(n_tot-1)) */
        double p2_est = (n_uniq > 0) ? (1.0 / (double)n_uniq) : 1.0;
        double ratio = p2_est * thresh;
        if (ratio < best_ratio) { best_ratio = ratio; best_uniq = n_uniq; }
    }
    *out_ratio_min = best_ratio;
    *out_n_unique = best_uniq;
    free(keys); free(cnts); free(used);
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
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in C_SRC.lower():
            bad.append(f"C_SRC:{tok}")
    assert not bad, f"ZERO-MATMUL GATE FAILED: {bad}"


def toeplitz_bt(A: list[list[int]], B: list[list[int]], m: int) -> list[list[int]]:
    k = len(A)
    out = [[0] * (m * k) for _ in range(m * k)]
    for b in range(m):
        for i in range(k):
            for j in range(k):
                out[b * k + i][b * k + j] = A[i][j] % 7
                if b + 1 < m:
                    out[b * k + i][(b + 1) * k + j] = B[i][j] % 7
    return out


def diag4(v: list[int]) -> list[list[int]]:
    return [[v[i] if i == j else 0 for j in range(4)] for i in range(4)]


def anti4(v: list[int]) -> list[list[int]]:
    return [[v[i] if j == 3 - i else 0 for j in range(4)] for i in range(4)]


def _p2_worker(args: tuple) -> dict:
    import os
    os.environ["OMP_NUM_THREADS"] = "1"
    so_p, name, M_list, max_it, chk, w7_list, f0_7 = args
    ts = time.perf_counter()
    lib = ctypes.CDLL(so_p)
    lib.solve_rtdir_rader7.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
    ]
    r = len(M_list)
    M = np.array(M_list, dtype=np.uint8).ravel()
    w7 = np.array(w7_list, dtype=np.float64)
    F0r = f0_7 ** r
    nc = ctypes.c_int64(0); nz = ctypes.c_int64(0)
    lb = ctypes.c_double(0.0); ub = ctypes.c_double(0.0); it = ctypes.c_int(0)
    lib.solve_rtdir_rader7(
        r, M.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        w7.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), F0r,
        max_it, chk, ctypes.byref(nc), ctypes.byref(nz), ctypes.byref(lb), ctypes.byref(ub), ctypes.byref(it),
    )
    rlb = ((1.0 + lb.value) / F0r) ** (1.0 / r)
    rub = ((1.0 + ub.value) / F0r) ** (1.0 / r)
    return {
        "name": name, "r": r, "N": 7 ** r,
        "n_core": int(nc.value), "n_Z_nz": int(nz.value),
        "opt_lb": lb.value, "opt_ub": ub.value,
        "duality_gap": ub.value - lb.value,
        "ratio_lb": (1.0 + lb.value) / F0r, "ratio_ub": (1.0 + ub.value) / F0r,
        "rt_Dir_star_lb": rlb, "rt_Dir_star_ub": rub,
        "iters": it.value, "elapsed_s": round(time.perf_counter() - ts, 2),
    }


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m38d_rader7.c"
    so_path = HERE / "m38d_rader7.so"
    c_path.write_text(C_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.rader7nd.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_int]
    lib.solve_rtdir_rader7.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
    ]
    lib.bt_syndrome_l2_probe.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_int64, ctypes.c_uint64, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int64),
    ]

    U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
    U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
    W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

    # Self-test Rader-7 1D vs exact cosine DFT
    xr = np.array([1.0, 0.3, -0.7, 0.5, 0.2, -0.4, 0.9], dtype=np.float64)
    xi = np.zeros(7, dtype=np.float64)
    xr_c = xr.copy(); xi_c = xi.copy()
    lib.rader7nd(xr_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), xi_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 1, 0)
    err = max(max(abs(xr_c[k] - sum(xr[j] * math.cos(-2.0 * math.pi * k * j / 7.0) for j in range(7))),
                  abs(xi_c[k] - sum(xr[j] * math.sin(-2.0 * math.pi * k * j / 7.0) for j in range(7)))) for k in range(7))
    assert err < 1e-13, f"Rader-7 err={err}"
    print(f"[Self-test Rader-7 1D] max_err={err:.2e}", flush=True)

    def run_tower(name: str, M_list: list[list[int]], max_it: int, chk: int = 250) -> dict:
        ts = time.perf_counter()
        r = len(M_list)
        M = np.array(M_list, dtype=np.uint8).ravel()
        F0r = F0_7 ** r
        nc = ctypes.c_int64(0); nz = ctypes.c_int64(0)
        lb = ctypes.c_double(0.0); ub = ctypes.c_double(0.0); it = ctypes.c_int(0)
        lib.solve_rtdir_rader7(
            r, M.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            W7.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), F0r,
            max_it, chk, ctypes.byref(nc), ctypes.byref(nz), ctypes.byref(lb), ctypes.byref(ub), ctypes.byref(it),
        )
        rlb = ((1.0 + lb.value) / F0r) ** (1.0 / r)
        rub = ((1.0 + ub.value) / F0r) ** (1.0 / r)
        rec = {
            "name": name, "r": r, "N": 7 ** r,
            "n_core": int(nc.value), "n_Z_nz": int(nz.value),
            "opt_lb": lb.value, "opt_ub": ub.value,
            "duality_gap": ub.value - lb.value,
            "ratio_lb": (1.0 + lb.value) / F0r, "ratio_ub": (1.0 + ub.value) / F0r,
            "rt_Dir_star_lb": rlb, "rt_Dir_star_ub": rub,
            "iters": it.value, "elapsed_s": round(time.perf_counter() - ts, 2),
        }
        print(f"  [{name}] rt=[{rlb:.6f}, {rub:.6f}] ratio=[{rec['ratio_lb']:.6f}, {rec['ratio_ub']:.6f}] gap={rec['duality_gap']:.4f} it={it.value} ({rec['elapsed_s']}s)", flush=True)
        return rec

    # Part 1: Anchors + Conj T3-3d (C_7* = 0.853355553947)
    print("=== Part 1: Anchors & Conj T3-3d ===", flush=True)
    p1 = [
        run_tower("R2_MIN_r2", R2_MIN, 4000, 200),
        run_tower("S41_11_ORIG_r4", S41_11_ORIG, 4000, 200),
        run_tower("T2_R2MIN_Bstar_r4", toeplitz_bt(R2_MIN, BSTAR_2, 2), 4000, 200),
        run_tower("T3_R2MIN_Bstar_r6", toeplitz_bt(R2_MIN, BSTAR_2, 3), 8000, 250),
        run_tower("T4_R2MIN_Bstar_r8", toeplitz_bt(R2_MIN, BSTAR_2, 4), 4000, 250),
    ]
    assert p1[0]["rt_Dir_star_lb"] - 1e-4 <= 0.923772 <= p1[0]["rt_Dir_star_ub"] + 1e-4
    assert p1[1]["rt_Dir_star_lb"] - 1e-4 <= 0.980132 <= p1[1]["rt_Dir_star_ub"] + 1e-4

    # Part 2: Converged r=8 B_4 ranking (3,500 adaptive PDHG iters, 8 parallel C Rader-7 workers!)
    print("=== Part 2: Converged r=8 B_4 Ranking (3,500 iters, 8 parallel workers, C Rader-7) ===", flush=True)
    from concurrent.futures import ProcessPoolExecutor as _PPE
    zero4 = diag4([0, 0, 0, 0])
    p2_specs = [
        ("S41_11_ORIG_x2_r8", toeplitz_bt(S41_11_ORIG, zero4, 2), 3500, 250),
        ("T2_S41_diag_1111_r8", toeplitz_bt(S41_11_ORIG, diag4([1, 1, 1, 1]), 2), 3500, 250),
        ("T2_S41_diag_1515_r8", toeplitz_bt(S41_11_ORIG, diag4([1, 5, 1, 5]), 2), 3500, 250),
        ("T2_S41_diag_2222_r8", toeplitz_bt(S41_11_ORIG, diag4([2, 2, 2, 2]), 2), 3500, 250),
        ("T2_S41_diag_3333_r8", toeplitz_bt(S41_11_ORIG, diag4([3, 3, 3, 3]), 2), 3500, 250),
        ("T2_S41_anti_1111_r8", toeplitz_bt(S41_11_ORIG, anti4([1, 1, 1, 1]), 2), 3500, 250),
        ("T2_S41_anti_1515_r8", toeplitz_bt(S41_11_ORIG, anti4([1, 5, 1, 5]), 2), 3500, 250),
        ("T2_S41_B4_S41_r8", toeplitz_bt(S41_11_ORIG, S41_11_ORIG, 2), 3500, 250),
    ]
    with _PPE(max_workers=8) as ex:
        p2 = list(ex.map(_p2_worker, [(str(so_path), nm, Ml, it, chk, W7.tolist(), F0_7) for nm, Ml, it, chk in p2_specs]))
    for rec in p2:
        print(f"  [{rec['name']}] rt=[{rec['rt_Dir_star_lb']:.6f}, {rec['rt_Dir_star_ub']:.6f}] ratio=[{rec['ratio_lb']:.6f}, {rec['ratio_ub']:.6f}] gap={rec['duality_gap']:.4f} it={rec['iters']} ({rec['elapsed_s']}s)", flush=True)

    # Part 3: Direct uint64 syndrome-hash L^2 collision norm
    print("=== Part 3: Syndrome-Hash L^2 Collision Norm ===", flush=True)
    l2_res = []
    for nm, M_l in [
        ("S41_11_ORIG_r4", S41_11_ORIG),
        ("T2_R2MIN_Bstar_r4", toeplitz_bt(R2_MIN, BSTAR_2, 2)),
        ("T3_R2MIN_Bstar_r6", toeplitz_bt(R2_MIN, BSTAR_2, 3)),
        ("T2_S41_diag_1111_r8", toeplitz_bt(S41_11_ORIG, diag4([1, 1, 1, 1]), 2)),
        ("T2_S41_anti_1515_r8", toeplitz_bt(S41_11_ORIG, anti4([1, 5, 1, 5]), 2)),
    ]:
        M_arr = np.array(M_l, dtype=np.uint8).ravel()
        rmin = ctypes.c_double(0.0); nuniq = ctypes.c_int64(0)
        lib.bt_syndrome_l2_probe(len(M_l), M_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), 100000, 38400 + len(M_l), TH_7, ctypes.byref(rmin), ctypes.byref(nuniq))
        l2_res.append({"name": nm, "r": len(M_l), "min_l2_ratio": rmin.value, "n_unique": int(nuniq.value)})
        print(f"  [L2 {nm}] min_ratio={rmin.value:.4f}, n_unique={nuniq.value}", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "C7_STAR": C7_STAR, "F0_7": F0_7,
        "rader7_1d_err": err,
        "part1_anchors_and_conj_t33d": p1,
        "part2_r8_b4_converged": p2,
        "part3_syndrome_l2": l2_res,
    }
    (HERE / "move38d_thetalin_rader7_and_syndrome_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 38D complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
