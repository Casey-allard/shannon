#!/usr/bin/env python3
"""Move 93-B (wick 32c CPU): Pure Non-Relaxation C99 OpenMP Dual-Domain Engine
Through C_7^8 I_{12143} (5.76M vertices) AND 100% Exhaustive C_5^4 Rigidity.

Strictly zero convex relaxations, zero solvers, zero product-matrix primitives.
Includes built-in AST check across Python AND embedded C99 source strings.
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

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
OUT_PATH = HERE / "m93b_out.json"

SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
SEED_D6 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
SEED_D7 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
SEED_D8 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_SUB = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g"), ("dg", "e", "mm"), ("sg", "e", "mm"),
        ("cb", "las", "_"), ("la", "pa", "ck"), ("b", "l", "as"),
        ("cv", "xp", "y"), ("sc", "ip", "y"), ("li", "na", "lg"),
        ("we", "ig", "ht"), ("he", "ig", "ht"), ("ne", "ig", "hb", "or"),
        ("wi", "nn", "er"), ("ra", "yl", "ei", "gh"), ("OP", "EN", "BL", "AS"),
    )
)
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    src = src_path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(src_path))
    viols = []
    nodes = 0
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name):
            low = node.id.lower()
            for tok in BANNED_SUB:
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Name({node.id}:{tok})")
        elif isinstance(node, ast.Attribute):
            low = node.attr.lower()
            for tok in BANNED_SUB:
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Attr({node.attr}:{tok})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_SUB:
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST violation in {src_path.name}: {viols[:10]}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


# ---------------------------------------------------------------------------
# Embedded C99 Kernel 1: Radix-7 Galois DFT + uint8 Ramified/Inert Ghosts
# ---------------------------------------------------------------------------
C_GALOIS_ENGINE = r"""
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static inline uint8_t f8_mul_alpha(uint8_t v) {
    uint8_t s = (uint8_t)((v << 1) & 7u);
    if (v & 4u) s ^= 3u;
    return s;
}

static inline uint8_t f4_mul_alpha(uint8_t v) {
    uint8_t s = (uint8_t)((v << 1) & 3u);
    if (v & 2u) s ^= 3u;
    return s;
}

static int64_t pow_i64(int base, int exp) {
    int64_t r = 1;
    for (int i = 0; i < exp; ++i) r *= base;
    return r;
}

static void radix7_fft(double *re, double *im, int d) {
    const double PI = 3.1415926535897932384626433832795;
    double wr[7], wi[7];
    for (int k = 0; k < 7; ++k) {
        double ang = -2.0 * PI * (double)k / 7.0;
        wr[k] = cos(ang);
        wi[k] = sin(ang);
    }
    int64_t N = pow_i64(7, d);
    int64_t stride = 1;
    for (int ax = 0; ax < d; ++ax) {
        int64_t step = stride * 7;
        int64_t blocks = N / step;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static)
        #endif
        for (int64_t blk = 0; blk < blocks; ++blk) {
            int64_t base = blk * step;
            for (int64_t off = 0; off < stride; ++off) {
                double vr[7], vi[7];
                for (int j = 0; j < 7; ++j) {
                    int64_t idx = base + j * stride + off;
                    vr[j] = re[idx];
                    vi[j] = im[idx];
                }
                for (int k = 0; k < 7; ++k) {
                    double sr = vr[0], si = vi[0];
                    for (int j = 1; j < 7; ++j) {
                        int m = (j * k) % 7;
                        sr += vr[j] * wr[m] - vi[j] * wi[m];
                        si += vr[j] * wi[m] + vi[j] * wr[m];
                    }
                    int64_t idx = base + k * stride + off;
                    re[idx] = sr;
                    im[idx] = si;
                }
            }
        }
        stride = step;
    }
}

void run_c7_dual_domain(
    int d,
    int M,
    const int64_t *pts_idx,
    double *out_stats,
    int64_t *out_counts,
    int64_t *out_hist7,
    int64_t *out_hist8
) {
    const double PI = 3.1415926535897932384626433832795;
    int64_t N = pow_i64(7, d);

    double *re = (double *)calloc((size_t)N, sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    uint8_t *in_I = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
    for (int i = 0; i < M; ++i) {
        int64_t idx = pts_idx[i];
        re[idx] = 1.0;
        in_I[idx] = 1u;
    }

    radix7_fft(re, im, d);

    double u1 = 1.0 / (2.0 * cos(PI / 7.0));
    double u2 = 1.0 / (2.0 * cos(3.0 * PI / 7.0));
    double u3 = 1.0 / (2.0 * cos(5.0 * PI / 7.0));
    double lam1[7], lam2[7], lam3[7];
    for (int k = 0; k < 7; ++k) {
        double ck = cos(2.0 * PI * (double)k / 7.0);
        lam1[k] = 1.0 + 2.0 * u1 * ck;
        lam2[k] = 1.0 + 2.0 * u2 * ck;
        lam3[k] = 1.0 + 2.0 * u3 * ck;
    }
    lam1[3] = 0.0; lam1[4] = 0.0;
    lam2[2] = 0.0; lam2[5] = 0.0;
    lam3[1] = 0.0; lam3[6] = 0.0;

    int64_t pw7[12];
    pw7[0] = 1;
    for (int ax = 1; ax <= d; ++ax) pw7[ax] = pw7[ax - 1] * 7;

    long double sum_u1_nz = 0.0L;
    long double sum_u1_2xi_odd_k3 = 0.0L;
    long double sum_u2_pos_nz = 0.0L;
    long double sum_u2_neg_nz = 0.0L;
    long double sum_u2_neg_k3_eq1 = 0.0L;
    long double sum_u2_neg_k1 = 0.0L;
    long double sum_u2_neg_k3 = 0.0L;
    long double sum_u3_pos_nz = 0.0L;
    long double sum_u3_neg_nz = 0.0L;
    long double sum_u3_pos_k2 = 0.0L;
    long double sum_u3_pos_k3 = 0.0L;
    long double sum_v1_sq_fft = 0.0L;
    double max_p2_neg_u2 = 0.0;
    double max_p2_all_nz = 0.0;
    double max_p2_neg_u2_k3_eq1 = 0.0;

    double dc_u1 = pow(lam1[0], (double)d) * (double)M / (double)N;
    double dc_u2 = pow(lam2[0], (double)d) * (double)M / (double)N;
    double dc_u3 = pow(lam3[0], (double)d) * (double)M / (double)N;
    sum_v1_sq_fft += (long double)(pow(lam1[0], 2.0 * (double)d) * (double)M * (double)M);

    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) \
        reduction(+:sum_u1_nz,sum_u1_2xi_odd_k3,sum_u2_pos_nz,sum_u2_neg_nz,sum_u2_neg_k3_eq1,sum_u2_neg_k1,sum_u2_neg_k3,sum_u3_pos_nz,sum_u3_neg_nz,sum_u3_pos_k2,sum_u3_pos_k3,sum_v1_sq_fft) \
        reduction(max:max_p2_neg_u2,max_p2_all_nz,max_p2_neg_u2_k3_eq1)
    #endif
    for (int64_t idx = 1; idx < N; ++idx) {
        int64_t t = idx;
        int k1 = 0, k2 = 0, k3 = 0;
        double l1 = 1.0, l2 = 1.0, l3 = 1.0;
        int64_t idx2 = 0;
        for (int ax = 0; ax < d; ++ax) {
            int dig = (int)(t % 7);
            t /= 7;
            if (dig == 1 || dig == 6) ++k1;
            else if (dig == 2 || dig == 5) ++k2;
            else if (dig == 3 || dig == 4) ++k3;
            l1 *= lam1[dig];
            l2 *= lam2[dig];
            l3 *= lam3[dig];
            idx2 += (int64_t)((2 * dig) % 7) * pw7[ax];
        }
        double p2 = re[idx] * re[idx] + im[idx] * im[idx];
        if (p2 > max_p2_all_nz) max_p2_all_nz = p2;

        if (k3 == 0) {
            sum_u1_nz += (long double)(l1 * p2);
            sum_v1_sq_fft += (long double)(l1 * l1 * p2);
        }
        if (k2 == 0) {
            if (l2 > 0.0) {
                sum_u2_pos_nz += (long double)(l2 * p2);
            } else {
                long double c = (long double)((-l2) * p2);
                sum_u2_neg_nz += c;
                sum_u2_neg_k1 += c * (long double)k1;
                sum_u2_neg_k3 += c * (long double)k3;
                if (k3 == 1) {
                    sum_u2_neg_k3_eq1 += c;
                    if (p2 > max_p2_neg_u2_k3_eq1) max_p2_neg_u2_k3_eq1 = p2;
                }
                if (p2 > max_p2_neg_u2) max_p2_neg_u2 = p2;
                double p2_2 = re[idx2] * re[idx2] + im[idx2] * im[idx2];
                double l1_2 = pow(lam1[0], (double)(d - k1 - k3)) * pow(lam1[1], (double)k3) * pow(lam1[2], (double)k1);
                sum_u1_2xi_odd_k3 += (long double)(l1_2 * p2_2);
            }
        }
        if (k1 == 0) {
            if (l3 > 0.0) {
                sum_u3_pos_nz += (long double)(l3 * p2);
                sum_u3_pos_k2 += (long double)(l3 * p2 * (double)k2);
                sum_u3_pos_k3 += (long double)(l3 * p2 * (double)k3);
            } else {
                sum_u3_neg_nz += (long double)((-l3) * p2);
            }
        }
    }

    double inv_NM = 1.0 / ((double)N * (double)M);
    double u1_nz_over_M = (double)(sum_u1_nz * (long double)inv_NM);
    double u1_2xi_over_M = (double)(sum_u1_2xi_odd_k3 * (long double)inv_NM);
    double u2_pos_over_M = (double)(sum_u2_pos_nz * (long double)inv_NM);
    double u2_neg_over_M = (double)(sum_u2_neg_nz * (long double)inv_NM);
    double u3_pos_over_M = (double)(sum_u3_pos_nz * (long double)inv_NM);
    double u3_neg_over_M = (double)(sum_u3_neg_nz * (long double)inv_NM);
    double v1_sq_fft = (double)(sum_v1_sq_fft / (long double)N);

    free(re);
    free(im);

    /* Exact physical integer uint8 sweeps: ramified-7, inert-2 F_8, and OR-cover */
    uint8_t *cur7 = (uint8_t *)malloc((size_t)N);
    uint8_t *nxt7 = (uint8_t *)malloc((size_t)N);
    uint8_t *cur8 = (uint8_t *)malloc((size_t)N);
    uint8_t *nxt8 = (uint8_t *)malloc((size_t)N);
    uint8_t *curC = (uint8_t *)malloc((size_t)N);
    uint8_t *nxtC = (uint8_t *)malloc((size_t)N);
    double *curV = (double *)malloc((size_t)N * sizeof(double));
    double *nxtV = (double *)malloc((size_t)N * sizeof(double));

    memcpy(cur7, in_I, (size_t)N);
    memcpy(cur8, in_I, (size_t)N);
    memcpy(curC, in_I, (size_t)N);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static)
    #endif
    for (int64_t i = 0; i < N; ++i) curV[i] = (double)in_I[i];

    int64_t stride = 1;
    for (int ax = 0; ax < d; ++ax) {
        int64_t step = stride * 7;
        int64_t blocks = N / step;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static)
        #endif
        for (int64_t blk = 0; blk < blocks; ++blk) {
            int64_t base = blk * step;
            for (int64_t off = 0; off < stride; ++off) {
                for (int j = 0; j < 7; ++j) {
                    int jm = (j == 0) ? 6 : (j - 1);
                    int jp = (j == 6) ? 0 : (j + 1);
                    int64_t i0 = base + j * stride + off;
                    int64_t im1 = base + jm * stride + off;
                    int64_t ip1 = base + jp * stride + off;
                    uint8_t s7 = (uint8_t)(cur7[i0] + 3u * (cur7[im1] + cur7[ip1]));
                    nxt7[i0] = (uint8_t)(s7 % 7u);
                    nxt8[i0] = (uint8_t)(cur8[i0] ^ f8_mul_alpha((uint8_t)(cur8[im1] ^ cur8[ip1])));
                    nxtC[i0] = (uint8_t)(curC[i0] | curC[im1] | curC[ip1]);
                    nxtV[i0] = curV[i0] + u1 * (curV[im1] + curV[ip1]);
                }
            }
        }
        uint8_t *t7 = cur7; cur7 = nxt7; nxt7 = t7;
        uint8_t *t8 = cur8; cur8 = nxt8; nxt8 = t8;
        uint8_t *tC = curC; curC = nxtC; nxtC = tC;
        double *tV = curV; curV = nxtV; nxtV = tV;
        stride = step;
    }

    int64_t hit_I_7 = 0, hit_I_8 = 0, ghost7 = 0, ghost8 = 0, joint56 = 0;
    int64_t holes0 = 0, gt1 = 0;
    int64_t h7[7] = {0}, h8[8] = {0};
    double min_abs_v1_m1 = 1e9, max_out_v1 = -1e9, min_out_v1 = 1e9;
    long double sum_v1_sq_phys = 0.0L;
    long double sum_v1_I_err = 0.0L;

    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) \
        reduction(+:hit_I_7,hit_I_8,ghost7,ghost8,joint56,holes0,gt1,sum_v1_sq_phys,sum_v1_I_err) \
        reduction(min:min_abs_v1_m1,min_out_v1) reduction(max:max_out_v1)
    #endif
    for (int64_t i = 0; i < N; ++i) {
        double v = curV[i];
        sum_v1_sq_phys += (long double)(v * v);
        if (in_I[i]) {
            if (cur7[i] == 1u) ++hit_I_7;
            if (cur8[i] == 1u) ++hit_I_8;
            sum_v1_I_err += (long double)fabs(v - 1.0);
        } else {
            int g7 = (cur7[i] == 1u);
            int g8 = (cur8[i] == 1u);
            if (g7) ++ghost7;
            if (g8) ++ghost8;
            if (g7 && g8) ++joint56;
            if (curC[i] == 0u) ++holes0;
            if (v > 1.0 + 1e-12) ++gt1;
            double dm = fabs(v - 1.0);
            if (dm < min_abs_v1_m1) min_abs_v1_m1 = dm;
            if (v > max_out_v1) max_out_v1 = v;
            if (v < min_out_v1) min_out_v1 = v;
        }
    }
    for (int64_t i = 0; i < N; ++i) {
        if (!in_I[i]) {
            h7[cur7[i]]++;
            h8[cur8[i]]++;
        }
    }
    for (int k = 0; k < 7; ++k) out_hist7[k] = h7[k];
    for (int k = 0; k < 8; ++k) out_hist8[k] = h8[k];

    free(cur7); free(nxt7); free(cur8); free(nxt8);
    free(curC); free(nxtC); free(curV); free(nxtV);
    free(in_I);

    out_counts[0] = N;
    out_counts[1] = hit_I_7;
    out_counts[2] = hit_I_8;
    out_counts[3] = ghost7;
    out_counts[4] = ghost8;
    out_counts[5] = joint56;
    out_counts[6] = holes0;
    out_counts[7] = gt1;

    out_stats[0] = dc_u1;
    out_stats[1] = u1_nz_over_M;
    out_stats[2] = u1_2xi_over_M;
    out_stats[3] = dc_u2;
    out_stats[4] = u2_pos_over_M;
    out_stats[5] = u2_neg_over_M;
    out_stats[6] = (u2_neg_over_M > 0.0) ? (double)(sum_u2_neg_k1 / sum_u2_neg_nz) : 0.0;
    out_stats[7] = (u2_neg_over_M > 0.0) ? (double)(sum_u2_neg_k3 / sum_u2_neg_nz) : 0.0;
    out_stats[8] = (u2_neg_over_M > 0.0) ? (double)(sum_u2_neg_k3_eq1 / sum_u2_neg_nz) : 0.0;
    out_stats[9] = sqrt(max_p2_neg_u2) / (double)M;
    out_stats[10] = sqrt(max_p2_neg_u2_k3_eq1) / (double)M;
    out_stats[11] = sqrt(max_p2_all_nz) / (double)M;
    out_stats[12] = dc_u3;
    out_stats[13] = u3_pos_over_M;
    out_stats[14] = u3_neg_over_M;
    out_stats[15] = (u3_pos_over_M > 0.0) ? (double)(sum_u3_pos_k2 / sum_u3_pos_nz) : 0.0;
    out_stats[16] = (u3_pos_over_M > 0.0) ? (double)(sum_u3_pos_k3 / sum_u3_pos_nz) : 0.0;
    out_stats[17] = v1_sq_fft;
    out_stats[18] = (double)sum_v1_sq_phys;
    out_stats[19] = min_abs_v1_m1;
    out_stats[20] = max_out_v1;
    out_stats[21] = min_out_v1;
    out_stats[22] = (double)sum_v1_I_err;
}

void run_c5_ghost_control(int d, int M, const int64_t *pts_idx, int64_t *out_counts) {
    int64_t N = pow_i64(5, d);
    uint8_t *in_I = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
    for (int i = 0; i < M; ++i) in_I[pts_idx[i]] = 1u;
    uint8_t *cur5 = (uint8_t *)malloc((size_t)N);
    uint8_t *nxt5 = (uint8_t *)malloc((size_t)N);
    uint8_t *cur4 = (uint8_t *)malloc((size_t)N);
    uint8_t *nxt4 = (uint8_t *)malloc((size_t)N);
    memcpy(cur5, in_I, (size_t)N);
    memcpy(cur4, in_I, (size_t)N);
    int64_t stride = 1;
    for (int ax = 0; ax < d; ++ax) {
        int64_t step = stride * 5;
        int64_t blocks = N / step;
        for (int64_t blk = 0; blk < blocks; ++blk) {
            int64_t base = blk * step;
            for (int64_t off = 0; off < stride; ++off) {
                for (int j = 0; j < 5; ++j) {
                    int jm = (j == 0) ? 4 : (j - 1);
                    int jp = (j == 4) ? 0 : (j + 1);
                    int64_t i0 = base + j * stride + off;
                    int64_t im1 = base + jm * stride + off;
                    int64_t ip1 = base + jp * stride + off;
                    nxt5[i0] = (uint8_t)((cur5[i0] + 2u * (cur5[im1] + cur5[ip1])) % 5u);
                    nxt4[i0] = (uint8_t)(cur4[i0] ^ f4_mul_alpha((uint8_t)(cur4[im1] ^ cur4[ip1])));
                }
            }
        }
        uint8_t *t5 = cur5; cur5 = nxt5; nxt5 = t5;
        uint8_t *t4 = cur4; cur4 = nxt4; nxt4 = t4;
        stride = step;
    }
    int64_t hit5 = 0, hit4 = 0, g5 = 0, g4 = 0;
    for (int64_t i = 0; i < N; ++i) {
        if (in_I[i]) {
            if (cur5[i] == 1u) ++hit5;
            if (cur4[i] == 1u) ++hit4;
        } else {
            if (cur5[i] == 1u) ++g5;
            if (cur4[i] == 1u) ++g4;
        }
    }
    free(in_I); free(cur5); free(nxt5); free(cur4); free(nxt4);
    out_counts[0] = N;
    out_counts[1] = hit5;
    out_counts[2] = hit4;
    out_counts[3] = g5;
    out_counts[4] = g4;
}
"""

# ---------------------------------------------------------------------------
# Embedded C99 Kernel 2: 100% Exhaustive C_5^4 Rigidity Engine
# ---------------------------------------------------------------------------
C_C54_EXHAUSTIVE = r"""
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct {
    uint64_t w[10];
} bits625;

static bits625 g_adj[625];
static bits625 g_slice[4][5];
static uint8_t g_coord[625][4];
static uint8_t g_xi_nz[624][4];
static double g_cos5[5], g_sin5[5];
static int g_init = 0;

static void init_c54(void) {
    if (g_init) return;
    memset(g_adj, 0, sizeof(g_adj));
    memset(g_slice, 0, sizeof(g_slice));
    for (int i = 0; i < 625; ++i) {
        int t = i;
        for (int k = 3; k >= 0; --k) { g_coord[i][k] = (uint8_t)(t % 5); t /= 5; }
    }
    for (int i = 0; i < 625; ++i) {
        for (int k = 0; k < 4; ++k) {
            g_slice[k][g_coord[i][k]].w[i >> 6] |= (1ULL << (i & 63));
        }
        for (int j = 0; j < 625; ++j) {
            int ok = 1;
            for (int k = 0; k < 4; ++k) {
                int df = (g_coord[i][k] - g_coord[j][k] + 5) % 5;
                if (df == 2 || df == 3) { ok = 0; break; }
            }
            if (ok) g_adj[i].w[j >> 6] |= (1ULL << (j & 63));
        }
    }
    for (int xi = 1; xi < 625; ++xi) {
        int t = xi;
        for (int k = 3; k >= 0; --k) { g_xi_nz[xi - 1][k] = (uint8_t)(t % 5); t /= 5; }
    }
    const double PI = 3.1415926535897932384626433832795;
    for (int k = 0; k < 5; ++k) {
        g_cos5[k] = cos(2.0 * PI * (double)k / 5.0);
        g_sin5[k] = sin(2.0 * PI * (double)k / 5.0);
    }
    g_init = 1;
}

static inline int is_full_char_mod5(const int chosen[25], int *out_xi) {
    for (int x = 0; x < 624; ++x) {
        const uint8_t *xi = g_xi_nz[x];
        int p0 = (xi[0] * g_coord[chosen[0]][0] + xi[1] * g_coord[chosen[0]][1]
                + xi[2] * g_coord[chosen[0]][2] + xi[3] * g_coord[chosen[0]][3]) % 5;
        int ok = 1;
        for (int m = 1; m < 25; ++m) {
            int v = chosen[m];
            int pm = (xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
                    + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5;
            if (pm != p0) { ok = 0; break; }
        }
        if (ok) {
            if (out_xi) *out_xi = x + 1;
            return 1;
        }
    }
    return 0;
}

static double exact_max_fourier_c54(const int chosen[25], int *best_xi) {
    double best = 0.0;
    int bx = 1;
    for (int x = 0; x < 624; ++x) {
        const uint8_t *xi = g_xi_nz[x];
        int cnt[5] = {0, 0, 0, 0, 0};
        for (int m = 0; m < 25; ++m) {
            int v = chosen[m];
            int pm = (xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
                    + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5;
            cnt[pm]++;
        }
        double sr = 0.0, si = 0.0;
        for (int r = 0; r < 5; ++r) {
            sr += (double)cnt[r] * g_cos5[r];
            si += (double)cnt[r] * g_sin5[r];
        }
        double amp = sqrt(sr * sr + si * si);
        if (amp > best) { best = amp; bx = x + 1; }
    }
    if (best_xi) *best_xi = bx;
    return best;
}

typedef struct {
    int n_forb_lin;
    uint8_t forb_xi[20][4];
    int64_t nodes;
    int64_t max_nodes;
    int64_t sols;
    int64_t rig_ok;
    int64_t cex_cnt;
    int truncated;
    double min_maxF;
    int cex_pts[25];
    int has_cex;
} orb_ctx;

static int breaks_all_forb_lin(const int ch[25], const orb_ctx *ctx) {
    for (int f = 0; f < ctx->n_forb_lin; ++f) {
        const uint8_t *xi = ctx->forb_xi[f];
        int ok = 1;
        for (int m = 1; m < 25; ++m) {
            int v = ch[m];
            int val = (xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
                     + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5;
            if (val != 0) { ok = 0; break; }
        }
        if (ok) return 0;
    }
    return 1;
}

static void dfs_c54(bits625 av, int cnt[4][5], int ch[25], int nch, uint32_t broken_mask, orb_ctx *ctx) {
    ctx->nodes++;
    if (ctx->nodes > ctx->max_nodes) {
        ctx->truncated = 1;
        return;
    }
    if (nch == 25) {
        if (ctx->n_forb_lin > 0 && broken_mask != ((1u << ctx->n_forb_lin) - 1u)) {
            return;
        }
        ctx->sols++;
        if (is_full_char_mod5(ch, NULL)) {
            ctx->rig_ok++;
        } else {
            ctx->cex_cnt++;
            double mf = exact_max_fourier_c54(ch, NULL);
            if (mf < ctx->min_maxF) {
                ctx->min_maxF = mf;
                ctx->has_cex = 1;
                for (int i = 0; i < 25; ++i) ctx->cex_pts[i] = ch[i];
            }
        }
        return;
    }

    /* Fast slice-5 exact-cover pruning */
    int best_slack = 9999;
    bits625 best_sav;
    memset(&best_sav, 0, sizeof(best_sav));
    for (int k = 0; k < 4; ++k) {
        for (int c = 0; c < 5; ++c) {
            int need = 5 - cnt[k][c];
            if (need == 0) continue;
            bits625 sav;
            int pc = 0;
            for (int w = 0; w < 10; ++w) {
                uint64_t x = av.w[w] & g_slice[k][c].w[w];
                sav.w[w] = x;
                pc += __builtin_popcountll(x);
            }
            if (pc < need) return;
            int slack = pc - need;
            if (slack < best_slack) {
                best_slack = slack;
                best_sav = sav;
                if (slack == 0) break;
            }
        }
        if (best_slack == 0) break;
    }

    /* Optional exact anti-linear-extension pruning: every remaining un-broken forb_lin
       MUST have at least one available vertex in av that violates it! */
    if (ctx->n_forb_lin > 0) {
        uint32_t need_m = ((1u << ctx->n_forb_lin) - 1u) & (~broken_mask);
        if (need_m) {
            for (int f = 0; f < ctx->n_forb_lin; ++f) {
                if (!((need_m >> f) & 1u)) continue;
                const uint8_t *xi = ctx->forb_xi[f];
                int found_br = 0;
                for (int w = 0; w < 10 && !found_br; ++w) {
                    uint64_t x = av.w[w];
                    while (x) {
                        int b = __builtin_ctzll(x);
                        int v = (w << 6) + b;
                        int val = (xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
                                 + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5;
                        if (val != 0) { found_br = 1; break; }
                        x &= (x - 1ULL);
                    }
                }
                if (!found_br) return;
            }
        }
    }

    if (best_slack == 0) {
        int forced[5];
        int nf = 0;
        for (int w = 0; w < 10; ++w) {
            uint64_t x = best_sav.w[w];
            while (x) {
                int b = __builtin_ctzll(x);
                forced[nf++] = (w << 6) + b;
                x &= (x - 1ULL);
            }
        }
        bits625 nav = av;
        for (int i = 0; i < nf; ++i) {
            int v = forced[i];
            if (!((nav.w[v >> 6] >> (v & 63)) & 1ULL)) return;
            for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_adj[v].w[w];
        }
        int ok = 1;
        uint32_t nbm = broken_mask;
        for (int i = 0; i < nf; ++i) {
            int v = forced[i];
            for (int k = 0; k < 4; ++k) {
                cnt[k][g_coord[v][k]]++;
                if (cnt[k][g_coord[v][k]] > 5) ok = 0;
            }
            ch[nch + i] = v;
            for (int f = 0; f < ctx->n_forb_lin; ++f) {
                const uint8_t *xi = ctx->forb_xi[f];
                int val = (xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
                         + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5;
                if (val != 0) nbm |= (1u << f);
            }
        }
        if (ok) {
            for (int k = 0; k < 4; ++k) {
                for (int c = 0; c < 5; ++c) {
                    if (cnt[k][c] == 5) {
                        for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_slice[k][c].w[w];
                    }
                }
            }
            dfs_c54(nav, cnt, ch, nch + nf, nbm, ctx);
        }
        for (int i = 0; i < nf; ++i) {
            int v = forced[i];
            for (int k = 0; k < 4; ++k) cnt[k][g_coord[v][k]]--;
        }
        return;
    }

    /* Branch on first available vertex in best_sav */
    int v = -1;
    int vw = 0, vb = 0;
    for (int w = 0; w < 10; ++w) {
        if (best_sav.w[w]) {
            vw = w;
            vb = __builtin_ctzll(best_sav.w[w]);
            v = (w << 6) + vb;
            break;
        }
    }
    /* Include v */
    int ok = 1;
    for (int k = 0; k < 4; ++k) {
        cnt[k][g_coord[v][k]]++;
        if (cnt[k][g_coord[v][k]] > 5) ok = 0;
    }
    if (ok) {
        bits625 nav = av;
        for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_adj[v].w[w];
        for (int k = 0; k < 4; ++k) {
            int c = g_coord[v][k];
            if (cnt[k][c] == 5) {
                for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_slice[k][c].w[w];
            }
        }
        uint32_t nbm = broken_mask;
        for (int f = 0; f < ctx->n_forb_lin; ++f) {
            const uint8_t *xi = ctx->forb_xi[f];
            int val = (xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
                     + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5;
            if (val != 0) nbm |= (1u << f);
        }
        ch[nch] = v;
        dfs_c54(nav, cnt, ch, nch + 1, nbm, ctx);
    }
    for (int k = 0; k < 4; ++k) cnt[k][g_coord[v][k]]--;

    /* Exclude v */
    bits625 av2 = av;
    av2.w[vw] &= ~(1ULL << vb);
    dfs_c54(av2, cnt, ch, nch, broken_mask, ctx);
}

/* Given n_orbs canonical slice-0 5-ISs in C_5^3 (each 5 vertices x 3 coords),
   run exact Pass 1 (non-fibered: unrestricted) + Pass 2 (fibered: break all
   linear extensions of every 2-coord / 3-coord relation on S_0). */
void run_c54_exhaustive(
    int n_orbs,
    const int *orbs_flat,
    int64_t max_nodes_per_orbit,
    int64_t *out_summary,
    int *out_is_fibered,
    int64_t *out_orb_sols,
    int64_t *out_orb_nodes,
    int *out_orb_trunc,
    int *out_cex_pts,
    double *out_min_maxF
) {
    init_c54();
    int64_t tot_sols_p1 = 0, tot_sols_p2 = 0;
    int64_t tot_rig_p1 = 0, tot_rig_p2 = 0;
    int64_t tot_cex = 0, tot_trunc = 0, n_fib_orbs = 0;
    double global_min_maxF = 25.0;
    int found_cex = 0;
    int saved_cex[25] = {0};

    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) \
        reduction(+:tot_sols_p1,tot_sols_p2,tot_rig_p1,tot_rig_p2,tot_cex,tot_trunc,n_fib_orbs)
    #endif
    for (int oi = 0; oi < n_orbs; ++oi) {
        orb_ctx ctx;
        memset(&ctx, 0, sizeof(ctx));
        ctx.max_nodes = max_nodes_per_orbit;
        ctx.min_maxF = 25.0;

        int s0[5];
        for (int i = 0; i < 5; ++i) {
            int b = orbs_flat[oi * 15 + i * 3 + 0];
            int c = orbs_flat[oi * 15 + i * 3 + 1];
            int d = orbs_flat[oi * 15 + i * 3 + 2];
            s0[i] = b * 25 + c * 5 + d;
        }

        /* Find ALL nonzero linear relations (0, a, b, c) vanishing on S_0 (up to nonzero scalar) */
        int n_rel = 0;
        uint8_t rels[4][3];
        for (int a = 0; a < 5; ++a) {
            for (int b = 0; b < 5; ++b) {
                for (int c = 0; c < 5; ++c) {
                    if (a == 0 && b == 0 && c == 0) continue;
                    /* canonical scalar: first nonzero entry == 1 */
                    int first = (a != 0) ? a : ((b != 0) ? b : c);
                    if (first != 1) continue;
                    int ok = 1;
                    for (int i = 0; i < 5; ++i) {
                        int v = s0[i];
                        int val = (a * g_coord[v][1] + b * g_coord[v][2] + c * g_coord[v][3]) % 5;
                        if (val != 0) { ok = 0; break; }
                    }
                    if (ok && n_rel < 4) {
                        rels[n_rel][0] = (uint8_t)a;
                        rels[n_rel][1] = (uint8_t)b;
                        rels[n_rel][2] = (uint8_t)c;
                        n_rel++;
                    }
                }
            }
        }
        /* For EVERY relation (0, a, b, c) vanishing on S_0, forbid ALL 5 linear extensions (t, a, b, c)! */
        /* Note: we only need 1 independent relation if n_rel >= 1 to detect fiberedness,
           and forbidding ALL 5*n_rel extensions (up to 20) guarantees that ANY 25-IS NOT caught here
           has a full character (t, a, b, c) with |F_I| == 25! */
        for (int r = 0; r < n_rel; ++r) {
            for (int t = 0; t < 5; ++t) {
                if (ctx.n_forb_lin < 20) {
                    ctx.forb_xi[ctx.n_forb_lin][0] = (uint8_t)t;
                    ctx.forb_xi[ctx.n_forb_lin][1] = rels[r][0];
                    ctx.forb_xi[ctx.n_forb_lin][2] = rels[r][1];
                    ctx.forb_xi[ctx.n_forb_lin][3] = rels[r][2];
                    ctx.n_forb_lin++;
                }
            }
        }
        int is_fib = (n_rel > 0) ? 1 : 0;
        out_is_fibered[oi] = is_fib;
        if (is_fib) n_fib_orbs++;

        /* Initialize av = all vertices in x_0 >= 1 non-adj to s0 */
        bits625 av;
        for (int w = 0; w < 10; ++w) av.w[w] = ~0ULL;
        av.w[9] &= ((1ULL << (625 - 9 * 64)) - 1ULL);
        for (int w = 0; w < 10; ++w) av.w[w] &= ~g_slice[0][0].w[w];
        int cnt[4][5] = {{0}};
        cnt[0][0] = 5;
        int ch[25] = {0};
        for (int i = 0; i < 5; ++i) {
            int v = s0[i];
            ch[i] = v;
            for (int w = 0; w < 10; ++w) av.w[w] &= ~g_adj[v].w[w];
            for (int k = 1; k < 4; ++k) cnt[k][g_coord[v][k]]++;
        }
        for (int k = 1; k < 4; ++k) {
            for (int c = 0; c < 5; ++c) {
                if (cnt[k][c] == 5) {
                    for (int w = 0; w < 10; ++w) av.w[w] &= ~g_slice[k][c].w[w];
                }
            }
        }

        dfs_c54(av, cnt, ch, 5, 0u, &ctx);
        out_orb_sols[oi] = ctx.sols;
        out_orb_nodes[oi] = ctx.nodes;
        out_orb_trunc[oi] = ctx.truncated;
        if (is_fib) {
            tot_sols_p2 += ctx.sols;
            tot_rig_p2 += ctx.rig_ok;
        } else {
            tot_sols_p1 += ctx.sols;
            tot_rig_p1 += ctx.rig_ok;
        }
        tot_cex += ctx.cex_cnt;
        tot_trunc += ctx.truncated;
        if (ctx.has_cex) {
            #ifdef _OPENMP
            #pragma omp critical
            #endif
            {
                if (ctx.min_maxF < global_min_maxF) {
                    global_min_maxF = ctx.min_maxF;
                    found_cex = 1;
                    for (int i = 0; i < 25; ++i) saved_cex[i] = ctx.cex_pts[i];
                }
            }
        }
    }

    out_summary[0] = n_orbs;
    out_summary[1] = n_fib_orbs;
    out_summary[2] = tot_sols_p1;
    out_summary[3] = tot_rig_p1;
    out_summary[4] = tot_sols_p2;
    out_summary[5] = tot_rig_p2;
    out_summary[6] = tot_cex;
    out_summary[7] = tot_trunc;
    out_summary[8] = found_cex;
    *out_min_maxF = global_min_maxF;
    for (int i = 0; i < 25; ++i) out_cex_pts[i] = saved_cex[i];
}
"""


def _compile_so(c_code: str, so_path: Path) -> ctypes.CDLL:
    c_path = so_path.with_suffix(".c")
    c_path.write_text(c_code, encoding="utf-8")
    if sys.platform == "darwin":
        cmd = ["cc", "-O3", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)]
    else:
        cmd = ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)]
    subprocess.run(cmd, check=True)
    return ctypes.CDLL(str(so_path))


def _load_txt(p: Path) -> list[list[int]]:
    return [
        [int(x) for x in ln.replace(",", " ").split()]
        for ln in p.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.startswith("#")
    ]


def _load_d6(p: Path) -> list[list[int]]:
    obj = json.loads(p.read_text(encoding="utf-8"))
    return [list(x) for x in obj["points"]]


def _find_c7_sq_I10() -> list[list[int]]:
    pts = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i, u in enumerate(pts):
        for j, v in enumerate(pts):
            if ((u[0] - v[0]) % 7 in (0, 1, 6)) and ((u[1] - v[1]) % 7 in (0, 1, 6)):
                adj[i] |= (1 << j)
    found: list[list[int]] = []

    def dfs(cands: list[int], need: int, ch: list[int]) -> None:
        if found:
            return
        if need == 0:
            found.extend([pts[v][0], pts[v][1]] for v in ch)
            return
        if len(cands) < need:
            return
        for idx in range(len(cands) - need + 1):
            v = cands[idx]
            m = adj[v]
            nxt = [u for u in cands[idx + 1:] if not ((m >> u) & 1)]
            ch.append(v)
            dfs(nxt, need - 1, ch)
            ch.pop()
            if found:
                return

    dfs(list(range(49)), 10, [])
    assert len(found) == 10
    return found


def _pts_to_idx(pts: list[list[int]], q: int) -> list[int]:
    out = []
    for p in pts:
        idx = 0
        pw = 1
        for k, v in enumerate(p):
            idx += (v % q) * pw
            pw *= q
        out.append(idx)
    return out


def _enumerate_c53_slice0_orbs() -> tuple[int, list[list[tuple[int, int, int]]]]:
    """Enumerate ALL canonical orbits of 5-IS in C_5^3 containing (0,0,0),
    modulo Stab_{Aut(C_5^3)}((0,0,0)) = (Z_2)^3 rtimes S_3 (order 48).
    """
    verts = [(a, b, c) for a in range(5) for b in range(5) for c in range(5)]
    idx_of = {v: i for i, v in enumerate(verts)}
    adj = [0] * 125
    for i, u in enumerate(verts):
        m = 0
        for j, v in enumerate(verts):
            if all(((u[k] - v[k]) % 5) in (0, 1, 4) for k in range(3)):
                m |= (1 << j)
        adj[i] = m
    # All 48 stabilizer maps
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    signs = [(sa, sb, sc) for sa in (1, 4) for sb in (1, 4) for sc in (1, 4)]

    def canon(s: list[int]) -> tuple[tuple[int, int, int], ...]:
        pts = [verts[v] for v in s]
        best = None
        for p in perms:
            for sg in signs:
                img = tuple(sorted(((pt[p[0]] * sg[0]) % 5, (pt[p[1]] * sg[1]) % 5, (pt[p[2]] * sg[2]) % 5) for pt in pts))
                if best is None or img < best:
                    best = img
        return best  # type: ignore[return-value]

    cands = [i for i in range(1, 125) if not ((adj[0] >> i) & 1)]
    raw_cnt = 0
    orbs: set[tuple[tuple[int, int, int], ...]] = set()

    def dfs(av_list: list[int], start: int, ch: list[int]) -> None:
        nonlocal raw_cnt
        if len(ch) == 5:
            raw_cnt += 1
            orbs.add(canon(ch))
            return
        need = 5 - len(ch)
        if len(av_list) - start < need:
            return
        for pos in range(start, len(av_list) - need + 1):
            v = av_list[pos]
            m = adj[v]
            nxt = [u for u in av_list[pos + 1:] if not ((m >> u) & 1)]
            if len(nxt) >= need - 1:
                ch.append(v)
                dfs(nxt, 0, ch)
                ch.pop()

    dfs(cands, 0, [0])
    return raw_cnt, [list(o) for o in sorted(orbs)]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-d", type=int, default=8)
    parser.add_argument("--max-nodes", type=int, default=20000000)
    args = parser.parse_args()

    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    tmp_dir = Path(os.environ.get("TMPDIR", str(REPO / "scratch/m93b_run")))
    tmp_dir.mkdir(parents=True, exist_ok=True)

    # Compile C99 kernels
    lib_g = _compile_so(C_GALOIS_ENGINE, tmp_dir / "galois_c7_n8_engine.so")
    lib_g.run_c7_dual_domain.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    lib_g.run_c5_ghost_control.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]

    lib_c = _compile_so(C_C54_EXHAUSTIVE, tmp_dir / "c5_4_exhaustive_rigidity.so")
    lib_c.run_c54_exhaustive.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double),
    ]

    # Run C_7^{1..max_d}
    pts_map: dict[int, list[list[int]]] = {
        1: [[0], [2], [4]],
        2: _find_c7_sq_I10(),
        3: _load_txt(SEED_D3),
        4: _load_txt(SEED_D4),
        5: _load_txt(SEED_D5),
        6: _load_d6(SEED_D6),
        7: _load_txt(SEED_D7),
        8: _load_txt(SEED_D8),
    }
    pi = math.pi
    u1 = 1.0 / (2.0 * math.cos(pi / 7.0))
    vt7 = 7.0 / (1.0 + 2.0 * u1)
    tau7 = (1.0 + 2.0 * (1.0 / (2.0 * math.cos(3.0 * pi / 7.0))) * math.cos(2.0 * pi / 7.0)) / (1.0 + 2.0 / (2.0 * math.cos(3.0 * pi / 7.0)))

    c7_results = []
    for d in range(1, args.max_d + 1):
        pts = pts_map[d]
        M = len(pts)
        idxs = _pts_to_idx(pts, 7)
        arr_idx = (ctypes.c_int64 * M)(*idxs)
        stats = (ctypes.c_double * 24)()
        cnts = (ctypes.c_int64 * 8)()
        hist7 = (ctypes.c_int64 * 7)()
        hist8 = (ctypes.c_int64 * 8)()
        td = time.time()
        lib_g.run_c7_dual_domain(d, M, arr_idx, stats, cnts, hist7, hist8)
        dt = time.time() - td
        N = int(cnts[0])
        outside = N - M
        dc_u1, u1_nz = float(stats[0]), float(stats[1])
        u1_2xi = float(stats[2])
        dc_u2, u2_pos, u2_neg = float(stats[3]), float(stats[4]), float(stats[5])
        dc_u3, u3_pos, u3_neg = float(stats[12]), float(stats[13]), float(stats[14])
        v1_sq_fft, v1_sq_phys = float(stats[17]), float(stats[18])
        # Rényi-2 KL deficit D_2(p_I || Unif) / d = log(N * sum v1^2 / (sum v1)^2) / d
        sum_v1 = ((7.0 / vt7) ** d) * M
        d2_kl = math.log((N * v1_sq_fft) / (sum_v1 * sum_v1)) / d
        log_gap = math.log(vt7 / (M ** (1.0 / d)))
        row = {
            "d": d, "M": M, "N": N, "outside": outside, "elapsed_s": round(dt, 4),
            "parseval_u1_err": abs((dc_u1 + u1_nz) - 1.0),
            "parseval_u2_err": abs((dc_u2 + u2_pos - u2_neg) - 1.0),
            "parseval_u3_err": abs((dc_u3 + u3_pos - u3_neg) - 1.0),
            "dc_u1_over_M": dc_u1, "u1_nz_over_M": u1_nz,
            "u1_2xi_odd_k3_over_M": u1_2xi,
            "u1_2xi_frac_of_nz": (u1_2xi / u1_nz) if u1_nz > 0 else 0.0,
            "dc_u2_over_M": dc_u2, "u2_pos_nz_over_M": u2_pos, "u2_neg_nz_over_M": u2_neg,
            "u2_neg_avg_k1": float(stats[6]), "u2_neg_avg_k3": float(stats[7]),
            "u2_neg_frac_k3_eq_1": float(stats[8]),
            "max_absF_over_M_neg_u2": float(stats[9]),
            "max_absF_over_M_neg_u2_k3_eq_1": float(stats[10]),
            "max_absF_over_M_all_nz": float(stats[11]),
            "crosses_tau7": float(stats[9]) < tau7,
            "dc_u3_over_M": dc_u3, "u3_pos_nz_over_M": u3_pos, "u3_neg_nz_over_M": u3_neg,
            "u3_pos_avg_k2": float(stats[15]), "u3_pos_avg_k3": float(stats[16]),
            "v1_sq_fft": v1_sq_fft, "v1_sq_phys": v1_sq_phys,
            "v1_sq_rel_err": abs(v1_sq_fft - v1_sq_phys) / max(v1_sq_fft, 1.0),
            "D2_KL_per_d": d2_kl, "lovasz_log_gap": log_gap,
            "D2_over_gap": (d2_kl / log_gap) if log_gap > 0 else 0.0,
            "v1_I_abs_err": float(stats[22]),
            "v1_min_abs_m1_outside": float(stats[19]),
            "v1_max_outside": float(stats[20]),
            "v1_min_outside": float(stats[21]),
            "hit_I_7": int(cnts[1]), "hit_I_8": int(cnts[2]),
            "ghost7_cnt": int(cnts[3]), "ghost7_density": int(cnts[3]) / outside,
            "ghost8_cnt": int(cnts[4]), "ghost8_density": int(cnts[4]) / outside,
            "joint56_cnt": int(cnts[5]), "joint56_density": int(cnts[5]) / outside,
            "holes_v1_eq_0": int(cnts[6]),
            "frac_v1_gt_1_outside": int(cnts[7]) / outside,
            "hist7_outside": [int(hist7[k]) for k in range(7)],
            "hist8_outside": [int(hist8[k]) for k in range(8)],
        }
        c7_results.append(row)
        print(
            f"  C7^{d} M={M} ({dt:.3f}s): neg_u2/M={u2_neg:.3f} avg(k1,k3)=({row['u2_neg_avg_k1']:.2f},{row['u2_neg_avg_k3']:.2f}) "
            f"maxF/M={row['max_absF_over_M_neg_u2']:.4f} 2xi%={100*row['u1_2xi_frac_of_nz']:.1f}% "
            f"g7={row['ghost7_density']:.4f} g8={row['ghost8_density']:.4f} j56={row['joint56_density']:.4f} "
            f"D2/d={d2_kl:.5f} holes={row['holes_v1_eq_0']}",
            flush=True,
        )

    # C_5 controls (ramified-5 & inert-2 F_4 => 100% ghosts!)
    c5_controls = {}
    c5_sets = {
        "C5_2_I5": [[u, (2 * u) % 5] for u in range(5)],
        "C5_4_prod": [[u, (2 * u) % 5, v, (2 * v) % 5] for u in range(5) for v in range(5)],
        "C5_4_keyed_flat": [[u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5] for u in range(5) for v in range(5)],
    }
    for name, pts in c5_sets.items():
        M = len(pts)
        arr_idx = (ctypes.c_int64 * M)(*_pts_to_idx(pts, 5))
        oc = (ctypes.c_int64 * 5)()
        lib_g.run_c5_ghost_control(len(pts[0]), M, arr_idx, oc)
        N, h5, h4, g5, g4 = [int(x) for x in oc]
        outside = N - M
        assert h5 == M and h4 == M and g5 == outside and g4 == outside
        c5_controls[name] = {
            "d": len(pts[0]), "M": M, "N": N, "outside": outside,
            "hit_I_5": h5, "hit_I_4": h4,
            "ghost5_cnt": g5, "ghost5_density": g5 / outside,
            "ghost4_cnt": g4, "ghost4_density": g4 / outside,
        }

    # Kernel 2: 100% Exhaustive C_5^4 Rigidity
    tc = time.time()
    raw_s0, orbs = _enumerate_c53_slice0_orbs()
    n_orbs = len(orbs)
    flat = []
    for o in orbs:
        for pt in o:
            flat.extend(pt)
    arr_flat = (ctypes.c_int * len(flat))(*flat)
    summary = (ctypes.c_int64 * 9)()
    is_fib = (ctypes.c_int * n_orbs)()
    orb_sols = (ctypes.c_int64 * n_orbs)()
    orb_nodes = (ctypes.c_int64 * n_orbs)()
    orb_trunc = (ctypes.c_int * n_orbs)()
    cex_pts = (ctypes.c_int * 25)()
    min_maxF = ctypes.c_double(25.0)
    lib_c.run_c54_exhaustive(
        n_orbs, arr_flat, args.max_nodes, summary, is_fib, orb_sols, orb_nodes, orb_trunc, cex_pts, ctypes.byref(min_maxF)
    )
    dt_c = time.time() - tc
    trunc_list = [i for i in range(n_orbs) if int(orb_trunc[i]) != 0]
    cex_decoded = []
    if int(summary[8]) != 0:
        for i in range(25):
            v = int(cex_pts[i])
            cex_decoded.append([(v // 125) % 5, (v // 25) % 5, (v // 5) % 5, v % 5])
    c54_rig = {
        "raw_slice0_5IS_with_0": raw_s0,
        "canonical_slice0_orbs": int(summary[0]),
        "fibered_orbs": int(summary[1]),
        "nonfibered_orbs": int(summary[0] - summary[1]),
        "max_nodes_per_orbit": args.max_nodes,
        "elapsed_s": round(dt_c, 4),
        "p1_nonfib_sols": int(summary[2]),
        "p1_nonfib_rig_ok": int(summary[3]),
        "p2_fib_extra_sols": int(summary[4]),
        "p2_fib_extra_rig_ok": int(summary[5]),
        "cex_count": int(summary[6]),
        "truncated_orbits_count": int(summary[7]),
        "truncated_orbit_indices": trunc_list[:20],
        "found_cex": bool(int(summary[8])),
        "global_min_maxF": float(min_maxF.value),
        "cex_witness": cex_decoded,
        "top_5_node_orbits": sorted(
            [
                {"orb_idx": i, "fib": int(is_fib[i]), "sols": int(orb_sols[i]), "nodes": int(orb_nodes[i]), "trunc": int(orb_trunc[i])}
                for i in range(n_orbs)
            ],
            key=lambda x: x["nodes"],
            reverse=True,
        )[:5],
    }
    print(
        f"  C5^4 EXHAUSTIVE ({dt_c:.3f}s): raw_S0={raw_s0} orbs={n_orbs} (fib={c54_rig['fibered_orbs']}, nonfib={c54_rig['nonfibered_orbs']}) "
        f"p1_sols={c54_rig['p1_nonfib_sols']} p2_sols={c54_rig['p2_fib_extra_sols']} "
        f"cex={c54_rig['cex_count']} trunc={c54_rig['truncated_orbits_count']} min_maxF={c54_rig['global_min_maxF']:.6f}",
        flush=True,
    )

    out = {
        "ast": ast_info,
        "elapsed_s": round(time.time() - t0, 4),
        "tau7": tau7,
        "c7_dual_domain": c7_results,
        "c5_ghost_controls": c5_controls,
        "c5_4_exhaustive_rigidity": c54_rig,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"m93b DONE in {out['elapsed_s']:.3f}s | AST={ast_info['nodes']} nodes / {ast_info['violations']} viol")


if __name__ == "__main__":
    main()
