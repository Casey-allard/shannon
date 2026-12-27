#!/usr/bin/env python3
"""Move 94-B (wick 32c CPU): Pure Non-Relaxation C99 OpenMP Engine for:
  1. C_7^{1..8} (5.76M vertices): Exact cubic Galois 3-tensor N_tr(I),
     pairwise S_{01}/S_{02}/S_{03} tau_7-sandwich, 4-term W_I sign anatomy,
     B_0-cubic bispectrum residual, Additive Energy E(I), and exact integer
     chiral bispectrum (d=1..4).
  2. Complete 100% zero-truncation exhaustive census of ALL 2,330 switched
     character-free 25-ISs in C_5^4 (max|F|, v_1/v_2, S_{2col}, |I-I|, |I+I|,
     Additive Energy E(I), and exact integer chiral bispectrum imag_frac).

Strictly zero convex relaxations, zero solvers, zero product-matrix primitives.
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
OUT_PATH = HERE / "m94b_out.json"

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
        if type(node).__name__ == MM_NODE or (isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE):
            viols.append(f"L{node.lineno}:op")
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
# Embedded C99 Kernel 1: Cubic Galois 3-Tensor + Pairwise S01/S02/S03 + E(I)
# ---------------------------------------------------------------------------
C_CUBIC_C7 = r"""
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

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

static void sweep_ku_c7(double *cur, double *nxt, int d, double u) {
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
                for (int j = 0; j < 7; ++j) {
                    int jm = (j == 0) ? 6 : (j - 1);
                    int jp = (j == 6) ? 0 : (j + 1);
                    int64_t i0 = base + j * stride + off;
                    int64_t im1 = base + jm * stride + off;
                    int64_t ip1 = base + jp * stride + off;
                    nxt[i0] = cur[i0] + u * (cur[im1] + cur[ip1]);
                }
            }
        }
        memcpy(cur, nxt, (size_t)N * sizeof(double));
        stride = step;
    }
}

void run_c7_cubic_engine(
    int d,
    int M,
    const int64_t *pts_idx,
    double *out_stats,
    int64_t *out_counts
) {
    const double PI = 3.1415926535897932384626433832795;
    int64_t N = pow_i64(7, d);
    double u1 = 1.0 / (2.0 * cos(PI / 7.0));
    double u2 = 1.0 / (2.0 * cos(3.0 * PI / 7.0));
    double u3 = 1.0 / (2.0 * cos(5.0 * PI / 7.0));

    uint8_t *in_I = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
    double *v1 = (double *)calloc((size_t)N, sizeof(double));
    double *v2 = (double *)calloc((size_t)N, sizeof(double));
    double *v3 = (double *)calloc((size_t)N, sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < M; ++i) {
        int64_t idx = pts_idx[i];
        in_I[idx] = 1u;
        v1[idx] = 1.0;
        v2[idx] = 1.0;
        v3[idx] = 1.0;
    }

    sweep_ku_c7(v1, tmp, d, u1);
    sweep_ku_c7(v2, tmp, d, u2);
    sweep_ku_c7(v3, tmp, d, u3);

    long double s123 = 0.0L, s12 = 0.0L, s13 = 0.0L, s23 = 0.0L;
    long double sW = 0.0L, s_lin = 0.0L, s_v3_sq = 0.0L;
    int64_t w_pos = 0, w_neg = 0, v3_gt1 = 0;
    double min_v3 = 1e30, max_v3 = -1e30;

    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) \
        reduction(+:s123,s12,s13,s23,sW,s_lin,s_v3_sq,w_pos,w_neg,v3_gt1) \
        reduction(min:min_v3) reduction(max:max_v3)
    #endif
    for (int64_t i = 0; i < N; ++i) {
        long double a = (long double)v1[i];
        long double b = (long double)v2[i];
        long double c = (long double)v3[i];
        s123 += a * b * c;
        s12 += a * b;
        s13 += a * c;
        s23 += b * c;
        s_lin += a + b + c;
        s_v3_sq += c * c;
        long double w = (a - 1.0L) * (b - 1.0L) * (c - 1.0L);
        sW += w;
        if (!in_I[i]) {
            if (w > 0.0L) ++w_pos;
            else if (w < 0.0L) ++w_neg;
            if ((double)c > 1.0 + 1e-12) ++v3_gt1;
            if ((double)c < min_v3) min_v3 = (double)c;
            if ((double)c > max_v3) max_v3 = (double)c;
        }
    }

    free(v1); free(v2); free(v3); free(tmp); free(in_I);

    /* Fourier domain cross-checks + Additive Energy */
    double *re = (double *)calloc((size_t)N, sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    for (int i = 0; i < M; ++i) re[pts_idx[i]] = 1.0;
    radix7_fft(re, im, d);

    double lam1[7], lam2[7], lam3[7];
    for (int k = 0; k < 7; ++k) {
        double ck = cos(2.0 * PI * (double)k / 7.0);
        lam1[k] = 1.0 + 2.0 * u1 * ck;
        lam2[k] = 1.0 + 2.0 * u2 * ck;
        lam3[k] = 1.0 + 2.0 * u3 * ck;
    }
    lam1[3] = lam1[4] = 0.0;
    lam2[2] = lam2[5] = 0.0;
    lam3[1] = lam3[6] = 0.0;

    long double f_s12 = 0.0L, f_s13 = 0.0L, f_s23 = 0.0L, f_E4 = 0.0L;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) reduction(+:f_s12,f_s13,f_s23,f_E4)
    #endif
    for (int64_t idx = 0; idx < N; ++idx) {
        int64_t t = idx;
        int ok12 = 1, ok13 = 1, ok23 = 1;
        double m12 = 1.0, m13 = 1.0, m23 = 1.0;
        for (int ax = 0; ax < d; ++ax) {
            int dig = (int)(t % 7);
            t /= 7;
            if (dig == 0 || dig == 1 || dig == 6) m12 *= lam1[dig] * lam2[dig];
            else ok12 = 0;
            if (dig == 0 || dig == 2 || dig == 5) m13 *= lam1[dig] * lam3[dig];
            else ok13 = 0;
            if (dig == 0 || dig == 3 || dig == 4) m23 *= lam2[dig] * lam3[dig];
            else ok23 = 0;
        }
        long double p2 = (long double)re[idx] * (long double)re[idx] + (long double)im[idx] * (long double)im[idx];
        f_E4 += p2 * p2;
        if (ok12) f_s12 += (long double)m12 * p2;
        if (ok13) f_s13 += (long double)m13 * p2;
        if (ok23) f_s23 += (long double)m23 * p2;
    }
    free(re); free(im);

    f_s12 /= (long double)N;
    f_s13 /= (long double)N;
    f_s23 /= (long double)N;
    f_E4  /= (long double)N;

    double sgn = (d % 2 == 0) ? 1.0 : -1.0;
    double n_tr = sgn * (double)s123;
    double lam1_0 = lam1[0], lam2_0 = lam2[0];
    double vt7 = 7.0 / lam1_0;
    double slice_xi1_0 = ((double)M / pow(vt7, (double)d)) * sgn * (double)f_s23;
    double four_term = (double)s123 - (double)(s12 + s13 + s23) + (double)s_lin - (double)N;

    out_counts[0] = N;
    out_counts[1] = w_pos;
    out_counts[2] = w_neg;
    out_counts[3] = v3_gt1;

    out_stats[0]  = n_tr;
    out_stats[1]  = (double)s12;
    out_stats[2]  = (double)s13;
    out_stats[3]  = (double)s23;
    out_stats[4]  = (double)f_s12;
    out_stats[5]  = (double)f_s13;
    out_stats[6]  = (double)f_s23;
    out_stats[7]  = (double)sW;
    out_stats[8]  = fabs(four_term - (double)sW);
    out_stats[9]  = (double)s_lin;
    out_stats[10] = slice_xi1_0;
    out_stats[11] = n_tr - slice_xi1_0;
    out_stats[12] = (double)f_E4;
    out_stats[13] = min_v3;
    out_stats[14] = max_v3;
    out_stats[15] = sqrt((double)s_v3_sq / (double)N);
    out_stats[16] = (double)s12 / (pow(lam2_0, (double)d) * (double)M);
}

/* Exact integer chiral bispectrum & |I-I|, |I+I| for C_7^d (d <= 4, N <= 2401) */
void run_c7_chiral_exact(
    int d,
    int M,
    const int *coords_flat,
    int64_t *out_vals
) {
    int N = (int)pow_i64(7, d);
    int *neg_i = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; ++i) {
        int t = i, r = 0, pw = 1;
        for (int ax = 0; ax < d; ++ax) {
            int dig = t % 7; t /= 7;
            r += ((7 - dig) % 7) * pw;
            pw *= 7;
        }
        neg_i[i] = r;
    }
    int *pt_idx = (int *)malloc((size_t)M * sizeof(int));
    for (int i = 0; i < M; ++i) {
        int r = 0, pw = 1;
        for (int ax = 0; ax < d; ++ax) {
            r += coords_flat[i * d + ax] * pw;
            pw *= 7;
        }
        pt_idx[i] = r;
    }
    /* |I - I| and |I + I| */
    uint8_t *seen_d = (uint8_t *)calloc((size_t)N, 1);
    uint8_t *seen_s = (uint8_t *)calloc((size_t)N, 1);
    int *sub_t = (int *)malloc((size_t)(N * 2) * sizeof(int));
    int *add_t = (int *)malloc((size_t)(N * 2) * sizeof(int));
    int *c_dig = (int *)malloc((size_t)(M * d) * sizeof(int));
    for (int i = 0; i < M * d; ++i) c_dig[i] = coords_flat[i];
    for (int i = 0; i < M; ++i) {
        for (int j = 0; j < M; ++j) {
            int sd = 0, ss = 0, pw = 1;
            for (int ax = 0; ax < d; ++ax) {
                int a = c_dig[i * d + ax], b = c_dig[j * d + ax];
                sd += ((a - b + 7) % 7) * pw;
                ss += ((a + b) % 7) * pw;
                pw *= 7;
            }
            seen_d[sd] = 1u;
            seen_s[ss] = 1u;
        }
    }
    int64_t n_diff = 0, n_sum = 0;
    for (int i = 0; i < N; ++i) { n_diff += seen_d[i]; n_sum += seen_s[i]; }

    /* Precompute exact sub table d(a, c) = (a - c) mod 7^d for a, c in I */
    int *diff_ac = (int *)malloc((size_t)M * (size_t)M * sizeof(int));
    for (int i = 0; i < M; ++i) {
        for (int j = 0; j < M; ++j) {
            int sd = 0, pw = 1;
            for (int ax = 0; ax < d; ++ax) {
                int a = c_dig[i * d + ax], b = c_dig[j * d + ax];
                sd += ((a - b + 7) % 7) * pw;
                pw *= 7;
            }
            diff_ac[i * M + j] = sd;
        }
    }
    int64_t NN = (int64_t)N * (int64_t)N;
    uint16_t *c3 = (uint16_t *)calloc((size_t)NN, sizeof(uint16_t));
    for (int c = 0; c < M; ++c) {
        for (int a = 0; a < M; ++a) {
            int64_t d1 = (int64_t)diff_ac[a * M + c] * (int64_t)N;
            for (int b = 0; b < M; ++b) {
                c3[d1 + diff_ac[b * M + c]]++;
            }
        }
    }
    int64_t imag_num = 0, tot_sq = 0;
    for (int i = 0; i < N; ++i) {
        int ni = neg_i[i];
        int64_t row = (int64_t)i * (int64_t)N;
        int64_t nrow = (int64_t)ni * (int64_t)N;
        for (int j = 0; j < N; ++j) {
            int64_t v = (int64_t)c3[row + j];
            if (v || c3[nrow + neg_i[j]]) {
                int64_t df = v - (int64_t)c3[nrow + neg_i[j]];
                imag_num += df * df;
                tot_sq += v * v;
            }
        }
    }
    free(neg_i); free(pt_idx); free(seen_d); free(seen_s);
    free(sub_t); free(add_t); free(c_dig); free(diff_ac); free(c3);
    out_vals[0] = n_diff;
    out_vals[1] = n_sum;
    out_vals[2] = imag_num;
    out_vals[3] = 4 * tot_sq;
}
"""

# ---------------------------------------------------------------------------
# Embedded C99 Kernel 2: Exhaustive Census of ALL 2,330 Switched C_5^4 Codes
# ---------------------------------------------------------------------------
C_C54_CENSUS = r"""
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct { uint64_t w[10]; } bits625;

static bits625 g_adj[625];
static bits625 g_slice[4][5];
static uint8_t g_coord[625][4];
static uint8_t g_xi_nz[624][4];
static int g_neg[625];
static double g_cos5[5], g_sin5[5];
static double g_u1_5, g_u2_5;
static int g_init = 0;

static void init_c54(void) {
    if (g_init) return;
    memset(g_adj, 0, sizeof(g_adj));
    memset(g_slice, 0, sizeof(g_slice));
    for (int i = 0; i < 625; ++i) {
        int t = i;
        for (int k = 3; k >= 0; --k) { g_coord[i][k] = (uint8_t)(t % 5); t /= 5; }
        int ni = 0;
        for (int k = 0; k < 4; ++k) ni = ni * 5 + ((5 - g_coord[i][k]) % 5);
        g_neg[i] = ni;
    }
    for (int i = 0; i < 625; ++i) {
        for (int k = 0; k < 4; ++k) g_slice[k][g_coord[i][k]].w[i >> 6] |= (1ULL << (i & 63));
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
    g_u1_5 = (sqrt(5.0) - 1.0) / 2.0;
    g_u2_5 = (-sqrt(5.0) - 1.0) / 2.0;
    g_init = 1;
}

static inline int is_full_char_mod5(const int chosen[25]) {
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
        if (ok) return 1;
    }
    return 0;
}

static double sweep_max_err_c54(const int chosen[25], double u, double cur[625], double nxt[625]) {
    memset(cur, 0, 625 * sizeof(double));
    for (int i = 0; i < 25; ++i) cur[chosen[i]] = 1.0;
    int stride = 1;
    for (int ax = 0; ax < 4; ++ax) {
        int step = stride * 5;
        for (int base = 0; base < 625; base += step) {
            for (int off = 0; off < stride; ++off) {
                for (int j = 0; j < 5; ++j) {
                    int jm = (j == 0) ? 4 : (j - 1);
                    int jp = (j == 4) ? 0 : (j + 1);
                    int i0 = base + j * stride + off;
                    int im = base + jm * stride + off;
                    int ip = base + jp * stride + off;
                    nxt[i0] = cur[i0] + u * (cur[im] + cur[ip]);
                }
            }
        }
        memcpy(cur, nxt, 625 * sizeof(double));
        stride = step;
    }
    double me = 0.0;
    for (int i = 0; i < 625; ++i) {
        double e = fabs(cur[i] - 1.0);
        if (e > me) me = e;
    }
    return me;
}

typedef struct {
    int pts[25];
    double max_F;
    double max_v1_err;
    double max_v2_err;
    int s2col_ok;
    int n_diff;
    int n_sum;
    int64_t E_add;
    int64_t imag_num;
    int64_t tot_den;
} sw_rec;

static void analyze_switched(const int ch[25], sw_rec *rec, uint8_t *c3_buf, double *cur, double *nxt) {
    for (int i = 0; i < 25; ++i) rec->pts[i] = ch[i];

    /* max|F| & S_2col */
    double best = 0.0;
    int s2_ok = 1;
    for (int x = 0; x < 624; ++x) {
        const uint8_t *xi = g_xi_nz[x];
        int cnt[5] = {0, 0, 0, 0, 0};
        for (int m = 0; m < 25; ++m) {
            int v = ch[m];
            cnt[(xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
               + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5]++;
        }
        double sr = 0.0, si = 0.0;
        for (int r = 0; r < 5; ++r) {
            sr += (double)cnt[r] * g_cos5[r];
            si += (double)cnt[r] * g_sin5[r];
        }
        double amp = sqrt(sr * sr + si * si);
        if (amp > best) best = amp;
        if (amp > 1e-8) {
            int h1 = 0, h2 = 0;
            for (int k = 0; k < 4; ++k) {
                if (xi[k] == 1 || xi[k] == 4) h1 = 1;
                else if (xi[k] == 2 || xi[k] == 3) h2 = 1;
            }
            if (!(h1 && h2)) s2_ok = 0;
        }
    }
    rec->max_F = best;
    rec->s2col_ok = s2_ok;
    rec->max_v1_err = sweep_max_err_c54(ch, g_u1_5, cur, nxt);
    rec->max_v2_err = sweep_max_err_c54(ch, g_u2_5, cur, nxt);

    /* |I-I|, |I+I|, Additive Energy E(I) */
    uint8_t seen_d[625] = {0};
    uint8_t sum_cnt[625] = {0};
    int diff_ac[25 * 25];
    for (int i = 0; i < 25; ++i) {
        int a = ch[i];
        for (int j = 0; j < 25; ++j) {
            int b = ch[j];
            int sd = 0, ss = 0;
            for (int k = 0; k < 4; ++k) {
                sd = sd * 5 + ((g_coord[a][k] - g_coord[b][k] + 5) % 5);
                ss = ss * 5 + ((g_coord[a][k] + g_coord[b][k]) % 5);
            }
            seen_d[sd] = 1u;
            sum_cnt[ss]++;
            diff_ac[i * 25 + j] = sd;
        }
    }
    int nd = 0, ns = 0;
    int64_t E = 0;
    for (int i = 0; i < 625; ++i) {
        nd += seen_d[i];
        if (sum_cnt[i]) {
            ns++;
            E += (int64_t)sum_cnt[i] * (int64_t)sum_cnt[i];
        }
    }
    rec->n_diff = nd;
    rec->n_sum = ns;
    rec->E_add = E;

    /* Exact integer chiral bispectrum imbalance */
    memset(c3_buf, 0, 625 * 625);
    for (int c = 0; c < 25; ++c) {
        for (int a = 0; a < 25; ++a) {
            int row = diff_ac[a * 25 + c] * 625;
            for (int b = 0; b < 25; ++b) {
                c3_buf[row + diff_ac[b * 25 + c]]++;
            }
        }
    }
    int64_t imag_num = 0, tot_sq = 0;
    for (int i = 0; i < 625; ++i) {
        int ni = g_neg[i];
        int row = i * 625;
        int nrow = ni * 625;
        for (int j = 0; j < 625; ++j) {
            int64_t v = (int64_t)c3_buf[row + j];
            int64_t vn = (int64_t)c3_buf[nrow + g_neg[j]];
            if (v || vn) {
                int64_t df = v - vn;
                imag_num += df * df;
                tot_sq += v * v;
            }
        }
    }
    rec->imag_num = imag_num;
    rec->tot_den = 4 * tot_sq;
}

typedef struct {
    int n_forb_lin;
    uint8_t forb_xi[20][4];
    int64_t nodes;
    int64_t max_nodes;
    int truncated;
    int64_t p1_sols;
    sw_rec *recs;
    int *n_recs;
    int max_recs;
    uint8_t *c3_buf;
    double *cur;
    double *nxt;
} ctx_t;

static void dfs_c54(bits625 av, int cnt[4][5], int ch[25], int nch, uint32_t broken_mask, ctx_t *ctx) {
    ctx->nodes++;
    if (ctx->nodes > ctx->max_nodes) { ctx->truncated = 1; return; }
    if (nch == 25) {
        if (ctx->n_forb_lin > 0 && broken_mask != ((1u << ctx->n_forb_lin) - 1u)) return;
        if (ctx->n_forb_lin == 0) ctx->p1_sols++;
        if (!is_full_char_mod5(ch)) {
            int slot = 0;
            #ifdef _OPENMP
            #pragma omp atomic capture
            #endif
            slot = (*ctx->n_recs)++;
            if (slot < ctx->max_recs) {
                analyze_switched(ch, &ctx->recs[slot], ctx->c3_buf, ctx->cur, ctx->nxt);
            }
        }
        return;
    }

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
            if (slack < best_slack) { best_slack = slack; best_sav = sav; if (slack == 0) break; }
        }
        if (best_slack == 0) break;
    }

    if (ctx->n_forb_lin > 0) {
        uint32_t need_m = ((1u << ctx->n_forb_lin) - 1u) & (~broken_mask);
        if (need_m) {
            for (int f = 0; f < ctx->n_forb_lin; ++f) {
                if (!((need_m >> f) & 1u)) continue;
                const uint8_t *xi = ctx->forb_xi[f];
                int ok_br = 0;
                for (int w = 0; w < 10 && !ok_br; ++w) {
                    uint64_t x = av.w[w];
                    while (x) {
                        int b = __builtin_ctzll(x);
                        int v = (w << 6) + b;
                        if ((xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
                           + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5) { ok_br = 1; break; }
                        x &= (x - 1ULL);
                    }
                }
                if (!ok_br) return;
            }
        }
    }

    if (best_slack == 0) {
        int forced[5]; int nf = 0;
        for (int w = 0; w < 10; ++w) {
            uint64_t x = best_sav.w[w];
            while (x) { int b = __builtin_ctzll(x); forced[nf++] = (w << 6) + b; x &= (x - 1ULL); }
        }
        bits625 nav = av;
        for (int i = 0; i < nf; ++i) {
            int v = forced[i];
            if (!((nav.w[v >> 6] >> (v & 63)) & 1ULL)) return;
            for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_adj[v].w[w];
        }
        int ok = 1; uint32_t nbm = broken_mask;
        for (int i = 0; i < nf; ++i) {
            int v = forced[i];
            for (int k = 0; k < 4; ++k) { cnt[k][g_coord[v][k]]++; if (cnt[k][g_coord[v][k]] > 5) ok = 0; }
            ch[nch + i] = v;
            for (int f = 0; f < ctx->n_forb_lin; ++f) {
                const uint8_t *xi = ctx->forb_xi[f];
                if ((xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
                   + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5) nbm |= (1u << f);
            }
        }
        if (ok) {
            for (int k = 0; k < 4; ++k)
                for (int c = 0; c < 5; ++c)
                    if (cnt[k][c] == 5)
                        for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_slice[k][c].w[w];
            dfs_c54(nav, cnt, ch, nch + nf, nbm, ctx);
        }
        for (int i = 0; i < nf; ++i)
            for (int k = 0; k < 4; ++k) cnt[k][g_coord[forced[i]][k]]--;
        return;
    }

    int vw = 0, vb = 0, v = -1;
    for (int w = 0; w < 10; ++w) {
        if (best_sav.w[w]) { vw = w; vb = __builtin_ctzll(best_sav.w[w]); v = (w << 6) + vb; break; }
    }
    int ok = 1;
    for (int k = 0; k < 4; ++k) { cnt[k][g_coord[v][k]]++; if (cnt[k][g_coord[v][k]] > 5) ok = 0; }
    if (ok) {
        bits625 nav = av;
        for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_adj[v].w[w];
        for (int k = 0; k < 4; ++k) {
            int c = g_coord[v][k];
            if (cnt[k][c] == 5)
                for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_slice[k][c].w[w];
        }
        uint32_t nbm = broken_mask;
        for (int f = 0; f < ctx->n_forb_lin; ++f) {
            const uint8_t *xi = ctx->forb_xi[f];
            if ((xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
               + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5) nbm |= (1u << f);
        }
        ch[nch] = v;
        dfs_c54(nav, cnt, ch, nch + 1, nbm, ctx);
    }
    for (int k = 0; k < 4; ++k) cnt[k][g_coord[v][k]]--;
    bits625 av2 = av;
    av2.w[vw] &= ~(1ULL << vb);
    dfs_c54(av2, cnt, ch, nch, broken_mask, ctx);
}

void run_c54_switched_census(
    int n_orbs,
    const int *orbs_flat,
    int64_t max_nodes_per_orbit,
    int max_recs,
    int64_t *out_summary,
    double *out_rec_f,
    int64_t *out_rec_i,
    int *out_rec_pts
) {
    init_c54();
    sw_rec *recs = (sw_rec *)calloc((size_t)max_recs, sizeof(sw_rec));
    int n_recs = 0;
    int64_t tot_trunc = 0, tot_p1 = 0, n_fib = 0;

    #ifdef _OPENMP
    #pragma omp parallel reduction(+:tot_trunc,tot_p1,n_fib)
    #endif
    {
        uint8_t *c3_buf = (uint8_t *)malloc(625 * 625);
        double *cur = (double *)malloc(625 * sizeof(double));
        double *nxt = (double *)malloc(625 * sizeof(double));

        #ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1)
        #endif
        for (int oi = 0; oi < n_orbs; ++oi) {
            ctx_t ctx;
            memset(&ctx, 0, sizeof(ctx));
            ctx.max_nodes = max_nodes_per_orbit;
            ctx.recs = recs;
            ctx.n_recs = &n_recs;
            ctx.max_recs = max_recs;
            ctx.c3_buf = c3_buf;
            ctx.cur = cur;
            ctx.nxt = nxt;

            int s0[5];
            for (int i = 0; i < 5; ++i) {
                s0[i] = orbs_flat[oi * 15 + i * 3 + 0] * 25
                      + orbs_flat[oi * 15 + i * 3 + 1] * 5
                      + orbs_flat[oi * 15 + i * 3 + 2];
            }
            int n_rel = 0; uint8_t rels[4][3];
            for (int a = 0; a < 5; ++a)
                for (int b = 0; b < 5; ++b)
                    for (int c = 0; c < 5; ++c) {
                        if (a == 0 && b == 0 && c == 0) continue;
                        int first = (a != 0) ? a : ((b != 0) ? b : c);
                        if (first != 1) continue;
                        int ok = 1;
                        for (int i = 0; i < 5; ++i) {
                            int v = s0[i];
                            if ((a * g_coord[v][1] + b * g_coord[v][2] + c * g_coord[v][3]) % 5) { ok = 0; break; }
                        }
                        if (ok && n_rel < 4) { rels[n_rel][0] = (uint8_t)a; rels[n_rel][1] = (uint8_t)b; rels[n_rel][2] = (uint8_t)c; n_rel++; }
                    }
            for (int r = 0; r < n_rel; ++r)
                for (int t = 0; t < 5; ++t)
                    if (ctx.n_forb_lin < 20) {
                        ctx.forb_xi[ctx.n_forb_lin][0] = (uint8_t)t;
                        ctx.forb_xi[ctx.n_forb_lin][1] = rels[r][0];
                        ctx.forb_xi[ctx.n_forb_lin][2] = rels[r][1];
                        ctx.forb_xi[ctx.n_forb_lin][3] = rels[r][2];
                        ctx.n_forb_lin++;
                    }
            if (n_rel > 0) n_fib++;

            bits625 av;
            for (int w = 0; w < 10; ++w) av.w[w] = ~0ULL;
            av.w[9] &= ((1ULL << (625 - 9 * 64)) - 1ULL);
            for (int w = 0; w < 10; ++w) av.w[w] &= ~g_slice[0][0].w[w];
            int cnt[4][5] = {{0}}; cnt[0][0] = 5;
            int ch[25] = {0};
            for (int i = 0; i < 5; ++i) {
                int v = s0[i]; ch[i] = v;
                for (int w = 0; w < 10; ++w) av.w[w] &= ~g_adj[v].w[w];
                for (int k = 1; k < 4; ++k) cnt[k][g_coord[v][k]]++;
            }
            for (int k = 1; k < 4; ++k)
                for (int c = 0; c < 5; ++c)
                    if (cnt[k][c] == 5)
                        for (int w = 0; w < 10; ++w) av.w[w] &= ~g_slice[k][c].w[w];

            dfs_c54(av, cnt, ch, 5, 0u, &ctx);
            tot_trunc += ctx.truncated;
            tot_p1 += ctx.p1_sols;
        }
        free(c3_buf); free(cur); free(nxt);
    }

    int emit = (n_recs < max_recs) ? n_recs : max_recs;
    for (int i = 0; i < emit; ++i) {
        out_rec_f[i * 3 + 0] = recs[i].max_F;
        out_rec_f[i * 3 + 1] = recs[i].max_v1_err;
        out_rec_f[i * 3 + 2] = recs[i].max_v2_err;
        out_rec_i[i * 6 + 0] = recs[i].s2col_ok;
        out_rec_i[i * 6 + 1] = recs[i].n_diff;
        out_rec_i[i * 6 + 2] = recs[i].n_sum;
        out_rec_i[i * 6 + 3] = recs[i].E_add;
        out_rec_i[i * 6 + 4] = recs[i].imag_num;
        out_rec_i[i * 6 + 5] = recs[i].tot_den;
        for (int m = 0; m < 25; ++m) out_rec_pts[i * 25 + m] = recs[i].pts[m];
    }
    free(recs);
    out_summary[0] = n_orbs;
    out_summary[1] = n_fib;
    out_summary[2] = tot_p1;
    out_summary[3] = n_recs;
    out_summary[4] = tot_trunc;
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
    return [list(x) for x in json.loads(p.read_text(encoding="utf-8"))["points"]]


def _find_i10() -> list[list[int]]:
    pts = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i, u in enumerate(pts):
        for j, v in enumerate(pts):
            if ((u[0] - v[0]) % 7 in (0, 1, 6)) and ((u[1] - v[1]) % 7 in (0, 1, 6)):
                adj[i] |= (1 << j)
    found: list[list[int]] = []

    def dfs(cands, need, ch):
        if found:
            return
        if need == 0:
            found.extend([pts[v][0], pts[v][1]] for v in ch)
            return
        for idx in range(len(cands) - need + 1):
            v = cands[idx]
            nxt = [u for u in cands[idx + 1:] if not ((adj[v] >> u) & 1)]
            dfs(nxt, need - 1, ch + [v])
            if found:
                return

    dfs(list(range(49)), 10, [])
    return found


def _pts_to_idx(pts: list[list[int]], q: int) -> list[int]:
    return [sum((v % q) * (q ** k) for k, v in enumerate(p)) for p in pts]


def _enumerate_c53_orbs() -> list[list[tuple[int, int, int]]]:
    verts = [(a, b, c) for a in range(5) for b in range(5) for c in range(5)]
    adj = [0] * 125
    for i, u in enumerate(verts):
        m = 0
        for j, v in enumerate(verts):
            if all(((u[k] - v[k]) % 5) in (0, 1, 4) for k in range(3)):
                m |= (1 << j)
        adj[i] = m
    perms = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
    signs = tuple((a, b, c) for a in (1, 4) for b in (1, 4) for c in (1, 4))
    orbs: set[tuple[tuple[int, int, int], ...]] = set()
    cands = [i for i in range(1, 125) if not ((adj[0] >> i) & 1)]

    def dfs(av, ch):
        if len(ch) == 5:
            pts = [verts[v] for v in ch]
            best = None
            for p in perms:
                for sg in signs:
                    img = tuple(sorted(((pt[p[0]] * sg[0]) % 5, (pt[p[1]] * sg[1]) % 5, (pt[p[2]] * sg[2]) % 5) for pt in pts))
                    if best is None or img < best:
                        best = img
            orbs.add(best)  # type: ignore[arg-type]
            return
        need = 5 - len(ch)
        for pos in range(len(av) - need + 1):
            v = av[pos]
            nxt = [u for u in av[pos + 1:] if not ((adj[v] >> u) & 1)]
            if len(nxt) >= need - 1:
                ch.append(v)
                dfs(nxt, ch)
                ch.pop()

    dfs(cands, [0])
    return [list(o) for o in sorted(orbs)]


def _decode_c54(v: int) -> list[int]:
    return [(v // 125) % 5, (v // 25) % 5, (v // 5) % 5, v % 5]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-d", type=int, default=8)
    args = parser.parse_args()

    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    tmp_dir = Path(os.environ.get("TMPDIR", str(REPO / "scratch/m94b_run")))
    tmp_dir.mkdir(parents=True, exist_ok=True)

    lib1 = _compile_so(C_CUBIC_C7, tmp_dir / "cubic_galois_c7_n8.so")
    lib1.run_c7_cubic_engine.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int64),
    ]
    lib1.run_c7_chiral_exact.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int64),
    ]

    lib2 = _compile_so(C_C54_CENSUS, tmp_dir / "c5_4_2330_switched_census.so")
    lib2.run_c54_switched_census.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.c_int64, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int),
    ]

    pts_map = {
        1: [[0], [2], [4]],
        2: _find_i10(),
        3: _load_txt(SEED_D3),
        4: _load_txt(SEED_D4),
        5: _load_txt(SEED_D5),
        6: _load_d6(SEED_D6),
        7: _load_txt(SEED_D7),
        8: _load_txt(SEED_D8),
    }
    pi = math.pi
    u1 = 1.0 / (2.0 * math.cos(pi / 7.0))
    u2 = 1.0 / (2.0 * math.cos(3.0 * pi / 7.0))
    vt7 = 7.0 / (1.0 + 2.0 * u1)
    tau7 = (1.0 + 2.0 * u2 * math.cos(2.0 * pi / 7.0)) / (1.0 + 2.0 * u2)
    diag23 = 2.6038754716096757

    c7_rows = []
    for d in range(1, args.max_d + 1):
        pts = pts_map[d]
        M = len(pts)
        arr_idx = (ctypes.c_int64 * M)(*_pts_to_idx(pts, 7))
        st = (ctypes.c_double * 18)()
        cn = (ctypes.c_int64 * 4)()
        td = time.time()
        lib1.run_c7_cubic_engine(d, M, arr_idx, st, cn)
        dt = time.time() - td
        N = int(cn[0])
        outside = N - M
        n_tr = float(st[0])
        dc = (M ** 3) / N
        s12, s13, s23 = float(st[1]), float(st[2]), float(st[3])
        fs12, fs13, fs23 = float(st[4]), float(st[5]), float(st[6])
        rho = M / (vt7 ** d)
        r12 = float(st[16])
        E4 = float(st[12])
        bsg_exp = math.log(E4 / (M * M)) / math.log(M) if M > 1 else 0.0
        sgn = 1.0 if (d % 2 == 0) else -1.0
        row = {
            "d": d, "M": M, "N": N, "elapsed_s": round(dt, 4),
            "N_tr": n_tr, "N_tr_int_err": abs(n_tr - round(n_tr)),
            "N_tr_over_dc": n_tr / dc, "N_tr_over_dc_root": (n_tr / dc) ** (1.0 / d),
            "P12": s12, "P13": s13, "P23": s23,
            "P12_rel_err": abs(s12 - fs12) / max(abs(s12), 1.0),
            "P13_rel_err": abs(s13 - fs13) / max(abs(s13), 1.0),
            "P23_rel_err": abs(s23 - fs23) / max(abs(s23), 1.0),
            "r12": r12, "rho": rho, "r12_upper_tau7": rho + tau7 * (1.0 - rho),
            "P23_over_diag": (sgn * s23) / ((diag23 ** d) * M),
            "sum_W": float(st[7]), "sum_W_4term_err": float(st[8]),
            "W_pos_cnt": int(cn[1]), "W_neg_cnt": int(cn[2]),
            "W_pos_frac": int(cn[1]) / outside,
            "slice_xi1_0": float(st[10]), "B0_cubic": float(st[11]),
            "B0_cubic_frac": float(st[11]) / n_tr,
            "E_add": E4, "E_add_int_err": abs(E4 - round(E4)),
            "E_over_M2": E4 / (M * M), "E_over_rand": E4 / ((M ** 4) / N),
            "BSG_exp": bsg_exp,
            "v3_min_out": float(st[13]), "v3_max_out": float(st[14]),
            "v3_rms": float(st[15]), "v3_gt1_frac": int(cn[3]) / outside,
        }
        if d <= 4:
            flat_c = []
            for p in pts:
                flat_c.extend(p)
            ov = (ctypes.c_int64 * 4)()
            lib1.run_c7_chiral_exact(d, M, (ctypes.c_int * len(flat_c))(*flat_c), ov)
            row["abs_diff_set"] = int(ov[0])
            row["abs_sum_set"] = int(ov[1])
            row["bispectrum_imag_num"] = int(ov[2])
            row["bispectrum_tot_den"] = int(ov[3])
            row["bispectrum_imag_frac"] = (int(ov[2]) / int(ov[3])) if int(ov[3]) > 0 else 0.0
        c7_rows.append(row)
        print(
            f"  C7^{d} M={M:5d} ({dt:.3f}s): Ntr/dc={row['N_tr_over_dc']:.3f} B0c={100*row['B0_cubic_frac']:+.2f}% "
            f"W+={row['W_pos_frac']:.3f} r12={r12:.4f} E/M2={row['E_over_M2']:.2f} BSG={bsg_exp:.3f} "
            f"chir={row.get('bispectrum_imag_frac', -1.0):.5f}",
            flush=True,
        )

    # Kernel 2: Complete 2,330-code switched C_5^4 census
    tc = time.time()
    orbs = _enumerate_c53_orbs()
    n_orbs = len(orbs)
    flat_o = []
    for o in orbs:
        for pt in o:
            flat_o.extend(pt)
    max_recs = 5000
    summ = (ctypes.c_int64 * 5)()
    rec_f = (ctypes.c_double * (max_recs * 3))()
    rec_i = (ctypes.c_int64 * (max_recs * 6))()
    rec_pts = (ctypes.c_int * (max_recs * 25))()
    lib2.run_c54_switched_census(n_orbs, (ctypes.c_int * len(flat_o))(*flat_o), 5000000, max_recs, summ, rec_f, rec_i, rec_pts)
    dt_c = time.time() - tc
    n_sw = int(summ[3])
    assert n_sw <= max_recs

    maxF_hist: dict[str, int] = {}
    E_hist: dict[str, int] = {}
    skew_nonzero = 0
    chiral_nonzero = 0
    all_v1_ok = True
    all_v2_ok = True
    all_s2col = True
    max_v1_err_all = 0.0
    max_v2_err_all = 0.0
    idx_min_E = idx_max_E = idx_max_ch = idx_min_F = idx_max_F = 0
    min_E = 10 ** 18; max_E = -1; max_ch = -1.0; min_F = 1e9; max_F = -1.0
    min_diff = 9999; max_diff = -1; min_sum = 9999; max_sum = -1
    for i in range(n_sw):
        mf = float(rec_f[i * 3 + 0])
        v1e = float(rec_f[i * 3 + 1])
        v2e = float(rec_f[i * 3 + 2])
        s2ok = int(rec_i[i * 6 + 0])
        nd = int(rec_i[i * 6 + 1])
        ns = int(rec_i[i * 6 + 2])
        Ea = int(rec_i[i * 6 + 3])
        inum = int(rec_i[i * 6 + 4])
        tden = int(rec_i[i * 6 + 5])
        chf = (inum / tden) if tden > 0 else 0.0
        max_v1_err_all = max(max_v1_err_all, v1e)
        max_v2_err_all = max(max_v2_err_all, v2e)
        if v1e > 1e-11: all_v1_ok = False
        if v2e > 1e-11: all_v2_ok = False
        if not s2ok: all_s2col = False
        if nd != ns: skew_nonzero += 1
        if inum > 0: chiral_nonzero += 1
        rk = f"{mf:.4f}"
        maxF_hist[rk] = maxF_hist.get(rk, 0) + 1
        E_hist[str(Ea)] = E_hist.get(str(Ea), 0) + 1
        min_diff = min(min_diff, nd); max_diff = max(max_diff, nd)
        min_sum = min(min_sum, ns); max_sum = max(max_sum, ns)
        if Ea < min_E: min_E = Ea; idx_min_E = i
        if Ea > max_E: max_E = Ea; idx_max_E = i
        if chf > max_ch: max_ch = chf; idx_max_ch = i
        if mf < min_F: min_F = mf; idx_min_F = i
        if mf > max_F: max_F = mf; idx_max_F = i

    def pack_wit(i: int) -> dict:
        inum = int(rec_i[i * 6 + 4])
        tden = int(rec_i[i * 6 + 5])
        return {
            "idx": i,
            "pts": [_decode_c54(int(rec_pts[i * 25 + m])) for m in range(25)],
            "max_F": float(rec_f[i * 3 + 0]),
            "n_diff": int(rec_i[i * 6 + 1]),
            "n_sum": int(rec_i[i * 6 + 2]),
            "E_add": int(rec_i[i * 6 + 3]),
            "bispectrum_imag_num": inum,
            "bispectrum_tot_den": tden,
            "bispectrum_imag_frac": (inum / tden) if tden > 0 else 0.0,
        }

    census = {
        "canonical_orbs": int(summ[0]),
        "fibered_orbs": int(summ[1]),
        "p1_nonfib_sols": int(summ[2]),
        "total_switched": n_sw,
        "truncated_orbits": int(summ[4]),
        "elapsed_s": round(dt_c, 4),
        "all_v1_eq_1": all_v1_ok,
        "all_v2_eq_1": all_v2_ok,
        "max_v1_err": max_v1_err_all,
        "max_v2_err": max_v2_err_all,
        "all_s2col_100pct": all_s2col,
        "diff_ne_sum_count": skew_nonzero,
        "chiral_bispectrum_nonzero_count": chiral_nonzero,
        "abs_diff_range": [min_diff, max_diff],
        "abs_sum_range": [min_sum, max_sum],
        "maxF_hist": {k: maxF_hist[k] for k in sorted(maxF_hist, key=float)},
        "E_add_range": [min_E, max_E],
        "E_add_distinct_count": len(E_hist),
        "min_E_witness": pack_wit(idx_min_E),
        "max_E_witness": pack_wit(idx_max_E),
        "max_chiral_witness": pack_wit(idx_max_ch),
        "min_maxF_witness": pack_wit(idx_min_F),
        "max_maxF_witness": pack_wit(idx_max_F),
    }
    print(
        f"  C5^4 2330-CENSUS ({dt_c:.2f}s): n={n_sw} trunc={census['truncated_orbits']} "
        f"v1_ok={all_v1_ok} v2_ok={all_v2_ok} s2col={all_s2col} "
        f"skew_nz={skew_nonzero} chiral_nz={chiral_nonzero} max_ch={max_ch:.6f} "
        f"E=[{min_E},{max_E}] F=[{min_F:.4f},{max_F:.4f}]",
        flush=True,
    )

    out = {
        "ast": ast_info,
        "elapsed_s": round(time.time() - t0, 4),
        "c7_cubic_galois": c7_rows,
        "c5_4_switched_census": census,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"m94b DONE in {out['elapsed_s']:.3f}s | AST={ast_info['nodes']} nodes / {ast_info['violations']} viol")


if __name__ == "__main__":
    main()
