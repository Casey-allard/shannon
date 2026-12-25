#!/usr/bin/env python3
r"""Move 55-B & 55-C (wick 32c CPU): Deconfounded Un-Subsampled Cov(Y_Lov) & Exact N_3 Fourier Ladder.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.

Implements:
  55-B: Fast 32c C99 SA/ILS independent-set grower producing UN-SUBSAMPLED high-density
        random independent sets (zero deletion bias!) on C_7^4 (target M=100..108),
        C_7^5 (target M=300..350), and C_7^6 (target M=900..1050), comparing corr1/corr2/Var/S05
        directly against I_108, I_367, I_1120, I_3686, I_12143 AND product sets
        I_10^2 (100), I_10 x I_33 (330), I_10^3 (1000), I_33^2 (1089), I_10 x I_367 (3670), I_33 x I_367 (12111).
  55-C: Exact N_neg(xi)=0..n Fourier ladder (splitting k=0 into S_dc, S_1, S_2 and k=1 into
        k1_S0, k1_S1, k1_S2) comparing C_7^{2..8} (all 3 I_10 orbits) + I_10^3 + I_33^2 vs
        exact C_5 controls (assert len(periods)==1 on KF_chiral & I_3^{ch}(f)) and C_5^{3,5} defects.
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
OUT_PATH = HERE / "m55b_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    nodes = 0
    for n in ast.walk(tree):
        nodes += 1
        if type(n).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:op")
        elif isinstance(n, ast.AugAssign) and type(n.op).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:augop")
        elif isinstance(n, ast.Name) and n.id.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Constant) and isinstance(n.value, str):
            low = n.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{n.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M55B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t smix64(uint64_t *st) {
    uint64_t z = (*st += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* Fast conflict-count (1-swap / greedy-refill) ILS grower for C_7^n (n<=6).
   Maintains conf[v] = number of selected vertices in N[v]; free iff conf[v]==0! */
void grow_high_density_mis_c7(
    int n, int N, int n_runs, int n_kicks, int n_threads,
    uint8_t *masks_out, int *sizes_out
) {
    int deg = 1;
    for (int j = 0; j < n; j++) deg *= 3;
    deg -= 1;
    int pw[8]; pw[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw[j] = pw[j + 1] * 7;
    int *dc = (int *)malloc((size_t)deg * (size_t)n * sizeof(int));
    int cnt = 0;
    for (int code = 1; code <= deg; code++) {
        int tmp = code;
        for (int j = n - 1; j >= 0; j--) {
            int r = tmp % 3; tmp /= 3;
            dc[cnt * n + j] = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
        }
        cnt++;
    }
    uint8_t *vc = (uint8_t *)malloc((size_t)N * (size_t)n);
    for (int v = 0; v < N; v++) {
        int tmp = v;
        for (int j = n - 1; j >= 0; j--) { vc[v * n + j] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    /* For n=4 (2401*80) and n=5 (16807*242) prebuild adj list; for n=6 (117649*728 = 342MB) use on-the-fly when tight. */
    int use_adj = ((size_t)N * (size_t)deg * sizeof(int) <= 220000000ULL) ? 1 : 0;
    int *adj = NULL;
    if (use_adj) {
        adj = (int *)malloc((size_t)N * (size_t)deg * sizeof(int));
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int v = 0; v < N; v++) {
            const uint8_t *cv = vc + (size_t)v * (size_t)n;
            int *av = adj + (size_t)v * (size_t)deg;
            for (int e = 0; e < deg; e++) {
                const int *d = dc + (size_t)e * (size_t)n;
                int u = 0;
                for (int j = 0; j < n; j++) {
                    int cj = (int)cv[j] + d[j];
                    if (cj < 0) cj += 7; else if (cj >= 7) cj -= 7;
                    u += cj * pw[j];
                }
                av[e] = u;
            }
        }
    }

    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (int ri = 0; ri < n_runs; ri++) {
        uint64_t rng = 0x55b055b0ULL ^ ((uint64_t)(ri + 1) * 0xbf58476d1ce4e5b9ULL) ^ ((uint64_t)n * 1315423911ULL);
        uint8_t *inI = (uint8_t *)calloc((size_t)N, 1);
        uint16_t *conf = (uint16_t *)calloc((size_t)N, sizeof(uint16_t));
        int *best_list = (int *)malloc((size_t)N * sizeof(int));
        int *cur_list = (int *)malloc((size_t)N * sizeof(int));
        int *pos_in_list = (int *)malloc((size_t)N * sizeof(int));
        int *free_q = (int *)malloc((size_t)N * sizeof(int));
        uint8_t *best_mk = (uint8_t *)calloc((size_t)N, 1);
        for (int i = 0; i < N; i++) pos_in_list[i] = -1;

        int sz = 0, best_sz = 0;

        /* Helper inline via macro for add/remove */
        #define ADD_V(vv) do { \
            int _v = (vv); \
            inI[_v] = 1; pos_in_list[_v] = sz; cur_list[sz++] = _v; \
            conf[_v]++; \
            if (use_adj) { \
                const int *_av = adj + (size_t)_v * (size_t)deg; \
                for (int _e = 0; _e < deg; _e++) conf[_av[_e]]++; \
            } else { \
                const uint8_t *_cv = vc + (size_t)_v * (size_t)n; \
                for (int _e = 0; _e < deg; _e++) { \
                    const int *_d = dc + (size_t)_e * (size_t)n; \
                    int _u = 0; \
                    for (int _j = 0; _j < n; _j++) { int _c = (int)_cv[_j] + _d[_j]; if (_c < 0) _c += 7; else if (_c >= 7) _c -= 7; _u += _c * pw[_j]; } \
                    conf[_u]++; \
                } \
            } \
        } while (0)

        #define REM_V(vv) do { \
            int _v = (vv); \
            int _p = pos_in_list[_v]; int _last = cur_list[--sz]; \
            cur_list[_p] = _last; pos_in_list[_last] = _p; pos_in_list[_v] = -1; \
            inI[_v] = 0; conf[_v]--; \
            if (use_adj) { \
                const int *_av = adj + (size_t)_v * (size_t)deg; \
                for (int _e = 0; _e < deg; _e++) conf[_av[_e]]--; \
            } else { \
                const uint8_t *_cv = vc + (size_t)_v * (size_t)n; \
                for (int _e = 0; _e < deg; _e++) { \
                    const int *_d = dc + (size_t)_e * (size_t)n; \
                    int _u = 0; \
                    for (int _j = 0; _j < n; _j++) { int _c = (int)_cv[_j] + _d[_j]; if (_c < 0) _c += 7; else if (_c >= 7) _c -= 7; _u += _c * pw[_j]; } \
                    conf[_u]--; \
                } \
            } \
        } while (0)

        /* Initial random greedy fill. */
        int *ord = (int *)malloc((size_t)N * sizeof(int));
        for (int i = 0; i < N; i++) ord[i] = i;
        for (int i = N - 1; i > 0; i--) {
            int j = (int)(smix64(&rng) % (uint64_t)(i + 1));
            int tp = ord[i]; ord[i] = ord[j]; ord[j] = tp;
        }
        for (int i = 0; i < N; i++) if (conf[ord[i]] == 0) ADD_V(ord[i]);
        best_sz = sz;
        memcpy(best_mk, inI, (size_t)N);
        free(ord);

        /* Pure randomized (1, 2)-swap + (2, 1)-kick plateau ILS! */
        int stale = 0;
        for (int ki = 0; ki < n_kicks; ki++) {
            /* Pick a random free-after-1-removal candidate via random vertex u not in I with conf[u]==1! */
            int u_pick = -1;
            int tries = (n <= 5) ? 64 : 128;
            for (int t = 0; t < tries; t++) {
                int u = (int)(smix64(&rng) % (uint64_t)N);
                if (!inI[u] && conf[u] == 1) { u_pick = u; break; }
            }
            if (u_pick < 0) {
                /* Random kick: remove 1..2 vertices in I and greedily fill freed vertices! */
                int nrm = (sz > 2 && (smix64(&rng) & 3ULL) == 0) ? 2 : 1;
                int nf = 0;
                for (int r = 0; r < nrm; r++) {
                    int v = cur_list[smix64(&rng) % (uint64_t)sz];
                    REM_V(v);
                    if (use_adj) {
                        const int *av = adj + (size_t)v * (size_t)deg;
                        for (int e = 0; e < deg; e++) if (conf[av[e]] == 0 && !inI[av[e]]) free_q[nf++] = av[e];
                    } else {
                        const uint8_t *cv = vc + (size_t)v * (size_t)n;
                        for (int e = 0; e < deg; e++) {
                            const int *d = dc + (size_t)e * (size_t)n; int u = 0;
                            for (int j = 0; j < n; j++) { int c = (int)cv[j] + d[j]; if (c < 0) c += 7; else if (c >= 7) c -= 7; u += c * pw[j]; }
                            if (conf[u] == 0 && !inI[u]) free_q[nf++] = u;
                        }
                    }
                }
                for (int i = nf - 1; i > 0; i--) { int j = (int)(smix64(&rng) % (uint64_t)(i + 1)); int tp = free_q[i]; free_q[i] = free_q[j]; free_q[j] = tp; }
                for (int i = 0; i < nf; i++) if (conf[free_q[i]] == 0 && !inI[free_q[i]]) ADD_V(free_q[i]);
            } else {
                /* Find the unique blocker w in N(u_pick) cap I, remove w, add u_pick, greedily fill N(w)! */
                int w = -1;
                if (use_adj) {
                    const int *au = adj + (size_t)u_pick * (size_t)deg;
                    for (int e = 0; e < deg; e++) if (inI[au[e]]) { w = au[e]; break; }
                } else {
                    const uint8_t *cu = vc + (size_t)u_pick * (size_t)n;
                    for (int e = 0; e < deg; e++) {
                        const int *d = dc + (size_t)e * (size_t)n; int u = 0;
                        for (int j = 0; j < n; j++) { int c = (int)cu[j] + d[j]; if (c < 0) c += 7; else if (c >= 7) c -= 7; u += c * pw[j]; }
                        if (inI[u]) { w = u; break; }
                    }
                }
                if (w >= 0) {
                    REM_V(w);
                    ADD_V(u_pick);
                    int nf = 0;
                    if (use_adj) {
                        const int *aw = adj + (size_t)w * (size_t)deg;
                        for (int e = 0; e < deg; e++) if (conf[aw[e]] == 0 && !inI[aw[e]]) free_q[nf++] = aw[e];
                    } else {
                        const uint8_t *cw = vc + (size_t)w * (size_t)n;
                        for (int e = 0; e < deg; e++) {
                            const int *d = dc + (size_t)e * (size_t)n; int u = 0;
                            for (int j = 0; j < n; j++) { int c = (int)cw[j] + d[j]; if (c < 0) c += 7; else if (c >= 7) c -= 7; u += c * pw[j]; }
                            if (conf[u] == 0 && !inI[u]) free_q[nf++] = u;
                        }
                    }
                    for (int i = nf - 1; i > 0; i--) { int j = (int)(smix64(&rng) % (uint64_t)(i + 1)); int tp = free_q[i]; free_q[i] = free_q[j]; free_q[j] = tp; }
                    for (int i = 0; i < nf; i++) if (conf[free_q[i]] == 0 && !inI[free_q[i]]) ADD_V(free_q[i]);
                }
            }
            if (sz > best_sz) {
                best_sz = sz;
                memcpy(best_mk, inI, (size_t)N);
                stale = 0;
            } else {
                stale++;
            }
            (void)stale;
        }
        #undef ADD_V
        #undef REM_V

        memcpy(masks_out + (size_t)ri * (size_t)N, best_mk, (size_t)N);
        sizes_out[ri] = best_sz;
        free(best_mk); free(free_q); free(pos_in_list); free(cur_list); free(best_list); free(conf); free(inI);
    }
    if (adj) free(adj);
    free(vc); free(dc);
}

/* Exact Y_Lov Cov(x, x') + S_{0.5} frac. */
void m55_ylov_cov(int q, int n, int N, double u1, const uint8_t *in_I, int n_threads, double *out_5) {
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) v0[i] = in_I[i] ? 1.0 : 0.0;
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 117649 && nblk >= 4) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)span;
                size_t bm = base + (size_t)cm * (size_t)span;
                size_t bp = base + (size_t)cp * (size_t)span;
                for (int r = 0; r < span; r++) v1[bo + r] = v0[bo + r] + u1 * (v0[bm + r] + v0[bp + r]);
            }
        }
        double *t = v0; v0 = v1; v1 = t; span = qspan;
    }
    double ys = 0.0, yq = 0.0; long co = 0, cs05 = 0;
    for (int i = 0; i < N; i++) {
        if (in_I[i]) continue;
        double y = v0[i]; ys += y; yq += y * y; co++;
        if (y <= 0.5) cs05++;
    }
    double ym = ys / (double)co;
    double yv = yq / (double)co - ym * ym;
    if (yv < 0.0) yv = 0.0;
    int pw[16]; pw[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw[j] = pw[j + 1] * q;
    double ca = 0.0, cd2 = 0.0; long na = 0, nd2 = 0;
    #pragma omp parallel num_threads(n_threads)
    {
        double la = 0.0, ld2 = 0.0; long lna = 0, lnd2 = 0;
        #pragma omp for schedule(static)
        for (int i = 0; i < N; i++) {
            if (in_I[i]) continue;
            int tmp = i, crd[16];
            for (int j = n - 1; j >= 0; j--) { crd[j] = tmp % q; tmp /= q; }
            double di = v0[i] - ym;
            for (int j = 0; j < n; j++) {
                int c1 = (crd[j] + 1) % q; int u1i = i + (c1 - crd[j]) * pw[j];
                if (!in_I[u1i]) { la += di * (v0[u1i] - ym); lna++; }
                int c2 = (crd[j] + 2) % q; int u2i = i + (c2 - crd[j]) * pw[j];
                if (!in_I[u2i]) { ld2 += di * (v0[u2i] - ym); lnd2++; }
            }
        }
        #pragma omp critical
        { ca += la; na += lna; cd2 += ld2; nd2 += lnd2; }
    }
    out_5[0] = ym; out_5[1] = yv;
    out_5[2] = (yv > 1e-18 && na > 0) ? ((ca / (double)na) / yv) : 0.0;
    out_5[3] = (yv > 1e-18 && nd2 > 0) ? ((cd2 / (double)nd2) / yv) : 0.0;
    out_5[4] = (double)cs05 / (double)co;
    free(v0); free(v1);
}

/* Exact radix-q DFT inplace for 55-C N_neg ladder. */
static void dft_q_inplace(int q, int n, int N, double *re, double *im, int n_threads) {
    double cs[7][7], sn[7][7];
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
        double ang = -2.0 * M_PI * (double)(a * b) / (double)q;
        cs[a][b] = cos(ang); sn[a][b] = sin(ang);
    }
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 117649 && nblk >= 4) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            double xr[7], xi[7], yr[7], yi[7];
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < q; c++) { size_t idx = base + (size_t)c * (size_t)span + (size_t)r; xr[c] = re[idx]; xi[c] = im[idx]; }
                for (int k = 0; k < q; k++) {
                    double sr = 0.0, si = 0.0;
                    for (int c = 0; c < q; c++) { sr += xr[c] * cs[k][c] - xi[c] * sn[k][c]; si += xr[c] * sn[k][c] + xi[c] * cs[k][c]; }
                    yr[k] = sr; yi[k] = si;
                }
                for (int k = 0; k < q; k++) { size_t idx = base + (size_t)k * (size_t)span + (size_t)r; re[idx] = yr[k]; im[idx] = yi[k]; }
            }
        }
        span = qspan;
    }
}

/* 55-C: Exact N_neg(xi) = 0..n Fourier ladder + k=0/k=1 sub-split + Lambda_{u1} & W_{0.58} k=0/k=1 energy. */
void m55_n3_ladder(
    int q, int n, int N, const uint8_t *in_I, int M, int n_threads,
    double *H_out,       /* length n+1: Parseval q_I sum for N_neg == 0..n */
    double *k0_split,    /* [0]=S_dc, [1]=S_1, [2]=S_2 */
    double *k1_split,    /* [0]=k1_S0, [1]=k1_S1, [2]=k1_S2 */
    double *e_u1_out,    /* [0]=k0_n0 (S1+S2), [1]=S_2, [2]=k0_tot */
    double *e_58_out     /* [0]=k0_tot, [1]=k1_tot, [2]=k>=2_tot */
) {
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    for (int i = 0; i < N; i++) re[i] = in_I[i] ? 1.0 : 0.0;
    dft_q_inplace(q, n, N, re, im, n_threads);
    int neg_lee = (q == 7) ? 3 : 2;
    double u1_q = (q == 7) ? (1.0 / (2.0 * cos(M_PI / 7.0))) : ((sqrt(5.0) - 1.0) / 2.0);
    double s58 = (q == 7) ? 0.580 : 0.650;
    double lu1[7], l58[7];
    for (int xi = 0; xi < q; xi++) {
        lu1[xi] = 1.0 + 2.0 * u1_q * cos(2.0 * M_PI * (double)xi / (double)q);
        l58[xi] = 1.0 + 2.0 * s58 * cos(2.0 * M_PI * (double)xi / (double)q);
    }
    double inv_NM = 1.0 / ((double)N * (double)M);
    double inv_NM2 = 1.0 / ((double)N * (double)M * (double)M);
    double gH[16] = {0}, gk0[3] = {0}, gk1[3] = {0}, geu[3] = {0}, ge58[3] = {0};

    #pragma omp parallel num_threads(n_threads)
    {
        double lH[16] = {0}, lk0[3] = {0}, lk1[3] = {0}, leu[3] = {0}, le58[3] = {0};
        #pragma omp for schedule(static)
        for (int idx = 0; idx < N; idx++) {
            double p2 = re[idx] * re[idx] + im[idx] * im[idx];
            if (p2 < 1e-30) continue;
            int tmp = idx, n_neg = 0, has1 = 0, has2 = 0;
            double pu1 = 1.0, p58 = 1.0;
            for (int j = n - 1; j >= 0; j--) {
                int xi = tmp % q; tmp /= q;
                int lee = (xi <= q / 2) ? xi : (q - xi);
                if (lee >= neg_lee) n_neg++;
                else if (lee == 1) has1 = 1;
                else if (q == 7 && lee == 2) has2 = 1;
                pu1 *= lu1[xi];
                p58 *= l58[xi];
            }
            double qv = p2 * inv_NM;
            double eu = p2 * pu1 * inv_NM2;
            double e5 = p2 * p58 * inv_NM2;
            lH[n_neg] += qv;
            if (n_neg == 0) {
                if (has2) { lk0[2] += qv; leu[1] += eu; leu[0] += eu; }
                else if (has1) { lk0[1] += qv; leu[0] += eu; }
                else lk0[0] += qv;
                leu[2] += eu;
                le58[0] += e5;
            } else if (n_neg == 1) {
                if (has2) lk1[2] += qv;
                else if (has1) lk1[1] += qv;
                else lk1[0] += qv;
                le58[1] += e5;
            } else {
                le58[2] += e5;
            }
        }
        #pragma omp critical
        {
            for (int k = 0; k <= n; k++) gH[k] += lH[k];
            for (int i = 0; i < 3; i++) { gk0[i] += lk0[i]; gk1[i] += lk1[i]; geu[i] += leu[i]; ge58[i] += le58[i]; }
        }
    }
    for (int k = 0; k <= n; k++) H_out[k] = gH[k];
    for (int i = 0; i < 3; i++) { k0_split[i] = gk0[i]; k1_split[i] = gk1[i]; e_u1_out[i] = geu[i]; e_58_out[i] = ge58[i]; }
    free(re); free(im);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m55b_tmp.c"
    sp = tmp_dir / "_m55b_tmp.so"
    cp.write_text(C_M55B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.grow_high_density_mis_c7.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int),
    ]
    lib.m55_ylov_cov.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.m55_n3_ladder.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def find_witness_path(name: str) -> Path:
    for p in (HERE / name, HERE / "seeds" / name, Path(os.environ.get("TMPDIR", "/tmp")) / "m55_seeds" / name):
        if p.exists():
            return p
    repo = HERE.parent.parent.parent
    for hit in repo.rglob(name):
        if "scratch" not in hit.parts:
            return hit
    raise FileNotFoundError(f"Missing witness: {name}")


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in s.split()) for line in path.read_text().splitlines() if (s := line.strip()) and not s.startswith("#")]


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(1 for sh in itertools.product(range(q), repeat=d) if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts))


def enumerate_c7_i10_canon() -> list[list[tuple[int, ...]]]:
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= 1 << v
    seen, reps = set(), []
    def canon(pts):
        best = None
        for sw in (False, True):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    mp = [((s0 * p[1]) % 7, (s1 * p[0]) % 7) if sw else ((s0 * p[0]) % 7, (s1 * p[1]) % 7) for p in pts]
                    for a in mp:
                        tr = tuple(sorted(((x - a[0]) % 7, (y - a[1]) % 7) for x, y in mp))
                        if best is None or tr < best: best = tr
        return best
    def dfs(us, forb, cur):
        if len(cur) == 10:
            pts = [(u // 7, u % 7) for u in cur]
            c = canon(pts)
            if c not in seen: seen.add(c); reps.append(pts)
            return
        if len(cur) + (49 - us) < 10: return
        for u in range(us, 49):
            if not ((forb >> u) & 1): dfs(u + 1, forb | adj2[u] | (1 << u), cur + [u])
    dfs(1, adj2[0] | 1, [0])
    return reps


def pts_to_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt: idx = idx * q + x
        mk[idx] = 1
    return mk


def prod_pts(pa: list[tuple[int, ...]], pb: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    return [a + b for a in pa for b in pb]


def run_cov(lib, q, n, mk, n_threads) -> dict:
    o5 = np.zeros(5, dtype=np.float64)
    lib.m55_ylov_cov(q, n, q ** n, (1.0 / (2.0 * math.cos(math.pi / 7.0))) if q == 7 else ((math.sqrt(5.0) - 1.0) / 2.0),
                     mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), n_threads,
                     o5.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    return {"mean": float(o5[0]), "var": float(o5[1]), "corr1": float(o5[2]), "corr2": float(o5[3]), "s05_frac": float(o5[4])}


def run_ladder(lib, q, n, mk, M, n_threads) -> dict:
    H = np.zeros(n + 1, dtype=np.float64)
    k0 = np.zeros(3, dtype=np.float64)
    k1 = np.zeros(3, dtype=np.float64)
    eu = np.zeros(3, dtype=np.float64)
    e5 = np.zeros(3, dtype=np.float64)
    lib.m55_n3_ladder(q, n, q ** n, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, n_threads,
                      H.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                      k0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                      k1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                      eu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                      e5.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    assert abs(float(H.sum()) - 1.0) < 1e-8
    q_b0n0 = float(k0[1] + k0[2])
    h1 = float(H[1])
    return {
        "H": [float(x) for x in H],
        "k0_S_dc": float(k0[0]), "k0_S_1": float(k0[1]), "k0_S_2": float(k0[2]),
        "k1_S0": float(k1[0]), "k1_S1": float(k1[1]), "k1_S2": float(k1[2]),
        "rho_0_over_1": float(q_b0n0 / h1) if h1 > 1e-18 else None,
        "rho_S2_over_1": float(k0[2] / h1) if h1 > 1e-18 else None,
        "e_u1_b0n0": float(eu[0]), "e_u1_S2": float(eu[1]), "e_u1_k0_tot": float(eu[2]),
        "e_58_k0": float(e5[0]), "e_58_k1": float(e5[1]), "e_58_kge2": float(e5[2]),
    }


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    # Exact C_5 controls (assert len(periods)==1!)
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
              u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
             for u1 in range(5) for u2 in range(5) for u3 in range(5)]
    p_kf = count_periods(5, 4, kf_ch)
    p_i3 = count_periods(5, 6, i3_ch)
    assert p_kf == 1 and p_i3 == 1
    c5_d3 = [p + (0,) for p in i5] + [p + (2,) for p in i5]
    c5_d5 = [p + (0,) for p in kf_ch] + [p + (2,) for p in kf_ch]

    # Load C_7 witnesses
    i10_orbs = enumerate_c7_i10_canon()
    assert len(i10_orbs) == 3
    i7 = {
        2: i10_orbs[0],
        3: load_txt_pts(find_witness_path("seed_C7_d3_M33.txt")),
        4: load_txt_pts(find_witness_path("d4_M108.txt")),
        5: load_txt_pts(find_witness_path("d5_M367.txt")),
        6: [tuple(int(x) for x in p) for p in json.loads(find_witness_path("d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(find_witness_path("d7_M3686.txt")),
        8: load_txt_pts(find_witness_path("d8_M12143.txt")),
    }
    prod_sets = {
        "C7^4_I10xI10": (4, prod_pts(i7[2], i7[2])),
        "C7^5_I10xI33": (5, prod_pts(i7[2], i7[3])),
        "C7^6_I10xI10xI10": (6, prod_pts(prod_pts(i7[2], i7[2]), i7[2])),
        "C7^6_I33xI33": (6, prod_pts(i7[3], i7[3])),
        "C7^7_I10xI367": (7, prod_pts(i7[2], i7[5])),
        "C7^8_I33xI367": (8, prod_pts(i7[3], i7[5])),
    }

    # === 55-B: Deconfounded Un-Subsampled Cov(Y_Lov) Audit ===
    print("=== 55-B: Deconfounded Un-Subsampled Cov(Y_Lov) (ZERO Deletion Bias) ===", flush=True)
    best_cov = {}
    for d in (4, 5, 6, 7, 8):
        mk = pts_to_mask(7, d, i7[d])
        best_cov[f"C7^{d}_I{len(i7[d])}"] = {"d": d, "M": len(i7[d]), **run_cov(lib, 7, d, mk, n_threads)}
        r = best_cov[f"C7^{d}_I{len(i7[d])}"]
        print(f"  BEST {f'C7^{d}_I{len(i7[d])}':16s}: c1={r['corr1']:+.4f} c2={r['corr2']:+.4f} Var={r['var']:.4f} S05={r['s05_frac']:.4f}", flush=True)

    prod_cov = {}
    for nm, (d, pts) in prod_sets.items():
        mk = pts_to_mask(7, d, pts)
        prod_cov[nm] = {"d": d, "M": len(pts), **run_cov(lib, 7, d, mk, n_threads)}
        r = prod_cov[nm]
        print(f"  PROD {nm:16s} (M={len(pts):5d}): c1={r['corr1']:+.4f} c2={r['corr2']:+.4f} Var={r['var']:.4f} S05={r['s05_frac']:.4f}", flush=True)

    # High-density SA/ILS un-subsampled random independent sets (C_7^4, C_7^5, C_7^6)!
    sa_null = {}
    for d, n_runs, n_kicks in [(4, 32, 4000), (5, 32, 8000), (6, 16, 12000)]:
        N = 7 ** d
        masks = np.zeros(n_runs * N, dtype=np.uint8)
        sizes = np.zeros(n_runs, dtype=np.int32)
        lib.grow_high_density_mis_c7(d, N, n_runs, n_kicks, n_threads,
                                     masks.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                     sizes.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
        rows = []
        for ri in range(n_runs):
            mk = masks[ri * N:(ri + 1) * N]
            cv = run_cov(lib, 7, d, mk, n_threads)
            rows.append({"M": int(sizes[ri]), **cv})
        szs = [r["M"] for r in rows]
        c1s = [r["corr1"] for r in rows]
        c2s = [r["corr2"] for r in rows]
        m_c1 = sum(c1s) / len(c1s)
        sd_c1 = math.sqrt(max(1e-18, sum((x - m_c1) ** 2 for x in c1s) / len(c1s)))
        m_c2 = sum(c2s) / len(c2s)
        sd_c2 = math.sqrt(max(1e-18, sum((x - m_c2) ** 2 for x in c2s) / len(c2s)))
        real_r = best_cov[f"C7^{d}_I{len(i7[d])}"]
        # Also filter to top-half largest SA runs for closest density match!
        rows_sorted = sorted(rows, key=lambda x: -x["M"])
        top_half = rows_sorted[:max(4, len(rows_sorted) // 2)]
        tm_sz = sum(r["M"] for r in top_half) / len(top_half)
        tm_c1 = sum(r["corr1"] for r in top_half) / len(top_half)
        ts_c1 = math.sqrt(max(1e-18, sum((r["corr1"] - tm_c1) ** 2 for r in top_half) / len(top_half)))
        tm_c2 = sum(r["corr2"] for r in top_half) / len(top_half)
        sa_null[f"C7^{d}"] = {
            "n_runs": n_runs, "n_kicks": n_kicks,
            "size_min": min(szs), "size_max": max(szs), "size_mean": sum(szs) / len(szs),
            "corr1_mean": m_c1, "corr1_sd": sd_c1,
            "corr2_mean": m_c2, "corr2_sd": sd_c2,
            "z_all_corr1": (real_r["corr1"] - m_c1) / sd_c1,
            "top_half_size_mean": tm_sz,
            "top_half_corr1_mean": tm_c1, "top_half_corr1_sd": ts_c1,
            "top_half_corr2_mean": tm_c2,
            "z_top_half_corr1": (real_r["corr1"] - tm_c1) / ts_c1,
            "runs": rows_sorted,
        }
        print(
            f"  SA   C7^{d}: M=[{min(szs)},{max(szs)}] (mean={sum(szs)/len(szs):.1f}) c1={m_c1:+.4f}±{sd_c1:.4f} (z_all={sa_null[f'C7^{d}']['z_all_corr1']:+.2f}) | "
            f"TOP(M={tm_sz:.1f}): c1={tm_c1:+.4f}±{ts_c1:.4f} (z_top={sa_null[f'C7^{d}']['z_top_half_corr1']:+.2f}) c2={tm_c2:+.4f}",
            flush=True,
        )

    # === 55-C: Exact N_neg(xi) = 0..n Fourier Ladder ===
    print("\n=== 55-C: Exact N_neg(xi)=0..n Fourier Ladder (C_7^{2..8} & Prod vs C_5 Controls) ===", flush=True)
    ladder_c5 = {}
    for nm, d, pts, is_ex in [
        ("C5^2_I5", 2, i5, True),
        ("C5^4_KFch_p1", 4, kf_ch, True),
        ("C5^6_I3ch_p1", 6, i3_ch, True),
        ("C5^3_I10_defect", 3, c5_d3, False),
        ("C5^5_KFchx2_defect", 5, c5_d5, False),
    ]:
        mk = pts_to_mask(5, d, pts)
        ld = run_ladder(lib, 5, d, mk, len(pts), n_threads)
        if is_ex:
            assert ld["k0_S_1"] + ld["k0_S_2"] < 1e-12
        ladder_c5[nm] = ld
        print(f"  LAD {nm:20s}: H0={ld['H'][0]:.4f} (S1+S2={ld['k0_S_1']+ld['k0_S_2']:.2e}) H1={ld['H'][1]:.4f} H2={ld['H'][2]:.4f} rho01={ld['rho_0_over_1']:.4f}", flush=True)

    ladder_c7 = {}
    for nm, d, pts in (
        [(f"C7^2_orb{oi}", 2, i10_orbs[oi]) for oi in range(3)]
        + [(f"C7^{d}", d, i7[d]) for d in range(3, 9)]
        + [("C7^6_I10xI10xI10", 6, prod_sets["C7^6_I10xI10xI10"][1]),
           ("C7^6_I33xI33", 6, prod_sets["C7^6_I33xI33"][1])]
    ):
        mk = pts_to_mask(7, d, pts)
        ld = run_ladder(lib, 7, d, mk, len(pts), n_threads)
        ladder_c7[nm] = ld
        print(
            f"  LAD {nm:18s}: H0={ld['H'][0]:.4f} (S1={ld['k0_S_1']:.5f} S2={ld['k0_S_2']:.5f}) "
            f"H1={ld['H'][1]:.4f} H2={ld['H'][2]:.4f} rho01={ld['rho_0_over_1']:.4f} rhoS2/1={ld['rho_S2_over_1']:.4f} "
            f"e58_k1/k0={ld['e_58_k1']/max(1e-18, ld['e_58_k0']):.4f}",
            flush=True,
        )

    out = {
        "move": "55-B & 55-C",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": time.time() - t0,
        "periods_verified": {"KF_chiral": p_kf, "I3_chiral": p_i3},
        "m55_b_best_cov": best_cov,
        "m55_b_prod_cov": prod_cov,
        "m55_b_sa_null": sa_null,
        "m55_c_ladder_c5": ladder_c5,
        "m55_c_ladder_c7": ladder_c7,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 55-B/C saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
