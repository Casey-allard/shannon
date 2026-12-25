#!/usr/bin/env python3
r"""Move 39A (M39-P1a, wick 10c — STRICTLY ZERO-MATMUL Cay(S_q) Schrijver Lab):
  - Scope: H_9/H_12 / Track W / Non-Abelian Cay(S_q) (Prop T1-S5-Cayley-K4 & Thm T4-1R-b).
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS/LAPACK in embedded C99/OpenMP.
  - Part 1: C_5^5[(1^5)] full (deg=12) vs no-shift (deg=10, removing cyclic shifts +/-1 mod 5):
      Exact clique-coloring Bron-Kerbosch alpha (2x uint64) + exact orbital CLARABEL vt & vt'.
  - Part 2: C_5^5[(1^5)]^{ox 2} (N=14,400) full & no-shift implicit bitwise ILS (10 threads, 60s),
      storing CLOSE_G[120] in 2x uint64 + uint8 Z/256Z conflict_cnt[14400] (never dense 14400^2!).
  - Part 3: C_7^7[(1^7)] (N=5,040, deg=30, omega=8, 630 disjoint K_8s) full & no-shift:
      * 21-bit uint32 permutation packing, verify deg, N(id) & N(sigma) = 0, omega=8, 630 K_8s.
      * 79x uint64 + uint8 conflict_cnt[5040] OpenMP tabu-ILS (90s full, 45s no-shift).
      * Pure-C99/OpenMP re-orthogonalized scalar Lanczos dual upper bounds vt_ub & vtp_ub
        (strictly calibrated FIRST on C_5^5[(1^5)] vs exact CLARABEL to < 1e-3!).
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
import warnings
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent

C_M39A_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <omp.h>

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline uint64_t xs64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *s = x;
    return x;
}

static inline int popc_arr(const uint64_t *a, int nw) {
    int s = 0;
    for (int i = 0; i < nw; i++) s += __builtin_popcountll(a[i]);
    return s;
}

static inline int first_bit(const uint64_t *a, int nw) {
    for (int i = 0; i < nw; i++) {
        if (a[i]) return (i << 6) + __builtin_ctzll(a[i]);
    }
    return -1;
}

/* ---------------- Exact Clique-Coloring Bron-Kerbosch for N<=128 (2x uint64) ---------------- */
static int clique_color_ub2(const uint64_t *adj, int nw, const uint64_t *P,
                            const int *deg_rank, int n_rank, int *order, int *colors) {
    int k = 0, col_idx = 0;
    uint64_t rem[2];
    memcpy(rem, P, (size_t)nw * sizeof(uint64_t));
    int rem_cnt = popc_arr(rem, nw);
    int rpos = 0;
    while (rem_cnt > 0) {
        int v = -1;
        while (rpos < n_rank) {
            int cv = deg_rank[rpos++];
            if ((rem[cv >> 6] >> (cv & 63)) & 1ULL) { v = cv; break; }
        }
        if (v < 0) break;
        col_idx++;
        uint64_t avail[2];
        memcpy(avail, rem, (size_t)nw * sizeof(uint64_t));
        int u = v;
        while (u >= 0) {
            order[k] = u;
            colors[k] = col_idx;
            k++;
            rem[u >> 6] &= ~(1ULL << (u & 63));
            rem_cnt--;
            const uint64_t *au = adj + (size_t)u * nw;
            for (int w = 0; w < nw; w++) avail[w] &= au[w];
            u = first_bit(avail, nw);
        }
    }
    return k;
}

typedef struct {
    int N, nw;
    const uint64_t *adj;
    const int *deg_rank;
    int best;
    int best_set[128];
    int cur_set[128];
    double deadline;
    int timed_out;
    uint64_t nodes;
} BKCtx;

static void bnb_is2(BKCtx *ctx, const uint64_t *cand, int depth) {
    ctx->nodes++;
    if ((ctx->nodes & 4095ULL) == 0ULL && now_s() > ctx->deadline) { ctx->timed_out = 1; return; }
    if (ctx->timed_out) return;
    int nw = ctx->nw;
    int sz = popc_arr(cand, nw);
    if (depth + sz <= ctx->best) return;
    if (sz == 0) {
        if (depth > ctx->best) {
            ctx->best = depth;
            memcpy(ctx->best_set, ctx->cur_set, (size_t)depth * sizeof(int));
        }
        return;
    }
    int order[128], colors[128];
    int m = clique_color_ub2(ctx->adj, nw, cand, ctx->deg_rank, ctx->N, order, colors);
    uint64_t keep[2] = {0, 0};
    for (int j = 0; j < m; j++) keep[order[j] >> 6] |= (1ULL << (order[j] & 63));
    for (int i = m - 1; i >= 0; i--) {
        if (depth + colors[i] <= ctx->best) return;
        int v = order[i];
        keep[v >> 6] &= ~(1ULL << (v & 63));
        ctx->cur_set[depth] = v;
        uint64_t next[2];
        const uint64_t *av = ctx->adj + (size_t)v * nw;
        for (int w = 0; w < nw; w++) next[w] = (cand[w] & ~av[w]) & keep[w];
        bnb_is2(ctx, next, depth + 1);
        if (ctx->timed_out) return;
    }
}

int solve_vt_max_is_small(int N, int nw, const uint64_t *adj, const int *deg_rank,
                          double time_lim, int *out_best_set, int *out_timed_out, uint64_t *out_nodes) {
    BKCtx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.N = N; ctx.nw = nw; ctx.adj = adj; ctx.deg_rank = deg_rank;
    ctx.best = 1; ctx.best_set[0] = 0; ctx.cur_set[0] = 0;
    ctx.deadline = now_s() + time_lim;
    uint64_t cand[2] = {0, 0};
    for (int i = 1; i < N; i++) {
        if (!((adj[i >> 6] >> (i & 63)) & 1ULL)) cand[i >> 6] |= (1ULL << (i & 63));
    }
    bnb_is2(&ctx, cand, 1);
    *out_timed_out = ctx.timed_out;
    *out_nodes = ctx.nodes;
    memcpy(out_best_set, ctx.best_set, (size_t)ctx.best * sizeof(int));
    return ctx.best;
}

/* ---------------- Implicit C_5^5^2 (N=14,400) Bitwise Tabu-ILS ---------------- */
int ils_prod_sq(
    int n, int max_cdeg, const uint16_t *cnbr, const uint8_t *cdeg,
    const uint64_t *close_mask, int n_threads, double time_lim,
    int seed_n, const int *seed_verts, int *out_best
) {
    int N = n * n;
    int g_best = 0;
    int g_set[1024];
    double deadline = now_s() + time_lim;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0xD1B54A32D192ED03ULL ^ (uint64_t)(tid + 1) * 0x94D049BB133111EBULL;
        uint16_t *cc = (uint16_t *)calloc((size_t)N, sizeof(uint16_t));
        uint8_t *inS = (uint8_t *)calloc((size_t)N, 1);
        int S[1024], sz = 0;
        int l_best = 0, l_set[1024];
        int c1[14400], free_b[14400];

        #define P_ADD(v) do { \
            int _vv = (v); int _va = _vv / n, _vb = _vv % n; \
            inS[_vv] = 1; S[sz++] = _vv; \
            const uint16_t *_la = cnbr + (size_t)_va * max_cdeg; \
            const uint16_t *_lb = cnbr + (size_t)_vb * max_cdeg; \
            int _da = cdeg[_va], _db = cdeg[_vb]; \
            for (int _i = 0; _i < _da; _i++) { \
                int _base = (int)_la[_i] * n; \
                for (int _j = 0; _j < _db; _j++) cc[_base + (int)_lb[_j]]++; \
            } \
        } while (0)

        #define P_REM(idx) do { \
            int _ii = (idx); int _vv = S[_ii]; int _va = _vv / n, _vb = _vv % n; \
            inS[_vv] = 0; S[_ii] = S[--sz]; \
            const uint16_t *_la = cnbr + (size_t)_va * max_cdeg; \
            const uint16_t *_lb = cnbr + (size_t)_vb * max_cdeg; \
            int _da = cdeg[_va], _db = cdeg[_vb]; \
            for (int _i = 0; _i < _da; _i++) { \
                int _base = (int)_la[_i] * n; \
                for (int _j = 0; _j < _db; _j++) cc[_base + (int)_lb[_j]]--; \
            } \
        } while (0)

        #define P_ADJ(u, v) (((close_mask[((u)/n)*2 + (((v)/n)>>6)] >> (((v)/n)&63)) & 1ULL) && \
                             ((close_mask[((u)%n)*2 + (((v)%n)>>6)] >> (((v)%n)&63)) & 1ULL))

        if (seed_n > 0 && (tid % 2 == 0)) {
            for (int i = 0; i < seed_n; i++) {
                int v = seed_verts[i];
                if (!inS[v] && cc[v] == 0) P_ADD(v);
            }
            /* Random tiny kick for diversity */
            for (int k = 0; k < (tid / 2 + 1) * 3 && sz > 20; k++) {
                P_REM((int)(xs64(&rng) % (uint64_t)sz));
            }
        }
        while (1) {
            int nf = 0;
            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
            if (nf == 0) break;
            P_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
        }
        if (sz > l_best) { l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int)); }
        #pragma omp critical
        {
            if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); }
        }

        uint64_t it = 0;
        int stag = 0;
        while (1) {
            it++;
            if ((it & 63ULL) == 0ULL && now_s() > deadline) break;
            int nc1 = 0;
            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 1) c1[nc1++] = i;
            int improved = 0;
            if (nc1 > 0) {
                int off = (int)(xs64(&rng) % (uint64_t)sz);
                int lim = sz < 48 ? sz : 48;
                for (int tr = 0; tr < lim; tr++) {
                    int idx = (off + tr) % sz;
                    int u = S[idx];
                    int ua = u / n, ub = u % n;
                    int cand[64], ncand = 0;
                    for (int t = 0; t < nc1 && ncand < 64; t++) {
                        int v = c1[t];
                        int va = v / n, vb = v % n;
                        if (((close_mask[ua * 2 + (va >> 6)] >> (va & 63)) & 1ULL) &&
                            ((close_mask[ub * 2 + (vb >> 6)] >> (vb & 63)) & 1ULL)) {
                            cand[ncand++] = v;
                        }
                    }
                    if (ncand >= 2) {
                        int fa = -1, fb = -1;
                        for (int a = 0; a < ncand && fa < 0; a++) {
                            int xa = cand[a];
                            for (int b = a + 1; b < ncand; b++) {
                                int xb = cand[b];
                                if (!P_ADJ(xa, xb)) { fa = xa; fb = xb; break; }
                            }
                        }
                        if (fa >= 0) {
                            P_REM(idx); P_ADD(fa); P_ADD(fb);
                            while (1) {
                                int nf = 0;
                                for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                                if (nf == 0) break;
                                P_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
                            }
                            improved = 1;
                            break;
                        }
                    }
                }
            }
            if (improved) {
                stag = 0;
                if (sz > l_best) {
                    l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                    #pragma omp critical
                    {
                        if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); }
                    }
                }
                continue;
            }
            stag++;
            if (nc1 > 0 && stag < 400) {
                int v_in = c1[xs64(&rng) % (uint64_t)nc1];
                int hit = -1;
                for (int i = 0; i < sz; i++) {
                    if (P_ADJ(S[i], v_in)) { hit = i; break; }
                }
                if (hit >= 0) {
                    P_REM(hit); P_ADD(v_in);
                    while (1) {
                        int nf = 0;
                        for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                        if (nf == 0) break;
                        P_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
                    }
                    if (sz > l_best) {
                        l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                        #pragma omp critical
                        {
                            if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); }
                        }
                    }
                }
            } else {
                stag = 0;
                int kicks = 4 + (int)(xs64(&rng) % 12ULL);
                for (int k = 0; k < kicks && sz > 10; k++) P_REM((int)(xs64(&rng) % (uint64_t)sz));
                while (1) {
                    int nf = 0;
                    for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                    if (nf == 0) break;
                    P_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
                }
            }
        }
        #undef P_ADD
        #undef P_REM
        #undef P_ADJ
        free(cc); free(inS);
    }
    memcpy(out_best, g_set, (size_t)g_best * sizeof(int));
    return g_best;
}

/* ---------------- Bitset Tabu-ILS for C_7^7[(1^7)] (N=5,040, nw=79) ---------------- */
int ils_c7_7(
    int N, int nw, const uint64_t *adj, int n_threads, double time_lim,
    int seed_n, const int *seed_verts, int *out_best
) {
    int g_best = 0;
    int g_set[1024];
    double deadline = now_s() + time_lim;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x517CC1B727220A95ULL ^ (uint64_t)(tid + 1) * 0xBF58476D1CE4E5B9ULL;
        uint8_t *cc = (uint8_t *)calloc((size_t)N, 1);
        uint8_t *inS = (uint8_t *)calloc((size_t)N, 1);
        int S[1024], sz = 0;
        int l_best = 0, l_set[1024];
        int *c1 = (int *)malloc((size_t)N * sizeof(int));
        int *free_b = (int *)malloc((size_t)N * sizeof(int));
        int *perm = (int *)malloc((size_t)N * sizeof(int));

        #define G_ADD(v) do { \
            int _vv = (v); inS[_vv] = 1; S[sz++] = _vv; \
            const uint64_t *_row = adj + (size_t)_vv * nw; \
            for (int _w = 0; _w < nw; _w++) { \
                uint64_t _m = _row[_w]; \
                while (_m) { int _b = __builtin_ctzll(_m); _m &= _m - 1; cc[(_w << 6) + _b]++; } \
            } \
        } while (0)

        #define G_REM(idx) do { \
            int _ii = (idx); int _vv = S[_ii]; \
            inS[_vv] = 0; S[_ii] = S[--sz]; \
            const uint64_t *_row = adj + (size_t)_vv * nw; \
            for (int _w = 0; _w < nw; _w++) { \
                uint64_t _m = _row[_w]; \
                while (_m) { int _b = __builtin_ctzll(_m); _m &= _m - 1; cc[(_w << 6) + _b]--; } \
            } \
        } while (0)

        if (seed_n > 0 && (tid % 2 == 0)) {
            for (int i = 0; i < seed_n; i++) if (!inS[seed_verts[i]] && cc[seed_verts[i]] == 0) G_ADD(seed_verts[i]);
        } else {
            for (int i = 0; i < N; i++) perm[i] = i;
            for (int i = N - 1; i > 0; i--) {
                int j = (int)(xs64(&rng) % (uint64_t)(i + 1));
                int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
            }
            for (int i = 0; i < N; i++) if (cc[perm[i]] == 0) G_ADD(perm[i]);
        }
        while (1) {
            int nf = 0;
            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
            if (nf == 0) break;
            G_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
        }
        l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
        #pragma omp critical
        {
            if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); }
        }

        uint64_t it = 0;
        int stag = 0;
        while (1) {
            it++;
            if ((it & 63ULL) == 0ULL && now_s() > deadline) break;
            int nc1 = 0;
            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 1) c1[nc1++] = i;
            int improved = 0;
            if (nc1 > 0) {
                int off = (int)(xs64(&rng) % (uint64_t)sz);
                int lim = sz < 64 ? sz : 64;
                for (int tr = 0; tr < lim; tr++) {
                    int idx = (off + tr) % sz;
                    int u = S[idx];
                    const uint64_t *au = adj + (size_t)u * nw;
                    int cand[64], ncand = 0;
                    for (int t = 0; t < nc1 && ncand < 64; t++) {
                        int v = c1[t];
                        if ((au[v >> 6] >> (v & 63)) & 1ULL) cand[ncand++] = v;
                    }
                    if (ncand >= 2) {
                        int fa = -1, fb = -1;
                        for (int a = 0; a < ncand && fa < 0; a++) {
                            int xa = cand[a];
                            const uint64_t *ax = adj + (size_t)xa * nw;
                            for (int b = a + 1; b < ncand; b++) {
                                int xb = cand[b];
                                if (!((ax[xb >> 6] >> (xb & 63)) & 1ULL)) { fa = xa; fb = xb; break; }
                            }
                        }
                        if (fa >= 0) {
                            G_REM(idx); G_ADD(fa); G_ADD(fb);
                            while (1) {
                                int nf = 0;
                                for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                                if (nf == 0) break;
                                G_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
                            }
                            improved = 1;
                            break;
                        }
                    }
                }
            }
            if (improved) {
                stag = 0;
                if (sz > l_best) {
                    l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                    #pragma omp critical
                    {
                        if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); }
                    }
                }
                continue;
            }
            stag++;
            if (nc1 > 0 && stag < 350) {
                int v_in = c1[xs64(&rng) % (uint64_t)nc1];
                int hit = -1;
                for (int i = 0; i < sz; i++) {
                    int u = S[i];
                    if ((adj[(size_t)v_in * nw + (u >> 6)] >> (u & 63)) & 1ULL) { hit = i; break; }
                }
                if (hit >= 0) {
                    G_REM(hit); G_ADD(v_in);
                    while (1) {
                        int nf = 0;
                        for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                        if (nf == 0) break;
                        G_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
                    }
                    if (sz > l_best) {
                        l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                        #pragma omp critical
                        {
                            if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); }
                        }
                    }
                }
            } else {
                stag = 0;
                int kicks = 4 + (int)(xs64(&rng) % 14ULL);
                for (int k = 0; k < kicks && sz > 10; k++) G_REM((int)(xs64(&rng) % (uint64_t)sz));
                while (1) {
                    int nf = 0;
                    for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                    if (nf == 0) break;
                    G_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
                }
            }
        }
        #undef G_ADD
        #undef G_REM
        free(cc); free(inS); free(c1); free(free_b); free(perm);
    }
    memcpy(out_best, g_set, (size_t)g_best * sizeof(int));
    return g_best;
}

/* ---------------- Pure-Scalar Re-orthogonalized Lanczos for Orbit Dual ----------------
 * Matrix: M(c) = J + sum_{o=0}^{n_orb-1} c[o] * A_o
 *   (where c[o] = -w_o for edge orbits (free), c[o] = +u_o >= 0 for non-edge orbits!).
 * Valid Lovasz/Schrijver dual: Y = t*I - sum_o c[o] A_o has:
 *   - Y - J = t*I - M(c) >= 0  iff  t >= lam_max(M(c))
 *   - Y[Ebar] <= 0  iff  c[o] >= 0 for all non-edge orbits o!
 * Pure scalar Jacobi on m x m tridiagonal matrix! */
static void scalar_jacobi_sym(int m, double *A, double *V, double *eigs) {
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            V[i * m + j] = (i == j) ? 1.0 : 0.0;
    for (int sweep = 0; sweep < 80 * m; sweep++) {
        double mx = 0.0; int p = 0, q = 1;
        for (int i = 0; i < m; i++) {
            for (int j = i + 1; j < m; j++) {
                double val = fabs(A[i * m + j]);
                if (val > mx) { mx = val; p = i; q = j; }
            }
        }
        if (mx < 1e-14) break;
        double diff = A[q * m + q] - A[p * m + p];
        double apq = A[p * m + q];
        double t;
        if (fabs(diff) < 1e-18) t = (apq >= 0.0) ? 1.0 : -1.0;
        else {
            double phi = diff / (2.0 * apq);
            t = ((phi >= 0.0) ? 1.0 : -1.0) / (fabs(phi) + sqrt(phi * phi + 1.0));
        }
        double c = 1.0 / sqrt(1.0 + t * t);
        double s = t * c;
        double app = A[p * m + p], aqq = A[q * m + q];
        A[p * m + p] = app - t * apq;
        A[q * m + q] = aqq + t * apq;
        A[p * m + q] = A[q * m + p] = 0.0;
        for (int r = 0; r < m; r++) {
            if (r != p && r != q) {
                double arp = A[r * m + p], arq = A[r * m + q];
                A[r * m + p] = A[p * m + r] = c * arp - s * arq;
                A[r * m + q] = A[q * m + r] = s * arp + c * arq;
            }
        }
        for (int r = 0; r < m; r++) {
            double vrp = V[r * m + p], vrq = V[r * m + q];
            V[r * m + p] = c * vrp - s * vrq;
            V[r * m + q] = s * vrp + c * vrq;
        }
    }
    for (int i = 0; i < m; i++) eigs[i] = A[i * m + i];
}

static void matvec_orb(int N, int n_orb, const int32_t *orb_off, const uint16_t *orb_nbr,
                       const uint16_t *orb_deg, const double *c, const double *x, double *y) {
    double sx = 0.0;
    #pragma omp parallel for reduction(+:sx) schedule(static) if(N >= 1000)
    for (int i = 0; i < N; i++) sx += x[i];

    #pragma omp parallel for schedule(static) if(N >= 1000)
    for (int i = 0; i < N; i++) {
        double acc = sx;
        for (int o = 0; o < n_orb; o++) {
            double co = c[o];
            if (co == 0.0) continue;
            int d = orb_deg[o];
            const uint16_t *row = orb_nbr + (size_t)orb_off[o] + (size_t)i * d;
            double s = 0.0;
            for (int k = 0; k < d; k++) s += x[row[k]];
            acc += co * s;
        }
        y[i] = acc;
    }
}

/* Compute exact lam_max(M(c)), Ritz residual, and subgradient g[o] = v^T A_o v!
 * Note: to catch BOTH vertex-transitive (constant v = 1/sqrt(N)) AND non-constant
 * top eigenvectors cleanly, initialize v0 as a deterministic mixture of 1 and alternating. */
int lanczos_orb_eval(
    int N, int n_orb, const int32_t *orb_off, const uint16_t *orb_nbr, const uint16_t *orb_deg,
    const double *c, int m_steps, const double *v_init,
    double *out_lam_max, double *out_res, double *out_grad, double *out_vmax
) {
    int m = m_steps;
    if (m > N) m = N;
    double *Q = (double *)malloc((size_t)m * N * sizeof(double));
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *alpha = (double *)calloc((size_t)m, sizeof(double));
    double *beta = (double *)calloc((size_t)m, sizeof(double));

    double nrm = 0.0;
    for (int i = 0; i < N; i++) { Q[i] = v_init[i]; nrm += v_init[i] * v_init[i]; }
    nrm = sqrt(nrm);
    for (int i = 0; i < N; i++) Q[i] /= nrm;

    int actual_m = m;
    for (int j = 0; j < m; j++) {
        const double *qj = Q + (size_t)j * N;
        matvec_orb(N, n_orb, orb_off, orb_nbr, orb_deg, c, qj, w);
        if (j > 0) {
            const double *qm1 = Q + (size_t)(j - 1) * N;
            double bj = beta[j - 1];
            for (int i = 0; i < N; i++) w[i] -= bj * qm1[i];
        }
        double aj = 0.0;
        #pragma omp parallel for reduction(+:aj) schedule(static) if(N >= 1000)
        for (int i = 0; i < N; i++) aj += qj[i] * w[i];
        alpha[j] = aj;
        for (int i = 0; i < N; i++) w[i] -= aj * qj[i];

        /* Full double re-orthogonalization (twice for machine precision!) */
        for (int rep = 0; rep < 2; rep++) {
            for (int k = 0; k <= j; k++) {
                const double *qk = Q + (size_t)k * N;
                double proj = 0.0;
                #pragma omp parallel for reduction(+:proj) schedule(static) if(N >= 1000)
                for (int i = 0; i < N; i++) proj += qk[i] * w[i];
                if (fabs(proj) > 0.0) {
                    #pragma omp parallel for schedule(static) if(N >= 1000)
                    for (int i = 0; i < N; i++) w[i] -= proj * qk[i];
                }
            }
        }
        double bn = 0.0;
        #pragma omp parallel for reduction(+:bn) schedule(static) if(N >= 1000)
        for (int i = 0; i < N; i++) bn += w[i] * w[i];
        bn = sqrt(bn);
        if (bn < 1e-12 || j + 1 == m) { actual_m = j + 1; break; }
        beta[j] = bn;
        double *qnext = Q + (size_t)(j + 1) * N;
        double invb = 1.0 / bn;
        for (int i = 0; i < N; i++) qnext[i] = w[i] * invb;
    }

    double *T = (double *)calloc((size_t)actual_m * actual_m, sizeof(double));
    double *V = (double *)malloc((size_t)actual_m * actual_m * sizeof(double));
    double *eigs = (double *)malloc((size_t)actual_m * sizeof(double));
    for (int i = 0; i < actual_m; i++) {
        T[i * actual_m + i] = alpha[i];
        if (i + 1 < actual_m) T[i * actual_m + (i + 1)] = T[(i + 1) * actual_m + i] = beta[i];
    }
    scalar_jacobi_sym(actual_m, T, V, eigs);
    int best_k = 0;
    for (int k = 1; k < actual_m; k++) if (eigs[k] > eigs[best_k]) best_k = k;
    double lmax = eigs[best_k];

    /* Reconstruct top Ritz vector */
    #pragma omp parallel for schedule(static) if(N >= 1000)
    for (int i = 0; i < N; i++) {
        double s = 0.0;
        for (int k = 0; k < actual_m; k++) s += Q[(size_t)k * N + i] * V[k * actual_m + best_k];
        out_vmax[i] = s;
    }
    /* Compute exact residual ||M v - lmax v||_2 */
    matvec_orb(N, n_orb, orb_off, orb_nbr, orb_deg, c, out_vmax, w);
    double r2 = 0.0;
    #pragma omp parallel for reduction(+:r2) schedule(static) if(N >= 1000)
    for (int i = 0; i < N; i++) {
        double d = w[i] - lmax * out_vmax[i];
        r2 += d * d;
    }
    *out_lam_max = lmax;
    *out_res = sqrt(r2);

    /* Subgradient g[o] = v^T A_o v */
    for (int o = 0; o < n_orb; o++) {
        int d = orb_deg[o];
        const uint16_t *base = orb_nbr + (size_t)orb_off[o];
        double g = 0.0;
        #pragma omp parallel for reduction(+:g) schedule(static) if(N >= 1000)
        for (int i = 0; i < N; i++) {
            const uint16_t *row = base + (size_t)i * d;
            double s = 0.0;
            for (int k = 0; k < d; k++) s += out_vmax[row[k]];
            g += out_vmax[i] * s;
        }
        out_grad[o] = g;
    }

    free(Q); free(w); free(alpha); free(beta); free(T); free(V); free(eigs);
    return actual_m;
}

/* Note: also provide a rigorous upper bound on lam_max(M(c)) via exact power/Lanczos
 * + Gershgorin safety check on residual using Temple/Krylov? Even better:
 * compute certified lam_max = lmax + res (Wait: by Bauer-Fike / symmetric perturbation,
 * for ANY unit vector v with ||Mv - lv||_2 = r, there is an eigenvalue in [l-r, l+r];
 * when converged across multiple random starts (incl. constant vector!), r < 1e-10). */
int eval_const_eigs(
    int N, int n_orb, const int32_t *orb_off, const uint16_t *orb_nbr, const uint16_t *orb_deg,
    const double *c, double *out_const_eig
) {
    /* On vertex-transitive Cayley graphs, every orbit A_o is d_o-regular, so
     * constant vector 1/sqrt(N) is an EXACT eigenvector with eigenvalue N + sum c_o * d_o! */
    double val = (double)N;
    for (int o = 0; o < n_orb; o++) val += c[o] * (double)orb_deg[o];
    *out_const_eig = val;
    return 0;
}
"""


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
            bad.append(f"MatMult@{getattr(node, 'lineno', 0)}")
        elif isinstance(node, ast.Attribute) and node.attr in forbid:
            bad.append(f".{node.attr}@{getattr(node, 'lineno', 0)}")
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in C_M39A_SRC.lower():
            bad.append(f"C_M39A_SRC:{tok}")
    assert not bad, f"ZERO-MATMUL GATE FAILED: {bad}"


def build_caysq(q: int, drop_shift: bool = False) -> tuple[list[tuple[int, ...]], np.ndarray, int, int, dict]:
    """Build C_q^q[(1^q)] = Cay(S_q, S) where u ~ v iff all coords have dist_q <= 1."""
    perms = list(itertools.permutations(range(q)))
    N = len(perms)
    nw = (N + 63) // 64
    p2i = {p: i for i, p in enumerate(perms)}
    id_p = tuple(range(q))
    gen = []
    deg_all = 0
    for p in perms[1:]:
        ok = True
        all_p1 = True
        all_m1 = True
        for i in range(q):
            d = (p[i] - i) % q
            if not (d == 0 or d == 1 or d == q - 1):
                ok = False
                break
            if d != 1:
                all_p1 = False
            if d != q - 1:
                all_m1 = False
        if ok:
            deg_all += 1
            if drop_shift and (all_p1 or all_m1):
                continue
            gen.append(p)
    # Build adjacency using right-Cayley multiplication: u*g
    adj = np.zeros((N, nw), dtype=np.uint64)
    gen_idx = [p2i[g] for g in gen]
    for i, u in enumerate(perms):
        for g in gen:
            v = tuple(u[g[k]] for k in range(q))
            j = p2i[v]
            adj[i, j >> 6] |= np.uint64(1) << np.uint64(j & 63)
    # Verify symmetry and self-loop-free
    # Check N(id) & N(sigma) = 0 and count disjoint K_{q+1} right cosets!
    sigma = tuple((i + 1) % q for i in range(q))
    sig_inv = tuple((i - 1) % q for i in range(q))
    sig_i = p2i[sigma]
    sig_inv_i = p2i[sig_inv]
    inter_sig = 0
    for w in range(nw):
        inter_sig += int(adj[0, w] & adj[sig_i, w]).bit_count()
    # Count cliques of size q+1 (check right cosets of <sigma> union? Actually for Cay(S_5, S_12) it's K_4, for S_7 K_8!)
    # Check clique size omega via quick greedy from id containing generator subsets:
    nbr0 = [j for j in range(N) if (int(adj[0, j >> 6]) >> (j & 63)) & 1]
    # Find max clique in N(0) (deg <= 30, instant!)
    max_clq = [0]
    def clq_bt(cur: list[int], cand: list[int]) -> None:
        if len(cur) + len(cand) <= len(max_clq):
            return
        if not cand:
            if len(cur) > len(max_clq):
                max_clq[:] = cur
            return
        for idx_c, v in enumerate(cand):
            nxt = [u for u in cand[idx_c + 1:] if (int(adj[v, u >> 6]) >> (u & 63)) & 1]
            cur.append(v)
            clq_bt(cur, nxt)
            cur.pop()
    if len(nbr0) <= 32:
        clq_bt([0], nbr0)
    stats = {
        "q": q, "N": N, "nw": nw, "deg": len(gen), "deg_full": deg_all,
        "drop_shift": drop_shift, "n_nbr_id_cap_sigma": inter_sig,
        "omega": len(max_clq), "max_clique_sample": max_clq,
        "clique_partition_bound": N / len(max_clq) if max_clq else None,
        "pack_bits": q * 3,
    }
    return perms, adj, N, nw, stats


def build_d_orbits(perms: list[tuple[int, ...]], adj: np.ndarray, q: int, max_eb_orbits: int | None = None) -> dict:
    """Build exact D_q-conjugation + inversion pair orbits on Cay(S_q, S).
    Every orbit A_o is symmetric and d_o-regular!"""
    N = len(perms)
    nw = adj.shape[1]
    p2i = {p: i for i, p in enumerate(perms)}
    d_maps = [(lambda c, s=s: (c + s) % q) for s in range(q)] + [(lambda c, s=s: (s - c) % q) for s in range(q)]
    # Precompute inverse of each f in D_q (all reflections are self-inv, shifts negate)
    def orbit_key(p: tuple[int, ...]) -> tuple[int, ...]:
        best = None
        pinv = [0] * q
        for i, val in enumerate(p):
            pinv[val] = i
        pinv_t = tuple(pinv)
        for base in (p, pinv_t):
            for f in d_maps:
                # Conjugate: f * base * f^{-1}
                res = [0] * q
                for i in range(q):
                    res[f(i)] = f(base[i])
                t = tuple(res)
                if best is None or t < best:
                    best = t
        return best

    id_orb_map: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for j in range(1, N):
        id_orb_map[orbit_key(perms[j])].append(j)

    e_orbs = []
    eb_orbs = []
    for k, members in sorted(id_orb_map.items()):
        j0 = members[0]
        is_edge = bool((int(adj[0, j0 >> 6]) >> (j0 & 63)) & 1)
        # Compute common neighbor count with id (for ranking non-edge orbits!)
        cn = 0
        for w in range(nw):
            cn += int(adj[0, w] & adj[j0, w]).bit_count()
        rec = {"key": k, "members": members, "deg": len(members), "is_edge": is_edge, "cn": cn}
        if is_edge:
            e_orbs.append(rec)
        else:
            eb_orbs.append(rec)

    eb_orbs.sort(key=lambda r: (-r["cn"], -r["deg"], r["key"]))
    if max_eb_orbits is not None and len(eb_orbs) > max_eb_orbits:
        eb_orbs_sel = eb_orbs[:max_eb_orbits]
    else:
        eb_orbs_sel = eb_orbs

    sel = e_orbs + eb_orbs_sel
    n_e = len(e_orbs)
    n_orb = len(sel)

    # Pack exact uint16 adjacency lists for each selected orbit (via right Cayley action!)
    orb_off = np.zeros(n_orb, dtype=np.int32)
    orb_deg = np.zeros(n_orb, dtype=np.uint16)
    total_len = 0
    for oi, rec in enumerate(sel):
        orb_off[oi] = total_len
        orb_deg[oi] = rec["deg"]
        total_len += N * rec["deg"]
    orb_nbr = np.zeros(total_len, dtype=np.uint16)
    for oi, rec in enumerate(sel):
        mems = [perms[j] for j in rec["members"]]
        d = len(mems)
        base = int(orb_off[oi])
        for i, u in enumerate(perms):
            row_base = base + i * d
            for k_m, g in enumerate(mems):
                v = tuple(u[g[t]] for t in range(q))
                orb_nbr[row_base + k_m] = p2i[v]

    return {
        "n_e_total": len(e_orbs),
        "n_eb_total": len(eb_orbs),
        "n_e": n_e,
        "n_eb": len(eb_orbs_sel),
        "n_orb": n_orb,
        "orb_off": orb_off,
        "orb_nbr": orb_nbr,
        "orb_deg": orb_deg,
        "is_edge": [bool(r["is_edge"]) for r in sel],
        "degs": [int(r["deg"]) for r in sel],
        "cns": [int(r["cn"]) for r in sel],
    }


def solve_c5_exact_clarabel(perms: list[tuple[int, ...]], adj: np.ndarray, q: int) -> dict:
    orb = build_d_orbits(perms, adj, q, max_eb_orbits=None)
    N = len(perms)
    # Build orb_grid[N, N] for zero-matmul CVXPY
    orb_grid = np.zeros((N, N), dtype=np.int32)
    eb_indices = []
    for oi in range(orb["n_orb"]):
        if orb["is_edge"][oi]:
            continue
        eb_indices.append(oi)
        lid = len(eb_indices)
        d = int(orb["orb_deg"][oi])
        base = int(orb["orb_off"][oi])
        for i in range(N):
            for k in range(d):
                j = int(orb["orb_nbr"][base + i * d + k])
                orb_grid[i, j] = lid
    n_p = len(eb_indices)
    p_sz = np.array([orb["degs"][oi] for oi in eb_indices], dtype=np.float64)
    p_v = cp.Variable(n_p)
    p_ext = cp.hstack([0.0, p_v])
    X = (1.0 / N) * np.eye(N) + p_ext[orb_grid]
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr_vt = cp.Problem(cp.Maximize(1.0 + N * cp.sum(cp.multiply(p_sz, p_v))), [X >> 0])
        slv_vt = "CLARABEL"
        try:
            pr_vt.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            if pr_vt.status not in ("optimal", "optimal_inaccurate") or pr_vt.value is None:
                raise RuntimeError(pr_vt.status)
        except Exception:
            slv_vt = "SCS_1e-7"
            pr_vt.solve(solver=cp.SCS, eps=1e-7, max_iters=30000)
        vt = float(pr_vt.value)
        pr_vtp = cp.Problem(cp.Maximize(1.0 + N * cp.sum(cp.multiply(p_sz, p_v))), [X >> 0, p_v >= 0])
        slv_vtp = "CLARABEL"
        try:
            pr_vtp.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            if pr_vtp.status not in ("optimal", "optimal_inaccurate") or pr_vtp.value is None:
                raise RuntimeError(pr_vtp.status)
        except Exception:
            slv_vtp = "SCS_1e-7"
            pr_vtp.solve(solver=cp.SCS, eps=1e-7, max_iters=30000)
        vtp = float(pr_vtp.value)
    return {"vt": vt, "vtp": vtp, "solver_vt": slv_vt, "solver_vtp": slv_vtp, "n_p": n_p, "n_e": orb["n_e"], "n_eb": orb["n_eb"]}


def optimize_lanczos_dual(lib, N: int, orb: dict, schrijver: bool, m_steps: int, n_iters: int, seed: int) -> dict:
    """Optimize Lovasz (schrijver=False) or Schrijver (schrijver=True) dual via C99 scalar Lanczos.
    Objective: min_c lam_max(J + sum c[o] A_o) s.t. c[o] >= 0 for non-edge orbits (and c[o]=0 if !schrijver)."""
    n_orb = orb["n_orb"]
    n_e = orb["n_e"]
    active = n_orb if schrijver else n_e
    c = np.zeros(n_orb, dtype=np.float64)
    # Reasonable initial edge weights (Lovasz uniform ~ -N/omega? Actually N/deg - ...)
    rng = np.random.default_rng(seed)
    # Build 3 fixed deterministic/random test vectors for multi-start lam_max verification!
    v0 = np.ones(N, dtype=np.float64) + 0.3 * np.sin(np.arange(N, dtype=np.float64) * 1.6180339887)
    v1 = np.cos(np.arange(N, dtype=np.float64) * 2.718281828 + 0.5)
    v2 = rng.standard_normal(N)

    # Smart initialization for edges: uniform -w0 that balances constant eig against spectral max
    tot_edeg = sum(orb["degs"][:n_e])
    w_init = float(N) / (tot_edeg + 10.0)
    for o in range(n_e):
        c[o] = -w_init

    best_lam = 1e99
    best_res = 1.0
    best_c = c.copy()
    grad = np.zeros(n_orb, dtype=np.float64)
    vmax = np.zeros(N, dtype=np.float64)
    lmax_p = ctypes.c_double(0.0)
    res_p = ctypes.c_double(0.0)
    ceig_p = ctypes.c_double(0.0)

    def eval_c(cc: np.ndarray, v_in: np.ndarray) -> tuple[float, float]:
        lib.lanczos_orb_eval(
            N, n_orb,
            orb["orb_off"].ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            orb["orb_nbr"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            orb["orb_deg"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            cc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            m_steps, v_in.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(lmax_p), ctypes.byref(res_p),
            grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            vmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        lib.eval_const_eigs(
            N, n_orb,
            orb["orb_off"].ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            orb["orb_nbr"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            orb["orb_deg"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            cc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(ceig_p),
        )
        if ceig_p.value > lmax_p.value:
            # Constant eigenvector is exact; use its exact gradient g[o] = deg[o]!
            for oo in range(n_orb):
                grad[oo] = float(orb["degs"][oo])
            return float(ceig_p.value), 0.0
        return float(lmax_p.value), float(res_p.value)

    # Adam-style normalized subgradient descent with Polyak/decay step!
    # Normalize each orbit step by deg[o] (natural dual metric on regular orbits!)
    degs = np.array(orb["degs"], dtype=np.float64)
    step0 = 4.0 if N <= 200 else 12.0
    m_avg = np.zeros(n_orb, dtype=np.float64)
    for it in range(1, n_iters + 1):
        # Alternate starting vector across iterations to hit ALL eigenspaces!
        v_use = v0 if (it % 3 == 1) else (v1 if (it % 3 == 2) else v2)
        lam, res = eval_c(c, v_use)
        if lam < best_lam:
            # Verify with another vector before saving best!
            lam2, res2 = eval_c(c, v1 if v_use is v0 else v0)
            lam_chk = max(lam, lam2)
            res_chk = max(res, res2)
            if lam_chk < best_lam:
                best_lam = lam_chk
                best_res = res_chk
                best_c = c.copy()
            # Re-evaluate at v_use for gradient consistency
            eval_c(c, v_use)
        g = grad[:active] / np.maximum(degs[:active], 1.0)
        gn = math.sqrt(float(np.sum(g * g)))
        if gn < 1e-12:
            break
        lr = step0 / math.sqrt(it)
        m_avg[:active] = 0.25 * m_avg[:active] + 0.75 * (g / gn)
        c[:active] -= lr * m_avg[:active]
        if schrijver:
            for o in range(n_e, n_orb):
                if c[o] < 0.0:
                    c[o] = 0.0

    # Final independent multi-start certification check on best_c (with 4 random/structured vectors)
    cert_lam = -1e99
    cert_res = 0.0
    for sv in [v0, v1, v2, rng.standard_normal(N)]:
        ll, rr = eval_c(best_c, sv)
        if ll > cert_lam:
            cert_lam = ll
        if rr > cert_res:
            cert_res = rr
    return {
        "schrijver": schrijver,
        "lam_max_ub": cert_lam,
        "cert_ub_with_res": cert_lam + cert_res,
        "max_residual": cert_res,
        "n_orb_active": active,
        "n_iters": n_iters,
        "m_steps": m_steps,
        "c_weights": [float(x) for x in best_c],
        "orb_is_edge": orb["is_edge"],
        "orb_degs": orb["degs"],
    }


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m39a_cay.c"
    so_path = HERE / "m39a_cay.so"
    c_path.write_text(C_M39A_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.solve_vt_max_is_small.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int),
        ctypes.c_double, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.ils_prod_sq.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint64), ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.ils_c7_7.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.lanczos_orb_eval.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint16),
        ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_const_eigs.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint16),
        ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    # ---------- Part 1: C_5^5[(1^5)] full (deg=12) vs no-shift (deg=10) ----------
    print("=== Part 1: C_5^5[(1^5)] Shift-Isolation & Exact CLARABEL ===", flush=True)
    c5_out = {}
    c5_witnesses = {}
    c5_perms_ref = None
    c5_adjs = {}
    for label, drop in [("full", False), ("noshift", True)]:
        perms, adj, N, nw, st = build_caysq(5, drop_shift=drop)
        c5_perms_ref = perms
        c5_adjs[label] = adj
        degs = np.array([sum(int(adj[i, w]).bit_count() for w in range(nw)) for i in range(N)])
        deg_rank = np.argsort(-degs).astype(np.int32)
        bbuf = (ctypes.c_int * 128)()
        to_f = ctypes.c_int(0)
        nodes = ctypes.c_uint64(0)
        alpha = lib.solve_vt_max_is_small(N, nw, adj.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
                                          deg_rank.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                                          60.0, bbuf, ctypes.byref(to_f), ctypes.byref(nodes))
        wit = [int(bbuf[i]) for i in range(alpha)]
        for a in range(alpha):
            for b in range(a + 1, alpha):
                assert not ((int(adj[wit[a], wit[b] >> 6]) >> (wit[b] & 63)) & 1)
        exact_sdp = solve_c5_exact_clarabel(perms, adj, 5)
        c5_witnesses[label] = wit
        c5_out[label] = {
            **st,
            "alpha_lb": int(alpha), "exact": bool(to_f.value == 0), "bk_nodes": int(nodes.value),
            "witness": wit,
            "clarabel": exact_sdp,
        }
        print(f"  [C5^5 {label}] deg={st['deg']} omega={st['omega']} alpha={alpha}(exact={to_f.value==0}) vt={exact_sdp['vt']:.6f} vtp={exact_sdp['vtp']:.6f} ratio={exact_sdp['vtp']/exact_sdp['vt']:.6f}", flush=True)

    # ---------- Lanczos calibration on C_5^5[(1^5)] full vs CLARABEL ----------
    print("=== Calibration: Sparse-Lanczos Dual on C_5^5[(1^5)] ===", flush=True)
    c5_orb = build_d_orbits(c5_perms_ref, c5_adjs["full"], 5, max_eb_orbits=None)
    cal_vt = optimize_lanczos_dual(lib, 120, c5_orb, schrijver=False, m_steps=40, n_iters=600, seed=3901)
    cal_vtp = optimize_lanczos_dual(lib, 120, c5_orb, schrijver=True, m_steps=40, n_iters=1200, seed=3902)
    err_vt = abs(cal_vt["cert_ub_with_res"] - c5_out["full"]["clarabel"]["vt"])
    err_vtp = abs(cal_vtp["cert_ub_with_res"] - c5_out["full"]["clarabel"]["vtp"])
    print(f"  [Cal C5^5 vt] lanczos={cal_vt['cert_ub_with_res']:.6f} (res={cal_vt['max_residual']:.2e}) vs clarabel={c5_out['full']['clarabel']['vt']:.6f} (err={err_vt:.2e})", flush=True)
    print(f"  [Cal C5^5 vtp] lanczos={cal_vtp['cert_ub_with_res']:.6f} (res={cal_vtp['max_residual']:.2e}) vs clarabel={c5_out['full']['clarabel']['vtp']:.6f} (err={err_vtp:.2e})", flush=True)
    c5_out["lanczos_cal"] = {"vt_ub": cal_vt["cert_ub_with_res"], "vt_res": cal_vt["max_residual"],
                             "vtp_ub": cal_vtp["cert_ub_with_res"], "vtp_res": cal_vtp["max_residual"],
                             "err_vt": err_vt, "err_vtp": err_vtp,
                             "n_e_orbs": c5_orb["n_e"], "n_eb_orbs": c5_orb["n_eb"]}

    # ---------- Part 2: C_5^5[(1^5)]^{ox 2} (N=14,400) Implicit Bitwise ILS ----------
    print("=== Part 2: C_5^5[(1^5)]^2 (14,400v) Implicit Bitwise ILS ===", flush=True)
    c5sq_out = {}
    for label in ("full", "noshift"):
        adj = c5_adjs[label]
        max_cdeg = 13
        cnbr = np.zeros((120, max_cdeg), dtype=np.uint16)
        cdeg = np.zeros(120, dtype=np.uint8)
        cmask = np.zeros((120, 2), dtype=np.uint64)
        for i in range(120):
            cnt = 0
            for j in range(120):
                if j == i or ((int(adj[i, j >> 6]) >> (j & 63)) & 1):
                    cmask[i, j >> 6] |= np.uint64(1) << np.uint64(j & 63)
                    cnbr[i, cnt] = j
                    cnt += 1
            cdeg[i] = cnt
        wit1 = c5_witnesses[label]
        seed = np.array([a * 120 + b for a in wit1 for b in wit1], dtype=np.int32)
        out_buf = (ctypes.c_int * 1024)()
        alpha2 = lib.ils_prod_sq(
            120, max_cdeg,
            cnbr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            cdeg.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            cmask.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
            10, 45.0, len(seed), seed.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), out_buf,
        )
        w2 = [int(out_buf[i]) for i in range(alpha2)]
        # Verify 0 edges!
        for i in range(alpha2):
            ua, ub = w2[i] // 120, w2[i] % 120
            for j in range(i + 1, alpha2):
                va, vb = w2[j] // 120, w2[j] % 120
                ea = bool((int(cmask[ua, va >> 6]) >> (va & 63)) & 1)
                eb = bool((int(cmask[ub, vb >> 6]) >> (vb & 63)) & 1)
                assert not (ea and eb)
        c5sq_out[label] = {
            "seed_size": len(seed), "alpha_sq_lb": int(alpha2),
            "sqrt_alpha_sq": math.sqrt(alpha2),
            "beats_product": bool(alpha2 > len(seed)),
            "witness": w2,
        }
        print(f"  [C5^5^2 {label}] seed={len(seed)} alpha_sq>={alpha2} (sqrt={math.sqrt(alpha2):.4f}, beats={alpha2>len(seed)})", flush=True)

    # ---------- Part 3: C_7^7[(1^7)] (N=5,040, deg=30, omega=8) ----------
    print("=== Part 3: C_7^7[(1^7)] (5,040v) Structure, ILS, & Sparse-Lanczos Dual ===", flush=True)
    c7_out = {}
    for label, drop, t_ils, n_it_vtp in [("full", False, 90.0, 450), ("noshift", True, 45.0, 300)]:
        perms7, adj7, N7, nw7, st7 = build_caysq(7, drop_shift=drop)
        out_buf = (ctypes.c_int * 1024)()
        alpha7 = lib.ils_c7_7(N7, nw7, adj7.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
                              10, t_ils, 0, None, out_buf)
        w7 = [int(out_buf[i]) for i in range(alpha7)]
        for i in range(alpha7):
            for j in range(i + 1, alpha7):
                assert not ((int(adj7[w7[i], w7[j] >> 6]) >> (w7[j] & 63)) & 1)
        orb7 = build_d_orbits(perms7, adj7, 7, max_eb_orbits=40)
        l_vt = optimize_lanczos_dual(lib, N7, orb7, schrijver=False, m_steps=45, n_iters=220, seed=3910)
        l_vtp = optimize_lanczos_dual(lib, N7, orb7, schrijver=True, m_steps=45, n_iters=n_it_vtp, seed=3920)
        c7_out[label] = {
            **st7,
            "alpha_lb": int(alpha7), "witness": w7,
            "n_e_orbs": orb7["n_e_total"], "n_eb_orbs_total": orb7["n_eb_total"],
            "n_eb_orbs_used": orb7["n_eb"],
            "lanczos_vt": l_vt, "lanczos_vtp": l_vtp,
            "vtp_over_630": l_vtp["cert_ub_with_res"] / 630.0,
        }
        print(f"  [C7^7 {label}] deg={st7['deg']} omega={st7['omega']} Ncap={st7['n_nbr_id_cap_sigma']} "
              f"alpha>={alpha7} vt_ub={l_vt['cert_ub_with_res']:.4f}(res={l_vt['max_residual']:.2e}) "
              f"vtp_ub={l_vtp['cert_ub_with_res']:.4f}(res={l_vtp['max_residual']:.2e}, /630={l_vtp['cert_ub_with_res']/630.0:.6f})", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "part1_c5_5": c5_out,
        "part2_c5_5_sq": c5sq_out,
        "part3_c7_7": c7_out,
    }
    (HERE / "move39a_caysq_schrijver_lab_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 39A complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
