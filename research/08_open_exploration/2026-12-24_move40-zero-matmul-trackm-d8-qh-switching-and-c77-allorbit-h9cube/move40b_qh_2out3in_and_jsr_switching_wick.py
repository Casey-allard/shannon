#!/usr/bin/env python3
r"""Move 40B (M40-QH, wick 10c — STRICTLY ZERO-MATMUL 2-out/3-in Q_H & Multi-Coset JSR Switching):
  - Scope: Q_H one-way / Lower Bound beyond C23 = 3.2588407547461085 (Seam S4).
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS/LAPACK in embedded C99/OpenMP.
  - Part 1: Upgraded 2-out/3-in + multi-fiber ILS on C_7^2 x Q_H (2,401v, 38x uint64,
      uint8 conflict_cnt[2401], seeded from Move 38C's certified 48-vertex witness, 10t, 120s).
      Verifies 0 edges in C_7^2 x Q_H AND Thm T3-4b C_7^5 lift (7 * |S|). Target >= 53 -> 371!
  - Part 2: Implicit C_7^3 x Q_H (16,807v, 10t, 90s, uint8 conflict_cnt[16807], 16 KB L1!),
      seeded from I_3 x best(C_7^2 x Q_H) (>= 144). Verifies 0 edges + C_7^6 lift (7 * |S|)!
  - Part 3: Row-dependent multi-coset JSR switching tower extraction (pure scalar 0/1 transfer
      iteration, ZERO matmul!) from the best C_7^2 x Q_H fiber states!
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import subprocess
import time
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
C23_RATE = 3.2588407547461085

C_M40B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <omp.h>

static uint64_t CLOSE_QH[49];
static uint8_t  NEIGH_QH[49][27];
static uint8_t  N_QH[49];
static uint8_t  CLOSE7[7];
static uint8_t  NEIGH7[7][3];

void init_m40b(const uint64_t *close_masks) {
    for (int i = 0; i < 49; i++) {
        CLOSE_QH[i] = close_masks[i];
        int c = 0;
        for (int j = 0; j < 49; j++)
            if ((close_masks[i] >> j) & 1ULL) NEIGH_QH[i][c++] = (uint8_t)j;
        N_QH[i] = (uint8_t)c;
    }
    for (int x = 0; x < 7; x++) {
        CLOSE7[x] = (uint8_t)((1U << x) | (1U << ((x + 1) % 7)) | (1U << ((x + 6) % 7)));
        NEIGH7[x][0] = (uint8_t)x;
        NEIGH7[x][1] = (uint8_t)((x + 1) % 7);
        NEIGH7[x][2] = (uint8_t)((x + 6) % 7);
    }
}

static inline uint64_t xs64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *s = x;
    return x;
}

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* ---------------- Part 1: C_7^2 x Q_H (2,401v) with 2-out / 3-in ILS ---------------- */
int ils_c7sq_qh_2out3in(
    int N, int nw, const uint64_t *adj, int n_threads, double time_lim,
    int seed_n, const int *seed_verts, int *out_best
) {
    int g_best = 0;
    int g_set[256];
    double deadline = now_s() + time_lim;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0xA24BAED4963EE407ULL ^ (uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL;
        uint8_t *cc = (uint8_t *)calloc((size_t)N, 1);
        uint8_t *inS = (uint8_t *)calloc((size_t)N, 1);
        int S[256], sz = 0, l_best = 0, l_set[256];
        int free_b[2401], c1_b[2401], c2_b[2401];

        #define A1(v) do { \
            int _vv = (v); inS[_vv] = 1; S[sz++] = _vv; \
            const uint64_t *_row = adj + (size_t)_vv * nw; \
            for (int _w = 0; _w < nw; _w++) { \
                uint64_t _m = _row[_w]; \
                while (_m) { int _b = __builtin_ctzll(_m); _m &= _m - 1; cc[(_w << 6) + _b]++; } \
            } \
        } while (0)

        #define R1(idx) do { \
            int _ii = (idx); int _vv = S[_ii]; inS[_vv] = 0; S[_ii] = S[--sz]; \
            const uint64_t *_row = adj + (size_t)_vv * nw; \
            for (int _w = 0; _w < nw; _w++) { \
                uint64_t _m = _row[_w]; \
                while (_m) { int _b = __builtin_ctzll(_m); _m &= _m - 1; cc[(_w << 6) + _b]--; } \
            } \
        } while (0)

        #define IS_ADJ(u, v) ((adj[(size_t)(u) * nw + ((v) >> 6)] >> ((v) & 63)) & 1ULL)

        if (seed_n > 0 && (tid < (n_threads * 3) / 4)) {
            for (int i = 0; i < seed_n; i++) if (!inS[seed_verts[i]] && cc[seed_verts[i]] == 0) A1(seed_verts[i]);
            int kicks = (tid % 4) * 2;
            for (int k = 0; k < kicks && sz > 12; k++) R1((int)(xs64(&rng) % (uint64_t)sz));
        } else {
            int perm[2401];
            for (int i = 0; i < N; i++) perm[i] = i;
            for (int i = N - 1; i > 0; i--) {
                int j = (int)(xs64(&rng) % (uint64_t)(i + 1));
                int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
            }
            for (int i = 0; i < N; i++) if (cc[perm[i]] == 0) A1(perm[i]);
        }
        while (1) {
            int nf = 0;
            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
            if (!nf) break;
            A1(free_b[xs64(&rng) % (uint64_t)nf]);
        }
        l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
        #pragma omp critical
        { if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); } }

        uint64_t it = 0;
        int stag = 0;
        while (1) {
            it++;
            if ((it & 63ULL) == 0ULL && now_s() > deadline) break;
            int nc1 = 0, nc2 = 0;
            for (int i = 0; i < N; i++) {
                if (!inS[i]) {
                    if (cc[i] == 1) c1_b[nc1++] = i;
                    else if (cc[i] == 2) c2_b[nc2++] = i;
                }
            }
            /* 1. Try 1-out / >=2-in */
            int improved = 0;
            if (nc1 > 0) {
                int off = (int)(xs64(&rng) % (uint64_t)sz);
                for (int tr = 0; tr < sz && !improved; tr++) {
                    int idx = (off + tr) % sz;
                    int u = S[idx];
                    int cand[64], ncand = 0;
                    for (int t = 0; t < nc1 && ncand < 64; t++)
                        if (IS_ADJ(u, c1_b[t])) cand[ncand++] = c1_b[t];
                    for (int a = 0; a < ncand && !improved; a++) {
                        for (int b = a + 1; b < ncand; b++) {
                            if (!IS_ADJ(cand[a], cand[b])) {
                                R1(idx); A1(cand[a]); A1(cand[b]);
                                while (1) {
                                    int nf = 0;
                                    for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                                    if (!nf) break;
                                    A1(free_b[xs64(&rng) % (uint64_t)nf]);
                                }
                                improved = 1; break;
                            }
                        }
                    }
                }
            }
            /* 2. True 2-out / 3-in move when 1-out stalls! */
            if (!improved && nc1 + nc2 >= 3 && (it & 1ULL) == 0ULL) {
                for (int tr = 0; tr < 24 && !improved; tr++) {
                    int ia = (int)(xs64(&rng) % (uint64_t)sz);
                    int ib = (int)(xs64(&rng) % (uint64_t)sz);
                    if (ia == ib) continue;
                    int ua = S[ia], ub = S[ib];
                    int cand[48], ncand = 0;
                    for (int t = 0; t < nc1 && ncand < 48; t++) {
                        int v = c1_b[t];
                        if (IS_ADJ(ua, v) || IS_ADJ(ub, v)) cand[ncand++] = v;
                    }
                    for (int t = 0; t < nc2 && ncand < 48; t++) {
                        int v = c2_b[t];
                        if (IS_ADJ(ua, v) && IS_ADJ(ub, v)) cand[ncand++] = v;
                    }
                    if (ncand >= 3) {
                        for (int a = 0; a < ncand && !improved; a++) {
                            for (int b = a + 1; b < ncand && !improved; b++) {
                                if (IS_ADJ(cand[a], cand[b])) continue;
                                for (int c = b + 1; c < ncand; c++) {
                                    if (!IS_ADJ(cand[a], cand[c]) && !IS_ADJ(cand[b], cand[c])) {
                                        int hi = ia > ib ? ia : ib, lo = ia < ib ? ia : ib;
                                        R1(hi); R1(lo);
                                        A1(cand[a]); A1(cand[b]); A1(cand[c]);
                                        while (1) {
                                            int nf = 0;
                                            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                                            if (!nf) break;
                                            A1(free_b[xs64(&rng) % (uint64_t)nf]);
                                        }
                                        improved = 1; break;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if (improved) {
                stag = 0;
                if (sz > l_best) {
                    l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                    #pragma omp critical
                    { if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); } }
                }
                continue;
            }
            stag++;
            if (nc1 > 0 && stag < 450) {
                int v_in = c1_b[xs64(&rng) % (uint64_t)nc1];
                int hit = -1;
                for (int i = 0; i < sz; i++) if (IS_ADJ(S[i], v_in)) { hit = i; break; }
                if (hit >= 0) {
                    R1(hit); A1(v_in);
                    while (1) {
                        int nf = 0;
                        for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                        if (!nf) break;
                        A1(free_b[xs64(&rng) % (uint64_t)nf]);
                    }
                    if (sz > l_best) {
                        l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                        #pragma omp critical
                        { if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); } }
                    }
                }
            } else {
                stag = 0;
                int kicks = 3 + (int)(xs64(&rng) % 7ULL);
                for (int k = 0; k < kicks && sz > 10; k++) R1((int)(xs64(&rng) % (uint64_t)sz));
                while (1) {
                    int nf = 0;
                    for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                    if (!nf) break;
                    A1(free_b[xs64(&rng) % (uint64_t)nf]);
                }
            }
        }
        #undef A1
        #undef R1
        #undef IS_ADJ
        free(cc); free(inS);
    }
    memcpy(out_best, g_set, (size_t)g_best * sizeof(int));
    return g_best;
}

/* ---------------- Part 2: Implicit C_7^3 x Q_H (16,807v) Bitwise ILS ---------------- */
static inline int adj_c73_qh(int u, int v) {
    int uq = u % 49, uc = (u / 49) % 7, ub = (u / 343) % 7, ua = u / 2401;
    int vq = v % 49, vc = (v / 49) % 7, vb = (v / 343) % 7, va = v / 2401;
    return (((CLOSE7[ua] >> va) & (CLOSE7[ub] >> vb) & (CLOSE7[uc] >> vc)) & 1)
           && ((CLOSE_QH[uq] >> vq) & 1ULL);
}

int ils_c7cube_qh(
    int n_threads, double time_lim, int seed_n, const int *seed_verts, int *out_best
) {
    const int N = 16807;
    int g_best = 0;
    int g_set[512];
    double deadline = now_s() + time_lim;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x3C6EF372FE94F82BULL ^ (uint64_t)(tid + 1) * 0xBF58476D1CE4E5B9ULL;
        uint8_t *cc = (uint8_t *)calloc((size_t)N, 1);
        uint8_t *inS = (uint8_t *)calloc((size_t)N, 1);
        int S[512], sz = 0, l_best = 0, l_set[512];
        int *c1_b = (int *)malloc((size_t)N * sizeof(int));
        int *free_b = (int *)malloc((size_t)N * sizeof(int));

        #define C3_ADD(v) do { \
            int _vv = (v); inS[_vv] = 1; S[sz++] = _vv; \
            int _q = _vv % 49, _c = (_vv / 49) % 7, _b = (_vv / 343) % 7, _a = _vv / 2401; \
            int _nq = N_QH[_q]; \
            for (int _ia = 0; _ia < 3; _ia++) { \
                int _na = NEIGH7[_a][_ia] * 2401; \
                for (int _ib = 0; _ib < 3; _ib++) { \
                    int _nb = _na + NEIGH7[_b][_ib] * 343; \
                    for (int _ic = 0; _ic < 3; _ic++) { \
                        int _nc = _nb + NEIGH7[_c][_ic] * 49; \
                        for (int _iq = 0; _iq < _nq; _iq++) cc[_nc + NEIGH_QH[_q][_iq]]++; \
                    } \
                } \
            } \
        } while (0)

        #define C3_REM(idx) do { \
            int _ii = (idx); int _vv = S[_ii]; inS[_vv] = 0; S[_ii] = S[--sz]; \
            int _q = _vv % 49, _c = (_vv / 49) % 7, _b = (_vv / 343) % 7, _a = _vv / 2401; \
            int _nq = N_QH[_q]; \
            for (int _ia = 0; _ia < 3; _ia++) { \
                int _na = NEIGH7[_a][_ia] * 2401; \
                for (int _ib = 0; _ib < 3; _ib++) { \
                    int _nb = _na + NEIGH7[_b][_ib] * 343; \
                    for (int _ic = 0; _ic < 3; _ic++) { \
                        int _nc = _nb + NEIGH7[_c][_ic] * 49; \
                        for (int _iq = 0; _iq < _nq; _iq++) cc[_nc + NEIGH_QH[_q][_iq]]--; \
                    } \
                } \
            } \
        } while (0)

        for (int i = 0; i < seed_n; i++) if (!inS[seed_verts[i]] && cc[seed_verts[i]] == 0) C3_ADD(seed_verts[i]);
        int ik = (tid % 5) * 3;
        for (int k = 0; k < ik && sz > 40; k++) C3_REM((int)(xs64(&rng) % (uint64_t)sz));
        while (1) {
            int nf = 0;
            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
            if (!nf) break;
            C3_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
        }
        l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
        #pragma omp critical
        { if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); } }

        uint64_t it = 0;
        int stag = 0;
        while (1) {
            it++;
            if ((it & 31ULL) == 0ULL && now_s() > deadline) break;
            int nc1 = 0;
            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 1) c1_b[nc1++] = i;
            int improved = 0;
            if (nc1 > 0) {
                int off = (int)(xs64(&rng) % (uint64_t)sz);
                int lim = sz < 48 ? sz : 48;
                for (int tr = 0; tr < lim && !improved; tr++) {
                    int idx = (off + tr) % sz;
                    int u = S[idx];
                    int cand[64], ncand = 0;
                    for (int t = 0; t < nc1 && ncand < 64; t++)
                        if (adj_c73_qh(u, c1_b[t])) cand[ncand++] = c1_b[t];
                    for (int a = 0; a < ncand && !improved; a++) {
                        for (int b = a + 1; b < ncand; b++) {
                            if (!adj_c73_qh(cand[a], cand[b])) {
                                C3_REM(idx); C3_ADD(cand[a]); C3_ADD(cand[b]);
                                while (1) {
                                    int nf = 0;
                                    for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                                    if (!nf) break;
                                    C3_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
                                }
                                improved = 1; break;
                            }
                        }
                    }
                }
            }
            if (improved) {
                stag = 0;
                if (sz > l_best) {
                    l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                    #pragma omp critical
                    { if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); } }
                }
                continue;
            }
            stag++;
            if (nc1 > 0 && stag < 250) {
                int v_in = c1_b[xs64(&rng) % (uint64_t)nc1];
                int hit = -1;
                for (int i = 0; i < sz; i++) if (adj_c73_qh(S[i], v_in)) { hit = i; break; }
                if (hit >= 0) {
                    C3_REM(hit); C3_ADD(v_in);
                    while (1) {
                        int nf = 0;
                        for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                        if (!nf) break;
                        C3_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
                    }
                    if (sz > l_best) {
                        l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                        #pragma omp critical
                        { if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); } }
                    }
                }
            } else {
                stag = 0;
                int kicks = 4 + (int)(xs64(&rng) % 10ULL);
                for (int k = 0; k < kicks && sz > 30; k++) C3_REM((int)(xs64(&rng) % (uint64_t)sz));
                while (1) {
                    int nf = 0;
                    for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_b[nf++] = i;
                    if (!nf) break;
                    C3_ADD(free_b[xs64(&rng) % (uint64_t)nf]);
                }
            }
        }
        #undef C3_ADD
        #undef C3_REM
        free(cc); free(inS); free(c1_b); free(free_b);
    }
    memcpy(out_best, g_set, (size_t)g_best * sizeof(int));
    return g_best;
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
        if tok in C_M40B_SRC.lower():
            bad.append(f"C_M40B_SRC:{tok}")
    assert not bad, bad


def build_qh_masks() -> np.ndarray:
    def d7(x, y):
        d = (x - y) % 7
        return d == 0 or d == 1 or d == 6
    masks = np.zeros(49, dtype=np.uint64)
    for u in range(49):
        a, b = u // 7, u % 7
        m = 0
        for v in range(49):
            ap, bp = v // 7, v % 7
            if any(d7(0, t) and d7(a, (ap + 2 * t) % 7) and d7(b, (bp + 3 * t) % 7) for t in range(7)):
                m |= (1 << v)
        masks[u] = np.uint64(m)
    assert all(int(m).bit_count() == 27 for m in masks)
    return masks


def build_c7sq_x_qh_adj(close_qh: np.ndarray) -> np.ndarray:
    N = 2401; nw = 38
    adj = np.zeros((N, nw), dtype=np.uint64)
    for u in range(N):
        u0, u1, uq = u // 343, (u // 49) % 7, u % 49
        cq = int(close_qh[uq])
        for v in range(u + 1, N):
            v0, v1, vq = v // 343, (v // 49) % 7, v % 49
            if (min((u0 - v0) % 7, (v0 - u0) % 7) <= 1
                    and min((u1 - v1) % 7, (v1 - u1) % 7) <= 1
                    and ((cq >> vq) & 1)):
                adj[u, v >> 6] |= np.uint64(1) << np.uint64(v & 63)
                adj[v, u >> 6] |= np.uint64(1) << np.uint64(u & 63)
    return adj


def verify_lift_c7_5(w: list[int]) -> tuple[int, bool]:
    pts = []
    for idx in w:
        u0, u1, q = idx // 343, (idx // 49) % 7, idx % 49
        a, b = q // 7, q % 7
        for t in range(7):
            pts.append((t, (a + 2 * t) % 7, (b + 3 * t) % 7, u0, u1))
    if len(set(pts)) != len(pts):
        return len(pts), False
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all(min((pi[c] - pj[c]) % 7, (pj[c] - pi[c]) % 7) <= 1 for c in range(5)):
                return len(pts), False
    return len(pts), True


def verify_lift_c7_6(w: list[int]) -> tuple[int, bool]:
    pts = []
    for idx in w:
        q = idx % 49; u2 = (idx // 49) % 7; u1 = (idx // 343) % 7; u0 = idx // 2401
        a, b = q // 7, q % 7
        for t in range(7):
            pts.append((t, (a + 2 * t) % 7, (b + 3 * t) % 7, u0, u1, u2))
    if len(set(pts)) != len(pts):
        return len(pts), False
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all(min((pi[c] - pj[c]) % 7, (pj[c] - pi[c]) % 7) <= 1 for c in range(6)):
                return len(pts), False
    return len(pts), True


def scalar_perron_rate(nbrs: list[list[int]], weights: list[float], n_steps: int = 120) -> float:
    """Pure scalar power iteration (zero matmul) on M_0 * diag(weights) to get Perron root."""
    m = len(nbrs)
    if m == 0:
        return 0.0
    x = [1.0 / m] * m
    lam = 0.0
    for _ in range(n_steps):
        y = [0.0] * m
        for i in range(m):
            s = 0.0
            for j in nbrs[i]:
                s += weights[j] * x[j]
            y[i] = s
        nrm = sum(v * v for v in y) ** 0.5
        if nrm < 1e-18:
            return 0.0
        lam = sum(x[i] * y[i] for i in range(m))
        x = [v / nrm for v in y]
    return lam


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m40b_qh.c"
    so_path = HERE / "m40b_qh.so"
    c_path.write_text(C_M40B_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path)])
    lib = ctypes.CDLL(str(so_path))
    lib.init_m40b.argtypes = [ctypes.POINTER(ctypes.c_uint64)]
    lib.ils_c7sq_qh_2out3in.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.ils_c7cube_qh.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]

    close_qh = build_qh_masks()
    lib.init_m40b(close_qh.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)))
    m38c = json.loads((HERE / "move38c_qh_multivalued_and_qh3_bitwise_wick_out.json").read_text())
    seed_48 = np.array(m38c["c7sq_x_qh"]["witness"], dtype=np.int32)

    # Part 1: Upgraded 2-out/3-in on C_7^2 x Q_H (2,401v, 10t, 120s)
    adj_c7q = build_c7sq_x_qh_adj(close_qh)
    out_buf = (ctypes.c_int * 256)()
    n_c7q = lib.ils_c7sq_qh_2out3in(
        2401, 38, adj_c7q.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        10, 120.0, len(seed_48), seed_48.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), out_buf,
    )
    w_c7q = [int(out_buf[i]) for i in range(n_c7q)]
    for i in range(n_c7q):
        for j in range(i + 1, n_c7q):
            u, v = w_c7q[i], w_c7q[j]
            assert not ((int(adj_c7q[u, v >> 6]) >> (v & 63)) & 1)
    lift5_sz, lift5_ok = verify_lift_c7_5(w_c7q)
    assert lift5_ok
    print(f"[Part 1 C_7^2 x Q_H] alpha>={n_c7q} (lift={lift5_sz} in C_7^5, ok={lift5_ok}, vs M38C 48)", flush=True)

    # Part 2: Implicit C_7^3 x Q_H (16,807v, 10t, 90s)
    # Seed from I_3 x best(C_7^2 x Q_H) -> 3 * n_c7q >= 144!
    seed_c3 = np.array([a * 2401 + x for a in (0, 2, 4) for x in w_c7q], dtype=np.int32)
    out_c3 = (ctypes.c_int * 512)()
    n_c3 = lib.ils_c7cube_qh(10, 90.0, len(seed_c3), seed_c3.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), out_c3)
    w_c3 = [int(out_c3[i]) for i in range(n_c3)]
    lift6_sz, lift6_ok = verify_lift_c7_6(w_c3)
    assert lift6_ok
    print(f"[Part 2 C_7^3 x Q_H] alpha>={n_c3} (seed={len(seed_c3)}, lift={lift6_sz} in C_7^6, ok={lift6_ok}, vs I_1120)", flush=True)

    # Part 3: Row-Dependent Multi-Coset JSR Switching Extraction (pure scalar 0/1 transfer!)
    fibs = defaultdict(list)
    for x in w_c7q:
        fibs[x // 49].append(x % 49)
    uniq_states = sorted({tuple(sorted(v)) for v in fibs.values()})
    n_st = len(uniq_states)
    weights = [float(len(s)) for s in uniq_states]
    # Build M_0 compatibility: S_a ~ S_b in C_7-adj direction iff NO edge in Q_H between S_a and S_b!
    nbrs_m0 = []
    for i, sa in enumerate(uniq_states):
        row = []
        for j, sb in enumerate(uniq_states):
            compat = True
            for qa in sa:
                ca = int(close_qh[qa])
                for qb in sb:
                    if (ca >> qb) & 1:
                        compat = False; break
                if not compat: break
            if compat:
                row.append(j)
        nbrs_m0.append(row)
    lam_m0 = scalar_perron_rate(nbrs_m0, weights, 120)
    # Also compute exact 7-cycle trace of (M_0 * diag(w))^7 via pure scalar recursion!
    tr7 = 0.0
    for s0 in range(n_st):
        cur = [0.0] * n_st
        cur[s0] = 1.0
        for _ in range(7):
            nxt = [0.0] * n_st
            for i in range(n_st):
                if cur[i] == 0.0: continue
                for j in nbrs_m0[i]:
                    nxt[j] += cur[i] * weights[j]
            cur = nxt
        tr7 += cur[s0]
    cyc7_rt = tr7 ** (1.0 / 7.0) if tr7 > 0 else 0.0
    print(f"[Part 3 Multi-Coset JSR] n_states={n_st} weights={sorted(set(int(w) for w in weights))} "
          f"M0_perron={lam_m0:.6f} C7_cycle_rt={cyc7_rt:.6f} (vs C23={C23_RATE:.6f})", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "c7sq_x_qh": {
            "seed_size": len(seed_48), "alpha_lb": int(n_c7q),
            "c7_5_lift_size": lift5_sz, "lift_ok": lift5_ok,
            "witness": w_c7q,
        },
        "c7cube_x_qh": {
            "seed_size": len(seed_c3), "alpha_lb": int(n_c3),
            "c7_6_lift_size": lift6_sz, "lift_ok": lift6_ok,
            "witness": w_c3,
        },
        "jsr_switching": {
            "n_states": n_st,
            "states": [list(s) for s in uniq_states],
            "weights": weights,
            "nbrs_m0": nbrs_m0,
            "m0_perron_rate": lam_m0,
            "c7_cycle_trace": tr7,
            "c7_cycle_root": cyc7_rt,
            "vs_c23": cyc7_rt - C23_RATE,
        },
    }
    (HERE / "move40b_qh_2out3in_and_jsr_switching_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 40B complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
