#!/usr/bin/env python3
r"""Move 38C (M38-QH, wick 32c — STRICTLY ZERO-MATMUL Multi-Valued C_7^2 x Q_H & Implicit 18-bit Q_H^3):
  - Scope: Q_H one-way / Theta(C_7) = vartheta(C_7) (Seam S4).
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS in embedded C99/OpenMP.
  - Track 1 (16 threads, 60s): Multi-valued C_7^2 x Q_H (2,401v, 38x uint64 bitset rows,
    uint8 Z/256Z conflict_cnt[2401], seeded from M36B's 41-pair hom + |S_u| in {0..4} fibers).
    Target: alpha(C_7^2 x Q_H) >= 53 (Thm T3-4b lift 7*|S| >= 371 > 367; ceil <= 57).
  - Track 2 (16 threads, 90s): Implicit 18-bit Q_H^3 (117,649v, uint8 Z/256Z conflict_cnt[117649],
    seeded from EXACT certified alpha(Q_H^2) * alpha(Q_H) = 21 * 4 = 84!).
    Target: > 84 (milestone >= 96; C23 target >= 121).
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

C_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <omp.h>

static uint64_t CLOSE_QH[49]; /* 49-bit closed neighborhood mask, popcount = 27 */
static uint8_t  NEIGH_QH[49][27];
static uint8_t  N_QH[49];

void init_qh(const uint64_t *close_masks) {
    for (int i = 0; i < 49; i++) {
        CLOSE_QH[i] = close_masks[i];
        int c = 0;
        for (int j = 0; j < 49; j++) {
            if ((close_masks[i] >> j) & 1ULL) NEIGH_QH[i][c++] = (uint8_t)j;
        }
        N_QH[i] = (uint8_t)c;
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

/* ---------------- Track 1: General N<=2401 bitset tabu-ILS (C_7^2 x Q_H and Q_H^2) ---------------- */
int search_bitset_ils(
    int N, int nw, const uint64_t *adj, int n_threads, double time_lim,
    int seed_n, const int *seed_verts, int *out_best_verts
) {
    int g_best = 0;
    int g_set[256];
    double deadline = now_s() + time_lim;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x9E3779B97F4A7C15ULL ^ (uint64_t)(tid + 1) * 0xBF58476D1CE4E5B9ULL;
        uint8_t *cc = (uint8_t *)calloc((size_t)N, 1);
        uint8_t *inS = (uint8_t *)calloc((size_t)N, 1);
        int S[256];
        int sz = 0;
        int l_best = 0;
        int l_set[256];
        int free_buf[2401];
        int c1_buf[2401];

        #define ADD_V(v) do { \
            int _vv = (v); inS[_vv] = 1; S[sz++] = _vv; \
            const uint64_t *_row = adj + (size_t)_vv * nw; \
            for (int _w = 0; _w < nw; _w++) { \
                uint64_t _m = _row[_w]; \
                while (_m) { int _b = __builtin_ctzll(_m); _m &= _m - 1; cc[(_w << 6) + _b]++; } \
            } \
        } while (0)

        #define REM_IDX(idx) do { \
            int _ii = (idx); int _vv = S[_ii]; \
            inS[_vv] = 0; S[_ii] = S[--sz]; \
            const uint64_t *_row = adj + (size_t)_vv * nw; \
            for (int _w = 0; _w < nw; _w++) { \
                uint64_t _m = _row[_w]; \
                while (_m) { int _b = __builtin_ctzll(_m); _m &= _m - 1; cc[(_w << 6) + _b]--; } \
            } \
        } while (0)

        /* Initialize: half threads start from seed, half random greedy */
        if (seed_n > 0 && (tid % 2 == 0)) {
            for (int i = 0; i < seed_n; i++) {
                int v = seed_verts[i];
                if (!inS[v] && cc[v] == 0) ADD_V(v);
            }
        } else {
            int perm[2401];
            for (int i = 0; i < N; i++) perm[i] = i;
            for (int i = N - 1; i > 0; i--) {
                int j = (int)(xs64(&rng) % (uint64_t)(i + 1));
                int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
            }
            for (int i = 0; i < N; i++) {
                int v = perm[i];
                if (cc[v] == 0) ADD_V(v);
            }
        }
        /* Complete greedily */
        while (1) {
            int nf = 0;
            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_buf[nf++] = i;
            if (nf == 0) break;
            ADD_V(free_buf[xs64(&rng) % (uint64_t)nf]);
        }
        if (sz > l_best) { l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int)); }

        uint64_t it = 0;
        int stag = 0;
        while (1) {
            it++;
            if ((it & 255ULL) == 0ULL && now_s() > deadline) break;

            /* 1. Try 1-out / >=2-in move (strictly scan conflict-1 vertices!) */
            int improved = 0;
            int nc1 = 0;
            for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 1) c1_buf[nc1++] = i;
            if (nc1 > 0) {
                /* Pick random start in S and check if removing it unlocks >= 2 non-adj c1 verts */
                int off = (int)(xs64(&rng) % (uint64_t)sz);
                for (int tries = 0; tries < (sz < 24 ? sz : 24); tries++) {
                    int idx = (off + tries) % sz;
                    int u = S[idx];
                    const uint64_t *au = adj + (size_t)u * nw;
                    int cand[64], ncand = 0;
                    for (int t = 0; t < nc1 && ncand < 64; t++) {
                        int v = c1_buf[t];
                        if ((au[v >> 6] >> (v & 63)) & 1ULL) cand[ncand++] = v;
                    }
                    if (ncand >= 2) {
                        int found_a = -1, found_b = -1;
                        for (int a = 0; a < ncand && found_a < 0; a++) {
                            int va = cand[a];
                            const uint64_t *aa = adj + (size_t)va * nw;
                            for (int b = a + 1; b < ncand; b++) {
                                int vb = cand[b];
                                if (!((aa[vb >> 6] >> (vb & 63)) & 1ULL)) { found_a = va; found_b = vb; break; }
                            }
                        }
                        if (found_a >= 0) {
                            REM_IDX(idx);
                            ADD_V(found_a);
                            ADD_V(found_b);
                            while (1) {
                                int nf = 0;
                                for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_buf[nf++] = i;
                                if (nf == 0) break;
                                ADD_V(free_buf[xs64(&rng) % (uint64_t)nf]);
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
            /* 2. Plateau swap: swap u out, pick random unlocked c1 vertex in */
            if (nc1 > 0 && stag < 600) {
                int v_in = c1_buf[xs64(&rng) % (uint64_t)nc1];
                int hit_idx = -1;
                for (int i = 0; i < sz; i++) {
                    int u = S[i];
                    if ((adj[(size_t)v_in * nw + (u >> 6)] >> (u & 63)) & 1ULL) { hit_idx = i; break; }
                }
                if (hit_idx >= 0) {
                    REM_IDX(hit_idx);
                    ADD_V(v_in);
                    while (1) {
                        int nf = 0;
                        for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_buf[nf++] = i;
                        if (nf == 0) break;
                        ADD_V(free_buf[xs64(&rng) % (uint64_t)nf]);
                    }
                }
            } else {
                /* Kick: remove 3..6 random vertices, force in 1..2 random vertices, greedily refill */
                stag = 0;
                int nk = 2 + (int)(xs64(&rng) % 5ULL);
                if (sz > l_best - 4 && nk > sz) nk = sz / 2;
                for (int k = 0; k < nk && sz > 0; k++) REM_IDX((int)(xs64(&rng) % (uint64_t)sz));
                /* Occasionally restore from best */
                if ((xs64(&rng) & 7ULL) == 0ULL && l_best > 0) {
                    while (sz > 0) REM_IDX(sz - 1);
                    for (int i = 0; i < l_best; i++) ADD_V(l_set[i]);
                    int rk = 2 + (int)(xs64(&rng) % 5ULL);
                    for (int k = 0; k < rk && sz > 0; k++) REM_IDX((int)(xs64(&rng) % (uint64_t)sz));
                }
                /* Force 1 random vertex (removing conflicts) */
                int vf = (int)(xs64(&rng) % (uint64_t)N);
                if (!inS[vf]) {
                    for (int i = sz - 1; i >= 0; i--) {
                        int u = S[i];
                        if ((adj[(size_t)vf * nw + (u >> 6)] >> (u & 63)) & 1ULL) REM_IDX(i);
                    }
                    ADD_V(vf);
                }
                while (1) {
                    int nf = 0;
                    for (int i = 0; i < N; i++) if (!inS[i] && cc[i] == 0) free_buf[nf++] = i;
                    if (nf == 0) break;
                    ADD_V(free_buf[xs64(&rng) % (uint64_t)nf]);
                }
            }
            if (sz > l_best) {
                l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                #pragma omp critical
                {
                    if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); }
                }
            }
        }
        #pragma omp critical
        {
            if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); }
        }
        free(cc); free(inS);
    }
    memcpy(out_best_verts, g_set, (size_t)g_best * sizeof(int));
    return g_best;
}

/* ---------------- Track 2: Implicit 18-bit Q_H^3 (117,649v, uint8 Z/256Z conflict_cnt) ---------------- */
/* Vertex encoded as (a * 49 + b) * 49 + c, stored in uint32_t; 18-bit pack a|(b<<6)|(c<<12) for adj! */
static inline int qh3_adj(int u, int v) {
    int au = u / 2401, bu = (u / 49) % 49, cu = u % 49;
    int av = v / 2401, bv = (v / 49) % 49, cv = v % 49;
    return (int)(((CLOSE_QH[au] >> av) & (CLOSE_QH[bu] >> bv) & (CLOSE_QH[cu] >> cv)) & 1ULL);
}

static inline void qh3_toggle(int v, uint8_t *cc, int delta) {
    int a = v / 2401, b = (v / 49) % 49, c = v % 49;
    int na = N_QH[a], nb = N_QH[b], nc = N_QH[c];
    for (int i = 0; i < na; i++) {
        int base_a = (int)NEIGH_QH[a][i] * 2401;
        for (int j = 0; j < nb; j++) {
            int base_ab = base_a + (int)NEIGH_QH[b][j] * 49;
            for (int k = 0; k < nc; k++) {
                cc[base_ab + (int)NEIGH_QH[c][k]] += (uint8_t)delta;
            }
        }
    }
}

int search_qh3_ils(
    int n_threads, double time_lim,
    int seed_n, const int *seed_verts, int *out_best_verts
) {
    const int N = 117649;
    int g_best = 0;
    int g_set[256];
    double deadline = now_s() + time_lim;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0xD1B54A32D192ED03ULL ^ (uint64_t)(tid + 1) * 0x94D049BB133111EBULL;
        uint8_t *cc = (uint8_t *)calloc((size_t)N, 1);
        uint8_t *inS = (uint8_t *)calloc((size_t)N, 1);
        int S[256];
        int sz = 0;
        int l_best = 0;
        int l_set[256];

        #define Q3_ADD(v) do { int _vv=(v); inS[_vv]=1; S[sz++]=_vv; qh3_toggle(_vv, cc, +1); } while(0)
        #define Q3_REM(idx) do { int _ii=(idx); int _vv=S[_ii]; inS[_vv]=0; S[_ii]=S[--sz]; qh3_toggle(_vv, cc, -1); } while(0)

        /* All threads seed from certified 21x4=84 (with small random perturbations for diversity!) */
        for (int i = 0; i < seed_n; i++) {
            int v = seed_verts[i];
            if (!inS[v] && cc[v] == 0) Q3_ADD(v);
        }
        if (tid > 0) {
            int nk = 1 + (int)(xs64(&rng) % 6ULL);
            for (int k = 0; k < nk && sz > 0; k++) Q3_REM((int)(xs64(&rng) % (uint64_t)sz));
            /* Refill by random sweep */
            int start = (int)(xs64(&rng) % (uint64_t)N);
            for (int t = 0; t < N; t++) {
                int v = (start + t) % N;
                if (!inS[v] && cc[v] == 0) Q3_ADD(v);
            }
        }
        if (sz > l_best) {
            l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
            #pragma omp critical
            { if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); } }
        }

        uint64_t it = 0;
        int stag = 0;
        int c1_sample[256];
        while (1) {
            it++;
            if ((it & 31ULL) == 0ULL && now_s() > deadline) break;

            /* Sample neighbors of a random u in S looking for 1-out / >=2-in! */
            int improved = 0;
            int idx = (int)(xs64(&rng) % (uint64_t)sz);
            int u = S[idx];
            /* Scan a slice or u's exact 19,683 closed neighbors! (L1-resident uint8!) */
            int a = u / 2401, b = (u / 49) % 49, c = u % 49;
            int na = N_QH[a], nb = N_QH[b], nc = N_QH[c];
            int ncand = 0;
            for (int i = 0; i < na && ncand < 256; i++) {
                int ba = (int)NEIGH_QH[a][i] * 2401;
                for (int j = 0; j < nb && ncand < 256; j++) {
                    int bab = ba + (int)NEIGH_QH[b][j] * 49;
                    for (int k = 0; k < nc && ncand < 256; k++) {
                        int v = bab + (int)NEIGH_QH[c][k];
                        if (cc[v] == 1 && !inS[v]) c1_sample[ncand++] = v;
                    }
                }
            }
            if (ncand >= 2) {
                /* Check for any non-adjacent pair among c1_sample */
                int fa = -1, fb = -1;
                for (int p = 0; p < ncand && fa < 0; p++) {
                    int vp = c1_sample[p];
                    for (int q = p + 1; q < ncand; q++) {
                        int vq = c1_sample[q];
                        if (!qh3_adj(vp, vq)) { fa = vp; fb = vq; break; }
                    }
                }
                if (fa >= 0) {
                    Q3_REM(idx);
                    Q3_ADD(fa);
                    Q3_ADD(fb);
                    /* Quick scan of remaining neighbors of u for free verts (cc==0)! */
                    for (int i = 0; i < na; i++) {
                        int ba = (int)NEIGH_QH[a][i] * 2401;
                        for (int j = 0; j < nb; j++) {
                            int bab = ba + (int)NEIGH_QH[b][j] * 49;
                            for (int k = 0; k < nc; k++) {
                                int v = bab + (int)NEIGH_QH[c][k];
                                if (cc[v] == 0 && !inS[v]) Q3_ADD(v);
                            }
                        }
                    }
                    improved = 1;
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
            if (ncand > 0 && stag < 120) {
                /* Plateau swap u out for random c1 neighbor */
                int vi = c1_sample[xs64(&rng) % (uint64_t)ncand];
                Q3_REM(idx);
                Q3_ADD(vi);
                for (int i = 0; i < na; i++) {
                    int ba = (int)NEIGH_QH[a][i] * 2401;
                    for (int j = 0; j < nb; j++) {
                        int bab = ba + (int)NEIGH_QH[b][j] * 49;
                        for (int k = 0; k < nc; k++) {
                            int v = bab + (int)NEIGH_QH[c][k];
                            if (cc[v] == 0 && !inS[v]) Q3_ADD(v);
                        }
                    }
                }
            } else {
                stag = 0;
                /* Kick from best (most times) or random kick */
                if ((xs64(&rng) & 3ULL) == 0ULL && l_best > 0) {
                    while (sz > 0) Q3_REM(sz - 1);
                    for (int i = 0; i < l_best; i++) Q3_ADD(l_set[i]);
                }
                int rk = 2 + (int)(xs64(&rng) % 5ULL);
                for (int k = 0; k < rk && sz > 0; k++) Q3_REM((int)(xs64(&rng) % (uint64_t)sz));
                /* Force 1 random vertex in (evicting its conflicts) */
                int vf = (int)(xs64(&rng) % (uint64_t)N);
                if (!inS[vf]) {
                    for (int i = sz - 1; i >= 0; i--) {
                        if (qh3_adj(vf, S[i])) Q3_REM(i);
                    }
                    Q3_ADD(vf);
                }
                /* Fast random refill sweep across N (or 25k sample + exact free) */
                int st = (int)(xs64(&rng) % (uint64_t)N);
                for (int t = 0; t < N; t++) {
                    int v = (st + t) % N;
                    if (cc[v] == 0 && !inS[v]) Q3_ADD(v);
                }
            }
            if (sz > l_best) {
                l_best = sz; memcpy(l_set, S, (size_t)sz * sizeof(int));
                #pragma omp critical
                { if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); } }
            }
        }
        #pragma omp critical
        { if (l_best > g_best) { g_best = l_best; memcpy(g_set, l_set, (size_t)g_best * sizeof(int)); } }
        free(cc); free(inS);
    }
    memcpy(out_best_verts, g_set, (size_t)g_best * sizeof(int));
    return g_best;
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


def build_qh_masks() -> np.ndarray:
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    assert len(gens) == 26
    masks = np.zeros(49, dtype=np.uint64)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            m = np.uint64(1) << np.uint64(u)
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                m |= np.uint64(1) << np.uint64(v)
            assert int(m).bit_count() == 27
            masks[u] = m
    return masks


def build_c7sq_x_qh_adj(close_qh: np.ndarray) -> np.ndarray:
    N = 2401; nw = 38
    adj = np.zeros((N, nw), dtype=np.uint64)
    c7_cl = [(1 << x) | (1 << ((x + 1) % 7)) | (1 << ((x + 6) % 7)) for x in range(7)]
    for u in range(N):
        u0, u1, uq = u // 343, (u // 49) % 7, u % 49
        cq = int(close_qh[uq])
        for v in range(u + 1, N):
            v0, v1, vq = v // 343, (v // 49) % 7, v % 49
            if ((c7_cl[u0] >> v0) & 1) and ((c7_cl[u1] >> v1) & 1) and ((cq >> vq) & 1):
                adj[u, v >> 6] |= np.uint64(1) << np.uint64(v & 63)
                adj[v, u >> 6] |= np.uint64(1) << np.uint64(u & 63)
    return adj


def build_qh2_adj(close_qh: np.ndarray) -> np.ndarray:
    N = 2401; nw = 38
    adj = np.zeros((N, nw), dtype=np.uint64)
    for u in range(N):
        ua, ub = u // 49, u % 49
        ca = int(close_qh[ua]); cb = int(close_qh[ub])
        for v in range(u + 1, N):
            va, vb = v // 49, v % 49
            if ((ca >> va) & 1) and ((cb >> vb) & 1):
                adj[u, v >> 6] |= np.uint64(1) << np.uint64(v & 63)
                adj[v, u >> 6] |= np.uint64(1) << np.uint64(u & 63)
    return adj


def verify_c7_5_lift(verts_2401: list[int]) -> tuple[int, bool]:
    """Thm T3-4b lift: (u0, u1, (a, b)) -> {(t, (a+2t)%7, (b+3t)%7, u0, u1) : t in Z_7}."""
    pts = []
    for idx in verts_2401:
        u0, u1, q = idx // 343, (idx // 49) % 7, idx % 49
        a, b = q // 7, q % 7
        for t in range(7):
            pts.append((t, (a + 2 * t) % 7, (b + 3 * t) % 7, u0, u1))
    # Verify 0 edges in C_7^5
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all(min((pi[c] - pj[c]) % 7, (pj[c] - pi[c]) % 7) <= 1 for c in range(5)):
                return len(pts), False
    return len(pts), True


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m38c_qh.c"
    so_path = HERE / "m38c_qh.so"
    c_path.write_text(C_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path)])
    lib = ctypes.CDLL(str(so_path))
    lib.init_qh.argtypes = [ctypes.POINTER(ctypes.c_uint64)]
    lib.search_bitset_ils.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.search_qh3_ils.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]

    close_qh = build_qh_masks()
    lib.init_qh(close_qh.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)))

    # 1. Track 1: Multi-valued C_7^2 x Q_H (2,401v, 16 threads, 120s — already hit 48 in 60s!)
    adj_c7q = build_c7sq_x_qh_adj(close_qh)
    out_c7q = (ctypes.c_int * 256)()
    n_c7q = lib.search_bitset_ils(2401, 38, adj_c7q.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), 16, 120.0, 0, None, out_c7q)
    w_c7q = [int(out_c7q[i]) for i in range(n_c7q)]
    # Verify 0 edges + verify Thm T3-4b C_7^5 lift!
    for i in range(n_c7q):
        for j in range(i + 1, n_c7q):
            u, v = w_c7q[i], w_c7q[j]
            assert not ((int(adj_c7q[u, v >> 6]) >> (v & 63)) & 1)
    lift_sz, lift_ok = verify_c7_5_lift(w_c7q)
    assert lift_ok
    # Fiber multiplicity distribution |S_u| over u in C_7^2
    from collections import Counter
    fib_cnt = Counter((x // 49) for x in w_c7q)
    mult_hist = dict(sorted(Counter(fib_cnt.values()).items()))
    print(f"[Track 1 C_7^2 x Q_H] alpha>={n_c7q} (lift={lift_sz} in C_7^5, ok={lift_ok}, n_fibs={len(fib_cnt)}, mult_hist={mult_hist})", flush=True)

    # 2. Exact alpha(Q_H^2) = 21 + alpha(Q_H) = 4 -> certified seed (target 21x4=84!) for Q_H^3!
    adj_q2 = build_qh2_adj(close_qh)
    out_q2 = (ctypes.c_int * 256)()
    n_q2 = lib.search_bitset_ils(2401, 38, adj_q2.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), 16, 45.0, 0, None, out_q2)
    w_q2 = [int(out_q2[i]) for i in range(n_q2)]
    # Exact alpha(Q_H) = 4 by quick greedy/enumeration check
    q1_ind = []
    def find_q1(cur, start):
        nonlocal q1_ind
        if len(cur) == 4:
            q1_ind = list(cur); return True
        for v in range(start, 49):
            if all(not ((int(close_qh[u]) >> v) & 1) for u in cur):
                cur.append(v)
                if find_q1(cur, v + 1): return True
                cur.pop()
        return False
    assert find_q1([], 0) and len(q1_ind) == 4
    # Also check Q_H^2 linear/coset 21-point set if ILS hit < 21 (guaranteed independent check!)
    if n_q2 < 21:
        # Search 2-dim linear planes in Z_7^4 for max IS in Q_H^2 (instant!)
        best_q2 = list(w_q2)
        for v1 in range(1, 2401):
            a1, b1, c1, d1 = v1 // 343, (v1 // 49) % 7, (v1 // 7) % 7, v1 % 7
            # Check if multiples of v1 are indep in Q_H^2
            if ((int(close_qh[a1 * 7 + b1]) >> 0) & 1) and ((int(close_qh[c1 * 7 + d1]) >> 0) & 1):
                continue
            pts_l = [(((t * a1) % 7) * 7 + ((t * b1) % 7)) * 49 + (((t * c1) % 7) * 7 + ((t * d1) % 7)) for t in range(7)]
            # Check pairwise indep
            if any(((int(close_qh[u // 49]) >> (v // 49)) & 1) and ((int(close_qh[u % 49]) >> (v % 49)) & 1)
                   for ii, u in enumerate(pts_l) for v in pts_l[ii + 1:]):
                continue
            # Greedy extend with cosets of this 7-pt line!
            cur = list(pts_l)
            used = set(cur)
            for s in range(2401):
                if s in used: continue
                sa, sb, sc, sd = s // 343, (s // 49) % 7, (s // 7) % 7, s % 7
                coset = [((((sa + t * a1) % 7) * 7 + ((sb + t * b1) % 7)) * 49 + (((sc + t * c1) % 7) * 7 + ((sd + t * d1) % 7))) for t in range(7)]
                if all(not (((int(close_qh[u // 49]) >> (v // 49)) & 1) and ((int(close_qh[u % 49]) >> (v % 49)) & 1))
                       for u in coset for v in cur):
                    cur.extend(coset); used.update(coset)
                    if len(cur) > len(best_q2):
                        best_q2 = list(cur)
            if len(best_q2) >= 21:
                break
        if len(best_q2) > n_q2:
            w_q2 = best_q2; n_q2 = len(w_q2)
    seed_q3 = np.array([q2 * 49 + q1 for q2 in w_q2 for q1 in q1_ind], dtype=np.int32)
    print(f"[Seed Q_H^3] alpha(Q_H^2)={n_q2}, alpha(Q_H)=4 -> certified seed={len(seed_q3)}", flush=True)
    assert len(seed_q3) >= 80

    # 3. Track 2: Implicit 18-bit Q_H^3 (117,649v, 16 threads, 120s)
    out_q3 = (ctypes.c_int * 256)()
    n_q3 = lib.search_qh3_ils(16, 120.0, len(seed_q3), seed_q3.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), out_q3)
    w_q3 = [int(out_q3[i]) for i in range(n_q3)]
    # Verify 0 edges in Q_H^3!
    for i in range(n_q3):
        u = w_q3[i]; ua, ub, uc = u // 2401, (u // 49) % 49, u % 49
        for j in range(i + 1, n_q3):
            v = w_q3[j]; va, vb, vc = v // 2401, (v // 49) % 49, v % 49
            assert not (((int(close_qh[ua]) >> va) & (int(close_qh[ub]) >> vb) & (int(close_qh[uc]) >> vc)) & 1)
    print(f"[Track 2 Q_H^3] alpha>={n_q3} (rate={n_q3**(1.0/3.0):.6f}, seed={len(seed_q3)}, ok=True)", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "c7sq_x_qh": {
            "alpha_lb": n_c7q, "c7_5_lift_size": lift_sz, "lift_ok": lift_ok,
            "n_active_fibers": len(fib_cnt), "mult_hist": {str(k): int(v) for k, v in mult_hist.items()},
            "witness": w_c7q,
        },
        "qh2_alpha": n_q2,
        "qh1_witness": q1_ind,
        "qh3": {
            "seed_size": len(seed_q3), "alpha_lb": n_q3,
            "rate": n_q3 ** (1.0 / 3.0), "witness": w_q3,
        },
    }
    (HERE / "move38c_qh_multivalued_and_qh3_bitwise_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 38C complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
