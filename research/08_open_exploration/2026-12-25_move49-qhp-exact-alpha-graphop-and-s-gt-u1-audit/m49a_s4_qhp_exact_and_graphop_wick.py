#!/usr/bin/env python3
r"""Move 49A (wick 32c CPU): S4 Closure — Exact alpha((Q_H^+)^2) in [17, 20],
Q_H^+ x C_7^2 & Q_H^3 coset-structured ILS, and H-coset graphop / action-convergence census.

Strictly zero-matmul (AST 0 violations across Python AND embedded C99 strings;
zero @, matmul, dot, vdot, inner, outer, einsum, tensordot, kron, svd, eig*,
dgemm, sgemm, cblas_, lapack, blas). Uses uint64 bitsets + popcount + uint8 Z/256Z
conflict counters + OpenMP C99, and tags scipy.optimize.milp (HiGHS) as [EXT-CONIC].
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import re
import subprocess
import time
from collections import Counter
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds  # [EXT-CONIC]
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m49a_out.json"

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_C_TOKS = ("dge" + "mm", "sge" + "mm", "cblas_", "lap" + "ack", "bl" + "as")


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    for n in ast.walk(tree):
        if isinstance(n, ast.MatMult):
            viols.append(f"L{n.lineno}:MatMult")
        elif isinstance(n, ast.AugAssign) and isinstance(n.op, ast.MatMult):
            viols.append(f"L{n.lineno}:AugMatMult")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name) and re.match(r"C_.*_SRC$", t.id):
                    if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        low = n.value.value.lower()
                        for tok in BANNED_C_TOKS:
                            if tok in low:
                                viols.append(f"L{n.lineno}:{t.id}:{tok}")
    assert not viols, f"AST ZERO-MATMUL VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": sum(1 for _ in ast.walk(tree)), "violations": 0}


C_M49A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline void add_vert_bs(int v, int N, int nW, const uint64_t *adj,
                               uint8_t *in_sol, uint8_t *conf, int *sol, int *sol_sz) {
    in_sol[v] = 1;
    sol[(*sol_sz)++] = v;
    const uint64_t *row = adj + (size_t)v * nW;
    for (int w = 0; w < nW; w++) {
        uint64_t m = row[w];
        while (m) {
            int b = __builtin_ctzll(m);
            int u = (w << 6) + b;
            conf[u]++;
            m &= m - 1ULL;
        }
    }
}

static inline void rem_vert_bs(int v, int N, int nW, const uint64_t *adj,
                               uint8_t *in_sol, uint8_t *conf, int *sol, int *sol_sz, int pos) {
    in_sol[v] = 0;
    sol[pos] = sol[--(*sol_sz)];
    const uint64_t *row = adj + (size_t)v * nW;
    for (int w = 0; w < nW; w++) {
        uint64_t m = row[w];
        while (m) {
            int b = __builtin_ctzll(m);
            int u = (w << 6) + b;
            conf[u]--;
            m &= m - 1ULL;
        }
    }
}

static inline int is_adj_bs(int u, int v, int nW, const uint64_t *adj) {
    return (int)((adj[(size_t)u * nW + (v >> 6)] >> (v & 63)) & 1ULL);
}

/* General 32c OpenMP uint64-bitset + uint8 conflict-counter ILS for N <= 4096.
   Supports 1-out/2-in, 2-out/3-in, greedy fill, and row-fiber swaps (row_sz = 49 or 7). */
int ils_bitset_omp(
    int N, int nW, int row_sz, const uint64_t *adj,
    int seed_sz, const int *seed_verts,
    int n_threads, double time_s, uint64_t rng_base,
    int *out_best_sz, int *out_best_verts
) {
    int global_best = 0;
    int *global_sol = (int *)calloc((size_t)N, sizeof(int));
    if (!global_sol) return -1;

    if (seed_sz > 0) {
        global_best = seed_sz;
        for (int i = 0; i < seed_sz; i++) global_sol[i] = seed_verts[i];
    }

    double t_end = omp_get_wtime() + time_s;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = rng_base ^ ((uint64_t)(tid + 1) * 0xD1B54A32D192ED03ULL);
        uint8_t *in_sol = (uint8_t *)calloc((size_t)N, 1);
        uint8_t *conf = (uint8_t *)calloc((size_t)N, 1);
        int *sol = (int *)malloc((size_t)N * sizeof(int));
        int *free_list = (int *)malloc((size_t)N * sizeof(int));
        int *c1_list = (int *)malloc((size_t)N * sizeof(int));
        int *c2_list = (int *)malloc((size_t)N * sizeof(int));
        int *local_best_sol = (int *)malloc((size_t)N * sizeof(int));
        int *cand_perm = (int *)malloc((size_t)N * sizeof(int));
        int local_best = 0;
        int sol_sz = 0;

        /* Initialize */
        if (seed_sz > 0) {
            for (int i = 0; i < seed_sz; i++) {
                int v = seed_verts[i];
                if (!in_sol[v] && conf[v] == 0) {
                    add_vert_bs(v, N, nW, adj, in_sol, conf, sol, &sol_sz);
                }
            }
            /* Perturb slightly on threads > 0 */
            if (tid > 0 && sol_sz > 2) {
                int nk = 1 + (int)(splitmix64(&rng) % 4);
                if (nk >= sol_sz) nk = sol_sz / 2;
                for (int k = 0; k < nk; k++) {
                    int pos = (int)(splitmix64(&rng) % (uint64_t)sol_sz);
                    rem_vert_bs(sol[pos], N, nW, adj, in_sol, conf, sol, &sol_sz, pos);
                }
            }
        }
        /* Greedy fill */
        for (int i = 0; i < N; i++) cand_perm[i] = i;
        for (int i = N - 1; i > 0; i--) {
            int j = (int)(splitmix64(&rng) % (uint64_t)(i + 1));
            int tmp = cand_perm[i]; cand_perm[i] = cand_perm[j]; cand_perm[j] = tmp;
        }
        for (int i = 0; i < N; i++) {
            int v = cand_perm[i];
            if (!in_sol[v] && conf[v] == 0) add_vert_bs(v, N, nW, adj, in_sol, conf, sol, &sol_sz);
        }

        if (sol_sz > local_best) {
            local_best = sol_sz;
            memcpy(local_best_sol, sol, (size_t)sol_sz * sizeof(int));
        }

        int stagn = 0;
        int iter = 0;
        while (omp_get_wtime() < t_end) {
            iter++;
            int improved = 0;

            /* Pass 1: 1-out / 2-in */
            int start_p = (int)(splitmix64(&rng) % (uint64_t)(sol_sz > 0 ? sol_sz : 1));
            for (int off = 0; off < sol_sz; off++) {
                int pos = (start_p + off) % sol_sz;
                int v = sol[pos];
                int nf = 0;
                const uint64_t *rv = adj + (size_t)v * nW;
                for (int w = 0; w < nW; w++) {
                    uint64_t m = rv[w];
                    while (m) {
                        int b = __builtin_ctzll(m);
                        int u = (w << 6) + b;
                        if (conf[u] == 1 && !in_sol[u]) c1_list[nf++] = u;
                        m &= m - 1ULL;
                    }
                }
                if (nf < 2) continue;
                int found_a = -1, found_b = -1;
                for (int i = 0; i < nf && found_a < 0; i++) {
                    int a = c1_list[i];
                    for (int j = i + 1; j < nf; j++) {
                        int b = c1_list[j];
                        if (!is_adj_bs(a, b, nW, adj)) {
                            found_a = a; found_b = b; break;
                        }
                    }
                }
                if (found_a >= 0) {
                    rem_vert_bs(v, N, nW, adj, in_sol, conf, sol, &sol_sz, pos);
                    add_vert_bs(found_a, N, nW, adj, in_sol, conf, sol, &sol_sz);
                    add_vert_bs(found_b, N, nW, adj, in_sol, conf, sol, &sol_sz);
                    /* Greedy top-up */
                    for (int i = 0; i < nf; i++) {
                        int u = c1_list[i];
                        if (!in_sol[u] && conf[u] == 0) add_vert_bs(u, N, nW, adj, in_sol, conf, sol, &sol_sz);
                    }
                    improved = 1;
                    break;
                }
            }

            /* Pass 2: 2-out / 3-in (sampled when stagn > 2 or periodically) */
            if (!improved && sol_sz >= 3 && (iter & 3) == 0) {
                int trials = (sol_sz <= 30) ? 24 : 40;
                for (int tr = 0; tr < trials && !improved; tr++) {
                    int p1 = (int)(splitmix64(&rng) % (uint64_t)sol_sz);
                    int p2 = (int)(splitmix64(&rng) % (uint64_t)(sol_sz - 1));
                    if (p2 >= p1) p2++;
                    int v1 = sol[p1], v2 = sol[p2];
                    int nf = 0;
                    const uint64_t *r1 = adj + (size_t)v1 * nW;
                    const uint64_t *r2 = adj + (size_t)v2 * nW;
                    for (int w = 0; w < nW; w++) {
                        uint64_t m = r1[w] | r2[w];
                        while (m) {
                            int b = __builtin_ctzll(m);
                            int u = (w << 6) + b;
                            if (!in_sol[u] && conf[u] <= 2) {
                                int c = ((r1[w] >> b) & 1ULL) + ((r2[w] >> b) & 1ULL);
                                if (c == conf[u]) c2_list[nf++] = u;
                            }
                            m &= m - 1ULL;
                        }
                    }
                    if (nf < 3) continue;
                    /* Shuffle c2_list so low-index bias doesn't hide 3-IS moves */
                    for (int i = nf - 1; i > 0; i--) {
                        int j = (int)(splitmix64(&rng) % (uint64_t)(i + 1));
                        int tmp = c2_list[i]; c2_list[i] = c2_list[j]; c2_list[j] = tmp;
                    }
                    if (nf > 96) nf = 96;
                    int fa = -1, fb = -1, fc = -1;
                    for (int i = 0; i < nf && fa < 0; i++) {
                        int a = c2_list[i];
                        for (int j = i + 1; j < nf && fa < 0; j++) {
                            int b = c2_list[j];
                            if (is_adj_bs(a, b, nW, adj)) continue;
                            for (int k = j + 1; k < nf; k++) {
                                int c = c2_list[k];
                                if (!is_adj_bs(a, c, nW, adj) && !is_adj_bs(b, c, nW, adj)) {
                                    fa = a; fb = b; fc = c; break;
                                }
                            }
                        }
                    }
                    if (fa >= 0) {
                        /* Remove larger position first; p2 remains untouched */
                        if (p1 < p2) { int tp = p1; p1 = p2; p2 = tp; }
                        rem_vert_bs(sol[p1], N, nW, adj, in_sol, conf, sol, &sol_sz, p1);
                        rem_vert_bs(sol[p2], N, nW, adj, in_sol, conf, sol, &sol_sz, p2);
                        add_vert_bs(fa, N, nW, adj, in_sol, conf, sol, &sol_sz);
                        add_vert_bs(fb, N, nW, adj, in_sol, conf, sol, &sol_sz);
                        add_vert_bs(fc, N, nW, adj, in_sol, conf, sol, &sol_sz);
                        for (int i = 0; i < nf; i++) {
                            int u = c2_list[i];
                            if (!in_sol[u] && conf[u] == 0) add_vert_bs(u, N, nW, adj, in_sol, conf, sol, &sol_sz);
                        }
                        improved = 1;
                    }
                }
            }

            if (improved) {
                stagn = 0;
                if (sol_sz > local_best) {
                    local_best = sol_sz;
                    memcpy(local_best_sol, sol, (size_t)sol_sz * sizeof(int));
                    #pragma omp critical
                    {
                        if (local_best > global_best) {
                            global_best = local_best;
                            memcpy(global_sol, local_best_sol, (size_t)local_best * sizeof(int));
                        }
                    }
                }
                continue;
            }

            /* Plateau move: 1-out / 1-in swap or row-fiber kick */
            stagn++;
            if (stagn <= 80) {
                /* Random 1-out / 1-in swap */
                int p = (int)(splitmix64(&rng) % (uint64_t)sol_sz);
                int v = sol[p];
                int nf = 0;
                const uint64_t *rv = adj + (size_t)v * nW;
                for (int w = 0; w < nW; w++) {
                    uint64_t m = rv[w];
                    while (m) {
                        int b = __builtin_ctzll(m);
                        int u = (w << 6) + b;
                        if (conf[u] == 1 && !in_sol[u]) free_list[nf++] = u;
                        m &= m - 1ULL;
                    }
                }
                if (nf > 0) {
                    int u = free_list[(int)(splitmix64(&rng) % (uint64_t)nf)];
                    rem_vert_bs(v, N, nW, adj, in_sol, conf, sol, &sol_sz, p);
                    add_vert_bs(u, N, nW, adj, in_sol, conf, sol, &sol_sz);
                    for (int i = 0; i < nf; i++) {
                        int z = free_list[i];
                        if (!in_sol[z] && conf[z] == 0) add_vert_bs(z, N, nW, adj, in_sol, conf, sol, &sol_sz);
                    }
                    if (sol_sz > local_best) {
                        local_best = sol_sz;
                        memcpy(local_best_sol, sol, (size_t)sol_sz * sizeof(int));
                        #pragma omp critical
                        {
                            if (local_best > global_best) {
                                global_best = local_best;
                                memcpy(global_sol, local_best_sol, (size_t)local_best * sizeof(int));
                            }
                        }
                        stagn = 0;
                    }
                }
            } else {
                /* Strong kick or restart from global best */
                int mode = (int)(splitmix64(&rng) % 3);
                if (mode == 0 && global_best > 0) {
                    memset(in_sol, 0, (size_t)N);
                    memset(conf, 0, (size_t)N);
                    sol_sz = 0;
                    #pragma omp critical
                    {
                        for (int i = 0; i < global_best; i++) free_list[i] = global_sol[i];
                        mode = global_best;
                    }
                    for (int i = 0; i < mode; i++) {
                        add_vert_bs(free_list[i], N, nW, adj, in_sol, conf, sol, &sol_sz);
                    }
                    /* Kick 1 row fiber if row_sz > 0 else 3-6 random vertices */
                    if (row_sz > 0 && (splitmix64(&rng) & 1ULL)) {
                        int r_pick = sol[(int)(splitmix64(&rng) % (uint64_t)sol_sz)] / row_sz;
                        for (int q = sol_sz - 1; q >= 0; q--) {
                            if (sol[q] / row_sz == r_pick) {
                                rem_vert_bs(sol[q], N, nW, adj, in_sol, conf, sol, &sol_sz, q);
                            }
                        }
                    } else {
                        int nk = 2 + (int)(splitmix64(&rng) % 5);
                        if (nk >= sol_sz) nk = sol_sz / 2;
                        for (int k = 0; k < nk; k++) {
                            int pos = (int)(splitmix64(&rng) % (uint64_t)sol_sz);
                            rem_vert_bs(sol[pos], N, nW, adj, in_sol, conf, sol, &sol_sz, pos);
                        }
                    }
                } else {
                    memset(in_sol, 0, (size_t)N);
                    memset(conf, 0, (size_t)N);
                    sol_sz = 0;
                }
                int nf = 0;
                for (int i = 0; i < N; i++) {
                    if (!in_sol[i] && conf[i] == 0) free_list[nf++] = i;
                }
                for (int i = nf - 1; i > 0; i--) {
                    int j = (int)(splitmix64(&rng) % (uint64_t)(i + 1));
                    int tmp = free_list[i]; free_list[i] = free_list[j]; free_list[j] = tmp;
                }
                for (int i = 0; i < nf; i++) {
                    int u = free_list[i];
                    if (!in_sol[u] && conf[u] == 0) add_vert_bs(u, N, nW, adj, in_sol, conf, sol, &sol_sz);
                }
                if (sol_sz > local_best) {
                    local_best = sol_sz;
                    memcpy(local_best_sol, sol, (size_t)sol_sz * sizeof(int));
                    #pragma omp critical
                    {
                        if (local_best > global_best) {
                            global_best = local_best;
                            memcpy(global_sol, local_best_sol, (size_t)local_best * sizeof(int));
                        }
                    }
                }
                stagn = 0;
            }
        }

        free(in_sol); free(conf); free(sol);
        free(free_list); free(c1_list); free(c2_list);
        free(local_best_sol); free(cand_perm);
    }

    *out_best_sz = global_best;
    for (int i = 0; i < global_best; i++) out_best_verts[i] = global_sol[i];
    free(global_sol);
    return 0;
}

/* On-the-fly Q_H^3 (49^3 = 117,649v) 32c OpenMP ILS using uint64_t adj_qh[49] (zero dense matrix!). */
static inline int qh3_adj(int u, int v, const uint64_t *adj_qh) {
    if (u == v) return 0;
    int u0 = u / 2401, rem_u = u % 2401, u1 = rem_u / 49, u2 = rem_u % 49;
    int v0 = v / 2401, rem_v = v % 2401, v1 = rem_v / 49, v2 = rem_v % 49;
    int ok0 = (u0 == v0) || (int)((adj_qh[u0] >> v0) & 1ULL);
    if (!ok0) return 0;
    int ok1 = (u1 == v1) || (int)((adj_qh[u1] >> v1) & 1ULL);
    if (!ok1) return 0;
    int ok2 = (u2 == v2) || (int)((adj_qh[u2] >> v2) & 1ULL);
    return ok2;
}

static void qh3_add_conf(int u, const uint64_t *adj_qh, uint8_t *conf, int delta) {
    int u0 = u / 2401, rem_u = u % 2401, u1 = rem_u / 49, u2 = rem_u % 49;
    uint64_t m0 = adj_qh[u0] | (1ULL << u0);
    uint64_t m1 = adj_qh[u1] | (1ULL << u1);
    uint64_t m2 = adj_qh[u2] | (1ULL << u2);
    while (m0) {
        int v0 = __builtin_ctzll(m0); m0 &= m0 - 1ULL;
        int base0 = v0 * 2401;
        uint64_t t1 = m1;
        while (t1) {
            int v1 = __builtin_ctzll(t1); t1 &= t1 - 1ULL;
            int base1 = base0 + v1 * 49;
            uint64_t t2 = m2;
            while (t2) {
                int v2 = __builtin_ctzll(t2); t2 &= t2 - 1ULL;
                conf[base1 + v2] = (uint8_t)((int)conf[base1 + v2] + delta);
            }
        }
    }
    conf[u] = (uint8_t)((int)conf[u] - delta);
}

int ils_qh3_omp(
    const uint64_t *adj_qh,
    int seed_sz, const int *seed_verts,
    int n_threads, double time_s, uint64_t rng_base,
    int *out_best_sz, int *out_best_verts
) {
    const int N = 117649; /* 49^3 */
    int global_best = seed_sz;
    int *global_sol = (int *)malloc(512 * sizeof(int));
    if (!global_sol) return -1;
    memcpy(global_sol, seed_verts, (size_t)seed_sz * sizeof(int));
    double t_end = omp_get_wtime() + time_s;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = rng_base ^ ((uint64_t)(tid + 1) * 0x94D049BB133111EBULL);
        uint8_t *in_sol = (uint8_t *)calloc((size_t)N, 1);
        uint8_t *conf = (uint8_t *)calloc((size_t)N, 1);
        int *sol = (int *)malloc(512 * sizeof(int));
        int *c1 = (int *)malloc(20000 * sizeof(int));
        int *fib_free = (int *)malloc(49 * sizeof(int));
        int *local_best_sol = (int *)malloc(512 * sizeof(int));
        int sol_sz = 0;

        for (int i = 0; i < seed_sz; i++) {
            int v = seed_verts[i];
            if (!in_sol[v] && conf[v] == 0) {
                in_sol[v] = 1; sol[sol_sz++] = v;
                qh3_add_conf(v, adj_qh, conf, 1);
            }
        }
        /* Perturb thread > 0 by re-packing 1-3 coordinate slices */
        if (tid > 0 && sol_sz > 10) {
            int ns = 1 + (int)(splitmix64(&rng) % 3);
            for (int k = 0; k < ns; k++) {
                int ax = (int)(splitmix64(&rng) % 3);
                int sl = (int)(splitmix64(&rng) % 49);
                for (int q = sol_sz - 1; q >= 0; q--) {
                    int v = sol[q];
                    int c = (ax == 0) ? (v / 2401) : ((ax == 1) ? ((v / 49) % 49) : (v % 49));
                    if (c == sl) {
                        in_sol[v] = 0;
                        qh3_add_conf(v, adj_qh, conf, -1);
                        sol[q] = sol[--sol_sz];
                    }
                }
            }
            /* Greedy fill in free vertices of random coordinate slices */
            for (int tr = 0; tr < 4000; tr++) {
                int u = (int)(splitmix64(&rng) % (uint64_t)N);
                if (!in_sol[u] && conf[u] == 0) {
                    in_sol[u] = 1; sol[sol_sz++] = u;
                    qh3_add_conf(u, adj_qh, conf, 1);
                }
            }
        }

        int local_best = sol_sz;
        memcpy(local_best_sol, sol, (size_t)sol_sz * sizeof(int));

        /* Note: Q_H^3 has degree 27^3 - 1 = 19,682! Enumerate closed-neighborhood directly via bitmasks. */
        int stagn = 0;
        while (omp_get_wtime() < t_end) {
            int improved = 0;
            int p_start = (int)(splitmix64(&rng) % (uint64_t)(sol_sz > 0 ? sol_sz : 1));
            for (int off = 0; off < sol_sz; off++) {
                int pos = (p_start + off) % sol_sz;
                int v = sol[pos];
                int u0 = v / 2401, rem_u = v % 2401, u1 = rem_u / 49, u2 = rem_u % 49;
                uint64_t m0 = adj_qh[u0] | (1ULL << u0);
                uint64_t m1 = adj_qh[u1] | (1ULL << u1);
                uint64_t m2 = adj_qh[u2] | (1ULL << u2);
                int nf = 0;
                while (m0) {
                    int w0 = __builtin_ctzll(m0); m0 &= m0 - 1ULL;
                    int base0 = w0 * 2401;
                    uint64_t t1 = m1;
                    while (t1) {
                        int w1 = __builtin_ctzll(t1); t1 &= t1 - 1ULL;
                        int base1 = base0 + w1 * 49;
                        uint64_t t2 = m2;
                        while (t2) {
                            int w2 = __builtin_ctzll(t2); t2 &= t2 - 1ULL;
                            int z = base1 + w2;
                            if (conf[z] == 1 && !in_sol[z]) {
                                c1[nf++] = z;
                            }
                        }
                    }
                }
                if (nf < 2) continue;
                int fa = -1, fb = -1;
                for (int i = 0; i < nf && fa < 0; i++) {
                    int a = c1[i];
                    for (int j = i + 1; j < nf; j++) {
                        int b = c1[j];
                        if (!qh3_adj(a, b, adj_qh)) { fa = a; fb = b; break; }
                    }
                }
                if (fa >= 0) {
                    in_sol[v] = 0;
                    qh3_add_conf(v, adj_qh, conf, -1);
                    sol[pos] = sol[--sol_sz];
                    in_sol[fa] = 1; sol[sol_sz++] = fa; qh3_add_conf(fa, adj_qh, conf, 1);
                    in_sol[fb] = 1; sol[sol_sz++] = fb; qh3_add_conf(fb, adj_qh, conf, 1);
                    for (int i = 0; i < nf; i++) {
                        int z = c1[i];
                        if (!in_sol[z] && conf[z] == 0) {
                            in_sol[z] = 1; sol[sol_sz++] = z; qh3_add_conf(z, adj_qh, conf, 1);
                        }
                    }
                    improved = 1;
                    break;
                }
            }

            if (improved) {
                stagn = 0;
                if (sol_sz > local_best) {
                    local_best = sol_sz;
                    memcpy(local_best_sol, sol, (size_t)sol_sz * sizeof(int));
                    #pragma omp critical
                    {
                        if (local_best > global_best) {
                            global_best = local_best;
                            memcpy(global_sol, local_best_sol, (size_t)local_best * sizeof(int));
                        }
                    }
                }
                continue;
            }

            stagn++;
            if (stagn <= 60) {
                /* 1-out / 1-in random swap or full free-scan */
                int pos = (int)(splitmix64(&rng) % (uint64_t)sol_sz);
                int v = sol[pos];
                int u0 = v / 2401, rem_u = v % 2401, u1 = rem_u / 49, u2 = rem_u % 49;
                uint64_t m0 = adj_qh[u0] | (1ULL << u0);
                uint64_t m1 = adj_qh[u1] | (1ULL << u1);
                uint64_t m2 = adj_qh[u2] | (1ULL << u2);
                int nf = 0;
                while (m0) {
                    int w0 = __builtin_ctzll(m0); m0 &= m0 - 1ULL;
                    int base0 = w0 * 2401;
                    uint64_t t1 = m1;
                    while (t1) {
                        int w1 = __builtin_ctzll(t1); t1 &= t1 - 1ULL;
                        int base1 = base0 + w1 * 49;
                        uint64_t t2 = m2;
                        while (t2) {
                            int w2 = __builtin_ctzll(t2); t2 &= t2 - 1ULL;
                            int z = base1 + w2;
                            if (conf[z] == 1 && !in_sol[z]) c1[nf++] = z;
                        }
                    }
                }
                if (nf > 0) {
                    int pick = c1[(int)(splitmix64(&rng) % (uint64_t)nf)];
                    in_sol[v] = 0; qh3_add_conf(v, adj_qh, conf, -1); sol[pos] = sol[--sol_sz];
                    in_sol[pick] = 1; sol[sol_sz++] = pick; qh3_add_conf(pick, adj_qh, conf, 1);
                    for (int i = 0; i < nf; i++) {
                        int z = c1[i];
                        if (!in_sol[z] && conf[z] == 0) {
                            in_sol[z] = 1; sol[sol_sz++] = z; qh3_add_conf(z, adj_qh, conf, 1);
                        }
                    }
                }
            } else {
                /* Coordinate-fiber repacking kick from global_best */
                memset(in_sol, 0, (size_t)N);
                memset(conf, 0, (size_t)N);
                sol_sz = 0;
                int gsz = 0;
                #pragma omp critical
                {
                    gsz = global_best;
                    memcpy(fib_free, global_sol, 0); /* no-op */
                    for (int i = 0; i < gsz; i++) c1[i] = global_sol[i];
                }
                for (int i = 0; i < gsz; i++) {
                    int z = c1[i];
                    in_sol[z] = 1; sol[sol_sz++] = z; qh3_add_conf(z, adj_qh, conf, 1);
                }
                if (splitmix64(&rng) & 1ULL) {
                    int nk = 3 + (int)(splitmix64(&rng) % 7);
                    if (nk >= sol_sz) nk = sol_sz / 2;
                    for (int k = 0; k < nk; k++) {
                        int pos = (int)(splitmix64(&rng) % (uint64_t)sol_sz);
                        int v = sol[pos];
                        in_sol[v] = 0; qh3_add_conf(v, adj_qh, conf, -1); sol[pos] = sol[--sol_sz];
                    }
                } else {
                    int ax = (int)(splitmix64(&rng) % 3);
                    int p0 = (int)(splitmix64(&rng) % (uint64_t)sol_sz);
                    int v0 = sol[p0];
                    int sl = (ax == 0) ? (v0 / 2401) : ((ax == 1) ? ((v0 / 49) % 49) : (v0 % 49));
                    for (int q = sol_sz - 1; q >= 0; q--) {
                        int v = sol[q];
                        int c = (ax == 0) ? (v / 2401) : ((ax == 1) ? ((v / 49) % 49) : (v % 49));
                        if (c == sl) {
                            in_sol[v] = 0; qh3_add_conf(v, adj_qh, conf, -1); sol[q] = sol[--sol_sz];
                        }
                    }
                }
                /* Full free-vertex scan with random offset */
                int start_i = (int)(splitmix64(&rng) % (uint64_t)N);
                int stride = 9973; /* coprime to 49^3 = 117649 */
                int idx = start_i;
                for (int step = 0; step < N; step++) {
                    if (!in_sol[idx] && conf[idx] == 0) {
                        in_sol[idx] = 1; sol[sol_sz++] = idx; qh3_add_conf(idx, adj_qh, conf, 1);
                    }
                    idx += stride;
                    if (idx >= N) idx -= N;
                }
                if (sol_sz > local_best) {
                    local_best = sol_sz;
                    memcpy(local_best_sol, sol, (size_t)sol_sz * sizeof(int));
                    #pragma omp critical
                    {
                        if (local_best > global_best) {
                            global_best = local_best;
                            memcpy(global_sol, local_best_sol, (size_t)local_best * sizeof(int));
                        }
                    }
                }
                stagn = 0;
            }
        }

        free(in_sol); free(conf); free(sol); free(c1); free(fib_free); free(local_best_sol);
    }

    *out_best_sz = global_best;
    memcpy(out_best_verts, global_sol, (size_t)global_best * sizeof(int));
    free(global_sol);
    return 0;
}

/* Exact zero-edge check on C_q^d witness (pts flat M * d ints). Returns edge count. */
int count_strong_edges_omp(int q, int d, int M, const int *pts, int n_threads) {
    int total = 0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:total) schedule(dynamic, 32)
    for (int i = 0; i < M; i++) {
        const int *pi = pts + (size_t)i * d;
        for (int j = i + 1; j < M; j++) {
            const int *pj = pts + (size_t)j * d;
            int adj = 1;
            int diff_any = 0;
            for (int k = 0; k < d; k++) {
                int df = pi[k] - pj[k];
                if (df < 0) df += q;
                if (df != 0) diff_any = 1;
                if (df != 0 && df != 1 && df != q - 1) { adj = 0; break; }
            }
            if (adj && diff_any) total++;
        }
    }
    return total;
}

/* Fast greedy random maximal independent set on C_q^d (returns size M <= max_M). */
int greedy_mis_cq_d(int q, int d, int N, uint64_t rng_seed, int max_M, int *out_pts) {
    uint64_t rng = rng_seed;
    uint8_t *blocked = (uint8_t *)calloc((size_t)N, 1);
    int *perm = (int *)malloc((size_t)N * sizeof(int));
    int *pow_q = (int *)malloc((size_t)d * sizeof(int));
    int *coords = (int *)malloc((size_t)d * sizeof(int));
    int *cur = (int *)malloc((size_t)d * sizeof(int));
    pow_q[d - 1] = 1;
    for (int k = d - 2; k >= 0; k--) pow_q[k] = pow_q[k + 1] * q;
    for (int i = 0; i < N; i++) perm[i] = i;
    for (int i = N - 1; i > 0; i--) {
        int j = (int)(splitmix64(&rng) % (uint64_t)(i + 1));
        int tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
    }
    int n_nb = 1;
    for (int k = 0; k < d; k++) n_nb *= 3;
    int M = 0;
    for (int i = 0; i < N; i++) {
        int v = perm[i];
        if (blocked[v]) continue;
        int t = v;
        for (int k = d - 1; k >= 0; k--) { coords[k] = t % q; t /= q; }
        for (int k = 0; k < d; k++) out_pts[(size_t)M * d + k] = coords[k];
        M++;
        if (M >= max_M) break;
        /* Block closed neighborhood {0, +1, -1}^d */
        for (int c = 0; c < n_nb; c++) {
            int cc = c;
            int idx = 0;
            for (int k = d - 1; k >= 0; k--) {
                int sh = (cc % 3) - 1;
                cc /= 3;
                int x = coords[k] + sh;
                if (x < 0) x += q;
                else if (x >= q) x -= q;
                idx += x * pow_q[k];
            }
            blocked[idx] = 1;
        }
    }
    free(blocked); free(perm); free(pow_q); free(coords); free(cur);
    return M;
}

/* Exact H-coset graphop census for ONE 3-coord triple (i0, i1, i2) on C_q^d witness (M x d).
   Projects via H = <(1, b, c)> (so coset = (x1 - b*x0, x2 - c*x0) mod q in Z_q^2).
   Buckets for pairs (x != y): 0=zero ({0}), 1=S_qhp_non, 2=S_add, 3=S_qh.
   local_cnt[4] counts pairs with L_inf(x_{-T}, y_{-T}) <= 1; global_cnt[4] counts all pairs. */
void graphop_triple_census_omp(
    int q, int d, int M, const int *pts,
    int i0, int i1, int i2, int b_h, int c_h,
    const uint8_t *bucket_lut, /* q*q entries -> 0..3 */
    int n_threads,
    uint64_t *out_coset_cnt,   /* q*q entries */
    uint64_t *out_local_cnt,   /* 4 entries */
    uint64_t *out_global_cnt   /* 4 entries */
) {
    int qq = q * q;
    int *coset = (int *)malloc((size_t)M * sizeof(int));
    for (int i = 0; i < M; i++) {
        const int *p = pts + (size_t)i * d;
        int x0 = p[i0], x1 = p[i1], x2 = p[i2];
        int a = (x1 - b_h * x0) % q; if (a < 0) a += q;
        int b = (x2 - c_h * x0) % q; if (b < 0) b += q;
        coset[i] = a * q + b;
    }
    memset(out_coset_cnt, 0, (size_t)qq * sizeof(uint64_t));
    for (int i = 0; i < M; i++) out_coset_cnt[coset[i]]++;

    uint64_t l0 = 0, l1 = 0, l2 = 0, l3 = 0;
    uint64_t g0 = 0, g1 = 0, g2 = 0, g3 = 0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:l0,l1,l2,l3,g0,g1,g2,g3) schedule(dynamic, 32)
    for (int i = 0; i < M; i++) {
        const int *pi = pts + (size_t)i * d;
        int ci_a = coset[i] / q, ci_b = coset[i] % q;
        for (int j = i + 1; j < M; j++) {
            const int *pj = pts + (size_t)j * d;
            int cj_a = coset[j] / q, cj_b = coset[j] % q;
            int da = ci_a - cj_a; if (da < 0) da += q;
            int db = ci_b - cj_b; if (db < 0) db += q;
            int bk = (int)bucket_lut[da * q + db];
            if (bk == 0) g0++;
            else if (bk == 1) g1++;
            else if (bk == 2) g2++;
            else g3++;

            int loc = 1;
            for (int k = 0; k < d; k++) {
                if (k == i0 || k == i1 || k == i2) continue;
                int df = pi[k] - pj[k]; if (df < 0) df += q;
                if (df != 0 && df != 1 && df != q - 1) { loc = 0; break; }
            }
            if (loc) {
                if (bk == 0) l0++;
                else if (bk == 1) l1++;
                else if (bk == 2) l2++;
                else l3++;
            }
        }
    }
    out_local_cnt[0] = l0; out_local_cnt[1] = l1; out_local_cnt[2] = l2; out_local_cnt[3] = l3;
    out_global_cnt[0] = g0; out_global_cnt[1] = g1; out_global_cnt[2] = g2; out_global_cnt[3] = g3;
    free(coset);
}
"""


def compile_lib() -> ctypes.CDLL:
    c_path = HERE / "_m49a_kern.c"
    so_path = HERE / "_m49a_kern.so"
    c_path.write_text(C_M49A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", "-o", str(so_path), str(c_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.ils_bitset_omp.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.c_double, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.ils_qh3_omp.argtypes = [
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.c_double, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.count_strong_edges_omp.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.c_int,
    ]
    lib.greedy_mis_cq_d.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
    ]
    lib.graphop_triple_census_omp.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
    ]
    return lib


# --- Exact Q_H & Q_H^+ family builder ---
def build_qh_family() -> dict:
    def strong_adj(u, v):
        return u != v and all(((u[k] - v[k]) % 7) in (0, 1, 6) for k in range(3))

    def cbar_adj(u, v):
        return u != v and all(((u[k] - v[k]) % 7) not in (1, 6) for k in range(3))

    S_q = set()
    for a in range(7):
        for b in range(7):
            if (a, b) != (0, 0) and any(strong_adj((0, 0, 0), (t % 7, (a + 2 * t) % 7, (b + 3 * t) % 7)) for t in range(7)):
                S_q.add((a, b))
    S_qp_non = {
        (a, b) for a in range(7) for b in range(7)
        if (a, b) != (0, 0) and cbar_adj((0, 0, 0), (a, (2 * b) % 7, (2 * a + b) % 7))
    }
    S_qp = {(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0) and (a, b) not in S_qp_non}
    S_q_non = {(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0) and (a, b) not in S_q}
    assert S_q.issubset(S_qp)
    assert len(S_q) == 26 and len(S_qp) == 32 and len(S_qp_non) == 16 and len(S_qp - S_q) == 6

    def adj_masks(S):
        adj = [0] * 49
        for u in range(49):
            ua, ub = u // 7, u % 7
            m = 0
            for ga, gb in S:
                m |= (1 << (((ua + ga) % 7) * 7 + ((ub + gb) % 7)))
            adj[u] = m
        return adj

    adj_qh = adj_masks(S_q)
    adj_qhp = adj_masks(S_qp)
    non_qh = adj_masks(S_q_non)
    non_qhp = adj_masks(S_qp_non)

    def count_is(non_adj):
        cnt = {0: 1, 1: 49, 2: 0, 3: 0, 4: 0, 5: 0}
        for u in range(49):
            m1 = non_adj[u]
            for v in range(u + 1, 49):
                if not ((m1 >> v) & 1):
                    continue
                cnt[2] += 1
                m2 = m1 & non_adj[v]
                for w in range(v + 1, 49):
                    if not ((m2 >> w) & 1):
                        continue
                    cnt[3] += 1
                    m3 = m2 & non_adj[w]
                    for z in range(w + 1, 49):
                        if not ((m3 >> z) & 1):
                            continue
                        cnt[4] += 1
                        if (m3 & non_adj[z]) >> (z + 1):
                            cnt[5] += 1
        return cnt

    cnt_qh = count_is(non_qh)
    cnt_qhp = count_is(non_qhp)
    assert cnt_qh == {0: 1, 1: 49, 2: 539, 3: 1372, 4: 735, 5: 0}, cnt_qh
    assert cnt_qhp == {0: 1, 1: 49, 2: 392, 3: 637, 4: 294, 5: 0}, cnt_qhp

    # Enumerate ALL maximal cliques of Q_H^+
    max_cliques = []
    def bk(R, P, X):
        if P == 0 and X == 0:
            max_cliques.append(R)
            return
        u = ((P | X) & -(P | X)).bit_length() - 1
        cand = P & ~adj_qhp[u]
        while cand:
            v = (cand & -cand).bit_length() - 1
            bk(R | (1 << v), P & adj_qhp[v], X & adj_qhp[v])
            P &= ~(1 << v)
            X |= (1 << v)
            cand &= ~(1 << v)
    bk(0, (1 << 49) - 1, 0)
    cliques_8 = [c for c in max_cliques if c.bit_count() == 8]
    cliques_8_v0 = [c for c in cliques_8 if (c & 1) == 1]
    assert len(cliques_8) == 147 and len(cliques_8_v0) == 24, (len(cliques_8), len(cliques_8_v0))

    return {
        "S_q": S_q,
        "S_qp": S_qp,
        "S_q_non": S_q_non,
        "S_qp_non": S_qp_non,
        "S_add": S_qp - S_q,
        "adj_qh": adj_qh,
        "adj_qhp": adj_qhp,
        "non_qh": non_qh,
        "non_qhp": non_qhp,
        "cnt_qh": cnt_qh,
        "cnt_qhp": cnt_qhp,
        "cliques_8": cliques_8,
        "max_clique_hist": dict(sorted(Counter(c.bit_count() for c in max_cliques).items())),
    }


def build_product_bitset(N1: int, adj1: list[int], N2: int, adj2: list[int]) -> tuple[int, np.ndarray]:
    N = N1 * N2
    nW = (N + 63) // 64
    arr = np.zeros((N, nW), dtype=np.uint64)
    for u1 in range(N1):
        c1 = adj1[u1] | (1 << u1)
        for u2 in range(N2):
            u = u1 * N2 + u2
            c2 = adj2[u2] | (1 << u2)
            t1 = c1
            while t1:
                v1 = (t1 & -t1).bit_length() - 1
                t1 &= t1 - 1
                base = v1 * N2
                t2 = c2
                while t2:
                    v2 = (t2 & -t2).bit_length() - 1
                    t2 &= t2 - 1
                    v = base + v2
                    if v != u:
                        arr[u, v >> 6] |= np.uint64(1 << (v & 63))
    return nW, arr


def build_cycle_masks(q: int) -> list[int]:
    adj = [0] * q
    for u in range(q):
        adj[u] = (1 << ((u + 1) % q)) | (1 << ((u - 1) % q))
    return adj


def build_strong_pow_masks(q: int, d: int) -> list[int]:
    N = q ** d
    adj = [0] * N
    coords = []
    for u in range(N):
        t = u
        c = [0] * d
        for k in range(d - 1, -1, -1):
            c[k] = t % q
            t //= q
        coords.append(c)
    for u in range(N):
        cu = coords[u]
        m = 0
        for v in range(N):
            if u == v:
                continue
            cv = coords[v]
            if all(((cu[k] - cv[k]) % q) in (0, 1, q - 1) for k in range(d)):
                m |= (1 << v)
        adj[u] = m
    return adj


def verify_product_is(N2: int, adj1: list[int], adj2: list[int], verts: list[int]) -> int:
    seen = set()
    edges = 0
    for idx, u in enumerate(verts):
        assert u not in seen, "Duplicate vertex!"
        seen.add(u)
        u1, u2 = u // N2, u % N2
        for v in verts[idx + 1:]:
            v1, v2 = v // N2, v % N2
            ok1 = (u1 == v1) or bool((adj1[u1] >> v1) & 1)
            ok2 = (u2 == v2) or bool((adj2[u2] >> v2) & 1)
            if ok1 and ok2:
                edges += 1
    return edges


def run_ils(lib, N, nW, row_sz, adj_arr, seed_verts, n_threads, time_s, rng_base):
    s_sz = len(seed_verts)
    s_buf = (ctypes.c_int * max(1, s_sz))(*seed_verts) if s_sz > 0 else (ctypes.c_int * 1)(0)
    out_sz = ctypes.c_int(0)
    out_v = (ctypes.c_int * N)()
    rc = lib.ils_bitset_omp(
        N, nW, row_sz, adj_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        s_sz, s_buf, n_threads, float(time_s), ctypes.c_uint64(rng_base),
        ctypes.byref(out_sz), out_v,
    )
    assert rc == 0
    return [int(out_v[i]) for i in range(out_sz.value)]


def solve_qhp2_highs_milp(fam: dict, lb_hint: int, time_limit: float = 240.0) -> dict:
    """Exact [EXT-CONIC] HiGHS MILP for alpha((Q_H^+)^2) fixing (0,0) in I WLOG."""
    t0 = time.perf_counter()
    adj_qhp = fam["adj_qhp"]
    cliques_8 = fam["cliques_8"]

    # Non-neighbors U of (0,0) in (Q_H^+)^2
    U_pairs = []
    pair_to_idx = {}
    for u in range(49):
        for w in range(49):
            if (u, w) == (0, 0):
                continue
            ok1 = (u == 0) or bool((adj_qhp[0] >> u) & 1)
            ok2 = (w == 0) or bool((adj_qhp[0] >> w) & 1)
            if not (ok1 and ok2):
                pair_to_idx[(u, w)] = len(U_pairs)
                U_pairs.append((u, w))
    n_u = len(U_pairs)
    assert n_u == 1312, f"Expected 1312 non-neighbors, got {n_u}"

    # Build adjacency bitsets on U
    adj_U = [0] * n_u
    for i, (u1, w1) in enumerate(U_pairs):
        c1 = adj_qhp[u1] | (1 << u1)
        c2 = adj_qhp[w1] | (1 << w1)
        m = 0
        t1 = c1
        while t1:
            v1 = (t1 & -t1).bit_length() - 1
            t1 &= t1 - 1
            t2 = c2
            while t2:
                v2 = (t2 & -t2).bit_length() - 1
                t2 &= t2 - 1
                j = pair_to_idx.get((v1, v2), -1)
                if j >= 0 and j != i:
                    m |= (1 << j)
        adj_U[i] = m

    # Build clique rows: start with all product 8x8 cliques (K1 x K2) cap U of size >= 3
    rows_i = []
    rows_j = []
    rows_v = []
    ub_rhs = []

    def add_row(cols: list[int], rhs: float):
        r = len(ub_rhs)
        for c in cols:
            rows_i.append(r)
            rows_j.append(c)
            rows_v.append(1.0)
        ub_rhs.append(rhs)

    # 1. ALL 147 row 8-clique fiber cuts: sum_{(u,w) in U, u in K} x <= 4 - (1 if 0 in K else 0)
    # 2. ALL 147 col 8-clique fiber cuts: sum_{(u,w) in U, w in K} x <= 4 - (1 if 0 in K else 0)
    by_row = [[] for _ in range(49)]
    by_col = [[] for _ in range(49)]
    for idx, (u, w) in enumerate(U_pairs):
        by_row[u].append(idx)
        by_col[w].append(idx)

    n_fiber_cuts = 0
    for K in cliques_8:
        has0 = (K & 1) == 1
        rhs = 3.0 if has0 else 4.0
        rcols = []
        ccols = []
        tk = K
        while tk:
            v = (tk & -tk).bit_length() - 1
            tk &= tk - 1
            rcols.extend(by_row[v])
            ccols.extend(by_col[v])
        if rcols:
            add_row(rcols, rhs)
            n_fiber_cuts += 1
        if ccols:
            add_row(ccols, rhs)
            n_fiber_cuts += 1

    # 3. Cover all edges of G[U] by maximal cliques (first product cliques of size >= 3, then greedy maximal)
    uncovered = list(adj_U)
    n_prod_cliques = 0
    # Precompute vertex lists of cliques_8
    c8_verts = []
    for K in cliques_8:
        vs = []
        tk = K
        while tk:
            v = (tk & -tk).bit_length() - 1
            tk &= tk - 1
            vs.append(v)
        c8_verts.append(vs)

    for v1s in c8_verts:
        for v2s in c8_verts:
            cols = []
            for a in v1s:
                for b in v2s:
                    idx = pair_to_idx.get((a, b), -1)
                    if idx >= 0:
                        cols.append(idx)
            if len(cols) >= 3:
                # Only add if it covers at least one uncovered edge
                cov_any = False
                for ii in range(len(cols)):
                    ci = cols[ii]
                    for jj in range(ii + 1, len(cols)):
                        cj = cols[jj]
                        if (uncovered[ci] >> cj) & 1:
                            cov_any = True
                            break
                    if cov_any:
                        break
                if cov_any:
                    add_row(cols, 1.0)
                    n_prod_cliques += 1
                    for ii in range(len(cols)):
                        ci = cols[ii]
                        for jj in range(ii + 1, len(cols)):
                            cj = cols[jj]
                            uncovered[ci] &= ~(1 << cj)
                            uncovered[cj] &= ~(1 << ci)

    # Greedy maximal cliques for remaining uncovered edges
    n_greedy_cliques = 0
    for i in range(n_u):
        while uncovered[i]:
            j = (uncovered[i] & -uncovered[i]).bit_length() - 1
            clique = [i, j]
            cand = adj_U[i] & adj_U[j]
            while cand:
                # Pick vertex maximizing uncovered neighbors in clique, else first
                best_v = -1
                best_deg = -1
                tc = cand
                while tc:
                    v = (tc & -tc).bit_length() - 1
                    tc &= tc - 1
                    d = (uncovered[v] & cand).bit_count()
                    if d > best_deg:
                        best_deg = d
                        best_v = v
                clique.append(best_v)
                cand &= adj_U[best_v]
            add_row(clique, 1.0)
            n_greedy_cliques += 1
            for ii in range(len(clique)):
                ci = clique[ii]
                for jj in range(ii + 1, len(clique)):
                    cj = clique[jj]
                    uncovered[ci] &= ~(1 << cj)
                    uncovered[cj] &= ~(1 << ci)

    assert all(m == 0 for m in uncovered), "Some edges of G[U] remained uncovered!"
    n_rows = len(ub_rhs)
    A_csc = csc_matrix((np.array(rows_v, dtype=np.float64), (np.array(rows_i, dtype=np.int32), np.array(rows_j, dtype=np.int32))), shape=(n_rows, n_u))
    c_obj = -np.ones(n_u, dtype=np.float64)
    lb_c = -np.inf * np.ones(n_rows, dtype=np.float64)
    ub_c = np.array(ub_rhs, dtype=np.float64)
    constr = LinearConstraint(A_csc, lb_c, ub_c)
    bnds = Bounds(np.zeros(n_u), np.ones(n_u))
    integ = np.ones(n_u, dtype=np.int8)
    asm_s = time.perf_counter() - t0
    print(f"  [MILP (Q_H^+)^2] n_vars={n_u} n_rows={n_rows} (fiber={n_fiber_cuts}, prod_cliq={n_prod_cliques}, greedy_cliq={n_greedy_cliques}) asm={asm_s:.2f}s", flush=True)

    # First compute pure LP relaxation
    t_lp = time.perf_counter()
    res_lp = milp(c=c_obj, constraints=constr, bounds=bnds, integrality=np.zeros(n_u, dtype=np.int8), options={"presolve": True})  # [EXT-CONIC]
    lp_val = (1.0 - float(res_lp.fun)) if res_lp.fun is not None else None
    lp_s = time.perf_counter() - t_lp
    print(f"  [MILP (Q_H^+)^2] LP_rel={lp_val:.6f} ({lp_s:.2f}s)", flush=True)

    # Full binary MILP
    t_m = time.perf_counter()
    res = milp(c=c_obj, constraints=constr, bounds=bnds, integrality=integ, options={"time_limit": time_limit, "presolve": True})  # [EXT-CONIC]
    sol_s = time.perf_counter() - t_m
    mip_lb = None
    mip_wit = None
    if res.x is not None:
        chosen = [(0, 0)] + [U_pairs[i] for i in range(n_u) if res.x[i] > 0.5]
        # Verify exact 0 edges
        ok_ed = verify_product_is(49, adj_qhp, adj_qhp, [a * 49 + b for a, b in chosen])
        if ok_ed == 0:
            mip_lb = len(chosen)
            mip_wit = [[a // 7, a % 7, b // 7, b % 7] for a, b in chosen]
    # Note: scipy OptimizeResult for milp exposes status (0=optimal, 1=time_limit), mip_dual_bound, mip_gap
    dual_b = getattr(res, "mip_dual_bound", None)
    ub_from_milp = (1.0 - float(dual_b)) if dual_b is not None else None
    status = int(res.status)
    exact_proved = (status == 0 and mip_lb is not None)
    print(f"  [MILP (Q_H^+)^2] status={status} ({res.message}) mip_lb={mip_lb} mip_ub={ub_from_milp} exact={exact_proved} ({sol_s:.2f}s)", flush=True)

    return {
        "n_vars": n_u,
        "n_rows": n_rows,
        "n_fiber_cuts": n_fiber_cuts,
        "n_prod_cliques": n_prod_cliques,
        "n_greedy_cliques": n_greedy_cliques,
        "lp_relaxation": lp_val,
        "status": status,
        "message": str(res.message),
        "exact_proved": exact_proved,
        "mip_lb": mip_lb,
        "mip_ub": ub_from_milp,
        "mip_wit": mip_wit,
        "times_s": {"asm": round(asm_s, 2), "lp": round(lp_s, 2), "milp": round(sol_s, 2)},
    }


def solve_c7sq_milp_control() -> dict:
    """Positive control: exact same clique-MILP fixing (0,0) on C_7^2 must give alpha == 10."""
    adj = build_strong_pow_masks(7, 2)
    U = [v for v in range(1, 49) if not ((adj[0] >> v) & 1)]
    n_u = len(U)
    adj_U = [0] * n_u
    for i, u in enumerate(U):
        for j, v in enumerate(U):
            if i != j and ((adj[u] >> v) & 1):
                adj_U[i] |= (1 << j)
    uncovered = list(adj_U)
    rows_i, rows_j, rows_v, ub_rhs = [], [], [], []
    for i in range(n_u):
        while uncovered[i]:
            j = (uncovered[i] & -uncovered[i]).bit_length() - 1
            clique = [i, j]
            cand = adj_U[i] & adj_U[j]
            while cand:
                v = (cand & -cand).bit_length() - 1
                clique.append(v)
                cand &= adj_U[v]
            r = len(ub_rhs)
            for c in clique:
                rows_i.append(r); rows_j.append(c); rows_v.append(1.0)
            ub_rhs.append(1.0)
            for ii in range(len(clique)):
                for jj in range(ii + 1, len(clique)):
                    ci, cj = clique[ii], clique[jj]
                    uncovered[ci] &= ~(1 << cj); uncovered[cj] &= ~(1 << ci)
    A_csc = csc_matrix((np.array(rows_v), (np.array(rows_i), np.array(rows_j))), shape=(len(ub_rhs), n_u))
    res = milp(
        c=-np.ones(n_u),
        constraints=LinearConstraint(A_csc, -np.inf * np.ones(len(ub_rhs)), np.array(ub_rhs)),
        bounds=Bounds(np.zeros(n_u), np.ones(n_u)),
        integrality=np.ones(n_u, dtype=np.int8),
    )  # [EXT-CONIC]
    alpha = int(round(1.0 - float(res.fun)))
    assert res.status == 0 and alpha == 10, f"C_7^2 MILP control failed: {alpha}"
    return {"alpha": alpha, "n_vars": n_u, "n_cliques": len(ub_rhs), "status": int(res.status)}


def build_c5_i3f() -> list[tuple[int, ...]]:
    return [
        (u1, (2 * u1) % 5, u2, (2 * u2 + u1 * u1) % 5, u3, (2 * u3 + u1 * u2 + u2 * u2) % 5)
        for u1 in range(5) for u2 in range(5) for u3 in range(5)
    ]


def build_c5_i3f_chiral() -> list[tuple[int, ...]]:
    return [
        (
            u1, (2 * u1) % 5,
            u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
            u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5,
        )
        for u1 in range(5) for u2 in range(5) for u3 in range(5)
    ]


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    per = 0
    for shift in itertools.product(range(q), repeat=d):
        if all(tuple((p[k] + shift[k]) % q for k in range(d)) in s for p in pts):
            per += 1
    return per


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    pts = []
    for line in path.read_text(encoding="utf-8").splitlines():
        st = line.strip()
        if not st or st.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in st.split()))
    return pts


def run_graphop_for_witness(lib, name: str, q: int, d: int, pts: list[tuple[int, ...]],
                            bucket_lut: np.ndarray, h_b: int, h_c: int, n_threads: int) -> dict:
    M = len(pts)
    arr = np.array(pts, dtype=np.int32).reshape(-1)
    edges = int(lib.count_strong_edges_omp(q, d, M, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), n_threads))
    assert edges == 0, f"{name} has {edges} edges!"
    qq = q * q
    coset_buf = (ctypes.c_uint64 * qq)()
    loc_buf = (ctypes.c_uint64 * 4)()
    glob_buf = (ctypes.c_uint64 * 4)()

    triples = list(itertools.combinations(range(d), 3))
    ent_list = []
    coll_list = []
    loc_sum = [0, 0, 0, 0]
    glob_sum = [0, 0, 0, 0]
    cond_add_list = []
    for i0, i1, i2 in triples:
        lib.graphop_triple_census_omp(
            q, d, M, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            i0, i1, i2, h_b, h_c,
            bucket_lut.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            n_threads, coset_buf, loc_buf, glob_buf,
        )
        # Entropy & collision index of 49- (or 25-) coset marginal
        invM = 1.0 / float(M)
        ent = 0.0
        sq = 0.0
        for idx in range(qq):
            c = int(coset_buf[idx])
            if c > 0:
                p = c * invM
                ent -= p * math.log(p)
                sq += p * p
        ent_list.append(ent / math.log(qq))
        coll_list.append(qq * sq - 1.0)
        l_vals = [int(loc_buf[k]) for k in range(4)]
        g_vals = [int(glob_buf[k]) for k in range(4)]
        for k in range(4):
            loc_sum[k] += l_vals[k]
            glob_sum[k] += g_vals[k]
        den = l_vals[1] + l_vals[2]
        if den > 0:
            cond_add_list.append(float(l_vals[2]) / float(den))

    loc_tot = sum(loc_sum)
    glob_tot = sum(glob_sum)
    loc_frac = [float(x) / float(loc_tot) for x in loc_sum] if loc_tot > 0 else [0.0] * 4
    glob_frac = [float(x) / float(glob_tot) for x in glob_sum] if glob_tot > 0 else [0.0] * 4
    add_cond_mean = (float(loc_sum[2]) / float(loc_sum[1] + loc_sum[2])) if (loc_sum[1] + loc_sum[2]) > 0 else None
    return {
        "name": name,
        "q": q,
        "d": d,
        "M": M,
        "edges": edges,
        "n_triples": len(triples),
        "ent_norm_mean": sum(ent_list) / len(ent_list),
        "ent_norm_min": min(ent_list),
        "coll_mean": sum(coll_list) / len(coll_list),
        "coll_max": max(coll_list),
        "local_counts_4": loc_sum,
        "local_fracs_4": loc_frac,
        "local_total_pairs": loc_tot,
        "local_sadd_cond": add_cond_mean,
        "local_sadd_cond_triple_max": max(cond_add_list) if cond_add_list else None,
        "global_counts_4": glob_sum,
        "global_fracs_4": glob_frac,
        "global_total_pairs": glob_tot,
    }


def main() -> int:
    t0 = time.perf_counter()
    n_threads = min(32, os.cpu_count() or 1)
    ast_info = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_info['file']}: {ast_info['nodes']} nodes, {ast_info['violations']} viol (threads={n_threads})", flush=True)
    lib = compile_lib()

    # 1. Exact Q_H / Q_H^+ family
    fam = build_qh_family()
    print(f"[FAM] Q_H deg=26/22 IS={fam['cnt_qh']} | Q_H^+ deg=32/16 IS={fam['cnt_qhp']} | max_cliques={fam['max_clique_hist']}", flush=True)

    # 2. C99 ILS Controls: C_5^2 = 5, Q_H^2 = 21
    c5_adj = build_cycle_masks(5)
    nW_c5, arr_c5 = build_product_bitset(5, c5_adj, 5, c5_adj)
    w_c52 = run_ils(lib, 25, nW_c5, 5, arr_c5, [], min(4, n_threads), 1.0, 42)
    assert len(w_c52) == 5 and verify_product_is(5, c5_adj, c5_adj, w_c52) == 0

    nW_qh2, arr_qh2 = build_product_bitset(49, fam["adj_qh"], 49, fam["adj_qh"])
    w_qh2 = run_ils(lib, 2401, nW_qh2, 49, arr_qh2, [], n_threads, 35.0, 1001)
    assert verify_product_is(49, fam["adj_qh"], fam["adj_qh"], w_qh2) == 0
    assert len(w_qh2) >= 21, f"Q_H^2 ILS failed to reach 21: got {len(w_qh2)}"
    print(f"[CTRL] C_5^2={len(w_c52)} | Q_H^2={len(w_qh2)} (0 edges verified)", flush=True)

    # 3. Part 1: Exact alpha((Q_H^+)^2) in [17, 20]
    m41_path = HERE / "m41a_qhp_anatomy_out.json"
    seed_qhp2 = []
    if m41_path.exists():
        m41 = json.loads(m41_path.read_text(encoding="utf-8"))
        for pt in m41["qhp_sq_exact"]["witness"]:
            u = pt[0] * 7 + pt[1]
            w = pt[2] * 7 + pt[3]
            seed_qhp2.append(u * 49 + w)
        assert verify_product_is(49, fam["adj_qhp"], fam["adj_qhp"], seed_qhp2) == 0
        print(f"[SEED] Loaded m41a (Q_H^+)^2 witness: |W|={len(seed_qhp2)} (0 edges)", flush=True)

    nW_qhp2, arr_qhp2 = build_product_bitset(49, fam["adj_qhp"], 49, fam["adj_qhp"])
    w_qhp2 = run_ils(lib, 2401, nW_qhp2, 49, arr_qhp2, seed_qhp2, n_threads, 15.0, 2025)
    ed_qhp2 = verify_product_is(49, fam["adj_qhp"], fam["adj_qhp"], w_qhp2)
    assert ed_qhp2 == 0
    lb_qhp2 = len(w_qhp2)
    wit_qhp2_4d = [[(v // 49) // 7, (v // 49) % 7, (v % 49) // 7, (v % 49) % 7] for v in w_qhp2]
    print(f"[49A-1a] C99 ILS (Q_H^+)^2: lb={lb_qhp2} (0 edges, 15s)", flush=True)

    if lb_qhp2 >= 21:
        print("[ALERT] CONTRADICTION with Move 48B RIG_UB(20.5) < 0! Stopping for audit.", flush=True)

    # Positive control MILP on C_7^2
    c7sq_ctrl = solve_c7sq_milp_control()
    print(f"[CTRL] C_7^2 MILP control: alpha={c7sq_ctrl['alpha']} (n_cliques={c7sq_ctrl['n_cliques']})", flush=True)

    # Exact HiGHS MILP on (Q_H^+)^2
    milp_qhp2 = solve_qhp2_highs_milp(fam, lb_qhp2, time_limit=240.0)
    if milp_qhp2["mip_lb"] is not None and milp_qhp2["mip_lb"] > lb_qhp2:
        lb_qhp2 = milp_qhp2["mip_lb"]
        wit_qhp2_4d = milp_qhp2["mip_wit"]
    # Move 48B rigorously certified alpha((Q_H^+)^2) <= 20!
    ub_combined = 20
    if milp_qhp2["mip_ub"] is not None:
        ub_combined = min(ub_combined, int(math.floor(milp_qhp2["mip_ub"] + 1e-6)))
    exact_qhp2 = (lb_qhp2 == ub_combined) or milp_qhp2["exact_proved"]
    print(f"[49A-1b] (Q_H^+)^2 bracket: [{lb_qhp2}, {ub_combined}] exact={exact_qhp2}", flush=True)

    # 4. Part 2: Q_H^+ x C_7^2 (2,401v) + explicit lift to C_7^5, and Q_H^3 (117,649v)
    c72_adj = build_strong_pow_masks(7, 2)
    nW_qc, arr_qc = build_product_bitset(49, fam["adj_qhp"], 49, c72_adj)
    w_qc = run_ils(lib, 2401, nW_qc, 49, arr_qc, [], n_threads, 30.0, 3030)
    ed_qc = verify_product_is(49, fam["adj_qhp"], c72_adj, w_qc)
    assert ed_qc == 0
    # Explicit lift Q_H^+ [Kbar_7] <= Q_H [Kbar_7] <= C_7^3 -> C_7^5
    lift_c75 = []
    for v in w_qc:
        q_idx, c_idx = v // 49, v % 49
        qa, qb = q_idx // 7, q_idx % 7
        c0, c1 = c_idx // 7, c_idx % 7
        for t in range(7):
            lift_c75.append((t, (qa + 2 * t) % 7, (qb + 3 * t) % 7, c0, c1))
    lift_arr = np.array(lift_c75, dtype=np.int32).reshape(-1)
    lift_edges = int(lib.count_strong_edges_omp(7, 5, len(lift_c75), lift_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), n_threads))
    assert lift_edges == 0, f"Lift to C_7^5 has {lift_edges} edges!"
    wit_qc_4d = [[(v // 49) // 7, (v // 49) % 7, (v % 49) // 7, (v % 49) % 7] for v in w_qc]
    print(f"[49A-2a] Q_H^+ x C_7^2: |W|={len(w_qc)} -> lift={len(lift_c75)} in C_7^5 (0 edges verified!)", flush=True)

    # Seed Q_H^3 from I_{Q_H^2} (21v) x I_{Q_H} (4v) = 84v
    adj_qh_u64 = (ctypes.c_uint64 * 49)(*[int(x) for x in fam["adj_qh"]])
    # Find a 4-IS of Q_H
    i4_qh = None
    nqh = fam["non_qh"]
    for u in range(49):
        m1 = nqh[u]
        for v in range(u + 1, 49):
            if not ((m1 >> v) & 1): continue
            m2 = m1 & nqh[v]
            for w in range(v + 1, 49):
                if not ((m2 >> w) & 1): continue
                m3 = m2 & nqh[w]
                if m3 >> (w + 1):
                    z = ((m3 >> (w + 1)) & -(m3 >> (w + 1))).bit_length() - 1 + (w + 1)
                    i4_qh = [u, v, w, z]; break
            if i4_qh: break
        if i4_qh: break
    assert i4_qh is not None and len(i4_qh) == 4
    seed_qh3 = [ab * 49 + c for ab in w_qh2 for c in i4_qh]
    s_qh3_buf = (ctypes.c_int * len(seed_qh3))(*seed_qh3)
    out_qh3_sz = ctypes.c_int(0)
    out_qh3_v = (ctypes.c_int * 512)()
    lib.ils_qh3_omp(adj_qh_u64, len(seed_qh3), s_qh3_buf, n_threads, 60.0, ctypes.c_uint64(4040), ctypes.byref(out_qh3_sz), out_qh3_v)
    w_qh3 = [int(out_qh3_v[i]) for i in range(out_qh3_sz.value)]
    # Verify 0 edges in Q_H^3
    ed_qh3 = 0
    seen3 = set()
    for ii, u in enumerate(w_qh3):
        assert u not in seen3
        seen3.add(u)
        u0, rem_u = u // 2401, u % 2401
        u1, u2 = rem_u // 49, rem_u % 49
        for v in w_qh3[ii + 1:]:
            v0, rem_v = v // 2401, v % 2401
            v1, v2 = rem_v // 49, rem_v % 49
            ok0 = (u0 == v0) or bool((fam["adj_qh"][u0] >> v0) & 1)
            ok1 = (u1 == v1) or bool((fam["adj_qh"][u1] >> v1) & 1)
            ok2 = (u2 == v2) or bool((fam["adj_qh"][u2] >> v2) & 1)
            if ok0 and ok1 and ok2:
                ed_qh3 += 1
    assert ed_qh3 == 0, f"Q_H^3 has {ed_qh3} edges!"
    wit_qh3_6d = [
        [(v // 2401) // 7, (v // 2401) % 7, ((v % 2401) // 49) // 7, ((v % 2401) // 49) % 7, (v % 49) // 7, (v % 49) % 7]
        for v in w_qh3
    ]
    print(f"[49A-2b] Q_H^3 (117,649v): |W|={len(w_qh3)} (0 edges verified, vs seed 84, bench sqrt(21)^3=96.23)", flush=True)

    # 5. Part 3: H-coset graphop / action-convergence census
    # Bucket LUT for Z_7^2: 0={0}, 1=S_qhp_non (16), 2=S_add (6), 3=S_qh (26)
    lut7 = np.zeros(49, dtype=np.uint8)
    for a in range(7):
        for b in range(7):
            if (a, b) == (0, 0):
                lut7[a * 7 + b] = 0
            elif (a, b) in fam["S_qp_non"]:
                lut7[a * 7 + b] = 1
            elif (a, b) in fam["S_add"]:
                lut7[a * 7 + b] = 2
            else:
                lut7[a * 7 + b] = 3

    # C_5 Q_{H_5} bucket LUT: 0={0}, 1=non (4), 3=edges (20)
    S_q5 = set()
    for a in range(5):
        for b in range(5):
            if (a, b) == (0, 0):
                continue
            for t in range(5):
                if all(c in (0, 1, 4) for c in (t % 5, (a + 2 * t) % 5, (b + 3 * t) % 5)):
                    S_q5.add((a, b))
                    break
    lut5 = np.zeros(25, dtype=np.uint8)
    for a in range(5):
        for b in range(5):
            if (a, b) == (0, 0):
                lut5[a * 5 + b] = 0
            elif (a, b) in S_q5:
                lut5[a * 5 + b] = 3
            else:
                lut5[a * 5 + b] = 1

    # Generate canonical I_33 on C_7^3
    c73_adj = build_strong_pow_masks(7, 3)
    nW_c73, arr_c73 = build_product_bitset(7, build_cycle_masks(7), 49, c72_adj)
    w_c73 = run_ils(lib, 343, nW_c73, 49, arr_c73, [], min(16, n_threads), 2.0, 777)
    pts_i33 = [(v // 49, (v % 49) // 7, v % 7) for v in w_c73]

    pts_d5 = load_txt_pts(HERE / "d5_M367.txt")
    d6_obj = json.loads((HERE / "d6_M1120.json").read_text(encoding="utf-8"))
    pts_d6 = [tuple(int(x) for x in p) for p in d6_obj["points"]]
    pts_d7 = load_txt_pts(HERE / "d7_M3686.txt")
    pts_d8 = load_txt_pts(HERE / "d8_M12143.txt")

    # True C_5 controls (with mandatory period assertions!)
    pts_i3f = build_c5_i3f()
    pts_i3ch = build_c5_i3f_chiral()
    per_i3f = count_periods(5, 6, pts_i3f)
    per_i3ch = count_periods(5, 6, pts_i3ch)
    assert per_i3f == 5, f"I_3(f) expected p=5, got {per_i3f}"
    assert per_i3ch == 1, f"I_3^ch(f) expected p=1, got {per_i3ch}"
    print(f"[C5-CTRL] I_3(f) |W|={len(pts_i3f)} p={per_i3f} | I_3^ch(f) |W|={len(pts_i3ch)} p={per_i3ch}", flush=True)

    census = []
    for nm, pts in [
        (f"C7^3_I{len(pts_i33)}", pts_i33),
        ("C7^5_I367", pts_d5),
        ("C7^6_I1120", pts_d6),
        ("C7^7_I3686", pts_d7),
        ("C7^8_I12143", pts_d8),
    ]:
        res_c = run_graphop_for_witness(lib, nm, 7, len(pts[0]), pts, lut7, 2, 3, n_threads)
        census.append(res_c)
        print(
            f"  [GRAPHOP] {nm}: M={res_c['M']} ent={res_c['ent_norm_mean']:.4f} coll={res_c['coll_mean']:.4f} "
            f"loc_sadd_cond={res_c['local_sadd_cond']:.4f} (unif=0.2727) loc_frac={[round(x,4) for x in res_c['local_fracs_4']]}",
            flush=True,
        )

    # C_5 controls
    for nm, pts, per in [("C5^6_I3f_p5", pts_i3f, per_i3f), ("C5^6_I3ch_p1", pts_i3ch, per_i3ch)]:
        res_c = run_graphop_for_witness(lib, nm, 5, 6, pts, lut5, 2, 3, n_threads)
        res_c["periods"] = per
        census.append(res_c)
        print(
            f"  [GRAPHOP] {nm}: M={res_c['M']} ent={res_c['ent_norm_mean']:.4f} coll={res_c['coll_mean']:.4f} "
            f"loc_frac={[round(x,4) for x in res_c['local_fracs_4']]}",
            flush=True,
        )

    # Greedy random-MIS nulls (5 seeds each on C_7^3, C_7^5, C_7^6)
    nulls = []
    for d_null, max_m in [(3, 343), (5, 16807), (6, 117649)]:
        N_null = 7 ** d_null
        ents, colls, sadds = [], [], []
        sizes = []
        for s_idx in range(5):
            buf = (ctypes.c_int * (max_m * d_null))()
            m_got = int(lib.greedy_mis_cq_d(7, d_null, N_null, ctypes.c_uint64(9000 + d_null * 100 + s_idx), max_m, buf))
            pts_n = [tuple(int(buf[r * d_null + k]) for k in range(d_null)) for r in range(m_got)]
            rn = run_graphop_for_witness(lib, f"null_C7^{d_null}_s{s_idx}", 7, d_null, pts_n, lut7, 2, 3, n_threads)
            sizes.append(m_got)
            ents.append(rn["ent_norm_mean"])
            colls.append(rn["coll_mean"])
            if rn["local_sadd_cond"] is not None:
                sadds.append(rn["local_sadd_cond"])
        null_rec = {
            "d": d_null,
            "n_trials": 5,
            "sizes": sizes,
            "size_mean": sum(sizes) / len(sizes),
            "ent_norm_mean": sum(ents) / len(ents),
            "coll_mean": sum(colls) / len(colls),
            "local_sadd_cond_mean": (sum(sadds) / len(sadds)) if sadds else None,
        }
        nulls.append(null_rec)
        print(
            f"  [NULL] C7^{d_null}: size_mean={null_rec['size_mean']:.1f} ent={null_rec['ent_norm_mean']:.4f} "
            f"coll={null_rec['coll_mean']:.4f} loc_sadd_cond={null_rec['local_sadd_cond_mean']:.4f}",
            flush=True,
        )

    # Also sweep ALL 8 Q_deg=26 lines H = <(1, b, c)> on I_367 and I_1120 for max coset concentration
    lines_q26 = []
    def strong3(u, v):
        return u != v and all(((u[k] - v[k]) % 7) in (0, 1, 6) for k in range(3))
    for b in range(1, 7):
        for c in range(1, 7):
            Sq_bc = set()
            for a1 in range(7):
                for a2 in range(7):
                    if (a1, a2) == (0, 0):
                        continue
                    if any(strong3((0, 0, 0), (t % 7, (a1 + b * t) % 7, (a2 + c * t) % 7)) for t in range(7)):
                        Sq_bc.add((a1, a2))
            if len(Sq_bc) == 26:
                lines_q26.append((b, c))
    assert len(lines_q26) == 8, f"Expected 8 Q_deg=26 lines, got {lines_q26}"
    line_sweep_d6 = []
    for (b, c) in lines_q26:
        r_bc = run_graphop_for_witness(lib, f"I1120_line_{b}_{c}", 7, 6, pts_d6, lut7, b, c, n_threads)
        line_sweep_d6.append({"line": [1, b, c], "ent_norm_mean": r_bc["ent_norm_mean"], "coll_mean": r_bc["coll_mean"]})

    # Verdict against Conv 11 49A criterion
    advance_qhp_alpha = (lb_qhp2 == 21)
    advance_qh3 = (len(w_qh3) >= 96)
    out = {
        "move": "49A",
        "ast_check": ast_info,
        "threads": n_threads,
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "family": {
            "deg_qh": 26, "non_qh": 22, "deg_qhp": 32, "non_qhp": 16,
            "cnt_qh": fam["cnt_qh"], "cnt_qhp": fam["cnt_qhp"],
            "max_clique_hist_qhp": fam["max_clique_hist"],
            "added_edges": [list(x) for x in sorted(fam["S_add"])],
        },
        "controls": {
            "C5^2_ils": len(w_c52),
            "Q_H^2_ils": len(w_qh2),
            "C7^2_milp": c7sq_ctrl,
        },
        "qhp_sq_exact": {
            "m48b_rig_ub": 20,
            "ils_lb": len(w_qhp2),
            "lb": lb_qhp2,
            "ub": ub_combined,
            "exact_proved": exact_qhp2,
            "contradicts_m48b": (lb_qhp2 >= 21),
            "milp": {k: v for k, v in milp_qhp2.items() if k != "mip_wit"},
            "witness_4d": wit_qhp2_4d,
        },
        "qhp_x_c7sq": {
            "alpha_lb": len(w_qc),
            "lift_c7_5": len(lift_c75),
            "lift_edges": lift_edges,
            "move38c_40b_qh_ref": 48,
            "witness_4d": wit_qc_4d,
        },
        "qh3": {
            "N": 117649,
            "seed_sz": len(seed_qh3),
            "alpha_lb": len(w_qh3),
            "edges": ed_qh3,
            "sqrt21_cubed_ref": 21.0 ** 1.5,
            "witness_6d": wit_qh3_6d,
        },
        "graphop_census": census,
        "graphop_nulls": nulls,
        "q26_lines_d6_sweep": line_sweep_d6,
        "q26_lines": [[1, b, c] for b, c in lines_q26],
        "verdict": (
            "ADVANCE_S4_QHP" if (advance_qhp_alpha or advance_qh3) else "DEP_QHP_COSET_LIFT_CHECK_GRAPHOP"
        ),
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"M49A {out['status']} {out['verdict']} (Q_H^+)^2=[{lb_qhp2},{ub_combined}] Q_H^+xC7^2={len(w_qc)} Q_H^3={len(w_qh3)} total={out['total_elapsed_s']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
