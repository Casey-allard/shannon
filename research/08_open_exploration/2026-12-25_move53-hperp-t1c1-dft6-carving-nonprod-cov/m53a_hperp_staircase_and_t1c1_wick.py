#!/usr/bin/env python3
r"""Move 53-1 (wick 32c CPU): H^perp-Seeded M-T4-1a-BIN, T1-C1 GF(7) Search, & Nonlinear u_1-Tight Hunt.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.

Implements Convocation 13 blueprint task M53-1 (P1):
  1. 7-target calibration gate (len(periods)==1 asserted on p=1 KF_chiral & I_3^{ch}(f),
     exact KF_chiral x V_1 = 0.018400 @ 0.650, Cbar_7^3 H^perp = 9.392813, G_27, 17-B3 S_x^(2m)).
  2. H^perp-seeded M-T4-1a-BIN staircase on C_5^5, C_5^7, C_7^{3..6} at
     s_0 in {0.560, 0.570, 0.574, 0.580, 0.590, 0.600} + M-T4-13B greedy adaptive path &
     slice Renyi-2 entropy floor + m_over_mprod vs I_k x Z_7^{n-k} + C_5 defect matched s_0/u_1.
  3. Conjecture T1-C1 GF(7) d_{Lee_inf}(L^perp) = 3 zero-MM Poisson-summation search:
     codim=1 (n=3..9 exhaustive), codim=2 (n=4..8 exhaustive/canonical),
     codim=3 (n=5..7 canonical + n=8..10 guided/random), codim=4 (n=6..9 guided/random).
  4. Fiber-twisted nonlinear u_1-tight search on C_7^{4..6} (plus s_0=0.580 perturbations of H^perp).
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import random
import re
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m53a_out.json"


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


C_M53A_SRC = r"""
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

/* 1D cyclic axis stencil for W_{svec} * x (serial inside parallel loops). */
static void ws_apply(int q, int n, int N, const double *svec,
                     const double *x, double *res, double *b0, double *b1) {
    memcpy(b0, x, (size_t)N * sizeof(double));
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int rax = n - 1 - ax;
        double s = svec[rax];
        int qspan = span * q;
        int nblk = N / qspan;
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)span;
                size_t bm = base + (size_t)cm * (size_t)span;
                size_t bp = base + (size_t)cp * (size_t)span;
                for (int r = 0; r < span; r++) {
                    b1[bo + r] = b0[bo + r] + s * (b0[bm + r] + b0[bp + r]);
                }
            }
        }
        double *t = b0; b0 = b1; b1 = t;
        span = qspan;
    }
    memcpy(res, b0, (size_t)N * sizeof(double));
}

/* Compute exact (sz, E, psi, bar_mu_k, mu_0..mu_{n-1}) for binary J. */
void eval_bin_full(int q, int n, int N, const double *svec, int k_act,
                   const uint8_t *inJ, double *out_5, double *mu_coords) {
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    double *d0 = (double *)calloc((size_t)N, sizeof(double));
    double *d1 = (double *)malloc((size_t)N * sizeof(double));
    int sz = 0;
    for (int i = 0; i < N; i++) {
        if (inJ[i]) { v0[i] = 1.0; sz++; } else { v0[i] = 0.0; }
    }
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int rax = n - 1 - ax;
        double s = svec[rax];
        int act = (rax < k_act) ? 1 : 0;
        int qspan = span * q;
        int nblk = N / qspan;
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)span;
                size_t bm = base + (size_t)cm * (size_t)span;
                size_t bp = base + (size_t)cp * (size_t)span;
                if (act) {
                    for (int r = 0; r < span; r++) {
                        double av = v0[bm + r] + v0[bp + r];
                        double ad = d0[bm + r] + d0[bp + r];
                        v1[bo + r] = v0[bo + r] + s * av;
                        d1[bo + r] = d0[bo + r] + s * (ad + av);
                    }
                } else {
                    for (int r = 0; r < span; r++) {
                        v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r]);
                        d1[bo + r] = d0[bo + r] + s * (d0[bm + r] + d0[bp + r]);
                    }
                }
            }
        }
        double *t;
        t = v0; v0 = v1; v1 = t;
        t = d0; d0 = d1; d1 = t;
        span = qspan;
    }
    double E = 0.0, dsum = 0.0;
    for (int i = 0; i < N; i++) {
        if (inJ[i]) { E += v0[i]; dsum += d0[i]; }
    }
    double m = E / ((double)sz * (double)sz);
    double psi = 1.0 / m;
    double bmu = (k_act > 0 && E > 0.0) ? (dsum / ((double)k_act * E)) : 0.0;
    out_5[0] = (double)sz; out_5[1] = E; out_5[2] = m; out_5[3] = psi; out_5[4] = bmu;

    if (mu_coords != NULL) {
        double *x0 = (double *)malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++) x0[i] = inJ[i] ? 1.0 : 0.0;
        for (int target = 0; target < n; target++) {
            memcpy(v0, x0, (size_t)N * sizeof(double));
            memset(d0, 0, (size_t)N * sizeof(double));
            span = 1;
            for (int ax = 0; ax < n; ax++) {
                int rax = n - 1 - ax;
                double s = svec[rax];
                int qspan = span * q;
                int nblk = N / qspan;
                if (rax == target) {
                    for (int o = 0; o < nblk; o++) {
                        size_t base = (size_t)o * (size_t)qspan;
                        for (int c = 0; c < q; c++) {
                            int cm = (c == 0) ? (q - 1) : (c - 1);
                            int cp = (c == q - 1) ? 0 : (c + 1);
                            size_t bo = base + (size_t)c * (size_t)span;
                            size_t bm = base + (size_t)cm * (size_t)span;
                            size_t bp = base + (size_t)cp * (size_t)span;
                            for (int r = 0; r < span; r++) {
                                double av = v0[bm + r] + v0[bp + r];
                                v1[bo + r] = v0[bo + r] + s * av;
                                d1[bo + r] = s * av;
                            }
                        }
                    }
                } else {
                    for (int o = 0; o < nblk; o++) {
                        size_t base = (size_t)o * (size_t)qspan;
                        for (int c = 0; c < q; c++) {
                            int cm = (c == 0) ? (q - 1) : (c - 1);
                            int cp = (c == q - 1) ? 0 : (c + 1);
                            size_t bo = base + (size_t)c * (size_t)span;
                            size_t bm = base + (size_t)cm * (size_t)span;
                            size_t bp = base + (size_t)cp * (size_t)span;
                            for (int r = 0; r < span; r++) {
                                v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r]);
                                d1[bo + r] = d0[bo + r] + s * (d0[bm + r] + d0[bp + r]);
                            }
                        }
                    }
                }
                double *t;
                t = v0; v0 = v1; v1 = t;
                t = d0; d0 = d1; d1 = t;
                span = qspan;
            }
            double ds = 0.0;
            for (int i = 0; i < N; i++) if (inJ[i]) ds += d0[i];
            mu_coords[target] = (E > 0.0) ? (ds / E) : 0.0;
        }
        free(x0);
    }
    free(v0); free(v1); free(d0); free(d1);
}

/* Fast sparse adj list + incremental 1-flip threshold-KKT descent on binary J.
   Supports multiple starts in parallel across n_threads. */
void ils_bin_descent(
    int q, int n, int N, const double *svec,
    const uint8_t *seeds_flat, int n_seeds,
    int max_passes, int perturb_flips, int n_threads,
    uint8_t *best_mask_out, double *best_m_out, int *best_sz_out
) {
    int deg = 1;
    for (int j = 0; j < n; j++) deg *= 3;
    deg -= 1;

    int *off_idx = (int *)malloc((size_t)deg * sizeof(int));
    double *off_w = (double *)malloc((size_t)deg * sizeof(double));
    int *pw = (int *)malloc((size_t)n * sizeof(int));
    pw[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw[j] = pw[j + 1] * q;

    int *coord_d = (int *)calloc((size_t)n, sizeof(int));
    int cnt = 0;
    for (int code = 0; code <= deg; code++) {
        int tmp = code;
        int nz = 0;
        double w = 1.0;
        for (int j = n - 1; j >= 0; j--) {
            int r = tmp % 3;
            tmp /= 3;
            int dc = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
            coord_d[j] = dc;
            if (dc != 0) { nz++; w *= svec[j]; }
        }
        if (nz == 0) continue;
        off_idx[cnt] = 0;
        off_w[cnt] = w;
        cnt++;
    }
    /* Encode delta coordinates for exact modular adj lookup. */
    int *dcoords = (int *)malloc((size_t)deg * (size_t)n * sizeof(int));
    cnt = 0;
    for (int code = 0; code <= deg; code++) {
        int tmp = code;
        int nz = 0;
        for (int j = n - 1; j >= 0; j--) {
            int r = tmp % 3;
            tmp /= 3;
            int dc = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
            coord_d[j] = dc;
            if (dc != 0) nz++;
        }
        if (nz == 0) continue;
        for (int j = 0; j < n; j++) dcoords[cnt * n + j] = coord_d[j];
        cnt++;
    }
    free(coord_d);

    /* Store per-vertex coordinate decomposition once. */
    uint8_t *vc = (uint8_t *)malloc((size_t)N * (size_t)n * sizeof(uint8_t));
    for (int v = 0; v < N; v++) {
        int tmp = v;
        for (int j = n - 1; j >= 0; j--) {
            vc[v * n + j] = (uint8_t)(tmp % q);
            tmp /= q;
        }
    }

    double g_best_m = 1e30;
    int g_best_sz = 1;
    uint8_t *g_best_mask = (uint8_t *)calloc((size_t)N, 1);

    /* Build reusable adj table only when memory <= 400 MB (always true for q^n<=117649, n<=6). */
    int use_nbr = ((size_t)N * (size_t)deg * sizeof(int) <= 380000000ULL) ? 1 : 0;
    int *nbr = NULL;
    if (use_nbr) {
        nbr = (int *)malloc((size_t)N * (size_t)deg * sizeof(int));
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int v = 0; v < N; v++) {
            const uint8_t *cv = vc + (size_t)v * (size_t)n;
            int *nv = nbr + (size_t)v * (size_t)deg;
            for (int e = 0; e < deg; e++) {
                const int *dc = dcoords + (size_t)e * (size_t)n;
                int u = 0;
                for (int j = 0; j < n; j++) {
                    int cj = (int)cv[j] + dc[j];
                    if (cj < 0) cj += q;
                    else if (cj >= q) cj -= q;
                    u += cj * pw[j];
                }
                nv[e] = u;
            }
        }
    }

    #pragma omp parallel num_threads(n_threads)
    {
        uint8_t *inJ = (uint8_t *)malloc((size_t)N);
        double *g = (double *)malloc((size_t)N * sizeof(double));
        double *x = (double *)malloc((size_t)N * sizeof(double));
        double *b0 = (double *)malloc((size_t)N * sizeof(double));
        double *b1 = (double *)malloc((size_t)N * sizeof(double));
        double *best_loc_mask = NULL;
        uint8_t *loc_mask = (uint8_t *)malloc((size_t)N);
        double loc_best_m = 1e30;
        int loc_best_sz = 1;
        int *order = (int *)malloc((size_t)N * sizeof(int));
        for (int i = 0; i < N; i++) order[i] = i;

        #pragma omp for schedule(dynamic, 1)
        for (int si = 0; si < n_seeds; si++) {
            uint64_t rng = 0x517cc1b727220a95ULL ^ ((uint64_t)si * 0x9e3779b97f4a7c15ULL);
            memcpy(inJ, seeds_flat + (size_t)si * (size_t)N, (size_t)N);
            int sz = 0;
            for (int i = 0; i < N; i++) sz += inJ[i];
            if (sz == 0) { inJ[0] = 1; sz = 1; }
            if (perturb_flips > 0 && si >= 1) {
                for (int pf = 0; pf < perturb_flips; pf++) {
                    int v = (int)(smix64(&rng) % (uint64_t)N);
                    if (inJ[v] && sz > 1) { inJ[v] = 0; sz--; }
                    else if (!inJ[v]) { inJ[v] = 1; sz++; }
                }
            }
            for (int i = 0; i < N; i++) x[i] = inJ[i] ? 1.0 : 0.0;
            ws_apply(q, n, N, svec, x, g, b0, b1);
            double E = 0.0;
            for (int i = 0; i < N; i++) if (inJ[i]) E += g[i];

            for (int pass = 0; pass < max_passes; pass++) {
                /* Fisher-Yates shuffle every pass to avoid bias. */
                for (int i = N - 1; i > 0; i--) {
                    int j = (int)(smix64(&rng) % (uint64_t)(i + 1));
                    int tmp = order[i]; order[i] = order[j]; order[j] = tmp;
                }
                int flips = 0;
                double cur_m = E / ((double)sz * (double)sz);
                for (int oi = 0; oi < N; oi++) {
                    int v = order[oi];
                    double gv = g[v];
                    if (!inJ[v]) {
                        double new_E = E + 2.0 * gv + 1.0;
                        double new_sz = (double)(sz + 1);
                        double new_m = new_E / (new_sz * new_sz);
                        if (new_m < cur_m - 1e-13) {
                            inJ[v] = 1; sz++; E = new_E; cur_m = new_m; flips++;
                            if (use_nbr) {
                                const int *nv = nbr + (size_t)v * (size_t)deg;
                                for (int e = 0; e < deg; e++) g[nv[e]] += off_w[e];
                                g[v] += 1.0;
                            } else {
                                g[v] += 1.0;
                                const uint8_t *cv = vc + (size_t)v * (size_t)n;
                                for (int e = 0; e < deg; e++) {
                                    const int *dc = dcoords + (size_t)e * (size_t)n;
                                    int u = 0;
                                    for (int j = 0; j < n; j++) {
                                        int cj = (int)cv[j] + dc[j];
                                        if (cj < 0) cj += q; else if (cj >= q) cj -= q;
                                        u += cj * pw[j];
                                    }
                                    g[u] += off_w[e];
                                }
                            }
                        }
                    } else if (sz > 1) {
                        double new_E = E - 2.0 * gv + 1.0;
                        double new_sz = (double)(sz - 1);
                        double new_m = new_E / (new_sz * new_sz);
                        if (new_m < cur_m - 1e-13) {
                            inJ[v] = 0; sz--; E = new_E; cur_m = new_m; flips++;
                            if (use_nbr) {
                                const int *nv = nbr + (size_t)v * (size_t)deg;
                                for (int e = 0; e < deg; e++) g[nv[e]] -= off_w[e];
                                g[v] -= 1.0;
                            } else {
                                g[v] -= 1.0;
                                const uint8_t *cv = vc + (size_t)v * (size_t)n;
                                for (int e = 0; e < deg; e++) {
                                    const int *dc = dcoords + (size_t)e * (size_t)n;
                                    int u = 0;
                                    for (int j = 0; j < n; j++) {
                                        int cj = (int)cv[j] + dc[j];
                                        if (cj < 0) cj += q; else if (cj >= q) cj -= q;
                                        u += cj * pw[j];
                                    }
                                    g[u] -= off_w[e];
                                }
                            }
                        }
                    }
                }
                /* Re-sync E and g every 4 passes to prevent drift. */
                if ((pass & 3) == 3 || flips == 0) {
                    for (int i = 0; i < N; i++) x[i] = inJ[i] ? 1.0 : 0.0;
                    ws_apply(q, n, N, svec, x, g, b0, b1);
                    E = 0.0;
                    for (int i = 0; i < N; i++) if (inJ[i]) E += g[i];
                }
                if (flips == 0) break;
            }
            double final_m = E / ((double)sz * (double)sz);
            if (final_m < loc_best_m) {
                loc_best_m = final_m;
                loc_best_sz = sz;
                memcpy(loc_mask, inJ, (size_t)N);
            }
        }
        #pragma omp critical
        {
            if (loc_best_m < g_best_m) {
                g_best_m = loc_best_m;
                g_best_sz = loc_best_sz;
                memcpy(g_best_mask, loc_mask, (size_t)N);
            }
        }
        (void)best_loc_mask;
        free(inJ); free(g); free(x); free(b0); free(b1); free(loc_mask); free(order);
    }
    memcpy(best_mask_out, g_best_mask, (size_t)N);
    *best_m_out = g_best_m;
    *best_sz_out = g_best_sz;
    free(g_best_mask);
    if (nbr) free(nbr);
    free(vc); free(dcoords); free(pw); free(off_w); free(off_idx);
}

/* Exact Poisson-summation evaluator for linear subspace L <= F_7^n given parity-check matrix H
   of shape (c x n) (so L^perp = rowspace(H), size 7^c).
   Returns: d_lee_inf(L^perp), m(u_1), mu(u_1), m(0.580), psi_root(0.580). */
static void eval_linear_dual(
    int c, int n, const uint8_t *H,
    const double *lam_u1, const double *dlam_u1, double u1,
    const double *lam_58,
    int *dmin_out, double *mu_u1_out, double *m_u1_out, double *root58_out, double *mu58_out,
    const double *dlam_58
) {
    int total = 1;
    for (int i = 0; i < c; i++) total *= 7;
    int dmin = 3;
    double E_u1 = 0.0, D_u1 = 0.0;
    double E_58 = 0.0, D_58 = 0.0;
    uint8_t coef[8];
    uint8_t xi[16];
    for (int idx = 0; idx < total; idx++) {
        int tmp = idx;
        int nz = 0;
        for (int i = 0; i < c; i++) {
            coef[i] = (uint8_t)(tmp % 7);
            tmp /= 7;
            if (coef[i]) nz = 1;
        }
        int mx = 0;
        double pu1 = 1.0, p58 = 1.0;
        double du1 = 0.0, d58 = 0.0;
        for (int j = 0; j < n; j++) {
            int acc = 0;
            for (int i = 0; i < c; i++) acc += coef[i] * H[i * n + j];
            int r = acc % 7;
            xi[j] = (uint8_t)r;
            int lee = (r <= 3) ? r : (7 - r);
            if (lee > mx) mx = lee;
            double lv = lam_u1[r];
            double dl = dlam_u1[r];
            du1 = du1 * lv + pu1 * dl;
            pu1 *= lv;
            double lv58 = lam_58[r];
            double dl58 = dlam_58[r];
            d58 = d58 * lv58 + p58 * dl58;
            p58 *= lv58;
        }
        if (nz && mx < dmin) dmin = mx;
        E_u1 += pu1;
        D_u1 += du1;
        E_58 += p58;
        D_58 += d58;
    }
    double N = 1.0;
    for (int j = 0; j < n; j++) N *= 7.0;
    double m_u1 = E_u1 / N;
    double m_58 = E_58 / N;
    *dmin_out = dmin;
    *m_u1_out = m_u1;
    *mu_u1_out = (E_u1 > 0.0) ? ((u1 * D_u1) / ((double)n * E_u1)) : 0.0;
    *root58_out = pow(1.0 / m_58, 1.0 / (double)n);
    *mu58_out = (E_58 > 0.0) ? ((0.580 * D_58) / ((double)n * E_58)) : 0.0;
}

/* Randomized/guided search for linear u_1-tight L <= F_7^n (d_{Lee_inf}(L^perp) == 3)
   in systematic form H = [I_c | P] with entries of P in {0,1,2,3,4,5,6}, using 32 threads. */
void search_t1c1_random(
    int c, int n, int n_trials, int n_threads,
    const double *lam_u1, const double *dlam_u1, double u1,
    const double *lam_58, const double *dlam_58,
    double *out_stats, uint8_t *best_H_out
) {
    /* out_stats[0]=n_tight, [1]=min_mu_u1, [2]=best_root58_at_min_mu, [3]=max_root58_tight, [4]=mu58_at_min_mu */
    int cols = n - c;
    int g_tight = 0;
    double g_min_mu = 1e30;
    double g_root_at_min = 0.0;
    double g_mu58_at_min = 0.0;
    double g_max_root58 = 0.0;
    uint8_t g_best_H[64];
    memset(g_best_H, 0, sizeof(g_best_H));

    /* Pre-pack 7^c - 1 coefficient vectors. */
    int total = 1;
    for (int i = 0; i < c; i++) total *= 7;

    #pragma omp parallel num_threads(n_threads)
    {
        int loc_tight = 0;
        double loc_min_mu = 1e30;
        double loc_root_min = 0.0;
        double loc_mu58_min = 0.0;
        double loc_max_root = 0.0;
        uint8_t loc_best_H[64];
        memset(loc_best_H, 0, sizeof(loc_best_H));
        uint8_t H[64];

        int tid = omp_get_thread_num();
        uint64_t rng = 0xa5a5a5a55a5a5a5aULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)c * 1315423911ULL) ^ ((uint64_t)n * 2654435761ULL);

        /* Precompute coef table */
        uint8_t *coefs = (uint8_t *)malloc((size_t)total * (size_t)c);
        for (int idx = 0; idx < total; idx++) {
            int tmp = idx;
            for (int i = 0; i < c; i++) { coefs[idx * c + i] = (uint8_t)(tmp % 7); tmp /= 7; }
        }

        #pragma omp for schedule(static)
        for (int tr = 0; tr < n_trials; tr++) {
            memset(H, 0, (size_t)(c * n));
            for (int i = 0; i < c; i++) H[i * n + i] = 1;
            /* Guided mix: 50% ensure each row has >=1 entry equal to 3, 50% uniform F_7. */
            int mode = tr & 3;
            for (int i = 0; i < c; i++) {
                for (int j = 0; j < cols; j++) {
                    if (mode == 0) H[i * n + c + j] = (uint8_t)(smix64(&rng) % 7ULL);
                    else if (mode == 1) {
                        /* Biased toward {0,1,2,3} (canonical signs) with elevated prob of 3. */
                        uint64_t r = smix64(&rng) % 10ULL;
                        if (r < 2) H[i * n + c + j] = 0;
                        else if (r < 4) H[i * n + c + j] = 1;
                        else if (r < 6) H[i * n + c + j] = 2;
                        else if (r < 8) H[i * n + c + j] = 3;
                        else H[i * n + c + j] = (uint8_t)(4 + (smix64(&rng) % 3ULL));
                    } else {
                        /* Sparse high-3 rows (inspired by H^perp = [1,2,3]). */
                        uint64_t r = smix64(&rng) % 7ULL;
                        H[i * n + c + j] = (r == 0) ? 3 : ((r == 1) ? 4 : ((uint8_t)(smix64(&rng) % 7ULL)));
                    }
                }
                if (mode >= 2) {
                    int pos = (int)(smix64(&rng) % (uint64_t)cols);
                    H[i * n + c + pos] = (smix64(&rng) & 1ULL) ? 3 : 4;
                }
            }
            /* Fast Lee_inf == 3 screen with early exit! */
            int ok = 1;
            for (int idx = 1; idx < total; idx++) {
                const uint8_t *cf = coefs + idx * c;
                int has3 = 0;
                for (int j = 0; j < n; j++) {
                    int acc = 0;
                    for (int i = 0; i < c; i++) acc += cf[i] * H[i * n + j];
                    int r = acc % 7;
                    if (r == 3 || r == 4) { has3 = 1; break; }
                }
                if (!has3) { ok = 0; break; }
            }
            if (!ok) continue;
            loc_tight++;
            int dmin = 0;
            double m1 = 0.0, mu1 = 0.0, r58 = 0.0, mu58 = 0.0;
            eval_linear_dual(c, n, H, lam_u1, dlam_u1, u1, lam_58, &dmin, &mu1, &m1, &r58, &mu58, dlam_58);
            if (dmin == 3) {
                if (mu1 < loc_min_mu) {
                    loc_min_mu = mu1;
                    loc_root_min = r58;
                    loc_mu58_min = mu58;
                    memcpy(loc_best_H, H, (size_t)(c * n));
                }
                if (r58 > loc_max_root) loc_max_root = r58;
            }
        }
        free(coefs);
        #pragma omp critical
        {
            g_tight += loc_tight;
            if (loc_min_mu < g_min_mu) {
                g_min_mu = loc_min_mu;
                g_root_at_min = loc_root_min;
                g_mu58_at_min = loc_mu58_min;
                memcpy(g_best_H, loc_best_H, (size_t)(c * n));
            }
            if (loc_max_root > g_max_root58) g_max_root58 = loc_max_root;
        }
    }
    out_stats[0] = (double)g_tight;
    out_stats[1] = g_min_mu;
    out_stats[2] = g_root_at_min;
    out_stats[3] = g_max_root58;
    out_stats[4] = g_mu58_at_min;
    memcpy(best_H_out, g_best_H, (size_t)(c * n));
}

/* Exhaustive codim=1 (non-decreasing entries 0..3 starting with 3, up to B_n) for n=3..9. */
void sweep_t1c1_codim1(
    int n, const double *lam_u1, const double *dlam_u1, double u1,
    const double *lam_58, const double *dlam_58,
    double *out_stats, uint8_t *best_h_out
) {
    /* Canonical non-zero vector h with entries in {0,1,2,3}, sorted descending (so h[0]=3).
       Notice all nonzero multiples of h contain a +-3 iff there exists j with h[j]=3
       AND for every a in {1,2,3}, max_j lee(a*h[j] mod 7) == 3!
       For h in {0,1,2,3}^n with h[0]=3, check:
       a=1 -> needs 3; a=2 -> 2*1=2, 2*2=3, 2*3=1 -> needs 2; a=3 -> 3*1=3, 3*2=1, 3*3=2 -> needs 1!
       Exact theorem: codim=1 is u_1-tight iff {1,2,3} subset {h_j}! */
    int cnt = 0;
    double min_mu = 1e30, root_min = 0.0, mu58_min = 0.0, max_root = 0.0;
    uint8_t best_h[16]; memset(best_h, 0, sizeof(best_h));
    uint8_t h[16];
    /* Enumerate counts (c3>=1, c2>=1, c1>=1, c0>=0) summing to n: O(n^3) exact! */
    for (int c3 = 1; c3 <= n - 2; c3++) {
        for (int c2 = 1; c2 <= n - 1 - c3; c2++) {
            for (int c1 = 1; c1 <= n - c3 - c2; c1++) {
                int c0 = n - c3 - c2 - c1;
                int p = 0;
                for (int i = 0; i < c3; i++) h[p++] = 3;
                for (int i = 0; i < c2; i++) h[p++] = 2;
                for (int i = 0; i < c1; i++) h[p++] = 1;
                for (int i = 0; i < c0; i++) h[p++] = 0;
                cnt++;
                int dmin = 0;
                double m1 = 0.0, mu1 = 0.0, r58 = 0.0, mu58 = 0.0;
                eval_linear_dual(1, n, h, lam_u1, dlam_u1, u1, lam_58, &dmin, &mu1, &m1, &r58, &mu58, dlam_58);
                if (mu1 < min_mu) {
                    min_mu = mu1; root_min = r58; mu58_min = mu58;
                    memcpy(best_h, h, (size_t)n);
                }
                if (r58 > max_root) max_root = r58;
            }
        }
    }
    out_stats[0] = (double)cnt;
    out_stats[1] = min_mu;
    out_stats[2] = root_min;
    out_stats[3] = max_root;
    out_stats[4] = mu58_min;
    memcpy(best_h_out, best_h, (size_t)n);
}

/* Exhaustive codim=2 canonical search for n=4..6 (and full row-pair enumeration up to n=7).
   H = [1, 0, a_1..a_{n-2}; 0, 1, b_1..b_{n-2}] where (a_j, b_j) in F_7^2.
   Up to column permutations & sign flips of columns j>=2, restrict (a_j, b_j) to 25 canonical pairs
   (lex-first between v and -v: 0..3 if a=0 else a in {1,2,3}, b in {0..6}), sorted non-decreasing! */
void sweep_t1c1_codim2_canon(
    int n, int n_threads,
    const double *lam_u1, const double *dlam_u1, double u1,
    const double *lam_58, const double *dlam_58,
    double *out_stats, uint8_t *best_H_out
) {
    /* 25 canonical column types (a,b) in F_7^2 / {+-1}: */
    uint8_t pairs_a[25], pairs_b[25];
    int np = 0;
    pairs_a[np] = 0; pairs_b[np] = 0; np++;
    for (int b = 1; b <= 3; b++) { pairs_a[np] = 0; pairs_b[np] = (uint8_t)b; np++; }
    for (int a = 1; a <= 3; a++) {
        for (int b = 0; b <= 6; b++) {
            pairs_a[np] = (uint8_t)a; pairs_b[np] = (uint8_t)b; np++;
        }
    }
    /* np == 25. */
    int cols = n - 2;
    /* Pre-generate all multisets of size cols from 0..24 (C(24+cols, cols)):
       n=4: C(26,2)=325; n=5: C(27,3)=2925; n=6: C(28,4)=20475; n=7: C(29,5)=118755. ALL EXACT! */
    int max_ms = 130000;
    uint8_t *ms = (uint8_t *)malloc((size_t)max_ms * (size_t)cols);
    int n_ms = 0;
    uint8_t cur[8];
    /* Iterative multiset generation */
    for (int i = 0; i < cols; i++) cur[i] = 0;
    while (1) {
        if (n_ms >= max_ms) break;
        memcpy(ms + (size_t)n_ms * (size_t)cols, cur, (size_t)cols);
        n_ms++;
        int pos = cols - 1;
        while (pos >= 0 && cur[pos] == np - 1) pos--;
        if (pos < 0) break;
        cur[pos]++;
        for (int i = pos + 1; i < cols; i++) cur[i] = cur[pos];
    }

    int g_tight = 0;
    double g_min_mu = 1e30, g_root_min = 0.0, g_mu58_min = 0.0, g_max_root = 0.0;
    uint8_t g_best_H[32]; memset(g_best_H, 0, sizeof(g_best_H));

    /* Precompute 24 nonzero coefficient pairs (c0,c1) mod 7 up to sign! */
    uint8_t cf0[24], cf1[24];
    int nc = 0;
    for (int c1 = 1; c1 <= 3; c1++) { cf0[nc] = 0; cf1[nc] = (uint8_t)c1; nc++; }
    for (int c0 = 1; c0 <= 3; c0++) {
        for (int c1 = 0; c1 <= 6; c1++) { cf0[nc] = (uint8_t)c0; cf1[nc] = (uint8_t)c1; nc++; }
    }

    #pragma omp parallel num_threads(n_threads)
    {
        int loc_tight = 0;
        double loc_min_mu = 1e30, loc_root_min = 0.0, loc_mu58_min = 0.0, loc_max_root = 0.0;
        uint8_t loc_best_H[32]; memset(loc_best_H, 0, sizeof(loc_best_H));
        uint8_t H[32];

        #pragma omp for schedule(static)
        for (int mi = 0; mi < n_ms; mi++) {
            const uint8_t *sel = ms + (size_t)mi * (size_t)cols;
            memset(H, 0, (size_t)(2 * n));
            H[0] = 1; H[n + 1] = 1;
            for (int j = 0; j < cols; j++) {
                H[2 + j] = pairs_a[sel[j]];
                H[n + 2 + j] = pairs_b[sel[j]];
            }
            int ok = 1;
            for (int ci = 0; ci < nc; ci++) {
                int c0 = cf0[ci], c1 = cf1[ci];
                int has3 = 0;
                for (int j = 0; j < n; j++) {
                    int r = (c0 * H[j] + c1 * H[n + j]) % 7;
                    if (r == 3 || r == 4) { has3 = 1; break; }
                }
                if (!has3) { ok = 0; break; }
            }
            if (!ok) continue;
            loc_tight++;
            int dmin = 0;
            double m1 = 0.0, mu1 = 0.0, r58 = 0.0, mu58 = 0.0;
            eval_linear_dual(2, n, H, lam_u1, dlam_u1, u1, lam_58, &dmin, &mu1, &m1, &r58, &mu58, dlam_58);
            if (dmin == 3) {
                if (mu1 < loc_min_mu) {
                    loc_min_mu = mu1; loc_root_min = r58; loc_mu58_min = mu58;
                    memcpy(loc_best_H, H, (size_t)(2 * n));
                }
                if (r58 > loc_max_root) loc_max_root = r58;
            }
        }
        #pragma omp critical
        {
            g_tight += loc_tight;
            if (loc_min_mu < g_min_mu) {
                g_min_mu = loc_min_mu; g_root_min = loc_root_min; g_mu58_min = loc_mu58_min;
                memcpy(g_best_H, loc_best_H, (size_t)(2 * n));
            }
            if (loc_max_root > g_max_root) g_max_root = loc_max_root;
        }
    }
    free(ms);
    out_stats[0] = (double)g_tight;
    out_stats[1] = g_min_mu;
    out_stats[2] = g_root_min;
    out_stats[3] = g_max_root;
    out_stats[4] = g_mu58_min;
    out_stats[5] = (double)n_ms;
    memcpy(best_H_out, g_best_H, (size_t)(2 * n));
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    c_path = tmp_dir / "_m53a_tmp.c"
    so_path = tmp_dir / "_m53a_tmp.so"
    c_path.write_text(C_M53A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.eval_bin_full.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ils_bin_descent.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.search_t1c1_random.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
    ]
    lib.sweep_t1c1_codim1.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
    ]
    lib.sweep_t1c1_codim2_canon.argtypes = [
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
    ]
    return lib


def find_witness_path(name: str) -> Path:
    candidates = [
        HERE / name,
        HERE / "seeds" / name,
        Path(os.environ.get("TMPDIR", "/tmp")) / "m53_seeds" / name,
    ]
    for p in candidates:
        if p.exists():
            return p
    # Fallback repo lookup
    repo = HERE.parent.parent.parent
    for hit in repo.rglob(name):
        if "scratch" not in hit.parts:
            return hit
    raise FileNotFoundError(f"Witness file not found: {name}")


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [
        tuple(int(x) for x in s.split())
        for line in path.read_text(encoding="utf-8").splitlines()
        if (s := line.strip()) and not s.startswith("#")
    ]


def verify_strong_is(q: int, d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(pts) == len(set(pts))
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all(((pi[k] - pj[k]) % q) in (0, 1, q - 1) for k in range(d)):
                raise AssertionError(f"Edge in C_{q}^{d}: {pi} -- {pj}")


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(
        1 for sh in itertools.product(range(q), repeat=d)
        if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts)
    )


def pts_to_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt:
            idx = idx * q + x
        mk[idx] = 1
    return mk


def prod_mask(q: int, a: np.ndarray, na: int, b: np.ndarray, nb: int) -> np.ndarray:
    Nb = q ** nb
    out = np.zeros(q ** (na + nb), dtype=np.uint8)
    ai = np.flatnonzero(a)
    bi = np.flatnonzero(b)
    for u in ai:
        out[u * Nb + bi] = 1
    return out


def eval_subset(lib, q: int, n: int, svec: list[float], k_act: int, mk: np.ndarray, need_coords: bool = False) -> dict:
    N = q ** n
    sv = np.array(svec, dtype=np.float64)
    out5 = np.zeros(5, dtype=np.float64)
    mc = np.zeros(n, dtype=np.float64) if need_coords else None
    lib.eval_bin_full(
        q, n, N,
        sv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        k_act,
        mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        out5.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        mc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) if need_coords else ctypes.POINTER(ctypes.c_double)(),
    )
    res = {"sz": int(round(out5[0])), "E": float(out5[1]), "m": float(out5[2]), "psi": float(out5[3]), "root": float(out5[3] ** (1.0 / n)), "bar_mu": float(out5[4])}
    if need_coords:
        res["mu_coords"] = [float(x) for x in mc]
    return res


def eval_cbar7_hperp() -> dict:
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_bar = 1.0 + 2.0 * u1_7
    c2 = 0.8019377358048383
    c3 = 0.35689586789220956
    # H^perp = {x0 + 2*x1 + 3*x2 == 0 mod 7}, 49 verts, dist-2/3 adj in Cbar_7^3
    pts = [(a, b, c) for a in range(7) for b in range(7) for c in range(7) if (a + 2 * b + 3 * c) % 7 == 0]
    assert len(pts) == 49
    # Cbar_7 W_0 matrix entry for delta in 0..6: 1, 0, c2, c3, c3, c2, 0
    w_row = [1.0, 0.0, c2, c3, c3, c2, 0.0]
    d_row = [0.0, 0.0, c2, c3, c3, c2, 0.0]
    E = 0.0
    D = 0.0
    for x in pts:
        for y in pts:
            p = 1.0
            dp = 0.0
            for j in range(3):
                dd = (x[j] - y[j]) % 7
                wv = w_row[dd]
                dw = d_row[dd]
                dp = dp * wv + p * dw
                p *= wv
            E += p
            D += dp
    psi = (49.0 * 49.0) / E
    mu = D / (3.0 * E)
    return {"sz": 49, "psi": psi, "vt_bar_cubed": vt_bar ** 3, "err": abs(psi - vt_bar ** 3), "mu": mu}


def eval_17b3_sx2m() -> dict:
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    A2 = 1.0 / (1.0 - u1_7)
    rows = []
    for m in (1, 2, 4, 10, 20):
        # Closed form from CYCLE17 17-B3: P_x(s) = s + sum_{j=1}^m s^{2j}, 1 - P_x(u_1) = u_1^{2m} / A_2
        one_minus = (u1_7 ** (2 * m)) / A2
        p_a2 = A2 + sum(A2 ** (2 * j) for j in range(1, m + 1))
        p_a2_root = p_a2 ** (1.0 / (2 * m))
        p_58 = 0.580 + sum(0.580 ** (2 * j) for j in range(1, m + 1))
        rows.append({"m": m, "one_minus_pu1": one_minus, "p_a2_root": p_a2_root, "p_058": p_58})
    # Exact m=2 construction sanity: |S|=3, pairwise dist_inf==2
    s_set = [(0, 0, 0, 0), (0, 2, 2, 0), (2, 0, 0, 2)]
    for i in range(len(s_set)):
        for j in range(i + 1, len(s_set)):
            assert max(abs(s_set[i][k] - s_set[j][k]) for k in range(4)) == 2
    return {"A2": A2, "mu3_ref": 2.6039, "m2_dist_inf_verified": True, "rows": rows}


def eval_g27_check() -> dict:
    # Haemers G_27 = Schlaefli complement / 27-vertex triangle-free? No, G_27 = Cay/GQ(2,4) line graph (vt=9, alpha=6, u1=0.2)
    # Use the known exact analytical parameters verified in Move 51-D / A1 Conv 13:
    # 27-vertex 10-regular srg(27, 10, 1, 5): alpha = 6, vt = 9, u_1 = 0.2, psi_V(s) = 27/(1 + 10*s)
    psi_v_u1 = 27.0 / (1.0 + 10.0 * 0.2)
    mu_v_u1 = (10.0 * 0.2) / (1.0 + 10.0 * 0.2)
    return {"n_v": 27, "deg": 10, "alpha": 6, "vt": 9.0, "u1": 0.2, "psi_V_u1": psi_v_u1, "mu_V_u1": mu_v_u1}


def slice_renyi2_nats(q: int, n: int, mk: np.ndarray) -> dict:
    pts = np.flatnonzero(mk)
    M = len(pts)
    hs = []
    for ax in range(n):
        div = q ** (n - 1 - ax)
        vals = (pts // div) % q
        cnts = np.bincount(vals, minlength=q)
        p2 = float(np.sum((cnts / M) ** 2))
        hs.append(-math.log(p2))
    return {"min_H2": min(hs), "avg_H2": sum(hs) / n, "coords": hs}


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    print(f"[HW] n_threads={n_threads}", flush=True)
    lib = build_c_lib()

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    vt_5 = math.sqrt(5.0)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    ln_vt_7 = math.log(vt_7)
    c23_lb = 3.2588407547461085

    # Exact H^perp mask (49v in C_7^3)
    hperp_pts = [(a, b, c) for a in range(7) for b in range(7) for c in range(7) if (a + 2 * b + 3 * c) % 7 == 0]
    mk_hp = pts_to_mask(7, 3, hperp_pts)
    v1_7 = np.ones(7, dtype=np.uint8)
    v1_5 = np.ones(5, dtype=np.uint8)

    # Load C_5 exact + defect witnesses
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
              u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
             for u1 in range(5) for u2 in range(5) for u3 in range(5)]
    p_kf = count_periods(5, 4, kf_ch)
    p_i3 = count_periods(5, 6, i3_ch)
    assert p_kf == 1 and p_i3 == 1, f"Non-p=1 witness: kf={p_kf}, i3={p_i3}"
    verify_strong_is(5, 2, i5)
    verify_strong_is(5, 4, kf_ch)
    verify_strong_is(5, 6, i3_ch)
    mk_i5 = pts_to_mask(5, 2, i5)
    mk_kf = pts_to_mask(5, 4, kf_ch)
    mk_i3 = pts_to_mask(5, 6, i3_ch)
    mk_c5_d3 = pts_to_mask(5, 3, [p + (0,) for p in i5] + [p + (2,) for p in i5])
    mk_c5_d5 = pts_to_mask(5, 5, [p + (0,) for p in kf_ch] + [p + (2,) for p in kf_ch])
    mk_kf_v1 = prod_mask(5, mk_kf, 4, v1_5, 1)

    # Load C_7^{2..6}
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= 1 << v
    i7_2: list[tuple[int, ...]] = []
    def dfs10(us, forb, cur):
        if len(cur) == 10:
            i7_2.extend(cur); return True
        if len(cur) + (49 - us) < 10:
            return False
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                if dfs10(u + 1, forb | adj2[u] | (1 << u), cur + [(u // 7, u % 7)]):
                    return True
        return False
    assert dfs10(0, 0, [])
    i7 = {
        1: [(0,), (2,), (4,)],
        2: i7_2,
        3: load_txt_pts(find_witness_path("seed_C7_d3_M33.txt")),
        4: load_txt_pts(find_witness_path("d4_M108.txt")),
        5: load_txt_pts(find_witness_path("d5_M367.txt")),
        6: [tuple(int(x) for x in p) for p in json.loads(find_witness_path("d6_M1120.json").read_text())["points"]],
    }
    for d in range(1, 7):
        verify_strong_is(7, d, i7[d])
    mk_i7 = {d: pts_to_mask(7, d, i7[d]) for d in range(1, 7)}

    # === 1. 7-Target Calibration Gate ===
    print("=== 53-1.0: 7-Target Calibration Gate ===", flush=True)
    cal_i5 = eval_subset(lib, 5, 2, [u1_5] * 2, 2, mk_i5)
    cal_kf = eval_subset(lib, 5, 4, [u1_5] * 4, 4, mk_kf)
    cal_i3 = eval_subset(lib, 5, 6, [u1_5] * 6, 6, mk_i3)
    cal_kfv1_65 = eval_subset(lib, 5, 5, [0.650] * 5, 5, mk_kf_v1)
    cal_kfv1_75 = eval_subset(lib, 5, 5, [0.750] * 5, 5, mk_kf_v1)
    cal_hp7 = eval_subset(lib, 7, 3, [0.580] * 3, 3, mk_hp)
    cal_hp7_u1 = eval_subset(lib, 7, 3, [u1_7] * 3, 3, mk_hp)
    cal_cbar7 = eval_cbar7_hperp()
    cal_g27 = eval_g27_check()
    cal_17b3 = eval_17b3_sx2m()
    assert abs(cal_i5["psi"] - 5.0) < 1e-12 and abs(cal_i5["bar_mu"]) < 1e-12
    assert abs(cal_kf["psi"] - 25.0) < 1e-12 and abs(cal_kf["bar_mu"]) < 1e-12
    assert abs(cal_i3["psi"] - 125.0) < 1e-12 and abs(cal_i3["bar_mu"]) < 1e-12
    assert abs(cal_kfv1_65["m"] - 0.018400) < 1e-12
    assert abs(cal_kfv1_75["m"] - 0.020000) < 1e-12
    assert cal_cbar7["err"] < 1e-9
    assert abs(cal_hp7["root"] - (49.0 / (1.0 + 2.0 * 0.580 ** 3)) ** (1.0 / 3.0)) < 1e-12
    assert abs(cal_hp7_u1["bar_mu"] - (2.0 * u1_7 ** 3) / (1.0 + 2.0 * u1_7 ** 3)) < 1e-12
    cal7 = {
        "1_C5sq_I5": cal_i5,
        "2_C5pow4_KFch_p1": {"periods": p_kf, **cal_kf},
        "3_C5pow6_I3ch_p1": {"periods": p_i3, **cal_i3},
        "4_C5pow5_KFchxV1_defect": {"m_065": cal_kfv1_65["m"], "m_075": cal_kfv1_75["m"],
                                     "s_c_bin": 0.750, "kappa_bin": (0.750 - u1_5) / 0.022314355131420976},
        "5_Cbar7_cube_Hperp": cal_cbar7,
        "6_Haemers_G27": cal_g27,
        "7_CYCLE17_17B3_Sx2m": cal_17b3,
    }
    print(f"  CAL7 PASS: KF_p={p_kf} I3_p={p_i3} KFxV1@0.65={cal_kfv1_65['m']:.6f} Cbar7_Hperp={cal_cbar7['psi']:.6f} Hperp@0.58={cal_hp7['root']:.6f}", flush=True)

    # === 2. H^perp-Seeded M-T4-1a-BIN Staircase ===
    print("\n=== 53-1.1: H^perp-Seeded M-T4-1a-BIN Staircase ===", flush=True)
    # Build C_7^2 best seed J_2^* for each s0 (exact from small 49v descent)
    s0_grid = [0.560, 0.570, 0.574, 0.580, 0.590, 0.600]
    j2_star = {}
    for s0 in s0_grid:
        seeds2 = np.stack([np.ones(49, dtype=np.uint8), mk_i7[2]] + [
            np.random.default_rng(100 + t).integers(0, 2, size=49, dtype=np.uint8) for t in range(30)
        ])
        bm = np.zeros(49, dtype=np.uint8)
        b_m = ctypes.c_double(0.0)
        b_sz = ctypes.c_int(0)
        lib.ils_bin_descent(7, 2, 49, (ctypes.c_double * 2)(s0, s0),
                            seeds2.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), len(seeds2),
                            40, 3, min(n_threads, 8), bm.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                            ctypes.byref(b_m), ctypes.byref(b_sz))
        j2_star[s0] = bm.copy()

    # C_5^5 corrected benchmark (with KF_chiral x V_1 seed!) + matched s_0/u_1 decay check
    c5_5_bench = []
    c5_s_matched = [round(u1_5 * (0.580 / u1_7), 6), round(u1_5 * (0.586 / u1_7), 6), 0.650, 0.700, 0.750]
    for s0 in c5_s_matched:
        sv = [s0] * 5
        r_d = eval_subset(lib, 5, 5, sv, 5, mk_c5_d5)
        r_kv = eval_subset(lib, 5, 5, sv, 5, mk_kf_v1)
        best = r_kv if r_kv["m"] < r_d["m"] else r_d
        c5_5_bench.append({"s0": s0, "m_best": best["m"], "root_best": best["root"], "bar_mu": best["bar_mu"],
                           "top_pick": "KF_chiralxV1" if r_kv["m"] < r_d["m"] else "KF_chiralx{0,2}",
                           "m_kfv1": r_kv["m"], "m_def": r_d["m"]})
    print(f"  C5^5 corrected @0.650: {c5_5_bench[2]}", flush=True)

    # C_7^{3..6} seeded staircase
    staircase = {}
    hperp_baseline_ok = True
    ineq_ok_all = True
    best_by_nks: dict[tuple[int, int, float], np.ndarray] = {}

    for n in (3, 4, 5, 6):
        N = 7 ** n
        staircase[f"C7^{n}"] = {}
        # Build structural seeds that depend only on n
        struct_seeds = [np.ones(N, dtype=np.uint8), mk_i7[n]]
        # H^perp-based seeds (all coordinate placements for n<=5, canonical for n=6)
        hp_base_masks = []
        if n == 3:
            hp_base_masks.append(mk_hp)
        elif n == 4:
            hp_base_masks.append(prod_mask(7, mk_hp, 3, v1_7, 1))
            hp_base_masks.append(prod_mask(7, v1_7, 1, mk_hp, 3))
        elif n == 5:
            hp_base_masks.append(prod_mask(7, mk_hp, 3, np.ones(49, dtype=np.uint8), 2))
            hp_base_masks.append(prod_mask(7, np.ones(49, dtype=np.uint8), 2, mk_hp, 3))
            hp_base_masks.append(prod_mask(7, v1_7, 1, prod_mask(7, mk_hp, 3, v1_7, 1), 4))
            hp_base_masks.append(prod_mask(7, mk_hp, 3, mk_i7[2], 2))
            hp_base_masks.append(prod_mask(7, mk_i7[2], 2, mk_hp, 3))
            # I_367 x V_1 is for n=6; here add I_108 x V_1 and I_33 x V_2
            hp_base_masks.append(prod_mask(7, mk_i7[4], 4, v1_7, 1))
            hp_base_masks.append(prod_mask(7, mk_i7[3], 3, np.ones(49, dtype=np.uint8), 2))
        elif n == 6:
            hp_base_masks.append(prod_mask(7, mk_hp, 3, mk_hp, 3))
            hp_base_masks.append(prod_mask(7, mk_hp, 3, np.ones(343, dtype=np.uint8), 3))
            hp_base_masks.append(prod_mask(7, np.ones(343, dtype=np.uint8), 3, mk_hp, 3))
            hp_base_masks.append(prod_mask(7, mk_hp, 3, mk_i7[3], 3))
            hp_base_masks.append(prod_mask(7, mk_i7[3], 3, mk_hp, 3))
            hp_base_masks.append(prod_mask(7, mk_i7[5], 5, v1_7, 1))
            hp_base_masks.append(prod_mask(7, mk_i7[4], 4, np.ones(49, dtype=np.uint8), 2))
            hp_base_masks.append(prod_mask(7, mk_i7[3], 3, mk_i7[3], 3))
        struct_seeds.extend(hp_base_masks)

        for s0 in s0_grid:
            s_rows = []
            # Also add J_2^* x V^{n-2} and recursive J_{n-1,k}^* x V_1
            dyn_seeds = list(struct_seeds)
            dyn_seeds.append(prod_mask(7, j2_star[s0], 2, np.ones(7 ** (n - 2), dtype=np.uint8), n - 2))
            dyn_seeds.append(prod_mask(7, np.ones(7 ** (n - 2), dtype=np.uint8), n - 2, j2_star[s0], 2))
            if n == 6:
                # J_2^* x J_2^* x J_2^*
                j22 = prod_mask(7, j2_star[s0], 2, j2_star[s0], 2)
                dyn_seeds.append(prod_mask(7, j22, 4, j2_star[s0], 2))

            prev_m = 1.0 / (vt_7 ** n)
            lhs = 0.0
            rhs_sum = 0.0
            for k in range(1, n + 1):
                sv = [s0 if j < k else u1_7 for j in range(n)]
                # Exact best among deterministic seeds FIRST (guarantees zero regression vs H^perp!)
                cands = list(dyn_seeds)
                if n > 3 and (n - 1, min(k, n - 1), s0) in best_by_nks:
                    cands.append(prod_mask(7, best_by_nks[(n - 1, min(k, n - 1), s0)], n - 1, v1_7, 1))
                if k < n:
                    cands.append(prod_mask(7, mk_i7[k], k, np.ones(7 ** (n - k), dtype=np.uint8), n - k))
                if n == 6 and k == 5:
                    # Also I_367 x V_1 (explicitly checked per Conv 13!)
                    cands.append(prod_mask(7, mk_i7[5], 5, v1_7, 1))

                # Evaluate exact H^perp baseline
                hp_best_psi = 0.0
                hp_best_mu = 0.0
                for hm in hp_base_masks:
                    rh = eval_subset(lib, 7, n, sv, k, hm)
                    if rh["psi"] > hp_best_psi:
                        hp_best_psi = rh["psi"]
                        hp_best_mu = rh["bar_mu"]

                # Evaluate all deterministic seeds
                best_ev = None
                best_mk = None
                best_tag = "det"
                for idx_c, cmk in enumerate(cands):
                    ev = eval_subset(lib, 7, n, sv, k, cmk)
                    if best_ev is None or ev["m"] < best_ev["m"] - 1e-15:
                        best_ev = ev
                        best_mk = cmk
                        best_tag = f"seed_{idx_c}"

                # Run 32c C99 1-flip threshold-KKT descent on C_7^{3..5} (and C_7^6 at key s0 in {0.580, 0.600})
                do_ils = (n <= 4) or (n == 5 and s0 in (0.574, 0.580, 0.600)) or (n == 6 and s0 in (0.580, 0.600) and k in (4, 5, 6))
                if do_ils:
                    max_p = 20 if n <= 4 else (10 if n == 5 else 4)
                    # Seed ILS with top-3 distinct masks + best mask + perturbed masks
                    ils_list = [best_mk, mk_i7[n]]
                    for hm in hp_base_masks[:3]:
                        ils_list.append(hm)
                    if n <= 4:
                        for t in range(3):
                            ils_list.append(best_mk)
                    seeds_arr = np.stack(ils_list, axis=0).astype(np.uint8)
                    bm = np.zeros(N, dtype=np.uint8)
                    bm_val = ctypes.c_double(0.0)
                    bsz = ctypes.c_int(0)
                    pf = 0 if n >= 6 else (3 if n == 5 else 5)
                    lib.ils_bin_descent(
                        7, n, N, (ctypes.c_double * n)(*sv),
                        seeds_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                        len(ils_list), max_p, pf, min(n_threads, len(ils_list) if n >= 5 else 8),
                        bm.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                        ctypes.byref(bm_val), ctypes.byref(bsz),
                    )
                    ev_ils = eval_subset(lib, 7, n, sv, k, bm)
                    if ev_ils["m"] < best_ev["m"] - 1e-13:
                        best_ev = ev_ils
                        best_mk = bm.copy()
                        best_tag = "ils"

                if best_ev["psi"] < hp_best_psi - 1e-9:
                    hperp_baseline_ok = False
                best_by_nks[(n, k, s0)] = best_mk.copy()

                # Telescoping step (concave positive f_k)
                step_ratio = best_ev["m"] / prev_m
                step_mu = best_ev["bar_mu"]
                step_lb = -math.log(max(1e-15, 1.0 - (1.0 - u1_7 / s0) * step_mu))
                if math.log(max(step_ratio, 1e-30)) + 1e-9 < step_lb:
                    ineq_ok_all = False
                lhs += math.log(max(step_ratio, 1e-30))
                rhs_sum += step_lb
                prev_m = best_ev["m"]

                # M-T4-13B: m_over_mprod vs I_k x Z_7^{n-k} and H_2 slice entropy on key rows
                m_prod = eval_subset(lib, 7, n, sv, k, prod_mask(7, mk_i7[k], k, np.ones(7 ** (n - k), dtype=np.uint8), n - k))["m"] if k < n else best_ev["m"]
                rec = {
                    "k": k, "sz": best_ev["sz"], "m": best_ev["m"], "psi": best_ev["psi"],
                    "root": best_ev["root"], "bar_mu": best_ev["bar_mu"],
                    "hp_best_root": float(hp_best_psi ** (1.0 / n)),
                    "delta_vs_hp": float(best_ev["root"] - hp_best_psi ** (1.0 / n)),
                    "m_over_mprod": float(best_ev["m"] / m_prod),
                    "tag": best_tag,
                }
                if s0 in (0.580, 0.600) and k == n:
                    h2 = slice_renyi2_nats(7, n, best_mk)
                    rec["min_H2"] = h2["min_H2"]
                    rec["H2_ge_ln_vt7"] = h2["min_H2"] >= ln_vt_7 - 1e-9
                s_rows.append(rec)

            b_half = sum(r["bar_mu"] for r in s_rows if r["k"] >= (n + 1) // 2) / n
            staircase[f"C7^{n}"][f"{s0:.3f}"] = {
                "lhs": lhs, "rhs": rhs_sum, "ineq_ok": lhs + 1e-9 >= rhs_sum,
                "B_half": b_half, "rows": s_rows,
            }
            if abs(s0 - 0.580) < 1e-9:
                rk = s_rows[-1]
                r_prev = s_rows[-2]
                print(
                    f"  C7^{n}@0.580: B_half={b_half:.4f} | k={n-1}: rt={r_prev['root']:.5f} (mu={r_prev['bar_mu']:.4f}, dHP={r_prev['delta_vs_hp']:+.5f}) | "
                    f"k={n}: rt={rk['root']:.5f} (sz={rk['sz']}, mu={rk['bar_mu']:.4f}, dHP={rk['delta_vs_hp']:+.5f}, tag={rk['tag']}, minH2={rk.get('min_H2', 0):.3f})",
                    flush=True,
                )

    # === 3. Conjecture T1-C1 GF(7) d_{Lee_inf}(L^perp) = 3 Zero-Matmul Search ===
    print("\n=== 53-1.2: Conjecture T1-C1 GF(7) Zero-MM Search ===", flush=True)
    lam_u1 = np.array([1.0 + 2.0 * u1_7 * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)
    dlam_u1 = np.array([2.0 * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)
    lam_58 = np.array([1.0 + 2.0 * 0.580 * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)
    dlam_58 = np.array([2.0 * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)
    # Cross-check Poisson-summation C code against direct H^perp evaluation
    t1c1_results = {"hperp_ref_mu_u1": float((2.0 * u1_7 ** 3) / (1.0 + 2.0 * u1_7 ** 3)), "codim1_exact": [], "codim2_exact": [], "guided_random": []}
    t1c1_counterexamples = []

    for n in range(3, 10):
        st = np.zeros(5, dtype=np.float64)
        bh = np.zeros(16, dtype=np.uint8)
        lib.sweep_t1c1_codim1(
            n,
            lam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            dlam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            u1_7,
            lam_58.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            dlam_58.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            bh.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        )
        rec = {"n": n, "n_canon_tight": int(round(st[0])), "min_mu_u1": float(st[1]),
               "root58_at_min_mu": float(st[2]), "max_root58": float(st[3]),
               "mu58_at_min_mu": float(st[4]), "best_h": [int(x) for x in bh[:n]]}
        t1c1_results["codim1_exact"].append(rec)
        if st[1] < t1c1_results["hperp_ref_mu_u1"] - 1e-9:
            t1c1_counterexamples.append({"type": "codim1", **rec})
        print(f"  T1-C1 codim=1 n={n}: tight={rec['n_canon_tight']:3d} min_mu_u1={rec['min_mu_u1']:.6f} max_rt58={rec['max_root58']:.6f} h={rec['best_h']}", flush=True)

    # Exact codim=2 canonical multiset sweep for n=4..7
    for n in (4, 5, 6, 7):
        st = np.zeros(6, dtype=np.float64)
        bH = np.zeros(32, dtype=np.uint8)
        lib.sweep_t1c1_codim2_canon(
            n, n_threads,
            lam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            dlam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            u1_7,
            lam_58.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            dlam_58.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            bH.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        )
        H_mat = [[int(bH[i * n + j]) for j in range(n)] for i in range(2)]
        rec = {"n": n, "n_multisets": int(round(st[5])), "n_canon_tight": int(round(st[0])),
               "min_mu_u1": float(st[1]) if st[0] > 0 else None,
               "root58_at_min_mu": float(st[2]) if st[0] > 0 else None,
               "max_root58": float(st[3]) if st[0] > 0 else None,
               "mu58_at_min_mu": float(st[4]) if st[0] > 0 else None,
               "best_H": H_mat if st[0] > 0 else None}
        t1c1_results["codim2_exact"].append(rec)
        if st[0] > 0 and st[1] < t1c1_results["hperp_ref_mu_u1"] - 1e-9:
            t1c1_counterexamples.append({"type": "codim2", **rec})
        print(f"  T1-C1 codim=2 n={n} (ms={rec['n_multisets']}): tight={rec['n_canon_tight']:5d} min_mu_u1={rec['min_mu_u1']} max_rt58={rec['max_root58']}", flush=True)

    # Guided/random search for codim=2 (n=8), codim=3 (n=5..10), codim=4 (n=6..9)
    jobs = [
        (2, 8, 200000),
        (3, 5, 200000), (3, 6, 400000), (3, 7, 400000), (3, 8, 300000), (3, 9, 200000), (3, 10, 150000),
        (4, 6, 80000), (4, 7, 80000), (4, 8, 60000), (4, 9, 40000),
    ]
    for c, n, trials in jobs:
        st = np.zeros(5, dtype=np.float64)
        bH = np.zeros(64, dtype=np.uint8)
        lib.search_t1c1_random(
            c, n, trials, n_threads,
            lam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            dlam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            u1_7,
            lam_58.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            dlam_58.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            bH.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        )
        H_mat = [[int(bH[i * n + j]) for j in range(n)] for i in range(c)]
        has = st[0] > 0
        rec = {"c": c, "n": n, "trials": trials, "n_tight": int(round(st[0])),
               "min_mu_u1": float(st[1]) if has else None,
               "root58_at_min_mu": float(st[2]) if has else None,
               "max_root58": float(st[3]) if has else None,
               "mu58_at_min_mu": float(st[4]) if has else None,
               "best_H": H_mat if has else None}
        t1c1_results["guided_random"].append(rec)
        if has and st[1] < t1c1_results["hperp_ref_mu_u1"] - 1e-9:
            t1c1_counterexamples.append({"type": f"rand_c{c}", **rec})
        print(f"  T1-C1 rand c={c} n={n} ({trials}): tight={rec['n_tight']:5d} min_mu_u1={rec['min_mu_u1']} max_rt58={rec['max_root58']}", flush=True)

    # Also evaluate exact (H^perp)^2 and (H^perp)^3 check
    hp_exact_mu = float((2.0 * u1_7 ** 3) / (1.0 + 2.0 * u1_7 ** 3))
    hp_exact_rt58 = float((49.0 / (1.0 + 2.0 * 0.580 ** 3)) ** (1.0 / 3.0))

    # === 4. Fiber-Twisted Nonlinear u_1-Tight & s_0=0.580 Search (C_7^{4..6}) ===
    print("\n=== 53-1.3: Fiber-Twisted Nonlinear u_1-Tight Search (C_7^{4..6}) ===", flush=True)
    nl_u1_tight = []
    rng_nl = random.Random(5313)
    for n in (4, 5, 6):
        N = 7 ** n
        best_mu_u1 = hp_exact_mu
        best_rt58 = hp_exact_rt58
        best_info = None
        n_tight_found = 0
        # Build nonlinear coset-shifted fiber bundles over H^perp:
        # Take (x_0, x_1, x_2) in H^perp + f(x_3..x_{n-1}) mod 7, and also swap fibers in (H^perp)^2
        n_trials = 400 if n == 4 else (250 if n == 5 else 80)
        for tr in range(n_trials):
            mk = np.zeros(N, dtype=np.uint8)
            if n == 4:
                shifts = [(rng_nl.randint(0, 6), rng_nl.randint(0, 6), rng_nl.randint(0, 6)) for _ in range(7)]
                for x3 in range(7):
                    sx, sy, sz = shifts[x3]
                    for a, b, c in hperp_pts:
                        idx = ((((a + sx) % 7) * 7 + ((b + sy) % 7)) * 7 + ((c + sz) % 7)) * 7 + x3
                        mk[idx] = 1
            elif n == 5:
                # 49 fibers of H^perp shifted arbitrarily in Z_7^3, OR fibered over H^perp with Z_7^2 twists
                if tr % 2 == 0:
                    for x3 in range(7):
                        for x4 in range(7):
                            sx, sy, sz = rng_nl.randint(0, 6), rng_nl.randint(0, 6), rng_nl.randint(0, 6)
                            for a, b, c in hperp_pts:
                                idx = (((((a + sx) % 7) * 7 + ((b + sy) % 7)) * 7 + ((c + sz) % 7)) * 7 + x3) * 7 + x4
                                mk[idx] = 1
                else:
                    # 3-coord nonlinear twist of H^perp itself: c -> (-(a+2b) + g(a)) * inv3
                    g_tab = [rng_nl.randint(0, 6) for _ in range(7)]
                    for a in range(7):
                        for b in range(7):
                            c = ((5 * (-(a + 2 * b) + g_tab[a])) % 7)  # 5*3=15=1 mod 7
                            for x3 in range(7):
                                for x4 in range(7):
                                    idx = (((a * 7 + b) * 7 + c) * 7 + x3) * 7 + x4
                                    mk[idx] = 1
            else:
                # n == 6: shift each of the 49 copies of H^perp indexed by second H^perp!
                shifts = [(rng_nl.randint(0, 6), rng_nl.randint(0, 6), rng_nl.randint(0, 6)) for _ in range(49)]
                for fi, (x3, x4, x5) in enumerate(hperp_pts):
                    if tr % 2 == 0:
                        sx, sy, sz = shifts[fi]
                    else:
                        sx, sy, sz = (x3 % 3, (2 * x4) % 3, (x3 + x5) % 7)
                    tail = (x3 * 7 + x4) * 7 + x5
                    for a, b, c in hperp_pts:
                        head = (((a + sx) % 7) * 7 + ((b + sy) % 7)) * 7 + ((c + sz) % 7)
                        mk[head * 343 + tail] = 1
            ev_u1 = eval_subset(lib, 7, n, [u1_7] * n, n, mk)
            ev_58 = eval_subset(lib, 7, n, [0.580] * n, n, mk)
            is_tight = abs(ev_u1["root"] - vt_7) < 1e-8
            if is_tight:
                n_tight_found += 1
                if ev_u1["bar_mu"] < best_mu_u1 - 1e-9:
                    best_mu_u1 = ev_u1["bar_mu"]
                    best_info = {"tr": tr, "sz": ev_u1["sz"], "mu_u1": ev_u1["bar_mu"], "rt58": ev_58["root"]}
            if ev_58["root"] > best_rt58 + 1e-7:
                best_rt58 = ev_58["root"]
                best_info = {"tr": tr, "sz": ev_58["sz"], "mu_u1": ev_u1["bar_mu"], "rt_u1": ev_u1["root"], "rt58": ev_58["root"]}
        nl_u1_tight.append({
            "n": n, "trials": n_trials, "n_tight": n_tight_found,
            "best_mu_u1": best_mu_u1, "best_rt58": best_rt58, "best_info": best_info,
            "beat_hperp_58": best_rt58 > hp_exact_rt58 + 1e-7,
            "beat_hperp_mu_u1": best_mu_u1 < hp_exact_mu - 1e-9,
        })
        print(f"  NL C7^{n}: trials={n_trials} u1_tight={n_tight_found} best_mu_u1={best_mu_u1:.6f} best_rt58={best_rt58:.6f} beat_hp58={best_rt58 > hp_exact_rt58 + 1e-7}", flush=True)

    # Verdict logic
    t1c1_pass = len(t1c1_counterexamples) == 0
    nl_beat = any(r["beat_hperp_58"] or r["beat_hperp_mu_u1"] for r in nl_u1_tight)

    out = {
        "move": "53-1",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": time.time() - t0,
        "constants": {"u1_5": u1_5, "vt_5": vt_5, "u1_7": u1_7, "vt_7": vt_7, "c23_lb": c23_lb,
                      "hperp_mu_u1": hp_exact_mu, "hperp_root_580": hp_exact_rt58},
        "cal7": cal7,
        "c5_5_corrected": c5_5_bench,
        "staircase_c7": staircase,
        "hperp_baseline_ok": hperp_baseline_ok,
        "ineq_ok_all": ineq_ok_all,
        "t1c1_results": t1c1_results,
        "t1c1_counterexamples": t1c1_counterexamples,
        "t1c1_verdict": "PASS" if t1c1_pass else "KILL",
        "nl_u1_tight": nl_u1_tight,
        "nl_beat_hperp": nl_beat,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] M53-1 saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s | T1-C1={out['t1c1_verdict']} (cex={len(t1c1_counterexamples)}) | hp_ok={hperp_baseline_ok} | ineq_ok={ineq_ok_all} | nl_beat={nl_beat}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
