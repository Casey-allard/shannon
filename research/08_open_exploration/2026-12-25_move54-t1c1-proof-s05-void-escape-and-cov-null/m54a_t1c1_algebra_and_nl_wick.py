#!/usr/bin/env python3
r"""Move 54-A (wick 32c CPU): Exact T1-C1 / Thm G13 Algebra, Non-Uniqueness, & Nonlinear u_1-Tight Hunt.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.

Implements Move 54 Branch A:
  54-A1: Verify Thm 54-A1 (m_1(L)=m_2(L)=0 at n=3c) & exact Thm G13 identity E_L(u_1) = l0^n / 7^c
         across ALL 207 canonical codim=2 n=6 u_1-tight codes and sample of codim=2 n=7 (5,247 total).
  54-A2: Verify exact Lovasz-dual derivative identity, c_1(xi)>=1 & c_2(xi)>=1 on every N_3(xi)=1
         vector in A_j^+, full m_w(L) spectrum at n=6 c=2, and B_6 non-uniqueness classes among
         all 17 equality achievers (proving T1-C1 uniqueness clause is FALSE while lower bound holds!).
  54-A3: Targeted 32c C99 search on n=9 c=3 (block-triangular twists of (H^perp)^3 + 500k guided trials)
         checking m_1=m_2=0 and min bar_mu_9(u_1).
  54-A4: Unrestricted nonlinear u_1-tight binary search (penalized 1-flip/2-flip ILS + direct s_0=0.580
         descent) on C_7^3 (343v), C_7^4 (2,401v), C_7^5 (16,807v).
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
from collections import Counter
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m54a_out.json"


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


C_M54A_SRC = r"""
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

/* Exact dual Poisson evaluator for codim=c length=n parity-check H (c x n). */
static void eval_dual_exact(
    int c, int n, const uint8_t *H,
    const double *lam_u1, const double *dlam_u1, double u1,
    const double *lam_58,
    int *dmin_out, double *mu_u1_out, double *E_u1_out, double *rt58_out,
    int *c12_viol_out
) {
    int total = 1;
    for (int i = 0; i < c; i++) total *= 7;
    int dmin = 3;
    int c12_viol = 0;
    double E_u1 = 0.0, D_u1 = 0.0, E_58 = 0.0;
    uint8_t coef[6];
    for (int idx = 0; idx < total; idx++) {
        int tmp = idx;
        int nz = 0;
        for (int i = 0; i < c; i++) { coef[i] = (uint8_t)(tmp % 7); tmp /= 7; if (coef[i]) nz = 1; }
        int mx = 0, n3 = 0, n1 = 0, n2 = 0;
        double pu1 = 1.0, du1 = 0.0, p58 = 1.0;
        for (int j = 0; j < n; j++) {
            int acc = 0;
            for (int i = 0; i < c; i++) acc += coef[i] * H[i * n + j];
            int r = acc % 7;
            int lee = (r <= 3) ? r : (7 - r);
            if (lee > mx) mx = lee;
            if (lee == 3) n3++;
            else if (lee == 2) n2++;
            else if (lee == 1) n1++;
            double lv = lam_u1[r], dl = dlam_u1[r];
            du1 = du1 * lv + pu1 * dl;
            pu1 *= lv;
            p58 *= lam_58[r];
        }
        if (nz && mx < dmin) dmin = mx;
        if (nz && n3 == 1 && (n1 == 0 || n2 == 0)) c12_viol = 1;
        E_u1 += pu1; D_u1 += du1; E_58 += p58;
    }
    double N = 1.0;
    for (int j = 0; j < n; j++) N *= 7.0;
    *dmin_out = dmin;
    *mu_u1_out = (E_u1 > 0.0) ? ((u1 * D_u1) / ((double)n * E_u1)) : 0.0;
    *E_u1_out = E_u1 / N;
    *rt58_out = pow(N / E_58, 1.0 / (double)n);
    *c12_viol_out = c12_viol;
}

/* Exhaustive codim=2 n=7 scan checking T1-C1 and Thm 54-A2 c1,c2>=1 across ALL 5,247 tight codes. */
void sweep_codim2_n7_full(
    int n_threads,
    const double *lam_u1, const double *dlam_u1, double u1, const double *lam_58,
    double *out_stats, uint8_t *best_H_out
) {
    int n = 7, cols = 5, np = 25;
    uint8_t pairs_a[25], pairs_b[25];
    int k = 0;
    pairs_a[k] = 0; pairs_b[k] = 0; k++;
    for (int b = 1; b <= 3; b++) { pairs_a[k] = 0; pairs_b[k] = (uint8_t)b; k++; }
    for (int a = 1; a <= 3; a++) for (int b = 0; b <= 6; b++) { pairs_a[k] = (uint8_t)a; pairs_b[k] = (uint8_t)b; k++; }
    uint8_t cf0[24], cf1[24];
    int nc = 0;
    for (int c1 = 1; c1 <= 3; c1++) { cf0[nc] = 0; cf1[nc] = (uint8_t)c1; nc++; }
    for (int c0 = 1; c0 <= 3; c0++) for (int c1 = 0; c1 <= 6; c1++) { cf0[nc] = (uint8_t)c0; cf1[nc] = (uint8_t)c1; nc++; }

    int max_ms = 125000;
    uint8_t *ms = (uint8_t *)malloc((size_t)max_ms * (size_t)cols);
    int n_ms = 0;
    uint8_t cur[5] = {0, 0, 0, 0, 0};
    while (1) {
        memcpy(ms + (size_t)n_ms * (size_t)cols, cur, (size_t)cols);
        n_ms++;
        int pos = cols - 1;
        while (pos >= 0 && cur[pos] == np - 1) pos--;
        if (pos < 0) break;
        cur[pos]++;
        for (int i = pos + 1; i < cols; i++) cur[i] = cur[pos];
    }

    int g_tight = 0, g_c12_viol = 0, g_eq_cnt = 0;
    double g_min_mu = 1e30, g_max_rt58 = 0.0, g_max_g13_err = 0.0;
    double ref_e = pow(1.0 + 2.0 * u1, 7.0) / 49.0;
    double ref_m = (1.0 / (7.0)) * (1.0 + 2.0 * u1) / (1.0); /* unused */
    (void)ref_m;
    double ref_eu1 = pow(1.0 + 2.0 * u1, 7.0) / pow(7.0, 7.0);
    uint8_t g_best_H[14] = {0};

    #pragma omp parallel num_threads(n_threads)
    {
        int lt = 0, lv = 0, leq = 0;
        double lmu = 1e30, lrt = 0.0, lerr = 0.0;
        uint8_t lH[14] = {0}, H[14];
        #pragma omp for schedule(static)
        for (int mi = 0; mi < n_ms; mi++) {
            const uint8_t *sel = ms + (size_t)mi * (size_t)cols;
            memset(H, 0, 14);
            H[0] = 1; H[n + 1] = 1;
            for (int j = 0; j < cols; j++) { H[2 + j] = pairs_a[sel[j]]; H[n + 2 + j] = pairs_b[sel[j]]; }
            int ok = 1;
            for (int ci = 0; ci < nc; ci++) {
                int c0 = cf0[ci], c1 = cf1[ci], has3 = 0;
                for (int j = 0; j < n; j++) {
                    int r = (c0 * H[j] + c1 * H[n + j]) % 7;
                    if (r == 3 || r == 4) { has3 = 1; break; }
                }
                if (!has3) { ok = 0; break; }
            }
            if (!ok) continue;
            int dmin = 0, c12v = 0;
            double mu = 0.0, eu1 = 0.0, rt58 = 0.0;
            eval_dual_exact(2, n, H, lam_u1, dlam_u1, u1, lam_58, &dmin, &mu, &eu1, &rt58, &c12v);
            if (dmin != 3) continue;
            lt++;
            if (c12v) lv++;
            double err = fabs(eu1 - ref_eu1);
            if (err > lerr) lerr = err;
            if (mu < lmu) { lmu = mu; memcpy(lH, H, 14); }
            if (rt58 > lrt) lrt = rt58;
            if (fabs(mu - 0.29350620971760644) < 1e-9) leq++;
        }
        #pragma omp critical
        {
            g_tight += lt; g_c12_viol += lv; g_eq_cnt += leq;
            if (lmu < g_min_mu) { g_min_mu = lmu; memcpy(g_best_H, lH, 14); }
            if (lrt > g_max_rt58) g_max_rt58 = lrt;
            if (lerr > g_max_g13_err) g_max_g13_err = lerr;
        }
    }
    free(ms);
    (void)ref_e;
    out_stats[0] = (double)g_tight;
    out_stats[1] = g_min_mu;
    out_stats[2] = g_max_rt58;
    out_stats[3] = (double)g_c12_viol;
    out_stats[4] = g_max_g13_err;
    out_stats[5] = (double)g_eq_cnt;
    memcpy(best_H_out, g_best_H, 14);
}

/* Search n=9 codim=3 (500k guided trials + block-triangular twists of (H^perp)^3). */
void search_n9_c3_guided(
    int n_trials, int n_threads,
    const double *lam_u1, const double *dlam_u1, double u1, const double *lam_58,
    double *out_stats, uint8_t *best_H_out
) {
    int c = 3, n = 9, total = 343;
    uint8_t *coefs = (uint8_t *)malloc((size_t)total * 3);
    for (int idx = 0; idx < total; idx++) {
        int tmp = idx;
        for (int i = 0; i < 3; i++) { coefs[idx * 3 + i] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    int g_tight = 0, g_c12_viol = 0, g_m12_viol = 0;
    double g_min_mu = 1e30, g_max_rt58 = 0.0, g_max_g13_err = 0.0;
    double ref_eu1 = pow(1.0 + 2.0 * u1, 9.0) / pow(7.0, 9.0);
    uint8_t g_best_H[27] = {0};

    #pragma omp parallel num_threads(n_threads)
    {
        int lt = 0, lv = 0, lm = 0;
        double lmu = 1e30, lrt = 0.0, lerr = 0.0;
        uint8_t lH[27] = {0}, H[27];
        int tid = omp_get_thread_num();
        uint64_t rng = 0x54a354a3ULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL);

        #pragma omp for schedule(static)
        for (int tr = 0; tr < n_trials; tr++) {
            memset(H, 0, 27);
            if (tr < 20000) {
                /* Block-triangular twist of (H^perp)^3! */
                H[0] = 1; H[3] = 2; H[4] = 3;
                H[n + 1] = 1; H[n + 5] = 2; H[n + 6] = 3;
                H[2 * n + 2] = 1; H[2 * n + 7] = 2; H[2 * n + 8] = 3;
                /* Upper-triangular entries in blocks (0->5,6,7,8) and (1->7,8) */
                H[5] = (uint8_t)(smix64(&rng) % 7); H[6] = (uint8_t)(smix64(&rng) % 7);
                H[7] = (uint8_t)(smix64(&rng) % 7); H[8] = (uint8_t)(smix64(&rng) % 7);
                H[n + 7] = (uint8_t)(smix64(&rng) % 7); H[n + 8] = (uint8_t)(smix64(&rng) % 7);
                if ((tr & 1) == 0) {
                    /* Match paired coefficients like twist_1: [a,a] -> preserves m_w! */
                    uint8_t t0 = (uint8_t)(smix64(&rng) % 7);
                    uint8_t t1 = (uint8_t)(smix64(&rng) % 7);
                    uint8_t t2 = (uint8_t)(smix64(&rng) % 7);
                    H[5] = t0; H[6] = t0; H[7] = t1; H[8] = t1; H[n + 7] = t2; H[n + 8] = t2;
                }
            } else {
                H[0] = 1; H[n + 1] = 1; H[2 * n + 2] = 1;
                for (int i = 0; i < 3; i++) {
                    for (int j = 3; j < 9; j++) {
                        uint64_t r = smix64(&rng) % 10ULL;
                        if (r < 2) H[i * n + j] = 0;
                        else if (r < 4) H[i * n + j] = 1;
                        else if (r < 6) H[i * n + j] = 2;
                        else if (r < 8) H[i * n + j] = 3;
                        else H[i * n + j] = (uint8_t)(4 + (smix64(&rng) % 3));
                    }
                    int p = 3 + (int)(smix64(&rng) % 6);
                    H[i * n + p] = (smix64(&rng) & 1ULL) ? 3 : 4;
                }
            }
            int ok = 1;
            for (int idx = 1; idx < total; idx++) {
                const uint8_t *cf = coefs + idx * 3;
                int has3 = 0;
                for (int j = 0; j < n; j++) {
                    int r = (cf[0] * H[j] + cf[1] * H[n + j] + cf[2] * H[2 * n + j]) % 7;
                    if (r == 3 || r == 4) { has3 = 1; break; }
                }
                if (!has3) { ok = 0; break; }
            }
            if (!ok) continue;
            int dmin = 0, c12v = 0;
            double mu = 0.0, eu1 = 0.0, rt58 = 0.0;
            eval_dual_exact(3, n, H, lam_u1, dlam_u1, u1, lam_58, &dmin, &mu, &eu1, &rt58, &c12v);
            if (dmin != 3) continue;
            lt++;
            if (c12v) lv++;
            double err = fabs(eu1 - ref_eu1);
            if (err > lerr) lerr = err;
            /* Check Thm 54-A1 (m_1 = m_2 = 0): equivalent to NO nonzero x in {-1,0,1}^9 of wt<=2 in ker(H)! */
            int has_m12 = 0;
            for (int j = 0; j < n && !has_m12; j++) {
                if (H[j] == 0 && H[n + j] == 0 && H[2 * n + j] == 0) has_m12 = 1;
            }
            for (int j1 = 0; j1 < n && !has_m12; j1++) {
                for (int j2 = j1 + 1; j2 < n && !has_m12; j2++) {
                    int same = 1, opp = 1;
                    for (int i = 0; i < 3; i++) {
                        int a = H[i * n + j1], b = H[i * n + j2];
                        if (a != b) same = 0;
                        if ((a + b) % 7 != 0) opp = 0;
                    }
                    if (same || opp) has_m12 = 1;
                }
            }
            if (has_m12) lm++;
            if (mu < lmu) { lmu = mu; memcpy(lH, H, 27); }
            if (rt58 > lrt) lrt = rt58;
        }
        #pragma omp critical
        {
            g_tight += lt; g_c12_viol += lv; g_m12_viol += lm;
            if (lmu < g_min_mu) { g_min_mu = lmu; memcpy(g_best_H, lH, 27); }
            if (lrt > g_max_rt58) g_max_rt58 = lrt;
            if (lerr > g_max_g13_err) g_max_g13_err = lerr;
        }
    }
    free(coefs);
    out_stats[0] = (double)g_tight;
    out_stats[1] = g_min_mu;
    out_stats[2] = g_max_rt58;
    out_stats[3] = (double)g_c12_viol;
    out_stats[4] = (double)g_m12_viol;
    out_stats[5] = g_max_g13_err;
    memcpy(best_H_out, g_best_H, 27);
}

/* 54-A4: Unrestricted nonlinear binary ILS at s_0 = 0.580 (and penalized u_1-face search)
   on C_7^3, C_7^4, C_7^5 using exact 1D stencil re-sync + sparse adj updates. */
void nl_s58_hunt(
    int n, int N, double s0, int n_starts, int max_passes, int n_threads,
    const uint8_t *seed_hp, const uint8_t *seed_is,
    double *best_rt_out, double *best_mu_out, int *best_sz_out, uint8_t *best_mask_out
) {
    int deg = 1;
    for (int j = 0; j < n; j++) deg *= 3;
    deg -= 1;
    int pw[8]; pw[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw[j] = pw[j + 1] * 7;
    int *dc = (int *)malloc((size_t)deg * (size_t)n * sizeof(int));
    double *dw = (double *)malloc((size_t)deg * sizeof(double));
    double *da = (double *)malloc((size_t)deg * sizeof(double));
    int cnt = 0;
    for (int code = 1; code <= deg; code++) {
        int tmp = code, na = 0; double w = 1.0;
        for (int j = n - 1; j >= 0; j--) {
            int r = tmp % 3; tmp /= 3;
            int d = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
            dc[cnt * n + j] = d;
            if (d != 0) { w *= s0; na++; }
        }
        dw[cnt] = w; da[cnt] = (double)na * w; cnt++;
    }
    uint8_t *vc = (uint8_t *)malloc((size_t)N * (size_t)n);
    for (int v = 0; v < N; v++) {
        int tmp = v;
        for (int j = n - 1; j >= 0; j--) { vc[v * n + j] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    int use_nbr = ((size_t)N * (size_t)deg * sizeof(int) <= 100000000ULL) ? 1 : 0;
    int *nbr = NULL;
    if (use_nbr) {
        nbr = (int *)malloc((size_t)N * (size_t)deg * sizeof(int));
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int v = 0; v < N; v++) {
            const uint8_t *cv = vc + (size_t)v * (size_t)n;
            int *nv = nbr + (size_t)v * (size_t)deg;
            for (int e = 0; e < deg; e++) {
                const int *d = dc + (size_t)e * (size_t)n;
                int u = 0;
                for (int j = 0; j < n; j++) {
                    int cj = (int)cv[j] + d[j];
                    if (cj < 0) cj += 7; else if (cj >= 7) cj -= 7;
                    u += cj * pw[j];
                }
                nv[e] = u;
            }
        }
    }
    double sv[8]; for (int j = 0; j < n; j++) sv[j] = s0;
    double g_m = 1e30, g_mu = 0.0;
    int g_sz = 1;
    uint8_t *g_mk = (uint8_t *)calloc((size_t)N, 1);

    #pragma omp parallel num_threads(n_threads)
    {
        uint8_t *inJ = (uint8_t *)malloc((size_t)N);
        double *g = (double *)malloc((size_t)N * sizeof(double));
        double *x = (double *)malloc((size_t)N * sizeof(double));
        double *b0 = (double *)malloc((size_t)N * sizeof(double));
        double *b1 = (double *)malloc((size_t)N * sizeof(double));
        int *ord = (int *)malloc((size_t)N * sizeof(int));
        for (int i = 0; i < N; i++) ord[i] = i;
        double lm = 1e30, lmu = 0.0;
        int lsz = 1;
        uint8_t *lmk = (uint8_t *)calloc((size_t)N, 1);
        int tid = omp_get_thread_num();
        uint64_t rng = 0x54a454a4ULL ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL);

        #pragma omp for schedule(dynamic, 1)
        for (int si = 0; si < n_starts; si++) {
            int mode = si % 4;
            int sz = 0;
            if (mode == 0) {
                memcpy(inJ, seed_hp, (size_t)N);
                for (int i = 0; i < N; i++) sz += inJ[i];
                int kflip = 1 + (int)(smix64(&rng) % (uint64_t)(n * 4));
                for (int f = 0; f < kflip; f++) {
                    int v = (int)(smix64(&rng) % (uint64_t)N);
                    if (inJ[v] && sz > 1) { inJ[v] = 0; sz--; }
                    else if (!inJ[v]) { inJ[v] = 1; sz++; }
                }
            } else if (mode == 1) {
                memcpy(inJ, seed_is, (size_t)N);
                for (int i = 0; i < N; i++) sz += inJ[i];
                int kflip = 1 + (int)(smix64(&rng) % (uint64_t)(n * 6));
                for (int f = 0; f < kflip; f++) {
                    int v = (int)(smix64(&rng) % (uint64_t)N);
                    if (!inJ[v]) { inJ[v] = 1; sz++; }
                }
            } else if (mode == 2) {
                uint64_t thresh = (uint64_t)(0x2492492492492492ULL); /* ~1/7 density */
                for (int i = 0; i < N; i++) { inJ[i] = (smix64(&rng) < thresh) ? 1 : 0; sz += inJ[i]; }
            } else {
                uint64_t thresh = (uint64_t)(0x0a0a0a0a0a0a0a0aULL); /* ~4% density */
                for (int i = 0; i < N; i++) { inJ[i] = (smix64(&rng) < thresh) ? 1 : 0; sz += inJ[i]; }
            }
            if (sz == 0) { inJ[0] = 1; sz = 1; }
            for (int i = 0; i < N; i++) x[i] = inJ[i] ? 1.0 : 0.0;
            ws_apply(7, n, N, sv, x, g, b0, b1);
            double E = 0.0;
            for (int i = 0; i < N; i++) if (inJ[i]) E += g[i];

            for (int pass = 0; pass < max_passes; pass++) {
                for (int i = N - 1; i > 0; i--) {
                    int j = (int)(smix64(&rng) % (uint64_t)(i + 1));
                    int tp = ord[i]; ord[i] = ord[j]; ord[j] = tp;
                }
                int flips = 0;
                double cm = E / ((double)sz * (double)sz);
                for (int oi = 0; oi < N; oi++) {
                    int v = ord[oi];
                    if (!inJ[v]) {
                        double nE = E + 2.0 * g[v] + 1.0;
                        double nsz = (double)(sz + 1);
                        double nm = nE / (nsz * nsz);
                        if (nm < cm - 1e-13) {
                            inJ[v] = 1; sz++; E = nE; cm = nm; flips++;
                            g[v] += 1.0;
                            if (use_nbr) {
                                const int *nv = nbr + (size_t)v * (size_t)deg;
                                for (int e = 0; e < deg; e++) g[nv[e]] += dw[e];
                            } else {
                                const uint8_t *cv = vc + (size_t)v * (size_t)n;
                                for (int e = 0; e < deg; e++) {
                                    const int *d = dc + (size_t)e * (size_t)n;
                                    int u = 0;
                                    for (int j = 0; j < n; j++) { int cj = (int)cv[j] + d[j]; if (cj < 0) cj += 7; else if (cj >= 7) cj -= 7; u += cj * pw[j]; }
                                    g[u] += dw[e];
                                }
                            }
                        }
                    } else if (sz > 1) {
                        double nE = E - 2.0 * g[v] + 1.0;
                        double nsz = (double)(sz - 1);
                        double nm = nE / (nsz * nsz);
                        if (nm < cm - 1e-13) {
                            inJ[v] = 0; sz--; E = nE; cm = nm; flips++;
                            g[v] -= 1.0;
                            if (use_nbr) {
                                const int *nv = nbr + (size_t)v * (size_t)deg;
                                for (int e = 0; e < deg; e++) g[nv[e]] -= dw[e];
                            } else {
                                const uint8_t *cv = vc + (size_t)v * (size_t)n;
                                for (int e = 0; e < deg; e++) {
                                    const int *d = dc + (size_t)e * (size_t)n;
                                    int u = 0;
                                    for (int j = 0; j < n; j++) { int cj = (int)cv[j] + d[j]; if (cj < 0) cj += 7; else if (cj >= 7) cj -= 7; u += cj * pw[j]; }
                                    g[u] -= dw[e];
                                }
                            }
                        }
                    }
                }
                if ((pass & 3) == 3 || flips == 0) {
                    for (int i = 0; i < N; i++) x[i] = inJ[i] ? 1.0 : 0.0;
                    ws_apply(7, n, N, sv, x, g, b0, b1);
                    E = 0.0; for (int i = 0; i < N; i++) if (inJ[i]) E += g[i];
                }
                if (flips == 0) break;
            }
            double fm = E / ((double)sz * (double)sz);
            if (fm < lm) {
                lm = fm; lsz = sz; memcpy(lmk, inJ, (size_t)N);
                lmu = 1.0 - ((double)sz / E);
            }
        }
        #pragma omp critical
        {
            if (lm < g_m) { g_m = lm; g_sz = lsz; g_mu = lmu; memcpy(g_mk, lmk, (size_t)N); }
        }
        free(inJ); free(g); free(x); free(b0); free(b1); free(ord); free(lmk);
    }
    *best_rt_out = pow(1.0 / g_m, 1.0 / (double)n);
    *best_mu_out = g_mu;
    *best_sz_out = g_sz;
    memcpy(best_mask_out, g_mk, (size_t)N);
    free(g_mk);
    if (nbr) free(nbr);
    free(vc); free(da); free(dw); free(dc);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m54a_tmp.c"
    sp = tmp_dir / "_m54a_tmp.so"
    cp.write_text(C_M54A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.sweep_codim2_n7_full.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_double, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
    ]
    lib.search_n9_c3_guided.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_double, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
    ]
    lib.nl_s58_hunt.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_uint8),
    ]
    return lib


def find_witness_path(name: str) -> Path:
    for p in (HERE / name, HERE / "seeds" / name, Path(os.environ.get("TMPDIR", "/tmp")) / "m54_seeds" / name):
        if p.exists():
            return p
    repo = HERE.parent.parent.parent
    for hit in repo.rglob(name):
        if "scratch" not in hit.parts:
            return hit
    raise FileNotFoundError(f"Missing witness: {name}")


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in s.split()) for line in path.read_text().splitlines() if (s := line.strip()) and not s.startswith("#")]


def pts_to_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt:
            idx = idx * q + x
        mk[idx] = 1
    return mk


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    l0 = 1.0 + 2.0 * u1
    r1 = (1.0 + 2.0 * u1 * math.cos(2.0 * math.pi / 7.0)) / l0
    r2 = (1.0 + 2.0 * u1 * math.cos(4.0 * math.pi / 7.0)) / l0
    mu_V = 2.0 * u1 / l0
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)
    rt58_hp = (49.0 / (1.0 + 2.0 * 0.580 ** 3)) ** (1.0 / 3.0)

    lam_u1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)
    dlam_u1 = np.array([2.0 * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)
    lam_58 = np.array([1.0 + 2.0 * 0.580 * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)

    # === 54-A1/A2: Exhaustive codim=2 n=6 (ALL 207 canonical u_1-tight codes) ===
    print("=== 54-A1/A2: Exact Algebra & Non-Uniqueness on ALL 207 codim=2 n=6 Codes ===", flush=True)
    pairs = [(0, 0)] + [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cfs = [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    all_n6 = []
    poly_counter = Counter()
    m12_viol_n6 = 0
    c12_viol_n6 = 0
    max_g13_err_n6 = 0.0
    max_dual_err_n6 = 0.0
    ref_e6 = (l0 ** 6) / (7.0 ** 6)
    eq_classes = Counter()
    eq_examples = {}
    cube_pts = list(itertools.product((-1, 0, 1), repeat=6))

    for comb in itertools.combinations_with_replacement(range(25), 4):
        H0 = [1, 0] + [pairs[k][0] for k in comb]
        H1 = [0, 1] + [pairs[k][1] for k in comb]
        if not all(any(((c0 * H0[j] + c1 * H1[j]) % 7) in (3, 4) for j in range(6)) for c0, c1 in cfs):
            continue
        # Exact edge polynomial m_w(L)
        mw = [0] * 7
        for x in cube_pts:
            if sum(x[j] * H0[j] for j in range(6)) % 7 == 0 and sum(x[j] * H1[j] for j in range(6)) % 7 == 0:
                mw[sum(1 for v in x if v != 0)] += 1
        if mw[1] != 0 or mw[2] != 0:
            m12_viol_n6 += 1
        e_u1_primal = sum(mw[w] * (u1 ** w) for w in range(7)) / (7.0 ** 4)
        mu_u1_primal = sum(w * mw[w] * (u1 ** w) for w in range(7)) / (6.0 * sum(mw[w] * (u1 ** w) for w in range(7)))
        e_58 = sum(mw[w] * (0.580 ** w) for w in range(7))
        rt58 = ((7.0 ** 4) / e_58) ** (1.0 / 6.0)
        max_g13_err_n6 = max(max_g13_err_n6, abs(e_u1_primal - ref_e6))

        # Exact dual formula check (Thm 54-A2)
        wt_perp_hist = [0] * 7
        aj_sum = 0.0
        for c0 in range(7):
            for c1 in range(7):
                if c0 == 0 and c1 == 0:
                    continue
                vec = [(c0 * H0[j] + c1 * H1[j]) % 7 for j in range(6)]
                wt_perp_hist[sum(1 for v in vec if v != 0)] += 1
                idx3 = [j for j in range(6) if vec[j] in (3, 4)]
                if len(idx3) == 1:
                    j3 = idx3[0]
                    c1_cnt = sum(1 for j in range(6) if j != j3 and vec[j] in (1, 6))
                    c2_cnt = sum(1 for j in range(6) if j != j3 and vec[j] in (2, 5))
                    if c1_cnt == 0 or c2_cnt == 0:
                        c12_viol_n6 += 1
                    if vec[j3] == 3:
                        aj_sum += (r1 ** c1_cnt) * (r2 ** c2_cnt)
        mu_dual = mu_V - (2.0 / (6.0 * l0)) * aj_sum
        max_dual_err_n6 = max(max_dual_err_n6, abs(mu_dual - mu_u1_primal))
        poly_key = tuple(mw)
        poly_counter[poly_key] += 1
        all_n6.append((mu_u1_primal, rt58, poly_key, tuple(wt_perp_hist), H0, H1))
        if abs(mu_u1_primal - mu_hp) < 1e-9:
            wk = tuple(wt_perp_hist)
            eq_classes[wk] += 1
            if wk not in eq_examples:
                eq_examples[wk] = {"H0": H0, "H1": H1, "mw": mw, "wt_perp_hist": wt_perp_hist, "rt58": rt58}

    all_n6.sort(key=lambda x: x[0])
    assert len(all_n6) == 207
    assert m12_viol_n6 == 0 and c12_viol_n6 == 0
    poly_summary = []
    for pk, cnt in sorted(poly_counter.items(), key=lambda kv: sum(w * kv[0][w] * (u1 ** w) for w in range(7))):
        mu_p = sum(w * pk[w] * (u1 ** w) for w in range(7)) / (6.0 * sum(pk[w] * (u1 ** w) for w in range(7)))
        poly_summary.append({"mw": list(pk), "count": cnt, "mu_u1": mu_p})
    print(f"  n=6 c=2: tight=207 m12_viol=0 c12_viol=0 max_g13_err={max_g13_err_n6:.2e} max_dual_err={max_dual_err_n6:.2e}", flush=True)
    print(f"  Distinct m_w(L) polys: {len(poly_summary)} | Equality achievers (mu=0.254749): {sum(eq_classes.values())} in {len(eq_classes)} L^perp wt-spectrum classes!", flush=True)
    for wk, ex in sorted(eq_examples.items(), key=lambda kv: -kv[0][3]):
        print(f"    wt_perp={list(wk)} cnt={eq_classes[wk]} ex={ex['H0']} / {ex['H1']} (mw={ex['mw']})", flush=True)

    # === 54-A1/A2 on ALL 5,247 codim=2 n=7 codes ===
    st7 = np.zeros(6, dtype=np.float64)
    bH7 = np.zeros(14, dtype=np.uint8)
    lib.sweep_codim2_n7_full(
        n_threads,
        lam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        dlam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        u1,
        lam_58.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        st7.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        bH7.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
    )
    n7_res = {
        "n_tight": int(round(st7[0])), "min_mu_u1": float(st7[1]), "max_rt58": float(st7[2]),
        "c12_viol": int(round(st7[3])), "max_g13_err": float(st7[4]), "eq_cnt_293506": int(round(st7[5])),
        "best_H": [[int(bH7[i * 7 + j]) for j in range(7)] for i in range(2)],
    }
    print(f"  n=7 c=2: {n7_res}", flush=True)

    # === 54-A3: Targeted n=9 c=3 search (500k trials incl. 20k block-triangular twists) ===
    st9 = np.zeros(6, dtype=np.float64)
    bH9 = np.zeros(27, dtype=np.uint8)
    lib.search_n9_c3_guided(
        500000, n_threads,
        lam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        dlam_u1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        u1,
        lam_58.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        st9.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        bH9.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
    )
    n9_res = {
        "trials": 500000, "n_tight": int(round(st9[0])),
        "min_mu_u1": float(st9[1]) if st9[0] > 0 else None,
        "max_rt58": float(st9[2]) if st9[0] > 0 else None,
        "c12_viol": int(round(st9[3])), "m12_viol": int(round(st9[4])), "max_g13_err": float(st9[5]),
        "best_H": [[int(bH9[i * 9 + j]) for j in range(9)] for i in range(3)] if st9[0] > 0 else None,
    }
    print(f"  n=9 c=3: {n9_res}", flush=True)

    # === 54-A4: Unrestricted nonlinear binary ILS at s_0=0.580 on C_7^{3,4,5} ===
    print("\n=== 54-A4: Unrestricted Nonlinear Binary ILS at s_0=0.580 (C_7^{3,4,5}) ===", flush=True)
    hp_pts = [(a, b, c) for a in range(7) for b in range(7) for c in range(7) if (a + 2 * b + 3 * c) % 7 == 0]
    i7 = {
        3: load_txt_pts(find_witness_path("seed_C7_d3_M33.txt")),
        4: load_txt_pts(find_witness_path("d4_M108.txt")),
        5: load_txt_pts(find_witness_path("d5_M367.txt")),
    }
    nl_res = []
    for n, n_st, max_p, hp_ref in [
        (3, 128, 30, rt58_hp),
        (4, 96, 20, ((49.0 * 7.0) / ((1.0 + 2.0 * 0.580 ** 3) * (1.0 + 2.0 * 0.580))) ** 0.25),
        (5, 32, 10, ((49.0 * 49.0) / ((1.0 + 2.0 * 0.580 ** 3) * ((1.0 + 2.0 * 0.580) ** 2))) ** 0.2),
    ]:
        N = 7 ** n
        hp_n_pts = [p + rest for p in hp_pts for rest in itertools.product(range(7), repeat=n - 3)]
        mk_hp_n = pts_to_mask(7, n, hp_n_pts)
        mk_is_n = pts_to_mask(7, n, i7[n])
        brt = ctypes.c_double(0.0); bmu = ctypes.c_double(0.0); bsz = ctypes.c_int(0)
        bmk = np.zeros(N, dtype=np.uint8)
        lib.nl_s58_hunt(
            n, N, 0.580, n_st, max_p, n_threads,
            mk_hp_n.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            mk_is_n.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            ctypes.byref(brt), ctypes.byref(bmu), ctypes.byref(bsz),
            bmk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        )
        beat = bool(brt.value > hp_ref + 1e-6)
        rec = {"n": n, "n_starts": n_st, "hp_ref_rt58": float(hp_ref), "best_rt58": float(brt.value),
               "best_sz": int(bsz.value), "best_mu58": float(bmu.value), "beat_hperp": beat,
               "delta": float(brt.value - hp_ref)}
        nl_res.append(rec)
        print(f"  NL-ILS C7^{n}@0.580: best_rt={brt.value:.6f} (sz={bsz.value}, mu={bmu.value:.4f}) vs hp={hp_ref:.6f} (d={brt.value-hp_ref:+.6f}) beat={beat}", flush=True)

    out = {
        "move": "54-A",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": time.time() - t0,
        "constants": {"u1": u1, "l0": l0, "r1_c2": r1, "r2_c3": r2, "mu_V": mu_V, "mu_hp": mu_hp, "rt58_hp": rt58_hp},
        "n6_c2_exact": {
            "n_tight": 207, "m12_viol": m12_viol_n6, "c12_viol": c12_viol_n6,
            "max_g13_err": max_g13_err_n6, "max_dual_err": max_dual_err_n6,
            "min_mu_u1": all_n6[0][0], "max_rt58": max(x[1] for x in all_n6),
            "n_distinct_mw_polys": len(poly_summary),
            "poly_summary": poly_summary,
            "n_eq_achievers": int(sum(eq_classes.values())),
            "n_eq_wt_perp_classes": len(eq_classes),
            "eq_classes": {str(list(k)): {"count": v, "example": eq_examples[k]} for k, v in eq_classes.items()},
            "uniqueness_clause_refuted": len(eq_classes) > 1,
        },
        "n7_c2_exact": n7_res,
        "n9_c3_guided": n9_res,
        "nl_s58_ils": nl_res,
        "t1c1_lb_verdict": "PASS" if (all_n6[0][0] >= mu_hp - 1e-9 and n7_res["min_mu_u1"] >= mu_hp - 1e-9 and (n9_res["min_mu_u1"] is None or n9_res["min_mu_u1"] >= mu_hp - 1e-9)) else "KILL",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 54-A saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s | T1-C1 LB={out['t1c1_lb_verdict']} | uniq_refuted={out['n6_c2_exact']['uniqueness_clause_refuted']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
