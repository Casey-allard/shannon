#!/usr/bin/env python3
r"""Move 56-A (wick 32c CPU): Exact MacWilliams, E_L(1)>=3^c LP Closure, n=12 c=4 Tight Census,
n=7 c=2 Exhaustive Tight Codes, and n=6 Nonlinear Fiber-Twisted u_1-Tight Sets.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers (pure exact Fraction simplex + pure Gaussian elimination).

Implements:
  56-A1: Exact MacWilliams identity verification & (1+2s)^3/7 = (1+2s^3) - (6/7)p(s),
         binary-cube Cauchy-Schwarz E_L(1/2) >= 2^n / 7^c, E_L(-1/2) >= 0, and non-tight
         E_L(1) >= 3^c check at n=3 (exhaustive), n=6 (random+structured), n=9 (random).
  56-A2: Exact Fraction simplex LP closure tests at n = 6, 9, 12, 15 (c = n/3):
         LP-2 (m_3 <= c), LP-4 (+ E_L(1) >= 3^c), LP-5 (+ E_L(-1/2) >= 0, E_L(1/2) >= (8/7)^c),
         LP-6 (+ E_L(s) >= (1+2s)^n / 7^c on s in {-0.4, -0.2, 0.2, 0.4, 0.5}).
         Cross-checks n = 6, 9 against exact vertex enumeration.
  56-A3: Exact n = 12, c = 4 tight linear code census (wick 32c C99, 3^{12} = 531,441 cube):
         diverse block-triangular twists + MCMC tight walks + adversarial search for
         R_k > 0, R(u_1) > 0, E_L(1) < 81, max m_3, or mu < mu_hp.
  56-A4: Exact n = 7, c = 2 exhaustive canonical tight codes (5,247 codes) + n = 6 exact
         nonlinear fiber-twisted u_1-tight sets (M = 2,401 in F_7^6).
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import random
import subprocess
import time
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

getcontext().prec = 50

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m56a_out.json"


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


C_M56A_SRC = r"""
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

/* Precompute 7^c coefficient tuples for dual space check. */
static uint8_t *build_coefs(int c, int total) {
    uint8_t *cf = (uint8_t *)malloc((size_t)total * (size_t)c);
    for (int idx = 0; idx < total; idx++) {
        int tmp = idx;
        for (int i = 0; i < c; i++) { cf[idx * c + i] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    return cf;
}

/* Return 1 iff every nonzero vector in rowspace(H) has >= 1 coord in {3,4}. */
static int is_tight_c4(const uint8_t *H, const uint8_t *coefs, int total) {
    const int n = 12;
    for (int idx = 1; idx < total; idx++) {
        const uint8_t *cf = coefs + idx * 4;
        int has3 = 0;
        for (int j = 0; j < n; j++) {
            int r = (cf[0] * H[j] + cf[1] * H[n + j] + cf[2] * H[2 * n + j] + cf[3] * H[3 * n + j]) % 7;
            if (r == 3 || r == 4) { has3 = 1; break; }
        }
        if (!has3) return 0;
    }
    return 1;
}

/* Fast recursive 3^12 = 531,441 cube enumeration with incremental mod-7 syndromes. */
static void enum_cube12_rec(
    int j, int wt, int s0, int s1, int s2, int s3,
    const uint8_t *h0, const uint8_t *h1, const uint8_t *h2, const uint8_t *h3,
    int *mw
) {
    if (j == 12) {
        if (s0 == 0 && s1 == 0 && s2 == 0 && s3 == 0) mw[wt]++;
        return;
    }
    /* x[j] = 0 */
    enum_cube12_rec(j + 1, wt, s0, s1, s2, s3, h0, h1, h2, h3, mw);
    /* x[j] = +1 */
    int a0 = s0 + h0[j]; if (a0 >= 7) a0 -= 7;
    int a1 = s1 + h1[j]; if (a1 >= 7) a1 -= 7;
    int a2 = s2 + h2[j]; if (a2 >= 7) a2 -= 7;
    int a3 = s3 + h3[j]; if (a3 >= 7) a3 -= 7;
    enum_cube12_rec(j + 1, wt + 1, a0, a1, a2, a3, h0, h1, h2, h3, mw);
    /* x[j] = -1 */
    int b0 = s0 - h0[j]; if (b0 < 0) b0 += 7;
    int b1 = s1 - h1[j]; if (b1 < 0) b1 += 7;
    int b2 = s2 - h2[j]; if (b2 < 0) b2 += 7;
    int b3 = s3 - h3[j]; if (b3 < 0) b3 += 7;
    enum_cube12_rec(j + 1, wt + 1, b0, b1, b2, b3, h0, h1, h2, h3, mw);
}

static void eval_code_n12_c4(
    const uint8_t *H, const uint8_t *coefs, int total,
    int *mw, int *wt3_perp_out, int *R_out, int *rem_bad_out, double *mu_out, double u1
) {
    const int n = 12;
    for (int w = 0; w <= n; w++) mw[w] = 0;
    uint8_t h0[12], h1[12], h2[12], h3[12];
    for (int j = 0; j < n; j++) {
        h0[j] = H[j]; h1[j] = H[n + j]; h2[j] = H[2 * n + j]; h3[j] = H[3 * n + j];
    }
    enum_cube12_rec(0, 0, 0, 0, 0, 0, h0, h1, h2, h3, mw);

    int wt3 = 0;
    for (int idx = 1; idx < total; idx++) {
        const uint8_t *cf = coefs + idx * 4;
        int wt = 0;
        for (int j = 0; j < n; j++) {
            int r = (cf[0] * h0[j] + cf[1] * h1[j] + cf[2] * h2[j] + cf[3] * h3[j]) % 7;
            if (r != 0) wt++;
        }
        if (wt == 3) wt3++;
    }
    *wt3_perp_out = wt3;

    /* Subtract (1 + 2s^3)^4 = 1 + 8s^3 + 24s^6 + 32s^9 + 16s^12 and divide by p(s) = 1 - s - 2s^2 + s^3. */
    static const int base12[13] = {1, 0, 0, 8, 0, 0, 24, 0, 0, 32, 0, 0, 16};
    int rem[13], q[10];
    for (int i = 0; i <= 12; i++) rem[i] = mw[i] - base12[i];
    for (int i = 0; i < 10; i++) q[i] = 0;
    for (int i = 12; i >= 3; i--) {
        int coef = rem[i];
        q[i - 3] = coef;
        rem[i - 3] -= coef * 1;
        rem[i - 2] -= coef * (-1);
        rem[i - 1] -= coef * (-2);
        rem[i]     -= coef * 1;
    }
    int rbad = (rem[0] != 0 || rem[1] != 0 || rem[2] != 0 || q[0] != 0 || q[1] != 0 || q[2] != 0) ? 1 : 0;
    *rem_bad_out = rbad;
    for (int i = 0; i < 7; i++) R_out[i] = q[i + 3];

    double eu = 0.0, de = 0.0, pw = 1.0;
    for (int w = 0; w <= 12; w++) {
        eu += (double)mw[w] * pw;
        de += (double)w * (double)mw[w] * pw;
        pw *= u1;
    }
    *mu_out = de / (12.0 * eu);
}

/* Search & collect diverse tight n=12, c=4 codes using block-triangular twists,
   MCMC mutations around tight codes, and adversarial targeted walks. */
void collect_n12_c4_codes(
    int n_walks, int steps_per_walk, int max_keep, int n_threads, double u1,
    uint8_t *H_out, int *mw_out, int *R_out, int *wt3_perp_out, double *mu_out,
    int *stats_out, int *n_found_out
) {
    const int c = 4, n = 12, total = 2401;
    uint8_t *coefs = build_coefs(c, total);
    int n_keep = 0;
    int total_tested = 0;
    int total_tight = 0;
    int total_rem_bad = 0;
    int total_R_pos_coef = 0;
    int total_R_u1_pos = 0;
    int total_E1_lt_81 = 0;
    int total_mu_lt_hp = 0;
    double mu_hp = (2.0 * u1 * u1 * u1) / (1.0 + 2.0 * u1 * u1 * u1);

    /* Deduplicate kept polynomials by simple 64-bit hash + exact mw compare (keep up to 2 per distinct mw). */
    int *poly_counts = (int *)calloc((size_t)max_keep, sizeof(int));
    int (*seen_mw)[13] = (int (*)[13])calloc((size_t)max_keep, sizeof(int[13]));
    int n_polys = 0;

    /* Always evaluate seed 0: (H^perp)^4 in RREF. */
    {
        uint8_t H0[48];
        memset(H0, 0, 48);
        H0[0] = 1; H0[4] = 2; H0[5] = 3;
        H0[n + 1] = 1; H0[n + 6] = 2; H0[n + 7] = 3;
        H0[2 * n + 2] = 1; H0[2 * n + 8] = 2; H0[2 * n + 9] = 3;
        H0[3 * n + 3] = 1; H0[3 * n + 10] = 2; H0[3 * n + 11] = 3;
        if (is_tight_c4(H0, coefs, total)) {
            int mw[13], R[7], wt3 = 0, rbad = 0;
            double mu = 0.0;
            eval_code_n12_c4(H0, coefs, total, mw, &wt3, R, &rbad, &mu, u1);
            memcpy(H_out, H0, 48);
            memcpy(mw_out, mw, 13 * sizeof(int));
            memcpy(R_out, R, 7 * sizeof(int));
            wt3_perp_out[0] = wt3;
            mu_out[0] = mu;
            memcpy(seen_mw[0], mw, 13 * sizeof(int));
            poly_counts[0] = 1;
            n_polys = 1;
            n_keep = 1;
            total_tight = 1;
        }
    }

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x56a356a3ULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL);
        int l_tested = 0, l_tight = 0, l_rbad = 0, l_rpos = 0, l_ru1 = 0, l_e1 = 0, l_mlt = 0;
        uint8_t H[48], cand[48];
        int mw[13], R[7], wt3 = 0, rbad = 0;
        double mu = 0.0;

        #pragma omp for schedule(dynamic, 1)
        for (int wi = 0; wi < n_walks; wi++) {
            /* Initialize H from (H^perp)^4 with family-specific random twists. */
            memset(H, 0, 48);
            H[0] = 1; H[4] = 2; H[5] = 3;
            H[n + 1] = 1; H[n + 6] = 2; H[n + 7] = 3;
            H[2 * n + 2] = 1; H[2 * n + 8] = 2; H[2 * n + 9] = 3;
            H[3 * n + 3] = 1; H[3 * n + 10] = 2; H[3 * n + 11] = 3;

            int fam = wi % 5;
            if (fam == 0) {
                /* Paired upper-triangular twists preserving rowspace wt-3 pairing */
                for (int r = 0; r < 3; r++) {
                    for (int blk = r + 1; blk < 4; blk++) {
                        uint8_t v = (uint8_t)(smix64(&rng) % 7);
                        H[r * n + 4 + 2 * blk] = v;
                        H[r * n + 4 + 2 * blk + 1] = v;
                    }
                }
            } else if (fam == 1) {
                /* Independent upper-triangular twists */
                for (int r = 0; r < 3; r++) {
                    for (int col = 4 + 2 * (r + 1); col < 12; col++) {
                        if ((smix64(&rng) % 3) == 0) H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                    }
                }
            } else if (fam == 2) {
                /* Paired + sparse lower-triangular twists */
                for (int r = 0; r < 4; r++) {
                    for (int blk = 0; blk < 4; blk++) {
                        if (blk == r) continue;
                        if ((smix64(&rng) % 4) == 0) {
                            uint8_t v = (uint8_t)(smix64(&rng) % 7);
                            H[r * n + 4 + 2 * blk] = v;
                            H[r * n + 4 + 2 * blk + 1] = v;
                        }
                    }
                }
            } else if (fam == 3) {
                /* Unpaired random sparse perturbations on non-pivot columns */
                for (int k = 0; k < 6; k++) {
                    int r = (int)(smix64(&rng) % 4);
                    int col = 4 + (int)(smix64(&rng) % 8);
                    H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                }
            } else {
                /* Mix block columns with different scales (2,3) -> (1,6)/(4,5) etc. */
                for (int r = 0; r < 4; r++) {
                    int sc = 1 + (int)(smix64(&rng) % 6);
                    H[r * n + 4 + 2 * r] = (uint8_t)((2 * sc) % 7);
                    H[r * n + 4 + 2 * r + 1] = (uint8_t)((3 * sc) % 7);
                }
                for (int k = 0; k < 4; k++) {
                    int r = (int)(smix64(&rng) % 4);
                    int col = 4 + (int)(smix64(&rng) % 8);
                    H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                }
            }

            if (!is_tight_c4(H, coefs, total)) {
                /* Fallback to clean (H^perp)^4 and walk from there. */
                memset(H, 0, 48);
                H[0] = 1; H[4] = 2; H[5] = 3;
                H[n + 1] = 1; H[n + 6] = 2; H[n + 7] = 3;
                H[2 * n + 2] = 1; H[2 * n + 8] = 2; H[2 * n + 9] = 3;
                H[3 * n + 3] = 1; H[3 * n + 10] = 2; H[3 * n + 11] = 3;
            }

            double best_score = 1e9;
            int eval_cnt = 0;
            for (int st = 0; st < steps_per_walk; st++) {
                memcpy(cand, H, 48);
                int nflips = 1 + (int)(smix64(&rng) % 2);
                for (int f = 0; f < nflips; f++) {
                    int r = (int)(smix64(&rng) % 4);
                    int col = 4 + (int)(smix64(&rng) % 8);
                    cand[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                }
                l_tested++;
                if (!is_tight_c4(cand, coefs, total)) continue;
                l_tight++;
                memcpy(H, cand, 48);

                /* Evaluate full 3^12 cube periodically or when diverse enough. */
                if ((st % 3) != 0 && eval_cnt >= 3) continue;
                eval_cnt++;
                eval_code_n12_c4(H, coefs, total, mw, &wt3, R, &rbad, &mu, u1);
                if (rbad) l_rbad++;
                int has_pos = 0;
                int max_r = -1000000000;
                double ru1 = 0.0, pw = 1.0;
                for (int i = 0; i < 7; i++) {
                    if (R[i] > 0) has_pos = 1;
                    if (R[i] > max_r) max_r = R[i];
                    ru1 += (double)R[i] * pw;
                    pw *= u1;
                }
                int e1 = 0;
                for (int w = 0; w <= 12; w++) e1 += mw[w];
                if (has_pos) l_rpos++;
                if (ru1 > 1e-11) l_ru1++;
                if (e1 < 81) l_e1++;
                if (mu < mu_hp - 1e-11) l_mlt++;

                /* Keep record if anomaly, new poly, or under per-poly cap. */
                int anomaly = (rbad || has_pos || ru1 > 1e-11 || e1 < 81 || mu < mu_hp - 1e-11);
                int want = anomaly;
                if (!want) {
                    int cur_k;
                    #pragma omp atomic read
                    cur_k = n_keep;
                    if (cur_k < max_keep) want = 1;
                }
                if (want) {
                    #pragma omp critical
                    {
                        int p_idx = -1;
                        for (int pi = 0; pi < n_polys; pi++) {
                            if (memcmp(seen_mw[pi], mw, 13 * sizeof(int)) == 0) { p_idx = pi; break; }
                        }
                        int do_store = 0;
                        if (anomaly && n_keep < max_keep) {
                            do_store = 1;
                        } else if (p_idx < 0 && n_keep < max_keep) {
                            if (n_polys < max_keep) {
                                p_idx = n_polys++;
                                memcpy(seen_mw[p_idx], mw, 13 * sizeof(int));
                                poly_counts[p_idx] = 1;
                            }
                            do_store = 1;
                        } else if (p_idx >= 0 && poly_counts[p_idx] < 3 && n_keep < max_keep) {
                            poly_counts[p_idx]++;
                            do_store = 1;
                        }
                        if (do_store) {
                            int slot = n_keep++;
                            memcpy(H_out + (size_t)slot * 48, H, 48);
                            memcpy(mw_out + (size_t)slot * 13, mw, 13 * sizeof(int));
                            memcpy(R_out + (size_t)slot * 7, R, 7 * sizeof(int));
                            wt3_perp_out[slot] = wt3;
                            mu_out[slot] = mu;
                        }
                    }
                }
                /* Mild greedy steering on alternating walks toward higher max_r or lower mu. */
                double sc = (wi & 1) ? mu : (-(double)max_r + 0.01 * (double)e1);
                if (sc < best_score) best_score = sc;
            }
        }
        #pragma omp critical
        {
            total_tested += l_tested;
            total_tight += l_tight;
            total_rem_bad += l_rbad;
            total_R_pos_coef += l_rpos;
            total_R_u1_pos += l_ru1;
            total_E1_lt_81 += l_e1;
            total_mu_lt_hp += l_mlt;
        }
    }

    stats_out[0] = total_tested;
    stats_out[1] = total_tight;
    stats_out[2] = n_polys;
    stats_out[3] = total_rem_bad;
    stats_out[4] = total_R_pos_coef;
    stats_out[5] = total_R_u1_pos;
    stats_out[6] = total_E1_lt_81;
    stats_out[7] = total_mu_lt_hp;
    *n_found_out = n_keep;
    free(seen_mw);
    free(poly_counts);
    free(coefs);
}

/* Enumerate ALL canonical tight n=7, c=2 codes and compute exact mw[0..7] (3^7=2,187 cube). */
void enum_all_n7_c2_tight(int max_out, int *mw_out, int *n_out, int *n_bad_rem_out, int *n_e1_lt27_out) {
    int pairs_a[25], pairs_b[25], np = 0;
    pairs_a[np] = 0; pairs_b[np] = 0; np++;
    for (int b = 1; b <= 3; b++) { pairs_a[np] = 0; pairs_b[np] = b; np++; }
    for (int a = 1; a <= 3; a++) for (int b = 0; b < 7; b++) { pairs_a[np] = a; pairs_b[np] = b; np++; }
    int cfs_a[24], cfs_b[24], nc = 0;
    for (int b = 1; b <= 3; b++) { cfs_a[nc] = 0; cfs_b[nc] = b; nc++; }
    for (int a = 1; a <= 3; a++) for (int b = 0; b < 7; b++) { cfs_a[nc] = a; cfs_b[nc] = b; nc++; }

    /* Prebuild 3^7 = 2,187 cube */
    int8_t cube[2187][7];
    int cwt[2187];
    for (int idx = 0; idx < 2187; idx++) {
        int tmp = idx, wt = 0;
        for (int j = 0; j < 7; j++) {
            int r = tmp % 3; tmp /= 3;
            int8_t v = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
            cube[idx][j] = v;
            if (v) wt++;
        }
        cwt[idx] = wt;
    }

    int cnt = 0, bad_rem = 0, e1_lt = 0;
    static const int base7[8] = {1, 2, 0, 4, 8, 0, 4, 8}; /* (1+2s)(1+2s^3)^2 */
    for (int i0 = 0; i0 < 25; i0++)
    for (int i1 = i0; i1 < 25; i1++)
    for (int i2 = i1; i2 < 25; i2++)
    for (int i3 = i2; i3 < 25; i3++)
    for (int i4 = i3; i4 < 25; i4++) {
        int h0[7] = {1, 0, pairs_a[i0], pairs_a[i1], pairs_a[i2], pairs_a[i3], pairs_a[i4]};
        int h1[7] = {0, 1, pairs_b[i0], pairs_b[i1], pairs_b[i2], pairs_b[i3], pairs_b[i4]};
        int ok = 1;
        for (int ci = 0; ci < nc; ci++) {
            int c0 = cfs_a[ci], c1 = cfs_b[ci], has3 = 0;
            for (int j = 0; j < 7; j++) {
                int r = (c0 * h0[j] + c1 * h1[j]) % 7;
                if (r == 3 || r == 4) { has3 = 1; break; }
            }
            if (!has3) { ok = 0; break; }
        }
        if (!ok) continue;
        int mw[8] = {0};
        for (int idx = 0; idx < 2187; idx++) {
            int s0 = 0, s1 = 0;
            for (int j = 0; j < 7; j++) {
                s0 += cube[idx][j] * h0[j];
                s1 += cube[idx][j] * h1[j];
            }
            if ((s0 % 7) == 0 && (s1 % 7) == 0) mw[cwt[idx]]++;
        }
        int e1 = 0;
        for (int w = 0; w <= 7; w++) e1 += mw[w];
        if (e1 < 27) e1_lt++;
        int rem[8];
        for (int w = 0; w <= 7; w++) rem[w] = mw[w] - base7[w];
        for (int w = 7; w >= 3; w--) {
            int coef = rem[w];
            rem[w - 3] -= coef;
            rem[w - 2] += coef;
            rem[w - 1] += 2 * coef;
            rem[w]     -= coef;
        }
        if (rem[0] != 0 || rem[1] != 0 || rem[2] != 0) bad_rem++;
        if (cnt < max_out) {
            for (int w = 0; w <= 7; w++) mw_out[cnt * 8 + w] = mw[w];
        }
        cnt++;
    }
    *n_out = cnt;
    *n_bad_rem_out = bad_rem;
    *n_e1_lt27_out = e1_lt;
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m56a_tmp.c"
    sp = tmp_dir / "_m56a_tmp.so"
    cp.write_text(C_M56A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.collect_n12_c4_codes.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.enum_all_n7_c2_tight.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    return lib


def pow_u1(w: int) -> list[int]:
    v = [1, 0, 0]
    for _ in range(w):
        v = [-v[2], v[0] + v[2], v[1] + 2 * v[2]]
    return v


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def poly_div_p(poly: list[int]) -> tuple[list[int], list[int]]:
    p = [1, -1, -2, 1]
    rem = list(poly)
    if len(rem) <= 3:
        return [0], rem
    q = [0] * (len(rem) - 3)
    for i in range(len(rem) - 1, 2, -1):
        coef = rem[i]
        q[i - 3] = coef
        for j in range(4):
            rem[i - 3 + j] -= coef * p[j]
    return q, rem[:3]


def exact_u1_decimal() -> Decimal:
    # Solve p(s) = s^3 - 2s^2 - s + 1 = 0 near 0.554958132 by Newton in 50-digit Decimal.
    s = Decimal("0.5549581320873712")
    for _ in range(15):
        f = s * s * s - Decimal(2) * s * s - s + Decimal(1)
        df = Decimal(3) * s * s - Decimal(4) * s - Decimal(1)
        s = s - f / df
    return s


def simplex_exact(
    c_obj: list[Fraction],
    A_eq: list[list[Fraction]],
    b_eq: list[Fraction],
    A_ge: list[list[Fraction]],
    b_ge: list[Fraction],
    A_le: list[list[Fraction]],
    b_le: list[Fraction],
) -> tuple[str, Fraction | None, list[Fraction] | None]:
    """Exact two-phase Fraction simplex (Bland's rule) minimizing sum c_obj[j]*x[j] over x >= 0."""
    n = len(c_obj)
    n_ge = len(A_ge)
    n_le = len(A_le)
    n_slack = n_ge + n_le
    rows: list[list[Fraction]] = []
    rhs: list[Fraction] = []
    for row, b in zip(A_eq, b_eq):
        ext = list(row) + [Fraction(0)] * n_slack
        if b < 0:
            rows.append([-v for v in ext])
            rhs.append(-b)
        else:
            rows.append(ext)
            rhs.append(b)
    for idx, (row, b) in enumerate(zip(A_ge, b_ge)):
        ext = list(row) + [Fraction(0)] * n_slack
        ext[n + idx] = Fraction(-1)
        if b < 0:
            rows.append([-v for v in ext])
            rhs.append(-b)
        else:
            rows.append(ext)
            rhs.append(b)
    for idx, (row, b) in enumerate(zip(A_le, b_le)):
        ext = list(row) + [Fraction(0)] * n_slack
        ext[n + n_ge + idx] = Fraction(1)
        if b < 0:
            rows.append([-v for v in ext])
            rhs.append(-b)
        else:
            rows.append(ext)
            rhs.append(b)

    m = len(rows)
    n_tot = n + n_slack
    # Phase I: add artificial variables for every row.
    tab: list[list[Fraction]] = []
    basis: list[int] = []
    for i in range(m):
        art = [Fraction(0)] * m
        art[i] = Fraction(1)
        tab.append(rows[i] + art + [rhs[i]])
        basis.append(n_tot + i)
    w_tot = n_tot + m

    def pivot(pr: int, pc: int) -> None:
        piv = tab[pr][pc]
        row_p = tab[pr]
        for j in range(len(row_p)):
            row_p[j] /= piv
        for i in range(len(tab)):
            if i == pr:
                continue
            fac = tab[i][pc]
            if fac != 0:
                ri = tab[i]
                for j in range(len(row_p)):
                    ri[j] -= fac * row_p[j]
        basis[pr] = pc

    def run_obj(obj_row: list[Fraction], max_col: int) -> str:
        tab.append(obj_row)
        obj_i = len(tab) - 1
        while True:
            enter = -1
            for j in range(max_col):
                if tab[obj_i][j] < 0:
                    enter = j
                    break
            if enter < 0:
                tab.pop()
                return "optimal"
            leave = -1
            best_ratio = None
            for i in range(m):
                a = tab[i][enter]
                if a > 0:
                    ratio = tab[i][-1] / a
                    if best_ratio is None or ratio < best_ratio or (ratio == best_ratio and basis[i] < basis[leave]):
                        best_ratio = ratio
                        leave = i
            if leave < 0:
                tab.pop()
                return "unbounded"
            pivot(leave, enter)

    # Phase I objective: minimize sum of artificials (min c^T x => row = c^T, subtract basic rows).
    obj1 = [Fraction(0)] * (w_tot + 1)
    for i in range(m):
        for j in range(n_tot):
            obj1[j] -= tab[i][j]
        obj1[-1] -= tab[i][-1]
    st1 = run_obj(obj1, w_tot)
    if st1 != "optimal":
        return "infeasible", None, None
    # Check artificial sum == 0
    art_val = sum(tab[i][-1] for i in range(m) if basis[i] >= n_tot)
    if art_val != 0:
        return "infeasible", None, None
    # Pivot out any degenerate artificial variables still in basis.
    for i in range(m):
        if basis[i] >= n_tot:
            pc = -1
            for j in range(n_tot):
                if tab[i][j] != 0:
                    pc = j
                    break
            if pc >= 0:
                pivot(i, pc)

    # Drop artificial columns.
    tab2 = [row[:n_tot] + [row[-1]] for row in tab]
    tab[:] = tab2

    obj2 = list(c_obj) + [Fraction(0)] * (n_slack + 1)
    for i in range(m):
        bcol = basis[i]
        if bcol < n_tot:
            cb = obj2[bcol]
            if cb != 0:
                for j in range(n_tot + 1):
                    obj2[j] -= cb * tab[i][j]
    st2 = run_obj(obj2, n_tot)
    if st2 != "optimal":
        return st2, None, None
    x = [Fraction(0)] * n
    for i in range(m):
        if basis[i] < n:
            x[basis[i]] = tab[i][-1]
    val = sum(c_obj[j] * x[j] for j in range(n))
    return "optimal", val, x


def solve_lp_variants(c: int, u1_dec: Decimal) -> dict:
    n = 3 * c
    u1_f = float(u1_dec)
    E_u1 = (1.0 + 2.0 * u1_f ** 3) ** c
    mu_hp = (2.0 * u1_f ** 3) / (1.0 + 2.0 * u1_f ** 3)

    # Equality constraints: sum_{w=3}^n m_w * pow_u1(w)[k] = rhs[k]
    rhs = [0, 0, 0]
    for j in range(1, c + 1):
        coef = math.comb(c, j) * (2 ** (j - 1))
        pv = pow_u1(3 * j)
        for k in range(3):
            rhs[k] += coef * pv[k]
    ws = list(range(3, n + 1))
    nvar = len(ws)
    A_eq = [[Fraction(pow_u1(w)[k]) for w in ws] for k in range(3)]
    b_eq = [Fraction(rhs[k]) for k in range(3)]

    # Exact rational objective c_w = round(w * u1^w * 10^24) / 10^24
    scale = 10 ** 24
    c_obj = [Fraction(int((Decimal(w) * (u1_dec ** w) * scale).to_integral_value()), scale) for w in ws]

    def fmt(name: str, st: str, val: Fraction | None, x: list[Fraction] | None) -> dict:
        if st != "optimal" or x is None or val is None:
            return {"name": name, "status": st}
        # Evaluate true mu in 50-digit Decimal!
        E_dec = (Decimal(1) + Decimal(2) * (u1_dec ** 3)) ** c
        num_dec = sum(Decimal(2) * Decimal(ws[i]) * (Decimal(x[i].numerator) / Decimal(x[i].denominator)) * (u1_dec ** ws[i]) for i in range(nvar))
        mu_val = float(num_dec / (Decimal(n) * E_dec))
        e1_val = float(1 + 2 * sum(x))
        # Compute R_L(s) in float
        mw_f = [1.0, 0.0, 0.0] + [float(2 * v) for v in x]
        base = [1]
        for _ in range(c):
            base = poly_mul(base, [1, 0, 0, 2])
        diff = [mw_f[i] - base[i] for i in range(n + 1)]
        p = [1.0, -1.0, -2.0, 1.0]
        rem = list(diff)
        q = [0.0] * (n - 2)
        for i in range(n, 2, -1):
            coef = rem[i]
            q[i - 3] = coef
            for j in range(4):
                rem[i - 3 + j] -= coef * p[j]
        R_coef = [round(v, 6) for v in q[3:]]
        nz = {str(ws[i]): round(float(x[i]), 6) for i in range(nvar) if x[i] != 0}
        return {
            "name": name, "status": st,
            "min_mu": mu_val, "diff_vs_hp": mu_val - mu_hp,
            "E_1": round(e1_val, 6), "E_1_target": 3 ** c,
            "m_nonzero": nz, "R_coef": R_coef,
        }

    # LP-2: m_3 <= c
    row_m3 = [Fraction(1 if w == 3 else 0) for w in ws]
    st2, v2, x2 = simplex_exact(c_obj, A_eq, b_eq, [], [], [row_m3], [Fraction(c)])
    # LP-4: LP-2 + E_L(1) >= 3^c  <=>  sum m_w >= (3^c - 1) / 2
    row_e1 = [Fraction(2) for _ in ws]
    rhs_e1 = Fraction(3 ** c - 1)
    st4, v4, x4 = simplex_exact(c_obj, A_eq, b_eq, [row_e1], [rhs_e1], [row_m3], [Fraction(c)])
    # LP-5: LP-4 + E_L(-1/2) >= 0 + E_L(1/2) >= (8/7)^c
    row_mh = [Fraction(2) * (Fraction(-1, 2) ** w) for w in ws]
    rhs_mh = Fraction(-1)
    row_ph = [Fraction(2) * (Fraction(1, 2) ** w) for w in ws]
    rhs_ph = (Fraction(8, 7) ** c) - Fraction(1)
    st5, v5, x5 = simplex_exact(c_obj, A_eq, b_eq, [row_e1, row_mh, row_ph], [rhs_e1, rhs_mh, rhs_ph], [row_m3], [Fraction(c)])
    # LP-6: LP-5 + E_L(s) >= (1+2s)^n / 7^c for s in {-2/5, -1/5, 1/5, 2/5, 1/2}
    A_ge6 = [row_e1, row_mh, row_ph]
    b_ge6 = [rhs_e1, rhs_mh, rhs_ph]
    for s_frac in (Fraction(-2, 5), Fraction(-1, 5), Fraction(1, 5), Fraction(2, 5), Fraction(1, 2)):
        A_ge6.append([Fraction(2) * (s_frac ** w) for w in ws])
        b_ge6.append(((Fraction(1) + 2 * s_frac) ** n) / (Fraction(7) ** c) - Fraction(1))
    st6, v6, x6 = simplex_exact(c_obj, A_eq, b_eq, A_ge6, b_ge6, [row_m3], [Fraction(c)])

    # LP-4_no_m3: E_L(1) >= 3^c WITHOUT m_3 <= c!
    st4n, v4n, x4n = simplex_exact(c_obj, A_eq, b_eq, [row_e1], [rhs_e1], [], [])

    return {
        "n": n, "c": c,
        "LP2_m3_le_c": fmt("LP2_m3_le_c", st2, v2, x2),
        "LP4_e1_only": fmt("LP4_e1_only", st4n, v4n, x4n),
        "LP4_m3_and_e1": fmt("LP4_m3_and_e1", st4, v4, x4),
        "LP5_plus_half": fmt("LP5_plus_half", st5, v5, x5),
        "LP6_plus_macw_grid": fmt("LP6_plus_macw_grid", st6, v6, x6),
    }


def eval_macwilliams_rhs(H_rows: list[list[int]], s: float) -> float:
    c = len(H_rows)
    n = len(H_rows[0])
    fac = [1.0 + 2.0 * s * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    total = 0.0
    for cf in itertools.product(range(7), repeat=c):
        prod = 1.0
        for j in range(n):
            r = 0
            for i in range(c):
                r += cf[i] * H_rows[i][j]
            prod *= fac[r % 7]
        total += prod
    return total / (7.0 ** c)


def eval_primal_E(mw: list[int], s: float) -> float:
    return sum(mw[w] * (s ** w) for w in range(len(mw)))


def test_n6_nonlinear_fiber_twists(u1: float, mu_hp: float) -> dict:
    """Construct exact nonlinear u_1-tight sets I = bigsqcup_{x1 in H^perp} ({x1} x (H^perp + t(x1))) in F_7^6."""
    H1 = [1, 2, 3]
    hp = [p for p in itertools.product(range(7), repeat=3) if (p[0] + 2 * p[1] + 3 * p[2]) % 7 == 0]
    assert len(hp) == 49
    hp_idx = {p: i for i, p in enumerate(hp)}
    # Fast Lee-distance count between two 3-tuples when in {-1, 0, 1}^3
    lee_tab = [0, 1, 2, 3, 3, 2, 1]
    rng = random.Random(5604)

    def make_map(mode: int) -> list[tuple[int, int, int]]:
        if mode == 0:
            return [(0, 0, 0) for _ in range(49)]
        if mode == 1:
            return [((a * b) % 7, (a * a) % 7, (b * b) % 7) for a, b, _ in hp]
        if mode == 2:
            return [((a * a + b) % 7, (2 * a * b) % 7, (a * a * a) % 7) for a, b, _ in hp]
        if mode == 3:
            # 2-valued coset switch (non-linear binary twist!)
            return [(0, 0, 0) if (a < 3) else (1, 0, 0) for a, _, _ in hp]
        if mode == 4:
            # Binary switch along H^perp coset representative (0,0,1)
            return [(0, 0, 0) if ((a + b) % 2 == 0) else (0, 0, 1) for a, b, _ in hp]
        return [(rng.randrange(7), rng.randrange(7), rng.randrange(7)) for _ in range(49)]

    # Precompute pairwise diffs in hp that lie in {-1, 0, 1}^3
    hp_in_cube = []
    for i, x in enumerate(hp):
        for j, y in enumerate(hp):
            d = [lee_tab[(x[k] - y[k]) % 7] for k in range(3)]
            if max(d) <= 1:
                hp_in_cube.append((i, j, d[0] + d[1] + d[2]))
    # Precompute per-coset-shift d2 table: for shift delta in F_7^3, count pairs (x2, y2 in hp) with (x2 - y2 + delta) in {-1,0,1}^3!
    coset_wt_cache: dict[tuple[int, int, int], list[int]] = {}
    for d0, d1, d2 in itertools.product(range(7), repeat=3):
        cw = [0, 0, 0, 0]
        # Only depends on syndrome (d0 + 2*d1 + 3*d2) mod 7? Wait: (x2-y2) runs over hp (size 49) with multiplicity 49!
        # Since hp is a subgroup, x2 - y2 hits each z in hp exactly 49 times!
        for z in hp:
            a0 = lee_tab[(z[0] + d0) % 7]
            a1 = lee_tab[(z[1] + d1) % 7]
            a2 = lee_tab[(z[2] + d2) % 7]
            if a0 <= 1 and a1 <= 1 and a2 <= 1:
                cw[a0 + a1 + a2] += 1
        coset_wt_cache[(d0, d1, d2)] = cw

    rows = []
    n_modes = 20
    for mode in range(n_modes):
        tmap = make_map(mode)
        # Verify exact u_1-tightness analytically: for every (xi1, xi2) with N_3==0, !=0, q==0 identically by subgroup orthogonality!
        # Direct autocorrelation E_I(s) = (1/2401) sum_{x,y in I, x-y in {-1,0,1}^6} s^{|x-y|}:
        # Since |I| = 49^2 = 2401, for each pair (i, j) in hp_in_cube with wt1, shift delta = (tmap[i]-tmap[j]) mod 7 contributes 49 * coset_wt[delta][wt2]!
        mw_num = [0] * 7
        for i, j, w1 in hp_in_cube:
            delta = ((tmap[i][0] - tmap[j][0]) % 7, (tmap[i][1] - tmap[j][1]) % 7, (tmap[i][2] - tmap[j][2]) % 7)
            cw = coset_wt_cache[delta]
            for w2 in range(4):
                mw_num[w1 + w2] += cw[w2]
        # Note: each (i, j) already represents 49 pairs in block-2, and we divide by |I| = 49*49, so divide mw_num by 49!
        mw = [v / 49.0 for v in mw_num]
        e_u1 = sum(mw[w] * (u1 ** w) for w in range(7))
        target_u1 = (1.0 + 2.0 * u1 ** 3) ** 2
        e1 = sum(mw)
        mu = sum(w * mw[w] * (u1 ** w) for w in range(7)) / (6.0 * e_u1)
        rows.append({
            "mode": mode, "label": "prod_Hperp2" if mode == 0 else ("quad_1" if mode == 1 else ("cubic_2" if mode == 2 else ("bin_sw3" if mode == 3 else ("bin_sw4" if mode == 4 else f"rand_{mode}")))),
            "mw": [round(x, 6) for x in mw], "m1_half": round(mw[1] / 2.0, 6), "m2_half": round(mw[2] / 2.0, 6),
            "m3_half": round(mw[3] / 2.0, 6), "E_u1_err": abs(e_u1 - target_u1),
            "E_1": round(e1, 6), "mu_u1": mu, "diff_vs_hp": mu - mu_hp,
        })
    return {
        "n_tested": len(rows),
        "max_E_u1_err": max(r["E_u1_err"] for r in rows),
        "min_E1": min(r["E_1"] for r in rows),
        "min_mu": min(r["mu_u1"] for r in rows),
        "max_mu": max(r["mu_u1"] for r in rows),
        "rows_mu_lt_hp": sum(1 for r in rows if r["mu_u1"] < mu_hp - 1e-9),
        "rows_E1_lt_9": sum(1 for r in rows if r["E_1"] < 9.0 - 1e-9),
        "samples": rows[:10],
        "lowest_mu_row": min(rows, key=lambda r: r["mu_u1"]),
    }


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    u1_dec = exact_u1_decimal()
    u1 = float(u1_dec)
    p_deriv_u1 = 3.0 * u1 * u1 - 4.0 * u1 - 1.0
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # === 56-A1: MacWilliams Identity & Non-Tight E_L(1) >= 3^c Check ===
    print("=== 56-A1: MacWilliams Identity & Binary-Cube Cauchy-Schwarz ===", flush=True)
    test_s_vals = [-0.5, -0.25, 0.0, 0.25, 0.5, u1, 0.75, 1.0]
    # Exact algebraic check: (1+2s)^3 - 7*(1+2s^3) == -6*p(s)
    id_poly = [1, 6, 12, 8]
    id_diff = [id_poly[i] - 7 * ([1, 0, 0, 2][i]) for i in range(4)]
    assert id_diff == [-6, 6, 12, -6] == [-6 * v for v in [1, -1, -2, 1]]

    # Check MacWilliams on all 207 canonical tight n=6, c=2 codes
    pairs = [(0, 0)] + [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cfs2 = [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cube6 = list(itertools.product((-1, 0, 1), repeat=6))
    max_mw_err = 0.0
    n6_cs_viol = 0
    n6_e1_lt9_tight = 0
    n6_neg_viol = 0
    for comb in itertools.combinations_with_replacement(range(25), 4):
        H0 = [1, 0] + [pairs[k][0] for k in comb]
        H1 = [0, 1] + [pairs[k][1] for k in comb]
        if not all(any(((c0 * H0[j] + c1 * H1[j]) % 7) in (3, 4) for j in range(6)) for c0, c1 in cfs2):
            continue
        mw = [0] * 7
        for x in cube6:
            if sum(x[j] * H0[j] for j in range(6)) % 7 == 0 and sum(x[j] * H1[j] for j in range(6)) % 7 == 0:
                mw[sum(1 for v in x if v != 0)] += 1
        for s in test_s_vals:
            ep = eval_primal_E(mw, s)
            ed = eval_macwilliams_rhs([H0, H1], s)
            err = abs(ep - ed)
            if err > max_mw_err:
                max_mw_err = err
        if eval_primal_E(mw, 0.5) < (8.0 / 7.0) ** 2 - 1e-12:
            n6_cs_viol += 1
        if eval_primal_E(mw, -0.5) < -1e-12:
            n6_neg_viol += 1
        if sum(mw) < 9:
            n6_e1_lt9_tight += 1

    # Non-tight E_L(1) >= 3^c check:
    # n=3, c=1 exhaustive over projective F_7^3 (1,2,3.. etc., 57 lines)
    cube3 = list(itertools.product((-1, 0, 1), repeat=3))
    n3_min_e1 = 999
    n3_tested = 0
    for a in (0, 1):
        for b in range(7):
            for cc in range(7):
                if a == 0 and b == 0 and cc == 0:
                    continue
                if a == 0 and b > 1:
                    continue
                if a == 0 and b == 0 and cc != 1:
                    continue
                e1 = sum(1 for x in cube3 if (a * x[0] + b * x[1] + cc * x[2]) % 7 == 0)
                n3_tested += 1
                if e1 < n3_min_e1:
                    n3_min_e1 = e1

    # n=6, c=2 random non-tight codes (3,000 full-rank 2x6 matrices over F_7)
    rng = random.Random(5601)
    n6_nt_lt9 = 0
    n6_nt_min_e1 = 999
    n6_nt_tested = 2000
    n6_nt_example = None
    for _ in range(n6_nt_tested):
        H0 = [1, 0] + [rng.randrange(7) for _ in range(4)]
        H1 = [0, 1] + [rng.randrange(7) for _ in range(4)]
        e1 = sum(1 for x in cube6 if sum(x[j] * H0[j] for j in range(6)) % 7 == 0 and sum(x[j] * H1[j] for j in range(6)) % 7 == 0)
        if e1 < 9:
            n6_nt_lt9 += 1
            if n6_nt_example is None:
                n6_nt_example = {"H": [H0, H1], "E_1": e1}
        if e1 < n6_nt_min_e1:
            n6_nt_min_e1 = e1

    print(
        f"  MacWilliams max_err={max_mw_err:.2e} | n6 tight CS_viol={n6_cs_viol} neg_viol={n6_neg_viol} E1<9={n6_e1_lt9_tight} | "
        f"n3 all min_E1={n3_min_e1} (/{n3_tested}) | n6 non-tight min_E1={n6_nt_min_e1} (<9: {n6_nt_lt9}/{n6_nt_tested})",
        flush=True,
    )

    # === 56-A2: Exact Fraction Simplex LP Closure Tests (n = 6, 9, 12, 15) ===
    print("\n=== 56-A2: Exact Fraction Simplex LP Closure (n = 6, 9, 12, 15) ===", flush=True)
    lp_results = []
    for c in (2, 3, 4, 5):
        t_lp = time.time()
        res = solve_lp_variants(c, u1_dec)
        res["elapsed_s"] = round(time.time() - t_lp, 3)
        lp_results.append(res)
        print(
            f"  n={3*c:2d} c={c} ({res['elapsed_s']:.2f}s): "
            f"LP2={res['LP2_m3_le_c']['min_mu']:.6f} | "
            f"LP4(e1)={res['LP4_e1_only']['min_mu']:.6f} | "
            f"LP4(m3+e1)={res['LP4_m3_and_e1']['min_mu']:.6f} | "
            f"LP5(+half)={res['LP5_plus_half']['min_mu']:.6f} | "
            f"LP6(+grid)={res['LP6_plus_macw_grid']['min_mu']:.6f}",
            flush=True,
        )

    # === 56-A3: Exact n = 12, c = 4 Tight Linear Code Census (wick 32c C99) ===
    print("\n=== 56-A3: Exact n=12, c=4 Tight Linear Code Census (3^12=531,441 cube) ===", flush=True)
    max_keep = 500
    H_buf = np.zeros(max_keep * 48, dtype=np.uint8)
    mw_buf = np.zeros(max_keep * 13, dtype=np.int32)
    R_buf = np.zeros(max_keep * 7, dtype=np.int32)
    wt3_buf = np.zeros(max_keep, dtype=np.int32)
    mu_buf = np.zeros(max_keep, dtype=np.float64)
    stats_buf = np.zeros(8, dtype=np.int32)
    n_found = ctypes.c_int(0)
    t_c = time.time()
    lib.collect_n12_c4_codes(
        640, 24, max_keep, n_threads, u1,
        H_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        mw_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        R_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        wt3_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        mu_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        stats_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        ctypes.byref(n_found),
    )
    nf12 = n_found.value
    dt_c = time.time() - t_c
    poly12: dict[tuple[int, ...], dict] = {}
    max_m3_12 = 0
    min_e1_12 = 10 ** 9
    min_mu_12 = 1e9
    r_all_nonpos_12 = 0
    r_u1_nonpos_12 = 0
    pos_coef_examples = []
    for idx in range(nf12):
        mw = [int(mw_buf[idx * 13 + w]) for w in range(13)]
        R = [int(R_buf[idx * 7 + k]) for k in range(7)]
        mu = float(mu_buf[idx])
        wt3p = int(wt3_buf[idx])
        e1 = sum(mw)
        m3_half = mw[3] // 2
        if m3_half > max_m3_12:
            max_m3_12 = m3_half
        if e1 < min_e1_12:
            min_e1_12 = e1
        if mu < min_mu_12:
            min_mu_12 = mu
        all_np = all(v <= 0 for v in R)
        ru1 = sum(R[k] * (u1 ** k) for k in range(7))
        if all_np:
            r_all_nonpos_12 += 1
        elif len(pos_coef_examples) < 5:
            pos_coef_examples.append({"mw": mw, "R_coef": R, "R_u1": ru1, "mu_u1": mu, "E_1": e1, "wt3_perp": wt3p})
        if ru1 <= 1e-11:
            r_u1_nonpos_12 += 1
        pk = tuple(mw)
        if pk not in poly12:
            poly12[pk] = {
                "mw": mw, "m3": m3_half, "E_1": e1, "R_coef": R, "R_u1": ru1, "mu_u1": mu,
                "all_R_nonpos": all_np, "wt3_perp": wt3p,
                "H": [[int(H_buf[idx * 48 + r * 12 + col]) for col in range(12)] for r in range(4)],
            }
    poly12_list = sorted(poly12.values(), key=lambda x: (x["mu_u1"], x["wt3_perp"]))
    print(
        f"  n=12 c=4 ({dt_c:.2f}s): tested={int(stats_buf[0])}, tight_hits={int(stats_buf[1])}, kept={nf12}, "
        f"distinct_polys={len(poly12_list)}, rem_bad={int(stats_buf[3])}, "
        f"R_pos_coef_hits={int(stats_buf[4])}, R_u1_pos_hits={int(stats_buf[5])}, "
        f"E1<81_hits={int(stats_buf[6])}, mu<hp_hits={int(stats_buf[7])} | "
        f"max_m3={max_m3_12}, min_E1={min_e1_12}, min_mu={min_mu_12:.8f} (hp={mu_hp:.8f})",
        flush=True,
    )
    for row in poly12_list[:10]:
        print(f"    mu={row['mu_u1']:.6f} m3={row['m3']} E1={row['E_1']:3d} wt3p={row['wt3_perp']:2d} np={row['all_R_nonpos']} R={row['R_coef']}", flush=True)

    # === 56-A4: Exact n=7, c=2 Exhaustive Tight Codes (5,247) & n=6 Nonlinear Fiber-Twists ===
    print("\n=== 56-A4: Exhaustive n=7, c=2 Tight Codes & n=6 Nonlinear Fiber-Twists ===", flush=True)
    max7 = 6000
    mw7_buf = np.zeros(max7 * 8, dtype=np.int32)
    n7_out = ctypes.c_int(0)
    n7_bad_rem = ctypes.c_int(0)
    n7_e1_lt27 = ctypes.c_int(0)
    lib.enum_all_n7_c2_tight(max7, mw7_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                             ctypes.byref(n7_out), ctypes.byref(n7_bad_rem), ctypes.byref(n7_e1_lt27))
    nf7 = n7_out.value
    base7 = [1, 2, 0, 4, 8, 0, 4, 8]
    poly7 = Counter()
    r7_all_nonpos = 0
    r7_u1_nonpos = 0
    min_mu7 = 1e9
    min_e1_7 = 10 ** 9
    poly7_ex: dict[tuple[int, ...], dict] = {}
    for i in range(nf7):
        mw = [int(mw7_buf[i * 8 + w]) for w in range(8)]
        pk = tuple(mw)
        poly7[pk] += 1
        e1 = sum(mw)
        if e1 < min_e1_7:
            min_e1_7 = e1
        diff = [mw[w] - base7[w] for w in range(8)]
        q, rem = poly_div_p(diff)
        assert rem == [0, 0, 0]
        R = q[1:]  # skip s^0 if 0
        if all(v <= 0 for v in R):
            r7_all_nonpos += 1
        if sum(q[k] * (u1 ** k) for k in range(len(q))) <= 1e-11:
            r7_u1_nonpos += 1
        eu = sum(mw[w] * (u1 ** w) for w in range(8))
        mu7 = sum(w * mw[w] * (u1 ** w) for w in range(8)) / (7.0 * eu)
        if mu7 < min_mu7:
            min_mu7 = mu7
        if pk not in poly7_ex:
            poly7_ex[pk] = {"mw": mw, "E_1": e1, "q_coef": q, "mu_u1": mu7}
    mu_prod_n7 = (6.0 * (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3) + (2.0 * u1) / (1.0 + 2.0 * u1)) / 7.0
    print(
        f"  n=7 c=2: total={nf7}, bad_rem={n7_bad_rem.value}, E1<27={n7_e1_lt27.value}, min_E1={min_e1_7}, "
        f"q_u1<=0={r7_u1_nonpos}/{nf7}, all_q<=0={r7_all_nonpos}/{nf7}, distinct_polys={len(poly7_ex)}, "
        f"min_mu={min_mu7:.8f} (prod (H^perp)^2xV1={mu_prod_n7:.8f})",
        flush=True,
    )

    nl_res = test_n6_nonlinear_fiber_twists(u1, mu_hp)
    print(
        f"  n=6 NL fiber-twists: tested={nl_res['n_tested']}, max_E_u1_err={nl_res['max_E_u1_err']:.2e}, "
        f"min_E1={nl_res['min_E1']:.4f} (<9: {nl_res['rows_E1_lt_9']}), "
        f"min_mu={nl_res['min_mu']:.8f} (<hp: {nl_res['rows_mu_lt_hp']})",
        flush=True,
    )

    out = {
        "move": "56-A",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": round(time.time() - t0, 3),
        "constants": {"u1": u1, "p_deriv_u1": p_deriv_u1, "mu_hp": mu_hp, "mu_prod_n7": mu_prod_n7},
        "m56_a1_macwilliams": {
            "identity_exact": True,
            "n6_tight_max_mw_err": max_mw_err,
            "n6_tight_cs_viol": n6_cs_viol,
            "n6_tight_neg_viol": n6_neg_viol,
            "n6_tight_e1_lt_9": n6_e1_lt9_tight,
            "n3_all_tested": n3_tested,
            "n3_all_min_e1": n3_min_e1,
            "n6_nontight_tested": n6_nt_tested,
            "n6_nontight_min_e1": n6_nt_min_e1,
            "n6_nontight_lt_9": n6_nt_lt9,
            "n6_nontight_example": n6_nt_example,
        },
        "m56_a2_exact_lp": lp_results,
        "m56_a3_n12_c4": {
            "total_tested": int(stats_buf[0]),
            "total_tight_hits": int(stats_buf[1]),
            "n_kept": nf12,
            "n_distinct_polys": len(poly12_list),
            "rem_bad": int(stats_buf[3]),
            "R_pos_coef_hits": int(stats_buf[4]),
            "R_u1_pos_hits": int(stats_buf[5]),
            "E1_lt_81_hits": int(stats_buf[6]),
            "mu_lt_hp_hits": int(stats_buf[7]),
            "kept_all_R_nonpos": r_all_nonpos_12,
            "kept_R_u1_nonpos": r_u1_nonpos_12,
            "max_m3": max_m3_12,
            "min_E1": min_e1_12,
            "min_mu": min_mu_12,
            "pos_coef_examples": pos_coef_examples,
            "top_15_polys": poly12_list[:15],
        },
        "m56_a4_n7_c2": {
            "total": nf7,
            "bad_rem": n7_bad_rem.value,
            "e1_lt_27": n7_e1_lt27.value,
            "min_E1": min_e1_7,
            "q_u1_nonpos": r7_u1_nonpos,
            "all_q_nonpos": r7_all_nonpos,
            "distinct_polys": len(poly7_ex),
            "min_mu": min_mu7,
            "top_8_polys": sorted(poly7_ex.values(), key=lambda x: x["mu_u1"])[:8],
        },
        "m56_a4_n6_nonlinear_twists": nl_res,
        "verdict": {
            "t1c1_n12_holds": bool(int(stats_buf[7]) == 0 and min_mu_12 >= mu_hp - 1e-9),
            "conj_55a2_all_R_nonpos_n12": bool(int(stats_buf[4]) == 0),
            "e1_ge_81_n12": bool(int(stats_buf[6]) == 0),
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 56-A saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s | verdict={out['verdict']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
