#!/usr/bin/env python3
r"""Move 57-A (wick 32c CPU): Exact MacWilliams Line Formula for s^3 R_L(s), r_k<=0 LP Closure,
n=15 c=5 Meet-in-the-Middle Tight Census (3^8 + 3^7), & n=6 Nonlinear Fiber-Twist Quotients.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers (pure exact Fraction simplex).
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
OUT_PATH = HERE / "m57a_out.json"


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


C_M57A_SRC = r"""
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

/* Precompute 7^5 = 16807 coef tuples (c0..c4) for dual space check. */
static uint8_t *build_coefs5(int total) {
    uint8_t *cf = (uint8_t *)malloc((size_t)total * 5);
    for (int idx = 0; idx < total; idx++) {
        int tmp = idx;
        for (int i = 0; i < 5; i++) { cf[idx * 5 + i] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    return cf;
}

/* Return 1 iff every nonzero vector in rowspace(H) (5x15 over F_7) has >= 1 coord in {3,4}. */
static int is_tight_c5(const uint8_t *H, const uint8_t *coefs, int total) {
    const int n = 15;
    for (int idx = 1; idx < total; idx++) {
        const uint8_t *cf = coefs + idx * 5;
        int has3 = 0;
        for (int j = 0; j < n; j++) {
            int r = (cf[0] * H[j] + cf[1] * H[n + j] + cf[2] * H[2 * n + j]
                   + cf[3] * H[3 * n + j] + cf[4] * H[4 * n + j]) % 7;
            if (r == 3 || r == 4) { has3 = 1; break; }
        }
        if (!has3) return 0;
    }
    return 1;
}

/* Direct brute-force 3^15 = 14,348,907 recursion (used ONLY for self-check!). */
static void brute_cube15_rec(
    int j, int wt, int s0, int s1, int s2, int s3, int s4,
    const uint8_t *h0, const uint8_t *h1, const uint8_t *h2, const uint8_t *h3, const uint8_t *h4,
    int *mw
) {
    if (j == 15) {
        if (s0 == 0 && s1 == 0 && s2 == 0 && s3 == 0 && s4 == 0) mw[wt]++;
        return;
    }
    brute_cube15_rec(j + 1, wt, s0, s1, s2, s3, s4, h0, h1, h2, h3, h4, mw);
    int a0 = s0 + h0[j]; if (a0 >= 7) a0 -= 7;
    int a1 = s1 + h1[j]; if (a1 >= 7) a1 -= 7;
    int a2 = s2 + h2[j]; if (a2 >= 7) a2 -= 7;
    int a3 = s3 + h3[j]; if (a3 >= 7) a3 -= 7;
    int a4 = s4 + h4[j]; if (a4 >= 7) a4 -= 7;
    brute_cube15_rec(j + 1, wt + 1, a0, a1, a2, a3, a4, h0, h1, h2, h3, h4, mw);
    int b0 = s0 - h0[j]; if (b0 < 0) b0 += 7;
    int b1 = s1 - h1[j]; if (b1 < 0) b1 += 7;
    int b2 = s2 - h2[j]; if (b2 < 0) b2 += 7;
    int b3 = s3 - h3[j]; if (b3 < 0) b3 += 7;
    int b4 = s4 - h4[j]; if (b4 < 0) b4 += 7;
    brute_cube15_rec(j + 1, wt + 1, b0, b1, b2, b3, b4, h0, h1, h2, h3, h4, mw);
}

/* Meet-in-the-middle 3^8 (6,561) + 3^7 (2,187) exact cube enumeration for n=15, c=5. */
static void mitm_left_rec(
    int j, int wt, int s0, int s1, int s2, int s3, int s4,
    const uint8_t *h0, const uint8_t *h1, const uint8_t *h2, const uint8_t *h3, const uint8_t *h4,
    int *cnt_L
) {
    if (j == 8) {
        int syn = (((s0 * 7 + s1) * 7 + s2) * 7 + s3) * 7 + s4;
        cnt_L[syn * 9 + wt]++;
        return;
    }
    mitm_left_rec(j + 1, wt, s0, s1, s2, s3, s4, h0, h1, h2, h3, h4, cnt_L);
    int a0 = s0 + h0[j]; if (a0 >= 7) a0 -= 7;
    int a1 = s1 + h1[j]; if (a1 >= 7) a1 -= 7;
    int a2 = s2 + h2[j]; if (a2 >= 7) a2 -= 7;
    int a3 = s3 + h3[j]; if (a3 >= 7) a3 -= 7;
    int a4 = s4 + h4[j]; if (a4 >= 7) a4 -= 7;
    mitm_left_rec(j + 1, wt + 1, a0, a1, a2, a3, a4, h0, h1, h2, h3, h4, cnt_L);
    int b0 = s0 - h0[j]; if (b0 < 0) b0 += 7;
    int b1 = s1 - h1[j]; if (b1 < 0) b1 += 7;
    int b2 = s2 - h2[j]; if (b2 < 0) b2 += 7;
    int b3 = s3 - h3[j]; if (b3 < 0) b3 += 7;
    int b4 = s4 - h4[j]; if (b4 < 0) b4 += 7;
    mitm_left_rec(j + 1, wt + 1, b0, b1, b2, b3, b4, h0, h1, h2, h3, h4, cnt_L);
}

static void mitm_right_rec(
    int j, int wtR, int s0, int s1, int s2, int s3, int s4,
    const uint8_t *h0, const uint8_t *h1, const uint8_t *h2, const uint8_t *h3, const uint8_t *h4,
    const int *cnt_L, int *mw
) {
    if (j == 15) {
        int c0 = s0 ? (7 - s0) : 0;
        int c1 = s1 ? (7 - s1) : 0;
        int c2 = s2 ? (7 - s2) : 0;
        int c3 = s3 ? (7 - s3) : 0;
        int c4 = s4 ? (7 - s4) : 0;
        int csyn = (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
        const int *row = cnt_L + csyn * 9;
        for (int wtL = 0; wtL <= 8; wtL++) {
            int v = row[wtL];
            if (v) mw[wtL + wtR] += v;
        }
        return;
    }
    mitm_right_rec(j + 1, wtR, s0, s1, s2, s3, s4, h0, h1, h2, h3, h4, cnt_L, mw);
    int a0 = s0 + h0[j]; if (a0 >= 7) a0 -= 7;
    int a1 = s1 + h1[j]; if (a1 >= 7) a1 -= 7;
    int a2 = s2 + h2[j]; if (a2 >= 7) a2 -= 7;
    int a3 = s3 + h3[j]; if (a3 >= 7) a3 -= 7;
    int a4 = s4 + h4[j]; if (a4 >= 7) a4 -= 7;
    mitm_right_rec(j + 1, wtR + 1, a0, a1, a2, a3, a4, h0, h1, h2, h3, h4, cnt_L, mw);
    int b0 = s0 - h0[j]; if (b0 < 0) b0 += 7;
    int b1 = s1 - h1[j]; if (b1 < 0) b1 += 7;
    int b2 = s2 - h2[j]; if (b2 < 0) b2 += 7;
    int b3 = s3 - h3[j]; if (b3 < 0) b3 += 7;
    int b4 = s4 - h4[j]; if (b4 < 0) b4 += 7;
    mitm_right_rec(j + 1, wtR + 1, b0, b1, b2, b3, b4, h0, h1, h2, h3, h4, cnt_L, mw);
}

static void mitm_cube15(const uint8_t *H, int *cnt_L_buf, int *mw) {
    const int n = 15;
    uint8_t h0[15], h1[15], h2[15], h3[15], h4[15];
    for (int j = 0; j < n; j++) {
        h0[j] = H[j]; h1[j] = H[n + j]; h2[j] = H[2 * n + j];
        h3[j] = H[3 * n + j]; h4[j] = H[4 * n + j];
    }
    memset(cnt_L_buf, 0, (size_t)16807 * 9 * sizeof(int));
    for (int w = 0; w <= 15; w++) mw[w] = 0;
    mitm_left_rec(0, 0, 0, 0, 0, 0, 0, h0, h1, h2, h3, h4, cnt_L_buf);
    mitm_right_rec(8, 0, 0, 0, 0, 0, 0, h0, h1, h2, h3, h4, cnt_L_buf, mw);
}

static void eval_code_n15_c5(
    const uint8_t *H, const uint8_t *coefs, int total, int *cnt_L_buf,
    int *mw, int *wt3_perp_out, int *R_out, int *rem_bad_out, double *mu_out,
    double *ru_out, double u1, double u2, double u3
) {
    const int n = 15;
    mitm_cube15(H, cnt_L_buf, mw);

    int wt3 = 0;
    for (int idx = 1; idx < total; idx++) {
        const uint8_t *cf = coefs + idx * 5;
        int wt = 0;
        for (int j = 0; j < n; j++) {
            int r = (cf[0] * H[j] + cf[1] * H[n + j] + cf[2] * H[2 * n + j]
                   + cf[3] * H[3 * n + j] + cf[4] * H[4 * n + j]) % 7;
            if (r != 0) wt++;
        }
        if (wt == 3) wt3++;
    }
    *wt3_perp_out = wt3;

    /* (1 + 2s^3)^5 = 1 + 10s^3 + 40s^6 + 80s^9 + 80s^12 + 32s^15 */
    static const int base15[16] = {1,0,0,10,0,0,40,0,0,80,0,0,80,0,0,32};
    int rem[16], q[13];
    for (int i = 0; i <= 15; i++) rem[i] = mw[i] - base15[i];
    for (int i = 0; i < 13; i++) q[i] = 0;
    for (int i = 15; i >= 3; i--) {
        int coef = rem[i];
        q[i - 3] = coef;
        rem[i - 3] -= coef * 1;
        rem[i - 2] -= coef * (-1);
        rem[i - 1] -= coef * (-2);
        rem[i]     -= coef * 1;
    }
    int rbad = (rem[0] != 0 || rem[1] != 0 || rem[2] != 0 || q[0] != 0 || q[1] != 0 || q[2] != 0) ? 1 : 0;
    *rem_bad_out = rbad;
    for (int i = 0; i < 10; i++) R_out[i] = q[i + 3];

    double eu = 0.0, de = 0.0, pw = 1.0;
    for (int w = 0; w <= 15; w++) {
        eu += (double)mw[w] * pw;
        de += (double)w * (double)mw[w] * pw;
        pw *= u1;
    }
    *mu_out = de / (15.0 * eu);

    double r1 = 0.0, r2 = 0.0, r3 = 0.0, p1 = 1.0, p2 = 1.0, p3 = 1.0;
    for (int i = 0; i < 10; i++) {
        r1 += (double)R_out[i] * p1; p1 *= u1;
        r2 += (double)R_out[i] * p2; p2 *= u2;
        r3 += (double)R_out[i] * p3; p3 *= u3;
    }
    ru_out[0] = r1; ru_out[1] = r2; ru_out[2] = r3;
}

static void init_hp5(uint8_t *H) {
    const int n = 15;
    memset(H, 0, 75);
    for (int r = 0; r < 5; r++) {
        H[r * n + r] = 1;
        H[r * n + 5 + 2 * r] = 2;
        H[r * n + 5 + 2 * r + 1] = 3;
    }
}

void collect_n15_c5_codes(
    int n_walks, int steps_per_walk, int max_keep, int n_threads,
    double u1, double u2, double u3,
    uint8_t *H_out, int *mw_out, int *R_out, int *wt3_perp_out,
    double *mu_out, double *ru_out, int *stats_out, int *n_found_out
) {
    const int n = 15, total = 16807;
    uint8_t *coefs = build_coefs5(total);
    double mu_hp = (2.0 * u1 * u1 * u1) / (1.0 + 2.0 * u1 * u1 * u1);

    /* Mandatory self-check: brute-force 3^15 vs MITM on (H^perp)^5 AND 1 non-product twist! */
    int self_check_diff = 0;
    {
        uint8_t Htest[75];
        int *cnt_tmp = (int *)malloc((size_t)16807 * 9 * sizeof(int));
        int mw_b[16], mw_m[16];
        uint8_t h0[15], h1[15], h2[15], h3[15], h4[15];
        for (int tc = 0; tc < 2; tc++) {
            init_hp5(Htest);
            if (tc == 1) {
                Htest[7] = 1; Htest[8] = 1;
                Htest[n + 9] = 2; Htest[n + 10] = 2;
                if (!is_tight_c5(Htest, coefs, total)) { Htest[n + 9] = 0; Htest[n + 10] = 0; }
            }
            for (int j = 0; j < n; j++) {
                h0[j] = Htest[j]; h1[j] = Htest[n + j]; h2[j] = Htest[2 * n + j];
                h3[j] = Htest[3 * n + j]; h4[j] = Htest[4 * n + j];
            }
            memset(mw_b, 0, sizeof(mw_b));
            brute_cube15_rec(0, 0, 0, 0, 0, 0, 0, h0, h1, h2, h3, h4, mw_b);
            mitm_cube15(Htest, cnt_tmp, mw_m);
            if (memcmp(mw_b, mw_m, sizeof(mw_b)) != 0) self_check_diff++;
        }
        free(cnt_tmp);
    }

    int n_keep = 0, n_polys = 0;
    int total_tested = 0, total_tight = 0, total_rem_bad = 0;
    int total_R_pos_coef = 0, total_R_u1_pos = 0, total_R_u2_pos = 0, total_R_u3_pos = 0;
    int total_E1_lt_243 = 0, total_mu_lt_hp = 0;
    int pos_by_k[10] = {0};

    int *poly_counts = (int *)calloc((size_t)max_keep, sizeof(int));
    int (*seen_mw)[16] = (int (*)[16])calloc((size_t)max_keep, sizeof(int[16]));

    /* Seed 0: (H^perp)^5 */
    {
        uint8_t H0[75];
        init_hp5(H0);
        int *cnt_tmp = (int *)malloc((size_t)16807 * 9 * sizeof(int));
        int mw[16], R[10], wt3 = 0, rbad = 0;
        double mu = 0.0, ru[3] = {0};
        eval_code_n15_c5(H0, coefs, total, cnt_tmp, mw, &wt3, R, &rbad, &mu, ru, u1, u2, u3);
        free(cnt_tmp);
        memcpy(H_out, H0, 75);
        memcpy(mw_out, mw, 16 * sizeof(int));
        memcpy(R_out, R, 10 * sizeof(int));
        wt3_perp_out[0] = wt3;
        mu_out[0] = mu;
        memcpy(ru_out, ru, 3 * sizeof(double));
        memcpy(seen_mw[0], mw, 16 * sizeof(int));
        poly_counts[0] = 1;
        n_polys = 1;
        n_keep = 1;
        total_tight = 1;
    }

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x57a357a3ULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL);
        int *cnt_L_buf = (int *)malloc((size_t)16807 * 9 * sizeof(int));
        int l_tested = 0, l_tight = 0, l_rbad = 0, l_rpos = 0;
        int l_ru1 = 0, l_ru2 = 0, l_ru3 = 0, l_e1 = 0, l_mlt = 0;
        int l_pos_k[10] = {0};
        uint8_t H[75], cand[75];
        int mw[16], R[10], wt3 = 0, rbad = 0;
        double mu = 0.0, ru[3] = {0};

        #pragma omp for schedule(dynamic, 1)
        for (int wi = 0; wi < n_walks; wi++) {
            init_hp5(H);
            int fam = wi % 5;
            if (fam == 0) {
                /* Paired upper-triangular twists */
                for (int r = 0; r < 4; r++) {
                    for (int blk = r + 1; blk < 5; blk++) {
                        if ((smix64(&rng) % 2) == 0) {
                            uint8_t v = (uint8_t)(smix64(&rng) % 7);
                            H[r * n + 5 + 2 * blk] = v;
                            H[r * n + 5 + 2 * blk + 1] = v;
                        }
                    }
                }
            } else if (fam == 1) {
                /* Independent upper-triangular twists */
                for (int r = 0; r < 4; r++) {
                    for (int col = 5 + 2 * (r + 1); col < 15; col++) {
                        if ((smix64(&rng) % 3) == 0) H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                    }
                }
            } else if (fam == 2) {
                /* Paired lower+upper sparse twists */
                for (int r = 0; r < 5; r++) {
                    for (int blk = 0; blk < 5; blk++) {
                        if (blk == r) continue;
                        if ((smix64(&rng) % 5) == 0) {
                            uint8_t v = (uint8_t)(smix64(&rng) % 7);
                            H[r * n + 5 + 2 * blk] = v;
                            H[r * n + 5 + 2 * blk + 1] = v;
                        }
                    }
                }
            } else if (fam == 3) {
                /* Unpaired sparse mutations */
                for (int k = 0; k < 6; k++) {
                    int r = (int)(smix64(&rng) % 5);
                    int col = 5 + (int)(smix64(&rng) % 10);
                    H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                }
            } else {
                /* Scaled blocks + sparse twist */
                for (int r = 0; r < 5; r++) {
                    int sc = 1 + (int)(smix64(&rng) % 6);
                    H[r * n + 5 + 2 * r] = (uint8_t)((2 * sc) % 7);
                    H[r * n + 5 + 2 * r + 1] = (uint8_t)((3 * sc) % 7);
                }
                for (int k = 0; k < 5; k++) {
                    int r = (int)(smix64(&rng) % 5);
                    int col = 5 + (int)(smix64(&rng) % 10);
                    H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                }
            }
            if (!is_tight_c5(H, coefs, total)) init_hp5(H);

            int eval_cnt = 0;
            for (int st = 0; st < steps_per_walk; st++) {
                memcpy(cand, H, 75);
                int nflips = 1 + (int)(smix64(&rng) % 2);
                for (int f = 0; f < nflips; f++) {
                    int r = (int)(smix64(&rng) % 5);
                    int col = 5 + (int)(smix64(&rng) % 10);
                    cand[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                }
                l_tested++;
                if (!is_tight_c5(cand, coefs, total)) continue;
                l_tight++;
                memcpy(H, cand, 75);
                if ((st % 2) != 0 && eval_cnt >= 3) continue;
                eval_cnt++;
                eval_code_n15_c5(H, coefs, total, cnt_L_buf, mw, &wt3, R, &rbad, &mu, ru, u1, u2, u3);
                if (rbad) l_rbad++;
                int has_pos = 0;
                for (int i = 0; i < 10; i++) {
                    if (R[i] > 0) { has_pos = 1; l_pos_k[i]++; }
                }
                if (has_pos) l_rpos++;
                if (ru[0] > 1e-10) l_ru1++;
                if (ru[1] > 1e-10) l_ru2++;
                if (ru[2] > 1e-10) l_ru3++;
                int e1 = 0;
                for (int w = 0; w <= 15; w++) e1 += mw[w];
                if (e1 < 243) l_e1++;
                if (mu < mu_hp - 1e-10) l_mlt++;

                int anomaly = (rbad || has_pos || ru[0] > 1e-10 || e1 < 243 || mu < mu_hp - 1e-10);
                int cur_k;
                #pragma omp atomic read
                cur_k = n_keep;
                if (anomaly || cur_k < max_keep) {
                    #pragma omp critical
                    {
                        int p_idx = -1;
                        for (int pi = 0; pi < n_polys; pi++) {
                            if (memcmp(seen_mw[pi], mw, 16 * sizeof(int)) == 0) { p_idx = pi; break; }
                        }
                        int do_store = 0;
                        if (anomaly && n_keep < max_keep) {
                            do_store = 1;
                        } else if (p_idx < 0 && n_keep < max_keep) {
                            if (n_polys < max_keep) {
                                p_idx = n_polys++;
                                memcpy(seen_mw[p_idx], mw, 16 * sizeof(int));
                                poly_counts[p_idx] = 1;
                            }
                            do_store = 1;
                        } else if (p_idx >= 0 && poly_counts[p_idx] < 2 && n_keep < max_keep) {
                            poly_counts[p_idx]++;
                            do_store = 1;
                        }
                        if (do_store) {
                            int slot = n_keep++;
                            memcpy(H_out + (size_t)slot * 75, H, 75);
                            memcpy(mw_out + (size_t)slot * 16, mw, 16 * sizeof(int));
                            memcpy(R_out + (size_t)slot * 10, R, 10 * sizeof(int));
                            wt3_perp_out[slot] = wt3;
                            mu_out[slot] = mu;
                            memcpy(ru_out + (size_t)slot * 3, ru, 3 * sizeof(double));
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            total_tested += l_tested;
            total_tight += l_tight;
            total_rem_bad += l_rbad;
            total_R_pos_coef += l_rpos;
            total_R_u1_pos += l_ru1;
            total_R_u2_pos += l_ru2;
            total_R_u3_pos += l_ru3;
            total_E1_lt_243 += l_e1;
            total_mu_lt_hp += l_mlt;
            for (int i = 0; i < 10; i++) pos_by_k[i] += l_pos_k[i];
        }
        free(cnt_L_buf);
    }

    stats_out[0] = self_check_diff;
    stats_out[1] = total_tested;
    stats_out[2] = total_tight;
    stats_out[3] = n_polys;
    stats_out[4] = total_rem_bad;
    stats_out[5] = total_R_pos_coef;
    stats_out[6] = total_R_u1_pos;
    stats_out[7] = total_R_u2_pos;
    stats_out[8] = total_R_u3_pos;
    stats_out[9] = total_E1_lt_243;
    stats_out[10] = total_mu_lt_hp;
    for (int i = 0; i < 10; i++) stats_out[11 + i] = pos_by_k[i];
    *n_found_out = n_keep;
    free(seen_mw);
    free(poly_counts);
    free(coefs);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m57a_tmp.c"
    sp = tmp_dir / "_m57a_tmp.so"
    cp.write_text(C_M57A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.collect_n15_c5_codes.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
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


def exact_roots_p() -> tuple[Decimal, float, float, float]:
    # p(s) = s^3 - 2s^2 - s + 1 = 0 has roots u1 = 1/(2 cos(pi/7)), u2 = 1/(2 cos(3pi/7)), u3 = 1/(2 cos(5pi/7))
    s = Decimal("0.5549581320873712")
    for _ in range(15):
        f = s * s * s - Decimal(2) * s * s - s + Decimal(1)
        df = Decimal(3) * s * s - Decimal(4) * s - Decimal(1)
        s = s - f / df
    u1 = float(s)
    u2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    u3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
    for r in (u1, u2, u3):
        assert abs(r ** 3 - 2.0 * r ** 2 - r + 1.0) < 1e-12
    return s, u1, u2, u3


def r_coeff_linear_forms(c: int) -> tuple[list[list[int]], list[int]]:
    """Return exact linear expressions r_k = 2*(sum_j A[k][j] * m_{3+j} - rhs[k]) for k = 0..3c-6."""
    n = 3 * c
    nvar = n - 2  # m_3 .. m_n
    deg_r = n - 5
    # Track linear form for each power s^d (d = 0..n) as (coeffs[0..nvar-1], const_half) where coeff*2 is true term.
    base = [1]
    for _ in range(c):
        base = poly_mul(base, [1, 0, 0, 2])
    rem_lin = [[0] * nvar for _ in range(n + 1)]
    rem_con = [-base[d] // 2 if d > 0 else 0 for d in range(n + 1)]
    # Wait: d=0 term cancels (1 - 1 = 0); all other base[d] are even!
    for j in range(nvar):
        rem_lin[3 + j][j] = 1
    p = [1, -1, -2, 1]
    q_lin = [[0] * nvar for _ in range(n - 2)]
    q_con = [0] * (n - 2)
    # Wait: we want ascending quotient! Divide from TOP degree n down to 3?
    # Note remainder is 0 when E_L(u_1) == (1+2u_1^3)^c! Dividing top-down expresses q_k starting from highest degree,
    # whereas dividing BOTTOM-UP (canceling s^3, s^4, ... using p(0) = 1!) expresses r_k purely in terms of m_3 .. m_{k+3}!
    rem2_lin = [[0] * nvar for _ in range(n + 1)]
    rem2_con = [-base[d] // 2 if d > 0 else 0 for d in range(n + 1)]
    for j in range(nvar):
        rem2_lin[3 + j][j] = 1
    r_lin = []
    r_con = []
    for k in range(deg_r):
        # Cancel s^{3+k} term using p(s) = 1 - s - 2s^2 + s^3!
        d = 3 + k
        cf_lin = list(rem2_lin[d])
        cf_con = rem2_con[d]
        r_lin.append(cf_lin)
        r_con.append(-cf_con)  # constraint: sum cf_lin[j]*m_{3+j} <= -cf_con!
        for t in range(4):
            pt = p[t]
            for j in range(nvar):
                rem2_lin[d + t][j] -= cf_lin[j] * pt
            rem2_con[d + t] -= cf_con * pt
    return r_lin, r_con


def simplex_exact(
    c_obj: list[Fraction],
    A_eq: list[list[Fraction]],
    b_eq: list[Fraction],
    A_ge: list[list[Fraction]],
    b_ge: list[Fraction],
    A_le: list[list[Fraction]],
    b_le: list[Fraction],
) -> tuple[str, Fraction | None, list[Fraction] | None]:
    n = len(c_obj)
    n_ge = len(A_ge)
    n_le = len(A_le)
    n_slack = n_ge + n_le
    rows: list[list[Fraction]] = []
    rhs: list[Fraction] = []
    for row, b in zip(A_eq, b_eq):
        ext = list(row) + [Fraction(0)] * n_slack
        if b < 0:
            rows.append([-v for v in ext]); rhs.append(-b)
        else:
            rows.append(ext); rhs.append(b)
    for idx, (row, b) in enumerate(zip(A_ge, b_ge)):
        ext = list(row) + [Fraction(0)] * n_slack
        ext[n + idx] = Fraction(-1)
        if b < 0:
            rows.append([-v for v in ext]); rhs.append(-b)
        else:
            rows.append(ext); rhs.append(b)
    for idx, (row, b) in enumerate(zip(A_le, b_le)):
        ext = list(row) + [Fraction(0)] * n_slack
        ext[n + n_ge + idx] = Fraction(1)
        if b < 0:
            rows.append([-v for v in ext]); rhs.append(-b)
        else:
            rows.append(ext); rhs.append(b)

    m = len(rows)
    n_tot = n + n_slack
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

    obj1 = [Fraction(0)] * (w_tot + 1)
    for i in range(m):
        for j in range(n_tot):
            obj1[j] -= tab[i][j]
        obj1[-1] -= tab[i][-1]
    if run_obj(obj1, w_tot) != "optimal":
        return "infeasible", None, None
    if sum(tab[i][-1] for i in range(m) if basis[i] >= n_tot) != 0:
        return "infeasible", None, None
    for i in range(m):
        if basis[i] >= n_tot:
            for j in range(n_tot):
                if tab[i][j] != 0:
                    pivot(i, j)
                    break
    tab[:] = [row[:n_tot] + [row[-1]] for row in tab]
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


def solve_r_lp_suite(c: int, u1_dec: Decimal) -> dict:
    n = 3 * c
    u1_f = float(u1_dec)
    mu_hp = (2.0 * u1_f ** 3) / (1.0 + 2.0 * u1_f ** 3)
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
    scale = 10 ** 24
    c_obj = [Fraction(int((Decimal(w) * (u1_dec ** w) * scale).to_integral_value()), scale) for w in ws]

    r_lin, r_con = r_coeff_linear_forms(c)
    row_e1 = [Fraction(2) for _ in ws]
    rhs_e1 = Fraction(3 ** c - 1)
    E_dec = (Decimal(1) + Decimal(2) * (u1_dec ** 3)) ** c

    def run_case(name: str, k_max: int, use_e1: bool) -> dict:
        A_le = [[Fraction(v) for v in r_lin[k]] for k in range(k_max + 1)]
        b_le = [Fraction(r_con[k]) for k in range(k_max + 1)]
        A_ge = [row_e1] if use_e1 else []
        b_ge = [rhs_e1] if use_e1 else []
        st, _, x = simplex_exact(c_obj, A_eq, b_eq, A_ge, b_ge, A_le, b_le)
        if st != "optimal" or x is None:
            return {"name": name, "status": st}
        num_dec = sum(Decimal(2) * Decimal(ws[i]) * (Decimal(x[i].numerator) / Decimal(x[i].denominator)) * (u1_dec ** ws[i]) for i in range(nvar))
        mu_val = float(num_dec / (Decimal(n) * E_dec))
        e1_val = float(1 + 2 * sum(x))
        nz = {str(ws[i]): round(float(x[i]), 6) for i in range(nvar) if x[i] != 0}
        return {"name": name, "status": st, "min_mu": mu_val, "diff_vs_hp": mu_val - mu_hp, "E_1": round(e1_val, 6), "m_nonzero": nz}

    deg_r = len(r_lin)
    out = {
        "n": n, "c": c,
        "r_forms_first3": [{"k": k, "lin": r_lin[k][:min(6, nvar)], "rhs": r_con[k]} for k in range(min(3, deg_r))],
        "LP_R0": run_case("LP_R0", 0, False),
        "LP_R1": run_case("LP_R1", min(1, deg_r - 1), False),
        "LP_R2": run_case("LP_R2", min(2, deg_r - 1), False),
        "LP_R1_E1": run_case("LP_R1_E1", min(1, deg_r - 1), True),
        "LP_R2_E1": run_case("LP_R2_E1", min(2, deg_r - 1), True),
        "LP_Rall": run_case("LP_Rall", deg_r - 1, False),
    }
    prefixes = []
    j_star_e1 = None
    j_star_no_e1 = None
    for j in range(deg_r):
        rj = run_case(f"prefix_{j}", j, False)
        rje = run_case(f"prefix_{j}_E1", j, True)
        prefixes.append({"j": j, "min_mu": rj["min_mu"], "min_mu_E1": rje["min_mu"]})
        if j_star_no_e1 is None and rj["min_mu"] >= mu_hp - 1e-10:
            j_star_no_e1 = j
        if j_star_e1 is None and rje["min_mu"] >= mu_hp - 1e-10:
            j_star_e1 = j
    out["prefixes"] = prefixes
    out["j_star_no_e1"] = j_star_no_e1
    out["j_star_e1"] = j_star_e1
    return out


def line_formula_R(H_rows: list[list[int]], s: float) -> float:
    """Exact projective-line MacWilliams formula for s^3 * R_L(s)."""
    c = len(H_rows)
    n = len(H_rows[0])
    ck = [2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in (1, 2, 3)]
    fac = [1.0 + ck[k - 1] * s for k in (1, 2, 3)]
    p_s = 1.0 - s - 2.0 * s * s + s ** 3
    line_sum = 0.0
    for cf in itertools.product(range(7), repeat=c):
        # Canonical projective line: first nonzero cf[i] in {1, 2, 3}
        lead = 0
        for v in cf:
            if v != 0:
                lead = v
                break
        if lead != 1:
            continue
        cnt = [0, 0, 0, 0]
        for j in range(n):
            r = sum(cf[i] * H_rows[i][j] for i in range(c)) % 7
            lee = r if r <= 3 else 7 - r
            cnt[lee] += 1
        m = min(cnt[1], cnt[2], cnt[3])
        assert m >= 1
        a, b, d = cnt[1] - m, cnt[2] - m, cnt[3] - m
        g_xi = (
            (fac[0] ** a) * (fac[1] ** b) * (fac[2] ** d)
            + (fac[0] ** b) * (fac[1] ** d) * (fac[2] ** a)
            + (fac[0] ** d) * (fac[1] ** a) * (fac[2] ** b)
        ) / 3.0
        line_sum += ((1.0 + 2.0 * s) ** cnt[0]) * (p_s ** (m - 1)) * g_xi
    sub = sum(math.comb(c, k) * (6.0 ** k) * ((1.0 + 2.0 * s) ** (3 * (c - k))) * (p_s ** (k - 1)) for k in range(1, c + 1))
    return (6.0 * line_sum - sub) / (7.0 ** c)


def test_n6_nl_quotients(u1: float, mu_hp: float) -> dict:
    hp = [p for p in itertools.product(range(7), repeat=3) if (p[0] + 2 * p[1] + 3 * p[2]) % 7 == 0]
    lee_tab = [0, 1, 2, 3, 3, 2, 1]
    hp_in_cube = []
    for i, x in enumerate(hp):
        for j, y in enumerate(hp):
            d = [lee_tab[(x[k] - y[k]) % 7] for k in range(3)]
            if max(d) <= 1:
                hp_in_cube.append((i, j, d[0] + d[1] + d[2]))
    coset_wt_cache: dict[tuple[int, int, int], list[int]] = {}
    for d0, d1, d2 in itertools.product(range(7), repeat=3):
        cw = [0, 0, 0, 0]
        for z in hp:
            a0, a1, a2 = lee_tab[(z[0] + d0) % 7], lee_tab[(z[1] + d1) % 7], lee_tab[(z[2] + d2) % 7]
            if a0 <= 1 and a1 <= 1 and a2 <= 1:
                cw[a0 + a1 + a2] += 1
        coset_wt_cache[(d0, d1, d2)] = cw

    rng = random.Random(5704)
    p = [Fraction(1), Fraction(-1), Fraction(-2), Fraction(1)]
    base6 = [Fraction(1), Fraction(0), Fraction(0), Fraction(4), Fraction(0), Fraction(0), Fraction(4)]
    all_q_nonpos = 0
    bad_rem = 0
    max_q_seen = Fraction(-1000)
    samples = []
    for mode in range(20):
        if mode == 0:
            tmap = [(0, 0, 0) for _ in range(49)]
        elif mode == 1:
            tmap = [((a * b) % 7, (a * a) % 7, (b * b) % 7) for a, b, _ in hp]
        elif mode == 2:
            tmap = [((a * a + b) % 7, (2 * a * b) % 7, (a * a * a) % 7) for a, b, _ in hp]
        elif mode == 3:
            tmap = [(0, 0, 0) if a < 3 else (1, 0, 0) for a, _, _ in hp]
        elif mode == 4:
            tmap = [(0, 0, 0) if ((a + b) % 2 == 0) else (0, 0, 1) for a, b, _ in hp]
        else:
            tmap = [(rng.randrange(7), rng.randrange(7), rng.randrange(7)) for _ in range(49)]
        mw_num = [0] * 7
        for i, j, w1 in hp_in_cube:
            delta = ((tmap[i][0] - tmap[j][0]) % 7, (tmap[i][1] - tmap[j][1]) % 7, (tmap[i][2] - tmap[j][2]) % 7)
            cw = coset_wt_cache[delta]
            for w2 in range(4):
                mw_num[w1 + w2] += cw[w2]
        rem = [Fraction(mw_num[w], 49) - base6[w] for w in range(7)]
        q = [Fraction(0)] * 4
        for i in range(6, 2, -1):
            coef = rem[i]
            q[i - 3] = coef
            for j in range(4):
                rem[i - 3 + j] -= coef * p[j]
        if rem[0] != 0 or rem[1] != 0 or rem[2] != 0:
            bad_rem += 1
        mx = max(q)
        if mx > max_q_seen:
            max_q_seen = mx
        if mx <= 0:
            all_q_nonpos += 1
        if mode < 8:
            samples.append({
                "mode": mode, "E_1": round(sum(mw_num) / 49.0, 6),
                "q_coef": [round(float(v), 6) for v in q], "all_nonpos": bool(mx <= 0),
                "mw_num_49": mw_num,
            })
    return {
        "n_tested": 20, "bad_rem": bad_rem, "all_q_nonpos": all_q_nonpos,
        "max_q_coef": float(max_q_seen), "samples": samples,
    }


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    u1_dec, u1, u2, u3 = exact_roots_p()
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # === 57-A1: Exact Projective-Line MacWilliams Formula for s^3 R_L(s) ===
    print("=== 57-A1: Exact Line-by-Line MacWilliams Formula for s^3 R_L(s) ===", flush=True)
    pairs = [(0, 0)] + [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cfs2 = [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cube6 = list(itertools.product((-1, 0, 1), repeat=6))
    base6 = [1, 0, 0, 4, 0, 0, 4]
    max_lf_err = 0.0
    n6_ru1_pos = 0
    n6_ru2_pos = 0
    n6_ru3_pos = 0
    n6_cnt = 0
    for comb in itertools.combinations_with_replacement(range(25), 4):
        H0 = [1, 0] + [pairs[k][0] for k in comb]
        H1 = [0, 1] + [pairs[k][1] for k in comb]
        if not all(any(((c0 * H0[j] + c1 * H1[j]) % 7) in (3, 4) for j in range(6)) for c0, c1 in cfs2):
            continue
        mw = [0] * 7
        for x in cube6:
            if sum(x[j] * H0[j] for j in range(6)) % 7 == 0 and sum(x[j] * H1[j] for j in range(6)) % 7 == 0:
                mw[sum(1 for v in x if v != 0)] += 1
        t_val = mw[4] // 2
        if t_val > 0:
            n6_ru1_pos += 0  # R_L(s) = -2*t_val constant!
        # Check line formula against -2 * t_val * s^3 at 9 points including u1, u2, u3
        for s in (-0.5, 0.0, 0.25, 0.5, u1, 0.75, 1.0, u2, u3):
            lhs = -2.0 * t_val * (s ** 3)
            rhs = line_formula_R([H0, H1], s)
            err = abs(lhs - rhs)
            if err > max_lf_err:
                max_lf_err = err
        n6_cnt += 1
    assert n6_cnt == 207 and max_lf_err < 1e-11
    print(f"  207/207 n=6 c=2 line-formula max_err={max_lf_err:.2e} (across u1, u2, u3, +-0.5, 0, 0.25, 0.75, 1)", flush=True)

    # === 57-A2: Exact Fraction Simplex LP with r_k <= 0 Cuts (n = 6, 9, 12, 15) ===
    print("\n=== 57-A2: Exact Fraction Simplex LP Closure with r_k <= 0 Cuts ===", flush=True)
    lp_suite = []
    for c in (2, 3, 4, 5):
        tl = time.time()
        res = solve_r_lp_suite(c, u1_dec)
        res["elapsed_s"] = round(time.time() - tl, 3)
        lp_suite.append(res)
        print(
            f"  n={3*c:2d} c={c} ({res['elapsed_s']:.2f}s): "
            f"R0={res['LP_R0']['min_mu']:.6f} R1={res['LP_R1']['min_mu']:.6f} R2={res['LP_R2']['min_mu']:.6f} | "
            f"R1+E1={res['LP_R1_E1']['min_mu']:.6f} R2+E1={res['LP_R2_E1']['min_mu']:.6f} | "
            f"Rall={res['LP_Rall']['min_mu']:.6f} | j*_noE1={res['j_star_no_e1']} j*_E1={res['j_star_e1']}",
            flush=True,
        )

    # === 57-A3: Exact n=15, c=5 Meet-in-the-Middle Tight Census (wick 32c C99) ===
    print("\n=== 57-A3: Exact n=15, c=5 Tight Census (MITM 3^8+3^7, 32c OpenMP) ===", flush=True)
    max_keep = 500
    H_buf = np.zeros(max_keep * 75, dtype=np.uint8)
    mw_buf = np.zeros(max_keep * 16, dtype=np.int32)
    R_buf = np.zeros(max_keep * 10, dtype=np.int32)
    wt3_buf = np.zeros(max_keep, dtype=np.int32)
    mu_buf = np.zeros(max_keep, dtype=np.float64)
    ru_buf = np.zeros(max_keep * 3, dtype=np.float64)
    stats_buf = np.zeros(21, dtype=np.int32)
    n_found = ctypes.c_int(0)
    tc = time.time()
    lib.collect_n15_c5_codes(
        640, 20, max_keep, n_threads, u1, u2, u3,
        H_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        mw_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        R_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        wt3_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        mu_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ru_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        stats_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        ctypes.byref(n_found),
    )
    dt_c = time.time() - tc
    nf15 = n_found.value
    sc_diff = int(stats_buf[0])
    assert sc_diff == 0, f"MITM self-check FAILED: diff={sc_diff}"

    poly15: dict[tuple[int, ...], dict] = {}
    max_m3 = 0
    max_m3_m4 = 0
    min_e1 = 10 ** 9
    min_mu = 1e9
    kept_all_np = 0
    pos_examples = []
    for idx in range(nf15):
        mw = [int(mw_buf[idx * 16 + w]) for w in range(16)]
        R = [int(R_buf[idx * 10 + k]) for k in range(10)]
        mu = float(mu_buf[idx])
        ru = [float(ru_buf[idx * 3 + i]) for i in range(3)]
        wt3p = int(wt3_buf[idx])
        e1 = sum(mw)
        m3 = mw[3] // 2
        m4 = mw[4] // 2
        if m3 > max_m3: max_m3 = m3
        if m3 + m4 > max_m3_m4: max_m3_m4 = m3 + m4
        if e1 < min_e1: min_e1 = e1
        if mu < min_mu: min_mu = mu
        all_np = all(v <= 0 for v in R)
        if all_np:
            kept_all_np += 1
        elif len(pos_examples) < 5:
            pos_examples.append({
                "mw": mw, "R_coef": R, "R_u": ru, "mu_u1": mu, "E_1": e1, "wt3_perp": wt3p,
                "H": [[int(H_buf[idx * 75 + r * 15 + col]) for col in range(15)] for r in range(5)],
            })
        pk = tuple(mw)
        if pk not in poly15:
            poly15[pk] = {
                "mw": mw, "m3": m3, "m4": m4, "E_1": e1, "R_coef": R, "R_u": ru, "mu_u1": mu,
                "all_R_nonpos": all_np, "wt3_perp": wt3p,
                "H": [[int(H_buf[idx * 75 + r * 15 + col]) for col in range(15)] for r in range(5)],
            }
    poly15_list = sorted(poly15.values(), key=lambda x: (x["mu_u1"], x["wt3_perp"]))
    pos_by_k = [int(stats_buf[11 + i]) for i in range(10)]
    print(
        f"  n=15 c=5 ({dt_c:.2f}s, MITM self-check=0): tested={int(stats_buf[1])}, tight={int(stats_buf[2])}, "
        f"kept={nf15}, polys={len(poly15_list)}, rem_bad={int(stats_buf[4])}, "
        f"R_pos_coef={int(stats_buf[5])}, R_u1_pos={int(stats_buf[6])}, R_u2_pos={int(stats_buf[7])}, R_u3_pos={int(stats_buf[8])}, "
        f"E1<243={int(stats_buf[9])}, mu<hp={int(stats_buf[10])} | max_m3={max_m3}, max_m3+m4={max_m3_m4}, "
        f"min_E1={min_e1}, min_mu={min_mu:.8f} (hp={mu_hp:.8f})",
        flush=True,
    )
    if any(pos_by_k):
        print(f"  pos_by_k={pos_by_k}", flush=True)
    for row in poly15_list[:8]:
        print(f"    mu={row['mu_u1']:.6f} m3={row['m3']} m4={row['m4']} E1={row['E_1']:4d} wt3p={row['wt3_perp']:2d} np={row['all_R_nonpos']} R={row['R_coef']}", flush=True)

    # === 57-A4: Exact Quotient Check on n=6 Nonlinear Fiber-Twists ===
    print("\n=== 57-A4: Exact Quotient Polynomial on n=6 Nonlinear Fiber-Twists ===", flush=True)
    nl_q = test_n6_nl_quotients(u1, mu_hp)
    print(f"  n=6 NL twists: tested={nl_q['n_tested']}, bad_rem={nl_q['bad_rem']}, all_q_nonpos={nl_q['all_q_nonpos']}/20, max_q={nl_q['max_q_coef']:.6f}", flush=True)

    out = {
        "move": "57-A",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": round(time.time() - t0, 3),
        "constants": {"u1": u1, "u2": u2, "u3": u3, "mu_hp": mu_hp},
        "m57_a1_line_formula": {"n6_tested": n6_cnt, "max_err": max_lf_err},
        "m57_a2_r_lp_suite": lp_suite,
        "m57_a3_n15_c5": {
            "mitm_self_check_diff": sc_diff,
            "total_tested": int(stats_buf[1]),
            "total_tight_hits": int(stats_buf[2]),
            "n_kept": nf15,
            "n_distinct_polys": len(poly15_list),
            "rem_bad": int(stats_buf[4]),
            "R_pos_coef_hits": int(stats_buf[5]),
            "R_u1_pos_hits": int(stats_buf[6]),
            "R_u2_pos_hits": int(stats_buf[7]),
            "R_u3_pos_hits": int(stats_buf[8]),
            "E1_lt_243_hits": int(stats_buf[9]),
            "mu_lt_hp_hits": int(stats_buf[10]),
            "pos_by_k": pos_by_k,
            "kept_all_R_nonpos": kept_all_np,
            "max_m3": max_m3,
            "max_m3_plus_m4": max_m3_m4,
            "min_E1": min_e1,
            "min_mu": min_mu,
            "pos_examples": pos_examples,
            "top_15_polys": poly15_list[:15],
        },
        "m57_a4_n6_nl_quotients": nl_q,
        "verdict": {
            "t1c1_n15_holds": bool(int(stats_buf[10]) == 0 and min_mu >= mu_hp - 1e-9),
            "conj_55a2_all_R_nonpos_n15": bool(int(stats_buf[5]) == 0),
            "e1_ge_243_n15": bool(int(stats_buf[9]) == 0),
            "n6_nl_all_q_nonpos": bool(nl_q["all_q_nonpos"] == 20),
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 57-A saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s | verdict={out['verdict']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
