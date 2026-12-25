#!/usr/bin/env python3
r"""Move 58-A (wick 32c CPU): Thm 58-A1 Fiber-Tower Proof, Irreducible (wt3_perp==0)
Tight-Code SA Hunt (n=9,12), Non-Tight m_1=m_2=0 Check, & n=18 c=6 MITM Census (3^9+3^9).

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.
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
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m58a_out.json"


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


C_M58A_SRC = r"""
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

static uint8_t *build_coefs_c(int c, int total) {
    uint8_t *cf = (uint8_t *)malloc((size_t)total * (size_t)c);
    for (int idx = 0; idx < total; idx++) {
        int tmp = idx;
        for (int i = 0; i < c; i++) { cf[idx * c + i] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    return cf;
}

/* Count tight violations (dual nonzero vecs with n_3==0) and wt3_perp for c x 3c matrix H. */
static void dual_stats(int c, const uint8_t *H, const uint8_t *coefs, int total, int *n_viol_out, int *wt3_out) {
    int n = 3 * c;
    int nv = 0, wt3 = 0;
    for (int idx = 1; idx < total; idx++) {
        const uint8_t *cf = coefs + idx * c;
        int has3 = 0, wt = 0;
        for (int j = 0; j < n; j++) {
            int acc = 0;
            for (int r = 0; r < c; r++) acc += cf[r] * H[r * n + j];
            int v = acc % 7;
            if (v) { wt++; if (v == 3 || v == 4) has3 = 1; }
        }
        if (!has3) nv++;
        if (wt == 3) wt3++;
    }
    *n_viol_out = nv;
    *wt3_out = wt3;
}

/* Exact fast MITM cube enum for c=3 (n=9) or c=4 (n=12). */
static void enum_cube_rec_c(
    int c, int n, int j, int wt, const int *syn, const uint8_t *H, int *mw
) {
    if (j == n) {
        for (int r = 0; r < c; r++) if (syn[r] != 0) return;
        mw[wt]++;
        return;
    }
    enum_cube_rec_c(c, n, j + 1, wt, syn, H, mw);
    int sp[4], sm[4];
    for (int r = 0; r < c; r++) {
        int hv = H[r * n + j];
        int a = syn[r] + hv; if (a >= 7) a -= 7; sp[r] = a;
        int b = syn[r] - hv; if (b < 0) b += 7; sm[r] = b;
    }
    enum_cube_rec_c(c, n, j + 1, wt + 1, sp, H, mw);
    enum_cube_rec_c(c, n, j + 1, wt + 1, sm, H, mw);
}

/* Adversarial SA/MCMC hunt for irreducible (wt3_perp==0) tight linear codes at c=3 (n=9) or c=4 (n=12). */
void hunt_irred_tight(
    int c, int n_restarts, int n_steps, int max_keep, int n_threads, double u1,
    uint8_t *H_out, int *mw_out, int *wt3_out, int *R_out, double *mu_out, int *from_rand_out,
    int *stats_out, int *n_found_out
) {
    int n = 3 * c;
    int total = 1;
    for (int i = 0; i < c; i++) total *= 7;
    uint8_t *coefs = build_coefs_c(c, total);
    double mu_hp = (2.0 * u1 * u1 * u1) / (1.0 + 2.0 * u1 * u1 * u1);
    int deg_r = n - 5;
    int base[13] = {0};
    if (c == 3) { base[0]=1; base[3]=6; base[6]=12; base[9]=8; }
    else        { base[0]=1; base[3]=8; base[6]=24; base[9]=32; base[12]=16; }

    int n_keep = 0, n_tight_total = 0, n_irred_total = 0, n_tight_rand = 0, n_irred_rand = 0;
    int min_wt3 = 1000000, n_rpos = 0, n_ru1_pos = 0, n_e1_lt = 0, n_mu_lt = 0;
    int n_rem_bad = 0;
    int e1_target = (c == 3) ? 27 : 81;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x58a258a2ULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)c * 2654435761ULL);
        int l_tt = 0, l_it = 0, l_tr = 0, l_ir = 0, l_mw3 = 1000000;
        int l_rpos = 0, l_ru1 = 0, l_e1 = 0, l_mlt = 0, l_rbad = 0;
        uint8_t H[48], cand[48];
        int syn0[4] = {0};
        int mw[13], rem[13], q[10], R[7];

        #pragma omp for schedule(dynamic, 1)
        for (int ri = 0; ri < n_restarts; ri++) {
            int from_rand = (ri % 3 != 0) ? 1 : 0;
            memset(H, 0, (size_t)(c * n));
            for (int r = 0; r < c; r++) H[r * n + r] = 1;
            if (from_rand) {
                for (int r = 0; r < c; r++) {
                    for (int col = c; col < n; col++) {
                        H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                    }
                }
            } else {
                for (int r = 0; r < c; r++) {
                    H[r * n + c + 2 * r] = 2;
                    H[r * n + c + 2 * r + 1] = 3;
                }
            }
            int nv = 0, wt3 = 0;
            dual_stats(c, H, coefs, total, &nv, &wt3);
            int cur_E = 100 * nv + wt3;

            for (int st = 0; st < n_steps; st++) {
                memcpy(cand, H, (size_t)(c * n));
                int r = (int)(smix64(&rng) % (uint64_t)c);
                int col = c + (int)(smix64(&rng) % (uint64_t)(n - c));
                uint8_t nv_ent = (uint8_t)(smix64(&rng) % 7);
                if (nv_ent == cand[r * n + col]) nv_ent = (uint8_t)((nv_ent + 1) % 7);
                cand[r * n + col] = nv_ent;
                if (smix64(&rng) % 4 == 0) {
                    int r2 = (int)(smix64(&rng) % (uint64_t)c);
                    int col2 = c + (int)(smix64(&rng) % (uint64_t)(n - c));
                    cand[r2 * n + col2] = (uint8_t)(smix64(&rng) % 7);
                }

                int cnv = 0, cwt3 = 0;
                dual_stats(c, cand, coefs, total, &cnv, &cwt3);
                int cE = 100 * cnv + cwt3;
                double temp = (c == 3) ? (20.0 * (1.0 - (double)st / (double)n_steps) + 0.5)
                                       : (40.0 * (1.0 - (double)st / (double)n_steps) + 1.0);
                int accept = 0;
                if (cE <= cur_E) accept = 1;
                else {
                    double pr = exp(-(double)(cE - cur_E) / temp);
                    double u = (double)(smix64(&rng) & 0xFFFFFFULL) / (double)0x1000000ULL;
                    if (u < pr) accept = 1;
                }
                if (accept) {
                    memcpy(H, cand, (size_t)(c * n));
                    nv = cnv; wt3 = cwt3; cur_E = cE;
                }
                if (cnv == 0) {
                    l_tt++;
                    if (from_rand) l_tr++;
                    if (cwt3 < l_mw3) l_mw3 = cwt3;
                    if (cwt3 == 0) { l_it++; if (from_rand) l_ir++; }
                    /* Evaluate full code if wt3==0, or periodically on tight hits! */
                    if (cwt3 == 0 || (cwt3 <= 6 && (st % 5 == 0)) || (from_rand && (st % 10 == 0))) {
                        for (int w = 0; w <= n; w++) mw[w] = 0;
                        enum_cube_rec_c(c, n, 0, 0, syn0, cand, mw);
                        for (int i = 0; i <= n; i++) rem[i] = mw[i] - base[i];
                        for (int i = 0; i < 10; i++) q[i] = 0;
                        for (int i = n; i >= 3; i--) {
                            int cf = rem[i]; q[i - 3] = cf;
                            rem[i - 3] -= cf; rem[i - 2] += cf; rem[i - 1] += 2 * cf; rem[i] -= cf;
                        }
                        int rb = (rem[0] || rem[1] || rem[2] || q[0] || q[1] || q[2]) ? 1 : 0;
                        if (rb) l_rbad++;
                        int hp = 0;
                        double ru1 = 0.0, pw = 1.0;
                        for (int i = 0; i < deg_r; i++) {
                            R[i] = q[i + 3];
                            if (R[i] > 0) hp = 1;
                            ru1 += (double)R[i] * pw; pw *= u1;
                        }
                        int e1 = 0; double eu = 0.0, de = 0.0; pw = 1.0;
                        for (int w = 0; w <= n; w++) {
                            e1 += mw[w]; eu += (double)mw[w] * pw; de += (double)w * (double)mw[w] * pw; pw *= u1;
                        }
                        double mu = de / ((double)n * eu);
                        if (hp) l_rpos++;
                        if (ru1 > 1e-10) l_ru1++;
                        if (e1 < e1_target) l_e1++;
                        if (mu < mu_hp - 1e-10) l_mlt++;

                        int anomaly = (rb || hp || ru1 > 1e-10 || e1 < e1_target || mu < mu_hp - 1e-10);
                        int cur_k;
                        #pragma omp atomic read
                        cur_k = n_keep;
                        if (anomaly || (cwt3 == 0 && cur_k < max_keep) || (from_rand && cur_k < max_keep / 2)) {
                            #pragma omp critical
                            {
                                if (n_keep < max_keep) {
                                    int slot = n_keep++;
                                    memcpy(H_out + (size_t)slot * (size_t)(c * n), cand, (size_t)(c * n));
                                    for (int w = 0; w <= n; w++) mw_out[slot * (n + 1) + w] = mw[w];
                                    wt3_out[slot] = cwt3;
                                    for (int i = 0; i < deg_r; i++) R_out[slot * deg_r + i] = R[i];
                                    mu_out[slot] = mu;
                                    from_rand_out[slot] = from_rand;
                                }
                            }
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            n_tight_total += l_tt; n_irred_total += l_it;
            n_tight_rand += l_tr; n_irred_rand += l_ir;
            if (l_mw3 < min_wt3) min_wt3 = l_mw3;
            n_rpos += l_rpos; n_ru1_pos += l_ru1; n_e1_lt += l_e1; n_mu_lt += l_mlt; n_rem_bad += l_rbad;
        }
    }
    stats_out[0] = n_tight_total; stats_out[1] = n_irred_total;
    stats_out[2] = n_tight_rand;  stats_out[3] = n_irred_rand;
    stats_out[4] = min_wt3;       stats_out[5] = n_rem_bad;
    stats_out[6] = n_rpos;        stats_out[7] = n_ru1_pos;
    stats_out[8] = n_e1_lt;       stats_out[9] = n_mu_lt;
    *n_found_out = n_keep;
    free(coefs);
}

/* ---- n = 18, c = 6 Meet-in-the-Middle (3^9 + 3^9) with dirty-slot clearing ---- */
static void mitm18_left(
    int j, int wt, int s0, int s1, int s2, int s3, int s4, int s5,
    const uint8_t *h0, const uint8_t *h1, const uint8_t *h2,
    const uint8_t *h3, const uint8_t *h4, const uint8_t *h5,
    int *cnt_L, int *touched, int *n_touched
) {
    if (j == 9) {
        int syn = ((((s0 * 7 + s1) * 7 + s2) * 7 + s3) * 7 + s4) * 7 + s5;
        int *row = cnt_L + syn * 10;
        if (row[0] == 0 && row[1] == 0 && row[2] == 0 && row[3] == 0 && row[4] == 0
            && row[5] == 0 && row[6] == 0 && row[7] == 0 && row[8] == 0 && row[9] == 0) {
            touched[(*n_touched)++] = syn;
        }
        row[wt]++;
        return;
    }
    mitm18_left(j + 1, wt, s0, s1, s2, s3, s4, s5, h0, h1, h2, h3, h4, h5, cnt_L, touched, n_touched);
    int a0 = s0 + h0[j]; if (a0 >= 7) a0 -= 7;
    int a1 = s1 + h1[j]; if (a1 >= 7) a1 -= 7;
    int a2 = s2 + h2[j]; if (a2 >= 7) a2 -= 7;
    int a3 = s3 + h3[j]; if (a3 >= 7) a3 -= 7;
    int a4 = s4 + h4[j]; if (a4 >= 7) a4 -= 7;
    int a5 = s5 + h5[j]; if (a5 >= 7) a5 -= 7;
    mitm18_left(j + 1, wt + 1, a0, a1, a2, a3, a4, a5, h0, h1, h2, h3, h4, h5, cnt_L, touched, n_touched);
    int b0 = s0 - h0[j]; if (b0 < 0) b0 += 7;
    int b1 = s1 - h1[j]; if (b1 < 0) b1 += 7;
    int b2 = s2 - h2[j]; if (b2 < 0) b2 += 7;
    int b3 = s3 - h3[j]; if (b3 < 0) b3 += 7;
    int b4 = s4 - h4[j]; if (b4 < 0) b4 += 7;
    int b5 = s5 - h5[j]; if (b5 < 0) b5 += 7;
    mitm18_left(j + 1, wt + 1, b0, b1, b2, b3, b4, b5, h0, h1, h2, h3, h4, h5, cnt_L, touched, n_touched);
}

static void mitm18_right(
    int j, int wtR, int s0, int s1, int s2, int s3, int s4, int s5,
    const uint8_t *h0, const uint8_t *h1, const uint8_t *h2,
    const uint8_t *h3, const uint8_t *h4, const uint8_t *h5,
    const int *cnt_L, int *mw
) {
    if (j == 18) {
        int c0 = s0 ? (7 - s0) : 0, c1 = s1 ? (7 - s1) : 0, c2 = s2 ? (7 - s2) : 0;
        int c3 = s3 ? (7 - s3) : 0, c4 = s4 ? (7 - s4) : 0, c5 = s5 ? (7 - s5) : 0;
        int csyn = ((((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4) * 7 + c5;
        const int *row = cnt_L + csyn * 10;
        for (int wtL = 0; wtL <= 9; wtL++) {
            int v = row[wtL];
            if (v) mw[wtL + wtR] += v;
        }
        return;
    }
    mitm18_right(j + 1, wtR, s0, s1, s2, s3, s4, s5, h0, h1, h2, h3, h4, h5, cnt_L, mw);
    int a0 = s0 + h0[j]; if (a0 >= 7) a0 -= 7;
    int a1 = s1 + h1[j]; if (a1 >= 7) a1 -= 7;
    int a2 = s2 + h2[j]; if (a2 >= 7) a2 -= 7;
    int a3 = s3 + h3[j]; if (a3 >= 7) a3 -= 7;
    int a4 = s4 + h4[j]; if (a4 >= 7) a4 -= 7;
    int a5 = s5 + h5[j]; if (a5 >= 7) a5 -= 7;
    mitm18_right(j + 1, wtR + 1, a0, a1, a2, a3, a4, a5, h0, h1, h2, h3, h4, h5, cnt_L, mw);
    int b0 = s0 - h0[j]; if (b0 < 0) b0 += 7;
    int b1 = s1 - h1[j]; if (b1 < 0) b1 += 7;
    int b2 = s2 - h2[j]; if (b2 < 0) b2 += 7;
    int b3 = s3 - h3[j]; if (b3 < 0) b3 += 7;
    int b4 = s4 - h4[j]; if (b4 < 0) b4 += 7;
    int b5 = s5 - h5[j]; if (b5 < 0) b5 += 7;
    mitm18_right(j + 1, wtR + 1, b0, b1, b2, b3, b4, b5, h0, h1, h2, h3, h4, h5, cnt_L, mw);
}

static void mitm18_cube(const uint8_t *H, int *cnt_L, int *touched, int *mw) {
    const int n = 18;
    uint8_t h0[18], h1[18], h2[18], h3[18], h4[18], h5[18];
    for (int j = 0; j < n; j++) {
        h0[j] = H[j]; h1[j] = H[n + j]; h2[j] = H[2 * n + j];
        h3[j] = H[3 * n + j]; h4[j] = H[4 * n + j]; h5[j] = H[5 * n + j];
    }
    int n_t = 0;
    for (int w = 0; w <= 18; w++) mw[w] = 0;
    mitm18_left(0, 0, 0, 0, 0, 0, 0, 0, h0, h1, h2, h3, h4, h5, cnt_L, touched, &n_t);
    mitm18_right(9, 0, 0, 0, 0, 0, 0, 0, h0, h1, h2, h3, h4, h5, cnt_L, mw);
    for (int i = 0; i < n_t; i++) memset(cnt_L + touched[i] * 10, 0, 10 * sizeof(int));
}

static int is_tight_c6(const uint8_t *H, const uint8_t *coefs, int total) {
    const int n = 18;
    for (int idx = 1; idx < total; idx++) {
        const uint8_t *cf = coefs + idx * 6;
        int has3 = 0;
        for (int j = 0; j < n; j++) {
            int r = (cf[0] * H[j] + cf[1] * H[n + j] + cf[2] * H[2 * n + j]
                   + cf[3] * H[3 * n + j] + cf[4] * H[4 * n + j] + cf[5] * H[5 * n + j]) % 7;
            if (r == 3 || r == 4) { has3 = 1; break; }
        }
        if (!has3) return 0;
    }
    return 1;
}

static void init_hp6(uint8_t *H) {
    const int n = 18;
    memset(H, 0, 108);
    for (int r = 0; r < 6; r++) {
        H[r * n + r] = 1;
        H[r * n + 6 + 2 * r] = 2;
        H[r * n + 6 + 2 * r + 1] = 3;
    }
}

void collect_n18_c6_codes(
    int n_walks, int steps_per_walk, int max_keep, int n_threads,
    double u1, double u2,
    uint8_t *H_out, int *mw_out, int *R_out, int *wt3_out, double *mu_out,
    int *stats_out, int *n_found_out
) {
    const int n = 18, total = 117649;
    uint8_t *coefs = build_coefs_c(6, total);
    double mu_hp = (2.0 * u1 * u1 * u1) / (1.0 + 2.0 * u1 * u1 * u1);
    /* (1 + 2s^3)^6 = 1 + 12s^3 + 60s^6 + 160s^9 + 240s^12 + 192s^15 + 64s^18 */
    static const int base18[19] = {1,0,0,12,0,0,60,0,0,160,0,0,240,0,0,192,0,0,64};

    /* Mandatory self-check on (H^perp)^6 AND (H^perp)^4 x (n=6, m_4=1) */
    int sc_diff = 0;
    {
        int *cnt_L = (int *)calloc((size_t)total * 10, sizeof(int));
        int *touched = (int *)malloc((size_t)19683 * sizeof(int));
        uint8_t Ht[108];
        int mw[19];
        init_hp6(Ht);
        mitm18_cube(Ht, cnt_L, touched, mw);
        if (memcmp(mw, base18, sizeof(mw)) != 0) sc_diff++;
        /* Product twist: row 0 cols 8,9 = 1,0 -> (1+2s^3)^4 * ((1+2s^3)^2 - 2s^3 p(s)) */
        Ht[8] = 1; Ht[9] = 0;
        mitm18_cube(Ht, cnt_L, touched, mw);
        int exp_mw[19] = {1,0,0,10,2,4,46,8,16,104,12,24,128,8,16,80,2,4,16};
        /* Compute exact expected = base18 - 2*s^3*p(s)*(1+2s^3)^4: */
        static const int b12[13] = {1,0,0,8,0,0,24,0,0,32,0,0,16};
        static const int ps[4] = {1,-1,-2,1};
        memset(exp_mw, 0, sizeof(exp_mw));
        for (int i = 0; i <= 18; i++) exp_mw[i] = base18[i];
        for (int i = 0; i <= 12; i++) if (b12[i]) for (int j = 0; j < 4; j++) exp_mw[i + 3 + j] -= 2 * b12[i] * ps[j];
        if (memcmp(mw, exp_mw, sizeof(mw)) != 0) sc_diff++;
        free(touched); free(cnt_L);
    }

    int n_keep = 0, n_polys = 0, total_tested = 0, total_tight = 0;
    int total_rbad = 0, total_rpos = 0, total_ru1 = 0, total_ru2 = 0, total_e1 = 0, total_mlt = 0;
    int min_wt3 = 1000000;
    int *poly_counts = (int *)calloc((size_t)max_keep, sizeof(int));
    int (*seen_mw)[19] = (int (*)[19])calloc((size_t)max_keep, sizeof(int[19]));

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x58a358a3ULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL);
        int *cnt_L = (int *)calloc((size_t)total * 10, sizeof(int));
        int *touched = (int *)malloc((size_t)19683 * sizeof(int));
        int l_tested = 0, l_tight = 0, l_rbad = 0, l_rpos = 0, l_ru1 = 0, l_ru2 = 0, l_e1 = 0, l_mlt = 0, l_mw3 = 1000000;
        uint8_t H[108], cand[108];
        int mw[19], rem[19], q[16], R[13];

        #pragma omp for schedule(dynamic, 1)
        for (int wi = 0; wi < n_walks; wi++) {
            init_hp6(H);
            if (wi > 0) {
                int fam = wi % 4;
                if (fam == 0) {
                    for (int r = 0; r < 5; r++) for (int blk = r + 1; blk < 6; blk++) {
                        if (smix64(&rng) % 2 == 0) {
                            uint8_t v = (uint8_t)(smix64(&rng) % 7);
                            H[r * n + 6 + 2 * blk] = v; H[r * n + 6 + 2 * blk + 1] = v;
                        }
                    }
                } else if (fam == 1) {
                    for (int r = 0; r < 5; r++) for (int col = 6 + 2 * (r + 1); col < 18; col++) {
                        if (smix64(&rng) % 4 == 0) H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                    }
                } else if (fam == 2) {
                    for (int r = 0; r < 6; r++) for (int blk = 0; blk < 6; blk++) {
                        if (blk == r) continue;
                        if (smix64(&rng) % 6 == 0) {
                            uint8_t v = (uint8_t)(smix64(&rng) % 7);
                            H[r * n + 6 + 2 * blk] = v; H[r * n + 6 + 2 * blk + 1] = v;
                        }
                    }
                } else {
                    for (int k = 0; k < 6; k++) {
                        int r = (int)(smix64(&rng) % 6);
                        int col = 6 + (int)(smix64(&rng) % 12);
                        H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                    }
                }
                if (!is_tight_c6(H, coefs, total)) init_hp6(H);
            }

            int eval_cnt = 0;
            for (int st = 0; st < steps_per_walk; st++) {
                memcpy(cand, H, 108);
                if (wi > 0 || st > 0) {
                    int nfl = 1 + (int)(smix64(&rng) % 2);
                    for (int f = 0; f < nfl; f++) {
                        int r = (int)(smix64(&rng) % 6);
                        int col = 6 + (int)(smix64(&rng) % 12);
                        cand[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                    }
                }
                l_tested++;
                if (!is_tight_c6(cand, coefs, total)) continue;
                l_tight++;
                memcpy(H, cand, 108);
                if ((st % 2) != 0 && eval_cnt >= 2) continue;
                eval_cnt++;

                mitm18_cube(H, cnt_L, touched, mw);
                for (int i = 0; i <= 18; i++) rem[i] = mw[i] - base18[i];
                for (int i = 0; i < 16; i++) q[i] = 0;
                for (int i = 18; i >= 3; i--) {
                    int cf = rem[i]; q[i - 3] = cf;
                    rem[i - 3] -= cf; rem[i - 2] += cf; rem[i - 1] += 2 * cf; rem[i] -= cf;
                }
                int rb = (rem[0] || rem[1] || rem[2] || q[0] || q[1] || q[2]) ? 1 : 0;
                if (rb) l_rbad++;
                int hp = 0; double r1 = 0.0, r2 = 0.0, p1 = 1.0, p2 = 1.0;
                for (int i = 0; i < 13; i++) {
                    R[i] = q[i + 3];
                    if (R[i] > 0) hp = 1;
                    r1 += (double)R[i] * p1; p1 *= u1;
                    r2 += (double)R[i] * p2; p2 *= u2;
                }
                int e1 = 0; double eu = 0.0, de = 0.0, pw = 1.0;
                for (int w = 0; w <= 18; w++) {
                    e1 += mw[w]; eu += (double)mw[w] * pw; de += (double)w * (double)mw[w] * pw; pw *= u1;
                }
                double mu = de / (18.0 * eu);
                if (hp) l_rpos++;
                if (r1 > 1e-9) l_ru1++;
                if (r2 > 1e-9) l_ru2++;
                if (e1 < 729) l_e1++;
                if (mu < mu_hp - 1e-9) l_mlt++;

                int anomaly = (rb || hp || r1 > 1e-9 || e1 < 729 || mu < mu_hp - 1e-9);
                int cur_k;
                #pragma omp atomic read
                cur_k = n_keep;
                if (anomaly || cur_k < max_keep) {
                    /* Compute wt3_perp only for kept codes. */
                    int wt3 = 0;
                    for (int idx = 1; idx < total; idx++) {
                        const uint8_t *cf = coefs + idx * 6;
                        int wt = 0;
                        for (int j = 0; j < n; j++) {
                            int r = (cf[0] * H[j] + cf[1] * H[n + j] + cf[2] * H[2 * n + j]
                                   + cf[3] * H[3 * n + j] + cf[4] * H[4 * n + j] + cf[5] * H[5 * n + j]) % 7;
                            if (r) wt++;
                        }
                        if (wt == 3) wt3++;
                    }
                    if (wt3 < l_mw3) l_mw3 = wt3;
                    #pragma omp critical
                    {
                        int p_idx = -1;
                        for (int pi = 0; pi < n_polys; pi++) {
                            if (memcmp(seen_mw[pi], mw, 19 * sizeof(int)) == 0) { p_idx = pi; break; }
                        }
                        if ((anomaly || p_idx < 0 || poly_counts[p_idx] < 2) && n_keep < max_keep) {
                            if (p_idx < 0 && n_polys < max_keep) {
                                p_idx = n_polys++;
                                memcpy(seen_mw[p_idx], mw, 19 * sizeof(int));
                                poly_counts[p_idx] = 1;
                            } else if (p_idx >= 0) poly_counts[p_idx]++;
                            int slot = n_keep++;
                            memcpy(H_out + (size_t)slot * 108, H, 108);
                            memcpy(mw_out + (size_t)slot * 19, mw, 19 * sizeof(int));
                            memcpy(R_out + (size_t)slot * 13, R, 13 * sizeof(int));
                            wt3_out[slot] = wt3;
                            mu_out[slot] = mu;
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            total_tested += l_tested; total_tight += l_tight; total_rbad += l_rbad;
            total_rpos += l_rpos; total_ru1 += l_ru1; total_ru2 += l_ru2;
            total_e1 += l_e1; total_mlt += l_mlt;
            if (l_mw3 < min_wt3) min_wt3 = l_mw3;
        }
        free(touched); free(cnt_L);
    }
    stats_out[0] = sc_diff; stats_out[1] = total_tested; stats_out[2] = total_tight;
    stats_out[3] = n_polys; stats_out[4] = total_rbad;   stats_out[5] = total_rpos;
    stats_out[6] = total_ru1; stats_out[7] = total_ru2;  stats_out[8] = total_e1;
    stats_out[9] = total_mlt; stats_out[10] = min_wt3;
    *n_found_out = n_keep;
    free(seen_mw); free(poly_counts); free(coefs);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m58a_tmp.c"
    sp = tmp_dir / "_m58a_tmp.so"
    cp.write_text(C_M58A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.hunt_irred_tight.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.collect_n18_c6_codes.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    return lib


def verify_thm_58a1_cosets_and_n9_towers(u1: float, mu_hp: float) -> dict:
    # 1. Exact coset polynomials C_y(s) for y = 0..6 of H^perp = {z : z0+2z1+3z2 = 0 mod 7}
    cosets = [[0, 0, 0, 0] for _ in range(7)]
    for z in itertools.product((-1, 0, 1), repeat=3):
        y = (z[0] + 2 * z[1] + 3 * z[2]) % 7
        wt = sum(1 for v in z if v != 0)
        cosets[y][wt] += 1
    assert cosets[0] == [1, 0, 0, 2]
    for y in range(1, 7):
        assert cosets[y] == [0, 1, 2, 1], f"y={y}: {cosets[y]}"

    # 2. Exact nonlinear c=3 (n=9, |I_3|=49^3) iterated fiber-twist towers!
    # E_{I_3}(s) = (1/49^2) sum_{x1,y1 in H^perp, x1-y1 in {-1,0,1}^3} s^{w1}
    #              * sum_{x2 in H^perp, z2 in {-1,0,1}^3} s^{w2}
    #              * C_{syn(t3(x1,x2+t2(x1)) - t3(y1,x2+z2+t2(y1)))}(s)
    # Wait: even simpler! Fix delta_2 = (t2(x1) - t2(y1)) in F_7^3, let x2 run over H^perp, y2 = x2 - z2 - delta_2 in H^perp!
    # Instead just take t3 depending only on (x1, y1)? No, t3(x1, x2) genuinely depends on x2 too!
    # Loop over (x1, y1) in hp_in_cube (147 pairs total!), and (x2, y2) in hp x hp where (x2 - y2 + t2(x1) - t2(y1)) in {-1,0,1}^3!
    # Wait: 147 * 49 * 49 = 352,947 iterations in Python (~0.15 s per mode -> 10 modes = 1.5 s!).
    hp = [p for p in itertools.product(range(7), repeat=3) if (p[0] + 2 * p[1] + 3 * p[2]) % 7 == 0]
    hp_syn = [0] * 343
    for a, b, c in itertools.product(range(7), repeat=3):
        hp_syn[(a * 7 + b) * 7 + c] = (a + 2 * b + 3 * c) % 7
    lee_tab = [0, 1, 2, 3, 3, 2, 1]
    hp_pairs_cube = []
    for i, x in enumerate(hp):
        for j, y in enumerate(hp):
            d = [lee_tab[(x[k] - y[k]) % 7] for k in range(3)]
            if max(d) <= 1:
                hp_pairs_cube.append((i, j, d[0] + d[1] + d[2]))
    # Precompute for each shift delta in F_7^3 the list of (i2, j2, w2) with x2-y2+delta in {-1,0,1}^3
    rng = random.Random(5801)
    p = [Fraction(1), Fraction(-1), Fraction(-2), Fraction(1)]
    base9 = [Fraction(1), Fraction(0), Fraction(0), Fraction(6), Fraction(0), Fraction(0), Fraction(12), Fraction(0), Fraction(0), Fraction(8)]
    c0_poly = [1, 0, 0, 2]
    cy_poly = [0, 1, 2, 1]
    target_u1 = (1.0 + 2.0 * u1 ** 3) ** 3

    max_err = 0.0
    all_q_np = 0
    bad_rem = 0
    samples = []
    # Only need 49^2 pairs of block-2 for the subset of 147 block-1 pairs!
    # Cache valid (i2, j2, w2) per shift syndrome? No, t3 depends on exact x2, y2, so cache per delta_idx.
    for mode in range(6):
        if mode == 0:
            t2 = [(0, 0, 0) for _ in range(49)]
            t3_s = [0 for _ in range(49 * 49)]
        elif mode == 1:
            t2 = [((a * b) % 7, (a * a) % 7, 0) for a, b, _ in hp]
            t3_s = [(i * i + j * 3) % 7 for i in range(49) for j in range(49)]
        elif mode == 2:
            t2 = [(0, 0, 1) if a < 3 else (0, 0, 0) for a, _, _ in hp]
            t3_s = [((i ^ j) % 7) for i in range(49) for j in range(49)]
        else:
            t2 = [(rng.randrange(7), rng.randrange(7), rng.randrange(7)) for _ in range(49)]
            t3_s = [rng.randrange(7) for _ in range(49 * 49)]

        delta_cache: dict[tuple[int, int, int], list[tuple[int, int, int]]] = {}
        mw_num = [0] * 10
        for i1, j1, w1 in hp_pairs_cube:
            d = ((t2[i1][0] - t2[j1][0]) % 7, (t2[i1][1] - t2[j1][1]) % 7, (t2[i1][2] - t2[j1][2]) % 7)
            lst = delta_cache.get(d)
            if lst is None:
                lst = []
                for i2, x2 in enumerate(hp):
                    for j2, y2 in enumerate(hp):
                        a0 = lee_tab[(x2[0] - y2[0] + d[0]) % 7]
                        if a0 > 1: continue
                        a1 = lee_tab[(x2[1] - y2[1] + d[1]) % 7]
                        if a1 > 1: continue
                        a2 = lee_tab[(x2[2] - y2[2] + d[2]) % 7]
                        if a2 > 1: continue
                        lst.append((i2, j2, a0 + a1 + a2))
                delta_cache[d] = lst
            b1i = i1 * 49
            b1j = j1 * 49
            for i2, j2, w2 in lst:
                dsyn = (t3_s[b1i + i2] - t3_s[b1j + j2]) % 7
                cp3 = c0_poly if dsyn == 0 else cy_poly
                w12 = w1 + w2
                for w3 in range(4):
                    mw_num[w12 + w3] += cp3[w3]
        # Exact normalization: sum over (x1, y1, x2, y2) divided by |I_2| = 49^2 = 2401!
        denom = 2401
        eu = sum((mw_num[w] / denom) * (u1 ** w) for w in range(10))
        err = abs(eu - target_u1)
        if err > max_err: max_err = err
        rem = [Fraction(mw_num[w], denom) - base9[w] for w in range(10)]
        q = [Fraction(0)] * 7
        for i in range(9, 2, -1):
            cf = rem[i]; q[i - 3] = cf
            for j in range(4): rem[i - 3 + j] -= cf * p[j]
        if rem[0] != 0 or rem[1] != 0 or rem[2] != 0: bad_rem += 1
        mxq = max(q)
        if mxq <= 0: all_q_np += 1
        e1 = sum(mw_num) / denom
        mu = sum(w * (mw_num[w] / denom) * (u1 ** w) for w in range(10)) / (9.0 * eu)
        samples.append({
            "mode": mode, "E_1": round(e1, 6), "mu_u1": mu, "all_q_nonpos": bool(mxq <= 0),
            "q_coef": [round(float(v), 5) for v in q], "E_u1_err": err,
        })
    return {
        "coset_0": cosets[0], "coset_nonzero_all_eq": True, "coset_nonzero_poly": cosets[1],
        "n9_nl_towers_tested": len(samples), "max_E_u1_err": max_err,
        "bad_rem": bad_rem, "all_q_nonpos": all_q_np, "samples": samples,
    }


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    u2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # === 58-A1: Thm 58-A1 Coset Identity & Exact n=9 Nonlinear Fiber-Tower Proof Verification ===
    print("=== 58-A1: Thm 58-A1 Coset Identity & Nonlinear n=9 Towers ===", flush=True)
    t58 = verify_thm_58a1_cosets_and_n9_towers(u1, mu_hp)
    print(f"  C_0={t58['coset_0']} C_y={t58['coset_nonzero_poly']} | n=9 NL towers: {t58['all_q_nonpos']}/{t58['n9_nl_towers_tested']} all_q<=0, max_err={t58['max_E_u1_err']:.2e}", flush=True)

    # === 58-A2a: Exhaustive n=6 wt3_perp histogram & Non-tight m_1=m_2=0 check ===
    print("\n=== 58-A2: Exhaustive n=6 wt3_perp, Non-Tight m_1=m_2=0, & Irreducible SA Hunt ===", flush=True)
    pairs = [(0, 0)] + [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cfs2 = [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    wt3_hist_6 = Counter()
    for comb in itertools.combinations_with_replacement(range(25), 4):
        H0 = [1, 0] + [pairs[k][0] for k in comb]
        H1 = [0, 1] + [pairs[k][1] for k in comb]
        if not all(any(((c0 * H0[j] + c1 * H1[j]) % 7) in (3, 4) for j in range(6)) for c0, c1 in cfs2):
            continue
        w3 = 0
        for c0, c1 in itertools.product(range(7), repeat=2):
            if c0 == 0 and c1 == 0: continue
            if sum(1 for j in range(6) if (c0 * H0[j] + c1 * H1[j]) % 7 != 0) == 3: w3 += 1
        wt3_hist_6[w3] += 1
    print(f"  n=6 c=2 tight (207): wt3_perp hist = {dict(sorted(wt3_hist_6.items()))} (wt3==0 count: {wt3_hist_6[0]})", flush=True)

    # Non-tight m_1 = m_2 = 0 check at n=6, c=2
    rng = random.Random(5802)
    cube6 = list(itertools.product((-1, 0, 1), repeat=6))
    nt_m12_0 = 0
    nt_m3_gt2 = 0
    nt_m34_gt2 = 0
    nt_max_m34 = 0
    nt_example = None
    for _ in range(4000):
        H0 = [1, 0] + [rng.randrange(7) for _ in range(4)]
        H1 = [0, 1] + [rng.randrange(7) for _ in range(4)]
        mw = [0] * 7
        for x in cube6:
            if sum(x[j] * H0[j] for j in range(6)) % 7 == 0 and sum(x[j] * H1[j] for j in range(6)) % 7 == 0:
                mw[sum(1 for v in x if v != 0)] += 1
        if mw[1] == 0 and mw[2] == 0:
            nt_m12_0 += 1
            m3 = mw[3] // 2
            m4 = mw[4] // 2
            if m3 > 2: nt_m3_gt2 += 1
            if m3 + m4 > 2:
                nt_m34_gt2 += 1
                if nt_example is None:
                    nt_example = {"H": [H0, H1], "mw": mw, "m3": m3, "m4": m4}
            if m3 + m4 > nt_max_m34: nt_max_m34 = m3 + m4
    print(f"  n=6 non-tight m1=m2=0: {nt_m12_0}/4000 | m3>2: {nt_m3_gt2} | m3+m4>2: {nt_m34_gt2} (max m3+m4={nt_max_m34})", flush=True)

    # Adversarial SA hunt for wt3_perp == 0 irreducible tight codes at n=9, c=3 and n=12, c=4
    irred_res = {}
    for c, n_restarts, n_steps in [(3, 256, 300), (4, 160, 200)]:
        n = 3 * c
        deg_r = n - 5
        max_keep = 200
        Hb = np.zeros(max_keep * c * n, dtype=np.uint8)
        mwb = np.zeros(max_keep * (n + 1), dtype=np.int32)
        w3b = np.zeros(max_keep, dtype=np.int32)
        Rb = np.zeros(max_keep * deg_r, dtype=np.int32)
        mub = np.zeros(max_keep, dtype=np.float64)
        frb = np.zeros(max_keep, dtype=np.int32)
        stb = np.zeros(10, dtype=np.int32)
        nf = ctypes.c_int(0)
        th = time.time()
        lib.hunt_irred_tight(
            c, n_restarts, n_steps, max_keep, n_threads, u1,
            Hb.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            mwb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            w3b.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            Rb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            mub.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            frb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            stb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            ctypes.byref(nf),
        )
        dt = time.time() - th
        n_kept = nf.value
        irred_examples = []
        rand_examples = []
        for i in range(n_kept):
            row = {
                "wt3_perp": int(w3b[i]), "from_rand": int(frb[i]), "mu_u1": float(mub[i]),
                "mw": [int(mwb[i * (n + 1) + w]) for w in range(n + 1)],
                "R_coef": [int(Rb[i * deg_r + k]) for k in range(deg_r)],
                "E_1": int(sum(mwb[i * (n + 1) + w] for w in range(n + 1))),
                "H": [[int(Hb[i * c * n + r * n + col]) for col in range(n)] for r in range(c)],
            }
            if row["wt3_perp"] == 0 and len(irred_examples) < 10:
                irred_examples.append(row)
            if row["from_rand"] == 1 and len(rand_examples) < 6:
                rand_examples.append(row)
        irred_res[f"n{n}_c{c}"] = {
            "elapsed_s": round(dt, 2),
            "tight_total": int(stb[0]), "irred_total": int(stb[1]),
            "tight_from_rand": int(stb[2]), "irred_from_rand": int(stb[3]),
            "min_wt3_perp": int(stb[4]), "rem_bad": int(stb[5]),
            "R_pos_coef": int(stb[6]), "R_u1_pos": int(stb[7]),
            "E1_lt_3c": int(stb[8]), "mu_lt_hp": int(stb[9]),
            "n_kept": n_kept, "irred_examples": irred_examples, "rand_examples": rand_examples,
        }
        print(
            f"  HUNT n={n} c={c} ({dt:.2f}s): tight={int(stb[0])} (rand={int(stb[2])}), "
            f"IRRED(wt3=0)={int(stb[1])} (rand={int(stb[3])}), min_wt3={int(stb[4])}, "
            f"rem_bad={int(stb[5])}, R_pos={int(stb[6])}, R_u1_pos={int(stb[7])}, "
            f"E1<3^c={int(stb[8])}, mu<hp={int(stb[9])}",
            flush=True,
        )

    # === 58-A3: Exact n=18, c=6 Meet-in-the-Middle Tight Census ===
    print("\n=== 58-A3: Exact n=18, c=6 Tight Census (MITM 3^9+3^9, 32c OpenMP) ===", flush=True)
    max_k18 = 400
    H18 = np.zeros(max_k18 * 108, dtype=np.uint8)
    mw18 = np.zeros(max_k18 * 19, dtype=np.int32)
    R18 = np.zeros(max_k18 * 13, dtype=np.int32)
    w3_18 = np.zeros(max_k18, dtype=np.int32)
    mu18 = np.zeros(max_k18, dtype=np.float64)
    st18 = np.zeros(11, dtype=np.int32)
    nf18 = ctypes.c_int(0)
    t18 = time.time()
    lib.collect_n18_c6_codes(
        256, 12, max_k18, n_threads, u1, u2,
        H18.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        mw18.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        R18.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        w3_18.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        mu18.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        st18.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        ctypes.byref(nf18),
    )
    dt18 = time.time() - t18
    assert int(st18[0]) == 0, f"n=18 MITM self-check FAILED: {int(st18[0])}"
    n_k18 = nf18.value
    poly18: dict[tuple[int, ...], dict] = {}
    max_m3_18 = 0; max_m34_18 = 0; min_e1_18 = 10 ** 9; min_mu_18 = 1e9
    for i in range(n_k18):
        mw = [int(mw18[i * 19 + w]) for w in range(19)]
        R = [int(R18[i * 13 + k]) for k in range(13)]
        e1 = sum(mw); m3 = mw[3] // 2; m4 = mw[4] // 2; mu = float(mu18[i])
        if m3 > max_m3_18: max_m3_18 = m3
        if m3 + m4 > max_m34_18: max_m34_18 = m3 + m4
        if e1 < min_e1_18: min_e1_18 = e1
        if mu < min_mu_18: min_mu_18 = mu
        pk = tuple(mw)
        if pk not in poly18:
            poly18[pk] = {
                "mw": mw, "m3": m3, "m4": m4, "E_1": e1, "R_coef": R, "wt3_perp": int(w3_18[i]),
                "mu_u1": mu, "all_R_nonpos": all(v <= 0 for v in R),
                "H": [[int(H18[i * 108 + r * 18 + col]) for col in range(18)] for r in range(6)],
            }
    poly18_list = sorted(poly18.values(), key=lambda x: (x["mu_u1"], x["wt3_perp"]))
    print(
        f"  n=18 c=6 ({dt18:.2f}s, MITM self-check=0): tested={int(st18[1])}, tight={int(st18[2])}, "
        f"kept={n_k18}, polys={len(poly18_list)}, rem_bad={int(st18[4])}, "
        f"R_pos={int(st18[5])}, R_u1_pos={int(st18[6])}, R_u2_pos={int(st18[7])}, "
        f"E1<729={int(st18[8])}, mu<hp={int(st18[9])}, min_wt3={int(st18[10])} | "
        f"max_m3={max_m3_18}, max_m3+m4={max_m34_18}, min_E1={min_e1_18}, min_mu={min_mu_18:.8f}",
        flush=True,
    )
    for row in poly18_list[:6]:
        print(f"    mu={row['mu_u1']:.6f} m3={row['m3']} m4={row['m4']} E1={row['E_1']:4d} wt3p={row['wt3_perp']:2d} np={row['all_R_nonpos']} R={row['R_coef'][:7]}...", flush=True)

    out = {
        "move": "58-A",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": round(time.time() - t0, 3),
        "constants": {"u1": u1, "u2": u2, "mu_hp": mu_hp},
        "m58_a1_fiber_tower_thm": t58,
        "m58_a2_n6_wt3_hist": {str(k): v for k, v in sorted(wt3_hist_6.items())},
        "m58_a2_n6_nontight_m12_0": {
            "tested": 4000, "m1_m2_zero": nt_m12_0, "m3_gt_2": nt_m3_gt2,
            "m3_plus_m4_gt_2": nt_m34_gt2, "max_m3_plus_m4": nt_max_m34, "example": nt_example,
        },
        "m58_a2_irred_hunt": irred_res,
        "m58_a3_n18_c6": {
            "elapsed_s": round(dt18, 2),
            "mitm_self_check_diff": int(st18[0]),
            "total_tested": int(st18[1]), "total_tight": int(st18[2]),
            "n_kept": n_k18, "n_distinct_polys": len(poly18_list),
            "rem_bad": int(st18[4]), "R_pos_coef": int(st18[5]),
            "R_u1_pos": int(st18[6]), "R_u2_pos": int(st18[7]),
            "E1_lt_729": int(st18[8]), "mu_lt_hp": int(st18[9]),
            "min_wt3_perp": int(st18[10]),
            "max_m3": max_m3_18, "max_m3_plus_m4": max_m34_18,
            "min_E1": min_e1_18, "min_mu": min_mu_18,
            "top_15_polys": poly18_list[:15],
        },
        "verdict": {
            "t1c1_all_holds": bool(irred_res["n9_c3"]["mu_lt_hp"] == 0 and irred_res["n12_c4"]["mu_lt_hp"] == 0 and int(st18[9]) == 0),
            "conj_55a2_all_holds": bool(irred_res["n9_c3"]["R_pos_coef"] == 0 and irred_res["n12_c4"]["R_pos_coef"] == 0 and int(st18[5]) == 0),
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 58-A saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s | verdict={out['verdict']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
