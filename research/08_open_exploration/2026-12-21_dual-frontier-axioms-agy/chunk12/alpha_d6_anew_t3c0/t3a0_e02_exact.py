#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact 3-layer forward slab polytope `t3_a0_e02` (55D) on {0, 1, 2} x Z_7^2:
    (q_0[1..7], q_1[1..7], q_2[0..9], e_{11}[1..7], e_{01}[1..7], e_{12}[1..7], e_{02}[0..9])

Strictly dominates Chunk 11's 45D `t3_a0` by adding ALL 10 dx=2 cross-layer pairs e_{02}[0..9]
(ORB10, including (0,0,2) [+0.332], (0,1,2) [+0.158], (1,1,2) [+0.090]) between:
    L = J_0  (contains (0,0)! avg size s_0 = 3.78 at k=15)
    R = J_2  (unrestricted!   avg size s_2 = 2.36 at k=15)
separated by the small middle layer:
    M = J_1  (in U_0 = Z_7^2 \\ N[(0,0)]! avg size s_1 = 1.97 at k=15).

For every I in IS(C_7^3) and anchor w in I (I_w = I - w ni 0):
    M in IS(U_0)
    L in IS(Z_7^2 \\ N[M]) with (0,0) in L  (equivalently L = {(0,0)} cup L', L' in IS(U_0 \\ N[M]))
    R in IS(Z_7^2 \\ N[M])  (note: R and L interact ONLY through e_{02}!).

Since e_{00} and e_{22} are excluded, for every fixed (M, L) the inner max over R in IS(U(M))
is 100% LINEAR and solved EXACTLY in O(1) by the full 7-row cyclic C_7 x C_7 transfer-matrix DP
(29 states per row, 127 compatible transitions/pair), and small |U(M)| <= 12 uses exact mwis_fast!
Note on e_{02}[o]:
    e_{02}[o] = (1 / mult10[o]) * sum_{u in L, v in R : orb10(v - u) == o} 1
    (equals 49 * pair_layer_map(0, 2)[o] on any B_3-symmetric z).
    The u=(0,0) term is simply (1/mult10[o]) * #{v in R : orb10(v) == o}, added directly to w_R!
"""
from __future__ import annotations

import ctypes
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
C11 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_d6_anew_2color")
for _p in (str(HERE), str(C11), str(C10), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402
import joint_p2 as jp  # noqa: E402
import twocolor_slab as tc  # noqa: E402
import threelayer_c0 as t3c  # noqa: E402

Q = 7
ORB8 = jp.ORB8
MULT8 = jp.MULT8
ORB10 = jp.ORB10
ORB10_IDX = jp.ORB10_IDX
MULT10 = jp.MULT10

C_SOURCE = r"""
#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include <pthread.h>

/* Full 7-row cyclic C_7 x C_7 transfer-matrix DP for max_{R in IS(U)} r(R)
 * for ANY subset U subseteq Z_7^2 (49 vertices)! */

static int g_init = 0;
static uint8_t g_c7_bits[29];
static int g_cc_cnt[29];
static int g_cc_prev[29][29];

static int masks_compat(uint8_t a, uint8_t b) {
    for (int za = 0; za < 7; ++za) {
        if (!((a >> za) & 1)) continue;
        for (int zb = 0; zb < 7; ++zb) {
            if (!((b >> zb) & 1)) continue;
            int d = (za > zb) ? (za - zb) : (zb - za);
            if (d == 6) d = 1;
            if (d <= 1) return 0;
        }
    }
    return 1;
}

static void init_c7_dp(void) {
    if (g_init) return;
    int nc = 0;
    for (int m = 0; m < 128; ++m) {
        int ok = 1;
        for (int i = 0; i < 7; ++i) {
            if (!((m >> i) & 1)) continue;
            if ((m >> ((i + 1) % 7)) & 1) { ok = 0; break; }
        }
        if (ok) g_c7_bits[nc++] = (uint8_t)m;
    }
    for (int s = 0; s < 29; ++s) {
        int c = 0;
        for (int p = 0; p < 29; ++p)
            if (masks_compat(g_c7_bits[p], g_c7_bits[s])) g_cc_prev[s][c++] = p;
        g_cc_cnt[s] = c;
    }
    g_init = 1;
}

typedef struct {
    uint32_t ok[7];
    uint8_t n_ok[7];
    uint8_t list[7][29];
} C7Filter;

static inline void build_c7_filter(uint64_t u_mask, C7Filter *rf) {
    for (int y = 0; y < 7; ++y) {
        uint8_t rbits = (uint8_t)((u_mask >> (y * 7)) & 0x7Fu);
        uint32_t om = 0u;
        uint8_t cnt = 0;
        for (int s = 0; s < 29; ++s) {
            if ((g_c7_bits[s] & ~rbits) == 0) {
                om |= (1u << s);
                rf->list[y][cnt++] = (uint8_t)s;
            }
        }
        rf->ok[y] = om;
        rf->n_ok[y] = cnt;
    }
}

static inline void compute_rw(const double r[49], const C7Filter *rf, double rw[7][29]) {
    for (int y = 0; y < 7; ++y) {
        const double *ry = r + y * 7;
        int cnt = rf->n_ok[y];
        for (int i = 0; i < cnt; ++i) {
            int s = rf->list[y][i];
            uint8_t bm = g_c7_bits[s];
            double v = 0.0;
            for (int z = 0; z < 7; ++z) if (bm & (1u << z)) v += ry[z];
            rw[y][s] = v;
        }
    }
}

static double dp_c7_val(const double r[49], const C7Filter *rf) {
    double rw[7][29];
    compute_rw(r, rf, rw);
    double best = 0.0;
    double d[7][29];
    for (int i0 = 0; i0 < rf->n_ok[0]; ++i0) {
        int s0 = rf->list[0][i0];
        double v0 = rw[0][s0];
        uint32_t ok1 = rf->ok[1];
        for (int i1 = 0; i1 < rf->n_ok[1]; ++i1) d[1][rf->list[1][i1]] = -1e300;
        for (int k = 0; k < g_cc_cnt[s0]; ++k) {
            int s1 = g_cc_prev[s0][k];
            if (ok1 & (1u << s1)) d[1][s1] = v0 + rw[1][s1];
        }
        for (int y = 2; y <= 5; ++y) {
            uint32_t okp = rf->ok[y - 1];
            int cnt = rf->n_ok[y];
            for (int iy = 0; iy < cnt; ++iy) {
                int s = rf->list[y][iy];
                double mx = -1e300;
                for (int k = 0; k < g_cc_cnt[s]; ++k) {
                    int p = g_cc_prev[s][k];
                    if ((okp & (1u << p)) && d[y - 1][p] > mx) mx = d[y - 1][p];
                }
                d[y][s] = mx + rw[y][s];
            }
        }
        uint32_t ok5 = rf->ok[5], ok6 = rf->ok[6];
        for (int j = 0; j < g_cc_cnt[s0]; ++j) {
            int s = g_cc_prev[s0][j];
            if (!(ok6 & (1u << s))) continue;
            double mx = -1e300;
            for (int k = 0; k < g_cc_cnt[s]; ++k) {
                int p = g_cc_prev[s][k];
                if ((ok5 & (1u << p)) && d[5][p] > mx) mx = d[5][p];
            }
            double val = mx + rw[6][s];
            if (val > best) best = val;
        }
    }
    return best;
}

static double dp_c7_rec(const double r[49], const C7Filter *rf, uint64_t *out_mask) {
    double rw[7][29];
    compute_rw(r, rf, rw);
    double best = -1e300;
    int bs[7] = {0,0,0,0,0,0,0};
    double d[7][29];
    int pv[7][29];
    for (int i0 = 0; i0 < rf->n_ok[0]; ++i0) {
        int s0 = rf->list[0][i0];
        double v0 = rw[0][s0];
        uint32_t ok1 = rf->ok[1];
        for (int s = 0; s < 29; ++s) { d[1][s] = -1e300; pv[1][s] = -1; }
        for (int k = 0; k < g_cc_cnt[s0]; ++k) {
            int s1 = g_cc_prev[s0][k];
            if (ok1 & (1u << s1)) { d[1][s1] = v0 + rw[1][s1]; pv[1][s1] = s0; }
        }
        for (int y = 2; y <= 5; ++y) {
            uint32_t okp = rf->ok[y - 1];
            int cnt = rf->n_ok[y];
            for (int iy = 0; iy < cnt; ++iy) {
                int s = rf->list[y][iy];
                double mx = -1e300; int bp = -1;
                for (int k = 0; k < g_cc_cnt[s]; ++k) {
                    int p = g_cc_prev[s][k];
                    if ((okp & (1u << p)) && d[y - 1][p] > mx) { mx = d[y - 1][p]; bp = p; }
                }
                d[y][s] = mx + rw[y][s]; pv[y][s] = bp;
            }
        }
        uint32_t ok5 = rf->ok[5], ok6 = rf->ok[6];
        for (int j = 0; j < g_cc_cnt[s0]; ++j) {
            int s = g_cc_prev[s0][j];
            if (!(ok6 & (1u << s))) continue;
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < g_cc_cnt[s]; ++k) {
                int p = g_cc_prev[s][k];
                if ((ok5 & (1u << p)) && d[5][p] > mx) { mx = d[5][p]; bp = p; }
            }
            double val = mx + rw[6][s];
            if (val > best) {
                best = val;
                bs[6] = s; bs[5] = bp;
                bs[4] = pv[5][bs[5]];
                bs[3] = pv[4][bs[4]];
                bs[2] = pv[3][bs[3]];
                bs[1] = pv[2][bs[2]];
                bs[0] = s0;
            }
        }
    }
    uint64_t mask = 0ULL;
    for (int y = 0; y < 7; ++y) {
        uint8_t bm = g_c7_bits[bs[y]];
        for (int z = 0; z < 7; ++z) if (bm & (1u << z)) mask |= (1ULL << (y * 7 + z));
    }
    *out_mask = mask;
    return best;
}

static double mwis_fast(int n, const uint64_t *adj_u, const double *w, int max_sz, uint64_t *out_mask, int64_t *nodes) {
    int pv[49]; double pw[49]; int m = 0; double tot = 0.0;
    for (int i = 0; i < n; ++i) if (w[i] > 0.0) { pv[m] = i; pw[m] = w[i]; tot += w[i]; m++; }
    if (m == 0 || max_sz <= 0) { *out_mask = 0ULL; return 0.0; }
    for (int i = 1; i < m; ++i) {
        int kv = pv[i]; double kw = pw[i]; int j = i - 1;
        while (j >= 0 && pw[j] < kw) { pv[j+1] = pv[j]; pw[j+1] = pw[j]; --j; }
        pv[j+1] = kv; pw[j+1] = kw;
    }
    uint64_t am[49];
    for (int i = 0; i < m; ++i) {
        uint64_t a = 0ULL, orig = adj_u[pv[i]];
        for (int j = 0; j < m; ++j) if ((orig >> pv[j]) & 1ULL) a |= (1ULL << j);
        am[i] = a;
    }
    double best = 0.0; uint64_t best_m = 0ULL;
    uint64_t st_rem[50], st_cur[50]; double st_val[50], st_sum[50]; int st_sz[50];
    int sp = 0;
    st_rem[sp] = (m == 64) ? ~0ULL : ((1ULL << m) - 1ULL);
    st_val[sp] = 0.0; st_sum[sp] = tot; st_cur[sp] = 0ULL; st_sz[sp] = 0; sp++;
    while (sp > 0) {
        sp--; *nodes += 1;
        uint64_t rem = st_rem[sp], cur = st_cur[sp]; double cv = st_val[sp], rsum = st_sum[sp]; int csz = st_sz[sp];
        if (cv > best) { best = cv; best_m = cur; }
        if (!rem || csz >= max_sz) continue;
        if (cv + rsum + 1e-12 <= best) continue;
        int v = __builtin_ctzll(rem); uint64_t bit = 1ULL << v; uint64_t rem_out = rem ^ bit; double wv = pw[v];
        if (cv + (rsum - wv) + 1e-12 > best) {
            st_rem[sp] = rem_out; st_val[sp] = cv; st_sum[sp] = rsum - wv; st_cur[sp] = cur; st_sz[sp] = csz; sp++;
        }
        uint64_t rem_in = rem_out & ~am[v]; double isum = 0.0; uint64_t t = rem_in;
        while (t) { int u = __builtin_ctzll(t); t ^= (1ULL << u); isum += pw[u]; }
        if (cv + wv + isum + 1e-12 > best) {
            st_rem[sp] = rem_in; st_val[sp] = cv + wv; st_sum[sp] = isum; st_cur[sp] = cur | bit; st_sz[sp] = csz + 1; sp++;
        }
    }
    uint64_t om = 0ULL;
    for (int i = 0; i < m; ++i) if ((best_m >> i) & 1ULL) om |= (1ULL << pv[i]);
    *out_mask = om;
    return best;
}

typedef struct {
    int n_u;
    int vs[49];
    uint64_t adj_u[49];
    double wL_u[49];
    double wR_u[49];
    double A_u[49][49];
    double row_pos[49];
    C7Filter rf_u;
    int use_dp;
    int max_sz;
    double best;
    uint64_t best_L;
    uint64_t best_R;
    int found;
    int64_t nodes;
} A0E02Ctx;

static inline double mwis_r_val(const A0E02Ctx *ctx, const double *w_local) {
    if (!ctx->use_dp) {
        uint64_t dum = 0ULL; int64_t dn = 0;
        return mwis_fast(ctx->n_u, ctx->adj_u, w_local, ctx->max_sz, &dum, &dn);
    }
    double r49[49];
    for (int i = 0; i < 49; ++i) r49[i] = 0.0;
    for (int i = 0; i < ctx->n_u; ++i) r49[ctx->vs[i]] = w_local[i];
    return dp_c7_val(r49, &ctx->rf_u);
}

static inline double mwis_r_rec(const A0E02Ctx *ctx, const double *w_local, uint64_t *out_local) {
    if (!ctx->use_dp) {
        int64_t dn = 0;
        return mwis_fast(ctx->n_u, ctx->adj_u, w_local, ctx->max_sz, out_local, &dn);
    }
    double r49[49];
    for (int i = 0; i < 49; ++i) r49[i] = 0.0;
    for (int i = 0; i < ctx->n_u; ++i) r49[ctx->vs[i]] = w_local[i];
    uint64_t gm = 0ULL;
    double v = dp_c7_rec(r49, &ctx->rf_u, &gm);
    uint64_t lm = 0ULL;
    for (int i = 0; i < ctx->n_u; ++i) if ((gm >> ctx->vs[i]) & 1ULL) lm |= (1ULL << i);
    *out_local = lm;
    return v;
}

static void dfs_L_e02(A0E02Ctx *ctx, uint64_t rem, uint64_t cur_L, double val_L, int sz_L, double r_eff[49]) {
    ctx->nodes += 1;
    int n = ctx->n_u;
    double val_R = mwis_r_val(ctx, r_eff);
    if (val_L + val_R > ctx->best) {
        uint64_t rm = 0ULL;
        double vr = mwis_r_rec(ctx, r_eff, &rm);
        if (val_L + vr > ctx->best) {
            ctx->best = val_L + vr;
            ctx->best_L = cur_L;
            ctx->best_R = rm;
            ctx->found = 1;
        }
    }
    if (!rem || sz_L >= ctx->max_sz) return;

    double r_ub[49], w_rem[49], w_rp_rem[49];
    for (int v = 0; v < n; ++v) { r_ub[v] = r_eff[v]; w_rem[v] = 0.0; w_rp_rem[v] = 0.0; }
    double l_pos = 0.0;
    uint64_t t = rem;
    while (t) {
        int u = __builtin_ctzll(t); t ^= (1ULL << u);
        if (ctx->wL_u[u] > 0.0) { w_rem[u] = ctx->wL_u[u]; l_pos += ctx->wL_u[u]; }
        w_rp_rem[u] = ctx->wL_u[u] + ctx->row_pos[u];
        for (int v = 0; v < n; ++v) if (ctx->A_u[u][v] > 0.0) r_ub[v] += ctx->A_u[u][v];
    }
    double r_ub_v = mwis_r_val(ctx, r_ub);
    if (val_L + l_pos + r_ub_v + 1e-12 <= ctx->best) return;
    if (ctx->use_dp) {
        double l_ub_v = mwis_r_val(ctx, w_rem);
        if (val_L + l_ub_v + r_ub_v + 1e-12 <= ctx->best) return;
        double l_rp_v = mwis_r_val(ctx, w_rp_rem);
        if (val_L + l_rp_v + val_R + 1e-12 <= ctx->best) return;
    }

    int pick = -1; double best_sc = -1e300;
    t = rem;
    while (t) {
        int u = __builtin_ctzll(t); t ^= (1ULL << u);
        double sc = ctx->wL_u[u] + ctx->row_pos[u];
        if (sc > best_sc) { best_sc = sc; pick = u; }
    }
    uint64_t bit = 1ULL << pick;
    uint64_t rem_out = rem ^ bit;
    for (int v = 0; v < n; ++v) r_eff[v] += ctx->A_u[pick][v];
    dfs_L_e02(ctx, rem_out & ~ctx->adj_u[pick], cur_L | bit, val_L + ctx->wL_u[pick], sz_L + 1, r_eff);
    for (int v = 0; v < n; ++v) r_eff[v] -= ctx->A_u[pick][v];
    dfs_L_e02(ctx, rem_out, cur_L, val_L, sz_L, r_eff);
}

/* Flat exact pricing for small |M| (M = empty OR |M| = 1) where L ranges over D_4-reduced cover! */
typedef struct {
    int tid;
    int n_threads;
    int32_t n_L;
    const uint8_t *l_lens;
    const uint8_t *l_verts; /* stride 9, does NOT include 0 */
    const double *wL_eff;
    const double *wR_eff;
    const double *MA;
    C7Filter rf_r;
    double init_best;
    double best_val;
    int32_t best_l_idx;
} FlatRWorker;

static void *flat_r_worker(void *p) {
    FlatRWorker *a = (FlatRWorker *)p;
    int32_t start = (int32_t)(((int64_t)a->n_L * a->tid) / a->n_threads);
    int32_t end   = (int32_t)(((int64_t)a->n_L * (a->tid + 1)) / a->n_threads);
    double best_val = a->init_best;
    int32_t best_l = -1;
    double r_eff[49];
    for (int32_t li = start; li < end; ++li) {
        int len = (int)a->l_lens[li];
        const uint8_t *lv = a->l_verts + (size_t)li * 9;
        double val_L = 0.0;
        for (int i = 0; i < 49; ++i) r_eff[i] = a->wR_eff[i];
        for (int k = 0; k < len; ++k) {
            int u = lv[k];
            val_L += a->wL_eff[u];
            const double *row = a->MA + u * 49;
            for (int v = 0; v < 49; ++v) r_eff[v] += row[v];
        }
        double val_R = dp_c7_val(r_eff, &a->rf_r);
        if (val_L + val_R > best_val) { best_val = val_L + val_R; best_l = li; }
    }
    a->best_val = best_val; a->best_l_idx = best_l;
    return NULL;
}

double price_fixed_m_flat_e02(
    uint64_t m_mask,
    uint64_t u_r_mask,   /* Z_7^2 \ N[M] */
    uint64_t u_l_mask,   /* U_0 \ N[M] */
    int32_t n_L,
    const uint8_t *l_lens,
    const uint8_t *l_verts, /* stride 9, vertices in U_0 \ N[M] */
    const uint64_t *adj49,
    const uint8_t *pair_orb8,
    const uint8_t *pair_orb10,
    const double *w0,
    const double *w1,
    const double *w2,
    const double *a11,
    const double *a01,
    const double *a12,
    const double *a02,
    int32_t n_threads,
    double init_best,
    uint64_t *out_L,
    uint64_t *out_R
) {
    init_c7_dp();
    double MA[49 * 49];
    for (int i = 0; i < 49 * 49; ++i) MA[i] = a02[pair_orb10[i]];
    double val_m = 0.0;
    int mvs[10], nm = 0;
    uint64_t tm = m_mask;
    while (tm) { int v = __builtin_ctzll(tm); tm ^= (1ULL << v); mvs[nm++] = v; }
    for (int i = 0; i < nm; ++i) {
        val_m += w1[mvs[i]] + a01[pair_orb8[mvs[i]]]; /* u=(0,0) in L contributes a01[orb8(m)]! */
        for (int j = i + 1; j < nm; ++j) val_m += a11[pair_orb8[mvs[i] * 49 + mvs[j]]];
    }
    double wL_eff[49], wR_eff[49];
    for (int u = 0; u < 49; ++u) {
        double wl = w0[u];
        double wr = w2[u] + MA[u]; /* u=(0,0) in L contributes MA[0, u] (symmetric!) to R */
        for (int i = 0; i < nm; ++i) {
            wl += a01[pair_orb8[u * 49 + mvs[i]]];
            wr += a12[pair_orb8[mvs[i] * 49 + u]];
        }
        wL_eff[u] = ((u_l_mask >> u) & 1ULL) ? wl : 0.0;
        wR_eff[u] = ((u_r_mask >> u) & 1ULL) ? wr : 0.0;
    }
    (void)adj49;
    C7Filter rf_r, rf_l;
    build_c7_filter(u_r_mask, &rf_r);
    build_c7_filter(u_l_mask, &rf_l);

    /* Fast dual-sided UB pruning before scanning L! */
    double w_rp[49], w_cp[49];
    for (int i = 0; i < 49; ++i) { w_rp[i] = 0.0; w_cp[i] = 0.0; }
    for (int i = 0; i < 49; ++i) {
        if (!((u_l_mask >> i) & 1ULL)) continue;
        double rp = 0.0;
        for (int j = 0; j < 49; ++j) if (((u_r_mask >> j) & 1ULL) && MA[i * 49 + j] > 0.0) rp += MA[i * 49 + j];
        w_rp[i] = wL_eff[i] + rp;
    }
    for (int j = 0; j < 49; ++j) {
        if (!((u_r_mask >> j) & 1ULL)) continue;
        double cp = 0.0;
        for (int i = 0; i < 49; ++i) if (((u_l_mask >> i) & 1ULL) && MA[i * 49 + j] > 0.0) cp += MA[i * 49 + j];
        w_cp[j] = wR_eff[j] + cp;
    }
    double ub1 = val_m + dp_c7_val(wL_eff, &rf_l) + dp_c7_val(w_cp, &rf_r);
    double ub2 = val_m + dp_c7_val(w_rp, &rf_l) + dp_c7_val(wR_eff, &rf_r);
    double ub_tot = (ub1 < ub2) ? ub1 : ub2;
    if (ub_tot + 1e-12 <= init_best) { *out_L = 0ULL; *out_R = 0ULL; return init_best; }

    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    FlatRWorker args[16]; pthread_t ths[16];
    for (int t = 0; t < n_threads; ++t) {
        args[t].tid = t; args[t].n_threads = n_threads;
        args[t].n_L = n_L; args[t].l_lens = l_lens; args[t].l_verts = l_verts;
        args[t].wL_eff = wL_eff; args[t].wR_eff = wR_eff; args[t].MA = MA;
        args[t].rf_r = rf_r; args[t].init_best = init_best - val_m;
    }
    if (n_threads == 1) flat_r_worker(&args[0]);
    else {
        for (int t = 1; t < n_threads; ++t) pthread_create(&ths[t], NULL, flat_r_worker, &args[t]);
        flat_r_worker(&args[0]);
        for (int t = 1; t < n_threads; ++t) pthread_join(ths[t], NULL);
    }
    double best_val = init_best; int32_t best_l = -1;
    for (int t = 0; t < n_threads; ++t) {
        if (args[t].best_l_idx >= 0 && val_m + args[t].best_val > best_val) {
            best_val = val_m + args[t].best_val; best_l = args[t].best_l_idx;
        }
    }
    if (best_l >= 0) {
        uint64_t lmask = 1ULL; /* (0,0) always in L! */
        double r_eff[49];
        for (int i = 0; i < 49; ++i) r_eff[i] = wR_eff[i];
        double vl = val_m;
        int len = (int)l_lens[best_l];
        const uint8_t *lv = l_verts + (size_t)best_l * 9;
        for (int k = 0; k < len; ++k) {
            int u = lv[k]; lmask |= (1ULL << u); vl += wL_eff[u];
            const double *row = MA + u * 49;
            for (int v = 0; v < 49; ++v) r_eff[v] += row[v];
        }
        uint64_t rmask = 0ULL;
        double vr = dp_c7_rec(r_eff, &rf_r, &rmask);
        *out_L = lmask; *out_R = rmask;
        return vl + vr;
    }
    *out_L = 0ULL; *out_R = 0ULL;
    return best_val;
}

typedef struct {
    int tid;
    int n_threads;
    int32_t n_m;
    const uint8_t *m_lens;
    const uint8_t *m_verts;
    const uint64_t *adj49;
    const uint8_t *pair_orb8;
    const double *w0;
    const double *w1;
    const double *w2;
    const double *M11;
    const double *M01;
    const double *M12;
    const double *MA; /* a02 */
    int32_t min_m_sz;
    double init_best;
    double best_val;
    int32_t best_m_idx;
    uint64_t best_L;
    uint64_t best_R;
    int64_t n_pruned;
    int64_t n_nodes;
} MGe2Worker;

static void *m_ge2_worker(void *p) {
    MGe2Worker *a = (MGe2Worker *)p;
    int32_t start = (int32_t)(((int64_t)a->n_m * a->tid) / a->n_threads);
    int32_t end   = (int32_t)(((int64_t)a->n_m * (a->tid + 1)) / a->n_threads);
    double best_val = a->init_best;
    int32_t best_m = -1;
    uint64_t best_L = 0ULL, best_R = 0ULL;
    int64_t n_pruned = 0, n_nodes = 0;
    const uint64_t full49 = (1ULL << 49) - 1ULL;
    const uint64_t u0_mask = full49 & ~a->adj49[0];
    A0E02Ctx ctx;

    for (int32_t mi = start; mi < end; ++mi) {
        int mm = (int)a->m_lens[mi];
        if (mm < a->min_m_sz) continue;
        const uint8_t *mv = a->m_verts + (size_t)mi * 9;
        double val_m = 0.0;
        uint64_t u_mask = full49;
        for (int i = 0; i < mm; ++i) {
            int v = mv[i]; val_m += a->w1[v] + a->M01[v]; /* u=(0,0) in L contributes M01[0, v] = M01[v]! */
            u_mask &= ~a->adj49[v];
            for (int j = i + 1; j < mm; ++j) val_m += a->M11[v * 49 + mv[j]];
        }
        uint64_t u_l_mask = u_mask & u0_mask; /* exclude N[(0,0)] since (0,0) in L! */
        /* Note: R lives in u_mask (CAN contain N[(0,0)]!), L' lives in u_l_mask */
        int n = 0;
        uint64_t tm = u_mask;
        while (tm) { int u = __builtin_ctzll(tm); tm ^= (1ULL << u); ctx.vs[n++] = u; }
        ctx.n_u = n;
        ctx.max_sz = 10 - mm;
        ctx.use_dp = (n > 12);
        if (ctx.use_dp) build_c7_filter(u_mask, &ctx.rf_u);
        uint64_t rem_l_local = 0ULL;
        double l_pos = 0.0;
        for (int i = 0; i < n; ++i) {
            int ui = ctx.vs[i];
            double wl = a->w0[ui], wr = a->w2[ui] + a->MA[ui];
            for (int k = 0; k < mm; ++k) {
                int mk = mv[k];
                wl += a->M01[ui * 49 + mk];
                wr += a->M12[mk * 49 + ui];
            }
            if ((u_l_mask >> ui) & 1ULL) {
                ctx.wL_u[i] = wl;
                rem_l_local |= (1ULL << i);
                if (wl > 0.0) l_pos += wl;
            } else {
                ctx.wL_u[i] = 0.0;
            }
            ctx.wR_u[i] = wr;
            uint64_t am = 0ULL, av = a->adj49[ui];
            double rp = 0.0;
            for (int j = 0; j < n; ++j) {
                if ((av >> ctx.vs[j]) & 1ULL) am |= (1ULL << j);
                double av_ij = a->MA[ui * 49 + ctx.vs[j]];
                ctx.A_u[i][j] = av_ij;
                if (av_ij > 0.0) rp += av_ij;
            }
            ctx.adj_u[i] = am;
            ctx.row_pos[i] = rp;
        }
        /* Fast sound upper bound before DFS */
        double r_ub[49];
        for (int j = 0; j < n; ++j) {
            double cp = 0.0;
            for (int i = 0; i < n; ++i) {
                if (((rem_l_local >> i) & 1ULL) && ctx.A_u[i][j] > 0.0) cp += ctx.A_u[i][j];
            }
            r_ub[j] = ctx.wR_u[j] + cp;
        }
        double r_ub_v = mwis_r_val(&ctx, r_ub);
        if (val_m + l_pos + r_ub_v + 1e-12 <= best_val) { n_pruned++; continue; }
        if (ctx.use_dp) {
            double l_ub_v = mwis_r_val(&ctx, ctx.wL_u);
            if (val_m + l_ub_v + r_ub_v + 1e-12 <= best_val) { n_pruned++; continue; }
        }
        double r_eff[49];
        for (int i = 0; i < n; ++i) r_eff[i] = ctx.wR_u[i];
        ctx.best = best_val - val_m;
        ctx.best_L = 0ULL; ctx.best_R = 0ULL; ctx.found = 0; ctx.nodes = 0;
        dfs_L_e02(&ctx, rem_l_local, 0ULL, 0.0, 0, r_eff);
        n_nodes += ctx.nodes;
        if (ctx.found) {
            best_val = val_m + ctx.best;
            best_m = mi;
            uint64_t oL = 1ULL, oR = 0ULL; /* (0,0) in L */
            for (int i = 0; i < n; ++i) {
                if ((ctx.best_L >> i) & 1ULL) oL |= (1ULL << ctx.vs[i]);
                if ((ctx.best_R >> i) & 1ULL) oR |= (1ULL << ctx.vs[i]);
            }
            best_L = oL; best_R = oR;
        }
    }
    a->best_val = best_val; a->best_m_idx = best_m; a->best_L = best_L; a->best_R = best_R;
    a->n_pruned = n_pruned; a->n_nodes = n_nodes;
    return NULL;
}

double price_t3_a0_e02_ge2(
    int32_t n_m,
    const uint8_t *m_lens,
    const uint8_t *m_verts, /* stride 9 */
    const uint64_t *adj49,
    const uint8_t *pair_orb8,
    const uint8_t *pair_orb10,
    const double *w0,
    const double *w1,
    const double *w2,
    const double *a11,
    const double *a01,
    const double *a12,
    const double *a02,
    int32_t min_m_sz,
    int32_t n_threads,
    double init_best,
    uint64_t *out_L,
    uint64_t *out_M,
    uint64_t *out_R,
    int64_t *out_n_pruned,
    int64_t *out_n_nodes
) {
    init_c7_dp();
    double M11[49 * 49], M01[49 * 49], M12[49 * 49], MA[49 * 49];
    for (int i = 0; i < 49 * 49; ++i) {
        M11[i] = a11[pair_orb8[i]];
        M01[i] = a01[pair_orb8[i]];
        M12[i] = a12[pair_orb8[i]];
        MA[i]  = a02[pair_orb10[i]];
    }
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    MGe2Worker args[16]; pthread_t ths[16];
    for (int t = 0; t < n_threads; ++t) {
        args[t].tid = t; args[t].n_threads = n_threads;
        args[t].n_m = n_m; args[t].m_lens = m_lens; args[t].m_verts = m_verts;
        args[t].adj49 = adj49; args[t].pair_orb8 = pair_orb8;
        args[t].w0 = w0; args[t].w1 = w1; args[t].w2 = w2;
        args[t].M11 = M11; args[t].M01 = M01; args[t].M12 = M12; args[t].MA = MA;
        args[t].min_m_sz = min_m_sz; args[t].init_best = init_best;
    }
    if (n_threads == 1) m_ge2_worker(&args[0]);
    else {
        for (int t = 1; t < n_threads; ++t) pthread_create(&ths[t], NULL, m_ge2_worker, &args[t]);
        m_ge2_worker(&args[0]);
        for (int t = 1; t < n_threads; ++t) pthread_join(ths[t], NULL);
    }
    double best_val = init_best;
    uint64_t bL = 0ULL, bM = 0ULL, bR = 0ULL;
    int64_t tp = 0, tn = 0;
    for (int t = 0; t < n_threads; ++t) {
        tp += args[t].n_pruned; tn += args[t].n_nodes;
        if (args[t].best_m_idx >= 0 && args[t].best_val > best_val) {
            best_val = args[t].best_val;
            int mi = args[t].best_m_idx;
            uint64_t mm = 0ULL;
            for (int i = 0; i < m_lens[mi]; ++i) mm |= (1ULL << m_verts[(size_t)mi * 9 + i]);
            bM = mm; bL = args[t].best_L; bR = args[t].best_R;
        }
    }
    *out_L = bL; *out_M = bM; *out_R = bR;
    *out_n_pruned = tp; *out_n_nodes = tn;
    return best_val;
}

double test_dp_c7(const double *r49, uint64_t u_mask, uint64_t *out_mask) {
    init_c7_dp();
    C7Filter rf;
    build_c7_filter(u_mask, &rf);
    return dp_c7_rec(r49, &rf, out_mask);
}
"""

_LIB_PATH = HERE / "_pricing_t3a0_e02.dylib"
_LIB_CACHE: ctypes.CDLL | None = None


def compile_lib(force: bool = False) -> ctypes.CDLL:
    global _LIB_CACHE
    if _LIB_CACHE is not None and not force:
        return _LIB_CACHE
    if force or not _LIB_PATH.exists():
        c_file = HERE / "_pricing_t3a0_e02.c"
        c_file.write_text(C_SOURCE)
        try:
            subprocess.run(
                ["clang", "-O3", "-march=native", "-Wall", "-Wextra", "-Werror",
                 "-lpthread", "-shared", "-fPIC", str(c_file), "-o", str(_LIB_PATH)],
                check=True,
            )
        finally:
            if c_file.exists():
                c_file.unlink()
    lib = ctypes.CDLL(str(_LIB_PATH))
    lib.test_dp_c7.restype = ctypes.c_double
    lib.test_dp_c7.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64)]
    lib.price_fixed_m_flat_e02.restype = ctypes.c_double
    lib.price_fixed_m_flat_e02.argtypes = [
        ctypes.c_uint64, ctypes.c_uint64, ctypes.c_uint64,
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.price_t3_a0_e02_ge2.restype = ctypes.c_double
    lib.price_t3_a0_e02_ge2.argtypes = [
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32, ctypes.c_int32, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    _LIB_CACHE = lib
    return lib


def cleanup_lib() -> None:
    global _LIB_CACHE
    _LIB_CACHE = None
    if _LIB_PATH.exists():
        _LIB_PATH.unlink()


def eval_t3_a0_e02(j0: list[int], j1: list[int], j2: list[int], meta: dict[str, Any], po10: np.ndarray) -> np.ndarray:
    vo10 = meta["v_orb10"]
    po8 = meta["pair_orb8"]
    q0 = np.zeros(10); q1 = np.zeros(10); q2 = np.zeros(10)
    e11 = np.zeros(8); e01 = np.zeros(8); e12 = np.zeros(8); e02 = np.zeros(10)
    for v in j0: q0[vo10[v]] += 1.0
    for v in j1: q1[vo10[v]] += 1.0
    for v in j2: q2[vo10[v]] += 1.0
    for u in j1:
        u49 = u * 49
        for v in j1:
            if u != v:
                e11[po8[u49 + v]] += 1.0
    for u in j0:
        u49 = u * 49
        for v in j1:
            e01[po8[u49 + v]] += 1.0
    for u in j1:
        u49 = u * 49
        for v in j2:
            e12[po8[u49 + v]] += 1.0
    for u in j0:
        u49 = u * 49
        for v in j2:
            e02[po10[u49 + v]] += 1.0
    q0 /= MULT10; q1 /= MULT10; q2 /= MULT10
    e11[1:] /= MULT8[1:]; e01[1:] /= MULT8[1:]; e12[1:] /= MULT8[1:]
    e02 /= MULT10
    return np.concatenate([q0[3:], q1[3:], q2, e11[1:], e01[1:], e12[1:], e02])  # 55D


def build_t3_a0_e02_map(data: dict[str, Any], lin: dict[str, Any], phys: dict[str, Any]) -> dict[str, Any]:
    q = data["q"]; n_vars = data["n_vars"]
    P_inv, p_inv_const = lin["P_inv"], lin["p_inv_const"]
    S_map, s_const = phys["S_map"], phys["s_const"]
    orb3_kind, get_o2, canon_triple, orb3_id = phys["orb3_kind"], phys["get_o2"], phys["canon_triple"], phys["orb3_id"]
    yz = [(y, z) for y in range(q) for z in range(q)]

    def make_q(t, ocoords):
        Qm = np.zeros((len(ocoords), n_vars)); qc = np.zeros(len(ocoords))
        for oi, (y, z) in enumerate(ocoords):
            if max(min(t % q, (-t) % q), min(y % q, (-y) % q), min(z % q, (-z) % q)) == 1:
                continue
            o3 = get_o2((t, y, z))
            Qm[oi] = P_inv[o3]; qc[oi] = p_inv_const[o3]
        return Qm, qc

    def make_e(t1, t2, ocoords, mult_arr, skip_zero=True):
        oidx = {c: i for i, c in enumerate(ocoords)}
        st = 1 if skip_zero else 0
        nc = len(ocoords) - st
        E = np.zeros((nc, n_vars)); c = np.zeros(nc)
        o3_cnt = np.zeros((nc, phys["n_orb3"]))
        for y1, z1 in yz:
            u = (t1, y1, z1)
            for y2, z2 in yz:
                d1, d2 = (y2 - y1) % q, (z2 - z1) % q
                a, b = min(d1, q - d1), min(d2, q - d2)
                if a > b: a, b = b, a
                oi = oidx.get((a, b), -1)
                if oi < st: continue
                oi3 = orb3_id[canon_triple(u, (t2, y2, z2))]
                if orb3_kind[oi3] != "edge":
                    o3_cnt[oi - st, oi3] += 1.0
        for oi in range(st, len(ocoords)):
            fac = 1.0 / mult_arr[oi]
            nz = np.flatnonzero(o3_cnt[oi - st] > 0)
            if len(nz) > 0:
                E[oi - st] = fac * (o3_cnt[oi - st, nz] @ S_map[nz])
                c[oi - st] = fac * float(o3_cnt[oi - st, nz] @ s_const[nz])
        return E, c

    parts = [
        make_q(0, ORB8[1:]),
        make_q(1, ORB8[1:]),
        make_q(2, ORB10),
        make_e(1, 1, ORB8, MULT8, skip_zero=True),
        make_e(0, 1, ORB8, MULT8, skip_zero=True),
        make_e(1, 2, ORB8, MULT8, skip_zero=True),
        make_e(0, 2, ORB10, MULT10, skip_zero=False),
    ]
    return {"A": np.vstack([p[0] for p in parts]), "c": np.concatenate([p[1] for p in parts])}


class T3A0E02ExactSeparator:
    """100% EXACT 55D `t3_a0_e02` separator ({0,1,2} x Z_7^2 with ALL 10 dx=2 e_{02}[0..9] pairs!)."""

    def __init__(self, meta: dict[str, Any], u0_d4: dict[str, Any], n_seed: int = 40, n_threads: int = 8):
        self.meta = meta
        self.dim = 55
        self.n_threads = n_threads
        self.lib = compile_lib(force=False)
        self.po10 = t3c.build_pair_orb10()
        self.adj49 = np.array(meta["adj"], dtype=np.uint64)
        self.u0_d4 = u0_d4  # 30,617 D_4-orbits of IS(U_0) (serves BOTH M orbits and L' orbits when M=empty!)

        # Precompute the 7 D_4-orbit representatives of |M|=1 (v in U_0) and their reduced L' sets!
        import t3c0_exact as t3x
        d4 = t3x.build_d4_maps()
        u0_mask = 0
        for v in meta["flist"]:
            u0_mask |= (1 << v)
        self.u0_mask = u0_mask
        self.full49 = (1 << 49) - 1
        m1_seen: set[int] = set()
        self.m1_cases: list[dict[str, Any]] = []
        adj = meta["adj"]
        for v in meta["flist"]:
            canon = min(mp[v] for mp in d4)
            if canon in m1_seen:
                continue
            m1_seen.add(canon)
            mm = (1 << canon)
            um_r = self.full49 & ~adj[canon]
            um_l = u0_mask & ~adj[canon]
            stab = [mp for mp in d4 if mp[canon] == canon]
            # Filter u0_nosym? Better: DFS on U_0 \ N[canon] mod stab!
            vs = [x for x in range(49) if (um_l >> x) & 1]
            nv = len(vs)
            na = []
            for i, u_ in enumerate(vs):
                mk = 0
                for j in range(i + 1, nv):
                    if not ((adj[u_] >> vs[j]) & 1):
                        mk |= (1 << j)
                na.append(mk)
            lseen: set[int] = set()
            l_list: list[list[int]] = []
            def dfs(rem: int, cur: int) -> None:
                if len(stab) > 1:
                    cn = cur
                    for mp in stab[1:]:
                        nm = 0; tm = cur
                        while tm:
                            lsb = tm & -tm; x = lsb.bit_length() - 1; tm ^= lsb
                            nm |= (1 << mp[x])
                        if nm < cn: cn = nm
                    if cn not in lseen:
                        lseen.add(cn)
                        l_list.append([x for x in range(49) if (cn >> x) & 1])
                else:
                    l_list.append([x for x in range(49) if (cur >> x) & 1])
                m_ = rem
                while m_:
                    lsb = m_ & -m_; idx = lsb.bit_length() - 1; m_ ^= lsb
                    dfs(m_ & na[idx], cur | (1 << vs[idx]))
            dfs((1 << nv) - 1, 0)
            ll = np.array([len(x) for x in l_list], dtype=np.uint8)
            lv = np.zeros((len(l_list), 9), dtype=np.uint8)
            for i, xs in enumerate(l_list):
                for j, x in enumerate(xs):
                    lv[i, j] = x
            self.m1_cases.append({
                "m_mask": np.uint64(mm), "u_r": np.uint64(um_r), "u_l": np.uint64(um_l),
                "n_L": len(l_list), "lens": ll, "verts": lv,
            })

        self._p_mlens = self.u0_d4["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_mverts = self.u0_d4["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_adj = self.adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
        self._p_po8 = meta["pair_orb8"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_po10 = self.po10.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))

        self.pool: list[np.ndarray] = []
        self._pool_set: set[bytes] = set()
        self._add_vertex(self.eval_feat([0], [], []))
        rng = np.random.default_rng(909)
        for _ in range(n_seed):
            r = rng.normal(size=self.dim); r /= np.linalg.norm(r)
            _, v, _ = self.exact_max(r)
            if v is not None:
                self._add_vertex(v)

    def eval_feat(self, j0: list[int], j1: list[int], j2: list[int]) -> np.ndarray:
        return eval_t3_a0_e02(j0, j1, j2, self.meta, self.po10)

    def _add_vertex(self, v: np.ndarray) -> bool:
        key = np.round(v, 13).tobytes()
        if key in self._pool_set:
            return False
        self._pool_set.add(key)
        self.pool.append(v.copy())
        return True

    def exact_max(self, f: np.ndarray, use_pool_warmstart: bool = False) -> tuple[float, np.ndarray | None, dict[str, Any]]:
        fq0 = np.zeros(10); fq1 = np.zeros(10); fq2 = f[14:24]
        fq0[3:] = f[0:7]; fq1[3:] = f[7:14]
        w0 = (fq0 / MULT10)[self.meta["v_orb10"]].astype(np.float64, copy=True)
        w1 = (fq1 / MULT10)[self.meta["v_orb10"]].astype(np.float64, copy=True)
        w2 = (fq2 / MULT10)[self.meta["v_orb10"]].astype(np.float64, copy=True)
        a11 = np.zeros(8); a11[1:] = 2.0 * f[24:31] / MULT8[1:]
        a01 = np.zeros(8); a01[1:] = f[31:38] / MULT8[1:]
        a12 = np.zeros(8); a12[1:] = f[38:45] / MULT8[1:]
        a02 = (f[45:55] / MULT10).astype(np.float64, copy=True)

        pw0 = w0.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pw1 = w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pw2 = w2.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa11 = a11.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa01 = a01.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa12 = a12.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa02 = a02.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

        best_val = -1e300
        if use_pool_warmstart and self.pool:
            best_val = float(np.max(np.asarray(self.pool) @ f)) - 1e-12
        v_star = None
        winner = "init"

        # 1. Exact |M| >= 2 (D4-orbits of M in IS(U_0) with |M| >= 2)
        t0 = time.perf_counter()
        oL, oM, oR = ctypes.c_uint64(0), ctypes.c_uint64(0), ctypes.c_uint64(0)
        op, on = ctypes.c_int64(0), ctypes.c_int64(0)
        vg2 = float(self.lib.price_t3_a0_e02_ge2(
            self.u0_d4["n_L"], self._p_mlens, self._p_mverts, self._p_adj, self._p_po8, self._p_po10,
            pw0, pw1, pw2, pa11, pa01, pa12, pa02,
            2, self.n_threads, best_val - 1e-12,
            ctypes.byref(oL), ctypes.byref(oM), ctypes.byref(oR), ctypes.byref(op), ctypes.byref(on),
        ))
        t1 = time.perf_counter()
        if int(oM.value) > 0:
            j0 = [i for i in range(49) if (int(oL.value) >> i) & 1]
            j1 = [i for i in range(49) if (int(oM.value) >> i) & 1]
            j2 = [i for i in range(49) if (int(oR.value) >> i) & 1]
            vv = self.eval_feat(j0, j1, j2)
            fv = float(f @ vv)
            if fv >= best_val:
                best_val = fv; v_star = vv; winner = "ge2"
        elif vg2 > best_val:
            best_val = vg2

        # 2. Exact |M| = 0 (L' ranges over all 30,617 D4-orbits of IS(U_0), R via 7-row C7 DP!)
        oL0, oR0 = ctypes.c_uint64(0), ctypes.c_uint64(0)
        v0 = float(self.lib.price_fixed_m_flat_e02(
            ctypes.c_uint64(0), ctypes.c_uint64(self.full49), ctypes.c_uint64(self.u0_mask),
            self.u0_d4["n_L"], self._p_mlens, self._p_mverts,
            self._p_adj, self._p_po8, self._p_po10,
            pw0, pw1, pw2, pa11, pa01, pa12, pa02,
            self.n_threads, best_val - 1e-12, ctypes.byref(oL0), ctypes.byref(oR0),
        ))
        t2 = time.perf_counter()
        if int(oL0.value) > 0:
            j0 = [i for i in range(49) if (int(oL0.value) >> i) & 1]
            j2 = [i for i in range(49) if (int(oR0.value) >> i) & 1]
            vv = self.eval_feat(j0, [], j2)
            fv = float(f @ vv)
            if fv >= best_val:
                best_val = fv; v_star = vv; winner = "m0"
        elif v0 > best_val:
            best_val = v0

        # 3. Exact |M| = 1 (7 D4-orbit reps of v in U_0!)
        for mc in self.m1_cases:
            oL1, oR1 = ctypes.c_uint64(0), ctypes.c_uint64(0)
            v1 = float(self.lib.price_fixed_m_flat_e02(
                ctypes.c_uint64(int(mc["m_mask"])), ctypes.c_uint64(int(mc["u_r"])), ctypes.c_uint64(int(mc["u_l"])),
                mc["n_L"], mc["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                mc["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                self._p_adj, self._p_po8, self._p_po10,
                pw0, pw1, pw2, pa11, pa01, pa12, pa02,
                self.n_threads, best_val - 1e-12, ctypes.byref(oL1), ctypes.byref(oR1),
            ))
            if int(oL1.value) > 0:
                mm = int(mc["m_mask"])
                j1 = [i for i in range(49) if (mm >> i) & 1]
                j0 = [i for i in range(49) if (int(oL1.value) >> i) & 1]
                j2 = [i for i in range(49) if (int(oR1.value) >> i) & 1]
                vv = self.eval_feat(j0, j1, j2)
                fv = float(f @ vv)
                if fv >= best_val:
                    best_val = fv; v_star = vv; winner = "m1"
            elif v1 > best_val:
                best_val = v1
        t3 = time.perf_counter()

        return float(best_val), v_star, {
            "winner": winner, "ge2_s": t1 - t0, "m0_s": t2 - t1, "m1_s": t3 - t2,
            "pruned": int(op.value), "nodes": int(on.value),
        }

    def separate(
        self,
        x: np.ndarray,
        eps: float = 1e-4,
        max_cg_iters: int = 80,
        safety: float = 1e-11,
    ) -> tuple[float, np.ndarray | None, float, dict[str, Any]]:
        best_viol = -1e9; best_f = None; best_g = 0.0
        d = self.dim
        bounds = [(-1.0, 1.0)] * d + [(-200.0, 200.0)]
        c_obj = np.concatenate([-x, [1.0]])
        cg_iters = 0; added = 0
        wins = {"m0": 0, "m1": 0, "ge2": 0, "init": 0}
        tot_s = 0.0; last_gap = 0.0
        for it in range(max_cg_iters):
            cg_iters = it + 1
            V = np.asarray(self.pool, dtype=np.float64)
            A_ub = np.hstack([V, -np.ones((len(V), 1))])
            res = linprog(c_obj, A_ub=A_ub, b_ub=np.zeros(len(V)), bounds=bounds, method="highs")
            if not res.success:
                break
            lp_viol = float(-res.fun)
            if lp_viol <= eps:
                best_viol = max(best_viol, lp_viol); break
            f = res.x[:d].copy(); g_lp = float(res.x[d])
            g_ex, v_star, st = self.exact_max(f, use_pool_warmstart=True)
            tot_s += st["ge2_s"] + st["m0_s"] + st["m1_s"]
            wins[st["winner"]] = wins.get(st["winner"], 0) + 1
            tv = float(f @ x) - (g_ex + safety)
            if tv > best_viol:
                best_viol = tv; best_f = f.copy(); best_g = g_ex + safety
            if v_star is not None and (float(f @ v_star) - g_lp > 1e-10):
                if self._add_vertex(v_star):
                    added += 1
            last_gap = float(g_ex - g_lp)
            if last_gap <= max(1e-8, 1e-3 * max(lp_viol, 1e-6)):
                break
        info = {"cg_iters": cg_iters, "added": added, "pool": len(self.pool), "wins": wins, "oracle_s": tot_s, "last_gap": last_gap}
        if best_viol > eps and best_f is not None:
            return float(best_viol), best_f, float(best_g), info
        return float(best_viol), None, 0.0, info
