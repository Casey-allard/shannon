#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact centered 3-layer slab polytope t3_c0 on {-1, 0, +1} x Z_7^2 (24D & full 31D)
with EXACT bilinear (L, R) pricing for ALL middle layers M, INCLUDING M = {(0,0)}!

Coordinate layout (full 31D):
    [0:7]   q_0[1..7]      (ORB8[1:], since (0,0) in M forces q_0[0]=1, q_0[(0,1)]=q_0[(1,1)]=0)
    [7:14]  q_1[1..7]      (ORB8[1:], average of L = J_{-1} and R = J_{+1}; all in U_0 = Z_7^2 \\ N[(0,0)])
    [14:21] e_00[1..7]     (ORB8[1:], scaled by 49 = count / mult8[o])
    [21:31] e_{-1,1}[0..9] (ORB10[0..9], scaled by 49 = count / mult10[o], dx=2 cross-layer pairs!)

24D subset `t3_c0_dx2` is simply [:24] (i.e. e_{-1,1}[0..2]: (0,0,2), (0,1,2), (1,1,2)).

Exact M = {(0,0)} bilinear pricing theorem:
    U_0 = Z_7^2 \\ N[(0,0)] (40 vertices) is D_4-invariant, and w_1, A(u,v) = a_{-1,1}[orb10(v-u)]
    are simultaneously D_4-invariant. Therefore:
        max_{L, R in IS(U_0)} (w_1(L) + w_1(R) + L^T A R)
      = max_{L in IS(U_0) / D_4} (w_1(L) + max_{R in IS(U_0)} (w_1 + A L)(R)).
    - |IS(U_0) / D_4| = 30,617 (exact D_4 orbit representatives, down from 242,972).
    - Every IS of U_0 has size <= 9 automatically since alpha(C_7^2) = 10 and (0,0) not in U_0.
    - For each L, max_{R in IS(U_0)} r_eff(R) is computed EXACTLY by a 7-row cyclic transfer-matrix DP:
          row 6 (P_4, 8 IS) -> 0 (P_4, 8) -> 1 (P_4, 8) -> 2 (C_7, 29) -> 3 (C_7, 29) -> 4 (C_7, 29) -> 5 (C_7, 29) -> 6
      with only 540 compatible row-pair transitions per fixed S_6 (8 choices)!
    - Same masked 7-row DP (`dp_mwis_sub_val`) solves exact MWIS(U(M), r) in O(1) for ANY M with |U(M)| >= 14,
      AND provides tight dual-sided upper bounds inside |M| >= 2 Branch-and-Bound!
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
for _p in (str(C11), str(C10), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402
import joint_p2 as jp  # noqa: E402
import twocolor_slab as tc  # noqa: E402
import threelayer_c0 as t3c  # noqa: E402

Q = 7
N2 = 49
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

/* ============================================================================
 * PART 1: Exact 7-row cyclic transfer-matrix DP for max_{R in IS(U)} r(R)
 * for ANY subset U subseteq U_0 = Z_7^2 \ {-1,0,1}^2!
 * Rows in cyclic order: r0=y6 (P4,8), r1=y0 (P4,8), r2=y1 (P4,8),
 *                       r3=y2 (C7,29), r4=y3 (C7,29), r5=y4 (C7,29), r6=y5 (C7,29).
 * Note: For any M containing (0,0), U(M) subseteq U_0, and alpha(C_7^2) = 10 implies
 *       every IS of U(M) automatically satisfies |R| <= 10 - |M|!
 * ============================================================================ */

static const int DP_ROW_Y[7] = {6, 0, 1, 2, 3, 4, 5};

static int g_dp_init = 0;
static uint8_t g_p4_bits[8];
static uint8_t g_c7_bits[29];

static int g_p4_p4_cnt[8], g_p4_p4_prev[8][8];
static int g_p4_c7_cnt[29], g_p4_c7_prev[29][8];
static int g_c7_c7_cnt[29], g_c7_c7_prev[29][29];
static int g_c7_p4_cnt[8], g_c7_p4_prev[8][29];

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

static void init_u0_dp(void) {
    if (g_dp_init) return;
    int np = 0;
    const int p4z[4] = {2, 3, 4, 5};
    for (int m = 0; m < 16; ++m) {
        int ok = 1;
        uint8_t bm = 0;
        for (int i = 0; i < 4; ++i) {
            if (!((m >> i) & 1)) continue;
            if (i + 1 < 4 && ((m >> (i + 1)) & 1)) { ok = 0; break; }
            bm |= (uint8_t)(1u << p4z[i]);
        }
        if (ok) g_p4_bits[np++] = bm;
    }
    int nc = 0;
    for (int m = 0; m < 128; ++m) {
        int ok = 1;
        for (int i = 0; i < 7; ++i) {
            if (!((m >> i) & 1)) continue;
            if ((m >> ((i + 1) % 7)) & 1) { ok = 0; break; }
        }
        if (ok) g_c7_bits[nc++] = (uint8_t)m;
    }
    for (int s = 0; s < 8; ++s) {
        int c = 0;
        for (int p = 0; p < 8; ++p)
            if (masks_compat(g_p4_bits[p], g_p4_bits[s])) g_p4_p4_prev[s][c++] = p;
        g_p4_p4_cnt[s] = c;
    }
    for (int s = 0; s < 29; ++s) {
        int c = 0;
        for (int p = 0; p < 8; ++p)
            if (masks_compat(g_p4_bits[p], g_c7_bits[s])) g_p4_c7_prev[s][c++] = p;
        g_p4_c7_cnt[s] = c;
    }
    for (int s = 0; s < 29; ++s) {
        int c = 0;
        for (int p = 0; p < 29; ++p)
            if (masks_compat(g_c7_bits[p], g_c7_bits[s])) g_c7_c7_prev[s][c++] = p;
        g_c7_c7_cnt[s] = c;
    }
    for (int s0 = 0; s0 < 8; ++s0) {
        int c = 0;
        for (int s6 = 0; s6 < 29; ++s6)
            if (masks_compat(g_c7_bits[s6], g_p4_bits[s0])) g_c7_p4_prev[s0][c++] = s6;
        g_c7_p4_cnt[s0] = c;
    }
    g_dp_init = 1;
}

typedef struct {
    uint32_t ok[7]; /* bit s is set iff state s is subset of U (and all weights > 0 optional) */
    uint8_t n_ok[7];
    uint8_t list[7][29];
} RowFilter;

static inline void build_row_filter(uint64_t u_mask, RowFilter *rf) {
    for (int ri = 0; ri < 3; ++ri) {
        uint8_t rbits = (uint8_t)((u_mask >> (DP_ROW_Y[ri] * 7)) & 0x7Fu);
        uint32_t om = 0u;
        uint8_t cnt = 0;
        for (int s = 0; s < 8; ++s) {
            if ((g_p4_bits[s] & ~rbits) == 0) {
                om |= (1u << s);
                rf->list[ri][cnt++] = (uint8_t)s;
            }
        }
        rf->ok[ri] = om;
        rf->n_ok[ri] = cnt;
    }
    for (int ri = 3; ri < 7; ++ri) {
        uint8_t rbits = (uint8_t)((u_mask >> (DP_ROW_Y[ri] * 7)) & 0x7Fu);
        uint32_t om = 0u;
        uint8_t cnt = 0;
        for (int s = 0; s < 29; ++s) {
            if ((g_c7_bits[s] & ~rbits) == 0) {
                om |= (1u << s);
                rf->list[ri][cnt++] = (uint8_t)s;
            }
        }
        rf->ok[ri] = om;
        rf->n_ok[ri] = cnt;
    }
}

static inline void compute_row_weights_filt(const double r[49], const RowFilter *rf, double rw[7][29]) {
    for (int ri = 0; ri < 3; ++ri) {
        int y7 = DP_ROW_Y[ri] * 7;
        double w2 = r[y7 + 2], w3 = r[y7 + 3], w4 = r[y7 + 4], w5 = r[y7 + 5];
        int cnt = rf->n_ok[ri];
        for (int i = 0; i < cnt; ++i) {
            int s = rf->list[ri][i];
            uint8_t bm = g_p4_bits[s];
            double v = 0.0;
            if (bm & (1u << 2)) v += w2;
            if (bm & (1u << 3)) v += w3;
            if (bm & (1u << 4)) v += w4;
            if (bm & (1u << 5)) v += w5;
            rw[ri][s] = v;
        }
    }
    for (int ri = 3; ri < 7; ++ri) {
        int y7 = DP_ROW_Y[ri] * 7;
        const double *ry = r + y7;
        int cnt = rf->n_ok[ri];
        for (int i = 0; i < cnt; ++i) {
            int s = rf->list[ri][i];
            uint8_t bm = g_c7_bits[s];
            double v = 0.0;
            for (int z = 0; z < 7; ++z) if (bm & (1u << z)) v += ry[z];
            rw[ri][s] = v;
        }
    }
}

static double dp_mwis_sub_val(const double r[49], const RowFilter *rf) {
    double rw[7][29];
    compute_row_weights_filt(r, rf, rw);
    double best = 0.0;
    double d1[8], d2[8], d3[29], d4[29], d5[29];
    uint32_t ok1 = rf->ok[1], ok6 = rf->ok[6];
    for (int i0 = 0; i0 < rf->n_ok[0]; ++i0) {
        int s0 = rf->list[0][i0];
        double v0 = rw[0][s0];
        for (int i1 = 0; i1 < rf->n_ok[1]; ++i1) d1[rf->list[1][i1]] = -1e300;
        for (int k = 0; k < g_p4_p4_cnt[s0]; ++k) {
            int s1 = g_p4_p4_prev[s0][k];
            if (ok1 & (1u << s1)) d1[s1] = v0 + rw[1][s1];
        }
        for (int i2 = 0; i2 < rf->n_ok[2]; ++i2) {
            int s = rf->list[2][i2];
            double mx = -1e300;
            for (int k = 0; k < g_p4_p4_cnt[s]; ++k) {
                int p = g_p4_p4_prev[s][k];
                if ((ok1 & (1u << p)) && d1[p] > mx) mx = d1[p];
            }
            d2[s] = mx + rw[2][s];
        }
        uint32_t ok2 = rf->ok[2];
        for (int i3 = 0; i3 < rf->n_ok[3]; ++i3) {
            int s = rf->list[3][i3];
            double mx = -1e300;
            for (int k = 0; k < g_p4_c7_cnt[s]; ++k) {
                int p = g_p4_c7_prev[s][k];
                if ((ok2 & (1u << p)) && d2[p] > mx) mx = d2[p];
            }
            d3[s] = mx + rw[3][s];
        }
        uint32_t ok3 = rf->ok[3];
        for (int i4 = 0; i4 < rf->n_ok[4]; ++i4) {
            int s = rf->list[4][i4];
            double mx = -1e300;
            for (int k = 0; k < g_c7_c7_cnt[s]; ++k) {
                int p = g_c7_c7_prev[s][k];
                if ((ok3 & (1u << p)) && d3[p] > mx) mx = d3[p];
            }
            d4[s] = mx + rw[4][s];
        }
        uint32_t ok4 = rf->ok[4];
        for (int i5 = 0; i5 < rf->n_ok[5]; ++i5) {
            int s = rf->list[5][i5];
            double mx = -1e300;
            for (int k = 0; k < g_c7_c7_cnt[s]; ++k) {
                int p = g_c7_c7_prev[s][k];
                if ((ok4 & (1u << p)) && d4[p] > mx) mx = d4[p];
            }
            d5[s] = mx + rw[5][s];
        }
        uint32_t ok5 = rf->ok[5];
        for (int j = 0; j < g_c7_p4_cnt[s0]; ++j) {
            int s = g_c7_p4_prev[s0][j];
            if (!(ok6 & (1u << s))) continue;
            double mx = -1e300;
            for (int k = 0; k < g_c7_c7_cnt[s]; ++k) {
                int p = g_c7_c7_prev[s][k];
                if ((ok5 & (1u << p)) && d5[p] > mx) mx = d5[p];
            }
            double val = mx + rw[6][s];
            if (val > best) best = val;
        }
    }
    return best;
}

static double dp_mwis_sub_reconstruct(const double r[49], const RowFilter *rf, uint64_t *out_mask) {
    double rw[7][29];
    compute_row_weights_filt(r, rf, rw);
    double best = -1e300;
    int bs[7] = {0,0,0,0,0,0,0};
    double d[7][29];
    int pv[7][29];
    uint32_t ok1 = rf->ok[1], ok2 = rf->ok[2], ok3 = rf->ok[3], ok4 = rf->ok[4], ok5 = rf->ok[5], ok6 = rf->ok[6];
    for (int i0 = 0; i0 < rf->n_ok[0]; ++i0) {
        int s0 = rf->list[0][i0];
        double v0 = rw[0][s0];
        for (int s = 0; s < 8; ++s) { d[1][s] = -1e300; pv[1][s] = -1; }
        for (int k = 0; k < g_p4_p4_cnt[s0]; ++k) {
            int s1 = g_p4_p4_prev[s0][k];
            if (ok1 & (1u << s1)) { d[1][s1] = v0 + rw[1][s1]; pv[1][s1] = s0; }
        }
        for (int i2 = 0; i2 < rf->n_ok[2]; ++i2) {
            int s = rf->list[2][i2];
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < g_p4_p4_cnt[s]; ++k) {
                int p = g_p4_p4_prev[s][k];
                if ((ok1 & (1u << p)) && d[1][p] > mx) { mx = d[1][p]; bp = p; }
            }
            d[2][s] = mx + rw[2][s]; pv[2][s] = bp;
        }
        for (int i3 = 0; i3 < rf->n_ok[3]; ++i3) {
            int s = rf->list[3][i3];
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < g_p4_c7_cnt[s]; ++k) {
                int p = g_p4_c7_prev[s][k];
                if ((ok2 & (1u << p)) && d[2][p] > mx) { mx = d[2][p]; bp = p; }
            }
            d[3][s] = mx + rw[3][s]; pv[3][s] = bp;
        }
        for (int i4 = 0; i4 < rf->n_ok[4]; ++i4) {
            int s = rf->list[4][i4];
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < g_c7_c7_cnt[s]; ++k) {
                int p = g_c7_c7_prev[s][k];
                if ((ok3 & (1u << p)) && d[3][p] > mx) { mx = d[3][p]; bp = p; }
            }
            d[4][s] = mx + rw[4][s]; pv[4][s] = bp;
        }
        for (int i5 = 0; i5 < rf->n_ok[5]; ++i5) {
            int s = rf->list[5][i5];
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < g_c7_c7_cnt[s]; ++k) {
                int p = g_c7_c7_prev[s][k];
                if ((ok4 & (1u << p)) && d[4][p] > mx) { mx = d[4][p]; bp = p; }
            }
            d[5][s] = mx + rw[5][s]; pv[5][s] = bp;
        }
        for (int j = 0; j < g_c7_p4_cnt[s0]; ++j) {
            int s = g_c7_p4_prev[s0][j];
            if (!(ok6 & (1u << s))) continue;
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < g_c7_c7_cnt[s]; ++k) {
                int p = g_c7_c7_prev[s][k];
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
    for (int ri = 0; ri < 7; ++ri) {
        uint8_t bm = (ri < 3) ? g_p4_bits[bs[ri]] : g_c7_bits[bs[ri]];
        int y7 = DP_ROW_Y[ri] * 7;
        for (int z = 0; z < 7; ++z) if (bm & (1u << z)) mask |= (1ULL << (y7 + z));
    }
    *out_mask = mask;
    return best;
}

typedef struct {
    int tid;
    int n_threads;
    int32_t n_L;
    const uint8_t *L_lens;
    const uint8_t *L_verts;
    const double *w1;
    const double *MA;
    RowFilter rf;
    double init_best;
    double best_val;
    int32_t best_L_idx;
} M1WorkerArgs;

static double dp_mwis_u0_fast(const double r[49]) {
    double rw[7][29];
    for (int ri = 0; ri < 3; ++ri) {
        int y7 = DP_ROW_Y[ri] * 7;
        double w2 = r[y7 + 2], w3 = r[y7 + 3], w4 = r[y7 + 4], w5 = r[y7 + 5];
        for (int s = 0; s < 8; ++s) {
            uint8_t bm = g_p4_bits[s];
            double v = 0.0;
            if (bm & (1u << 2)) v += w2;
            if (bm & (1u << 3)) v += w3;
            if (bm & (1u << 4)) v += w4;
            if (bm & (1u << 5)) v += w5;
            rw[ri][s] = v;
        }
    }
    for (int ri = 3; ri < 7; ++ri) {
        int y7 = DP_ROW_Y[ri] * 7;
        const double *ry = r + y7;
        for (int s = 0; s < 29; ++s) {
            uint8_t bm = g_c7_bits[s];
            double v = 0.0;
            for (int z = 0; z < 7; ++z) if (bm & (1u << z)) v += ry[z];
            rw[ri][s] = v;
        }
    }
    double best = 0.0;
    double d1[8], d2[8], d3[29], d4[29], d5[29];
    for (int s0 = 0; s0 < 8; ++s0) {
        double v0 = rw[0][s0];
        for (int s = 0; s < 8; ++s) d1[s] = -1e300;
        for (int k = 0; k < g_p4_p4_cnt[s0]; ++k) {
            int s1 = g_p4_p4_prev[s0][k];
            d1[s1] = v0 + rw[1][s1];
        }
        for (int s = 0; s < 8; ++s) {
            double mx = -1e300;
            for (int k = 0; k < g_p4_p4_cnt[s]; ++k) {
                double c = d1[g_p4_p4_prev[s][k]];
                if (c > mx) mx = c;
            }
            d2[s] = mx + rw[2][s];
        }
        for (int s = 0; s < 29; ++s) {
            double mx = -1e300;
            for (int k = 0; k < g_p4_c7_cnt[s]; ++k) {
                double c = d2[g_p4_c7_prev[s][k]];
                if (c > mx) mx = c;
            }
            d3[s] = mx + rw[3][s];
        }
        for (int s = 0; s < 29; ++s) {
            double mx = -1e300;
            for (int k = 0; k < g_c7_c7_cnt[s]; ++k) {
                double c = d3[g_c7_c7_prev[s][k]];
                if (c > mx) mx = c;
            }
            d4[s] = mx + rw[4][s];
        }
        for (int s = 0; s < 29; ++s) {
            double mx = -1e300;
            for (int k = 0; k < g_c7_c7_cnt[s]; ++k) {
                double c = d4[g_c7_c7_prev[s][k]];
                if (c > mx) mx = c;
            }
            d5[s] = mx + rw[5][s];
        }
        for (int j = 0; j < g_c7_p4_cnt[s0]; ++j) {
            int s = g_c7_p4_prev[s0][j];
            double mx = -1e300;
            for (int k = 0; k < g_c7_c7_cnt[s]; ++k) {
                double c = d5[g_c7_c7_prev[s][k]];
                if (c > mx) mx = c;
            }
            double val = mx + rw[6][s];
            if (val > best) best = val;
        }
    }
    return best;
}

static void *m1_worker_fn(void *p) {
    M1WorkerArgs *a = (M1WorkerArgs *)p;
    int32_t start = (int32_t)(((int64_t)a->n_L * a->tid) / a->n_threads);
    int32_t end   = (int32_t)(((int64_t)a->n_L * (a->tid + 1)) / a->n_threads);
    double best_val = a->init_best;
    int32_t best_idx = -1;
    double r_eff[49];
    for (int32_t li = start; li < end; ++li) {
        int len = (int)a->L_lens[li];
        const uint8_t *lv = a->L_verts + (size_t)li * 9;
        double val_L = 0.0;
        for (int i = 0; i < 49; ++i) r_eff[i] = a->w1[i];
        for (int k = 0; k < len; ++k) {
            int u = lv[k];
            val_L += a->w1[u];
            const double *row = a->MA + u * 49;
            for (int v = 0; v < 49; ++v) r_eff[v] += row[v];
        }
        double val_R = dp_mwis_u0_fast(r_eff);
        double tot = val_L + val_R;
        if (tot > best_val) {
            best_val = tot;
            best_idx = li;
        }
    }
    a->best_val = best_val;
    a->best_L_idx = best_idx;
    return NULL;
}

double price_m1_exact_dp(
    int32_t n_L,
    const uint8_t *L_lens,
    const uint8_t *L_verts,
    const uint8_t *pair_orb10,
    const double *w1,
    const double *a_m11,
    int32_t n_threads,
    double init_best,
    uint64_t *out_L,
    uint64_t *out_R
) {
    init_u0_dp();
    uint64_t u0_mask = 0ULL;
    for (int y = 0; y < 7; ++y) {
        for (int z = 0; z < 7; ++z) {
            int dy = (y <= 3) ? y : (7 - y);
            int dz = (z <= 3) ? z : (7 - z);
            if (dy > 1 || dz > 1) u0_mask |= (1ULL << (y * 7 + z));
        }
    }
    RowFilter rf;
    build_row_filter(u0_mask, &rf);

    double MA[49 * 49];
    for (int i = 0; i < 49 * 49; ++i) MA[i] = a_m11[pair_orb10[i]];
    double w_u0[49], w_rp[49], w_cp[49];
    for (int i = 0; i < 49; ++i) {
        int ok = (int)((u0_mask >> i) & 1ULL);
        w_u0[i] = ok ? w1[i] : 0.0;
        w_rp[i] = 0.0; w_cp[i] = 0.0;
    }
    for (int i = 0; i < 49; ++i) {
        if (!((u0_mask >> i) & 1ULL)) continue;
        double rp = 0.0, cp = 0.0;
        for (int j = 0; j < 49; ++j) {
            if (!((u0_mask >> j) & 1ULL)) continue;
            double aij = MA[i * 49 + j];
            double aji = MA[j * 49 + i];
            if (aij > 0.0) rp += aij;
            if (aji > 0.0) cp += aji;
        }
        w_rp[i] = w1[i] + rp;
        w_cp[i] = w1[i] + cp;
    }
    double ub_b = dp_mwis_u0_fast(w_u0);
    double ub1 = ub_b + dp_mwis_u0_fast(w_cp);
    double ub2 = dp_mwis_u0_fast(w_rp) + ub_b;
    double ub_tot = (ub1 < ub2) ? ub1 : ub2;
    if (ub_tot + 1e-12 <= init_best) {
        *out_L = 0ULL; *out_R = 0ULL;
        return init_best;
    }
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    M1WorkerArgs args[16];
    pthread_t ths[16];
    for (int t = 0; t < n_threads; ++t) {
        args[t].tid = t; args[t].n_threads = n_threads;
        args[t].n_L = n_L; args[t].L_lens = L_lens; args[t].L_verts = L_verts;
        args[t].w1 = w1; args[t].MA = MA; args[t].rf = rf; args[t].init_best = init_best;
    }
    if (n_threads == 1) {
        m1_worker_fn(&args[0]);
    } else {
        for (int t = 1; t < n_threads; ++t) pthread_create(&ths[t], NULL, m1_worker_fn, &args[t]);
        m1_worker_fn(&args[0]);
        for (int t = 1; t < n_threads; ++t) pthread_join(ths[t], NULL);
    }
    double best_val = init_best;
    int32_t best_idx = -1;
    for (int t = 0; t < n_threads; ++t) {
        if (args[t].best_L_idx >= 0 && args[t].best_val > best_val) {
            best_val = args[t].best_val;
            best_idx = args[t].best_L_idx;
        }
    }
    if (best_idx >= 0) {
        int len = (int)L_lens[best_idx];
        const uint8_t *lv = L_verts + (size_t)best_idx * 9;
        uint64_t lmask = 0ULL, rmask = 0ULL;
        double r_eff[49];
        double val_L = 0.0;
        for (int i = 0; i < 49; ++i) r_eff[i] = w1[i];
        for (int k = 0; k < len; ++k) {
            int u = lv[k];
            lmask |= (1ULL << u);
            val_L += w1[u];
            const double *row = MA + u * 49;
            for (int v = 0; v < 49; ++v) r_eff[v] += row[v];
        }
        double val_R = dp_mwis_sub_reconstruct(r_eff, &rf, &rmask);
        best_val = val_L + val_R;
        *out_L = lmask;
        *out_R = rmask;
    } else {
        *out_L = 0ULL;
        *out_R = 0ULL;
    }
    return best_val;
}

double test_dp_mwis_sub(const double *r49, uint64_t u_mask, uint64_t *out_mask) {
    init_u0_dp();
    RowFilter rf;
    build_row_filter(u_mask, &rf);
    return dp_mwis_sub_reconstruct(r49, &rf, out_mask);
}

/* ============================================================================
 * PART 2: Exact |M| >= 2 bilinear (L, R) oracle
 *         - Uses exact masked 7-row DP for ALL MWIS(U(M), r) when |U(M)| >= 12!
 *         - Dual-sided tight upper bound inside BnB:
 *             min( MWIS(rem, w_1) + MWIS(U, r_eff + col_pos(rem)),
 *                  MWIS(rem, w_1 + row_pos_pos) + MWIS(U, r_eff) )
 * ============================================================================ */

typedef struct {
    int n_u;
    int vs[49];
    uint64_t u_mask;
    uint64_t adj_u[49];
    double w_u[49];
    double A_u[49][49];
    double row_pos[49];
    RowFilter rf_u;
    double best;
    uint64_t best_L;
    uint64_t best_R;
    int max_sz;
    int found;
    int64_t nodes;
} C0SubCtx;

static double mwis_fast(int n, const uint64_t *adj_u, const double *w, int max_sz, uint64_t *out_mask, int64_t *nodes) {
    int pv[49];
    double pw[49];
    int m = 0;
    double tot = 0.0;
    for (int i = 0; i < n; ++i) {
        if (w[i] > 0.0) {
            pv[m] = i;
            pw[m] = w[i];
            tot += w[i];
            m++;
        }
    }
    if (m == 0 || max_sz <= 0) {
        *out_mask = 0ULL;
        return 0.0;
    }
    for (int i = 1; i < m; ++i) {
        int kv = pv[i]; double kw = pw[i]; int j = i - 1;
        while (j >= 0 && pw[j] < kw) { pv[j+1] = pv[j]; pw[j+1] = pw[j]; --j; }
        pv[j+1] = kv; pw[j+1] = kw;
    }
    uint64_t am[49];
    for (int i = 0; i < m; ++i) {
        uint64_t a = 0ULL;
        uint64_t orig = adj_u[pv[i]];
        for (int j = 0; j < m; ++j) if ((orig >> pv[j]) & 1ULL) a |= (1ULL << j);
        am[i] = a;
    }
    double best = 0.0;
    uint64_t best_m = 0ULL;
    uint64_t st_rem[50];
    double st_val[50], st_sum[50];
    uint64_t st_cur[50];
    int st_sz[50];
    int sp = 0;
    st_rem[sp] = (m == 64) ? ~0ULL : ((1ULL << m) - 1ULL);
    st_val[sp] = 0.0;
    st_sum[sp] = tot;
    st_cur[sp] = 0ULL;
    st_sz[sp] = 0;
    sp++;
    while (sp > 0) {
        sp--;
        *nodes += 1;
        uint64_t rem = st_rem[sp];
        double cv = st_val[sp];
        double rsum = st_sum[sp];
        uint64_t cur = st_cur[sp];
        int csz = st_sz[sp];
        if (cv > best) { best = cv; best_m = cur; }
        if (!rem || csz >= max_sz) continue;
        if (cv + rsum + 1e-12 <= best) continue;
        int v = __builtin_ctzll(rem);
        uint64_t bit = 1ULL << v;
        uint64_t rem_out = rem ^ bit;
        double wv = pw[v];
        if (cv + (rsum - wv) + 1e-12 > best) {
            st_rem[sp] = rem_out; st_val[sp] = cv; st_sum[sp] = rsum - wv;
            st_cur[sp] = cur; st_sz[sp] = csz; sp++;
        }
        uint64_t rem_in = rem_out & ~am[v];
        double isum = 0.0;
        uint64_t t = rem_in;
        while (t) { int u = __builtin_ctzll(t); t ^= (1ULL << u); isum += pw[u]; }
        if (cv + wv + isum + 1e-12 > best) {
            st_rem[sp] = rem_in; st_val[sp] = cv + wv; st_sum[sp] = isum;
            st_cur[sp] = cur | bit; st_sz[sp] = csz + 1; sp++;
        }
    }
    uint64_t om = 0ULL;
    for (int i = 0; i < m; ++i) if ((best_m >> i) & 1ULL) om |= (1ULL << pv[i]);
    *out_mask = om;
    return best;
}

static inline double exact_mwis_u_val(const C0SubCtx *ctx, const double *w_local) {
    if (ctx->n_u <= 12) {
        uint64_t dummy = 0ULL;
        int64_t dn = 0;
        return mwis_fast(ctx->n_u, ctx->adj_u, w_local, ctx->max_sz, &dummy, &dn);
    }
    double r49[49];
    for (int i = 0; i < 49; ++i) r49[i] = 0.0;
    for (int i = 0; i < ctx->n_u; ++i) r49[ctx->vs[i]] = w_local[i];
    return dp_mwis_sub_val(r49, &ctx->rf_u);
}

static inline double exact_mwis_u_rec(const C0SubCtx *ctx, const double *w_local, uint64_t *out_local_mask) {
    if (ctx->n_u <= 12) {
        int64_t dn = 0;
        return mwis_fast(ctx->n_u, ctx->adj_u, w_local, ctx->max_sz, out_local_mask, &dn);
    }
    double r49[49];
    for (int i = 0; i < 49; ++i) r49[i] = 0.0;
    for (int i = 0; i < ctx->n_u; ++i) r49[ctx->vs[i]] = w_local[i];
    uint64_t gmask = 0ULL;
    double val = dp_mwis_sub_reconstruct(r49, &ctx->rf_u, &gmask);
    uint64_t lm = 0ULL;
    for (int i = 0; i < ctx->n_u; ++i) if ((gmask >> ctx->vs[i]) & 1ULL) lm |= (1ULL << i);
    *out_local_mask = lm;
    return val;
}

static void c0_dfs_L(C0SubCtx *ctx, uint64_t rem, uint64_t cur_L, double val_L, int sz_L, double r_eff[49]) {
    ctx->nodes += 1;
    int n = ctx->n_u;
    double val_R = exact_mwis_u_val(ctx, r_eff);
    if (val_L + val_R > ctx->best) {
        uint64_t rm_best = 0ULL;
        double vr_rec = exact_mwis_u_rec(ctx, r_eff, &rm_best);
        if (val_L + vr_rec > ctx->best) {
            ctx->best = val_L + vr_rec;
            ctx->best_L = cur_L;
            ctx->best_R = rm_best;
            ctx->found = 1;
        }
    }
    if (!rem || sz_L >= ctx->max_sz) return;

    /* Exact dual-sided upper bound over ANY extension S subseteq rem of cur_L and R in IS(U):
     *   Bound 1: MWIS(rem, w_u) + MWIS(U, r_eff + col_pos(rem))
     *   Bound 2: MWIS(rem, w_u + row_pos_U) + val_R
     */
    double w_rem[49], r_ub_w[49], w_rp_rem[49];
    for (int v = 0; v < n; ++v) {
        r_ub_w[v] = r_eff[v];
        w_rem[v] = 0.0;
        w_rp_rem[v] = 0.0;
    }
    double l_pos_rem = 0.0;
    uint64_t t = rem;
    while (t) {
        int u = __builtin_ctzll(t);
        t ^= (1ULL << u);
        if (ctx->w_u[u] > 0.0) {
            w_rem[u] = ctx->w_u[u];
            l_pos_rem += ctx->w_u[u];
        }
        w_rp_rem[u] = ctx->w_u[u] + ctx->row_pos[u];
        for (int v = 0; v < n; ++v) {
            if (ctx->A_u[u][v] > 0.0) r_ub_w[v] += ctx->A_u[u][v];
        }
    }
    /* Fast bound 1 with l_pos_rem first */
    double r_ub = exact_mwis_u_val(ctx, r_ub_w);
    if (val_L + l_pos_rem + r_ub + 1e-12 <= ctx->best) return;
    /* Tighter bound 1 using MWIS(rem, w_u) */
    double l_ub = (n <= 12) ? l_pos_rem : exact_mwis_u_val(ctx, w_rem);
    if (n > 12) {
        if (val_L + l_ub + r_ub + 1e-12 <= ctx->best) return;
        /* Bound 2 using MWIS(rem, w_u + row_pos) + val_R */
        double l_rp_ub = exact_mwis_u_val(ctx, w_rp_rem);
        if (val_L + l_rp_ub + val_R + 1e-12 <= ctx->best) return;
    }

    int pick = -1;
    double best_sc = -1e300;
    t = rem;
    while (t) {
        int u = __builtin_ctzll(t);
        t ^= (1ULL << u);
        double sc = ctx->w_u[u] + ctx->row_pos[u];
        if (sc > best_sc) { best_sc = sc; pick = u; }
    }
    uint64_t bit = 1ULL << pick;
    uint64_t rem_out = rem ^ bit;
    for (int v = 0; v < n; ++v) r_eff[v] += ctx->A_u[pick][v];
    c0_dfs_L(ctx, rem_out & ~ctx->adj_u[pick], cur_L | bit, val_L + ctx->w_u[pick], sz_L + 1, r_eff);
    for (int v = 0; v < n; ++v) r_eff[v] -= ctx->A_u[pick][v];
    c0_dfs_L(ctx, rem_out, cur_L, val_L, sz_L, r_eff);
}

typedef struct {
    int tid;
    int n_threads;
    int32_t n_m;
    const uint8_t *m_lens;
    const uint8_t *m_verts;
    const uint64_t *adj49;
    const double *w0;
    const double *w1;
    const double *M00;
    const double *MA;
    double init_best;
    int skip_sz1;
    double best_val;
    int32_t best_m_idx;
    uint64_t best_L;
    uint64_t best_R;
    int64_t n_pruned;
    int64_t n_nodes;
} C0WorkerArgs;

static void *c0_worker_fn(void *p) {
    C0WorkerArgs *a = (C0WorkerArgs *)p;
    int32_t start = (int32_t)(((int64_t)a->n_m * a->tid) / a->n_threads);
    int32_t end   = (int32_t)(((int64_t)a->n_m * (a->tid + 1)) / a->n_threads);
    double best_val = a->init_best;
    int32_t best_m = -1;
    uint64_t best_L = 0ULL, best_R = 0ULL;
    int64_t n_pruned = 0, n_nodes = 0;
    const uint64_t full49 = (1ULL << 49) - 1ULL;
    C0SubCtx ctx;

    for (int32_t mi = start; mi < end; ++mi) {
        int mm = (int)a->m_lens[mi];
        if (a->skip_sz1 && mm == 1) continue;
        const uint8_t *mv = a->m_verts + (size_t)mi * 10;

        double val_m = 0.0;
        uint64_t u_mask = full49;
        for (int i = 0; i < mm; ++i) {
            int v = mv[i];
            val_m += a->w0[v];
            u_mask &= ~a->adj49[v];
            int v49 = v * 49;
            for (int j = i + 1; j < mm; ++j) val_m += a->M00[v49 + mv[j]];
        }
        int n = 0;
        uint64_t tm = u_mask;
        while (tm) {
            int u = __builtin_ctzll(tm);
            tm ^= (1ULL << u);
            ctx.vs[n++] = u;
        }
        if (n == 0) {
            if (val_m > best_val) {
                best_val = val_m; best_m = mi; best_L = 0ULL; best_R = 0ULL;
            }
            continue;
        }
        ctx.n_u = n;
        ctx.u_mask = u_mask;
        ctx.max_sz = 10 - mm;
        if (n > 12) build_row_filter(u_mask, &ctx.rf_u);
        double l_pos = 0.0;
        for (int i = 0; i < n; ++i) {
            int ui = ctx.vs[i];
            ctx.w_u[i] = a->w1[ui];
            if (ctx.w_u[i] > 0.0) l_pos += ctx.w_u[i];
            uint64_t am = 0ULL;
            uint64_t av = a->adj49[ui];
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
        /* Fast sound upper bound before entering DFS */
        double r_ub_w[49];
        for (int j = 0; j < n; ++j) {
            double cp = 0.0;
            for (int i = 0; i < n; ++i) if (ctx.A_u[i][j] > 0.0) cp += ctx.A_u[i][j];
            r_ub_w[j] = ctx.w_u[j] + cp;
        }
        double r_ub = exact_mwis_u_val(&ctx, r_ub_w);
        if (val_m + l_pos + r_ub + 1e-12 <= best_val) {
            n_pruned++;
            continue;
        }
        if (n > 12) {
            double l_ub = exact_mwis_u_val(&ctx, ctx.w_u);
            if (val_m + l_ub + r_ub + 1e-12 <= best_val) {
                n_pruned++;
                continue;
            }
        }

        double r_eff[49];
        for (int i = 0; i < n; ++i) r_eff[i] = ctx.w_u[i];
        ctx.best = best_val - val_m;
        ctx.best_L = 0ULL; ctx.best_R = 0ULL;
        ctx.found = 0; ctx.nodes = 0;
        uint64_t all_u = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
        c0_dfs_L(&ctx, all_u, 0ULL, 0.0, 0, r_eff);
        n_nodes += ctx.nodes;
        if (ctx.found) {
            best_val = val_m + ctx.best;
            best_m = mi;
            uint64_t oL = 0ULL, oR = 0ULL;
            for (int i = 0; i < n; ++i) {
                if ((ctx.best_L >> i) & 1ULL) oL |= (1ULL << ctx.vs[i]);
                if ((ctx.best_R >> i) & 1ULL) oR |= (1ULL << ctx.vs[i]);
            }
            best_L = oL;
            best_R = oR;
        }
    }
    a->best_val = best_val;
    a->best_m_idx = best_m;
    a->best_L = best_L;
    a->best_R = best_R;
    a->n_pruned = n_pruned;
    a->n_nodes = n_nodes;
    return NULL;
}

/* Fast deterministic flat-table exact pricing for |M| = 2 (only 7 sets, 251,883 total (M, L) pairs) */
typedef struct {
    int tid;
    int n_threads;
    int32_t n_pairs;
    const uint8_t *m_idx_of;
    const uint8_t *l_lens;
    const uint8_t *l_verts; /* stride 9 */
    const double *w0;
    const double *w1;
    const double *M00;
    const double *MA;
    double m_val[16];
    RowFilter m_rf[16];
    double init_best;
    double best_val;
    int32_t best_pair_idx;
} M2WorkerArgs;

static void *m2_worker_fn(void *p) {
    M2WorkerArgs *a = (M2WorkerArgs *)p;
    int32_t start = (int32_t)(((int64_t)a->n_pairs * a->tid) / a->n_threads);
    int32_t end   = (int32_t)(((int64_t)a->n_pairs * (a->tid + 1)) / a->n_threads);
    double best_val = a->init_best;
    int32_t best_p = -1;
    double r_eff[49];
    for (int32_t pi = start; pi < end; ++pi) {
        int mi = a->m_idx_of[pi];
        if (a->m_val[mi] <= -1e299) continue;
        double val_ml = a->m_val[mi];
        int len = (int)a->l_lens[pi];
        const uint8_t *lv = a->l_verts + (size_t)pi * 9;
        for (int i = 0; i < 49; ++i) r_eff[i] = a->w1[i];
        for (int k = 0; k < len; ++k) {
            int u = lv[k];
            val_ml += a->w1[u];
            const double *row = a->MA + u * 49;
            for (int v = 0; v < 49; ++v) r_eff[v] += row[v];
        }
        double val_R = dp_mwis_sub_val(r_eff, &a->m_rf[mi]);
        double tot = val_ml + val_R;
        if (tot > best_val) {
            best_val = tot;
            best_p = pi;
        }
    }
    a->best_val = best_val;
    a->best_pair_idx = best_p;
    return NULL;
}

double price_flat_ml_dp(
    int32_t n_m,
    const uint8_t *m_lens,
    const uint8_t *m_verts,   /* stride 10 */
    const uint64_t *m_umasks,
    int32_t n_pairs,
    const uint8_t *pair_m_idx,
    const uint8_t *pair_l_lens,
    const uint8_t *pair_l_verts, /* stride 9 */
    const uint8_t *pair_orb8,
    const uint8_t *pair_orb10,
    const double *w0,
    const double *w1,
    const double *a00,
    const double *a_m11,
    int32_t n_threads,
    double init_best,
    uint64_t *out_L,
    uint64_t *out_M,
    uint64_t *out_R
) {
    init_u0_dp();
    double M00[49 * 49], MA[49 * 49];
    for (int i = 0; i < 49 * 49; ++i) {
        M00[i] = a00[pair_orb8[i]];
        MA[i]  = a_m11[pair_orb10[i]];
    }
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    double m_val[16];
    RowFilter m_rf[16];
    int any_active = 0;
    for (int mi = 0; mi < n_m; ++mi) {
        int mm = (int)m_lens[mi];
        const uint8_t *mv = m_verts + (size_t)mi * 10;
        double vm = 0.0;
        for (int i = 0; i < mm; ++i) {
            int v = mv[i];
            vm += w0[v];
            for (int j = i + 1; j < mm; ++j) vm += M00[v * 49 + mv[j]];
        }
        build_row_filter(m_umasks[mi], &m_rf[mi]);
        uint64_t um = m_umasks[mi];
        double w_u[49], w_rp[49], w_cp[49];
        for (int i = 0; i < 49; ++i) { w_u[i] = 0.0; w_rp[i] = 0.0; w_cp[i] = 0.0; }
        for (int i = 0; i < 49; ++i) {
            if (!((um >> i) & 1ULL)) continue;
            w_u[i] = w1[i];
            double rp = 0.0, cp = 0.0;
            for (int j = 0; j < 49; ++j) {
                if (!((um >> j) & 1ULL)) continue;
                double aij = MA[i * 49 + j];
                double aji = MA[j * 49 + i];
                if (aij > 0.0) rp += aij;
                if (aji > 0.0) cp += aji;
            }
            w_rp[i] = w1[i] + rp;
            w_cp[i] = w1[i] + cp;
        }
        double ub_b = dp_mwis_sub_val(w_u, &m_rf[mi]);
        double ub1 = ub_b + dp_mwis_sub_val(w_cp, &m_rf[mi]);
        double ub2 = dp_mwis_sub_val(w_rp, &m_rf[mi]) + ub_b;
        double ub_tot = vm + ((ub1 < ub2) ? ub1 : ub2);
        if (ub_tot + 1e-12 <= init_best) {
            m_val[mi] = -1e300;
        } else {
            m_val[mi] = vm;
            any_active = 1;
        }
    }
    if (!any_active) {
        *out_M = 0ULL; *out_L = 0ULL; *out_R = 0ULL;
        return init_best;
    }
    M2WorkerArgs args[16];
    pthread_t ths[16];
    for (int t = 0; t < n_threads; ++t) {
        args[t].tid = t; args[t].n_threads = n_threads;
        args[t].n_pairs = n_pairs;
        args[t].m_idx_of = pair_m_idx;
        args[t].l_lens = pair_l_lens;
        args[t].l_verts = pair_l_verts;
        args[t].w0 = w0; args[t].w1 = w1; args[t].M00 = M00; args[t].MA = MA;
        for (int mi = 0; mi < n_m; ++mi) { args[t].m_val[mi] = m_val[mi]; args[t].m_rf[mi] = m_rf[mi]; }
        args[t].init_best = init_best;
    }
    if (n_threads == 1) {
        m2_worker_fn(&args[0]);
    } else {
        for (int t = 1; t < n_threads; ++t) pthread_create(&ths[t], NULL, m2_worker_fn, &args[t]);
        m2_worker_fn(&args[0]);
        for (int t = 1; t < n_threads; ++t) pthread_join(ths[t], NULL);
    }
    double best_val = init_best;
    int32_t best_p = -1;
    for (int t = 0; t < n_threads; ++t) {
        if (args[t].best_pair_idx >= 0 && args[t].best_val > best_val) {
            best_val = args[t].best_val;
            best_p = args[t].best_pair_idx;
        }
    }
    if (best_p >= 0) {
        int mi = pair_m_idx[best_p];
        uint64_t mmask = 0ULL;
        for (int i = 0; i < m_lens[mi]; ++i) mmask |= (1ULL << m_verts[(size_t)mi * 10 + i]);
        uint64_t lmask = 0ULL, rmask = 0ULL;
        double r_eff[49];
        double val_ml = m_val[mi];
        for (int i = 0; i < 49; ++i) r_eff[i] = w1[i];
        int len = (int)pair_l_lens[best_p];
        const uint8_t *lv = pair_l_verts + (size_t)best_p * 9;
        for (int k = 0; k < len; ++k) {
            int u = lv[k];
            lmask |= (1ULL << u);
            val_ml += w1[u];
            const double *row = MA + u * 49;
            for (int v = 0; v < 49; ++v) r_eff[v] += row[v];
        }
        double val_R = dp_mwis_sub_reconstruct(r_eff, &m_rf[mi], &rmask);
        *out_M = mmask; *out_L = lmask; *out_R = rmask;
        return val_ml + val_R;
    }
    *out_M = 0ULL; *out_L = 0ULL; *out_R = 0ULL;
    return best_val;
}

double price_t3_c0_ge2(
    int32_t n_m,
    const uint8_t *m_lens,
    const uint8_t *m_verts,
    const uint64_t *adj49,
    const uint8_t *pair_orb8,
    const uint8_t *pair_orb10,
    const double *w0,
    const double *w1,
    const double *a00,
    const double *a_m11,
    int32_t n_threads,
    int32_t skip_max_sz, /* skip mm <= skip_max_sz */
    double init_best,
    uint64_t *out_L,
    uint64_t *out_M,
    uint64_t *out_R,
    int64_t *out_n_pruned,
    int64_t *out_n_nodes
) {
    init_u0_dp();
    double M00[49 * 49], MA[49 * 49];
    for (int i = 0; i < 49 * 49; ++i) {
        M00[i] = a00[pair_orb8[i]];
        MA[i]  = a_m11[pair_orb10[i]];
    }
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    C0WorkerArgs args[16];
    pthread_t ths[16];
    for (int t = 0; t < n_threads; ++t) {
        args[t].tid = t; args[t].n_threads = n_threads;
        args[t].n_m = n_m; args[t].m_lens = m_lens; args[t].m_verts = m_verts;
        args[t].adj49 = adj49; args[t].w0 = w0; args[t].w1 = w1;
        args[t].M00 = M00; args[t].MA = MA;
        args[t].init_best = init_best; args[t].skip_sz1 = skip_max_sz;
    }
    if (n_threads == 1) {
        c0_worker_fn(&args[0]);
    } else {
        for (int t = 1; t < n_threads; ++t) pthread_create(&ths[t], NULL, c0_worker_fn, &args[t]);
        c0_worker_fn(&args[0]);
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
            for (int i = 0; i < m_lens[mi]; ++i) mm |= (1ULL << m_verts[(size_t)mi * 10 + i]);
            bM = mm; bL = args[t].best_L; bR = args[t].best_R;
        }
    }
    *out_L = bL; *out_M = bM; *out_R = bR;
    *out_n_pruned = tp; *out_n_nodes = tn;
    return best_val;
}
"""

# Wait: in c0_worker_fn, `skip_sz1` was `if (a->skip_sz1 && mm == 1) continue;` -> change to `mm <= skip_sz1`!
C_SOURCE = C_SOURCE.replace(
    "if (a->skip_sz1 && mm == 1) continue;",
    "if (mm <= a->skip_sz1) continue;",
)

_LIB_PATH = HERE / "_pricing_t3c0_exact.dylib"
_LIB_CACHE: ctypes.CDLL | None = None


def compile_lib(force: bool = False) -> ctypes.CDLL:
    global _LIB_CACHE
    if _LIB_CACHE is not None and not force:
        return _LIB_CACHE
    if force or not _LIB_PATH.exists():
        c_file = HERE / "_pricing_t3c0_exact.c"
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
    lib.test_dp_mwis_sub.restype = ctypes.c_double
    lib.test_dp_mwis_sub.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64)]
    lib.price_m1_exact_dp.restype = ctypes.c_double
    lib.price_m1_exact_dp.argtypes = [
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.price_flat_ml_dp.restype = ctypes.c_double
    lib.price_flat_ml_dp.argtypes = [
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint64),
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.price_t3_c0_ge2.restype = ctypes.c_double
    lib.price_t3_c0_ge2.argtypes = [
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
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


def build_d4_maps() -> list[list[int]]:
    d4_maps = []
    for swap in (0, 1):
        for sy in (1, -1):
            for sz in (1, -1):
                mp = [0] * 49
                for v in range(49):
                    y, z = divmod(v, Q)
                    ny, nz = (z, y) if swap else (y, z)
                    mp[v] = ((sy * ny) % Q) * Q + ((sz * nz) % Q)
                d4_maps.append(mp)
    return d4_maps


def build_u0_packed(meta: dict[str, Any], use_d4_sym: bool = True) -> dict[str, Any]:
    flist = meta["flist"]
    f_nonadj = meta["f_nonadj"]
    masks: list[int] = []

    def dfs(rem: int, cur: int) -> None:
        masks.append(cur)
        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            dfs(m & f_nonadj[v], cur | (1 << flist[v]))

    dfs((1 << len(flist)) - 1, 0)
    if use_d4_sym:
        d4 = build_d4_maps()
        seen: set[int] = set()
        reps: list[int] = []
        for mask in masks:
            canon = mask
            for mp in d4[1:]:
                nm = 0
                tm = mask
                while tm:
                    lsb = tm & -tm
                    v = lsb.bit_length() - 1
                    tm ^= lsb
                    nm |= (1 << mp[v])
                if nm < canon:
                    canon = nm
            if canon not in seen:
                seen.add(canon)
                reps.append(canon)
        chosen = reps
    else:
        chosen = masks

    n_L = len(chosen)
    lens = np.zeros(n_L, dtype=np.uint8)
    verts = np.zeros((n_L, 9), dtype=np.uint8)
    for i, mask in enumerate(chosen):
        vs = [v for v in range(49) if (mask >> v) & 1]
        assert len(vs) <= 9
        lens[i] = len(vs)
        for j, v in enumerate(vs):
            verts[i, j] = v
    return {"n_L": n_L, "lens": lens, "verts": verts, "n_unreduced": len(masks)}


def build_m_ge3_packed(cov_m: dict[str, Any]) -> dict[str, Any]:
    keep = np.flatnonzero(cov_m["lens"] >= 3)
    return {
        "n_sets": int(len(keep)),
        "lens": cov_m["lens"][keep].copy(),
        "verts": cov_m["verts"][keep].copy(),
    }


def build_m2_flat(meta: dict[str, Any], cov_m: dict[str, Any], use_d4_sym: bool = True) -> dict[str, Any]:
    """Build exact flat (M, L) table for all |M| == 2 sets (only 7 D4-broken M sets!),
    reducing L modulo Stab_{D_4}(M) for exact O(1) pricing (~30 ms worst case on 8 threads)."""
    adj = meta["adj"]
    full49 = (1 << 49) - 1
    d4 = build_d4_maps()
    idx2 = np.flatnonzero(cov_m["lens"] == 2)
    n_m = len(idx2)
    assert n_m <= 16, f"Expected <=16 |M|=2 sets, got {n_m}"
    m_lens = np.full(n_m, 2, dtype=np.uint8)
    m_verts = np.zeros((n_m, 10), dtype=np.uint8)
    m_umasks = np.zeros(n_m, dtype=np.uint64)
    p_midx_l: list[int] = []
    p_llen_l: list[int] = []
    p_lverts_l: list[list[int]] = []
    tot_unred = 0

    for mi, ci in enumerate(idx2):
        mv = [int(cov_m["verts"][ci, 0]), int(cov_m["verts"][ci, 1])]
        m_verts[mi, 0] = mv[0]
        m_verts[mi, 1] = mv[1]
        mmask = (1 << mv[0]) | (1 << mv[1])
        um = full49 & ~adj[mv[0]] & ~adj[mv[1]]
        m_umasks[mi] = np.uint64(um)
        stab = []
        if use_d4_sym:
            for mp in d4:
                nm = (1 << mp[mv[0]]) | (1 << mp[mv[1]])
                if nm == mmask:
                    stab.append(mp)
        vs = [v for v in range(49) if (um >> v) & 1]
        nv = len(vs)
        na = []
        for i, u in enumerate(vs):
            mk = 0
            for j in range(i + 1, nv):
                if not ((adj[u] >> vs[j]) & 1):
                    mk |= (1 << j)
            na.append(mk)
        seen: set[int] = set()
        def dfs(rem: int, cur: int) -> None:
            nonlocal tot_unred
            tot_unred += 1
            if use_d4_sym and len(stab) > 1:
                canon = cur
                for mp in stab[1:]:
                    nm = 0
                    tm = cur
                    while tm:
                        lsb = tm & -tm
                        v = lsb.bit_length() - 1
                        tm ^= lsb
                        nm |= (1 << mp[v])
                    if nm < canon:
                        canon = nm
                if canon in seen:
                    m_ = rem
                    while m_:
                        lsb = m_ & -m_
                        v = lsb.bit_length() - 1
                        m_ ^= lsb
                        dfs(m_ & na[v], cur | (1 << vs[v]))
                    return
                seen.add(canon)
            lvs = [v for v in range(49) if (cur >> v) & 1]
            p_midx_l.append(mi)
            p_llen_l.append(len(lvs))
            p_lverts_l.append(lvs)
            m_ = rem
            while m_:
                lsb = m_ & -m_
                v = lsb.bit_length() - 1
                m_ ^= lsb
                dfs(m_ & na[v], cur | (1 << vs[v]))
        dfs((1 << nv) - 1, 0)

    n_pairs = len(p_midx_l)
    p_lverts = np.zeros((n_pairs, 9), dtype=np.uint8)
    for i, lvs in enumerate(p_lverts_l):
        for j, v in enumerate(lvs):
            p_lverts[i, j] = v
    return {
        "n_m": n_m,
        "m_lens": m_lens,
        "m_verts": m_verts,
        "m_umasks": m_umasks,
        "n_pairs": n_pairs,
        "n_unreduced_pairs": tot_unred,
        "pair_m_idx": np.array(p_midx_l, dtype=np.uint8),
        "pair_l_lens": np.array(p_llen_l, dtype=np.uint8),
        "pair_l_verts": p_lverts,
    }


def build_unreduced_m_cover(u0_nosym: dict[str, Any]) -> dict[str, Any]:
    """Build TRUE unreduced 242,972 M sets containing (0,0) for honest nosym cross-check!"""
    n_s = u0_nosym["n_L"]
    lens = (u0_nosym["lens"] + 1).astype(np.uint8)
    verts = np.zeros((n_s, 10), dtype=np.uint8)
    verts[:, 0] = 0
    verts[:, 1:] = u0_nosym["verts"]
    return {"n_sets": n_s, "lens": lens, "verts": verts}


class T3C0ExactSeparator:
    """100% EXACT global pricing separator for t3_c0 (24D `dx2` or full 31D `full`).
    - |M| = 1 (M = {(0,0)}): exact 7-row DP over all 30,617 D_4-orbits of IS(U_0) (O(1), ~22 ms).
    - |M| = 2 (7 D_4-broken M sets): exact flat table + Stab_{D_4}(M) + 7-row DP (O(1), ~60 ms).
    - |M| >= 3 (75,896 D_4-broken M sets): exact C99 BnB with masked 7-row DP & dual-sided bounds.
    """

    def __init__(
        self,
        meta: dict[str, Any],
        mode: str = "full",
        n_seed: int = 40,
        n_threads: int = 8,
        use_d4_sym: bool = True,
        u0_packed: dict[str, Any] | None = None,
        cov_m: dict[str, Any] | None = None,
        m2_flat: dict[str, Any] | None = None,
    ):
        assert mode in ("dx2", "full")
        self.meta = meta
        self.mode = mode
        self.dim = 24 if mode == "dx2" else 31
        self.n_threads = n_threads
        self.lib = compile_lib(force=False)
        self.po10 = t3c.build_pair_orb10()
        self.cov = cov_m if cov_m is not None else tc.build_packed_cover(meta, "tc_a0", use_z2_sym=True)
        self.u0 = u0_packed if u0_packed is not None else build_u0_packed(meta, use_d4_sym=use_d4_sym)
        self.m2 = m2_flat if m2_flat is not None else build_m2_flat(meta, self.cov, use_d4_sym=use_d4_sym)
        self.adj49 = np.array(meta["adj"], dtype=np.uint64)

        self._p_mlens = self.cov["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_mverts = self.cov["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_llens = self.u0["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_lverts = self.u0["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_m2_mlens = self.m2["m_lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_m2_mverts = self.m2["m_verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_m2_umasks = self.m2["m_umasks"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
        self._p_m2_pmi = self.m2["pair_m_idx"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_m2_pll = self.m2["pair_l_lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_m2_plv = self.m2["pair_l_verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_adj = self.adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
        self._p_po8 = meta["pair_orb8"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_po10 = self.po10.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))

        self.pool: list[np.ndarray] = []
        self._pool_set: set[bytes] = set()
        self._add_vertex(self.eval_feat([0], [], []))
        rng = np.random.default_rng(777 if mode == "full" else 555)
        for _ in range(n_seed):
            r = rng.normal(size=self.dim)
            r /= np.linalg.norm(r)
            _, v, _ = self.exact_max(r)
            if v is not None:
                self._add_vertex(v)

    def eval_feat(self, jm: list[int], jl: list[int], jr: list[int]) -> np.ndarray:
        return t3c.eval_t3_c0(jm, jl, jr, self.meta, self.po10)[: self.dim]

    def _add_vertex(self, v: np.ndarray) -> bool:
        key = np.round(v, 13).tobytes()
        if key in self._pool_set:
            return False
        self._pool_set.add(key)
        self.pool.append(v.copy())
        return True

    def _unpack_weights(self, f: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        fq0 = np.zeros(10)
        fq1 = np.zeros(10)
        fq0[3:] = f[0:7]
        fq1[3:] = f[7:14]
        w0 = (fq0 / MULT10)[self.meta["v_orb10"]].astype(np.float64, copy=True)
        w1 = (0.5 * fq1 / MULT10)[self.meta["v_orb10"]].astype(np.float64, copy=True)
        a00 = np.zeros(8, dtype=np.float64)
        a00[1:] = 2.0 * f[14:21] / MULT8[1:]
        am11 = np.zeros(10, dtype=np.float64)
        if self.mode == "dx2":
            am11[0:3] = f[21:24] / MULT10[0:3]
        else:
            am11[0:10] = f[21:31] / MULT10[0:10]
        return w0, w1, a00, am11

    def exact_max_m1(self, f: np.ndarray, init_best: float = -1e300) -> tuple[float, np.ndarray | None]:
        w0, w1, _, am11 = self._unpack_weights(f)
        c0_val = float(w0[0])
        oL, oR = ctypes.c_uint64(0), ctypes.c_uint64(0)
        val_lr = self.lib.price_m1_exact_dp(
            self.u0["n_L"], self._p_llens, self._p_lverts, self._p_po10,
            w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            am11.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            self.n_threads, init_best - c0_val,
            ctypes.byref(oL), ctypes.byref(oR),
        )
        mL, mR = int(oL.value), int(oR.value)
        if mL > 0 or mR > 0:
            jl = [i for i in range(49) if (mL >> i) & 1]
            jr = [i for i in range(49) if (mR >> i) & 1]
            v_star = self.eval_feat([0], jl, jr)
            return float(f @ v_star), v_star
        v0 = self.eval_feat([0], [], [])
        if init_best <= float(f @ v0) + 1e-12:
            return float(f @ v0), v0
        return float(c0_val + val_lr), None

    def exact_max(self, f: np.ndarray, use_pool_warmstart: bool = False) -> tuple[float, np.ndarray | None, dict[str, Any]]:
        w0, w1, a00, am11 = self._unpack_weights(f)
        init_best = -1e300
        if use_pool_warmstart and self.pool:
            init_best = float(np.max(np.asarray(self.pool) @ f)) - 1e-12

        pw0 = w0.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pw1 = w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa00 = a00.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pam11 = am11.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

        # 1. Exact |M| = 1 (M = {(0,0)}) FIRST via unmasked 7-row DP (~25-40 ms, gives sharp bound for ge3 & m2!)
        t0 = time.perf_counter()
        best_val = init_best
        v_star = None
        winner = "init"
        c0_val = float(w0[0])
        oL1, oR1 = ctypes.c_uint64(0), ctypes.c_uint64(0)
        val_m1_lr = self.lib.price_m1_exact_dp(
            self.u0["n_L"], self._p_llens, self._p_lverts, self._p_po10,
            pw1, pam11, self.n_threads, best_val - 1e-12 - c0_val,
            ctypes.byref(oL1), ctypes.byref(oR1),
        )
        t1 = time.perf_counter()
        val_m1 = c0_val + float(val_m1_lr)
        if int(oL1.value) > 0 or int(oR1.value) > 0:
            jl = [i for i in range(49) if (int(oL1.value) >> i) & 1]
            jr = [i for i in range(49) if (int(oR1.value) >> i) & 1]
            v_m1 = self.eval_feat([0], jl, jr)
            fv1 = float(f @ v_m1)
            if fv1 >= best_val:
                best_val = fv1
                v_star = v_m1
                winner = "m1"
        else:
            v_empty = self.eval_feat([0], [], [])
            fv0 = float(f @ v_empty)
            if fv0 >= val_m1 - 1e-12 and fv0 >= best_val:
                best_val = fv0
                v_star = v_empty
                winner = "m1"
            elif val_m1 > best_val:
                best_val = val_m1

        # 2. Exact |M| >= 3 (75,896 D4-broken M sets) pruned by m1!
        oL3, oM3, oR3 = ctypes.c_uint64(0), ctypes.c_uint64(0), ctypes.c_uint64(0)
        op, on = ctypes.c_int64(0), ctypes.c_int64(0)
        val_ge3 = float(self.lib.price_t3_c0_ge2(
            self.cov["n_sets"], self._p_mlens, self._p_mverts, self._p_adj, self._p_po8, self._p_po10,
            pw0, pw1, pa00, pam11, self.n_threads, 2, best_val - 1e-12,
            ctypes.byref(oL3), ctypes.byref(oM3), ctypes.byref(oR3),
            ctypes.byref(op), ctypes.byref(on),
        ))
        t2 = time.perf_counter()
        if int(oM3.value) > 0:
            jm = [i for i in range(49) if (int(oM3.value) >> i) & 1]
            jl = [i for i in range(49) if (int(oL3.value) >> i) & 1]
            jr = [i for i in range(49) if (int(oR3.value) >> i) & 1]
            v_ge3 = self.eval_feat(jm, jl, jr)
            fv3 = float(f @ v_ge3)
            if fv3 >= best_val:
                best_val = fv3
                v_star = v_ge3
                winner = "ge3"
        elif val_ge3 > best_val:
            best_val = val_ge3

        # 3. Exact |M| = 2 (7 D4-broken M sets) pruned by max(m1, ge3)!
        oL2, oM2, oR2 = ctypes.c_uint64(0), ctypes.c_uint64(0), ctypes.c_uint64(0)
        val_m2 = float(self.lib.price_flat_ml_dp(
            self.m2["n_m"], self._p_m2_mlens, self._p_m2_mverts, self._p_m2_umasks,
            self.m2["n_pairs"], self._p_m2_pmi, self._p_m2_pll, self._p_m2_plv,
            self._p_po8, self._p_po10, pw0, pw1, pa00, pam11,
            self.n_threads, best_val - 1e-12,
            ctypes.byref(oL2), ctypes.byref(oM2), ctypes.byref(oR2),
        ))
        t3 = time.perf_counter()
        if int(oM2.value) > 0:
            jm = [i for i in range(49) if (int(oM2.value) >> i) & 1]
            jl = [i for i in range(49) if (int(oL2.value) >> i) & 1]
            jr = [i for i in range(49) if (int(oR2.value) >> i) & 1]
            v_m2 = self.eval_feat(jm, jl, jr)
            fv2 = float(f @ v_m2)
            if fv2 >= best_val:
                best_val = fv2
                v_star = v_m2
                winner = "m2"
        elif val_m2 > best_val:
            best_val = val_m2

        stats = {
            "winner": winner,
            "m1_s": t1 - t0,
            "ge3_s": t2 - t1,
            "m2_s": t3 - t2,
            "pruned": int(op.value),
            "nodes": int(on.value),
        }
        return float(best_val), v_star, stats

    def separate(
        self,
        x: np.ndarray,
        eps: float = 1e-4,
        max_cg_iters: int = 80,
        safety: float = 1e-11,
    ) -> tuple[float, np.ndarray | None, float, dict[str, Any]]:
        best_viol = -1e9
        best_f = None
        best_g = 0.0
        d = self.dim
        bounds = [(-1.0, 1.0)] * d + [(-200.0, 200.0)]
        c_obj = np.concatenate([-x, [1.0]])
        cg_iters = 0
        added = 0
        wins = {"m1": 0, "m2": 0, "ge3": 0, "init": 0}
        m1_s = 0.0
        m2_s = 0.0
        ge3_s = 0.0
        last_gap = 0.0
        for it in range(max_cg_iters):
            cg_iters = it + 1
            V = np.asarray(self.pool, dtype=np.float64)
            A_ub = np.hstack([V, -np.ones((len(V), 1))])
            res = linprog(c_obj, A_ub=A_ub, b_ub=np.zeros(len(V)), bounds=bounds, method="highs")
            if not res.success:
                break
            lp_viol = float(-res.fun)
            if lp_viol <= eps:
                best_viol = max(best_viol, lp_viol)
                break
            f = res.x[:d].copy()
            g_lp = float(res.x[d])
            g_ex, v_star, st = self.exact_max(f, use_pool_warmstart=True)
            m1_s += st["m1_s"]
            m2_s += st["m2_s"]
            ge3_s += st["ge3_s"]
            wins[st["winner"]] = wins.get(st["winner"], 0) + 1
            tv = float(f @ x) - (g_ex + safety)
            if tv > best_viol:
                best_viol = tv
                best_f = f.copy()
                best_g = g_ex + safety
            if v_star is not None and (float(f @ v_star) - g_lp > 1e-10):
                if self._add_vertex(v_star):
                    added += 1
            last_gap = float(g_ex - g_lp)
            if last_gap <= max(1e-8, 1e-3 * max(lp_viol, 1e-6)):
                break
        info = {
            "cg_iters": cg_iters,
            "added": added,
            "pool": len(self.pool),
            "wins": wins,
            "m1_s": m1_s,
            "m2_s": m2_s,
            "ge3_s": ge3_s,
            "last_gap": last_gap,
        }
        if best_viol > eps and best_f is not None:
            return float(best_viol), best_f, float(best_g), info
        return float(best_viol), None, 0.0, info


def run_mandatory_audits(n_threads: int = 8) -> dict[str, Any]:
    t0 = time.perf_counter()
    lib = compile_lib(force=True)
    meta = tc.build_c7sq_meta()
    po10 = t3c.build_pair_orb10()
    cov_sym = tc.build_packed_cover(meta, "tc_a0", use_z2_sym=True)
    u0_sym = build_u0_packed(meta, use_d4_sym=True)
    u0_nosym = build_u0_packed(meta, use_d4_sym=False)
    m2_sym = build_m2_flat(meta, cov_sym, use_d4_sym=True)
    m2_nosym = build_m2_flat(meta, cov_sym, use_d4_sym=False)
    cov_nosym_full = build_unreduced_m_cover(u0_nosym)
    print(
        f"Loaded U_0: sym={u0_sym['n_L']} vs unred={u0_nosym['n_L']} | "
        f"M2: sym_pairs={m2_sym['n_pairs']} vs unred={m2_nosym['n_pairs']} ({m2_sym['n_m']} sets) | "
        f"M_all: sym={cov_sym['n_sets']} vs TRUE unred={cov_nosym_full['n_sets']}",
        flush=True,
    )

    # Audit 1: Masked 7-row DP vs exact brute force over IS(U_0) AND random subsets U(M)
    rng = np.random.default_rng(42)
    idx_mat = np.full((u0_nosym["n_L"], 9), 49, dtype=np.int32)
    for i in range(u0_nosym["n_L"]):
        ln = int(u0_nosym["lens"][i])
        idx_mat[i, :ln] = u0_nosym["verts"][i, :ln]
    u0_mask_all = 0
    for v in meta["flist"]:
        u0_mask_all |= (1 << v)
    dp_max_diff = 0.0
    for _ in range(15):
        r49 = rng.normal(size=49)
        r_pad = np.zeros(50, dtype=np.float64); r_pad[:49] = r49
        bf = float(np.max(r_pad[idx_mat].sum(axis=1)))
        om = ctypes.c_uint64(0)
        dpv = float(lib.test_dp_mwis_sub(r49.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.c_uint64(u0_mask_all), ctypes.byref(om)))
        msk = int(om.value)
        vs = [v for v in range(49) if (msk >> v) & 1]
        rec_w = sum(float(r49[v]) for v in vs)
        dp_max_diff = max(dp_max_diff, abs(dpv - bf), abs(rec_w - bf))
    # Also test masked DP on 3 random |M|=2 subsets against brute force
    for mi in range(3):
        um = int(m2_sym["m_umasks"][mi])
        um_u64 = np.uint64(um)
        valid = np.all(((idx_mat == 49) | (((um_u64 >> np.minimum(idx_mat, 48).astype(np.uint64)) & np.uint64(1)) == np.uint64(1))), axis=1)
        sub_mat = idx_mat[valid]
        r49 = rng.normal(size=49)
        r_pad = np.zeros(50, dtype=np.float64); r_pad[:49] = r49
        bf = float(np.max(r_pad[sub_mat].sum(axis=1)))
        om = ctypes.c_uint64(0)
        dpv = float(lib.test_dp_mwis_sub(r49.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.c_uint64(um), ctypes.byref(om)))
        msk = int(om.value)
        assert (msk & ~um) == 0
        vs = [v for v in range(49) if (msk >> v) & 1]
        rec_w = sum(float(r49[v]) for v in vs)
        dp_max_diff = max(dp_max_diff, abs(dpv - bf), abs(rec_w - bf))
    assert dp_max_diff <= 1e-12
    print(f"AUDIT 1 (masked 7-row DP vs brute force on U_0 & U(M)): max_diff={dp_max_diff:.2e}", flush=True)

    # Audit 2: TRUE no-symmetry-breaking cross-check (M=1, M=2, AND full 31D vs unreduced 242,972 M!)
    sep_sym = T3C0ExactSeparator(meta, mode="full", n_seed=0, n_threads=n_threads, u0_packed=u0_sym, cov_m=cov_sym, m2_flat=m2_sym)
    m1_diff = 0.0; m2_diff = 0.0; full_diff = 0.0
    m1_ts = []; m2_ts = []; ge3_ts = []
    adj49 = np.array(meta["adj"], dtype=np.uint64)
    p_adj = adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
    p_po8 = meta["pair_orb8"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
    p_po10 = po10.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
    for trial in range(4):
        f = rng.normal(size=31); f /= np.linalg.norm(f)
        w0, w1, a00, am11 = sep_sym._unpack_weights(f)
        pw0 = w0.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pw1 = w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa00 = a00.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pam11 = am11.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

        # M=1 sym vs nosym
        v1s, _ = sep_sym.exact_max_m1(f)
        oL, oR = ctypes.c_uint64(0), ctypes.c_uint64(0)
        v1n = float(w0[0]) + float(lib.price_m1_exact_dp(
            u0_nosym["n_L"],
            u0_nosym["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            u0_nosym["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            p_po10, pw1, pam11, n_threads, -1e300, ctypes.byref(oL), ctypes.byref(oR),
        ))
        m1_diff = max(m1_diff, abs(v1s - v1n))

        # M=2 sym vs nosym
        oM = ctypes.c_uint64(0)
        v2s = float(lib.price_flat_ml_dp(
            m2_sym["n_m"], m2_sym["m_lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            m2_sym["m_verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            m2_sym["m_umasks"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
            m2_sym["n_pairs"], m2_sym["pair_m_idx"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            m2_sym["pair_l_lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            m2_sym["pair_l_verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            p_po8, p_po10, pw0, pw1, pa00, pam11, n_threads, -1e300,
            ctypes.byref(oL), ctypes.byref(oM), ctypes.byref(oR),
        ))
        v2n = float(lib.price_flat_ml_dp(
            m2_nosym["n_m"], m2_nosym["m_lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            m2_nosym["m_verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            m2_nosym["m_umasks"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
            m2_nosym["n_pairs"], m2_nosym["pair_m_idx"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            m2_nosym["pair_l_lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            m2_nosym["pair_l_verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            p_po8, p_po10, pw0, pw1, pa00, pam11, n_threads, -1e300,
            ctypes.byref(oL), ctypes.byref(oM), ctypes.byref(oR),
        ))
        m2_diff = max(m2_diff, abs(v2s - v2n))

        # Full sym vs TRUE unreduced 242,972 M sets (|M|>=3 via BnB+DP)
        vfs, _, st = sep_sym.exact_max(f)
        m1_ts.append(st["m1_s"]); m2_ts.append(st["m2_s"]); ge3_ts.append(st["ge3_s"])
        if trial < 2:
            op, on = ctypes.c_int64(0), ctypes.c_int64(0)
            vfn_ge3 = float(lib.price_t3_c0_ge2(
                cov_nosym_full["n_sets"],
                cov_nosym_full["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                cov_nosym_full["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                p_adj, p_po8, p_po10, pw0, pw1, pa00, pam11, n_threads, 2, max(v1n, v2n) - 1e-12,
                ctypes.byref(oL), ctypes.byref(oM), ctypes.byref(oR), ctypes.byref(op), ctypes.byref(on),
            ))
            vfn = max(v1n, v2n, vfn_ge3)
            full_diff = max(full_diff, abs(vfs - vfn))
        print(f"  nosym t{trial}: m1={st['m1_s']*1e3:.1f}ms m2={st['m2_s']*1e3:.1f}ms ge3={st['ge3_s']*1e3:.1f}ms win={st['winner']} val={vfs:+.6f}", flush=True)
    assert m1_diff <= 1e-12 and m2_diff <= 1e-12 and full_diff <= 1e-12
    print(f"AUDIT 2 (TRUE nosym cross-check): m1={m1_diff:.2e} m2={m2_diff:.2e} full_vs_242972M={full_diff:.2e}", flush=True)

    # Audit 3: ALL 6 real C_7^3 witnesses (24D & full 31D, safety=0.0)
    res7 = json.loads((C7 / "results.json").read_text())
    res8 = json.loads((C8 / "results.json").read_text())
    def l2v(lays):
        return sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    witnesses = [
        ("k32", l2v(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", l2v(res7["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", res8["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", res8["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
    ]
    sep24 = T3C0ExactSeparator(meta, mode="dx2", n_seed=40, n_threads=n_threads, u0_packed=u0_sym, cov_m=cov_sym, m2_flat=m2_sym)
    sep31 = T3C0ExactSeparator(meta, mode="full", n_seed=40, n_threads=n_threads, u0_packed=u0_sym, cov_m=cov_sym, m2_flat=m2_sym)
    print(f"Seeded sep24 (pool={len(sep24.pool)}) & sep31 (pool={len(sep31.pool)}) in {time.perf_counter()-t0:.1f}s", flush=True)

    wit_audit: dict[str, Any] = {"dx2_24d": {}, "full_31d": {}}
    print("AUDIT 3: ALL 6 Real C_7^3 Witnesses (24D & full 31D, safety=0.0)", flush=True)
    for wname, verts in witnesses:
        k = len(verts)
        d_ = ps.ts.build_terwilliger_sdp_data(7, 3, float(k) ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
        l_ = ps.ts._build_objectives_and_linear_constraints(d_)
        ph_ = pt.build_phys_3pt_info(d_)
        mp_full = t3c.build_t3_c0_map(d_, l_, ph_)
        zt, _, _ = pt.witness_moments(verts, d_, ph_)
        coords = [(v // 49, (v % 49) // 7, v % 7) for v in verts]
        direct31 = np.zeros(31)
        for w in coords:
            for ax in (0, 1, 2):
                o1, o2 = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
                for sgn in (1, -1):
                    bl = [[] for _ in range(7)]
                    for u in coords:
                        bl[(sgn * (u[ax] - w[ax])) % 7].append(((u[o1] - w[o1]) % 7) * 7 + (u[o2] - w[o2]) % 7)
                    direct31 += t3c.eval_t3_c0(bl[0], bl[6], bl[1], meta, po10)
        direct31 /= float(len(verts) * 6)
        xs31 = mp_full["A"] @ zt + mp_full["c"]
        merr31 = float(np.max(np.abs(xs31 - direct31)))
        merr24 = float(np.max(np.abs(xs31[:24] - direct31[:24])))
        assert merr31 <= 1e-12
        v24, _, _, i24 = sep24.separate(xs31[:24], eps=1e-13, max_cg_iters=25, safety=0.0)
        print(f"    {wname} 24D: merr={merr24:.2e} viol={v24:+.2e} cg={i24['cg_iters']}({i24['m1_s']+i24['m2_s']+i24['ge3_s']:.2f}s)", flush=True)
        v31, _, _, i31 = sep31.separate(xs31, eps=1e-13, max_cg_iters=25, safety=0.0)
        assert v24 <= 1e-12, f"24D witness FAIL {wname}: {v24}"
        assert v31 <= 1e-12, f"31D witness FAIL {wname}: {v31}"
        wit_audit["dx2_24d"][wname] = {"k": k, "map_err": merr24, "max_viol": float(v24), "info": i24}
        wit_audit["full_31d"][wname] = {"k": k, "map_err": merr31, "max_viol": float(v31), "info": i31}
        print(
            f"  {wname} (k={k:2d}): 24D merr={merr24:.2e} viol={v24:+.2e} cg={i24['cg_iters']}({i24['m1_s']+i24['m2_s']+i24['ge3_s']:.2f}s) | "
            f"31D merr={merr31:.2e} viol={v31:+.2e} cg={i31['cg_iters']}({i31['m1_s']+i31['m2_s']+i31['ge3_s']:.2f}s)",
            flush=True,
        )

    # Audit 4: ALL 32,198 nonzero pool_v5 vectors (exact 14D (q_0, q_1) projection vs full 31D exact oracle)
    print("AUDIT 4: ALL 32,198 Nonzero pool_v5 Vectors", flush=True)
    with np.load(C7 / "c7_3_pool_v5.npz") as z_p5:
        p5_keys = list(z_p5.files)
        p5 = z_p5["samp"].astype(np.float64)
    p5_nz = p5[np.sum(p5, axis=1) > 0.5]
    assert len(p5_nz) == 32198
    coords17 = ps.pc.s4.ORB7_3_COORDS
    orb17_of: dict[tuple[int, int, int], int] = {}
    mult17 = np.zeros(17, dtype=np.float64)
    for oi, (a_, b_, c_) in enumerate(coords17):
        pts = {((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7)
               for p in ((a_,b_,c_), (a_,c_,b_), (b_,a_,c_), (b_,c_,a_), (c_,a_,b_), (c_,b_,a_))
               for s0 in (1, -1) for s1 in (1, -1) for s2 in (1, -1)}
        mult17[oi] = float(len(pts))
        for pt_ in pts:
            orb17_of[pt_] = oi
    B_q0 = np.zeros((7, 17), dtype=np.float64)
    B_q1 = np.zeros((7, 17), dtype=np.float64)
    for oi, (y, z) in enumerate(ORB8[1:]):
        pts8 = {((s1 * a) % 7, (s2 * b) % 7) for a, b in ((y, z), (z, y)) for s1 in (1, -1) for s2 in (1, -1)}
        for yy, zz in pts8:
            o0 = orb17_of[(0, yy, zz)]
            o1 = orb17_of[(1, yy, zz)]
            B_q0[oi, o0] += 1.0 / (len(pts8) * mult17[o0])
            B_q1[oi, o1] += 1.0 / (len(pts8) * mult17[o1])
    Q_p5 = np.zeros((len(p5_nz), 14), dtype=np.float64)
    p_norm = p5_nz / p5_nz[:, :1]
    Q_p5[:, :7] = p_norm @ B_q0.T
    Q_p5[:, 7:14] = p_norm @ B_q1.T
    max_p5_viol = -1e9
    for _ in range(40):
        f31 = np.zeros(31, dtype=np.float64)
        fq = rng.normal(size=14); fq /= np.linalg.norm(fq)
        f31[:14] = fq
        g31, _, _ = sep31.exact_max(f31)
        mx = float(np.max(Q_p5 @ fq - g31))
        if mx > max_p5_viol:
            max_p5_viol = mx
    assert max_p5_viol <= 1e-12
    print(f"  pool_v5 (40 exact 31D oracle dirs on q0,q1 x {len(p5_nz)} vecs, keys={p5_keys}): max_viol={max_p5_viol:+.3e}", flush=True)

    return {
        "u0_counts": {"sym_d4_orbits": int(u0_sym["n_L"]), "unreduced": int(u0_nosym["n_L"])},
        "m2_counts": {"n_m": int(m2_sym["n_m"]), "sym_pairs": int(m2_sym["n_pairs"]), "unreduced_pairs": int(m2_nosym["n_pairs"])},
        "m_counts": {"sym_d4_broken": int(cov_sym["n_sets"]), "true_unreduced": int(cov_nosym_full["n_sets"])},
        "audit1_dp_vs_bruteforce": {"max_diff": float(dp_max_diff)},
        "audit2_nosym_crosscheck": {
            "m1_max_diff": float(m1_diff),
            "m2_max_diff": float(m2_diff),
            "full_vs_242972M_max_diff": float(full_diff),
            "avg_m1_ms": float(1e3 * np.mean(m1_ts)),
            "avg_m2_ms": float(1e3 * np.mean(m2_ts)),
            "avg_ge3_ms": float(1e3 * np.mean(ge3_ts)),
        },
        "audit3_witnesses": wit_audit,
        "audit4_pool_v5": {
            "keys": p5_keys,
            "n_nonzero": int(len(p5_nz)),
            "n_dirs": 40,
            "max_viol": float(max_p5_viol),
            "note": "Exact 14D (q_0, q_1) projection checked against full 31D exact oracle (pool_v5 stores n_17 1-point counts).",
        },
        "elapsed_s": time.perf_counter() - t0,
    }


if __name__ == "__main__":
    aud = run_mandatory_audits(n_threads=8)
    (HERE / "audit_t3c0_exact.json").write_text(json.dumps(aud, indent=2, allow_nan=False))
    print(f"\nALL MANDATORY AUDITS PASSED in {aud['elapsed_s']:.1f}s -> audit_t3c0_exact.json")
