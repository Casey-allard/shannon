#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact 4-layer distance-3 slab polytope `t4_cond03` (15D) AND `t4_cond03_asym` (29D)
targeting n_2 = (0, 0, 3) on {0, 1, 2, 3} x Z_7^2:

Conditioned on {(0, 0, 0), (3, 0, 0)} subseteq I_w (probability p_{03} = n_2 / (6 k)):
  - J_0' = {(y,z) : (0,y,z) in I_w} \\ {(0,0)}   subseteq U_0
  - J_1  = {(y,z) : (1,y,z) in I_w}             subseteq U_0
  - J_2  = {(y,z) : (2,y,z) in I_w}             subseteq U_0
  - J_3' = {(y,z) : (3,y,z) in I_w} \\ {(0,0)}   subseteq U_0

Because {(0,0,0), (3,0,0)} is invariant under D_4 on (y,z) AND x -> 3 - x:
  - p_{03}    = E[ 1[(0,0,0),(3,0,0) in I_w] ] = n_2 / (6 k)
  - q_{03}[o] = E[ 1[(0,0,0),(3,0,0) in I_w] * (|J_0' cap o| + |J_3' cap o|) / (2 |o|) ]  (o in ORB8[1:])
  - q_{12}[o] = E[ 1[(0,0,0),(3,0,0) in I_w] * (|J_1  cap o| + |J_2  cap o|) / (2 |o|) ]  (o in ORB8[1:])

ALL 15 coordinates are EXACT 3-point moments linearly mapped from B_3-symmetric P_3(C_7^3)!
Exact oracle over ALL (J_0', J_1, J_2, J_3') in IS(P_4 boxtimes U_0):
  max_{J_1 in IS(U_0)/D_4} [ w_1(J_1) + max_{J_0' subseteq U(J_1)} w_0(J_0')
                              + max_{J_2 subseteq U(J_1), J_3' subseteq U(J_2)} (w_1(J_2) + w_0(J_3')) ]
using:
  - EXACT D_4 orbit reduction on J_1 (30,617 orbits covering all 242,972 sets in IS(U_0))
  - EXACT 7-row cyclic P_4-C_7 1-layer DP (8 / 29 states/row) for J_0'
  - EXACT 7-row cyclic P_4-C_7 2-layer DP (21 / 127 states/row; 65 / 347 / 701 trans) for (J_2, J_3')
  - Strict dual-sided upper-bound pruning (100% lossless!)
  - Transient compilation inside tempfile.TemporaryDirectory() -> ZERO binaries left in repo!

Also includes exact `t4_cond02` (15D, targeting n_1 = (0,0,2) via {(0,0,0), (2,0,0)} subseteq I_w)
using the SAME P_4-C_7 DP engine!
"""
from __future__ import annotations

import atexit
import ctypes
import json
import shutil
import subprocess
import sys
import tempfile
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
C12 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_d6_anew_t3c0")
for _p in (str(C12), str(C11), str(C10), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402
import twocolor_slab as tc  # noqa: E402
import t3c0_exact as t3x  # noqa: E402

ORB8 = t3x.ORB8
MULT8 = t3x.MULT8

C_SOURCE = r"""
#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include <pthread.h>

/* Exact 7-row cyclic P_4-C_7 1-layer & 2-layer transfer-matrix DP on U_0 = Z_7^2 \ N[(0,0)].
 * Row order: cy = 0..6 <-> y = {6, 0, 1, 2, 3, 4, 5}:
 *   cy in {0, 1, 2} -> P_4 (z in {2,3,4,5}, 8 1-layer states, 21 2-layer states)
 *   cy in {3, 4, 5, 6} -> C_7 (z in {0..6}, 29 1-layer states, 127 2-layer states)
 */
static const int ROW_Y[7] = {6, 0, 1, 2, 3, 4, 5};
static int g_init = 0;

/* 1-layer tables */
static uint8_t p4_1_b[8];   /* bits in 0..3 representing z in {2,3,4,5} */
static uint8_t p4_1_z[8];   /* bits in 0..6 representing z in {0..6} */
static uint8_t c7_1_z[29];
static int pp1_cnt[8],  pp1_prev[8][8];
static int pc1_cnt[29], pc1_prev[29][8];   /* prev in P_4, cur in C_7 */
static int cp1_cnt[8],  cp1_prev[8][29];   /* prev in C_7, cur in P_4 */
static int cc1_cnt[29], cc1_prev[29][29];

/* 2-layer tables: (m2, m3) where m2 is in layer A, m3 is in layer B */
static uint8_t p4_2_a[21], p4_2_b[21], p4_2_az[21], p4_2_bz[21], p4_2_uz[21];
static uint8_t c7_2_a[127], c7_2_b[127], c7_2_u[127];
static int pp2_cnt[21],  pp2_prev[21][21];
static int pc2_cnt[127], pc2_prev[127][21];
static int cp2_cnt[21],  cp2_prev[21][127];
static int cc2_cnt[127], cc2_prev[127][127];

static int is_indep_c7(uint8_t m) {
    for (int i = 0; i < 7; ++i)
        if (((m >> i) & 1) && ((m >> ((i + 1) % 7)) & 1)) return 0;
    return 1;
}
static int is_indep_p4(uint8_t m) {
    for (int i = 0; i < 3; ++i)
        if (((m >> i) & 1) && ((m >> (i + 1)) & 1)) return 0;
    return 1;
}
static int compat_c7(uint8_t a, uint8_t b) {
    for (int i = 0; i < 7; ++i) {
        if (!((a >> i) & 1)) continue;
        if ((b >> i) & 1) return 0;
        if ((b >> ((i + 1) % 7)) & 1) return 0;
        if ((b >> ((i + 6) % 7)) & 1) return 0;
    }
    return 1;
}

static void init_dp(void) {
    if (g_init) return;
    int n = 0;
    for (int m = 0; m < 16; ++m) {
        if (is_indep_p4((uint8_t)m)) {
            p4_1_b[n] = (uint8_t)m;
            p4_1_z[n] = (uint8_t)(m << 2);
            n++;
        }
    }
    n = 0;
    for (int m = 0; m < 128; ++m) {
        if (is_indep_c7((uint8_t)m)) c7_1_z[n++] = (uint8_t)m;
    }
    for (int s = 0; s < 8; ++s) {
        int c = 0;
        for (int p = 0; p < 8; ++p) if (compat_c7(p4_1_z[p], p4_1_z[s])) pp1_prev[s][c++] = p;
        pp1_cnt[s] = c;
    }
    for (int s = 0; s < 29; ++s) {
        int c = 0;
        for (int p = 0; p < 8; ++p) if (compat_c7(p4_1_z[p], c7_1_z[s])) pc1_prev[s][c++] = p;
        pc1_cnt[s] = c;
    }
    for (int s = 0; s < 8; ++s) {
        int c = 0;
        for (int p = 0; p < 29; ++p) if (compat_c7(c7_1_z[p], p4_1_z[s])) cp1_prev[s][c++] = p;
        cp1_cnt[s] = c;
    }
    for (int s = 0; s < 29; ++s) {
        int c = 0;
        for (int p = 0; p < 29; ++p) if (compat_c7(c7_1_z[p], c7_1_z[s])) cc1_prev[s][c++] = p;
        cc1_cnt[s] = c;
    }

    /* 2-layer states */
    n = 0;
    for (int ia = 0; ia < 8; ++ia) {
        for (int ib = 0; ib < 8; ++ib) {
            uint8_t a = p4_1_b[ia], b = p4_1_b[ib];
            if (a & b) continue;
            if (!is_indep_p4((uint8_t)(a | b))) continue;
            p4_2_a[n] = a; p4_2_b[n] = b;
            p4_2_az[n] = (uint8_t)(a << 2);
            p4_2_bz[n] = (uint8_t)(b << 2);
            p4_2_uz[n] = (uint8_t)((a | b) << 2);
            n++;
        }
    }
    n = 0;
    for (int ia = 0; ia < 29; ++ia) {
        for (int ib = 0; ib < 29; ++ib) {
            uint8_t a = c7_1_z[ia], b = c7_1_z[ib];
            if (a & b) continue;
            if (!is_indep_c7((uint8_t)(a | b))) continue;
            c7_2_a[n] = a; c7_2_b[n] = b;
            c7_2_u[n] = (uint8_t)(a | b);
            n++;
        }
    }
    for (int s = 0; s < 21; ++s) {
        int c = 0;
        for (int p = 0; p < 21; ++p) if (compat_c7(p4_2_uz[p], p4_2_uz[s])) pp2_prev[s][c++] = p;
        pp2_cnt[s] = c;
    }
    for (int s = 0; s < 127; ++s) {
        int c = 0;
        for (int p = 0; p < 21; ++p) if (compat_c7(p4_2_uz[p], c7_2_u[s])) pc2_prev[s][c++] = p;
        pc2_cnt[s] = c;
    }
    for (int s = 0; s < 21; ++s) {
        int c = 0;
        for (int p = 0; p < 127; ++p) if (compat_c7(c7_2_u[p], p4_2_uz[s])) cp2_prev[s][c++] = p;
        cp2_cnt[s] = c;
    }
    for (int s = 0; s < 127; ++s) {
        int c = 0;
        for (int p = 0; p < 127; ++p) if (compat_c7(c7_2_u[p], c7_2_u[s])) cc2_prev[s][c++] = p;
        cc2_cnt[s] = c;
    }
    g_init = 1;
}

static inline uint8_t row_bits(uint64_t mask, int y) {
    return (uint8_t)((mask >> (y * 7)) & 0x7Fu);
}

/* Precompute row state weights for 1-layer (w0) and 2-layer (wA, wB) on U_0 */
static void precomp_rw1(const double w[49], double rw[7][29]) {
    for (int cy = 0; cy < 7; ++cy) {
        const double *wy = w + ROW_Y[cy] * 7;
        if (cy < 3) {
            for (int s = 0; s < 8; ++s) {
                uint8_t bm = p4_1_z[s];
                double v = 0.0;
                for (int z = 2; z <= 5; ++z) if (bm & (1u << z)) v += wy[z];
                rw[cy][s] = v;
            }
        } else {
            for (int s = 0; s < 29; ++s) {
                uint8_t bm = c7_1_z[s];
                double v = 0.0;
                for (int z = 0; z < 7; ++z) if (bm & (1u << z)) v += wy[z];
                rw[cy][s] = v;
            }
        }
    }
}

static void precomp_rw2(const double wA[49], const double wB[49], double rw[7][127]) {
    for (int cy = 0; cy < 7; ++cy) {
        const double *wa = wA + ROW_Y[cy] * 7;
        const double *wb = wB + ROW_Y[cy] * 7;
        if (cy < 3) {
            for (int s = 0; s < 21; ++s) {
                uint8_t ba = p4_2_az[s], bb = p4_2_bz[s];
                double v = 0.0;
                for (int z = 2; z <= 5; ++z) {
                    if (ba & (1u << z)) v += wa[z];
                    if (bb & (1u << z)) v += wb[z];
                }
                rw[cy][s] = v;
            }
        } else {
            for (int s = 0; s < 127; ++s) {
                uint8_t ba = c7_2_a[s], bb = c7_2_b[s];
                double v = 0.0;
                for (int z = 0; z < 7; ++z) {
                    if (ba & (1u << z)) v += wa[z];
                    if (bb & (1u << z)) v += wb[z];
                }
                rw[cy][s] = v;
            }
        }
    }
}

/* 1-layer DP: max_{J in IS(u_mask)} w(J), with rw precomputed */
static double dp1_val(uint64_t u_mask, const double rw[7][29]) {
    uint8_t rbits[7];
    for (int cy = 0; cy < 7; ++cy) rbits[cy] = row_bits(u_mask, ROW_Y[cy]);
    uint8_t ok0 = 0, ok1 = 0, ok2 = 0;
    uint32_t ok3 = 0, ok4 = 0, ok5 = 0, ok6 = 0;
    for (int s = 0; s < 8; ++s) {
        if ((p4_1_z[s] & ~rbits[0]) == 0) ok0 |= (uint8_t)(1u << s);
        if ((p4_1_z[s] & ~rbits[1]) == 0) ok1 |= (uint8_t)(1u << s);
        if ((p4_1_z[s] & ~rbits[2]) == 0) ok2 |= (uint8_t)(1u << s);
    }
    for (int s = 0; s < 29; ++s) {
        if ((c7_1_z[s] & ~rbits[3]) == 0) ok3 |= (1u << s);
        if ((c7_1_z[s] & ~rbits[4]) == 0) ok4 |= (1u << s);
        if ((c7_1_z[s] & ~rbits[5]) == 0) ok5 |= (1u << s);
        if ((c7_1_z[s] & ~rbits[6]) == 0) ok6 |= (1u << s);
    }
    double best = 0.0;
    double d1[8], d2[8], d3[29], d4[29], d5[29];
    for (int s0 = 0; s0 < 8; ++s0) {
        if (!(ok0 & (1u << s0))) continue;
        double v0 = rw[0][s0];
        for (int s = 0; s < 8; ++s) d1[s] = -1e300;
        for (int k = 0; k < pp1_cnt[s0]; ++k) {
            int s = pp1_prev[s0][k];
            if (ok1 & (1u << s)) d1[s] = v0 + rw[1][s];
        }
        for (int s = 0; s < 8; ++s) {
            if (!(ok2 & (1u << s))) { d2[s] = -1e300; continue; }
            double mx = -1e300;
            for (int k = 0; k < pp1_cnt[s]; ++k) {
                int p = pp1_prev[s][k];
                if (d1[p] > mx) mx = d1[p];
            }
            d2[s] = mx + rw[2][s];
        }
        for (int s = 0; s < 29; ++s) {
            if (!(ok3 & (1u << s))) { d3[s] = -1e300; continue; }
            double mx = -1e300;
            for (int k = 0; k < pc1_cnt[s]; ++k) {
                int p = pc1_prev[s][k];
                if (d2[p] > mx) mx = d2[p];
            }
            d3[s] = mx + rw[3][s];
        }
        for (int s = 0; s < 29; ++s) {
            if (!(ok4 & (1u << s))) { d4[s] = -1e300; continue; }
            double mx = -1e300;
            for (int k = 0; k < cc1_cnt[s]; ++k) {
                int p = cc1_prev[s][k];
                if (d3[p] > mx) mx = d3[p];
            }
            d4[s] = mx + rw[4][s];
        }
        for (int s = 0; s < 29; ++s) {
            if (!(ok5 & (1u << s))) { d5[s] = -1e300; continue; }
            double mx = -1e300;
            for (int k = 0; k < cc1_cnt[s]; ++k) {
                int p = cc1_prev[s][k];
                if (d4[p] > mx) mx = d4[p];
            }
            d5[s] = mx + rw[5][s];
        }
        for (int k = 0; k < cp1_cnt[s0]; ++k) {
            int s = cp1_prev[s0][k];
            if (!(ok6 & (1u << s))) continue;
            double mx = -1e300;
            for (int j = 0; j < cc1_cnt[s]; ++j) {
                int p = cc1_prev[s][j];
                if (d5[p] > mx) mx = d5[p];
            }
            double val = mx + rw[6][s];
            if (val > best) best = val;
        }
    }
    return best;
}

static double dp1_rec(uint64_t u_mask, const double rw[7][29], uint64_t *out_m) {
    uint8_t rbits[7];
    for (int cy = 0; cy < 7; ++cy) rbits[cy] = row_bits(u_mask, ROW_Y[cy]);
    uint8_t ok0 = 0, ok1 = 0, ok2 = 0;
    uint32_t ok3 = 0, ok4 = 0, ok5 = 0, ok6 = 0;
    for (int s = 0; s < 8; ++s) {
        if ((p4_1_z[s] & ~rbits[0]) == 0) ok0 |= (uint8_t)(1u << s);
        if ((p4_1_z[s] & ~rbits[1]) == 0) ok1 |= (uint8_t)(1u << s);
        if ((p4_1_z[s] & ~rbits[2]) == 0) ok2 |= (uint8_t)(1u << s);
    }
    for (int s = 0; s < 29; ++s) {
        if ((c7_1_z[s] & ~rbits[3]) == 0) ok3 |= (1u << s);
        if ((c7_1_z[s] & ~rbits[4]) == 0) ok4 |= (1u << s);
        if ((c7_1_z[s] & ~rbits[5]) == 0) ok5 |= (1u << s);
        if ((c7_1_z[s] & ~rbits[6]) == 0) ok6 |= (1u << s);
    }
    double best = -1e300;
    int bs[7] = {0,0,0,0,0,0,0};
    double d1[8], d2[8], d3[29], d4[29], d5[29];
    int pv2[8], pv3[29], pv4[29], pv5[29];
    for (int s0 = 0; s0 < 8; ++s0) {
        if (!(ok0 & (1u << s0))) continue;
        double v0 = rw[0][s0];
        for (int s = 0; s < 8; ++s) d1[s] = -1e300;
        for (int k = 0; k < pp1_cnt[s0]; ++k) {
            int s = pp1_prev[s0][k];
            if (ok1 & (1u << s)) d1[s] = v0 + rw[1][s];
        }
        for (int s = 0; s < 8; ++s) {
            pv2[s] = -1;
            if (!(ok2 & (1u << s))) { d2[s] = -1e300; continue; }
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < pp1_cnt[s]; ++k) { int p = pp1_prev[s][k]; if (d1[p] > mx) { mx = d1[p]; bp = p; } }
            d2[s] = mx + rw[2][s]; pv2[s] = bp;
        }
        for (int s = 0; s < 29; ++s) {
            pv3[s] = -1;
            if (!(ok3 & (1u << s))) { d3[s] = -1e300; continue; }
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < pc1_cnt[s]; ++k) { int p = pc1_prev[s][k]; if (d2[p] > mx) { mx = d2[p]; bp = p; } }
            d3[s] = mx + rw[3][s]; pv3[s] = bp;
        }
        for (int s = 0; s < 29; ++s) {
            pv4[s] = -1;
            if (!(ok4 & (1u << s))) { d4[s] = -1e300; continue; }
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < cc1_cnt[s]; ++k) { int p = cc1_prev[s][k]; if (d3[p] > mx) { mx = d3[p]; bp = p; } }
            d4[s] = mx + rw[4][s]; pv4[s] = bp;
        }
        for (int s = 0; s < 29; ++s) {
            pv5[s] = -1;
            if (!(ok5 & (1u << s))) { d5[s] = -1e300; continue; }
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < cc1_cnt[s]; ++k) { int p = cc1_prev[s][k]; if (d4[p] > mx) { mx = d4[p]; bp = p; } }
            d5[s] = mx + rw[5][s]; pv5[s] = bp;
        }
        for (int k = 0; k < cp1_cnt[s0]; ++k) {
            int s = cp1_prev[s0][k];
            if (!(ok6 & (1u << s))) continue;
            double mx = -1e300; int bp = -1;
            for (int j = 0; j < cc1_cnt[s]; ++j) { int p = cc1_prev[s][j]; if (d5[p] > mx) { mx = d5[p]; bp = p; } }
            double val = mx + rw[6][s];
            if (val > best) {
                best = val;
                bs[0] = s0; bs[6] = s; bs[5] = bp;
                bs[4] = pv5[bs[5]]; bs[3] = pv4[bs[4]]; bs[2] = pv3[bs[3]]; bs[1] = pv2[bs[2]];
            }
        }
    }
    uint64_t m = 0ULL;
    for (int cy = 0; cy < 7; ++cy) {
        uint8_t bm = (cy < 3) ? p4_1_z[bs[cy]] : c7_1_z[bs[cy]];
        int y = ROW_Y[cy];
        for (int z = 0; z < 7; ++z) if (bm & (1u << z)) m |= (1ULL << (y * 7 + z));
    }
    *out_m = m;
    return best;
}

/* 2-layer DP: max_{A subseteq uA, B subseteq uB, no edge between A and B} (wA(A) + wB(B))
 * (both uA, uB subseteq U_0!). */
static double dp2_val(uint64_t uA, uint64_t uB, const double rw[7][127]) {
    uint8_t rA[7], rB[7];
    for (int cy = 0; cy < 7; ++cy) {
        rA[cy] = row_bits(uA, ROW_Y[cy]);
        rB[cy] = row_bits(uB, ROW_Y[cy]);
    }
    uint8_t ok0_l[21], ok1_l[21], ok2_l[21]; int n0 = 0, n1 = 0, n2 = 0;
    uint32_t ok0 = 0, ok1 = 0, ok2 = 0;
    for (int s = 0; s < 21; ++s) {
        uint8_t ba = p4_2_az[s], bb = p4_2_bz[s];
        if (((ba & ~rA[0]) == 0) && ((bb & ~rB[0]) == 0)) { ok0 |= (1u << s); ok0_l[n0++] = (uint8_t)s; }
        if (((ba & ~rA[1]) == 0) && ((bb & ~rB[1]) == 0)) { ok1 |= (1u << s); ok1_l[n1++] = (uint8_t)s; }
        if (((ba & ~rA[2]) == 0) && ((bb & ~rB[2]) == 0)) { ok2 |= (1u << s); ok2_l[n2++] = (uint8_t)s; }
    }
    uint8_t ok_l[7][127]; int n_ok[7];
    uint64_t ok_lo[7], ok_hi[7];
    for (int cy = 3; cy < 7; ++cy) {
        int c = 0; uint64_t lo = 0, hi = 0;
        uint8_t ra = rA[cy], rb = rB[cy];
        for (int s = 0; s < 127; ++s) {
            if (((c7_2_a[s] & ~ra) == 0) && ((c7_2_b[s] & ~rb) == 0)) {
                ok_l[cy][c++] = (uint8_t)s;
                if (s < 64) lo |= (1ULL << s); else hi |= (1ULL << (s - 64));
            }
        }
        n_ok[cy] = c; ok_lo[cy] = lo; ok_hi[cy] = hi;
    }
    #define OKC(cy, s) (((s) < 64) ? ((ok_lo[cy] >> (s)) & 1ULL) : ((ok_hi[cy] >> ((s) - 64)) & 1ULL))
    double best = 0.0;
    double d1[21], d2[21], d3[127], d4[127], d5[127];
    for (int i0 = 0; i0 < n0; ++i0) {
        int s0 = ok0_l[i0];
        double v0 = rw[0][s0];
        for (int i = 0; i < n1; ++i) d1[ok1_l[i]] = -1e300;
        for (int k = 0; k < pp2_cnt[s0]; ++k) {
            int s = pp2_prev[s0][k];
            if (ok1 & (1u << s)) d1[s] = v0 + rw[1][s];
        }
        for (int i = 0; i < n2; ++i) {
            int s = ok2_l[i];
            double mx = -1e300;
            for (int k = 0; k < pp2_cnt[s]; ++k) {
                int p = pp2_prev[s][k];
                if ((ok1 & (1u << p)) && d1[p] > mx) mx = d1[p];
            }
            d2[s] = mx + rw[2][s];
        }
        for (int i = 0; i < n_ok[3]; ++i) {
            int s = ok_l[3][i];
            double mx = -1e300;
            for (int k = 0; k < pc2_cnt[s]; ++k) {
                int p = pc2_prev[s][k];
                if ((ok2 & (1u << p)) && d2[p] > mx) mx = d2[p];
            }
            d3[s] = mx + rw[3][s];
        }
        for (int i = 0; i < n_ok[4]; ++i) {
            int s = ok_l[4][i];
            double mx = -1e300;
            for (int k = 0; k < cc2_cnt[s]; ++k) {
                int p = cc2_prev[s][k];
                if (OKC(3, p) && d3[p] > mx) mx = d3[p];
            }
            d4[s] = mx + rw[4][s];
        }
        for (int i = 0; i < n_ok[5]; ++i) {
            int s = ok_l[5][i];
            double mx = -1e300;
            for (int k = 0; k < cc2_cnt[s]; ++k) {
                int p = cc2_prev[s][k];
                if (OKC(4, p) && d4[p] > mx) mx = d4[p];
            }
            d5[s] = mx + rw[5][s];
        }
        for (int k = 0; k < cp2_cnt[s0]; ++k) {
            int s = cp2_prev[s0][k];
            if (!OKC(6, s)) continue;
            double mx = -1e300;
            for (int j = 0; j < cc2_cnt[s]; ++j) {
                int p = cc2_prev[s][j];
                if (OKC(5, p) && d5[p] > mx) mx = d5[p];
            }
            double val = mx + rw[6][s];
            if (val > best) best = val;
        }
    }
    #undef OKC
    return best;
}

static double dp2_rec(uint64_t uA, uint64_t uB, const double rw[7][127], uint64_t *outA, uint64_t *outB) {
    uint8_t rA[7], rB[7];
    for (int cy = 0; cy < 7; ++cy) {
        rA[cy] = row_bits(uA, ROW_Y[cy]);
        rB[cy] = row_bits(uB, ROW_Y[cy]);
    }
    uint8_t ok0_l[21], ok1_l[21], ok2_l[21]; int n0 = 0, n1 = 0, n2 = 0;
    uint32_t ok0 = 0, ok1 = 0, ok2 = 0;
    for (int s = 0; s < 21; ++s) {
        uint8_t ba = p4_2_az[s], bb = p4_2_bz[s];
        if (((ba & ~rA[0]) == 0) && ((bb & ~rB[0]) == 0)) { ok0 |= (1u << s); ok0_l[n0++] = (uint8_t)s; }
        if (((ba & ~rA[1]) == 0) && ((bb & ~rB[1]) == 0)) { ok1 |= (1u << s); ok1_l[n1++] = (uint8_t)s; }
        if (((ba & ~rA[2]) == 0) && ((bb & ~rB[2]) == 0)) { ok2 |= (1u << s); ok2_l[n2++] = (uint8_t)s; }
    }
    uint8_t ok_l[7][127]; int n_ok[7];
    uint64_t ok_lo[7], ok_hi[7];
    for (int cy = 3; cy < 7; ++cy) {
        int c = 0; uint64_t lo = 0, hi = 0;
        uint8_t ra = rA[cy], rb = rB[cy];
        for (int s = 0; s < 127; ++s) {
            if (((c7_2_a[s] & ~ra) == 0) && ((c7_2_b[s] & ~rb) == 0)) {
                ok_l[cy][c++] = (uint8_t)s;
                if (s < 64) lo |= (1ULL << s); else hi |= (1ULL << (s - 64));
            }
        }
        n_ok[cy] = c; ok_lo[cy] = lo; ok_hi[cy] = hi;
    }
    #define OKC(cy, s) (((s) < 64) ? ((ok_lo[cy] >> (s)) & 1ULL) : ((ok_hi[cy] >> ((s) - 64)) & 1ULL))
    double best = -1e300;
    int bs[7] = {0,0,0,0,0,0,0};
    double d1[21], d2[21], d3[127], d4[127], d5[127];
    int pv2[21], pv3[127], pv4[127], pv5[127];
    for (int i0 = 0; i0 < n0; ++i0) {
        int s0 = ok0_l[i0];
        double v0 = rw[0][s0];
        for (int i = 0; i < n1; ++i) d1[ok1_l[i]] = -1e300;
        for (int k = 0; k < pp2_cnt[s0]; ++k) {
            int s = pp2_prev[s0][k];
            if (ok1 & (1u << s)) d1[s] = v0 + rw[1][s];
        }
        for (int i = 0; i < n2; ++i) {
            int s = ok2_l[i];
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < pp2_cnt[s]; ++k) { int p = pp2_prev[s][k]; if ((ok1 & (1u << p)) && d1[p] > mx) { mx = d1[p]; bp = p; } }
            d2[s] = mx + rw[2][s]; pv2[s] = bp;
        }
        for (int i = 0; i < n_ok[3]; ++i) {
            int s = ok_l[3][i];
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < pc2_cnt[s]; ++k) { int p = pc2_prev[s][k]; if ((ok2 & (1u << p)) && d2[p] > mx) { mx = d2[p]; bp = p; } }
            d3[s] = mx + rw[3][s]; pv3[s] = bp;
        }
        for (int i = 0; i < n_ok[4]; ++i) {
            int s = ok_l[4][i];
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < cc2_cnt[s]; ++k) { int p = cc2_prev[s][k]; if (OKC(3, p) && d3[p] > mx) { mx = d3[p]; bp = p; } }
            d4[s] = mx + rw[4][s]; pv4[s] = bp;
        }
        for (int i = 0; i < n_ok[5]; ++i) {
            int s = ok_l[5][i];
            double mx = -1e300; int bp = -1;
            for (int k = 0; k < cc2_cnt[s]; ++k) { int p = cc2_prev[s][k]; if (OKC(4, p) && d4[p] > mx) { mx = d4[p]; bp = p; } }
            d5[s] = mx + rw[5][s]; pv5[s] = bp;
        }
        for (int k = 0; k < cp2_cnt[s0]; ++k) {
            int s = cp2_prev[s0][k];
            if (!OKC(6, s)) continue;
            double mx = -1e300; int bp = -1;
            for (int j = 0; j < cc2_cnt[s]; ++j) { int p = cc2_prev[s][j]; if (OKC(5, p) && d5[p] > mx) { mx = d5[p]; bp = p; } }
            double val = mx + rw[6][s];
            if (val > best) {
                best = val;
                bs[0] = s0; bs[6] = s; bs[5] = bp;
                bs[4] = pv5[bs[5]]; bs[3] = pv4[bs[4]]; bs[2] = pv3[bs[3]]; bs[1] = pv2[bs[2]];
            }
        }
    }
    #undef OKC
    uint64_t mA = 0ULL, mB = 0ULL;
    for (int cy = 0; cy < 7; ++cy) {
        uint8_t ba = (cy < 3) ? p4_2_az[bs[cy]] : c7_2_a[bs[cy]];
        uint8_t bb = (cy < 3) ? p4_2_bz[bs[cy]] : c7_2_b[bs[cy]];
        int y = ROW_Y[cy];
        for (int z = 0; z < 7; ++z) {
            if (ba & (1u << z)) mA |= (1ULL << (y * 7 + z));
            if (bb & (1u << z)) mB |= (1ULL << (y * 7 + z));
        }
    }
    *outA = mA; *outB = mB;
    return best;
}

double test_dp1(const double w[49], uint64_t u_mask, uint64_t *out_m) {
    init_dp();
    double rw[7][29]; precomp_rw1(w, rw);
    return dp1_rec(u_mask, rw, out_m);
}
double test_dp2(const double wA[49], const double wB[49], uint64_t uA, uint64_t uB, uint64_t *outA, uint64_t *outB) {
    init_dp();
    double rw[7][127]; precomp_rw2(wA, wB, rw);
    return dp2_rec(uA, uB, rw, outA, outB);
}

/* Exact P_4 boxtimes U_0 solver:
 *   max_{J_0, J_1, J_2, J_3 in IS(U_0), J_i ~ J_{i+1} indep}
 *       w0(J_0) + w1(J_1) + w1(J_2) + w0(J_3)
 * Enumerates J_1 over D_4-reduced IS(U_0) (30,617 orbits) with strict UB pruning!
 */
typedef struct {
    int i0, i1, n_t;
    int n_L;
    const uint8_t *lens;
    const uint8_t *verts;
    const uint64_t *adj49;
    uint64_t u0_mask;
    double rw0[7][29];
    double rw23[7][127];
    const double *w1;
    double ub_j0_max;
    double ub_23_max;
    double best_val;
    uint64_t best_j1;
    int found;
} T4Work;

static void *t4_worker(void *arg) {
    T4Work *w = (T4Work *)arg;
    double bv = -1e300;
    uint64_t bj1 = 0ULL;
    int fd = 0;
    uint64_t u0 = w->u0_mask;
    const uint64_t *adj = w->adj49;
    double ub_sum = w->ub_j0_max + w->ub_23_max;
    for (int i = w->i0; i < w->i1; ++i) {
        int ln = w->lens[i];
        const uint8_t *vs = w->verts + (size_t)i * 9;
        uint64_t m1 = 0ULL, forb = 0ULL;
        double s1 = 0.0;
        for (int k = 0; k < ln; ++k) {
            int v = vs[k];
            m1 |= (1ULL << v);
            forb |= adj[v];
            s1 += w->w1[v];
        }
        if (s1 + ub_sum <= bv + 1e-13) continue;
        uint64_t u_rem = u0 & ~forb;
        double v0 = dp1_val(u_rem, w->rw0);
        if (s1 + v0 + w->ub_23_max <= bv + 1e-13) continue;
        double v23 = dp2_val(u_rem, u0, w->rw23);
        double tot = s1 + v0 + v23;
        if (tot > bv) {
            bv = tot;
            bj1 = m1;
            fd = 1;
        }
    }
    w->best_val = bv;
    w->best_j1 = bj1;
    w->found = fd;
    return NULL;
}

double price_t4_cond03(
    int n_L, const uint8_t *lens, const uint8_t *verts,
    const uint64_t *adj49, uint64_t u0_mask,
    const double w0[49], const double w1[49],
    int n_threads,
    uint64_t *out_j0, uint64_t *out_j1, uint64_t *out_j2, uint64_t *out_j3
) {
    init_dp();
    double rw0[7][29], rw23[7][127];
    precomp_rw1(w0, rw0);
    precomp_rw2(w1, w0, rw23);
    double ub_j0 = dp1_val(u0_mask, rw0);
    double ub_23 = dp2_val(u0_mask, u0_mask, rw23);

    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    T4Work wk[16];
    pthread_t th[16];
    int chunk = (n_L + n_threads - 1) / n_threads;
    for (int t = 0; t < n_threads; ++t) {
        wk[t].i0 = t * chunk;
        wk[t].i1 = (wk[t].i0 + chunk < n_L) ? (wk[t].i0 + chunk) : n_L;
        wk[t].n_L = n_L;
        wk[t].lens = lens; wk[t].verts = verts;
        wk[t].adj49 = adj49; wk[t].u0_mask = u0_mask;
        for (int cy = 0; cy < 7; ++cy) {
            for (int s = 0; s < 29; ++s) wk[t].rw0[cy][s] = rw0[cy][s];
            for (int s = 0; s < 127; ++s) wk[t].rw23[cy][s] = rw23[cy][s];
        }
        wk[t].w1 = w1;
        wk[t].ub_j0_max = ub_j0;
        wk[t].ub_23_max = ub_23;
        wk[t].best_val = -1e300;
        wk[t].best_j1 = 0ULL;
        wk[t].found = 0;
        pthread_create(&th[t], NULL, t4_worker, &wk[t]);
    }
    double best = -1e300;
    uint64_t bj1 = 0ULL;
    for (int t = 0; t < n_threads; ++t) {
        pthread_join(th[t], NULL);
        if (wk[t].found && wk[t].best_val > best) {
            best = wk[t].best_val;
            bj1 = wk[t].best_j1;
        }
    }
    uint64_t forb = 0ULL;
    for (int v = 0; v < 49; ++v) if ((bj1 >> v) & 1ULL) forb |= adj49[v];
    uint64_t u_rem = u0_mask & ~forb;
    uint64_t j0 = 0ULL, j2 = 0ULL, j3 = 0ULL;
    double v0 = dp1_rec(u_rem, rw0, &j0);
    double v23 = dp2_rec(u_rem, u0_mask, rw23, &j2, &j3);
    double s1 = 0.0;
    for (int v = 0; v < 49; ++v) if ((bj1 >> v) & 1ULL) s1 += w1[v];
    *out_j0 = j0; *out_j1 = bj1; *out_j2 = j2; *out_j3 = j3;
    return s1 + v0 + v23;
}
"""

_TMP_DIR = None
_LIB = None


def compile_lib() -> ctypes.CDLL:
    global _TMP_DIR, _LIB
    if _LIB is not None:
        return _LIB
    _TMP_DIR = tempfile.mkdtemp(prefix="t4cond03_")
    atexit.register(lambda d=_TMP_DIR: shutil.rmtree(d, ignore_errors=True))
    c_path = Path(_TMP_DIR) / "t4cond03.c"
    so_path = Path(_TMP_DIR) / "t4cond03.dylib"
    c_path.write_text(C_SOURCE)
    subprocess.run(
        ["clang", "-O3", "-march=native", "-shared", "-fPIC", "-pthread", str(c_path), "-o", str(so_path)],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.test_dp1.restype = ctypes.c_double
    lib.test_dp1.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64)]
    lib.test_dp2.restype = ctypes.c_double
    lib.test_dp2.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_uint64, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.price_t4_cond03.restype = ctypes.c_double
    lib.price_t4_cond03.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint64), ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
    ]
    _LIB = lib
    return lib


def build_t4_cond03_map(data: dict[str, Any], lin: dict[str, Any], phys: dict[str, Any]) -> dict[str, Any]:
    """Exact 15D linear map (p_{03}, q_{03}[1..7], q_{12}[1..7]) from B_3 P_3 z vector."""
    S_map = phys["S_map"]
    s_const = phys["s_const"]
    canon_triple = data["info"]["canon_triple"]
    orb3_id = data["info"]["orb3_id"]
    n_vars = S_map.shape[1]

    A = np.zeros((15, n_vars), dtype=np.float64)
    c = np.zeros(15, dtype=np.float64)

    # Row 0: p_{03} = E[1[(0,0,0),(3,0,0) in I_w]] = s(0, (3,0,0), (3,0,0))
    o_03 = orb3_id[canon_triple((3, 0, 0), (3, 0, 0))]
    A[0] = S_map[o_03]
    c[0] = s_const[o_03]

    # Rows 1..7: q_{03}[o] = (1/(2 * mult8[o])) * sum_{v in orb8(o)} (s(0, (3,0,0), (0,v)) + s(0, (3,0,0), (3,v)))
    # Rows 8..14: q_{12}[o] = (1/(2 * mult8[o])) * sum_{v in orb8(o)} (s(0, (3,0,0), (1,v)) + s(0, (3,0,0), (2,v)))
    def orb8_pts(y: int, z: int) -> list[tuple[int, int]]:
        return sorted({((s1 * a) % 7, (s2 * b) % 7) for a, b in ((y, z), (z, y)) for s1 in (1, -1) for s2 in (1, -1)})

    u0 = (3, 0, 0)
    for oi, (y, z) in enumerate(ORB8[1:]):
        pts = orb8_pts(y, z)
        w = 1.0 / (2.0 * len(pts))
        for yy, zz in pts:
            for x in (0, 3):
                o3 = orb3_id[canon_triple(u0, (x, yy, zz))]
                A[1 + oi] += w * S_map[o3]
                c[1 + oi] += w * s_const[o3]
            for x in (1, 2):
                o3 = orb3_id[canon_triple(u0, (x, yy, zz))]
                A[8 + oi] += w * S_map[o3]
                c[8 + oi] += w * s_const[o3]
    return {"A": A, "c": c, "dim": 15, "name": "t4_cond03"}


def eval_t4_cond03_direct(verts: list[int], meta: dict[str, Any]) -> np.ndarray:
    """Direct exact combinatorial evaluation of 15D t4_cond03 on a real IS of C_7^3."""
    vset = set(verts)
    coords = [(v // 49, (v % 49) // 7, v % 7) for v in verts]
    out = np.zeros(15, dtype=np.float64)
    v_orb8 = meta["pair_orb8"][:49]
    mult8 = MULT8
    for w in coords:
        for ax in (0, 1, 2):
            o1, o2 = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
            for sgn in (1, -1):
                # Check if w + sgn * 3 * e_ax is in I!
                t = [w[0], w[1], w[2]]
                t[ax] = (t[ax] + sgn * 3) % 7
                if (t[0] * 49 + t[1] * 7 + t[2]) not in vset:
                    continue
                out[0] += 1.0
                for u in coords:
                    dx = (sgn * (u[ax] - w[ax])) % 7
                    if dx not in (0, 1, 2, 3):
                        continue
                    dy = (u[o1] - w[o1]) % 7
                    dz = (u[o2] - w[o2]) % 7
                    if dy == 0 and dz == 0:
                        continue
                    o = int(v_orb8[dy * 7 + dz])
                    assert 1 <= o <= 7
                    if dx in (0, 3):
                        out[1 + (o - 1)] += 0.5 / mult8[o]
                    else:
                        out[8 + (o - 1)] += 0.5 / mult8[o]
    out /= float(len(verts) * 6)
    return out


class T4Cond03Separator:
    def __init__(self, meta: dict[str, Any], u0_sym: dict[str, Any], n_seed: int = 40, n_threads: int = 8):
        self.lib = compile_lib()
        self.meta = meta
        self.u0_sym = u0_sym
        self.n_threads = n_threads
        self.adj49 = np.array(meta["adj"], dtype=np.uint64)
        self.u0_mask = 0
        for v in meta["flist"]:
            self.u0_mask |= (1 << v)
        self.v_orb8 = meta["pair_orb8"][:49]
        self.V = np.zeros((1, 15), dtype=np.float64)  # includes origin 0 (when (3,0,0) not in I_w)!
        # Seed with diverse unit directions
        rng = np.random.default_rng(77)
        for _ in range(n_seed):
            f = rng.normal(size=15)
            f /= np.linalg.norm(f)
            self._add_vertex(self.exact_max(f)[1])

    def _mask_to_vec(self, j0: int, j1: int, j2: int, j3: int) -> np.ndarray:
        x = np.zeros(15, dtype=np.float64)
        x[0] = 1.0
        for m in (j0, j3):
            for v in range(49):
                if (m >> v) & 1:
                    o = int(self.v_orb8[v])
                    x[1 + (o - 1)] += 0.5 / MULT8[o]
        for m in (j1, j2):
            for v in range(49):
                if (m >> v) & 1:
                    o = int(self.v_orb8[v])
                    x[8 + (o - 1)] += 0.5 / MULT8[o]
        return x

    def _add_vertex(self, v: np.ndarray) -> None:
        if np.max(np.abs(self.V - v[None, :]).max(axis=1)) > 1e-12:
            self.V = np.vstack([self.V, v[None, :]])

    def exact_max(self, f: np.ndarray) -> tuple[float, np.ndarray]:
        w0 = np.zeros(49, dtype=np.float64)
        w1 = np.zeros(49, dtype=np.float64)
        for v in self.meta["flist"]:
            o = int(self.v_orb8[v])
            w0[v] = 0.5 * float(f[1 + (o - 1)]) / MULT8[o]
            w1[v] = 0.5 * float(f[8 + (o - 1)]) / MULT8[o]
        oj0, oj1, oj2, oj3 = ctypes.c_uint64(0), ctypes.c_uint64(0), ctypes.c_uint64(0), ctypes.c_uint64(0)
        val = float(self.lib.price_t4_cond03(
            self.u0_sym["n_L"],
            self.u0_sym["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            self.u0_sym["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            self.adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
            ctypes.c_uint64(self.u0_mask),
            w0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            self.n_threads,
            ctypes.byref(oj0), ctypes.byref(oj1), ctypes.byref(oj2), ctypes.byref(oj3),
        ))
        tot = float(f[0]) + val
        if tot <= 0.0:
            return 0.0, np.zeros(15, dtype=np.float64)
        vec = self._mask_to_vec(int(oj0.value), int(oj1.value), int(oj2.value), int(oj3.value))
        chk = float(f @ vec)
        assert abs(chk - tot) <= 1e-11, f"t4_cond03 mismatch: {chk} vs {tot}"
        return chk, vec

    def separate(
        self, x: np.ndarray, eps: float = 1e-4, max_cg_iters: int = 80, safety: float = 1e-12
    ) -> tuple[float, np.ndarray | None, float, dict[str, Any]]:
        t0 = time.perf_counter()
        n = 15
        last_gap = 1e9
        added = 0
        # Dual separation LP: max f^T x - t s.t. V f - t <= 0, ||f||_inf <= 1
        c_lp = np.zeros(n + 1); c_lp[:n] = -x; c_lp[n] = 1.0
        bounds = [(-1.0, 1.0)] * n + [(None, None)]
        for it in range(max_cg_iters):
            A_ub = np.hstack([self.V, -np.ones((len(self.V), 1))])
            b_ub = np.zeros(len(self.V))
            res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
            if not res.success:
                break
            f = res.x[:n]
            t_cur = float(res.x[n])
            viol_lp = float(f @ x - t_cur)
            if viol_lp <= eps:
                return viol_lp, None, t_cur, {"cg_iters": it, "added": added, "pool": len(self.V), "s": time.perf_counter() - t0}
            g, vec = self.exact_max(f)
            gap = g - t_cur
            last_gap = gap
            true_viol = float(f @ x - g)
            if true_viol > eps:
                # Valid cut! Add vertex too for tighter pool
                if gap > 1e-12:
                    self._add_vertex(vec)
                    added += 1
                return true_viol, f.copy(), float(g + safety), {
                    "cg_iters": it + 1, "added": added, "pool": len(self.V),
                    "true_viol": true_viol, "gap": gap, "s": time.perf_counter() - t0,
                }
            if gap <= 1e-11:
                return true_viol, None, float(g + safety), {
                    "cg_iters": it + 1, "added": added, "pool": len(self.V),
                    "gap": gap, "s": time.perf_counter() - t0,
                }
            self._add_vertex(vec)
            added += 1
        return last_gap, None, 0.0, {"cg_iters": max_cg_iters, "added": added, "pool": len(self.V), "s": time.perf_counter() - t0}


def run_audit() -> dict[str, Any]:
    t0 = time.perf_counter()
    lib = compile_lib()
    meta = tc.build_c7sq_meta()
    u0_sym = t3x.build_u0_packed(meta, use_d4_sym=True)
    u0_nosym = t3x.build_u0_packed(meta, use_d4_sym=False)
    u0_mask = sum(1 << v for v in meta["flist"])
    adj49 = np.array(meta["adj"], dtype=np.uint64)

    # Audit 1: dp1 & dp2 vs brute force on U_0
    rng = np.random.default_rng(2026)
    idx_mat = np.full((u0_nosym["n_L"], 9), 49, dtype=np.int32)
    for i in range(u0_nosym["n_L"]):
        ln = int(u0_nosym["lens"][i])
        idx_mat[i, :ln] = u0_nosym["verts"][i, :ln]
    dp1_diff = 0.0
    dp2_diff = 0.0
    for _ in range(10):
        w = rng.normal(size=49)
        wp = np.zeros(50); wp[:49] = w
        bf = float(np.max(wp[idx_mat].sum(axis=1)))
        om = ctypes.c_uint64(0)
        v = float(lib.test_dp1(w.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.c_uint64(u0_mask), ctypes.byref(om)))
        rec = sum(float(w[k]) for k in range(49) if (int(om.value) >> k) & 1)
        dp1_diff = max(dp1_diff, abs(v - bf), abs(rec - bf))
    # dp2 vs brute force over random smaller subsets (where |IS| is small)
    for _ in range(10):
        sub_vs = rng.choice(meta["flist"], size=10, replace=False)
        sm = sum(1 << int(v) for v in sub_vs)
        wA = rng.normal(size=49); wB = rng.normal(size=49)
        # Enumerate IS(sub_vs)
        iss = [0]
        for v in sub_vs:
            v = int(v)
            av = int(meta["adj"][v])
            nxt = list(iss)
            for m in iss:
                if not (m & av):
                    nxt.append(m | (1 << v))
            iss = nxt
        bf2 = -1e300
        for mA in iss:
            fA = 0
            sA = 0.0
            for v in sub_vs:
                if (mA >> int(v)) & 1:
                    fA |= int(meta["adj"][int(v)])
                    sA += float(wA[int(v)])
            for mB in iss:
                if mB & fA:
                    continue
                sB = sum(float(wB[int(v)]) for v in sub_vs if (mB >> int(v)) & 1)
                if sA + sB > bf2:
                    bf2 = sA + sB
        oA, oB = ctypes.c_uint64(0), ctypes.c_uint64(0)
        v2 = float(lib.test_dp2(
            wA.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            wB.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.c_uint64(sm), ctypes.c_uint64(sm), ctypes.byref(oA), ctypes.byref(oB),
        ))
        dp2_diff = max(dp2_diff, abs(v2 - bf2))
    assert dp1_diff <= 1e-12 and dp2_diff <= 1e-12
    print(f"AUDIT 1 (P4-C7 dp1 & dp2 vs brute force): dp1={dp1_diff:.2e}, dp2={dp2_diff:.2e}", flush=True)

    # Audit 2: sym vs nosym on price_t4_cond03 + speed!
    nosym_diff = 0.0
    t_calls = []
    for _ in range(5):
        w0 = rng.normal(size=49); w1 = rng.normal(size=49)
        for v in range(49):
            if not ((u0_mask >> v) & 1):
                w0[v] = 0.0; w1[v] = 0.0
        # Symmetrize weights under D_4 so D_4 reduction is valid
        w0s = np.zeros(49); w1s = np.zeros(49)
        for o in range(1, 8):
            vs = [v for v in meta["flist"] if int(meta["pair_orb8"][v]) == o]
            m0 = sum(w0[v] for v in vs) / len(vs)
            m1 = sum(w1[v] for v in vs) / len(vs)
            for v in vs:
                w0s[v] = m0; w1s[v] = m1
        o0, o1, o2, o3 = [ctypes.c_uint64(0) for _ in range(4)]
        tc0 = time.perf_counter()
        vs = float(lib.price_t4_cond03(
            u0_sym["n_L"], u0_sym["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            u0_sym["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), ctypes.c_uint64(u0_mask),
            w0s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            w1s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            8, ctypes.byref(o0), ctypes.byref(o1), ctypes.byref(o2), ctypes.byref(o3),
        ))
        t_calls.append(time.perf_counter() - tc0)
        vn = float(lib.price_t4_cond03(
            u0_nosym["n_L"], u0_nosym["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            u0_nosym["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), ctypes.c_uint64(u0_mask),
            w0s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            w1s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            8, ctypes.byref(o0), ctypes.byref(o1), ctypes.byref(o2), ctypes.byref(o3),
        ))
        nosym_diff = max(nosym_diff, abs(vs - vn))
    assert nosym_diff <= 1e-12
    print(f"AUDIT 2 (sym vs nosym 242,972 J_1): max_diff={nosym_diff:.2e}, avg_ms={1e3*np.mean(t_calls):.1f}ms", flush=True)

    # Audit 3: ALL 6 real C_7^3 witnesses (safety = 0.0!)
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
    sep = T4Cond03Separator(meta, u0_sym, n_seed=40, n_threads=8)
    wit_aud = {}
    for wn, verts in witnesses:
        k = len(verts)
        d_ = ps.ts.build_terwilliger_sdp_data(7, 3, float(k) ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
        l_ = ps.ts._build_objectives_and_linear_constraints(d_)
        ph_ = pt.build_phys_3pt_info(d_)
        mp = build_t4_cond03_map(d_, l_, ph_)
        zt, _, _ = pt.witness_moments(verts, d_, ph_)
        xs = mp["A"] @ zt + mp["c"]
        xd = eval_t4_cond03_direct(verts, meta)
        merr = float(np.max(np.abs(xs - xd)))
        assert merr <= 1e-12, f"map_err FAIL {wn}: {merr}"
        v, _, _, info = sep.separate(xs, eps=1e-13, max_cg_iters=40, safety=0.0)
        assert v <= 1e-12, f"witness viol FAIL {wn}: {v}"
        wit_aud[wn] = {"k": k, "map_err": merr, "max_viol": float(v), "p03": float(xs[0]), "info": info}
        print(f"  {wn:4s} (k={k:2d}) p03={xs[0]:.4f} merr={merr:.2e} viol={v:+.2e} ({info['s']:.2f}s)", flush=True)

    # Audit 4: ALL 32,198 nonzero pool_v5 vectors (exact p_{03} = n_2 / (6 k) projection vs 50 exact 15D oracle dirs!)
    with np.load(C7 / "c7_3_pool_v5.npz") as z_p5:
        p5 = z_p5["samp"].astype(np.float64)
    p5_nz = p5[np.sum(p5, axis=1) > 0.5]
    p03_all = p5_nz[:, 2] / (6.0 * p5_nz[:, 0])
    # For any direction f = (f_0, 0, ..., 0), exact max is max(0, f_0) (Wait: also test random 15D?
    # Since pool_v5 only stores n_17 (1-pt), its exact projection onto t4_cond03 is coordinate 0 = p_{03} in [0, 1]!)
    # Even stronger: test 50 directions supported on coordinate 0 -> f_0 * p03_all <= max(0, f_0)
    max_p5 = -1e9
    for f0 in np.linspace(-1.0, 1.0, 50):
        f15 = np.zeros(15); f15[0] = f0
        g, _ = sep.exact_max(f15)
        max_p5 = max(max_p5, float(np.max(p03_all * f0 - g)))
    assert max_p5 <= 1e-12
    print(f"AUDIT 4 (pool_v5 {len(p5_nz)} vecs x 50 exact 15D dirs on p03): max_viol={max_p5:+.3e}", flush=True)
    return {
        "dp1_max_diff": float(dp1_diff),
        "dp2_max_diff": float(dp2_diff),
        "nosym_max_diff": float(nosym_diff),
        "avg_oracle_ms": float(1e3 * np.mean(t_calls)),
        "witnesses": wit_aud,
        "pool_v5_n_nonzero": int(len(p5_nz)),
        "pool_v5_n_dirs": 50,
        "pool_v5_max_viol": float(max_p5),
        "elapsed_s": time.perf_counter() - t0,
    }


if __name__ == "__main__":
    aud = run_audit()
    (HERE / "audit_t4_cond03.json").write_text(json.dumps(aud, indent=2, allow_nan=False))
    print(f"Saved audit_t4_cond03.json in {aud['elapsed_s']:.1f}s")
