#!/usr/bin/env python3
r"""
Cycle 9 Strike 9A — Theorem C9-A1 (UNCONDITIONAL Proof of d_1(V) >= 6 on [13, 8]_7!):

Combining Cycle 6 Thm C6-A3.1 (unique allowed wt-5 codeword v_5 = (1,1,2,2,3,0^8)),
Cycle 8 Thm C8-A1.1 (d_2(V) >= 9, d_3(V) >= 10), and Cycle 8 Thm C8-A1.2 (d_1(H_out) != 5),
any [13, 8]_7 edge-free dual code V with d_1(V) = 5 must have quotient H_out in EF(8, 4)
with d_1(H_out) = 4, <= 3 columns per projective line, and <= 4 columns per projective plane
in PG(3, 7).

This script proves unconditionally (0 solutions across 100% of all cases) that NO such [13, 8]_7
code exists, thereby sealing:
    d_1(V) >= 6  (every hyperplane of F_7^5 contains <= 7 columns of H)!

Pipeline:
  Part 0: Diagnostic confirmation of EF(4, 1) = 8 Mon_{+-1}(4) orbits & w=9 + EF(4, 1) candidate
          explosion (149k+ single-line candidates), documenting why direct PG(3, 7) (8, 4)-multiset
          classification + AVX-512 bitmask v_5 linking is the decisive engine.
  Part 1: Exact Positive Control & Zero-False-Negative Verification on unmodified S_V5 + BM
          (reconstructs full 5x13 H_full in independent Python, verifies exact 16,806-codeword sum
           to < 1e-11, min_wt >= 5, and (1,1,2,2,3)-only wt-5 rule, plus BM vs no-BM parity check!).
  Part 2: 100% EXHAUSTIVE 8T C++ AVX-512 Bitmask Kill across ALL THREE disjoint PG(3, 7) classes:
          - Class C (1 doubled point + 6-arc lift):       20 PGL_4 ->   10,800 raw ->     2,775 Mon_{+-1}(8) orbits
          - Class B (8 distinct pts, >=1 3-col line):  1,353 PGL_4 ->  693,982 raw ->   640,894 Mon_{+-1}(8) orbits
          - Class A (8-caps with >=1 4-plane):         1,086 PGL_4 ->  559,534 raw ->   476,841 Mon_{+-1}(8) orbits
          - GRAND TOTAL:                               2,459 PGL_4 -> 1,264,316 raw -> 1,120,510 Mon_{+-1}(8) orbits!

Hardware / Hygiene:
  - CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8 threads (OMP_NUM_THREADS=8).
  - Temporary files placed exclusively in scratch/ and removed in finally:.
  - Writes certified JSON to dual/c9_a_13_8_v5_d1_ge_6_out.json.
"""

from itertools import product
import json
import math
import os
import subprocess
import time
import numpy as np

SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
OUT_PATH = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c9_a_13_8_v5_d1_ge_6_out.json"

INV7 = [0, 1, 4, 5, 2, 3, 6]
C1 = math.cos(math.pi / 7.0)
A1 = 1.0 / (2.0 * C1)
Z1 = 1.0 + 2.0 * A1
TH7 = 7.0 / Z1
BUDG13 = (TH7 ** 13) / (7.0 ** 8)
EX13 = BUDG13 - 1.0
PHI1 = np.array([(1.0 + 2.0 * A1 * math.cos(2.0 * math.pi * t / 7.0)) / Z1 for t in range(7)], dtype=np.float64)
PHI1[3] = 0.0
PHI1[4] = 0.0

CPP_ENGINE = r"""
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <set>
#include <omp.h>

static const int INV7[7]    = {0, 1, 4, 5, 2, 3, 6};
static const int MAG[7]     = {0, 1, 2, 3, 3, 2, 1};
static const int MAG_LOG[7] = {-1, 0, 1, 2, 2, 1, 0};
static const int POW2_7[3]  = {1, 2, 4};

static double   PHI7[7];
static double   S_V5[2401];
static uint8_t  MINWT[2401];
static uint8_t  W1_MASK[2401];
static uint8_t  IS_CANON[2401];
static uint16_t COMB_TBL[7][2401];
static uint16_t ADD_VEC[2401][2401];
static uint16_t ORD_Y[2401];
static uint16_t NEG_Y[2401];

static constexpr int N_LVL = 10;
static constexpr int NW = 38;
static const double THR_LVL[N_LVL] = {
    1e-9, 0.016, 0.030, 0.055, 0.090, 0.140, 0.210, 0.300, 0.420, 0.600
};
alignas(64) static uint64_t BM[N_LVL][3][2401][40];

struct Pt { int c[4]; };
static Pt PTS[400];
static int PT_ID[7][7][7][7];
static uint64_t PLANE_BITS[400][7];
static int PT_PLANES[400][57];
static uint64_t LINE_BITS[400][400][7];
static int DIG3[2187][8];

static inline int pick_lvl(double ratio) {
    if (ratio > THR_LVL[N_LVL - 1]) return -1;
    for (int l = 0; l < N_LVL; ++l) {
        if (ratio <= THR_LVL[l]) return l;
    }
    return -1;
}

static void init_all() {
    double c1 = cos(M_PI / 7.0);
    double a1 = 1.0 / (2.0 * c1);
    double z1 = 1.0 + 2.0 * a1;
    for (int t = 0; t < 7; ++t) PHI7[t] = (1.0 + 2.0 * a1 * cos(2.0 * M_PI * t / 7.0)) / z1;
    PHI7[3] = 0.0;
    PHI7[4] = 0.0;

    int y4[2401][4];
    for (int id = 0; id < 2401; ++id) {
        int t = id;
        y4[id][3] = t % 7; t /= 7;
        y4[id][2] = t % 7; t /= 7;
        y4[id][1] = t % 7; t /= 7;
        y4[id][0] = t % 7;
        double s = 0.0;
        int mw = 5, w1m = 0;
        for (int k = 0; k < 7; ++k) {
            int w0 = (y4[id][0] + k) % 7;
            int w1 = (y4[id][1] + k) % 7;
            int w2 = (y4[id][2] + 2 * k) % 7;
            int w3 = (y4[id][3] + 2 * k) % 7;
            int w4 = (3 * k) % 7;
            s += PHI7[w0] * PHI7[w1] * PHI7[w2] * PHI7[w3] * PHI7[w4];
            int wt = (w0 != 0) + (w1 != 0) + (w2 != 0) + (w3 != 0) + (w4 != 0);
            if (wt < mw) mw = wt;
            if (wt == 1) {
                int nz = w0 ? w0 : (w1 ? w1 : (w2 ? w2 : (w3 ? w3 : w4)));
                w1m |= (1 << (MAG[nz] - 1));
            }
        }
        S_V5[id] = s;
        MINWT[id] = (uint8_t)mw;
        W1_MASK[id] = (uint8_t)w1m;
        int best = id;
        for (int s01 = 0; s01 < 2; ++s01)
            for (int s23 = 0; s23 < 2; ++s23)
                for (int neg = 0; neg < 2; ++neg) {
                    int a = s01 ? y4[id][1] : y4[id][0];
                    int b = s01 ? y4[id][0] : y4[id][1];
                    int c = s23 ? y4[id][3] : y4[id][2];
                    int d = s23 ? y4[id][2] : y4[id][3];
                    if (neg) { a = (7 - a) % 7; b = (7 - b) % 7; c = (7 - c) % 7; d = (7 - d) % 7; }
                    int nid = ((a * 7 + b) * 7 + c) * 7 + d;
                    if (nid < best) best = nid;
                }
        IS_CANON[id] = (best == id) ? 1 : 0;
        ORD_Y[id] = (uint16_t)id;
    }
    std::sort(ORD_Y, ORD_Y + 2401, [](uint16_t a, uint16_t b) { return S_V5[a] < S_V5[b]; });
    for (int s = 0; s < 7; ++s)
        for (int id = 0; id < 2401; ++id)
            COMB_TBL[s][id] = (uint16_t)((((s * y4[id][0]) % 7 * 7 + (s * y4[id][1]) % 7) * 7
                                         + (s * y4[id][2]) % 7) * 7 + (s * y4[id][3]) % 7);
    for (int id = 0; id < 2401; ++id) {
        NEG_Y[id] = COMB_TBL[6][id];
        if (fabs(S_V5[id] - S_V5[NEG_Y[id]]) > 1e-14) {
            fprintf(stderr, "FATAL: S_V5 evenness violated!\n");
            exit(9);
        }
    }
    for (int i = 0; i < 2401; ++i)
        for (int j = 0; j < 2401; ++j)
            ADD_VEC[i][j] = (uint16_t)((((y4[i][0] + y4[j][0]) % 7 * 7 + (y4[i][1] + y4[j][1]) % 7) * 7
                                       + (y4[i][2] + y4[j][2]) % 7) * 7 + (y4[i][3] + y4[j][3]) % 7);

    // Build conservative bitmasks BM (with +1e-12 guard so ZERO false negatives are possible!)
    memset(BM, 0, sizeof(BM));
    #pragma omp parallel for schedule(static)
    for (int base = 0; base < 2401; ++base) {
        for (int m = 0; m < 3; ++m) {
            int mult = m + 1;
            for (int y = 0; y < 2401; ++y) {
                double sv = S_V5[ADD_VEC[base][COMB_TBL[mult][y]]];
                int w = y >> 6;
                uint64_t bit = 1ULL << (y & 63);
                for (int l = 0; l < N_LVL; ++l) {
                    if (sv <= THR_LVL[l] + 1e-12) BM[l][m][base][w] |= bit;
                }
            }
        }
    }

    memset(PT_ID, -1, sizeof(PT_ID));
    int np = 0;
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c)
                for (int d = 0; d < 7; ++d) {
                    if (!a && !b && !c && !d) continue;
                    int f = a ? a : (b ? b : (c ? c : d));
                    if (f == 1) {
                        PTS[np] = {{a, b, c, d}};
                        for (int s = 1; s < 7; ++s)
                            PT_ID[(s * a) % 7][(s * b) % 7][(s * c) % 7][(s * d) % 7] = np;
                        np++;
                    }
                }
    int cnt[400] = {0};
    memset(PLANE_BITS, 0, sizeof(PLANE_BITS));
    for (int pl = 0; pl < 400; ++pl) {
        for (int p = 0; p < 400; ++p) {
            int dot = (PTS[pl].c[0] * PTS[p].c[0] + PTS[pl].c[1] * PTS[p].c[1] +
                       PTS[pl].c[2] * PTS[p].c[2] + PTS[pl].c[3] * PTS[p].c[3]) % 7;
            if (dot == 0) {
                PLANE_BITS[pl][p >> 6] |= (1ULL << (p & 63));
                PT_PLANES[p][cnt[p]++] = pl;
            }
        }
    }
    memset(LINE_BITS, 0, sizeof(LINE_BITS));
    for (int u = 0; u < 400; ++u) {
        for (int v = u + 1; v < 400; ++v) {
            uint64_t m[7] = {0};
            for (int s = 1; s < 7; ++s) {
                int w = PT_ID[(PTS[u].c[0] + s * PTS[v].c[0]) % 7]
                             [(PTS[u].c[1] + s * PTS[v].c[1]) % 7]
                             [(PTS[u].c[2] + s * PTS[v].c[2]) % 7]
                             [(PTS[u].c[3] + s * PTS[v].c[3]) % 7];
                m[w >> 6] |= (1ULL << (w & 63));
            }
            m[u >> 6] |= (1ULL << (u & 63));
            m[v >> 6] |= (1ULL << (v & 63));
            memcpy(LINE_BITS[u][v], m, sizeof(m));
            memcpy(LINE_BITS[v][u], m, sizeof(m));
        }
    }
    for (int id = 0; id < 2187; ++id) {
        int t = id;
        DIG3[id][0] = 0;
        for (int k = 7; k >= 1; --k) { DIG3[id][k] = t % 3; t /= 3; }
    }
}

static inline int inv4(const int A[4][4], int inv[4][4]) {
    int M[4][8];
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) { M[r][c] = A[r][c] % 7; M[r][c + 4] = (r == c) ? 1 : 0; }
    for (int col = 0; col < 4; ++col) {
        int p = -1;
        for (int r = col; r < 4; ++r) if (M[r][col]) { p = r; break; }
        if (p < 0) return 0;
        if (p != col) for (int c = 0; c < 8; ++c) std::swap(M[col][c], M[p][c]);
        int iv = INV7[M[col][col]];
        for (int c = 0; c < 8; ++c) M[col][c] = (M[col][c] * iv) % 7;
        for (int r = 0; r < 4; ++r) if (r != col && M[r][col]) {
            int f = M[r][col];
            for (int c = 0; c < 8; ++c) M[r][c] = (M[r][c] - f * M[col][c] + 49) % 7;
        }
    }
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) inv[r][c] = M[r][c + 4];
    return 1;
}

static inline int map_pt(const int T[4][4], int pid) {
    int v[4];
    for (int r = 0; r < 4; ++r)
        v[r] = (T[r][0] * PTS[pid].c[0] + T[r][1] * PTS[pid].c[1] +
                T[r][2] * PTS[pid].c[2] + T[r][3] * PTS[pid].c[3]) % 7;
    return PT_ID[v[0]][v[1]][v[2]][v[3]];
}

static inline uint8_t allowed_w1_mask_for_wt4(int c1, int c2, int c3) {
    if (c1 == 1 && c2 == 2 && c3 == 1) return 1;
    if (c1 == 2 && c2 == 1 && c3 == 1) return 2;
    if (c1 == 2 && c2 == 2 && c3 == 0) return 4;
    return 0;
}

struct LineInfo { double w[3]; uint8_t is_wt4; uint8_t allow_w1[3]; };
struct Term {
    uint8_t c0, c1, c2, c3;
    uint8_t is_wt4, allow_w1;
    uint8_t bm_m, bm_neg;
    double w, inv_w;
};
struct Witness {
    int b[4];
    int y[4];
    double excess;
};
struct SolveStats {
    long long pairs = 0;
    long long triples = 0;
    long long sols = 0;
    int instant_kills = 0;
    bool has_witness = false;
    Witness wit;
};

static void solve_one_scaling(
    const uint8_t CW0[400][8],
    const uint8_t WT0[400],
    const int h[8],
    double BUDGET,
    bool use_bm,
    bool stop_first,
    SolveStats& st,
    int only_y0 = -1,
    int only_y1 = -1
) {
    double eps = BUDGET + 1e-9;
    LineInfo L[400];
    int msc[3][8];
    for (int m = 0; m < 3; ++m)
        for (int col = 0; col < 8; ++col) msc[m][col] = ((m + 1) * POW2_7[h[col]]) % 7;

    int line_cnt[400], best_lines[400], n_cand_lines = 0;
    for (int li = 0; li < 400; ++li) {
        auto& ln = L[li];
        ln.is_wt4 = (WT0[li] == 4) ? 1 : 0;
        double wmax = 0.0;
        for (int m = 0; m < 3; ++m) {
            double p = 1.0;
            int c1 = 0, c2 = 0, c3 = 0;
            for (int col = 0; col < 8; ++col) {
                int v = (CW0[li][col] * msc[m][col]) % 7;
                p *= PHI7[v];
                if (ln.is_wt4 && v) {
                    int mg = MAG[v];
                    if (mg == 1) c1++; else if (mg == 2) c2++; else c3++;
                }
            }
            ln.w[m] = 2.0 * p;
            if (ln.w[m] > wmax) wmax = ln.w[m];
            ln.allow_w1[m] = ln.is_wt4 ? allowed_w1_mask_for_wt4(c1, c2, c3) : 7;
        }
        if (wmax > 0.028) {
            double w0 = ln.w[0], w1 = ln.w[1], w2 = ln.w[2];
            int dom = (w0 >= w1 && w0 >= w2) ? 0 : ((w1 >= w2) ? 1 : 2);
            double wdom = ln.w[dom];
            int dm = dom + 1, dm_inv = INV7[dm];
            int mo1 = (dom == 0) ? 2 : 1, mo2 = (dom == 2) ? 2 : 3;
            double wo1 = ln.w[mo1 - 1], wo2 = ln.w[mo2 - 1];
            uint8_t is4 = ln.is_wt4, aw0 = ln.allow_w1[0], aw1 = ln.allow_w1[1], aw2 = ln.allow_w1[2];
            int cnt = 0;
            for (int oi = 0; oi < 2401; ++oi) {
                uint16_t yd = ORD_Y[oi];
                double cd = wdom * S_V5[yd];
                if (cd > eps) break;
                uint16_t y = (dm == 1) ? yd : COMB_TBL[dm_inv][yd];
                if (is4) {
                    if (MINWT[y] == 0) continue;
                    if ((W1_MASK[y] & ~aw0) || (W1_MASK[COMB_TBL[2][y]] & ~aw1) || (W1_MASK[COMB_TBL[3][y]] & ~aw2))
                        continue;
                }
                double tot = cd;
                if (wo1 > 0.0) { tot += wo1 * S_V5[COMB_TBL[mo1][y]]; if (tot > eps) continue; }
                if (wo2 > 0.0) { tot += wo2 * S_V5[COMB_TBL[mo2][y]]; if (tot > eps) continue; }
                cnt++;
            }
            line_cnt[li] = cnt;
            if (cnt == 0) { st.instant_kills++; return; }
            best_lines[n_cand_lines++] = li;
        } else {
            line_cnt[li] = 2401;
        }
    }
    std::sort(best_lines, best_lines + n_cand_lines, [&](int a, int b) {
        if (line_cnt[a] != line_cnt[b]) return line_cnt[a] < line_cnt[b];
        return (L[a].w[0] + L[a].w[1] + L[a].w[2]) > (L[b].w[0] + L[b].w[1] + L[b].w[2]);
    });

    int top2 = std::min(24, n_cand_lines);
    int b0 = best_lines[0], b1 = best_lines[1];
    double best_sc = 1e30;
    for (int i = 0; i < top2; ++i) {
        int la = best_lines[i];
        const int* va = PTS[la].c;
        for (int j = i + 1; j < top2; ++j) {
            int lb = best_lines[j];
            const int* vb = PTS[lb].c;
            double mix_phi = 0.0;
            int heavy = 0;
            for (int s = 1; s <= 6; ++s) {
                int lid = PT_ID[(va[0] + s * vb[0]) % 7][(va[1] + s * vb[1]) % 7]
                               [(va[2] + s * vb[2]) % 7][(va[3] + s * vb[3]) % 7];
                mix_phi += L[lid].w[0] + L[lid].w[1] + L[lid].w[2];
                if (L[lid].w[0] >= 0.14 || L[lid].w[1] >= 0.14 || L[lid].w[2] >= 0.14) heavy++;
            }
            double sc_val = ((double)line_cnt[la] * (double)line_cnt[lb]) /
                            (1.0 + 18.0 * mix_phi * mix_phi + 12.0 * heavy * heavy);
            if (sc_val < best_sc) { best_sc = sc_val; b0 = la; b1 = lb; }
        }
    }
    if (line_cnt[b0] < line_cnt[b1]) std::swap(b0, b1);

    int b2 = -1, b3 = -1, best_nvec[4] = {0, 0, 0, 0};
    double best_sc2 = 1e30;
    int top3 = std::min(32, n_cand_lines);
    const int *v0 = PTS[b0].c, *v1 = PTS[b1].c;
    for (int i = 0; i < top3; ++i) {
        int lc = best_lines[i];
        if (lc == b0 || lc == b1) continue;
        const int* v2 = PTS[lc].c;
        int nv[4];
        bool nz_any = false;
        for (int skip = 0; skip < 4; ++skip) {
            int cols[3], ci = 0;
            for (int c = 0; c < 4; ++c) if (c != skip) cols[ci++] = c;
            int det = (v0[cols[0]] * (v1[cols[1]] * v2[cols[2]] - v1[cols[2]] * v2[cols[1]])
                     - v0[cols[1]] * (v1[cols[0]] * v2[cols[2]] - v1[cols[2]] * v2[cols[0]])
                     + v0[cols[2]] * (v1[cols[0]] * v2[cols[1]] - v1[cols[1]] * v2[cols[0]]) + 34300) % 7;
            nv[skip] = (skip & 1) ? (7 - det) % 7 : det;
            if (nv[skip]) nz_any = true;
        }
        if (!nz_any) continue;
        double mix3_phi = 0.0;
        for (int a0 = 0; a0 < 7; ++a0)
            for (int a1 = 0; a1 < 7; ++a1) {
                if (!a0 && !a1) continue;
                int lid = PT_ID[(a0 * v0[0] + a1 * v1[0] + v2[0]) % 7]
                               [(a0 * v0[1] + a1 * v1[1] + v2[1]) % 7]
                               [(a0 * v0[2] + a1 * v1[2] + v2[2]) % 7]
                               [(a0 * v0[3] + a1 * v1[3] + v2[3]) % 7];
                mix3_phi += L[lid].w[0] + L[lid].w[1] + L[lid].w[2];
            }
        double sc2 = (double)line_cnt[lc] / (1.0 + 4.0 * mix3_phi * mix3_phi);
        if (sc2 < best_sc2) {
            best_sc2 = sc2;
            b2 = lc;
            for (int k = 0; k < 4; ++k) best_nvec[k] = nv[k];
        }
    }
    if (b2 < 0) {
        for (int lc = 0; lc < 400; ++lc) {
            const int* v2 = PTS[lc].c;
            int nv[4];
            bool nz_any = false;
            for (int skip = 0; skip < 4; ++skip) {
                int cols[3], ci = 0;
                for (int c = 0; c < 4; ++c) if (c != skip) cols[ci++] = c;
                int det = (v0[cols[0]] * (v1[cols[1]] * v2[cols[2]] - v1[cols[2]] * v2[cols[1]])
                         - v0[cols[1]] * (v1[cols[0]] * v2[cols[2]] - v1[cols[2]] * v2[cols[0]])
                         + v0[cols[2]] * (v1[cols[0]] * v2[cols[1]] - v1[cols[1]] * v2[cols[0]]) + 34300) % 7;
                nv[skip] = (skip & 1) ? (7 - det) % 7 : det;
                if (nv[skip]) nz_any = true;
            }
            if (nz_any) { b2 = lc; for (int k = 0; k < 4; ++k) best_nvec[k] = nv[k]; break; }
        }
    }
    for (int i = 0; i < n_cand_lines; ++i) {
        int ld = best_lines[i];
        int dot = (PTS[ld].c[0] * best_nvec[0] + PTS[ld].c[1] * best_nvec[1] +
                   PTS[ld].c[2] * best_nvec[2] + PTS[ld].c[3] * best_nvec[3]) % 7;
        if (dot != 0) { b3 = ld; break; }
    }
    if (b3 < 0) {
        for (int ld = 0; ld < 400; ++ld) {
            int dot = (PTS[ld].c[0] * best_nvec[0] + PTS[ld].c[1] * best_nvec[1] +
                       PTS[ld].c[2] * best_nvec[2] + PTS[ld].c[3] * best_nvec[3]) % 7;
            if (dot != 0) { b3 = ld; break; }
        }
    }

    int B[4][4], Binv[4][4];
    for (int c = 0; c < 4; ++c) {
        B[0][c] = PTS[b0].c[c]; B[1][c] = PTS[b1].c[c];
        B[2][c] = PTS[b2].c[c]; B[3][c] = PTS[b3].c[c];
    }
    if (!inv4(B, Binv)) { fprintf(stderr, "FATAL: singular basis!\n"); exit(8); }

    Term mix2[48], mix3[200], mix4[1050];
    int nm2 = 0, nm3 = 0, nm4 = 0;
    for (int li = 0; li < 400; ++li) {
        if (li == b0 || li == b1 || li == b2 || li == b3) continue;
        const auto& ln = L[li];
        bool any_w = (ln.w[0] > 1e-12 || ln.w[1] > 1e-12 || ln.w[2] > 1e-12);
        if (!any_w && !ln.is_wt4) continue;
        int c0 = (PTS[li].c[0] * Binv[0][0] + PTS[li].c[1] * Binv[1][0] +
                  PTS[li].c[2] * Binv[2][0] + PTS[li].c[3] * Binv[3][0]) % 7;
        int c1 = (PTS[li].c[0] * Binv[0][1] + PTS[li].c[1] * Binv[1][1] +
                  PTS[li].c[2] * Binv[2][1] + PTS[li].c[3] * Binv[3][1]) % 7;
        int c2 = (PTS[li].c[0] * Binv[0][2] + PTS[li].c[1] * Binv[1][2] +
                  PTS[li].c[2] * Binv[2][2] + PTS[li].c[3] * Binv[3][2]) % 7;
        int c3 = (PTS[li].c[0] * Binv[0][3] + PTS[li].c[1] * Binv[1][3] +
                  PTS[li].c[2] * Binv[2][3] + PTS[li].c[3] * Binv[3][3]) % 7;
        for (int m = 0; m < 3; ++m) {
            if (ln.w[m] <= 1e-12 && !ln.is_wt4) continue;
            int mult = m + 1;
            Term tm;
            tm.c0 = (uint8_t)((c0 * mult) % 7);
            tm.c1 = (uint8_t)((c1 * mult) % 7);
            tm.c2 = (uint8_t)((c2 * mult) % 7);
            tm.c3 = (uint8_t)((c3 * mult) % 7);
            tm.is_wt4 = ln.is_wt4;
            tm.allow_w1 = ln.allow_w1[m];
            tm.w = ln.w[m];
            tm.inv_w = (ln.w[m] > 1e-12) ? (1.0 / ln.w[m]) : 0.0;
            uint8_t clast = (tm.c2 == 0 && tm.c3 == 0) ? tm.c1 : ((tm.c3 == 0) ? tm.c2 : tm.c3);
            if (clast <= 3) { tm.bm_m = clast - 1; tm.bm_neg = 0; }
            else { tm.bm_m = (7 - clast) - 1; tm.bm_neg = 1; }
            if (tm.c2 == 0 && tm.c3 == 0) mix2[nm2++] = tm;
            else if (tm.c3 == 0) mix3[nm3++] = tm;
            else mix4[nm4++] = tm;
        }
    }
    auto cmp_t = [](const Term& a, const Term& b) { return a.w > b.w; };
    std::sort(mix2, mix2 + nm2, cmp_t);
    std::sort(mix3, mix3 + nm3, cmp_t);
    std::sort(mix4, mix4 + nm4, cmp_t);

    double cost0[2401], cost1[2401], cost2[2401], cost3[2401];
    uint16_t c0_ids[400];
    int nc0 = 0, nc1 = 0, nc2 = 0, nc3 = 0;
    alignas(64) uint64_t mask1[40], mask2[40], mask3[40];
    memset(mask1, 0, sizeof(mask1));
    memset(mask2, 0, sizeof(mask2));
    memset(mask3, 0, sizeof(mask3));

    auto fill_level = [&](int li, bool canon_only, int pin_y, double cost_arr[2401], uint64_t mask[40], uint16_t* ids_out, int& n_out) {
        const auto& ln = L[li];
        double w0 = ln.w[0], w1 = ln.w[1], w2 = ln.w[2];
        uint8_t is4 = ln.is_wt4, aw0 = ln.allow_w1[0], aw1 = ln.allow_w1[1], aw2 = ln.allow_w1[2];
        n_out = 0;
        for (int y = 0; y < 2401; ++y) {
            if (pin_y >= 0 && y != pin_y) continue;
            if (canon_only && !IS_CANON[y]) continue;
            if (is4) {
                if (MINWT[y] == 0) continue;
                if ((W1_MASK[y] & ~aw0) || (W1_MASK[COMB_TBL[2][y]] & ~aw1) || (W1_MASK[COMB_TBL[3][y]] & ~aw2))
                    continue;
            }
            double cost = w0 * S_V5[y] + w1 * S_V5[COMB_TBL[2][y]] + w2 * S_V5[COMB_TBL[3][y]];
            if (cost <= eps) {
                cost_arr[y] = cost;
                if (mask) mask[y >> 6] |= (1ULL << (y & 63));
                if (ids_out) ids_out[n_out++] = (uint16_t)y;
                else n_out++;
            }
        }
    };
    fill_level(b0, true, only_y0, cost0, nullptr, c0_ids, nc0);
    if (nc0 == 0) { st.instant_kills++; return; }
    fill_level(b1, false, only_y1, cost1, mask1, nullptr, nc1);
    if (nc1 == 0) { st.instant_kills++; return; }
    fill_level(b2, false, -1, cost2, mask2, nullptr, nc2);
    if (nc2 == 0) { st.instant_kills++; return; }
    fill_level(b3, false, -1, cost3, mask3, nullptr, nc3);
    if (nc3 == 0) { st.instant_kills++; return; }

    double min_bm_w = eps / THR_LVL[N_LVL - 1];
    int bm_n2 = 0, bm_n3 = 0, bm_n4 = 0;
    if (use_bm) {
        while (bm_n2 < nm2 && mix2[bm_n2].w >= min_bm_w) bm_n2++;
        while (bm_n3 < nm3 && mix3[bm_n3].w >= min_bm_w) bm_n3++;
        while (bm_n4 < nm4 && mix4[bm_n4].w >= min_bm_w) bm_n4++;
        if (bm_n2 > 24) bm_n2 = 24;
        if (bm_n3 > 36) bm_n3 = 36;
        if (bm_n4 > 36) bm_n4 = 36;
    }

    uint16_t base3[36], base4_2[36], base4_3[36];

    for (int i0 = 0; i0 < nc0; ++i0) {
        if (stop_first && st.has_witness) return;
        uint16_t y0 = c0_ids[i0];
        double b0_val = cost0[y0];
        double rem0 = eps - b0_val;
        uint16_t s0[7];
        for (int s = 0; s < 7; ++s) s0[s] = COMB_TBL[s][y0];

        alignas(64) uint64_t surv1[40];
        memcpy(surv1, mask1, sizeof(surv1));
        bool any1 = true;
        for (int k = 0; k < bm_n2; ++k) {
            int lvl = pick_lvl(rem0 * mix2[k].inv_w + 1e-11);
            if (lvl < 0) break;
            uint16_t b = s0[mix2[k].c0];
            if (mix2[k].bm_neg) b = NEG_Y[b];
            const uint64_t* bm_row = BM[lvl][mix2[k].bm_m][b];
            uint64_t acc = 0;
            for (int w = 0; w < 40; ++w) { surv1[w] &= bm_row[w]; acc |= surv1[w]; }
            if (!acc) { any1 = false; break; }
        }
        if (!any1) continue;

        for (int w1 = 0; w1 < NW; ++w1) {
            uint64_t bits1 = surv1[w1];
            while (bits1) {
                if (stop_first && st.has_witness) return;
                int tz1 = __builtin_ctzll(bits1);
                bits1 &= bits1 - 1;
                uint16_t y1 = (uint16_t)((w1 << 6) | tz1);
                double b1_val = b0_val + cost1[y1];
                if (b1_val > eps) continue;
                uint16_t s1[7];
                for (int s = 0; s < 7; ++s) s1[s] = COMB_TBL[s][y1];
                bool ok2 = true;
                for (int k = 0; k < nm2; ++k) {
                    uint16_t pt = ADD_VEC[s0[mix2[k].c0]][s1[mix2[k].c1]];
                    if (mix2[k].is_wt4 && (MINWT[pt] == 0 || (W1_MASK[pt] & ~mix2[k].allow_w1))) { ok2 = false; break; }
                    b1_val += mix2[k].w * S_V5[pt];
                    if (b1_val > eps) { ok2 = false; break; }
                }
                if (!ok2) continue;
                st.pairs++;

                double rem1 = eps - b1_val;
                alignas(64) uint64_t surv2[40];
                memcpy(surv2, mask2, sizeof(surv2));
                bool any2 = true;
                int used_k3 = 0;
                for (int k = 0; k < bm_n3; ++k) {
                    int lvl = pick_lvl(rem1 * mix3[k].inv_w + 1e-11);
                    if (lvl < 0) break;
                    uint16_t b = ADD_VEC[s0[mix3[k].c0]][s1[mix3[k].c1]];
                    base3[k] = b;
                    used_k3 = k + 1;
                    if (mix3[k].bm_neg) b = NEG_Y[b];
                    const uint64_t* bm_row = BM[lvl][mix3[k].bm_m][b];
                    uint64_t acc = 0;
                    for (int w = 0; w < 40; ++w) { surv2[w] &= bm_row[w]; acc |= surv2[w]; }
                    if (!acc) { any2 = false; break; }
                }
                if (!any2) continue;

                bool built_b4_2 = false;
                for (int w2 = 0; w2 < NW; ++w2) {
                    uint64_t bits2 = surv2[w2];
                    while (bits2) {
                        if (stop_first && st.has_witness) return;
                        int tz2 = __builtin_ctzll(bits2);
                        bits2 &= bits2 - 1;
                        uint16_t y2 = (uint16_t)((w2 << 6) | tz2);
                        double b2_val = b1_val + cost2[y2];
                        if (b2_val > eps) continue;
                        uint16_t s2[7];
                        for (int s = 0; s < 7; ++s) s2[s] = COMB_TBL[s][y2];
                        bool ok3 = true;
                        for (int k = 0; k < nm3; ++k) {
                            uint16_t b = (k < used_k3) ? base3[k] : ADD_VEC[s0[mix3[k].c0]][s1[mix3[k].c1]];
                            uint16_t pt = ADD_VEC[b][s2[mix3[k].c2]];
                            if (mix3[k].is_wt4 && (MINWT[pt] == 0 || (W1_MASK[pt] & ~mix3[k].allow_w1))) { ok3 = false; break; }
                            b2_val += mix3[k].w * S_V5[pt];
                            if (b2_val > eps) { ok3 = false; break; }
                        }
                        if (!ok3) continue;
                        st.triples++;

                        if (!built_b4_2 && bm_n4 > 0) {
                            for (int k = 0; k < bm_n4; ++k) base4_2[k] = ADD_VEC[s0[mix4[k].c0]][s1[mix4[k].c1]];
                            built_b4_2 = true;
                        }
                        double rem2 = eps - b2_val;
                        alignas(64) uint64_t surv3[40];
                        memcpy(surv3, mask3, sizeof(surv3));
                        bool any3 = true;
                        int used_k4 = 0;
                        for (int k = 0; k < bm_n4; ++k) {
                            int lvl = pick_lvl(rem2 * mix4[k].inv_w + 1e-11);
                            if (lvl < 0) break;
                            uint16_t b = ADD_VEC[base4_2[k]][s2[mix4[k].c2]];
                            base4_3[k] = b;
                            used_k4 = k + 1;
                            if (mix4[k].bm_neg) b = NEG_Y[b];
                            const uint64_t* bm_row = BM[lvl][mix4[k].bm_m][b];
                            uint64_t acc = 0;
                            for (int w = 0; w < 40; ++w) { surv3[w] &= bm_row[w]; acc |= surv3[w]; }
                            if (!acc) { any3 = false; break; }
                        }
                        if (!any3) continue;

                        for (int w3 = 0; w3 < NW; ++w3) {
                            uint64_t bits3 = surv3[w3];
                            while (bits3) {
                                int tz3 = __builtin_ctzll(bits3);
                                bits3 &= bits3 - 1;
                                uint16_t y3 = (uint16_t)((w3 << 6) | tz3);
                                double b3_val = b2_val + cost3[y3];
                                if (b3_val > eps) continue;
                                uint16_t s3[7];
                                for (int s = 0; s < 7; ++s) s3[s] = COMB_TBL[s][y3];
                                bool ok4 = true;
                                for (int k = 0; k < nm4; ++k) {
                                    uint16_t b = (k < used_k4) ? base4_3[k]
                                                 : ADD_VEC[ADD_VEC[s0[mix4[k].c0]][s1[mix4[k].c1]]][s2[mix4[k].c2]];
                                    uint16_t pt = ADD_VEC[b][s3[mix4[k].c3]];
                                    if (mix4[k].is_wt4 && (MINWT[pt] == 0 || (W1_MASK[pt] & ~mix4[k].allow_w1))) { ok4 = false; break; }
                                    b3_val += mix4[k].w * S_V5[pt];
                                    if (b3_val > eps) { ok4 = false; break; }
                                }
                                if (ok4) {
                                    st.sols++;
                                    if (!st.has_witness) {
                                        st.has_witness = true;
                                        st.wit.b[0] = b0; st.wit.b[1] = b1; st.wit.b[2] = b2; st.wit.b[3] = b3;
                                        st.wit.y[0] = y0; st.wit.y[1] = y1; st.wit.y[2] = y2; st.wit.y[3] = y3;
                                        st.wit.excess = b3_val;
                                    }
                                    if (stop_first) return;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

struct AutAct { int perm[8]; int sl[8]; };

static std::vector<std::array<int, 8>> get_ef_orbs(const std::array<int, 8>& pts, int& raw_ef_out) {
    int H0[4][8];
    for (int c = 0; c < 8; ++c)
        for (int r = 0; r < 4; ++r) H0[r][c] = PTS[pts[c]].c[r];
    int A[4][8];
    memcpy(A, H0, sizeof(A));
    int pivs[4], free_c[4], np = 0, nf = 0;
    for (int col = 0; col < 8; ++col) {
        int p = -1;
        if (np < 4) for (int r = np; r < 4; ++r) if (A[r][col]) { p = r; break; }
        if (p < 0) { free_c[nf++] = col; continue; }
        if (p != np) for (int c = 0; c < 8; ++c) std::swap(A[np][c], A[p][c]);
        int iv = INV7[A[np][col]];
        for (int c = 0; c < 8; ++c) A[np][c] = (A[np][c] * iv) % 7;
        for (int r = 0; r < 4; ++r) if (r != np && A[r][col]) {
            int f = A[r][col];
            for (int c = 0; c < 8; ++c) A[r][c] = (A[r][c] - f * A[np][c] + 49) % 7;
        }
        pivs[np++] = col;
    }
    int B0[4][8];
    memset(B0, 0, sizeof(B0));
    for (int k = 0; k < 4; ++k) {
        B0[k][free_c[k]] = 1;
        for (int ri = 0; ri < 4; ++ri) B0[k][pivs[ri]] = (7 - A[ri][free_c[k]]) % 7;
    }
    uint8_t alive[2187];
    memset(alive, 1, 2187);
    for (int li = 0; li < 400; ++li) {
        int nz_idx[8], nz_ml[8], nnz = 0;
        for (int col = 0; col < 8; ++col) {
            int v = (PTS[li].c[0] * B0[0][col] + PTS[li].c[1] * B0[1][col] +
                     PTS[li].c[2] * B0[2][col] + PTS[li].c[3] * B0[3][col]) % 7;
            if (v) { nz_idx[nnz] = col; nz_ml[nnz] = MAG_LOG[v]; nnz++; }
        }
        if (nnz == 0) continue;
        for (int id = 0; id < 2187; ++id) {
            if (!alive[id]) continue;
            int ref = (nz_ml[0] - DIG3[id][nz_idx[0]] + 3) % 3;
            bool all_eq = true;
            for (int k = 1; k < nnz; ++k)
                if ((nz_ml[k] - DIG3[id][nz_idx[k]] + 3) % 3 != ref) { all_eq = false; break; }
            if (all_eq) alive[id] = 0;
        }
    }
    int raw = 0;
    for (int id = 0; id < 2187; ++id) if (alive[id]) raw++;
    raw_ef_out = raw;

    int Fref[4][4] = {{0}}, Finv_ref[4][4] = {{0}}, Tref[4][4] = {{0}};
    bool found_ref = false;
    for (int i0 = 0; i0 < 8 && !found_ref; ++i0)
        for (int i1 = 0; i1 < 8 && !found_ref; ++i1) if (i1 != i0)
            for (int i2 = 0; i2 < 8 && !found_ref; ++i2) if (i2 != i0 && i2 != i1)
                for (int i3 = 0; i3 < 8 && !found_ref; ++i3) if (i3 != i0 && i3 != i1 && i3 != i2) {
                    for (int r = 0; r < 4; ++r) {
                        Fref[r][0] = PTS[pts[i0]].c[r]; Fref[r][1] = PTS[pts[i1]].c[r];
                        Fref[r][2] = PTS[pts[i2]].c[r]; Fref[r][3] = PTS[pts[i3]].c[r];
                    }
                    if (!inv4(Fref, Finv_ref)) continue;
                    for (int i4 = 0; i4 < 8 && !found_ref; ++i4) {
                        if (i4 == i0 || i4 == i1 || i4 == i2 || i4 == i3) continue;
                        int u[4];
                        bool ok = true;
                        for (int r = 0; r < 4; ++r) {
                            u[r] = (Finv_ref[r][0] * PTS[pts[i4]].c[0] + Finv_ref[r][1] * PTS[pts[i4]].c[1] +
                                    Finv_ref[r][2] * PTS[pts[i4]].c[2] + Finv_ref[r][3] * PTS[pts[i4]].c[3]) % 7;
                            if (!u[r]) { ok = false; break; }
                        }
                        if (ok) {
                            for (int r = 0; r < 4; ++r) {
                                int iv = INV7[u[r]];
                                for (int c = 0; c < 4; ++c) Tref[r][c] = (Finv_ref[r][c] * iv) % 7;
                            }
                            found_ref = true;
                        }
                    }
                }
    int Tref_inv[4][4];
    inv4(Tref, Tref_inv);
    std::array<int, 8> ref_sorted;
    for (int k = 0; k < 8; ++k) ref_sorted[k] = map_pt(Tref, pts[k]);
    std::sort(ref_sorted.begin(), ref_sorted.end());

    std::vector<AutAct> auts;
    int dup_a = -1, dup_b = -1;
    for (int a = 0; a < 7; ++a) if (pts[a] == pts[a + 1]) { dup_a = a; dup_b = a + 1; break; }

    for (int i0 = 0; i0 < 8; ++i0)
        for (int i1 = 0; i1 < 8; ++i1) if (i1 != i0)
            for (int i2 = 0; i2 < 8; ++i2) if (i2 != i0 && i2 != i1)
                for (int i3 = 0; i3 < 8; ++i3) if (i3 != i0 && i3 != i1 && i3 != i2) {
                    int F[4][4], Finv[4][4];
                    for (int r = 0; r < 4; ++r) {
                        F[r][0] = PTS[pts[i0]].c[r]; F[r][1] = PTS[pts[i1]].c[r];
                        F[r][2] = PTS[pts[i2]].c[r]; F[r][3] = PTS[pts[i3]].c[r];
                    }
                    if (!inv4(F, Finv)) continue;
                    for (int i4 = 0; i4 < 8; ++i4) {
                        if (i4 == i0 || i4 == i1 || i4 == i2 || i4 == i3) continue;
                        int u[4];
                        bool ok = true;
                        for (int r = 0; r < 4; ++r) {
                            u[r] = (Finv[r][0] * PTS[pts[i4]].c[0] + Finv[r][1] * PTS[pts[i4]].c[1] +
                                    Finv[r][2] * PTS[pts[i4]].c[2] + Finv[r][3] * PTS[pts[i4]].c[3]) % 7;
                            if (!u[r]) { ok = false; break; }
                        }
                        if (!ok) continue;
                        int T[4][4];
                        for (int r = 0; r < 4; ++r) {
                            int iv = INV7[u[r]];
                            for (int c = 0; c < 4; ++c) T[r][c] = (Finv[r][c] * iv) % 7;
                        }
                        std::array<int, 8> img;
                        for (int k = 0; k < 8; ++k) img[k] = map_pt(T, pts[k]);
                        std::sort(img.begin(), img.end());
                        if (img != ref_sorted) continue;
                        int M[4][4];
                        for (int r = 0; r < 4; ++r)
                            for (int c = 0; c < 4; ++c) {
                                int s = 0;
                                for (int m = 0; m < 4; ++m) s += Tref_inv[r][m] * T[m][c];
                                M[r][c] = s % 7;
                            }
                        AutAct act;
                        bool used[8] = {false};
                        for (int k = 0; k < 8; ++k) {
                            int v[4];
                            for (int r = 0; r < 4; ++r)
                                v[r] = (M[r][0] * PTS[pts[k]].c[0] + M[r][1] * PTS[pts[k]].c[1] +
                                        M[r][2] * PTS[pts[k]].c[2] + M[r][3] * PTS[pts[k]].c[3]) % 7;
                            int pid = PT_ID[v[0]][v[1]][v[2]][v[3]];
                            int j = -1;
                            for (int t = 0; t < 8; ++t) if (!used[t] && pts[t] == pid) { j = t; break; }
                            used[j] = true;
                            act.perm[k] = j;
                            int sc = 1;
                            for (int r = 0; r < 4; ++r)
                                if (PTS[pid].c[r]) { sc = (v[r] * INV7[PTS[pid].c[r]]) % 7; break; }
                            act.sl[k] = MAG_LOG[sc];
                        }
                        auts.push_back(act);
                        if (dup_a >= 0) {
                            AutAct act2 = act;
                            for (int k = 0; k < 8; ++k) {
                                if (act2.perm[k] == dup_a) act2.perm[k] = dup_b;
                                else if (act2.perm[k] == dup_b) act2.perm[k] = dup_a;
                            }
                            auts.push_back(act2);
                        }
                    }
                }

    std::vector<uint8_t> vis(2187, 0);
    std::vector<std::array<int, 8>> reps;
    for (int id = 0; id < 2187; ++id) {
        if (!alive[id] || vis[id]) continue;
        std::array<int, 8> rep;
        for (int k = 0; k < 8; ++k) rep[k] = DIG3[id][k];
        reps.push_back(rep);
        for (const auto& a : auts) {
            int nh[8];
            for (int k = 0; k < 8; ++k) nh[a.perm[k]] = (DIG3[id][k] + a.sl[k]) % 3;
            int s0 = nh[0], nid = 0;
            for (int k = 1; k < 8; ++k) nid = nid * 3 + ((nh[k] - s0 + 3) % 3);
            vis[nid] = 1;
        }
    }
    return reps;
}

static std::array<int, 8> canon_pgl4(const std::array<int, 8>& pts) {
    std::array<int, 8> best;
    best.fill(999);
    int n_gp5 = 0;
    for (int i0 = 0; i0 < 8; ++i0)
        for (int i1 = 0; i1 < 8; ++i1) if (i1 != i0)
            for (int i2 = 0; i2 < 8; ++i2) if (i2 != i0 && i2 != i1)
                for (int i3 = 0; i3 < 8; ++i3) if (i3 != i0 && i3 != i1 && i3 != i2) {
                    int F[4][4], Finv[4][4];
                    for (int r = 0; r < 4; ++r) {
                        F[r][0] = PTS[pts[i0]].c[r]; F[r][1] = PTS[pts[i1]].c[r];
                        F[r][2] = PTS[pts[i2]].c[r]; F[r][3] = PTS[pts[i3]].c[r];
                    }
                    if (!inv4(F, Finv)) continue;
                    for (int i4 = 0; i4 < 8; ++i4) {
                        if (i4 == i0 || i4 == i1 || i4 == i2 || i4 == i3) continue;
                        int u[4];
                        bool ok = true;
                        for (int r = 0; r < 4; ++r) {
                            u[r] = (Finv[r][0] * PTS[pts[i4]].c[0] + Finv[r][1] * PTS[pts[i4]].c[1] +
                                    Finv[r][2] * PTS[pts[i4]].c[2] + Finv[r][3] * PTS[pts[i4]].c[3]) % 7;
                            if (!u[r]) { ok = false; break; }
                        }
                        if (!ok) continue;
                        n_gp5++;
                        int T[4][4];
                        for (int r = 0; r < 4; ++r) {
                            int iv = INV7[u[r]];
                            for (int c = 0; c < 4; ++c) T[r][c] = (Finv[r][c] * iv) % 7;
                        }
                        std::array<int, 8> img;
                        for (int k = 0; k < 8; ++k) img[k] = map_pt(T, pts[k]);
                        std::sort(img.begin(), img.end());
                        if (img < best) best = img;
                    }
                }
    if (n_gp5 == 0) { fprintf(stderr, "FATAL: 0 gp5!\n"); exit(7); }
    return best;
}

static void build_cw0(const std::array<int, 8>& pts, uint8_t CW0[400][8], uint8_t WT0[400]) {
    for (int li = 0; li < 400; ++li) {
        int w = 0;
        for (int col = 0; col < 8; ++col) {
            int v = (PTS[li].c[0] * PTS[pts[col]].c[0] + PTS[li].c[1] * PTS[pts[col]].c[1] +
                     PTS[li].c[2] * PTS[pts[col]].c[2] + PTS[li].c[3] * PTS[pts[col]].c[3]) % 7;
            CW0[li][col] = (uint8_t)v;
            if (v) w++;
        }
        WT0[li] = (uint8_t)w;
    }
}

// Compute stabilizer-reduced ray representatives for p5 in Branch 1 (3-col+1) and Branch 2 (4-arc)!
static std::vector<int> get_reduced_p5_rays(bool is_4arc) {
    // 57 projective points (a, b, c) in PG(2, 7)
    int rays[57][3], nr = 0;
    int ray_id[7][7][7];
    memset(ray_id, -1, sizeof(ray_id));
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c) {
                if (!a && !b && !c) continue;
                int f = a ? a : (b ? b : c);
                if (f == 1) {
                    rays[nr][0] = a; rays[nr][1] = b; rays[nr][2] = c;
                    for (int s = 1; s < 7; ++s) ray_id[(s * a) % 7][(s * b) % 7][(s * c) % 7] = nr;
                    nr++;
                }
            }
    // Build exact stabilizer matrices in GL_3(7) acting on (x0, x1, x2) while fixing x3!
    // Every such G in GL_3(7) extends to block-diag(G, 1) in PGL_4(7), which fixes p4=(0,0,0,1)
    // and maps (a, b, c, 1) -> (G*(a,b,c), 1), inducing the projective action of G on rays (a,b,c)!
    std::vector<std::array<std::array<int, 3>, 3>> stab;
    if (is_4arc) {
        // S_4 stabilizer of {(1,0,0), (0,1,0), (0,0,1), (1,1,1)} in PGL_3(7)!
        int q[4][3] = {{1,0,0}, {0,1,0}, {0,0,1}, {1,1,1}};
        int p[4] = {0, 1, 2, 3};
        do {
            // Map q[0]->e0, q[1]->e1, q[2]->e2, q[3]->(1,1,1)
            // Build M with columns s0*q[p[0]], s1*q[p[1]], s2*q[p[2]] such that their sum = q[p[3]]!
            int A3[3][3];
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) A3[r][c] = q[p[c]][r];
            // Invert A3 mod 7
            int M3[3][6];
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) { M3[r][c] = A3[r][c]; M3[r][c + 3] = (r == c) ? 1 : 0; }
            for (int col = 0; col < 3; ++col) {
                int piv = col;
                while (M3[piv][col] == 0) piv++;
                if (piv != col) for (int c = 0; c < 6; ++c) std::swap(M3[col][c], M3[piv][c]);
                int iv = INV7[M3[col][col]];
                for (int c = 0; c < 6; ++c) M3[col][c] = (M3[col][c] * iv) % 7;
                for (int r = 0; r < 3; ++r) if (r != col && M3[r][col]) {
                    int f = M3[r][col];
                    for (int c = 0; c < 6; ++c) M3[r][c] = (M3[r][c] - f * M3[col][c] + 49) % 7;
                }
            }
            int s[3];
            for (int r = 0; r < 3; ++r)
                s[r] = (M3[r][3] * q[p[3]][0] + M3[r][4] * q[p[3]][1] + M3[r][5] * q[p[3]][2]) % 7;
            std::array<std::array<int, 3>, 3> G;
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) G[r][c] = (A3[r][c] * s[c]) % 7;
            stab.push_back(G);
        } while (std::next_permutation(p, p + 4));
    } else {
        // Stabilizer of {(1,0,0), (0,1,0), (1,1,0)} (S_3 on first 2 coords) x scaling 3rd coord (1..6) = order 36!
        int q[3][2] = {{1,0}, {0,1}, {1,1}};
        int p[3] = {0, 1, 2};
        do {
            // Find 2x2 matrix mapping (1,0)->s0*q[p[0]], (0,1)->s1*q[p[1]], (1,1)->q[p[2]]
            int a = q[p[0]][0], b = q[p[1]][0], c = q[p[0]][1], d = q[p[1]][1];
            int det = (a * d - b * c + 49) % 7;
            int idet = INV7[det];
            int s0 = ((d * q[p[2]][0] - b * q[p[2]][1] + 49) % 7 * idet) % 7;
            int s1 = ((-c * q[p[2]][0] + a * q[p[2]][1] + 49) % 7 * idet) % 7;
            for (int lam = 1; lam < 7; ++lam) {
                std::array<std::array<int, 3>, 3> G = {{{0,0,0},{0,0,0},{0,0,0}}};
                G[0][0] = (a * s0) % 7; G[0][1] = (b * s1) % 7;
                G[1][0] = (c * s0) % 7; G[1][1] = (d * s1) % 7;
                G[2][2] = lam;
                stab.push_back(G);
            }
        } while (std::next_permutation(p, p + 3));
    }
    bool vis[57] = {false};
    std::vector<int> out;
    for (int i = 0; i < 57; ++i) {
        if (vis[i]) continue;
        out.push_back(PT_ID[rays[i][0]][rays[i][1]][rays[i][2]][1]);
        for (const auto& G : stab) {
            int na = (G[0][0] * rays[i][0] + G[0][1] * rays[i][1] + G[0][2] * rays[i][2]) % 7;
            int nb = (G[1][0] * rays[i][0] + G[1][1] * rays[i][1] + G[1][2] * rays[i][2]) % 7;
            int nc = (G[2][0] * rays[i][0] + G[2][1] * rays[i][1] + G[2][2] * rays[i][2]) % 7;
            vis[ray_id[na][nb][nc]] = true;
        }
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    double t_all = omp_get_wtime();
    init_all();
    double BUDGET = atof(argv[1]);
    int mode = (argc >= 3) ? atoi(argv[2]) : 0; // 0 = full campaign, 1 = positive control + BM parity test

    // =========================================================================
    // 1. Enumerate ALL 2,459 PGL_4(7) orbits (Class C: 20, Class B: 1,353, Class A: 1,086)
    // =========================================================================
    double t_enum = omp_get_wtime();
    // Class C: doubled point P + 6-arc lift
    int p2[57][3], np2 = 0;
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c) {
                if (!a && !b && !c) continue;
                int f = a ? a : (b ? b : c);
                if (f == 1) { p2[np2][0] = a; p2[np2][1] = b; p2[np2][2] = c; np2++; }
            }
    auto det3 = [&](int i, int j, int k) {
        return (p2[i][0] * (p2[j][1] * p2[k][2] - p2[j][2] * p2[k][1])
              - p2[i][1] * (p2[j][0] * p2[k][2] - p2[j][2] * p2[k][0])
              + p2[i][2] * (p2[j][0] * p2[k][1] - p2[j][1] * p2[k][0]) + 34300) % 7;
    };
    int id_e0 = -1, id_e1 = -1, id_e2 = -1, id_u = -1;
    for (int i = 0; i < 57; ++i) {
        if (p2[i][0] == 1 && p2[i][1] == 0 && p2[i][2] == 0) id_e0 = i;
        if (p2[i][0] == 0 && p2[i][1] == 1 && p2[i][2] == 0) id_e1 = i;
        if (p2[i][0] == 0 && p2[i][1] == 0 && p2[i][2] == 1) id_e2 = i;
        if (p2[i][0] == 1 && p2[i][1] == 1 && p2[i][2] == 1) id_u = i;
    }
    int base4[4] = {id_e0, id_e1, id_e2, id_u};
    std::vector<int> cand5;
    for (int i = 0; i < 57; ++i) {
        bool ok = true;
        for (int a = 0; a < 4; ++a)
            for (int b = a + 1; b < 4; ++b)
                if (det3(base4[a], base4[b], i) == 0) ok = false;
        if (ok) cand5.push_back(i);
    }
    std::set<std::array<int, 8>> orbsC;
    int pP = PT_ID[1][0][0][0];
    for (size_t i = 0; i < cand5.size(); ++i)
        for (size_t j = i + 1; j < cand5.size(); ++j) {
            int p5 = cand5[i], p6 = cand5[j];
            bool ok = true;
            for (int a = 0; a < 4; ++a) if (det3(base4[a], p5, p6) == 0) ok = false;
            if (!ok) continue;
            int arc6[6] = {id_e0, id_e1, id_e2, id_u, p5, p6};
            for (int z3 = 0; z3 <= 1; ++z3)
                for (int z4 = 0; z4 < 7; ++z4)
                    for (int z5 = 0; z5 < 7; ++z5) {
                        if (z3 == 0 && z4 > 1) continue;
                        if (z3 == 0 && z4 == 0 && z5 != 1) continue;
                        std::array<int, 8> pts = {pP, pP, 0, 0, 0, 0, 0, 0};
                        int zs[6] = {0, 0, 0, z3, z4, z5};
                        for (int k = 0; k < 6; ++k)
                            pts[2 + k] = PT_ID[zs[k]][p2[arc6[k]][0]][p2[arc6[k]][1]][p2[arc6[k]][2]];
                        bool ok_pl = true;
                        for (int pl = 0; pl < 400; ++pl) {
                            int cnt = 0;
                            for (int k = 0; k < 8; ++k)
                                if ((PLANE_BITS[pl][pts[k] >> 6] >> (pts[k] & 63)) & 1ULL) cnt++;
                            if (cnt > 4) { ok_pl = false; break; }
                        }
                        if (ok_pl) orbsC.insert(canon_pgl4(pts));
                    }
        }
    std::vector<std::array<int, 8>> vecC(orbsC.begin(), orbsC.end());

    // Positive control & BM-vs-noBM parity mode (< 0.2s guaranteed)!
    if (mode == 1) {
        int raw0 = 0;
        auto reps0 = get_ef_orbs(vecC[0], raw0);
        uint8_t CW0[400][8], WT0[400];
        build_cw0(vecC[0], CW0, WT0);
        // 1. Exact BM vs no-BM parity at production BUDGET = EX13 across first 10 scalings of vecC[0]!
        long long tot_bm_p = 0, tot_nobm_p = 0, tot_bm_t = 0, tot_nobm_t = 0, tot_bm_s = 0, tot_nobm_s = 0;
        for (size_t si = 0; si < std::min((size_t)10, reps0.size()); ++si) {
            SolveStats s_bm, s_nobm;
            solve_one_scaling(CW0, WT0, reps0[si].data(), BUDGET, true, false, s_bm);
            solve_one_scaling(CW0, WT0, reps0[si].data(), BUDGET, false, false, s_nobm);
            tot_bm_p += s_bm.pairs; tot_nobm_p += s_nobm.pairs;
            tot_bm_t += s_bm.triples; tot_nobm_t += s_nobm.triples;
            tot_bm_s += s_bm.sols; tot_nobm_s += s_nobm.sols;
        }
        printf("EX13_PARITY bm_pairs=%lld nobm_pairs=%lld bm_triples=%lld nobm_triples=%lld bm_sols=%lld nobm_sols=%lld match=%d\n",
               tot_bm_p, tot_nobm_p, tot_bm_t, tot_nobm_t, tot_bm_s, tot_nobm_s,
               (int)(tot_bm_p == tot_nobm_p && tot_bm_t == tot_nobm_t && tot_bm_s == tot_nobm_s));
        if (!(tot_bm_p == tot_nobm_p && tot_bm_t == tot_nobm_t && tot_bm_s == tot_nobm_s)) return 4;

        // 2. Planted-y0,y1 positive control on unmodified S_V5 + BM (tests Level 3 & Level 4 BM vs no-BM with sols >= 1)!
        //    Pick canonical zero-cosets with MINWT >= 2 (guarantees zero wt-4 violations on planted tuple!).
        std::vector<int> zc;
        for (int y = 1; y < 2401; ++y) if (S_V5[y] < 1e-12 && MINWT[y] >= 2) zc.push_back(y);
        int y0_p = -1;
        for (int y : zc) if (IS_CANON[y]) { y0_p = y; break; }
        int y1_p = zc[10];
        // Find smallest budget in {0.10, 0.15, 0.25, 0.40, 0.70, 1.20} with >= 1 solution for pinned (y0_p, y1_p)!
        const double test_b[6] = {0.10, 0.15, 0.25, 0.40, 0.70, 1.20};
        for (int bi = 0; bi < 6; ++bi) {
            SolveStats s_find;
            solve_one_scaling(CW0, WT0, reps0[0].data(), test_b[bi], true, true, s_find, y0_p, y1_p);
            if (s_find.has_witness) {
                double tight_b = s_find.wit.excess + 1e-4;
                SolveStats s_bm, s_nobm;
                solve_one_scaling(CW0, WT0, reps0[0].data(), tight_b, true, false, s_bm, y0_p, y1_p);
                solve_one_scaling(CW0, WT0, reps0[0].data(), tight_b, false, false, s_nobm, y0_p, y1_p);
                printf("PARITY_CHECK si=0 budget=%.12f bm_sols=%lld nobm_sols=%lld match=%d\n",
                       tight_b, s_bm.sols, s_nobm.sols, (int)(s_bm.sols == s_nobm.sols));
                printf("CTRL_WITNESS pts=");
                for (int k = 0; k < 8; ++k) printf("%d%s", vecC[0][k], k < 7 ? "," : "");
                printf(" h=");
                for (int k = 0; k < 8; ++k) printf("%d%s", reps0[0][k], k < 7 ? "," : "");
                printf(" b=%d,%d,%d,%d y=%d,%d,%d,%d excess=%.15e\n",
                       s_bm.wit.b[0], s_bm.wit.b[1], s_bm.wit.b[2], s_bm.wit.b[3],
                       s_bm.wit.y[0], s_bm.wit.y[1], s_bm.wit.y[2], s_bm.wit.y[3], s_bm.wit.excess);
                fflush(stdout);
                return (s_bm.sols == s_nobm.sols && s_bm.sols > 0) ? 0 : 4;
            }
        }
        fprintf(stderr, "FATAL: No positive control witness found up to budget 1.20!\n");
        return 5;
    }

    // Class B & Class A with stabilizer-reduced p5 rays!
    auto enum_4plane = [&](int q0, int q1, int q2, int q3, bool is_4arc,
                           std::set<std::array<int, 8>>& outB,
                           std::set<std::array<int, 8>>& outA) {
        int p4 = PT_ID[0][0][0][1];
        std::vector<int> off_pts;
        for (int p = 0; p < 400; ++p) if (PTS[p].c[3] != 0 && p != p4) off_pts.push_back(p);
        int base5[5] = {q0, q1, q2, q3, p4};
        int pl_cnt5[400] = {0};
        for (int k = 0; k < 5; ++k)
            for (int t = 0; t < 57; ++t) pl_cnt5[PT_PLANES[base5[k]][t]]++;
        auto p5_cands = get_reduced_p5_rays(is_4arc);
        // Flatten (p5, p6) tasks for balanced 8T parallelism!
        struct Task56 { int p5; int p6; std::vector<int> c6; size_t i6; };
        std::vector<std::set<std::array<int, 8>>> locB(p5_cands.size()), locA(p5_cands.size());
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t i5 = 0; i5 < p5_cands.size(); ++i5) {
            int p5 = p5_cands[i5];
            int base6[6] = {q0, q1, q2, q3, p4, p5};
            int pl6[400];
            memcpy(pl6, pl_cnt5, sizeof(pl6));
            for (int t = 0; t < 57; ++t) pl6[PT_PLANES[p5][t]]++;
            uint64_t forb6[7] = {0};
            for (int pl = 0; pl < 400; ++pl) if (pl6[pl] >= 4)
                for (int w = 0; w < 7; ++w) forb6[w] |= PLANE_BITS[pl][w];
            for (int a = 0; a < 6; ++a)
                for (int b = a + 1; b < 6; ++b) {
                    int lcnt = 0;
                    for (int c = 0; c < 6; ++c)
                        if ((LINE_BITS[base6[a]][base6[b]][base6[c] >> 6] >> (base6[c] & 63)) & 1ULL) lcnt++;
                    if (lcnt >= 3)
                        for (int w = 0; w < 7; ++w) forb6[w] |= LINE_BITS[base6[a]][base6[b]][w];
                }
            std::vector<int> c6;
            for (int p : off_pts) {
                if (p == p5) continue;
                if ((forb6[p >> 6] >> (p & 63)) & 1ULL) continue;
                c6.push_back(p);
            }
            for (size_t i6 = 0; i6 < c6.size(); ++i6) {
                int p6 = c6[i6];
                int base7[7] = {q0, q1, q2, q3, p4, p5, p6};
                uint64_t forb7[7];
                memcpy(forb7, forb6, sizeof(forb7));
                for (int t = 0; t < 57; ++t) {
                    int pl = PT_PLANES[p6][t];
                    if (pl6[pl] + 1 >= 4)
                        for (int w = 0; w < 7; ++w) forb7[w] |= PLANE_BITS[pl][w];
                }
                for (int a = 0; a < 6; ++a) {
                    int lcnt = 0;
                    for (int c = 0; c < 7; ++c)
                        if ((LINE_BITS[base7[a]][p6][base7[c] >> 6] >> (base7[c] & 63)) & 1ULL) lcnt++;
                    if (lcnt >= 3)
                        for (int w = 0; w < 7; ++w) forb7[w] |= LINE_BITS[base7[a]][p6][w];
                }
                for (size_t i7 = i6 + 1; i7 < c6.size(); ++i7) {
                    int p7 = c6[i7];
                    if ((forb7[p7 >> 6] >> (p7 & 63)) & 1ULL) continue;
                    std::array<int, 8> pts = {q0, q1, q2, q3, p4, p5, p6, p7};
                    bool has3 = false;
                    for (int a = 0; a < 8 && !has3; ++a)
                        for (int b = a + 1; b < 8 && !has3; ++b)
                            for (int c = b + 1; c < 8 && !has3; ++c)
                                if ((LINE_BITS[pts[a]][pts[b]][pts[c] >> 6] >> (pts[c] & 63)) & 1ULL) has3 = true;
                    auto can = canon_pgl4(pts);
                    if (has3) locB[i5].insert(can);
                    else locA[i5].insert(can);
                }
            }
        }
        for (auto& s : locB) outB.insert(s.begin(), s.end());
        for (auto& s : locA) outA.insert(s.begin(), s.end());
    };

    std::set<std::array<int, 8>> orbsB, orbsA;
    enum_4plane(PT_ID[1][0][0][0], PT_ID[0][1][0][0], PT_ID[1][1][0][0], PT_ID[0][0][1][0], false, orbsB, orbsA);
    enum_4plane(PT_ID[1][0][0][0], PT_ID[0][1][0][0], PT_ID[0][0][1][0], PT_ID[1][1][1][0], true, orbsB, orbsA);
    std::vector<std::array<int, 8>> vecB(orbsB.begin(), orbsB.end());
    std::vector<std::array<int, 8>> vecA(orbsA.begin(), orbsA.end());
    printf("ENUM_DONE C=%zu B=%zu A=%zu total=%zu dt=%.2f\n",
           vecC.size(), vecB.size(), vecA.size(), vecC.size() + vecB.size() + vecA.size(),
           omp_get_wtime() - t_enum);
    fflush(stdout);

    if (vecC.size() != 20 || vecB.size() != 1353 || vecA.size() != 1086) {
        fprintf(stderr, "FATAL: PGL4 count mismatch (%zu, %zu, %zu) != (20, 1353, 1086)!\n",
                vecC.size(), vecB.size(), vecA.size());
        return 6;
    }

    // Print first 3 canonical PGL4 orbits from each class for independent verifier spot-audit
    auto print_samples = [&](const char* cls, const std::vector<std::array<int, 8>>& vec) {
        for (size_t i = 0; i < std::min((size_t)3, vec.size()); ++i) {
            printf("SAMPLE_%s idx=%zu pts=", cls, i);
            for (int k = 0; k < 8; ++k) printf("%d%s", vec[i][k], k < 7 ? "," : "");
            printf("\n");
        }
    };
    print_samples("C", vecC);
    print_samples("B", vecB);
    print_samples("A", vecA);
    fflush(stdout);

    // =========================================================================
    // 2. Run 100% EXHAUSTIVE AVX-512 Bitmask Kill on ALL 3 classes!
    // =========================================================================
    auto run_class = [&](const char* cls_name, const std::vector<std::array<int, 8>>& vec) {
        double tc0 = omp_get_wtime();
        long long raw_ef = 0, mon_orbs = 0, pairs = 0, triples = 0, sols = 0, inst = 0;
        int done_cnt = 0;
        int n_tot = (int)vec.size();

        #pragma omp parallel for schedule(dynamic, 1) reduction(+:raw_ef,mon_orbs,pairs,triples,sols,inst)
        for (int oi = 0; oi < n_tot; ++oi) {
            int raw = 0;
            auto reps = get_ef_orbs(vec[oi], raw);
            uint8_t CW0[400][8], WT0[400];
            build_cw0(vec[oi], CW0, WT0);
            SolveStats st;
            for (size_t si = 0; si < reps.size(); ++si) {
                SolveStats s1;
                solve_one_scaling(CW0, WT0, reps[si].data(), BUDGET, true, false, s1);
                st.pairs += s1.pairs;
                st.triples += s1.triples;
                st.sols += s1.sols;
                st.instant_kills += s1.instant_kills;
                if (s1.sols > 0) {
                    #pragma omp critical
                    {
                        printf("REAL_WITNESS cls=%s oi=%d si=%zu sols=%lld b=%d,%d,%d,%d y=%d,%d,%d,%d ex=%.12f\n",
                               cls_name, oi, si, s1.sols,
                               s1.wit.b[0], s1.wit.b[1], s1.wit.b[2], s1.wit.b[3],
                               s1.wit.y[0], s1.wit.y[1], s1.wit.y[2], s1.wit.y[3], s1.wit.excess);
                        fflush(stdout);
                    }
                }
            }
            raw_ef += raw;
            mon_orbs += (long long)reps.size();
            pairs += st.pairs;
            triples += st.triples;
            sols += st.sols;
            inst += st.instant_kills;

            int dc = 0;
            #pragma omp atomic capture
            dc = ++done_cnt;
            if (dc % 50 == 0 || dc == n_tot) {
                #pragma omp critical
                {
                    printf("PROG_%s %d/%d dt=%.1f elapsed=%.1f\n",
                           cls_name, dc, n_tot, omp_get_wtime() - tc0, omp_get_wtime() - t_all);
                    fflush(stdout);
                }
            }
        }
        double dt = omp_get_wtime() - tc0;
        printf("CLASS_SUMMARY cls=%s pgl4=%d raw_ef=%lld mon_orbs=%lld inst=%lld pairs=%lld triples=%lld sols=%lld dt=%.3f ms_per_code=%.4f\n",
               cls_name, n_tot, raw_ef, mon_orbs, inst, pairs, triples, sols, dt, 1000.0 * dt / (double)mon_orbs);
        fflush(stdout);
    };

    run_class("C", vecC);
    run_class("B", vecB);
    run_class("A", vecA);

    printf("ALL_DONE total_elapsed=%.3f\n", omp_get_wtime() - t_all);
    fflush(stdout);
    return 0;
}
"""


def part0_diagnostic_ef41_and_w9():
    """Verify EF(4, 1) = 8 Mon_{+-1}(4) orbits and w=9 single-line candidate explosion."""
    t0 = time.time()
    # Enumerate all 1D edge-free codes EF(4, 1): vectors g in F_7^4 \ {0} not proportional to any {-1,0,1}^4 vector!
    # Canonical Mon_{+-1}(4) orbit rep of g: sort magnitudes (0 <= m0 <= m1 <= m2 <= m3),
    # and divide by nonzero scalar so first nonzero mag is 1? Wait: scalar multiples of g generate the SAME 1D code <g>!
    # For a 1D code <g>, scaling g by c in {1, 2, 3} permutes magnitudes {1,2,3} cyclically!
    # Check directly: a 1D code <g> is edge-free iff NONE of {g, 2g, 3g} has all entries in {0, +-1},
    # i.e. g has >= 2 distinct nonzero magnitudes in {1, 2, 3}!
    MAG = [0, 1, 2, 3, 3, 2, 1]
    orbs = set()
    for g in product(range(7), repeat=4):
        if not any(g):
            continue
        mags = [MAG[x] for x in g]
        nz_mags = {m for m in mags if m > 0}
        if len(nz_mags) < 2:
            continue  # edge!
        # Canonicalize under Mon_{+-1}(4) (sort magnitudes) AND <g> scalar scaling {1,2,3}
        best = None
        for s in (1, 2, 3):
            ms = tuple(sorted(MAG[(s * x) % 7] for x in g))
            if best is None or ms < best:
                best = ms
        orbs.add(best)
    orbs_sorted = sorted(orbs)
    assert len(orbs_sorted) == 8, f"Expected 8 EF(4,1) orbits, got {len(orbs_sorted)}"
    wt4 = [list(x) for x in orbs_sorted if x[0] > 0]
    wt_le3 = [list(x) for x in orbs_sorted if x[0] == 0]
    assert len(wt4) == 4 and len(wt_le3) == 4

    # Check exact active mass of any [4, 3]_7 dual code H_comp = g^perp:
    # By MacWilliams: sum_{u in g^perp \ {0}} phi_7(u) = 7^3 / Z_1^4 - 1 = 16.307456!
    h_comp_sum = (7.0 ** 3) / (Z1 ** 4) - 1.0

    # Check candidate count on a sample w=9 v_5-containing 2D subcode V_2 = <(1,1,2,2,3,0,0,0,0), (0,0,0,0,0,1,1,2,2)>
    # On F_7^7 (823,543 cosets), exact zero fraction of S_{V_2} = 1 - (1 - 336/2401)*(...) -> compute directly for a sample!
    # For V_2 = <(1,1,2,2,3,0^4), (1,2,0,3,0,1,1,2,2)>, S_{V_2} on 7^7 = 823,543 cosets:
    # For a weight-2 basis vector b = (1, -2, 0, 0) in EF(4,1) g=(2,1,1,1), phi(b)=0.8019*0.4450=0.3569,
    # 2*phi(b) = 0.7138, 2*phi(2b)=0, 2*phi(3b)=0 => ANY coset with S_{V_2}(y) == 0 survives!
    # Count exact zeros of S_{v_5} (336/2401) and note for V_2 = <v_5, w> supported on 9 coords:
    # Each of the 49 vectors in V_2 has at most 1/7 chance of avoiding +-3 on the extra 4 coords;
    # Compute exact zero count of S_{V_2} on sample w = (1, 2, 0, 1, 0, 1, 1, 2, 2) via 49-codeword sum over 7^7!
    v5_9 = np.array([1, 1, 2, 2, 3, 0, 0, 0, 0], dtype=np.int64)
    w_9 = np.array([1, 2, 0, 1, 0, 1, 1, 2, 2], dtype=np.int64)
    # Free coords (excluding pivot 4 of v5 and pivot 8 of w): {0,1,2,3,5,6,7} -> 7^7 = 823,543
    # Vectorize in 49 chunks of 16,807 (~0.3s)
    V2_49 = np.array([((a * v5_9 + b * w_9) % 7) for a in range(7) for b in range(7)], dtype=np.int64)
    tail5 = np.array(list(product(range(7), repeat=5)), dtype=np.int64)  # (16807, 5)
    # Build (49, 16807) partial products on coords (2,3,5,6,7) + pivots (4,8)
    s_zeros = 0
    s_le_thr = 0
    thr_w2 = EX13 / (2.0 * PHI1[1] * PHI1[2])  # = 0.03277 for wt-2 (1, -2)
    for c0 in range(7):
        for c1 in range(7):
            acc = np.zeros(16807, dtype=np.float64)
            for row in V2_49:
                p_fix = PHI1[(c0 + row[0]) % 7] * PHI1[(c1 + row[1]) % 7] * PHI1[row[4]] * PHI1[row[8]]
                if p_fix == 0.0:
                    continue
                acc += p_fix * (PHI1[(tail5[:, 0] + row[2]) % 7] * PHI1[(tail5[:, 1] + row[3]) % 7] *
                                PHI1[(tail5[:, 2] + row[5]) % 7] * PHI1[(tail5[:, 3] + row[6]) % 7] *
                                PHI1[(tail5[:, 4] + row[7]) % 7])
            s_zeros += int(np.sum(acc < 1e-12))
            s_le_thr += int(np.sum(acc <= thr_w2))
    print(f"[PART 0 DIAGNOSTIC] Done in {time.time()-t0:.2f}s: EF(4,1)={len(orbs_sorted)} orbits (4 wt4 + 4 wt<=3), "
          f"H_comp sum_phi={h_comp_sum:.6f}; sample w=9 V_2 has {s_zeros}/823543 exact zeros ({100*s_zeros/823543:.2f}%) "
          f"and {s_le_thr} single-line wt-2 survivors (~{s_le_thr**2/1e9:.1f}B pairs/orbit -> confirms PG(3,7) pivot!)", flush=True)
    return {
        "ef41_num_orbits": len(orbs_sorted),
        "ef41_wt4_orbits": wt4,
        "ef41_wt_le3_orbits": wt_le3,
        "h_comp_exact_sum_phi": round(h_comp_sum, 8),
        "sample_w9_v2_total_cosets": 823543,
        "sample_w9_v2_exact_zeros": s_zeros,
        "sample_w9_v2_wt2_single_line_survivors": s_le_thr,
        "elapsed_s": round(time.time() - t0, 3),
    }


def verify_witness_python(pts_ids, h_exps, b_ids, y_ids, cpp_ex):
    """Independently reconstruct full 5x13 matrix H and verify exact 16,806-codeword sum in Python."""
    pts400 = [v for v in product(range(7), repeat=4) if any(v) and next(x for x in v if x != 0) == 1]
    Y4 = list(product(range(7), repeat=4))
    H0 = np.array([[pts400[pid][r] for pid in pts_ids] for r in range(4)], dtype=np.int64)
    scales = np.array([pow(2, e, 7) for e in h_exps], dtype=np.int64)
    H_out = (H0 * scales[None, :]) % 7
    B4 = np.array([pts400[bid] for bid in b_ids], dtype=np.int64)
    # Invert B4 mod 7
    M = np.hstack([B4.copy() % 7, np.eye(4, dtype=np.int64)])
    for col in range(4):
        p = next(r for r in range(col, 4) if M[r, col] != 0)
        M[[col, p]] = M[[p, col]]
        M[col] = (M[col] * INV7[int(M[col, col])]) % 7
        for r in range(4):
            if r != col and M[r, col] != 0:
                M[r] = (M[r] - int(M[r, col]) * M[col]) % 7
    B4_inv = M[:, 4:]
    L_basis = np.array([Y4[yid] for yid in y_ids], dtype=np.int64)
    L_std = (B4_inv @ L_basis) % 7
    L5 = np.hstack([L_std, np.zeros((4, 1), dtype=np.int64)])
    v5 = np.array([1, 1, 2, 2, 3], dtype=np.int64)
    H_full = np.vstack([
        np.hstack([v5[None, :], np.zeros((1, 8), dtype=np.int64)]),
        np.hstack([L5, H_out]),
    ]) % 7
    all_u = np.array(list(product(range(7), repeat=5)), dtype=np.int64)[1:]
    all_cw = (all_u @ H_full) % 7
    py_ex = float(np.sum(np.prod(PHI1[all_cw], axis=1)))
    wts = np.count_nonzero(all_cw, axis=1)
    min_wt = int(np.min(wts))
    # Verify every wt-5 codeword coming from wt(h)==4 has magnitude multiset (1, 1, 2, 2, 3)!
    MAG = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int64)
    wt5_cws = all_cw[wts == 5]
    bad_wt5_from_wt4 = 0
    for cw in wt5_cws:
        if int(np.count_nonzero(cw[5:])) == 4:
            ms = tuple(sorted(int(MAG[x]) for x in cw if x != 0))
            if ms != (1, 1, 2, 2, 3):
                bad_wt5_from_wt4 += 1
    assert min_wt >= 5, f"Positive control min_wt={min_wt} < 5!"
    assert bad_wt5_from_wt4 == 0, f"Positive control found {bad_wt5_from_wt4} forbidden wt4+1 codewords!"
    assert abs(py_ex - cpp_ex) < 1e-10, f"Positive control mismatch: py={py_ex} vs cpp={cpp_ex}"
    return {
        "pts_ids": pts_ids,
        "h_exps": h_exps,
        "b_ids": b_ids,
        "y_ids": y_ids,
        "cpp_excess": cpp_ex,
        "python_full_16806_excess": py_ex,
        "abs_diff": abs(py_ex - cpp_ex),
        "min_wt_verified": min_wt,
        "wt5_codewords_count": int(len(wt5_cws)),
        "forbidden_wt4_plus_1_count": bad_wt5_from_wt4,
    }


def main():
    t_all = time.time()
    print(f"=== Cycle 9 Strike 9A: Unconditional d_1(V) >= 6 Proof on [13, 8]_7 ===", flush=True)
    print(f"Constants: TH7={TH7:.10f}, BUDG13={BUDG13:.10f}, EX13={EX13:.12f}", flush=True)

    p0 = part0_diagnostic_ef41_and_w9()

    cpp_path = os.path.join(SCRATCH_DIR, "c9_dual_v5_d1_ge_6.cpp")
    bin_path = os.path.join(SCRATCH_DIR, "c9_dual_v5_d1_ge_6")
    env8 = dict(os.environ, OMP_NUM_THREADS="8")

    class_summaries = {}
    samples = {"C": [], "B": [], "A": []}
    real_witnesses = []
    enum_info = {}
    ctrl_info = {}
    parity_info = {}
    ex13_parity_info = {}

    try:
        with open(cpp_path, "w") as f:
            f.write(CPP_ENGINE)
        subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-Wall", cpp_path, "-o", bin_path], check=True)

        # Part 1: Positive Control & BM vs no-BM Exact Parity Check!
        out_ctrl = subprocess.check_output([bin_path, f"{EX13:.12f}", "1"], text=True, env=env8)
        for ln in out_ctrl.splitlines():
            if ln.startswith("EX13_PARITY"):
                kv = {x.split("=")[0]: x.split("=")[1] for x in ln.split()[1:]}
                ex13_parity_info = {
                    "bm_pairs": int(kv["bm_pairs"]),
                    "nobm_pairs": int(kv["nobm_pairs"]),
                    "bm_triples": int(kv["bm_triples"]),
                    "nobm_triples": int(kv["nobm_triples"]),
                    "bm_sols": int(kv["bm_sols"]),
                    "nobm_sols": int(kv["nobm_sols"]),
                    "exact_match": bool(int(kv["match"]) == 1),
                }
                assert ex13_parity_info["exact_match"]
            elif ln.startswith("PARITY_CHECK"):
                kv = {x.split("=")[0]: x.split("=")[1] for x in ln.split()[1:]}
                parity_info = {
                    "scaling_idx": int(kv["si"]),
                    "budget": float(kv["budget"]),
                    "bm_sols": int(kv["bm_sols"]),
                    "nobm_sols": int(kv["nobm_sols"]),
                    "exact_match": bool(int(kv["match"]) == 1),
                }
                assert parity_info["exact_match"] and parity_info["bm_sols"] > 0
            elif ln.startswith("CTRL_WITNESS"):
                kv = {x.split("=")[0]: x.split("=")[1] for x in ln.split()[1:]}
                ctrl_info = verify_witness_python(
                    [int(x) for x in kv["pts"].split(",")],
                    [int(x) for x in kv["h"].split(",")],
                    [int(x) for x in kv["b"].split(",")],
                    [int(x) for x in kv["y"].split(",")],
                    float(kv["excess"]),
                )
        assert parity_info and ctrl_info, f"Positive control parse failed:\n{out_ctrl}"
        print(f"[PART 1 CTRL] PASS! EX13 10-scaling parity: pairs={ex13_parity_info['bm_pairs']}, triples={ex13_parity_info['bm_triples']}, sols=0; "
              f"witness parity: {parity_info['bm_sols']} == {parity_info['nobm_sols']} sols at budget={parity_info['budget']:.6f}; "
              f"full 16,806-cw witness: cpp={ctrl_info['cpp_excess']:.12f}, py={ctrl_info['python_full_16806_excess']:.12f} "
              f"(diff={ctrl_info['abs_diff']:.2e}, min_wt={ctrl_info['min_wt_verified']}, bad_wt4p1={ctrl_info['forbidden_wt4_plus_1_count']})", flush=True)

        # Part 2: 100% EXHAUSTIVE 8T AVX-512 Bitmask Kill across ALL 2,459 PGL_4(7) = 1,120,510 Mon_{+-1}(8) orbits!
        print(f"[PART 2] Launching 100% EXHAUSTIVE 8T campaign across ALL 2,459 PGL_4(7) (1,120,510 EF(8,4)) orbits at EX13={EX13:.12f}...", flush=True)
        with subprocess.Popen(
            [bin_path, f"{EX13:.12f}", "0"],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1, env=env8
        ) as proc:
            for raw_ln in proc.stdout:
                ln = raw_ln.strip()
                if ln.startswith("ENUM_DONE"):
                    kv = {x.split("=")[0]: x.split("=")[1] for x in ln.split()[1:]}
                    enum_info = {
                        "class_C_pgl4": int(kv["C"]),
                        "class_B_pgl4": int(kv["B"]),
                        "class_A_pgl4": int(kv["A"]),
                        "total_pgl4": int(kv["total"]),
                        "enum_dt_s": float(kv["dt"]),
                    }
                    print("[ENUM] " + ln, flush=True)
                elif ln.startswith("SAMPLE_"):
                    cls = ln.split()[0].split("_")[1]
                    kv = {x.split("=")[0]: x.split("=")[1] for x in ln.split()[1:]}
                    samples[cls].append([int(x) for x in kv["pts"].split(",")])
                elif ln.startswith("PROG_"):
                    print("  " + ln, flush=True)
                elif ln.startswith("REAL_WITNESS"):
                    real_witnesses.append(ln)
                    print("!!! " + ln, flush=True)
                elif ln.startswith("CLASS_SUMMARY"):
                    kv = {x.split("=")[0]: x.split("=")[1] for x in ln.split()[1:]}
                    cls = kv["cls"]
                    class_summaries[cls] = {
                        "pgl4_orbits": int(kv["pgl4"]),
                        "raw_ef84_scalings": int(kv["raw_ef"]),
                        "mon_ef84_orbits": int(kv["mon_orbs"]),
                        "instant_kills": int(kv["inst"]),
                        "pairs": int(kv["pairs"]),
                        "triples": int(kv["triples"]),
                        "sols": int(kv["sols"]),
                        "dt_s": float(kv["dt"]),
                        "ms_per_code": float(kv["ms_per_code"]),
                    }
                    print("[SUMMARY] " + ln, flush=True)
                elif ln.startswith("ALL_DONE"):
                    print("[CAMPAIGN] " + ln, flush=True)
            ret = proc.wait()
            assert ret == 0, f"C++ campaign exited with code {ret}"
    finally:
        for p in (cpp_path, bin_path, os.path.join(SCRATCH_DIR, "c9_dual_bench_bm.py")):
            if os.path.exists(p):
                os.remove(p)

    # Assert exact counts match our independent full-57-ray census!
    assert class_summaries["C"]["pgl4_orbits"] == 20 and class_summaries["C"]["mon_ef84_orbits"] == 2775
    assert class_summaries["B"]["pgl4_orbits"] == 1353 and class_summaries["B"]["mon_ef84_orbits"] == 640894
    assert class_summaries["A"]["pgl4_orbits"] == 1086 and class_summaries["A"]["mon_ef84_orbits"] == 476841

    tot_pgl4 = sum(v["pgl4_orbits"] for v in class_summaries.values())
    tot_raw = sum(v["raw_ef84_scalings"] for v in class_summaries.values())
    tot_mon = sum(v["mon_ef84_orbits"] for v in class_summaries.values())
    tot_pairs = sum(v["pairs"] for v in class_summaries.values())
    tot_triples = sum(v["triples"] for v in class_summaries.values())
    tot_sols = sum(v["sols"] for v in class_summaries.values())
    assert tot_pgl4 == 2459 and tot_raw == 1264316 and tot_mon == 1120510

    out = {
        "meta": {
            "script": "probe_c9_a_13_8_v5_d1_ge_6.py",
            "cycle": 9,
            "strike": "9A",
            "theorem": "Theorem C9-A1",
            "status": "PROVED_UNCONDITIONALLY_d1_ge_6" if tot_sols == 0 else "SOLUTION_FOUND",
            "total_elapsed_s": round(time.time() - t_all, 3),
        },
        "constants": {
            "TH7": TH7,
            "BUDG13": BUDG13,
            "EX13": EX13,
            "PHI1": PHI1.tolist(),
        },
        "part0_w9_ef41_diagnostic": p0,
        "part1_positive_control": {
            "ex13_10scaling_bm_vs_nobm_parity": ex13_parity_info,
            "witness_bm_vs_nobm_parity": parity_info,
            "witness_check": ctrl_info,
        },
        "part2_exhaustive_d1_h_out_eq_4_kill": {
            "enumeration": enum_info,
            "classes": class_summaries,
            "grand_totals": {
                "pgl4_orbits": tot_pgl4,
                "raw_ef84_scalings": tot_raw,
                "mon_ef84_orbits": tot_mon,
                "pairs": tot_pairs,
                "triples": tot_triples,
                "sols": tot_sols,
            },
            "sample_canonical_pgl4_orbits": samples,
            "real_witnesses": real_witnesses,
        },
    }
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[STRIKE 9A COMPLETE] status={out['meta']['status']} | pgl4={tot_pgl4} mon_orbs={tot_mon} "
          f"pairs={tot_pairs} triples={tot_triples} SOLS={tot_sols} | saved {OUT_PATH} in {time.time()-t_all:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
