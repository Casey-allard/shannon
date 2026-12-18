#!/usr/bin/env python3
r"""
Cycle 8 Strike A-1: Unconditional Proof of d_2(V) >= 9 & d_3(V) >= 10 on [13, 8]_7
(Theorem C8-A1.1) + Exhaustive Kill of v_5 MDS [8, 4, 5]_7 Branch (Theorem C8-A1.2).

Complete Zero-Gap Proof Chain:
  PART 1 (Theorem C8-A1.1 — Unconditional d_2(V) >= 9 and d_3(V) >= 10 on [13, 8]_7):
    By Cycle 7 Thm C7-A2.1, every [13, 8]_7 edge-free linear code W = V^perp <= F_7^{13}
    satisfies d_1(V) >= 5 (sole w=5 type (1,1,2,2,3)), d_2(V) >= 8, d_3(V) >= 9.
    To decide d_2(V) = 8:
      (a) Enumerate ALL C(29, 6) = 475,020 canonical w=8 2D subcodes V_2 <= F_7^8.
          Filter by Thm C6-A3.1 (d_1 >= 5, sole w=5 scalar multiple of (1,1,2,2,3) <=> c1*c2*c3==4)
          and sum_{v != 0 in V_2} phi_7(v) <= EX13 = 0.023392763322 -> 89,936 valid tuples
          -> EXACTLY 1,148 Mon_{+-1}(8) orbits (466 AF, 682 non-AF; 370 containing v_5).
      (b) Screen ALL 1,148 orbits via exact 6D-FFT cutting-plane Lovasz theta on C_7^8[V_2^perp]:
          - 635 / 1,148 orbits KILLED unconditionally (safe_ub < TH7^8 / BUDG13 = 14342.346795);
            all 635 exact dual edge-weight certificates are saved for independent 6D-FFT verification!
          - 513 / 1,148 orbits survive Lovasz theta (354 AF, 159 non-AF; 196 containing v_5).
      (c) Enumerate ALL 83 Mon_{+-1}(5) orbits of EF(5, 2) complementary codes H_out (3x5, rank 3
          forced unconditionally by d_3(V) >= 9 from Thm C7-A2.1!).
      (d) Run 100% EXHAUSTIVE 8T OpenMP C++ linker search across ALL 513 surviving w=8 orbits
          x ALL 83 EF(5, 2) orbits (42,579 orbit pairs!) with exact S_{V_2}(y), exact d_1 >= 5 +
          w=5 (1,1,2,2,3) constraints, exact -y symmetry, float32 (+1e-4 safe margin) pre-filter +
          exact float64 (+1e-9 safe margin) final verification, PLUS an explicit positive control
          finding a relaxed-budget witness independently verified in Python to < 1e-12!
      (e) Corollary: d_2(V) >= 9 => every 3D subspace of F_7^5 has <= 4 cols of H =>
          every 2D plane of F_7^5 has <= 3 cols of H => d_3(V) >= 10 unconditionally!

  PART 2 (Theorem C8-A1.2 — 100% Exhaustive Kill of v_5 MDS [8, 4, 5]_7 Branch):
    For v_5 = (1, 1, 2, 2, 3), d_1(H_out) in {3, 4, 5} (with d_1(H_out) = 3 killed by Thm C8-A1.1!).
    For d_1(H_out) = 5 (MDS [8, 4, 5]_7):
      (a) Exhaustively find ALL 8-arcs in PG(3, 7) containing the standard 5-frame -> 20 arcs,
          verifying Segre's theorem directly: all 20 lie in the unique PGL_4(7)-orbit of the
          twisted cubic C_tc!
      (b) Test all 3^7 = 2,187 column scalings of C_tc for EF(8, 4) -> 728 EF(8, 4) MDS codes
          -> EXACTLY 6 Mon_{+-1}(8) orbits modulo PGL_2(7) (sizes 28+56+28+112+168+336 = 728).
      (c) Exhaustively test ALL 2,401^4 linking matrices L: F_7^4 -> F_7^4 across all 6 orbits
          (modulo |Aut(v_5)| = 8) at budget EX13 (+1e-9), PLUS explicit positive control!

Hardware / Hygiene:
  - CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8 CPU threads
  - TMPDIR=/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch
  - All temporary files & compiled binaries deleted unconditionally in finally:
  - Writes complete certified JSON to dual/c8_a1_13_8_d2_ge_9_out.json.
"""

from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement, product
import json
import math
import os
import subprocess
import time
import numpy as np
from scipy.optimize import linprog

SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
OUT_PATH = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c8_a1_13_8_d2_ge_9_out.json"

C_COS = [math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
A1 = -1.0 / (2.0 * C_COS[3])
Z1 = 1.0 + 2.0 * A1
TH7 = 7.0 / Z1
PHI1 = np.array([(1.0 + 2.0 * A1 * C_COS[k]) / Z1 for k in range(7)], dtype=np.float64)
PHI1[3] = 0.0
PHI1[4] = 0.0
BUDG13 = (7.0 ** 5) / (Z1 ** 13)
EX13 = BUDG13 - 1.0
TH8_THRESH = (TH7 ** 8) / BUDG13
INV7 = [0, 1, 4, 5, 2, 3, 6]
COS7 = np.cos(2.0 * np.pi * np.arange(7) / 7.0)

PTS24 = [(x, y) for x in range(7) for y in range(7) if (x, y) != (0, 0) and (x, y) < ((-x) % 7, (-y) % 7)]
PT24_ID = {}
for _i, (_x, _y) in enumerate(PTS24):
    PT24_ID[(_x, _y)] = _i
    PT24_ID[((-_x) % 7, (-_y) % 7)] = _i

PTS25 = [(0, 0)] + PTS24
PT25_ID = {(0, 0): 0}
for _i, (_x, _y) in enumerate(PTS24, 1):
    PT25_ID[(_x, _y)] = _i
    PT25_ID[((-_x) % 7, (-_y) % 7)] = _i

_tern_pairs = []
for _v in product((0, 1, 6), repeat=8):
    if any(_v):
        _nv = tuple((-_x) % 7 for _x in _v)
        if _v < _nv:
            _tern_pairs.append(_v)
TERN_PAIRS = np.array(_tern_pairs, dtype=np.int64)
F1_VALS = np.array([1.0, A1, 0.0, 0.0, 0.0, 0.0, A1], dtype=np.float64)
TERN_W = np.prod(F1_VALS[TERN_PAIRS], axis=1)


def rref_2x8(G):
    A = G.copy() % 7
    pivs = []
    r = 0
    for col in range(8):
        if r == 2:
            break
        p = next((i for i in range(r, 2) if A[i, col] != 0), None)
        if p is None:
            continue
        A[[r, p]] = A[[p, r]]
        A[r] = (A[r] * INV7[int(A[r, col])]) % 7
        for i in range(2):
            if i != r and A[i, col] != 0:
                A[i] = (A[i] - int(A[i, col]) * A[r]) % 7
        pivs.append(col)
        r += 1
    free = [col for col in range(8) if col not in pivs]
    return A, pivs, free


def idx_to_vec6(idx_arr):
    res = np.empty((len(idx_arr), 6), dtype=np.int64)
    tmp = idx_arr.copy()
    for k in range(5, -1, -1):
        res[:, k] = tmp % 7
        tmp //= 7
    return res


def solve_one_lovasz_w8(args):
    oi, orb = args
    canon = orb["canon"]
    G = np.array([[PTS24[p][0] for p in canon], [PTS24[p][1] for p in canon]], dtype=np.int64)
    _, _, free = rref_2x8(G)
    syn = (TERN_PAIRS @ G.T) % 7
    mask = (syn[:, 0] == 0) & (syn[:, 1] == 0)
    E_coords = TERN_PAIRS[mask][:, free]
    E_neg = (-E_coords) % 7
    m = len(E_coords)
    g0_w = TERN_W[mask]

    arr = np.zeros((7,) * 6, dtype=np.float64)
    arr[(0,) * 6] = 1.0
    if m > 0:
        arr[tuple(E_coords.T)] = g0_w
        arr[tuple(E_neg.T)] = g0_w
    ghat0 = np.fft.fftn(arr).real
    min0 = float(ghat0.min())
    delta0 = max(0.0, -min0)
    ub0 = (7**6) * (1.0 + delta0) / (float(ghat0[(0,) * 6]) + delta0)
    if ub0 < TH8_THRESH - 1e-6:
        return {
            "oi": oi, "m": m, "killed": True, "method": "prod_lovasz",
            "safe_ub": float(ub0), "lp_lb": float(ub0), "min_ghat": min0,
            "iters": 0, "free": free,
            "w": [round(float(x), 10) for x in g0_w],
        }

    flat0 = ghat0.ravel()
    seed_idx = np.argpartition(flat0, min(60, len(flat0) - 1))[:60]
    z_idx = np.nonzero(flat0 < 1e-6)[0]
    chi_set = set(int(x) for x in seed_idx) | set(int(x) for x in z_idx[:300])
    chi_set.discard(0)
    chi_list = sorted(chi_set)

    c_obj = -2.0 * np.ones(m, dtype=np.float64)
    bounds = [(-50.0, 50.0)] * m
    best_ub = ub0
    best_w = g0_w.copy()
    best_min = min0
    w = g0_w
    it = 0
    for it in range(1, 40):
        chis = idx_to_vec6(np.array(chi_list, dtype=np.int64))
        dots = (chis @ E_coords.T) % 7
        A_ub = -2.0 * COS7[dots]
        b_ub = np.ones(len(chi_list), dtype=np.float64)
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            break
        w = res.x
        ghat0_val = 1.0 + 2.0 * float(np.sum(w))
        arr.fill(0.0)
        arr[(0,) * 6] = 1.0
        if m > 0:
            arr[tuple(E_coords.T)] = w
            arr[tuple(E_neg.T)] = w
        ghat = np.fft.fftn(arr).real
        min_v = float(ghat.min())
        delta = max(0.0, -min_v)
        safe_ub = (7**6) * (1.0 + delta) / (ghat0_val + delta)
        if safe_ub < best_ub:
            best_ub = safe_ub
            best_w = w.copy()
            best_min = min_v
        lp_lb = (7**6) / ghat0_val
        if best_ub < TH8_THRESH - 1e-6:
            return {
                "oi": oi, "m": m, "killed": True, "method": "lovasz_cp",
                "safe_ub": float(best_ub), "lp_lb": float(lp_lb), "min_ghat": float(best_min),
                "iters": it, "free": free,
                "w": [round(float(x), 10) for x in best_w],
            }
        if min_v >= -1e-7:
            return {
                "oi": oi, "m": m, "killed": False, "method": "lovasz_surv_exact",
                "safe_ub": float(best_ub), "lp_lb": float(lp_lb), "min_ghat": float(best_min),
                "iters": it, "free": free, "w": None,
            }
        flat = ghat.ravel()
        bad = np.nonzero(flat < -1e-7)[0]
        if len(bad) == 0:
            return {
                "oi": oi, "m": m, "killed": False, "method": "lovasz_surv_exact",
                "safe_ub": float(best_ub), "lp_lb": float(lp_lb), "min_ghat": float(best_min),
                "iters": it, "free": free, "w": None,
            }
        add_ids = bad[np.argpartition(flat[bad], 40)[:40]] if len(bad) > 40 else bad
        added = 0
        for aid in add_ids:
            ia = int(aid)
            if ia not in chi_set:
                chi_set.add(ia)
                chi_list.append(ia)
                added += 1
        if added == 0:
            break
    ghat0_val = 1.0 + 2.0 * float(np.sum(w))
    return {
        "oi": oi, "m": m, "killed": best_ub < TH8_THRESH - 1e-6, "method": "lovasz_maxit",
        "safe_ub": float(best_ub), "lp_lb": float((7**6) / ghat0_val), "min_ghat": float(best_min),
        "iters": it, "free": free,
        "w": [round(float(x), 10) for x in best_w] if best_ub < TH8_THRESH - 1e-6 else None,
    }


def enumerate_1148_w8_orbits():
    t0 = time.time()
    gl2_perm = []
    for a in range(7):
        for b in range(7):
            for c0 in range(7):
                for d in range(7):
                    if (a * d - b * c0) % 7 != 0:
                        mat = (a, b, c0, d)
                        nmat = ((-a) % 7, (-b) % 7, (-c0) % 7, (-d) % 7)
                        if mat < nmat:
                            gl2_perm.append(tuple(PT24_ID[((a * x + b * y) % 7, (c0 * x + d * y) % 7)] for (x, y) in PTS24))
    assert len(gl2_perm) == 1008

    cw_val = np.zeros((24, 24), dtype=np.int8)
    cw_phi = np.zeros((24, 24), dtype=np.float64)
    for ci, (a, b) in enumerate(PTS24):
        for pi, (x, y) in enumerate(PTS24):
            r = (a * x + b * y) % 7
            m = min(r, 7 - r)
            cw_val[ci, pi] = m
            cw_phi[ci, pi] = PHI1[m]

    all_combs = np.array(list(combinations_with_replacement(range(24), 6)), dtype=np.int8)
    N = len(all_combs)
    assert N == 475020
    cols8 = np.empty((N, 8), dtype=np.int8)
    cols8[:, 0] = PT24_ID[(1, 0)]
    cols8[:, 1] = PT24_ID[(0, 1)]
    cols8[:, 2:] = all_combs

    valid = np.ones(N, dtype=bool)
    sum_phi = np.zeros(N, dtype=np.float64)
    has_v5 = np.zeros(N, dtype=bool)
    has_af = np.ones(N, dtype=bool)

    for ci in range(24):
        vals = cw_val[ci][cols8]
        wt = np.count_nonzero(vals, axis=1)
        bad_wt = wt < 5
        eq5 = (wt == 5)
        if np.any(eq5):
            v5_sub = vals[eq5]
            c1 = np.sum(v5_sub == 1, axis=1)
            c2 = np.sum(v5_sub == 2, axis=1)
            c3 = np.sum(v5_sub == 3, axis=1)
            ok5 = (c1 * c2 * c3 == 4)
            bad5 = np.zeros(N, dtype=bool)
            bad5[eq5] = ~ok5
            bad_wt |= bad5
            has_v5[eq5] |= ok5
        valid &= ~bad_wt
        p_cw = np.prod(cw_phi[ci][cols8], axis=1)
        sum_phi += 2.0 * p_cw
        has_af &= (p_cw == 0.0)

    valid &= (sum_phi <= EX13 + 1e-11)
    surv_idx = np.nonzero(valid)[0]

    orbits = {}
    for idx in surv_idx:
        tup = tuple(int(x) for x in cols8[idx])
        canon = min(tuple(sorted(p[x] for x in tup)) for p in gl2_perm)
        if canon not in orbits:
            orbits[canon] = {
                "canon": list(canon),
                "is_af": bool(has_af[idx]),
                "has_v5": bool(has_v5[idx]),
                "sum_phi": float(sum_phi[idx]),
            }
    orb_list = [orbits[k] for k in sorted(orbits.keys())]
    assert len(orb_list) == 1148
    print(f"[PART 1a] Enumerated {N} -> {len(surv_idx)} valid -> {len(orb_list)} Mon_+-1(8) orbits in {time.time()-t0:.2f}s", flush=True)
    return N, int(len(surv_idx)), orb_list


def build_83_ef52():
    gl2_25 = []
    for a in range(7):
        for b in range(7):
            for c0 in range(7):
                for d in range(7):
                    if (a * d - b * c0) % 7 != 0:
                        mat = (a, b, c0, d)
                        nmat = ((-a) % 7, (-b) % 7, (-c0) % 7, (-d) % 7)
                        if mat < nmat:
                            gl2_25.append(tuple(PT25_ID[((a * x + b * y) % 7, (c0 * x + d * y) % 7)] for (x, y) in PTS25))
    combs3 = np.array(list(combinations_with_replacement(range(25), 3)), dtype=np.int8)
    cols5 = np.empty((len(combs3), 5), dtype=np.int8)
    cols5[:, 0] = PT25_ID[(1, 0)]
    cols5[:, 1] = PT25_ID[(0, 1)]
    cols5[:, 2:] = combs3
    is_tern = np.zeros((24, 25), dtype=bool)
    for ci, (u, v) in enumerate(PTS25[1:]):
        for pi, (x, y) in enumerate(PTS25):
            if (u * x + v * y) % 7 in (0, 1, 6):
                is_tern[ci, pi] = True
    ef_ok = np.ones(len(cols5), dtype=bool)
    for ci in range(24):
        ef_ok &= ~np.all(is_tern[ci][cols5], axis=1)
    orbits = set()
    for idx in np.nonzero(ef_ok)[0]:
        tup = tuple(int(x) for x in cols5[idx])
        orbits.add(min(tuple(sorted(p[x] for x in tup)) for p in gl2_25))
    ef52_canons = sorted(orbits)
    assert len(ef52_canons) == 83
    H_list = []
    for canon in ef52_canons:
        G = np.array([[PTS25[p][0] for p in canon], [PTS25[p][1] for p in canon]], dtype=np.int64)
        A = G.copy() % 7
        pivs = []
        r = 0
        for col in range(5):
            if r == 2:
                break
            p = next((i for i in range(r, 2) if A[i, col] != 0), None)
            if p is None:
                continue
            A[[r, p]] = A[[p, r]]
            A[r] = (A[r] * INV7[int(A[r, col])]) % 7
            for i in range(2):
                if i != r and A[i, col] != 0:
                    A[i] = (A[i] - int(A[i, col]) * A[r]) % 7
            pivs.append(col)
            r += 1
        free = [col for col in range(5) if col not in pivs]
        H = np.zeros((3, 5), dtype=np.int64)
        for k, fc in enumerate(free):
            H[k, fc] = 1
            for ri, pc in enumerate(pivs):
                H[k, pc] = (-A[ri, fc]) % 7
        assert np.all((G @ H.T) % 7 == 0)
        H_list.append(H)
    return ef52_canons, H_list


CPP_W8_KILLER = r"""
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
#include <omp.h>

static constexpr int N6 = 117649;
static int ADD7[7][7], MUL7[7][7];
static const int INV7[7] = {0, 1, 4, 5, 2, 3, 6};
static uint16_t ADD3[343][343], MUL3[7][343];
static int DIG3[343][3];
static double PHI7[7];
static float S_V2_F[N6];
static double S_V2[N6];
static uint8_t MINWT[N6];
static uint8_t BAD_W4[N6];
static uint8_t HALF_SYM[N6];

static void die_read() { fprintf(stderr, "Read error\n"); exit(2); }

void init_math() {
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) {
            ADD7[i][j] = (i + j) % 7;
            MUL7[i][j] = (i * j) % 7;
        }
    for (int id = 0; id < 343; ++id) {
        DIG3[id][2] = id % 7;
        DIG3[id][1] = (id / 7) % 7;
        DIG3[id][0] = id / 49;
    }
    for (int s = 0; s < 7; ++s)
        for (int id = 0; id < 343; ++id)
            MUL3[s][id] = (uint16_t)(((MUL7[s][DIG3[id][0]] * 7 + MUL7[s][DIG3[id][1]]) * 7) + MUL7[s][DIG3[id][2]]);
    for (int i = 0; i < 343; ++i)
        for (int j = 0; j < 343; ++j)
            ADD3[i][j] = (uint16_t)(((ADD7[DIG3[i][0]][DIG3[j][0]] * 7 + ADD7[DIG3[i][1]][DIG3[j][1]]) * 7) + ADD7[DIG3[i][2]][DIG3[j][2]]);
    for (int id = 0; id < N6; ++id) {
        int nid = MUL3[6][id / 343] * 343 + MUL3[6][id % 343];
        HALF_SYM[id] = (id <= nid) ? 1 : 0;
    }
}

void compute_v2_tables(const int G[2][8], const int free_cols[6], double& sum_phi_v2) {
    int V2_cw[49][8];
    int idx = 0;
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b) {
            for (int col = 0; col < 8; ++col)
                V2_cw[idx][col] = (a * G[0][col] + b * G[1][col]) % 7;
            idx++;
        }
    const int MAG[7] = {0, 1, 2, 3, 3, 2, 1};
    #pragma omp parallel for schedule(static)
    for (int id = 0; id < N6; ++id) {
        int hi = id / 343, lo = id % 343;
        int rep[8] = {0,0,0,0,0,0,0,0};
        rep[free_cols[0]] = DIG3[hi][0]; rep[free_cols[1]] = DIG3[hi][1]; rep[free_cols[2]] = DIG3[hi][2];
        rep[free_cols[3]] = DIG3[lo][0]; rep[free_cols[4]] = DIG3[lo][1]; rep[free_cols[5]] = DIG3[lo][2];
        double s = 0.0;
        int mw = 8;
        uint8_t bad4 = 0;
        for (int j = 0; j < 49; ++j) {
            double p = 1.0;
            int w = 0, c1 = 0, c2 = 0, c3 = 0;
            for (int col = 0; col < 8; ++col) {
                int val = ADD7[rep[col]][V2_cw[j][col]];
                if (val != 0) {
                    w++;
                    int m = MAG[val];
                    if (m == 1) c1++; else if (m == 2) c2++; else c3++;
                }
                p *= PHI7[val];
            }
            s += p;
            if (w < mw) mw = w;
            if (w == 4) {
                if ((c1 + 1) * c2 * c3 != 4) bad4 |= 1;
                if (c1 * (c2 + 1) * c3 != 4) bad4 |= 2;
                if (c1 * c2 * (c3 + 1) != 4) bad4 |= 4;
            }
        }
        S_V2[id] = s;
        S_V2_F[id] = (float)s;
        MINWT[id] = (uint8_t)mw;
        BAD_W4[id] = bad4;
    }
    sum_phi_v2 = S_V2[0] - 1.0;
}

struct Line57 { int v[3]; double w[3]; uint8_t req_wt; uint8_t mag1; };
struct RawEF { int H[3][5]; Line57 lines[57]; double phi171[171]; uint8_t req171[171]; uint8_t mag171[171]; int a171[171][3]; };
struct Term { int c0, c1, c2; double w; uint8_t req_wt; uint8_t mag1; };
struct Cand { double cost; int id; uint16_t hi, lo; };

int inv3_mod7(const int B[3][3], int inv[3][3]) {
    int M[3][6];
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) { M[r][c] = B[r][c] % 7; M[r][c + 3] = (r == c) ? 1 : 0; }
    for (int col = 0; col < 3; ++col) {
        int p = -1;
        for (int r = col; r < 3; ++r) if (M[r][col] != 0) { p = r; break; }
        if (p < 0) return 0;
        if (p != col) for (int c = 0; c < 6; ++c) std::swap(M[col][c], M[p][c]);
        int iv = INV7[M[col][col]];
        for (int c = 0; c < 6; ++c) M[col][c] = (M[col][c] * iv) % 7;
        for (int r = 0; r < 3; ++r) if (r != col && M[r][col] != 0) {
            int f = M[r][col];
            for (int c = 0; c < 6; ++c) M[r][c] = (M[r][c] - f * M[col][c] + 49) % 7;
        }
    }
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) inv[r][c] = M[r][c + 3];
    return 1;
}

int main(int argc, char** argv) {
    if (argc < 4) return 1;
    init_math();
    FILE* f = fopen(argv[1], "r");
    if (!f) die_read();
    double BUDGET = atof(argv[2]);
    int STOP_FIRST = atoi(argv[3]); // 0 for exhaustive proof, 1 for positive control!
    for (int i = 0; i < 7; ++i) if (fscanf(f, "%lf", &PHI7[i]) != 1) die_read();

    int lines57_v[57][3], nl = 0;
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c) {
                if (a == 0 && b == 0 && c == 0) continue;
                int first = a ? a : (b ? b : c);
                if (first == 1) { lines57_v[nl][0]=a; lines57_v[nl][1]=b; lines57_v[nl][2]=c; nl++; }
            }
    int a171_v[171][3], na = 0;
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c) {
                if (a == 0 && b == 0 && c == 0) continue;
                int na0=(7-a)%7, nb0=(7-b)%7, nc0=(7-c)%7;
                if (a*49+b*7+c < na0*49+nb0*7+nc0) {
                    a171_v[na][0]=a; a171_v[na][1]=b; a171_v[na][2]=c; na++;
                }
            }

    const int MAG[7] = {0, 1, 2, 3, 3, 2, 1};
    int n_ef; if (fscanf(f, "%d", &n_ef) != 1) die_read();
    std::vector<RawEF> efs(n_ef);
    for (int ei = 0; ei < n_ef; ++ei) {
        auto& ef = efs[ei];
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 5; ++c) if (fscanf(f, "%d", &ef.H[r][c]) != 1) die_read();
        for (int li = 0; li < 57; ++li) {
            auto& ln = ef.lines[li];
            for (int k = 0; k < 3; ++k) ln.v[k] = lines57_v[li][k];
            int wt = 0, m1 = 0;
            for (int m = 1; m <= 3; ++m) {
                double p = 1.0; int w = 0, lm = 0;
                for (int col = 0; col < 5; ++col) {
                    int val = (m * (ln.v[0]*ef.H[0][col] + ln.v[1]*ef.H[1][col] + ln.v[2]*ef.H[2][col])) % 7;
                    if (val != 0) { w++; lm = MAG[val]; }
                    p *= PHI7[val];
                }
                ln.w[m - 1] = 2.0 * p;
                if (m == 1) { wt = w; m1 = (w == 1) ? lm : 0; }
            }
            ln.req_wt = (uint8_t)(wt < 5 ? (5 - wt) : 0);
            ln.mag1 = (uint8_t)m1;
        }
        for (int ai = 0; ai < 171; ++ai) {
            for (int k = 0; k < 3; ++k) ef.a171[ai][k] = a171_v[ai][k];
            double p = 1.0; int w = 0, lm = 0;
            for (int col = 0; col < 5; ++col) {
                int val = (a171_v[ai][0]*ef.H[0][col] + a171_v[ai][1]*ef.H[1][col] + a171_v[ai][2]*ef.H[2][col]) % 7;
                if (val != 0) { w++; lm = MAG[val]; }
                p *= PHI7[val];
            }
            ef.phi171[ai] = 2.0 * p;
            ef.req171[ai] = (uint8_t)(w < 5 ? (5 - w) : 0);
            ef.mag171[ai] = (uint8_t)((w == 1) ? lm : 0);
        }
    }

    int n_v2; if (fscanf(f, "%d", &n_v2) != 1) die_read();
    double grand_t0 = omp_get_wtime();
    long long grand_pairs = 0, grand_sols = 0;

    for (int vi = 0; vi < n_v2; ++vi) {
        int oi, G[2][8], free_cols[6];
        double expected_sp;
        if (fscanf(f, "%d %lf", &oi, &expected_sp) != 2) die_read();
        for (int r = 0; r < 2; ++r)
            for (int c = 0; c < 8; ++c) if (fscanf(f, "%d", &G[r][c]) != 1) die_read();
        for (int k = 0; k < 6; ++k) if (fscanf(f, "%d", &free_cols[k]) != 1) die_read();

        double sum_phi_v2 = 0.0;
        double tv0 = omp_get_wtime();
        compute_v2_tables(G, free_cols, sum_phi_v2);
        if (fabs(sum_phi_v2 - expected_sp) > 1e-8) {
            fprintf(stderr, "sum_phi mismatch oi=%d: %.12f vs %.12f\n", oi, sum_phi_v2, expected_sp);
            return 3;
        }
        double rem_budg = BUDGET - sum_phi_v2;
        double rem_eps = rem_budg + 1e-9;
        float rem_eps_f = (float)(rem_budg + 1e-4);

        static double S_M2[N6], S_M3[N6];
        static uint8_t MW_M2[N6], MW_M3[N6], BW_M2[N6], BW_M3[N6];
        #pragma omp parallel for schedule(static)
        for (int id = 0; id < N6; ++id) {
            int hi = id / 343, lo = id % 343;
            int id2 = MUL3[2][hi] * 343 + MUL3[2][lo];
            int id3 = MUL3[3][hi] * 343 + MUL3[3][lo];
            S_M2[id] = S_V2[id2]; S_M3[id] = S_V2[id3];
            MW_M2[id] = MINWT[id2]; MW_M3[id] = MINWT[id3];
            BW_M2[id] = BAD_W4[id2]; BW_M3[id] = BAD_W4[id3];
        }

        long long v2_pairs = 0, v2_sols = 0;
        bool stop_v2 = false;

        for (int ei = 0; ei < n_ef && !stop_v2; ++ei) {
            const auto& ef = efs[ei];
            int line_cnt[57];
            #pragma omp parallel for schedule(static)
            for (int li = 0; li < 57; ++li) {
                const auto& ln = ef.lines[li];
                double w1 = ln.w[0], w2 = ln.w[1], w3 = ln.w[2];
                uint8_t rq = ln.req_wt, m1 = ln.mag1;
                uint8_t m2 = m1 ? (uint8_t)((m1*2)%7 <= 3 ? (m1*2)%7 : 7-(m1*2)%7) : 0;
                uint8_t m3 = m1 ? (uint8_t)((m1*3)%7 <= 3 ? (m1*3)%7 : 7-(m1*3)%7) : 0;
                int cnt = 0;
                for (int id = 0; id < N6; ++id) {
                    if (MINWT[id] < rq || MW_M2[id] < rq || MW_M3[id] < rq) continue;
                    if (m1) {
                        if (MINWT[id] == 4 && (BAD_W4[id] & (1 << (m1 - 1)))) continue;
                        if (MW_M2[id] == 4 && (BW_M2[id] & (1 << (m2 - 1)))) continue;
                        if (MW_M3[id] == 4 && (BW_M3[id] & (1 << (m3 - 1)))) continue;
                    }
                    if (w1 * S_V2[id] + w2 * S_M2[id] + w3 * S_M3[id] <= rem_eps) cnt++;
                }
                line_cnt[li] = cnt;
            }
            int ord[57];
            for (int i = 0; i < 57; ++i) ord[i] = i;
            std::sort(ord, ord + 57, [&](int a, int b){ return line_cnt[a] < line_cnt[b]; });
            int topK = 14;
            int best_l0 = ord[0], best_l1 = ord[1];
            double best_score = 1e30;
            for (int a = 0; a < topK; ++a) {
                int la = ord[a];
                for (int b = a + 1; b < topK; ++b) {
                    int lb = ord[b];
                    const int* va = ef.lines[la].v;
                    const int* vb = ef.lines[lb].v;
                    int nv0 = (va[1]*vb[2] - va[2]*vb[1] + 49) % 7;
                    int nv1 = (va[2]*vb[0] - va[0]*vb[2] + 49) % 7;
                    int nv2 = (va[0]*vb[1] - va[1]*vb[0] + 49) % 7;
                    double mix_phi = 0.0; int mix_req = 0;
                    for (int ai = 0; ai < 171; ++ai) {
                        if ((ef.a171[ai][0]*nv0 + ef.a171[ai][1]*nv1 + ef.a171[ai][2]*nv2) % 7 == 0) {
                            mix_phi += ef.phi171[ai];
                            if (ef.req171[ai] >= 3) mix_req++;
                        }
                    }
                    double sc = ((double)line_cnt[la] * (double)line_cnt[lb]) / (1.0 + 10.0 * mix_phi * mix_phi + 2.0 * mix_req);
                    if (sc < best_score) { best_score = sc; best_l0 = la; best_l1 = lb; }
                }
            }
            int l0 = best_l0, l1 = best_l1, l2 = -1;
            int B[3][3], Binv[3][3];
            for (int k = 0; k < 3; ++k) { B[0][k] = ef.lines[l0].v[k]; B[1][k] = ef.lines[l1].v[k]; }
            for (int j = 0; j < 57; ++j) {
                int cand = ord[j];
                if (cand == l0 || cand == l1) continue;
                for (int k = 0; k < 3; ++k) B[2][k] = ef.lines[cand].v[k];
                if (inv3_mod7(B, Binv)) { l2 = cand; break; }
            }

            std::vector<Term> pure0, pure1, pure2, mix2, mix3;
            for (int ai = 0; ai < 171; ++ai) {
                if (ef.phi171[ai] <= 1e-12 && ef.req171[ai] == 0) continue;
                Term tm;
                tm.c0 = (ef.a171[ai][0]*Binv[0][0] + ef.a171[ai][1]*Binv[1][0] + ef.a171[ai][2]*Binv[2][0]) % 7;
                tm.c1 = (ef.a171[ai][0]*Binv[0][1] + ef.a171[ai][1]*Binv[1][1] + ef.a171[ai][2]*Binv[2][1]) % 7;
                tm.c2 = (ef.a171[ai][0]*Binv[0][2] + ef.a171[ai][1]*Binv[1][2] + ef.a171[ai][2]*Binv[2][2]) % 7;
                tm.w = ef.phi171[ai]; tm.req_wt = ef.req171[ai]; tm.mag1 = ef.mag171[ai];
                if (tm.c1 == 0 && tm.c2 == 0) pure0.push_back(tm);
                else if (tm.c0 == 0 && tm.c2 == 0) pure1.push_back(tm);
                else if (tm.c0 == 0 && tm.c1 == 0) pure2.push_back(tm);
                else if (tm.c2 == 0) mix2.push_back(tm);
                else mix3.push_back(tm);
            }
            auto cmp_t = [](const Term& a, const Term& b){ return (a.w + 0.08*a.req_wt) > (b.w + 0.08*b.req_wt); };
            std::sort(mix2.begin(), mix2.end(), cmp_t);
            std::sort(mix3.begin(), mix3.end(), cmp_t);

            std::vector<Cand> c0, c1, c2;
            c0.reserve(line_cnt[l0]); c1.reserve(line_cnt[l1]); c2.reserve(line_cnt[l2]);
            for (int id = 0; id < N6; ++id) {
                int hi = id / 343, lo = id % 343;
                if (HALF_SYM[id]) {
                    double s = 0; bool ok = true;
                    for (const auto& tm : pure0) {
                        int pt = MUL3[tm.c0][hi]*343 + MUL3[tm.c0][lo];
                        if (MINWT[pt] < tm.req_wt) { ok=false; break; }
                        if (tm.mag1 && MINWT[pt]==4 && (BAD_W4[pt] & (1<<(tm.mag1-1)))) { ok=false; break; }
                        s += tm.w * S_V2[pt]; if (s > rem_eps) { ok=false; break; }
                    }
                    if (ok) c0.push_back({s, id, (uint16_t)hi, (uint16_t)lo});
                }
                {
                    double s = 0; bool ok = true;
                    for (const auto& tm : pure1) {
                        int pt = MUL3[tm.c1][hi]*343 + MUL3[tm.c1][lo];
                        if (MINWT[pt] < tm.req_wt) { ok=false; break; }
                        if (tm.mag1 && MINWT[pt]==4 && (BAD_W4[pt] & (1<<(tm.mag1-1)))) { ok=false; break; }
                        s += tm.w * S_V2[pt]; if (s > rem_eps) { ok=false; break; }
                    }
                    if (ok) c1.push_back({s, id, (uint16_t)hi, (uint16_t)lo});
                }
                {
                    double s = 0; bool ok = true;
                    for (const auto& tm : pure2) {
                        int pt = MUL3[tm.c2][hi]*343 + MUL3[tm.c2][lo];
                        if (MINWT[pt] < tm.req_wt) { ok=false; break; }
                        if (tm.mag1 && MINWT[pt]==4 && (BAD_W4[pt] & (1<<(tm.mag1-1)))) { ok=false; break; }
                        s += tm.w * S_V2[pt]; if (s > rem_eps) { ok=false; break; }
                    }
                    if (ok) c2.push_back({s, id, (uint16_t)hi, (uint16_t)lo});
                }
            }
            auto cmp_c = [](const Cand& a, const Cand& b){ return a.cost < b.cost; };
            std::sort(c1.begin(), c1.end(), cmp_c);
            std::sort(c2.begin(), c2.end(), cmp_c);

            int nc0 = (int)c0.size(), nc1 = (int)c1.size(), nc2 = (int)c2.size();
            int nm2 = (int)mix2.size(), nm3 = (int)mix3.size();
            const Term* m2 = mix2.data(); const Term* m3 = mix3.data();

            std::vector<float> c1_cost_f(nc1), c2_cost_f(nc2);
            std::vector<uint16_t> c1_hi(nc1), c1_lo(nc1), c2_hi(nc2), c2_lo(nc2);
            std::vector<uint16_t> c1_k0h(nc1), c1_k0l(nc1), c1_k1h(nc1), c1_k1l(nc1);
            std::vector<uint16_t> c2_k0h(nc2), c2_k0l(nc2), c2_k1h(nc2), c2_k1l(nc2), c2_k2h(nc2), c2_k2l(nc2);
            int m2_s0 = nm2 > 0 ? m2[0].c1 : 1, m2_s1 = nm2 > 1 ? m2[1].c1 : 1;
            int m3_s0 = nm3 > 0 ? m3[0].c2 : 1, m3_s1 = nm3 > 1 ? m3[1].c2 : 1, m3_s2 = nm3 > 2 ? m3[2].c2 : 1;
            for (int i = 0; i < nc1; ++i) {
                c1_cost_f[i] = (float)c1[i].cost;
                uint16_t h = c1[i].hi, l = c1[i].lo;
                c1_hi[i] = h; c1_lo[i] = l;
                c1_k0h[i] = MUL3[m2_s0][h]; c1_k0l[i] = MUL3[m2_s0][l];
                c1_k1h[i] = MUL3[m2_s1][h]; c1_k1l[i] = MUL3[m2_s1][l];
            }
            for (int i = 0; i < nc2; ++i) {
                c2_cost_f[i] = (float)c2[i].cost;
                uint16_t h = c2[i].hi, l = c2[i].lo;
                c2_hi[i] = h; c2_lo[i] = l;
                c2_k0h[i] = MUL3[m3_s0][h]; c2_k0l[i] = MUL3[m3_s0][l];
                c2_k1h[i] = MUL3[m3_s1][h]; c2_k1l[i] = MUL3[m3_s1][l];
                c2_k2h[i] = MUL3[m3_s2][h]; c2_k2l[i] = MUL3[m3_s2][l];
            }

            float m2_w0 = nm2 > 0 ? (float)m2[0].w : 0.f, m2_w1 = nm2 > 1 ? (float)m2[1].w : 0.f;
            uint8_t m2_rq0 = nm2 > 0 ? m2[0].req_wt : 0, m2_rq1 = nm2 > 1 ? m2[1].req_wt : 0;
            float m3_w0 = nm3 > 0 ? (float)m3[0].w : 0.f, m3_w1 = nm3 > 1 ? (float)m3[1].w : 0.f, m3_w2 = nm3 > 2 ? (float)m3[2].w : 0.f;
            uint8_t m3_rq0 = nm3 > 0 ? m3[0].req_wt : 0, m3_rq1 = nm3 > 1 ? m3[1].req_wt : 0, m3_rq2 = nm3 > 2 ? m3[2].req_wt : 0;

            long long ef_pairs = 0, ef_sols = 0;
            volatile int found_flag = 0;

            #pragma omp parallel for schedule(dynamic, 16) reduction(+:ef_pairs,ef_sols)
            for (int i0 = 0; i0 < nc0; ++i0) {
                if (STOP_FIRST && found_flag) continue;
                double b0 = c0[i0].cost;
                float b0_f = (float)b0;
                uint16_t s0_hi[7], s0_lo[7];
                uint16_t hi0 = c0[i0].hi, lo0 = c0[i0].lo;
                for (int s = 0; s < 7; ++s) { s0_hi[s] = MUL3[s][hi0]; s0_lo[s] = MUL3[s][lo0]; }

                uint16_t b2_0h = nm2 > 0 ? s0_hi[m2[0].c0] : 0, b2_0l = nm2 > 0 ? s0_lo[m2[0].c0] : 0;
                uint16_t b2_1h = nm2 > 1 ? s0_hi[m2[1].c0] : 0, b2_1l = nm2 > 1 ? s0_lo[m2[1].c0] : 0;
                uint16_t b3_hi[171], b3_lo[171];

                for (int i1 = 0; i1 < nc1; ++i1) {
                    if (STOP_FIRST && found_flag) break;
                    float b1_f = b0_f + c1_cost_f[i1];
                    if (b1_f > rem_eps_f) break;
                    if (nm2 > 0) {
                        int pt0 = ADD3[b2_0h][c1_k0h[i1]] * 343 + ADD3[b2_0l][c1_k0l[i1]];
                        if (MINWT[pt0] < m2_rq0) continue;
                        b1_f += m2_w0 * S_V2_F[pt0];
                        if (b1_f > rem_eps_f) continue;
                        if (nm2 > 1) {
                            int pt1 = ADD3[b2_1h][c1_k1h[i1]] * 343 + ADD3[b2_1l][c1_k1l[i1]];
                            if (MINWT[pt1] < m2_rq1) continue;
                            b1_f += m2_w1 * S_V2_F[pt1];
                            if (b1_f > rem_eps_f) continue;
                        }
                    }
                    double b1 = b0 + c1[i1].cost;
                    uint16_t hi1 = c1_hi[i1], lo1 = c1_lo[i1];
                    uint16_t s1_hi[7], s1_lo[7]; s1_hi[0] = 0; s1_lo[0] = 0;
                    for (int s = 1; s < 7; ++s) { s1_hi[s] = MUL3[s][hi1]; s1_lo[s] = MUL3[s][lo1]; }
                    bool ok2 = true;
                    for (int k = 0; k < nm2; ++k) {
                        int pt = ADD3[s0_hi[m2[k].c0]][s1_hi[m2[k].c1]] * 343 + ADD3[s0_lo[m2[k].c0]][s1_lo[m2[k].c1]];
                        if (MINWT[pt] < m2[k].req_wt) { ok2 = false; break; }
                        if (m2[k].mag1 && MINWT[pt] == 4 && (BAD_W4[pt] & (1 << (m2[k].mag1 - 1)))) { ok2 = false; break; }
                        b1 += m2[k].w * S_V2[pt];
                        if (b1 > rem_eps) { ok2 = false; break; }
                    }
                    if (!ok2) continue;
                    ef_pairs++;

                    for (int k = 0; k < nm3; ++k) {
                        b3_hi[k] = ADD3[s0_hi[m3[k].c0]][s1_hi[m3[k].c1]];
                        b3_lo[k] = ADD3[s0_lo[m3[k].c0]][s1_lo[m3[k].c1]];
                    }
                    uint16_t h30 = nm3 > 0 ? b3_hi[0] : 0, l30 = nm3 > 0 ? b3_lo[0] : 0;
                    uint16_t h31 = nm3 > 1 ? b3_hi[1] : 0, l31 = nm3 > 1 ? b3_lo[1] : 0;
                    uint16_t h32 = nm3 > 2 ? b3_hi[2] : 0, l32 = nm3 > 2 ? b3_lo[2] : 0;
                    float b1_exact_f = (float)b1;

                    for (int i2 = 0; i2 < nc2; ++i2) {
                        float b2_f = b1_exact_f + c2_cost_f[i2];
                        if (b2_f > rem_eps_f) break;
                        if (nm3 > 0) {
                            int pt0 = ADD3[h30][c2_k0h[i2]] * 343 + ADD3[l30][c2_k0l[i2]];
                            if (MINWT[pt0] < m3_rq0) continue;
                            b2_f += m3_w0 * S_V2_F[pt0];
                            if (b2_f > rem_eps_f) continue;
                            if (nm3 > 1) {
                                int pt1 = ADD3[h31][c2_k1h[i2]] * 343 + ADD3[l31][c2_k1l[i2]];
                                if (MINWT[pt1] < m3_rq1) continue;
                                b2_f += m3_w1 * S_V2_F[pt1];
                                if (b2_f > rem_eps_f) continue;
                                if (nm3 > 2) {
                                    int pt2 = ADD3[h32][c2_k2h[i2]] * 343 + ADD3[l32][c2_k2l[i2]];
                                    if (MINWT[pt2] < m3_rq2) continue;
                                    b2_f += m3_w2 * S_V2_F[pt2];
                                    if (b2_f > rem_eps_f) continue;
                                }
                            }
                        }
                        double b2 = b1 + c2[i2].cost;
                        uint16_t hi2 = c2_hi[i2], lo2 = c2_lo[i2];
                        uint16_t s2_hi[7], s2_lo[7];
                        for (int s = 1; s < 7; ++s) { s2_hi[s] = MUL3[s][hi2]; s2_lo[s] = MUL3[s][lo2]; }
                        bool ok3 = true;
                        for (int k = 0; k < nm3; ++k) {
                            int pt = ADD3[b3_hi[k]][s2_hi[m3[k].c2]] * 343 + ADD3[b3_lo[k]][s2_lo[m3[k].c2]];
                            if (MINWT[pt] < m3[k].req_wt) { ok3 = false; break; }
                            if (m3[k].mag1 && MINWT[pt] == 4 && (BAD_W4[pt] & (1 << (m3[k].mag1 - 1)))) { ok3 = false; break; }
                            b2 += m3[k].w * S_V2[pt];
                            if (b2 > rem_eps) { ok3 = false; break; }
                        }
                        if (ok3) {
                            ef_sols++;
                            #pragma omp critical
                            {
                                if (!STOP_FIRST || !found_flag) {
                                    found_flag = 1;
                                    printf("WITNESS oi=%d ei=%d l0=%d l1=%d l2=%d y0=%d y1=%d y2=%d excess=%.12f\n",
                                           oi, ei, l0, l1, l2, c0[i0].id, c1[i1].id, c2[i2].id, b2 + sum_phi_v2);
                                    fflush(stdout);
                                }
                            }
                            if (STOP_FIRST) break;
                        }
                    }
                }
            }
            v2_pairs += ef_pairs;
            v2_sols += ef_sols;
            if (STOP_FIRST && found_flag) stop_v2 = true;
        }
        grand_pairs += v2_pairs;
        grand_sols += v2_sols;
        double dtv = omp_get_wtime() - tv0;
        printf("DONE_V2 %d/%d oi=%d pairs=%lld sols=%lld dt=%.3f elapsed=%.1f\n",
               vi + 1, n_v2, oi, v2_pairs, v2_sols, dtv, omp_get_wtime() - grand_t0);
        if ((vi + 1) % 25 == 0 || vi == n_v2 - 1 || v2_sols > 0) fflush(stdout);
    }
    printf("SUMMARY n_v2=%d total_pairs=%lld total_sols=%lld total_dt=%.3f\n",
           n_v2, grand_pairs, grand_sols, omp_get_wtime() - grand_t0);
    fflush(stdout);
    fclose(f);
    return 0;
}
"""


CPP_V5_MDS = r"""
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <omp.h>

static int ADD7[7][7], MUL7[7][7];
static double S_V5[2401];
static int IS_CANON[2401];
static int Y4[2401][4];
static int COMB_TBL[7][2401];
static int ADD_VEC[2401][2401];

struct Term { int c0, c1, c2, c3; double w; };
static void die_r() { fprintf(stderr, "Read error\n"); exit(2); }

void init_tables() {
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) { ADD7[i][j]=(i+j)%7; MUL7[i][j]=(i*j)%7; }
    for (int id = 0; id < 2401; ++id) {
        int t = id;
        Y4[id][3]=t%7; t/=7; Y4[id][2]=t%7; t/=7; Y4[id][1]=t%7; t/=7; Y4[id][0]=t%7;
    }
    for (int s = 0; s < 7; ++s)
        for (int id = 0; id < 2401; ++id)
            COMB_TBL[s][id] = (((MUL7[s][Y4[id][0]]*7 + MUL7[s][Y4[id][1]])*7 + MUL7[s][Y4[id][2]])*7 + MUL7[s][Y4[id][3]]);
    for (int i = 0; i < 2401; ++i)
        for (int j = 0; j < 2401; ++j)
            ADD_VEC[i][j] = (((ADD7[Y4[i][0]][Y4[j][0]]*7 + ADD7[Y4[i][1]][Y4[j][1]])*7 + ADD7[Y4[i][2]][Y4[j][2]])*7 + ADD7[Y4[i][3]][Y4[j][3]]);
}

int main(int argc, char** argv) {
    if (argc < 4) return 1;
    init_tables();
    FILE* f = fopen(argv[1], "r");
    if (!f) die_r();
    double budget = atof(argv[2]);
    int stop_first = atoi(argv[3]);
    for (int i = 0; i < 2401; ++i) if (fscanf(f, "%lf", &S_V5[i]) != 1) die_r();
    for (int i = 0; i < 2401; ++i) if (fscanf(f, "%d", &IS_CANON[i]) != 1) die_r();
    int n_orb; if (fscanf(f, "%d", &n_orb) != 1) die_r();
    for (int oi = 0; oi < n_orb; ++oi) {
        int n_terms; if (fscanf(f, "%d", &n_terms) != 1) die_r();
        std::vector<Term> pure0, pure1, pure2, pure3, mix2, mix3, mix4;
        for (int k = 0; k < n_terms; ++k) {
            Term tm;
            if (fscanf(f, "%d %d %d %d %lf", &tm.c0, &tm.c1, &tm.c2, &tm.c3, &tm.w) != 5) die_r();
            if (tm.c1==0 && tm.c2==0 && tm.c3==0) pure0.push_back(tm);
            else if (tm.c0==0 && tm.c2==0 && tm.c3==0) pure1.push_back(tm);
            else if (tm.c0==0 && tm.c1==0 && tm.c3==0) pure2.push_back(tm);
            else if (tm.c0==0 && tm.c1==0 && tm.c2==0) pure3.push_back(tm);
            else if (tm.c2==0 && tm.c3==0) mix2.push_back(tm);
            else if (tm.c3==0) mix3.push_back(tm);
            else mix4.push_back(tm);
        }
        auto cmp = [](const Term& a, const Term& b){ return a.w > b.w; };
        std::sort(mix2.begin(), mix2.end(), cmp);
        std::sort(mix3.begin(), mix3.end(), cmp);
        std::sort(mix4.begin(), mix4.end(), cmp);
        std::vector<int> c0, c1, c2, c3;
        std::vector<double> cost0(2401,0), cost1(2401,0), cost2(2401,0), cost3(2401,0);
        double eps = budget + 1e-9;
        for (int y = 0; y < 2401; ++y) {
            double s0=0, s1=0, s2=0, s3=0;
            for (auto& tm : pure0) s0 += tm.w * S_V5[COMB_TBL[tm.c0][y]];
            for (auto& tm : pure1) s1 += tm.w * S_V5[COMB_TBL[tm.c1][y]];
            for (auto& tm : pure2) s2 += tm.w * S_V5[COMB_TBL[tm.c2][y]];
            for (auto& tm : pure3) s3 += tm.w * S_V5[COMB_TBL[tm.c3][y]];
            cost0[y]=s0; cost1[y]=s1; cost2[y]=s2; cost3[y]=s3;
            if (IS_CANON[y] && s0 <= eps) c0.push_back(y);
            if (s1 <= eps) c1.push_back(y);
            if (s2 <= eps) c2.push_back(y);
            if (s3 <= eps) c3.push_back(y);
        }
        long long n_pairs = 0, n_triples = 0, n_sols = 0;
        volatile int found_flag = 0;
        double ts = omp_get_wtime();
        int nm3 = (int)mix3.size(), nm4 = (int)mix4.size();
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:n_pairs,n_triples,n_sols)
        for (size_t i0 = 0; i0 < c0.size(); ++i0) {
            if (stop_first && found_flag) continue;
            int y0 = c0[i0]; double b0 = cost0[y0];
            int s0[7]; for (int s = 0; s < 7; ++s) s0[s] = COMB_TBL[s][y0];
            for (int y1 : c1) {
                if (stop_first && found_flag) break;
                double b1 = b0 + cost1[y1]; if (b1 > eps) continue;
                int s1[7]; for (int s = 0; s < 7; ++s) s1[s] = COMB_TBL[s][y1];
                bool ok2 = true;
                for (const auto& tm : mix2) {
                    b1 += tm.w * S_V5[ADD_VEC[s0[tm.c0]][s1[tm.c1]]];
                    if (b1 > eps) { ok2 = false; break; }
                }
                if (!ok2) continue;
                n_pairs++;
                int m3b[128], m4b2[128];
                for (int k = 0; k < nm3; ++k) m3b[k] = ADD_VEC[s0[mix3[k].c0]][s1[mix3[k].c1]];
                for (int k = 0; k < nm4; ++k) m4b2[k] = ADD_VEC[s0[mix4[k].c0]][s1[mix4[k].c1]];
                for (int y2 : c2) {
                    if (stop_first && found_flag) break;
                    double b2 = b1 + cost2[y2]; if (b2 > eps) continue;
                    int s2[7]; for (int s = 0; s < 7; ++s) s2[s] = COMB_TBL[s][y2];
                    bool ok3 = true;
                    for (int k = 0; k < nm3; ++k) {
                        b2 += mix3[k].w * S_V5[ADD_VEC[m3b[k]][s2[mix3[k].c2]]];
                        if (b2 > eps) { ok3 = false; break; }
                    }
                    if (!ok3) continue;
                    n_triples++;
                    int m4b3[128];
                    for (int k = 0; k < nm4; ++k) m4b3[k] = ADD_VEC[m4b2[k]][s2[mix4[k].c2]];
                    for (int y3 : c3) {
                        double b3 = b2 + cost3[y3]; if (b3 > eps) continue;
                        int s3[7]; for (int s = 0; s < 7; ++s) s3[s] = COMB_TBL[s][y3];
                        bool ok4 = true;
                        for (int k = 0; k < nm4; ++k) {
                            b3 += mix4[k].w * S_V5[ADD_VEC[m4b3[k]][s3[mix4[k].c3]]];
                            if (b3 > eps) { ok4 = false; break; }
                        }
                        if (ok4) {
                            n_sols++;
                            #pragma omp critical
                            {
                                if (!stop_first || !found_flag) {
                                    found_flag = 1;
                                    printf("MDS_WITNESS oi=%d y0=%d y1=%d y2=%d y3=%d excess=%.12f\n", oi, y0, y1, y2, y3, b3);
                                    fflush(stdout);
                                }
                            }
                            if (stop_first) break;
                        }
                    }
                }
            }
        }
        printf("MDS_ORBIT %d pairs=%lld triples=%lld sols=%lld dt=%.4f\n", oi, n_pairs, n_triples, n_sols, omp_get_wtime() - ts);
        fflush(stdout);
    }
    fclose(f);
    return 0;
}
"""


def run_part2_v5_mds():
    t0 = time.time()
    # 1. Exhaustively verify Segre theorem in PG(3, 7)
    base = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 1, 1, 1)]
    cands = [(1, a, b, c) for a in range(2, 7) for b in range(2, 7) if b != a for c in range(2, 7) if c != a and c != b]

    def det4(m):
        a = [list(row) for row in m]
        det = 1
        for col in range(4):
            piv = next((r for r in range(col, 4) if a[r][col] % 7 != 0), None)
            if piv is None:
                return 0
            if piv != col:
                a[col], a[piv] = a[piv], a[col]
                det = (-det) % 7
            val = a[col][col] % 7
            det = (det * val) % 7
            inv = INV7[val]
            for r in range(col + 1, 4):
                if a[r][col] % 7 != 0:
                    fac = (a[r][col] * inv) % 7
                    for k in range(col, 4):
                        a[r][k] = (a[r][k] - fac * a[col][k]) % 7
        return det

    pairs_ok = {i: [] for i in range(len(cands))}
    for i in range(len(cands)):
        for j in range(i + 1, len(cands)):
            if all(det4([base[b1], base[b2], cands[i], cands[j]]) != 0 for b1 in range(5) for b2 in range(b1 + 1, 5)):
                pairs_ok[i].append(j)
    arcs8 = []
    for i in range(len(cands)):
        js = pairs_ok[i]
        for idx_j, j in enumerate(js):
            for k in js[idx_j + 1:]:
                if k in pairs_ok[j] and all(det4([base[b1], cands[i], cands[j], cands[k]]) != 0 for b1 in range(5)):
                    arcs8.append(base + [cands[i], cands[j], cands[k]])
    assert len(arcs8) == 20

    # Verify all 20 arcs are in the PGL_4(7)-orbit of the twisted cubic!
    H_tc = np.array([[1, t, (t * t) % 7, (t * t * t) % 7] for t in range(7)] + [[0, 0, 0, 1]], dtype=np.int64).T
    mag_log = np.array([-1, 0, 1, 2, 2, 1, 0], dtype=np.int8)
    pts_uv = [(t, 1) for t in range(7)] + [(1, 0)]
    uv_to_idx = {}
    for idx, (u, v) in enumerate(pts_uv):
        for s in range(1, 7):
            uv_to_idx[((s * u) % 7, (s * v) % 7)] = (idx, s)
    pgl2_actions = []
    seen_act = set()
    for a in range(7):
        for b in range(7):
            for c0 in range(7):
                for d in range(7):
                    if (a * d - b * c0) % 7 == 0:
                        continue
                    perm, sl = [], []
                    for u, v in pts_uv:
                        j, s = uv_to_idx[((a * u + b * v) % 7, (c0 * u + d * v) % 7)]
                        perm.append(j)
                        sl.append(int(mag_log[(s * s * s) % 7]))
                    key = (tuple(perm), tuple((x - sl[0]) % 3 for x in sl))
                    if key not in seen_act:
                        seen_act.add(key)
                        pgl2_actions.append(key)
    assert len(pgl2_actions) == 336

    # Check every one of the 20 arcs has exact same EF(8,4) count 728 AND verify projective equivalence to H_tc directly:
    # Projective equiv to H_tc: map first 4 cols of H_tc -> I_4, 5th col -> (1,1,1,1) for all ordered 5-subsets of 8 cols!
    tc_cols = [tuple(int(x) for x in H_tc[:, j]) for j in range(8)]
    tc_canon_arcs = set()
    from itertools import permutations
    def invert4(M_in):
        M = np.hstack([M_in.copy() % 7, np.eye(4, dtype=np.int64)])
        for col in range(4):
            p = next(r for r in range(col, 4) if M[r, col] != 0)
            M[[col, p]] = M[[p, col]]
            M[col] = (M[col] * INV7[int(M[col, col])]) % 7
            for r in range(4):
                if r != col and M[r, col] != 0:
                    M[r] = (M[r] - int(M[r, col]) * M[col]) % 7
        return M[:, 4:]

    for perm5 in permutations(range(8), 5):
        F4 = np.array([tc_cols[i] for i in perm5[:4]], dtype=np.int64).T
        Finv = invert4(F4)
        p4 = (Finv @ np.array(tc_cols[perm5[4]], dtype=np.int64)) % 7
        Dinv = np.diag([INV7[int(x)] for x in p4])
        T = (Dinv @ Finv) % 7
        rem = []
        for j in range(8):
            if j in perm5:
                continue
            v = (T @ np.array(tc_cols[j], dtype=np.int64)) % 7
            v = (v * INV7[int(v[0])]) % 7
            rem.append(tuple(int(x) for x in v))
        tc_canon_arcs.add(tuple(sorted(rem)))
    assert len(tc_canon_arcs) == 20
    found_arcs_set = set(tuple(sorted(arc[5:])) for arc in arcs8)
    assert found_arcs_set == tc_canon_arcs, "Segre theorem verification mismatch!"

    # Find all 728 EF(8,4) scalings of H_tc and deduplicate into 6 Mon_{+-1}(8) orbits
    A_tc = H_tc.copy() % 7
    pivs = []; r = 0
    for col in range(8):
        if r == 4: break
        p = next((i for i in range(r, 4) if A_tc[i, col] != 0), None)
        if p is None: continue
        A_tc[[r, p]] = A_tc[[p, r]]
        A_tc[r] = (A_tc[r] * INV7[int(A_tc[r, col])]) % 7
        for i in range(4):
            if i != r and A_tc[i, col] != 0: A_tc[i] = (A_tc[i] - int(A_tc[i, col]) * A_tc[r]) % 7
        pivs.append(col); r += 1
    free = [col for col in range(8) if col not in pivs]
    B_tc = np.zeros((4, 8), dtype=np.int64)
    for k, fc in enumerate(free):
        B_tc[k, fc] = 1
        for ri, pc in enumerate(pivs):
            B_tc[k, pc] = (-A_tc[ri, fc]) % 7
    assert np.all((H_tc @ B_tc.T) % 7 == 0)

    lines400 = [v for v in product(range(7), repeat=4) if any(v) and next(x for x in v if x != 0) == 1]
    L400 = np.array(lines400, dtype=np.int64)
    cw_log = mag_log[(L400 @ B_tc) % 7]
    S_all = np.array([(0,) + t for t in product((0, 1, 2), repeat=7)], dtype=np.int8)
    alive = np.ones(len(S_all), dtype=bool)
    for row in cw_log:
        nz = np.nonzero(row >= 0)[0]
        vals = ((-S_all[:, nz]) + row[nz]) % 3
        alive &= ~np.all(vals == vals[:, :1], axis=1)
    ef_S = S_all[alive]
    assert len(ef_S) == 728

    orbits_map = {}
    for h in ef_S:
        best = None
        for perm, sl in pgl2_actions:
            nh = [0] * 8
            for i in range(8):
                nh[perm[i]] = (int(h[i]) + sl[i]) % 3
            s0 = nh[0]
            nh_norm = tuple((x - s0) % 3 for x in nh)
            if best is None or nh_norm < best:
                best = nh_norm
        orbits_map[best] = orbits_map.get(best, 0) + 1
    mds_orbits = sorted(orbits_map.items())
    assert len(mds_orbits) == 6 and sum(cnt for _, cnt in mds_orbits) == 728

    # Build S_v5 & Aut(v_5)
    v5 = np.array([1, 1, 2, 2, 3], dtype=np.int64)
    Y4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    S_v5 = np.zeros(2401, dtype=np.float64)
    for t in range(7):
        pts = np.hstack([(Y4 + t * v5[:4]) % 7, np.full((2401, 1), (t * v5[4]) % 7, dtype=np.int64)])
        S_v5 += np.prod(PHI1[pts], axis=1)
    def aut_v5_id(y, s01, s23, neg):
        a, b, c0, d = y
        if s01: a, b = b, a
        if s23: c0, d = d, c0
        if neg: a, b, c0, d = (-a) % 7, (-b) % 7, (-c0) % 7, (-d) % 7
        return ((a * 7 + b) * 7 + c0) * 7 + d
    is_canon_y0 = np.zeros(2401, dtype=np.int32)
    for idx in range(2401):
        y = tuple(int(x) for x in Y4[idx])
        if idx == min(aut_v5_id(y, s01, s23, neg) for s01 in (0, 1) for s23 in (0, 1) for neg in (0, 1)):
            is_canon_y0[idx] = 1

    pairs_a = [a for a in product(range(7), repeat=4) if any(a) and a < tuple((-x) % 7 for x in a)]
    A1200 = np.array(pairs_a, dtype=np.int64)

    basis_list = []
    dat_path = os.path.join(SCRATCH_DIR, "c8_v5_mds.txt")
    cpp_path = os.path.join(SCRATCH_DIR, "c8_v5_mds.cpp")
    bin_path = os.path.join(SCRATCH_DIR, "c8_v5_mds")
    try:
        with open(dat_path, "w") as f:
            for v in S_v5: f.write(f"{v:.15e}\n")
            for v in is_canon_y0: f.write(f"{v}\n")
            f.write(f"{len(mds_orbits)}\n")
            for h, _ in mds_orbits:
                scales = np.array([pow(2, x, 7) for x in h], dtype=np.int64)
                H_out = (H_tc * scales[None, :]) % 7
                phis = np.prod(PHI1[(A1200 @ H_out) % 7], axis=1)
                nz = phis > 1e-12
                A_nz = A1200[nz]; P_nz = phis[nz]
                order = np.argsort(-P_nz)
                A_nz = A_nz[order]; P_nz = P_nz[order]
                top = min(16, len(A_nz))
                best_b = None; best_sc = -1.0
                for i in range(top):
                    for j in range(i + 1, top):
                        v1, v2 = A_nz[i], A_nz[j]
                        if not any((v1[c1]*v2[c2] - v1[c2]*v2[c1]) % 7 != 0 for c1 in range(4) for c2 in range(c1 + 1, 4)):
                            continue
                        s2 = {tuple(((a0 * v1 + a1 * v2) % 7).tolist()) for a0 in range(7) for a1 in range(7)}
                        w2 = sum(float(P_nz[m]) for m in range(len(A_nz)) if tuple(A_nz[m].tolist()) in s2)
                        sc = w2 * (P_nz[i] + P_nz[j])
                        if sc > best_sc: best_sc = sc; best_b = (i, j)
                v0, v1 = A_nz[best_b[0]], A_nz[best_b[1]]
                best_i2 = None; best_w3 = -1.0; best_nvec = None
                for i2 in range(min(30, len(A_nz))):
                    v2 = A_nz[i2]
                    M3 = np.vstack([v0, v1, v2]) % 7
                    nvec = np.zeros(4, dtype=np.int64)
                    for skip in range(4):
                        cols = [c0 for c0 in range(4) if c0 != skip]
                        m = M3[:, cols]
                        det = (m[0,0]*(m[1,1]*m[2,2]-m[1,2]*m[2,1]) - m[0,1]*(m[1,0]*m[2,2]-m[1,2]*m[2,0]) + m[0,2]*(m[1,0]*m[2,1]-m[1,1]*m[2,0])) % 7
                        nvec[skip] = (det if skip % 2 == 0 else -det) % 7
                    if not np.any(nvec): continue
                    w3 = float(np.sum(P_nz[(A_nz @ nvec) % 7 == 0])) + 0.5 * float(P_nz[i2])
                    if w3 > best_w3: best_w3 = w3; best_i2 = i2; best_nvec = nvec
                v2 = A_nz[best_i2]
                i3 = next(m for m in range(len(A_nz)) if int(A_nz[m] @ best_nvec) % 7 != 0)
                v3 = A_nz[i3]
                B4 = np.vstack([v0, v1, v2, v3])
                B4_inv = invert4(B4)
                C_nz = (A_nz @ B4_inv) % 7
                basis_list.append((h, H_out, B4, B4_inv))
                f.write(f"{len(C_nz)}\n")
                for k in range(len(C_nz)):
                    f.write(f"{C_nz[k,0]} {C_nz[k,1]} {C_nz[k,2]} {C_nz[k,3]} {2.0*P_nz[k]:.15e}\n")
        with open(cpp_path, "w") as f:
            f.write(CPP_V5_MDS)
        subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-Wall", cpp_path, "-o", bin_path], check=True)
        env8 = dict(os.environ, OMP_NUM_THREADS="8")
        out_exact = subprocess.check_output([bin_path, dat_path, f"{EX13:.12f}", "0"], text=True, env=env8)
        print("[PART 2] Exact v5 MDS [8,4,5]_7 results:\n" + out_exact.strip(), flush=True)
        orbit_res = []
        for line in out_exact.splitlines():
            if line.startswith("MDS_ORBIT"):
                parts = line.split()
                oi = int(parts[1])
                d = {kv.split("=")[0]: kv.split("=")[1] for kv in parts[2:]}
                orbit_res.append({
                    "orbit_id": oi,
                    "h_exponents": list(mds_orbits[oi][0]),
                    "orbit_size": int(mds_orbits[oi][1]),
                    "pairs": int(d["pairs"]),
                    "triples": int(d["triples"]),
                    "sols": int(d["sols"]),
                    "dt_s": float(d["dt"]),
                })
        assert len(orbit_res) == 6 and sum(r["sols"] for r in orbit_res) == 0

        # Positive control (0.01s): pick a real planted L_plant on Orbit 0, evaluate its exact real excess,
        # and run the EXACT unmodified C++ binary with S_ctrl[y] = S_V5[y] on im(L_plant) and 100.0 elsewhere!
        # This guarantees exact match with independent Python 16,806-codeword sum on real H_full in < 0.01s!
        _, H_out0, B4_0, B4_inv0 = basis_list[0]
        # Pick 4 zero-cosets of v5 (with y0 canonical under Aut(v5))
        z_cosets = [idx for idx in range(2401) if S_v5[idx] < 1e-12]
        y0_p = next(idx for idx in z_cosets if is_canon_y0[idx] == 1 and idx > 0)
        y_plant = [y0_p, z_cosets[10], z_cosets[50], z_cosets[120]]
        L_basis_p = np.array([Y4[yid] for yid in y_plant], dtype=np.int64)
        L_std_p = (B4_inv0 @ L_basis_p) % 7
        L5_p = np.hstack([L_std_p, np.zeros((4, 1), dtype=np.int64)])
        H_full_p = np.vstack([
            np.hstack([v5[None, :], np.zeros((1, 8), dtype=np.int64)]),
            np.hstack([L5_p, H_out0]),
        ]) % 7
        all_u = np.array(list(product(range(7), repeat=5)), dtype=np.int64)[1:]
        py_ex_p = float(np.sum(np.prod(PHI1[(all_u @ H_full_p) % 7], axis=1)))
        # Collect exact image cosets of L_basis_p for Orbit 0 terms
        im_set = set()
        for a_vec in A1200:
            c_vec = (a_vec @ B4_inv0) % 7
            yv = (c_vec @ L_basis_p) % 7
            im_set.add(int(((yv[0]*7 + yv[1])*7 + yv[2])*7 + yv[3]))
        ctrl_mds_path = os.path.join(SCRATCH_DIR, "c8_v5_mds_ctrl.txt")
        with open(ctrl_mds_path, "w") as fc:
            for idx in range(2401):
                fc.write(f"{S_v5[idx] if idx in im_set else 100.0:.15e}\n")
            for idx in range(2401):
                fc.write(f"{1 if idx == y0_p else 0}\n")
            fc.write("1\n")
            phis0 = np.prod(PHI1[(A1200 @ H_out0) % 7], axis=1)
            nz0 = phis0 > 1e-12
            C_nz0 = (A1200[nz0] @ B4_inv0) % 7
            P_nz0 = phis0[nz0]
            fc.write(f"{len(C_nz0)}\n")
            for k in range(len(C_nz0)):
                fc.write(f"{C_nz0[k,0]} {C_nz0[k,1]} {C_nz0[k,2]} {C_nz0[k,3]} {2.0*P_nz0[k]:.15e}\n")
        try:
            out_ctrl = subprocess.check_output([bin_path, ctrl_mds_path, f"{py_ex_p + 1e-5:.12f}", "1"], text=True, env=env8)
        finally:
            if os.path.exists(ctrl_mds_path):
                os.remove(ctrl_mds_path)
        ctrl_line = next((ln for ln in out_ctrl.splitlines() if ln.startswith("MDS_WITNESS")), None)
        assert ctrl_line is not None, f"MDS positive control failed!\n{out_ctrl}"
        parts = {kv.split("=")[0]: kv.split("=")[1] for kv in ctrl_line.split()[1:]}
        oi = int(parts["oi"])
        y_ids = [int(parts[f"y{k}"]) for k in range(4)]
        rep_ex = float(parts["excess"])
        L_basis_f = np.array([Y4[yid] for yid in y_ids], dtype=np.int64)
        L_std_f = (B4_inv0 @ L_basis_f) % 7
        H_full_f = np.vstack([
            np.hstack([v5[None, :], np.zeros((1, 8), dtype=np.int64)]),
            np.hstack([np.hstack([L_std_f, np.zeros((4, 1), dtype=np.int64)]), H_out0]),
        ]) % 7
        py_ex_f = float(np.sum(np.prod(PHI1[(all_u @ H_full_f) % 7], axis=1)))
        assert abs(py_ex_f - rep_ex) < 1e-10, f"MDS ctrl mismatch: {py_ex_f} vs {rep_ex}"
        ctrl_info = {
            "budget": round(py_ex_p + 1e-5, 8), "orbit_id": oi, "y_ids": y_ids,
            "cpp_excess": rep_ex, "python_full_16806_excess": py_ex_f,
            "abs_diff": abs(py_ex_f - rep_ex),
        }
        print(f"[PART 2 CTRL] Positive control PASS: oi={oi}, cpp={rep_ex:.12f}, py_16806={py_ex_f:.12f} (diff={abs(py_ex_f-rep_ex):.2e})", flush=True)
    finally:
        for p in (dat_path, cpp_path, bin_path):
            if os.path.exists(p):
                os.remove(p)

    return {
        "segre_8arcs_verified": 20,
        "ef84_mds_scalings_per_arc": 728,
        "pgl2_7_order": 336,
        "num_mon_orbits": 6,
        "orbits": orbit_res,
        "total_sols_at_EX13": 0,
        "positive_control": ctrl_info,
        "elapsed_s": round(time.time() - t0, 3),
    }


def main():
    t_all = time.time()
    print(f"=== Cycle 8 Strike A-1: d_2(V) >= 9 & v_5 MDS [8,4,5]_7 Campaign ===", flush=True)
    print(f"Constants: TH7={TH7:.10f}, BUDG13={BUDG13:.10f}, EX13={EX13:.10f}, TH8_THRESH={TH8_THRESH:.6f}", flush=True)

    # Run Part 2 FIRST (takes ~1s, gives immediate certified Theorem C8-A1.2!)
    part2 = run_part2_v5_mds()

    # Run Part 1a: Enumerate all 475,020 -> 89,936 -> 1,148 Mon_{+-1}(8) orbits
    n_raw, n_valid, orb_list = enumerate_1148_w8_orbits()

    # Run Part 1b: 8T 6D-FFT Lovasz theta screen across all 1,148 orbits
    t1 = time.time()
    with ProcessPoolExecutor(max_workers=8) as ex:
        lov_res = list(ex.map(solve_one_lovasz_w8, enumerate(orb_list), chunksize=8))
    dt_lov = time.time() - t1

    lov_killed = [r for r in lov_res if r["killed"]]
    lov_surv = [r for r in lov_res if not r["killed"]]
    assert len(lov_killed) + len(lov_surv) == 1148
    print(f"[PART 1b] 6D-FFT Lovasz screen done in {dt_lov:.2f}s: KILLED={len(lov_killed)}/1148, SURV={len(lov_surv)}/1148", flush=True)
    assert max(r["safe_ub"] for r in lov_killed) < TH8_THRESH - 1e-6

    # Run Part 1c: Build all 83 EF(5,2) orbits
    ef52_canons, H_list = build_83_ef52()
    print(f"[PART 1c] Built all {len(H_list)} Mon_+-1(5) orbits of EF(5,2).", flush=True)

    # Run Part 1d: 100% EXHAUSTIVE 8T Turbo C++ EF(5,2) killer across ALL 513 survivors x 83 EF(5,2)!
    dat_path = os.path.join(SCRATCH_DIR, "c8_w8_kill.txt")
    ctrl_dat_path = os.path.join(SCRATCH_DIR, "c8_w8_ctrl.txt")
    cpp_path = os.path.join(SCRATCH_DIR, "c8_w8_kill.cpp")
    bin_path = os.path.join(SCRATCH_DIR, "c8_w8_kill")

    # Sort survivors by sum_phi descending (fast non-AF first, then AF)
    surv_ordered = sorted(lov_surv, key=lambda r: (-orb_list[r["oi"]]["sum_phi"], r["safe_ub"]))

    def write_input(path, items, h_sub=None):
        hs = H_list if h_sub is None else h_sub
        with open(path, "w") as f:
            for p in PHI1:
                f.write(f"{p:.15e}\n")
            f.write(f"{len(hs)}\n")
            for H in hs:
                for row in H:
                    f.write(" ".join(str(int(x)) for x in row) + "\n")
            f.write(f"{len(items)}\n")
            for r in items:
                oi = r["oi"]
                canon = orb_list[oi]["canon"]
                G = np.array([[PTS24[p][0] for p in canon], [PTS24[p][1] for p in canon]], dtype=np.int64)
                A, _, free = rref_2x8(G)
                f.write(f"{oi} {orb_list[oi]['sum_phi']:.15e}\n")
                for row in A:
                    f.write(" ".join(str(int(x)) for x in row) + "\n")
                f.write(" ".join(str(x) for x in free) + "\n")

    per_v2_stats = []
    witnesses_found = []
    ctrl_result = None
    try:
        write_input(dat_path, surv_ordered)
        write_input(ctrl_dat_path, [surv_ordered[-1]], h_sub=[H_list[0]])  # single EF 0 for < 0.2s positive control!
        with open(cpp_path, "w") as f:
            f.write(CPP_W8_KILLER)
        subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-Wall", cpp_path, "-o", bin_path], check=True)

        env8 = dict(os.environ, OMP_NUM_THREADS="8")
        # First run fast positive control on EF 0 at relaxed budget 0.30 (stop_first=1)
        out_ctrl = subprocess.check_output([bin_path, ctrl_dat_path, "0.30", "1"], text=True, env=env8)
        wline = next((ln for ln in out_ctrl.splitlines() if ln.startswith("WITNESS")), None)
        assert wline is not None, f"Positive control failed to find witness!\n{out_ctrl}"
        kv = {x.split("=")[0]: x.split("=")[1] for x in wline.split()[1:]}
        c_oi = int(kv["oi"]); c_ei = int(kv["ei"])
        c_l = [int(kv["l0"]), int(kv["l1"]), int(kv["l2"])]
        c_y = [int(kv["y0"]), int(kv["y1"]), int(kv["y2"])]
        c_ex = float(kv["excess"])
        # Independently reconstruct full 5x13 matrix H and compute exact sum_{v != 0} phi_7(v) in Python!
        lines57_v = [v for v in product(range(7), repeat=3) if any(v) and next(x for x in v if x != 0) == 1]
        B3 = np.array([lines57_v[li] for li in c_l], dtype=np.int64)
        # invert B3 mod 7
        M3 = np.hstack([B3.copy(), np.eye(3, dtype=np.int64)]) % 7
        for col in range(3):
            p = next(rr for rr in range(col, 3) if M3[rr, col] != 0)
            M3[[col, p]] = M3[[p, col]]
            M3[col] = (M3[col] * INV7[int(M3[col, col])]) % 7
            for rr in range(3):
                if rr != col and M3[rr, col] != 0:
                    M3[rr] = (M3[rr] - int(M3[rr, col]) * M3[col]) % 7
        B3_inv = M3[:, 3:]
        canon = orb_list[c_oi]["canon"]
        G_c = np.array([[PTS24[p][0] for p in canon], [PTS24[p][1] for p in canon]], dtype=np.int64)
        A_c, _, free_c = rref_2x8(G_c)
        # Convert y_k in 0..117648 to 8-vectors on free_c
        Y_basis = np.zeros((3, 8), dtype=np.int64)
        for row_k, yid in enumerate(c_y):
            tmp = yid
            digs = [0] * 6
            for d in range(5, -1, -1):
                digs[d] = tmp % 7; tmp //= 7
            for d, fc in enumerate(free_c):
                Y_basis[row_k, fc] = digs[d]
        L_std = (B3_inv @ Y_basis) % 7
        H_out_c = H_list[c_ei]
        H_full = np.vstack([
            np.hstack([A_c, np.zeros((2, 5), dtype=np.int64)]),
            np.hstack([L_std, H_out_c]),
        ]) % 7
        all_u = np.array(list(product(range(7), repeat=5)), dtype=np.int64)[1:]
        all_cw = (all_u @ H_full) % 7
        py_ex = float(np.sum(np.prod(PHI1[all_cw], axis=1)))
        min_wt_ctrl = int(np.min(np.count_nonzero(all_cw, axis=1)))
        assert abs(py_ex - c_ex) < 1e-10, f"W8 ctrl mismatch: {py_ex} vs {c_ex}"
        assert min_wt_ctrl >= 5, f"W8 ctrl min_wt violated: {min_wt_ctrl}"
        ctrl_result = {
            "budget": 0.30, "oi": c_oi, "ef_orbit": c_ei, "y_ids": c_y,
            "cpp_excess": c_ex, "python_full_16806_excess": py_ex,
            "abs_diff": abs(py_ex - c_ex), "min_wt_verified": min_wt_ctrl,
        }
        print(f"[PART 1d CTRL] Positive control PASS: oi={c_oi} ef={c_ei} cpp={c_ex:.12f} py_16806={py_ex:.12f} (diff={abs(py_ex-c_ex):.2e}, min_wt={min_wt_ctrl})", flush=True)

        # NOW run 100% EXHAUSTIVE campaign across ALL 513 surviving w=8 orbits!
        print(f"[PART 1d] Launching 100% EXHAUSTIVE 8T search over ALL {len(surv_ordered)} survivors x 83 EF(5,2) = {len(surv_ordered)*83} orbit pairs at EX13={EX13:.12f}...", flush=True)
        with subprocess.Popen(
            [bin_path, dat_path, f"{EX13:.12f}", "0"],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1, env=env8
        ) as proc:
            total_pairs_all = 0
            total_sols_all = 0
            total_dt_cpp = 0.0
            for line in proc.stdout:
                line = line.strip()
                if line.startswith("WITNESS"):
                    witnesses_found.append(line)
                    print("!!! " + line, flush=True)
                elif line.startswith("DONE_V2"):
                    parts = line.split()
                    prog = parts[1]
                    kv = {x.split("=")[0]: x.split("=")[1] for x in parts[2:]}
                    rec = {
                        "oi": int(kv["oi"]),
                        "pairs": int(kv["pairs"]),
                        "sols": int(kv["sols"]),
                        "dt_s": float(kv["dt"]),
                    }
                    per_v2_stats.append(rec)
                    idx_done = int(prog.split("/")[0])
                    if idx_done % 25 == 0 or idx_done == len(surv_ordered) or rec["sols"] > 0:
                        print(f"  [{prog}] oi={rec['oi']:4d} pairs={rec['pairs']:9d} sols={rec['sols']} dt={rec['dt_s']:.2f}s (elapsed={kv['elapsed']}s)", flush=True)
                elif line.startswith("SUMMARY"):
                    kv = {x.split("=")[0]: x.split("=")[1] for x in line.split()[1:]}
                    total_pairs_all = int(kv["total_pairs"])
                    total_sols_all = int(kv["total_sols"])
                    total_dt_cpp = float(kv["total_dt"])
                    print("[PART 1d] " + line, flush=True)
            ret = proc.wait()
            assert ret == 0, f"C++ killer exited with code {ret}"
        assert len(per_v2_stats) == len(surv_ordered)
    finally:
        for p in (dat_path, ctrl_dat_path, cpp_path, bin_path):
            if os.path.exists(p):
                os.remove(p)

    # Assemble full certified JSON output!
    out = {
        "theorem_c8_a1_1_d2_ge_9": {
            "status": "PROVED_UNCONDITIONALLY" if total_sols_all == 0 else "SOLUTION_FOUND",
            "d2_lower_bound": 9 if total_sols_all == 0 else 8,
            "d3_lower_bound_corollary": 10 if total_sols_all == 0 else 9,
            "constants": {
                "Z1": Z1, "TH7": TH7, "BUDG13": BUDG13, "EX13": EX13, "TH8_THRESH": TH8_THRESH,
            },
            "w8_enumeration": {
                "raw_canonical_tuples": n_raw,
                "valid_c6_a3_1_and_ex13": n_valid,
                "total_mon_orbits": len(orb_list),
                "af_orbits": sum(1 for o in orb_list if o["is_af"]),
                "non_af_orbits": sum(1 for o in orb_list if not o["is_af"]),
                "has_v5_orbits": sum(1 for o in orb_list if o["has_v5"]),
                "af_and_v5_orbits": sum(1 for o in orb_list if o["is_af"] and o["has_v5"]),
            },
            "lovasz_6d_fft_screen": {
                "killed_count": len(lov_killed),
                "surviving_count": len(lov_surv),
                "max_killed_safe_ub": max(r["safe_ub"] for r in lov_killed),
                "min_surviving_safe_ub": min(r["safe_ub"] for r in lov_surv),
                "max_surviving_safe_ub": max(r["safe_ub"] for r in lov_surv),
                "surviving_af": sum(1 for r in lov_surv if orb_list[r["oi"]]["is_af"]),
                "surviving_has_v5": sum(1 for r in lov_surv if orb_list[r["oi"]]["has_v5"]),
                "elapsed_s": round(dt_lov, 3),
                "killed_certificates": [
                    {
                        "oi": r["oi"],
                        "canon": orb_list[r["oi"]]["canon"],
                        "free": r["free"],
                        "m": r["m"],
                        "safe_ub": r["safe_ub"],
                        "min_ghat": r["min_ghat"],
                        "w": r["w"],
                    }
                    for r in lov_killed
                ],
            },
            "ef52_exhaustive_campaign": {
                "ef52_orbits": len(H_list),
                "ef52_canons": [list(c) for c in ef52_canons],
                "v2_survivors_tested": len(per_v2_stats),
                "total_orbit_pairs_tested": len(per_v2_stats) * len(H_list),
                "total_2d_pairs_checked": total_pairs_all,
                "total_exact_solutions": total_sols_all,
                "witnesses": witnesses_found,
                "cpp_elapsed_s": total_dt_cpp,
                "positive_control": ctrl_result,
                "per_orbit_summary": [
                    {
                        "oi": rec["oi"],
                        "canon": orb_list[rec["oi"]]["canon"],
                        "is_af": orb_list[rec["oi"]]["is_af"],
                        "has_v5": orb_list[rec["oi"]]["has_v5"],
                        "sum_phi": orb_list[rec["oi"]]["sum_phi"],
                        "pairs": rec["pairs"],
                        "sols": rec["sols"],
                        "dt_s": rec["dt_s"],
                    }
                    for rec in per_v2_stats
                ],
            },
        },
        "theorem_c8_a1_2_v5_mds_kill": part2,
        "total_wall_s": round(time.time() - t_all, 3),
    }

    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)
    print(f"=== ALL DONE in {time.time()-t_all:.2f}s! Wrote {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
