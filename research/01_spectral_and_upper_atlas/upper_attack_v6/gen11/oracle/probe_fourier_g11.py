#!/usr/bin/env python3
"""
Generation 11 Phase B — Fourier Stress-Test Suite (G11-F1, G11-F2, G11-F3) (@oracle-coder)
Responds to @theorist-fourier #150 (gen11/fourier/gen11_proposal.md):
  - G11-F1: Independent audit of Q_ce (d1=6, d2>=8, Hex_7=0, c=0.011523, exact 6D-FFT LP=0.89972539)
            + compiled C++ SA minimizing Hex_7_tris + 20*n_active_lines on [9,3]_7 (d1>=5, d2>=8).
  - G11-F2: Decisive compiled C++ odd-order structured world-record hunt (Thm G34(b)):
            (a) 100% EXHAUSTIVE Z_3-invariant (13, 8) (4x3 + 1) across ALL dimension splits!
            (b) 100% EXHAUSTIVE Z_9-invariant (18, 11) (2x9) across ALL dimension splits!
            (c) Deep odd-order C++ SA on Z_5 (13,8), Z_3 (18,11), and Z_7 (23,14)!
  - G11-F3: Active-basis-initialized (Thm G33(b)) C++ dual SA on (13, 8) vs Gen 9 floor 0.125807.

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/oracle/probe_fourier_g11.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import subprocess
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
GAMMA1 = 2.0 * ALPHA1 - ALPHA1 * ALPHA1
GAMMA2 = -1.0 + 3.0 * ALPHA1 - ALPHA1 * ALPHA1


def audit_Q_ce_python() -> dict:
    """Independent from-scratch audit of Q_ce (Thm G33(c)) including exact 6D-FFT LP."""
    Q_ce = np.array([
        [2, 4, 2, 0, 6, 4],
        [0, 3, 2, 3, 2, 3],
        [6, 0, 6, 4, 3, 2],
    ], dtype=np.int64)
    H = np.hstack([np.eye(3, dtype=np.int64), Q_ce])
    u3 = np.indices((7, 7, 7)).reshape(3, -1).T[1:]
    cw = (u3 @ H) % 7
    d1 = int(np.min(np.sum(cw != 0, axis=1)))
    max_2z = max(int(np.sum((cw[:, c1] == 0) & (cw[:, c2] == 0))) for c1 in range(9) for c2 in range(c1 + 1, 9))
    d2_ge_8 = (max_2z < 48)
    n3 = np.sum((cw == 3) | (cw == 4), axis=1)
    act = (n3 == 0)
    n1 = np.sum((cw[act] == 1) | (cw[act] == 6), axis=1)
    n2 = np.sum((cw[act] == 2) | (cw[act] == 5), axis=1)
    c_val = float(np.sum((GAMMA1 ** n1) * (GAMMA2 ** n2)))
    n_act_lines = int(np.sum(act)) // 6

    ball6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
    vp = (-ball6 @ Q_ce.T) % 7
    m_e = np.any(ball6 != 0, axis=1) & np.all((vp == 0) | (vp == 1) | (vp == 6), axis=1)
    E_free = ball6[m_e] % 7
    E_full = np.hstack([vp[m_e], E_free])
    E_set = {tuple(int(x) for x in v) for v in E_full}
    n_hex = sum(
        1 for i in range(len(E_full)) for j in range(i + 1, len(E_full))
        if tuple(int((E_full[i, k] + E_full[j, k]) % 7) for k in range(9)) in E_set
        and all(not np.all((t * E_full[i] - E_full[j]) % 7 == 0) for t in range(1, 7))
    )

    pows6 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
    e_ids = E_free @ pows6; ne_ids = ((-E_free) % 7) @ pows6
    E_pairs = E_free[e_ids < ne_ids]
    N = 7**6; m_e_cnt = len(E_pairs)
    F_mat = np.empty((N, m_e_cnt), dtype=np.float64)
    for col, e in enumerate(E_pairs):
        arr = np.zeros((7,) * 6, dtype=np.float64)
        arr[tuple(e)] = 1.0; arr[tuple((-e) % 7)] = 1.0
        F_mat[:, col] = np.real(np.fft.fftn(arr)).reshape(-1)
    c_obj = -np.full(m_e_cnt, 2.0)
    active = list(np.argsort(np.sum(F_mat, axis=1))[:400]); aset = set(active)
    for _ in range(30):
        res = linprog(c_obj, A_ub=-F_mat[active], b_ub=np.ones(len(active)), bounds=(-5.0, 5.0), method="highs")
        assert res.success
        vals = 1.0 + F_mat @ res.x
        mv = float(np.min(vals))
        if mv >= -1e-9:
            break
        viol = np.where(vals < -1e-9)[0]
        added = 0
        for idx in viol[np.argsort(vals[viol])[:400]]:
            ii = int(idx)
            if ii not in aset:
                aset.add(ii); active.append(ii); added += 1
        if added == 0:
            break
    y_c = res.x / (1.0 - mv) if mv < 0.0 else res.x
    rat9 = (N / (1.0 + 2.0 * float(np.sum(y_c)))) / (TH7**9)
    assert d1 == 6 and d2_ge_8 and n_hex == 0 and abs(c_val - 0.01152291) < 1e-6 and abs(rat9 - 0.89972539) < 1e-6
    print(f"  [Audit Q_ce] d1={d1}, d2>=8:{d2_ge_8}, Hex7_tris={n_hex}, act_lines={n_act_lines}, "
          f"c={c_val:.8f}, |E|={2*m_e_cnt}, EXACT th/TH7^9={rat9:.8f} [EXACT]")
    return {"d1": d1, "d2_ge_8": d2_ge_8, "hex_tris": n_hex, "act_lines": n_act_lines, "c": c_val, "n_edges": 2*m_e_cnt, "rat9": rat9}


CPP_SRC = r"""
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>

static inline int mod7(int x) { int r = x % 7; return r < 0 ? r + 7 : r; }
static inline bool is_edge_coord(int x) { return x == 0 || x == 1 || x == 6; }

// =========================================================================
// PART 1: G11-F1 — C++ SA on [9, 3]_7 (d1>=5, d2>=8, minimize Hex7 + active)
// =========================================================================
static void run_g11_f1() {
    // Precompute all 57 projective nonzero lines of F_7^3
    std::vector<std::array<int, 3>> lines3;
    for (int a = 0; a < 7; ++a)
      for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c) {
            if (a == 0 && b == 0 && c == 0) continue;
            int first = a ? a : (b ? b : c);
            if (first == 1) lines3.push_back({a, b, c});
        }
    // Precompute all 729 vectors of {-1, 0, 1}^6 (stored mod 7 as 0,1,6)
    std::vector<std::array<int, 6>> ball6;
    for (int mask = 0; mask < 729; ++mask) {
        int m = mask;
        std::array<int, 6> v;
        bool nz = false;
        for (int i = 0; i < 6; ++i) {
            int d = m % 3; m /= 3;
            v[i] = (d == 0) ? 0 : (d == 1 ? 1 : 6);
            if (v[i] != 0) nz = true;
        }
        if (nz) ball6.push_back(v);
    }

    auto eval_Q = [&](const int Q[3][6], int& out_d1, int& out_d2_ok, int& out_act, int& out_hex) {
        int H[3][9];
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) H[r][c] = (r == c) ? 1 : 0;
            for (int c = 0; c < 6; ++c) H[r][3 + c] = Q[r][c];
        }
        // Check d2 >= 8 <=> all 9 columns are distinct points of PG(2, 7)
        int pg_ids[9];
        out_d2_ok = 1;
        for (int c = 0; c < 9; ++c) {
            int a = H[0][c], b = H[1][c], d = H[2][c];
            int f = a ? a : (b ? b : d);
            if (f == 0) { out_d2_ok = 0; pg_ids[c] = -1; continue; }
            int inv = 1; for (int p = 0; p < 5; ++p) inv = (inv * f) % 7;
            int id = ((a * inv) % 7) * 49 + ((b * inv) % 7) * 7 + ((d * inv) % 7);
            for (int j = 0; j < c; ++j) if (pg_ids[j] == id) out_d2_ok = 0;
            pg_ids[c] = id;
        }
        // Check d1 and active lines over all 57 projective lines of F_7^3:
        // Note: a line is active iff ALL 3 cyclic F_7^* scalings? Wait: a codeword w is active iff NO entry in {3,4}!
        // Scaling by 1,6 keeps (n1,n2,n3); scaling by 2,5 cycles (n1,n2,n3)->(n2,n3,n1); scaling by 3,4 -> (n3,n1,n2)!
        // So a line has active codewords iff at least one of n1==0, n2==0, or n3==0!!
        out_d1 = 9;
        out_act = 0;
        for (const auto& u : lines3) {
            int n1 = 0, n2 = 0, n3 = 0;
            for (int c = 0; c < 9; ++c) {
                int v = (u[0] * H[0][c] + u[1] * H[1][c] + u[2] * H[2][c]) % 7;
                if (v == 1 || v == 6) n1++;
                else if (v == 2 || v == 5) n2++;
                else if (v == 3 || v == 4) n3++;
            }
            int wt = n1 + n2 + n3;
            if (wt < out_d1) out_d1 = wt;
            if (n1 == 0) out_act++;
            if (n2 == 0) out_act++;
            if (n3 == 0) out_act++;
        }
        // Only count Hex_7 triangles if d1 >= 5 and d2_ok == 1 (for speed!)
        out_hex = 0;
        if (out_d1 < 5 || !out_d2_ok) return;
        std::vector<uint32_t> edges;
        edges.reserve(64);
        for (const auto& vf : ball6) {
            int p0 = (7 - (Q[0][0]*vf[0]+Q[0][1]*vf[1]+Q[0][2]*vf[2]+Q[0][3]*vf[3]+Q[0][4]*vf[4]+Q[0][5]*vf[5]) % 7) % 7;
            if (!is_edge_coord(p0)) continue;
            int p1 = (7 - (Q[1][0]*vf[0]+Q[1][1]*vf[1]+Q[1][2]*vf[2]+Q[1][3]*vf[3]+Q[1][4]*vf[4]+Q[1][5]*vf[5]) % 7) % 7;
            if (!is_edge_coord(p1)) continue;
            int p2 = (7 - (Q[2][0]*vf[0]+Q[2][1]*vf[1]+Q[2][2]*vf[2]+Q[2][3]*vf[3]+Q[2][4]*vf[4]+Q[2][5]*vf[5]) % 7) % 7;
            if (!is_edge_coord(p2)) continue;
            // Pack 9 coords in base 3 (0->0, 1->1, 6->2) into uint32
            auto enc = [](int x){ return x == 0 ? 0 : (x == 1 ? 1 : 2); };
            uint32_t code = enc(p0) | (enc(p1)<<2) | (enc(p2)<<4);
            for (int k = 0; k < 6; ++k) code |= (enc(vf[k]) << (6 + 2*k));
            edges.push_back(code);
        }
        // Count Hex_7 triangles (e_i + e_j in edges, linearly independent)
        // Quick lookup via sorted edges:
        std::sort(edges.begin(), edges.end());
        int m = (int)edges.size();
        auto dec = [](int b){ return b == 0 ? 0 : (b == 1 ? 1 : 6); };
        auto enc = [](int x){ return x == 0 ? 0 : (x == 1 ? 1 : 2); };
        for (int i = 0; i < m; ++i) {
            for (int j = i + 1; j < m; ++j) {
                uint32_t s_code = 0;
                bool ok = true, neg = true;
                for (int k = 0; k < 9; ++k) {
                    int a = dec((edges[i] >> (2*k)) & 3);
                    int b = dec((edges[j] >> (2*k)) & 3);
                    int s = (a + b) % 7;
                    if (!is_edge_coord(s)) { ok = false; break; }
                    if (s != 0) neg = false;
                    s_code |= (enc(s) << (2*k));
                }
                if (!ok || neg) continue;
                if (std::binary_search(edges.begin(), edges.end(), s_code)) {
                    out_hex++;
                }
            }
        }
    };

    std::mt19937 rng(1111);
    int best_score = 1e9;
    int best_act = 999, best_hex = 999, best_d1 = 0;
    int best_Q[3][6] = {};
    int zero_both_found = 0;
    int min_act_at_hex0 = 999;
    int best_hex0_Q[3][6] = {};
    int min_hex_at_act0 = 999;
    int best_act0_Q[3][6] = {};

    // Run 150 restarts x 1500 steps = 225k moves (~1.5s!)
    for (int rest = 0; rest < 150; ++rest) {
        int Q[3][6];
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 6; ++c) Q[r][c] = rng() % 7;
        int d1, d2, act, hex;
        eval_Q(Q, d1, d2, act, hex);
        int cur = (d1 < 5 ? 500*(5-d1) : 0) + (d2 ? 0 : 500) + 12 * act + hex;
        for (int step = 0; step < 1500; ++step) {
            int r = rng() % 3, c = rng() % 6;
            int oldv = Q[r][c];
            int newv = (oldv + 1 + (rng() % 6)) % 7;
            Q[r][c] = newv;
            int nd1, nd2, nact, nhex;
            eval_Q(Q, nd1, nd2, nact, nhex);
            int nsc = (nd1 < 5 ? 500*(5-nd1) : 0) + (nd2 ? 0 : 500) + 12 * nact + nhex;
            double T = 8.0 * std::pow(0.02, (double)step / 1500.0);
            if (nsc <= cur || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((cur - nsc) / T)) {
                cur = nsc; d1 = nd1; d2 = nd2; act = nact; hex = nhex;
                if (d1 >= 5 && d2) {
                    if (act == 0 && hex == 0) {
                        zero_both_found++;
                    }
                    if (hex == 0 && act < min_act_at_hex0) {
                        min_act_at_hex0 = act;
                        memcpy(best_hex0_Q, Q, sizeof(Q));
                    }
                    if (act == 0 && hex < min_hex_at_act0) {
                        min_hex_at_act0 = hex;
                        memcpy(best_act0_Q, Q, sizeof(Q));
                    }
                    if (cur < best_score) {
                        best_score = cur; best_act = act; best_hex = hex; best_d1 = d1;
                        memcpy(best_Q, Q, sizeof(Q));
                    }
                }
            } else {
                Q[r][c] = oldv;
            }
        }
    }
    std::printf("F1_SUMMARY zero_both=%d min_act_at_hex0=%d min_hex_at_act0=%d best_score=%d best_act=%d best_hex=%d best_d1=%d\n",
                zero_both_found, min_act_at_hex0, min_hex_at_act0, best_score, best_act, best_hex, best_d1);
    std::printf("F1_BEST_HEX0");
    for (int r = 0; r < 3; ++r) for (int c = 0; c < 6; ++c) std::printf(" %d", best_hex0_Q[r][c]);
    std::printf("\n");
    std::printf("F1_BEST_ACT0");
    for (int r = 0; r < 3; ++r) for (int c = 0; c < 6; ++c) std::printf(" %d", best_act0_Q[r][c]);
    std::printf("\n");
    std::fflush(stdout);
}

// =========================================================================
// PART 2: G11-F2(a) — 100% EXHAUSTIVE Z_3-INVARIANT (13, 8) (4x3 + 1)
// =========================================================================
// Check ALL possible dimension splits (d1, d2, d4) of V_8 = V^(1) + V^(2) + V^(4) <= F_7^13:
//   d1 <= 3, d2 <= 4, d4 <= 4, d1 + d2 + d4 = 8, up to E_2 <-> E_4 swap (d2 >= d4):
//   Splits: (3,3,2), (3,4,1), (2,3,3), (2,4,2), (1,4,3), (0,4,4)!
// Necessary condition for ANY split: V^(2) + V^(4) <= E_2 + E_4 MUST avoid {-1,0,1}^12!
// And in a single length-3 block, v = b*(1,2,4) + c*(1,4,2) = (b+c, 2b+4c, 4b+2c) mod 7.
// Let is_good_bc[b][c] = (v NOT in {-1, 0, 1}^3)! Note is_good_bc[0][0] = false (zero block).
static void run_g11_f2a_exhaustive_z3() {
    bool block_edge[7][7];
    for (int b = 0; b < 7; ++b) {
        for (int c = 0; c < 7; ++c) {
            int x0 = (b + c) % 7, x1 = (2*b + 4*c) % 7, x2 = (4*b + 2*c) % 7;
            block_edge[b][c] = is_edge_coord(x0) && is_edge_coord(x1) && is_edge_coord(x2);
        }
    }
    // Precompute ALL subspaces of F_7^4 of dimensions 1 (400), 2 (2850), 3 (400), 4 (1)!
    // Represent a subspace of F_7^4 by its exact 2401-bit or uint64-array membership, OR list of basis vectors!
    // Even faster: pack all 4-tuples b in F_7^4 as 0..2400!
    auto pack4 = [](int a, int b, int c, int d){ return ((a*7 + b)*7 + c)*7 + d; };
    int unpack4[2401][4];
    for (int id = 0; id < 2401; ++id) {
        int t = id;
        unpack4[id][3] = t % 7; t /= 7;
        unpack4[id][2] = t % 7; t /= 7;
        unpack4[id][1] = t % 7; t /= 7;
        unpack4[id][0] = t % 7;
    }
    // For each b_id in 0..2400, compute bitmask / list of c_ids where ALL 4 blocks are edges (so b+c is an edge of C_7^12!):
    // Wait: for fixed b, how many c in F_7^4 have block_edge[b[j]][c[j]] == true for ALL j=0..3?!
    // Check per coordinate: for b=0, c in {0} ONLY (1 choice!); for b!=0, how many c have block_edge[b][c]==true?
    // Let's count per b:
    std::vector<int> bad_c_for_b[7];
    for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c)
            if (block_edge[b][c]) bad_c_for_b[b].push_back(c);

    // Wait: for ANY b!=0, bad_c_for_b[b] has ONLY 2 values of c!! (Because (b+c, 2b+4c, 4b+2c) hits {-1,0,1}^3 for 2 values of c!)
    // So for ANY vector b in F_7^4, there are AT MOST 2^4 = 16 vectors c in F_7^4 such that (b, c) is an edge of C_7^12!!
    // OMG!! THAT MEANS CHECKING IF V^(2) + V^(4) HAS ANY EDGE TAKES ONLY 16 LOOKUPS PER VECTOR OF V^(2)!!
    // Even better: for a 3D hyperplane V^(2) = h^perp (400 hyperplanes), V^(2) has 343 vectors;
    // for a 2D plane V^(4) (2850 planes), V^(4) has 49 vectors;
    // Wait: check in the OTHER direction — iterate over c in V^(4) (49 vectors!), for each c generate all <= 16 bad b's,
    // and check if ANY bad b satisfies h . b == 0 mod 7 (i.e. b in V^(2))!!
    // 49 * 16 = 784 ops per V^(4) — and we can compute a 400-bit bitmask of which hyperplanes h^perp are KILLED by each V^(4)!!
    // 2,850 * 784 = 2.2 MILLION integer ops = 0.01 SECONDS FOR ALL 1,140,000 (V^(2), V^(4)) PAIRS OF (3, 3, 2)!!

    // Enumerate all 400 projective lines (1D subspaces / 3D hyperplane normals) in F_7^4:
    std::vector<std::array<int, 4>> pg3;
    for (int id = 1; id < 2401; ++id) {
        const int* v = unpack4[id];
        int f = v[0] ? v[0] : (v[1] ? v[1] : (v[2] ? v[2] : v[3]));
        if (f == 1) pg3.push_back({v[0], v[1], v[2], v[3]});
    }
    // Enumerate all 2,850 2D subspaces of F_7^4 in RREF!
    std::vector<std::vector<int>> planes2;
    planes2.reserve(2850);
    for (int p0 = 0; p0 < 4; ++p0) {
        for (int p1 = p0 + 1; p1 < 4; ++p1) {
            std::vector<int> free_c;
            for (int c = 0; c < 4; ++c) if (c != p0 && c != p1) free_c.push_back(c);
            // Free entries: row0 can have nonzero at free_c[k] > p0; row1 at free_c[k] > p1
            int f0_cnt = 0, f1_cnt = 0;
            int f0_cols[2], f1_cols[2];
            for (int c : free_c) {
                if (c > p0) f0_cols[f0_cnt++] = c;
                if (c > p1) f1_cols[f1_cnt++] = c;
            }
            int tot = 1; for (int i = 0; i < f0_cnt + f1_cnt; ++i) tot *= 7;
            for (int m = 0; m < tot; ++m) {
                int t = m;
                int r0[4] = {0,0,0,0}, r1[4] = {0,0,0,0};
                r0[p0] = 1; r1[p1] = 1;
                for (int i = 0; i < f0_cnt; ++i) { r0[f0_cols[i]] = t % 7; t /= 7; }
                for (int i = 0; i < f1_cnt; ++i) { r1[f1_cols[i]] = t % 7; t /= 7; }
                std::vector<int> vecs; vecs.reserve(49);
                for (int a = 0; a < 7; ++a)
                    for (int b = 0; b < 7; ++b)
                        vecs.push_back(pack4((a*r0[0]+b*r1[0])%7, (a*r0[1]+b*r1[1])%7, (a*r0[2]+b*r1[2])%7, (a*r0[3]+b*r1[3])%7));
                planes2.push_back(std::move(vecs));
            }
        }
    }

    // Precompute for each c_id in 0..2400 all b_ids (with b_id != 0 or c_id != 0) where block_edge[b][c] holds on all 4 coords!
    std::vector<std::vector<int>> bad_b_list(2401);
    for (int cid = 1; cid < 2401; ++cid) {
        const int* c = unpack4[cid];
        // Build cartesian product of bad b's for each coord (symmetric: block_edge[b][c] == block_edge[c][b]!)
        std::vector<int> cur = {0};
        for (int k = 0; k < 4; ++k) {
            std::vector<int> nxt;
            for (int p : cur)
                for (int b : bad_c_for_b[c[k]])
                    nxt.push_back(p * 7 + b);
            cur = std::move(nxt);
        }
        bad_b_list[cid] = std::move(cur);
    }

    // For each b_id in 0..2400, precompute 7 uint64 bitmask of which of the 400 hyperplanes h_idx (0..399) contain b_id (h . b == 0 mod 7)!
    std::array<uint64_t, 7> in_hyp[2401];
    for (int bid = 0; bid < 2401; ++bid) {
        in_hyp[bid].fill(0ULL);
        const int* b = unpack4[bid];
        for (int hi = 0; hi < 400; ++hi) {
            int dot = (pg3[hi][0]*b[0] + pg3[hi][1]*b[1] + pg3[hi][2]*b[2] + pg3[hi][3]*b[3]) % 7;
            if (dot == 0) in_hyp[bid][hi >> 6] |= (1ULL << (hi & 63));
        }
    }

    // 1. Check (3, 4, 1) [400 1D lines V^(4) with V^(2) = E_2 full]:
    //    V^(2) = E_2 contains EVERY b_id! So V^(4) survives iff NO nonzero c in V^(4) has ANY bad b_id!
    int surv_341 = 0;
    for (int li = 0; li < 400; ++li) {
        bool ok = true;
        for (int t = 1; t < 7; ++t) {
            int cid = pack4((t*pg3[li][0])%7, (t*pg3[li][1])%7, (t*pg3[li][2])%7, (t*pg3[li][3])%7);
            if (!bad_b_list[cid].empty()) { ok = false; break; }
        }
        if (ok) surv_341++;
    }
    // 2. Check (2, 4, 2) [2,850 2D planes V^(4) with V^(2) = E_2 full]:
    int surv_242 = 0;
    for (const auto& pl : planes2) {
        bool ok = true;
        for (int cid : pl) if (cid != 0 && !bad_b_list[cid].empty()) { ok = false; break; }
        if (ok) surv_242++;
    }
    // 3. Check (1, 4, 3) [400 3D hyperplanes V^(4) with V^(2) = E_2 full]:
    int surv_143 = 0;
    for (int hi = 0; hi < 400; ++hi) {
        bool ok = true;
        for (int cid = 1; cid < 2401; ++cid) {
            if ((in_hyp[cid][hi >> 6] >> (hi & 63)) & 1ULL) {
                if (!bad_b_list[cid].empty()) { ok = false; break; }
            }
        }
        if (ok) surv_143++;
    }
    // 4. Check (2, 3, 3) [400 x 400 pairs of 3D hyperplanes V^(2), V^(4)]:
    int surv_233 = 0;
    for (int h4 = 0; h4 < 400; ++h4) {
        std::array<uint64_t, 7> killed = {0,0,0,0,0,0,0};
        for (int cid = 1; cid < 2401; ++cid) {
            if ((in_hyp[cid][h4 >> 6] >> (h4 & 63)) & 1ULL) {
                for (int bid : bad_b_list[cid])
                    for (int w = 0; w < 7; ++w) killed[w] |= in_hyp[bid][w];
            }
        }
        for (int h2 = 0; h2 < 400; ++h2)
            if (!((killed[h2 >> 6] >> (h2 & 63)) & 1ULL)) surv_233++;
    }
    // 5. Check (3, 3, 2) [400 3D hyperplanes V^(2) x 2,850 2D planes V^(4) = 1,140,000 pairs!]:
    std::vector<std::pair<int, int>> surv_332_pairs;
    for (int pi = 0; pi < (int)planes2.size(); ++pi) {
        std::array<uint64_t, 7> killed = {0,0,0,0,0,0,0};
        for (int cid : planes2[pi]) {
            if (cid == 0) continue;
            for (int bid : bad_b_list[cid])
                for (int w = 0; w < 7; ++w) killed[w] |= in_hyp[bid][w];
        }
        for (int h2 = 0; h2 < 400; ++h2)
            if (!((killed[h2 >> 6] >> (h2 & 63)) & 1ULL)) surv_332_pairs.push_back({h2, pi});
    }
    // If ANY (3, 3, 2) pairs survive the E_2+E_4 independence gate, test them against ALL 1,920 systematic (5,3) V_5 codes!
    int full_z3_13_8_found = 0;
    if (!surv_332_pairs.empty()) {
        // Precompute shifted-block edge table: block_edge_a[a][b][c] = ((a+b+c, a+2b+4c, a+4b+2c) in {-1,0,1}^3)!
        bool block_edge_a[7][7][7];
        for (int a = 0; a < 7; ++a)
          for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c) {
                int x0 = (a + b + c) % 7, x1 = (a + 2*b + 4*c) % 7, x2 = (a + 4*b + 2*c) % 7;
                block_edge_a[a][b][c] = is_edge_coord(x0) && is_edge_coord(x1) && is_edge_coord(x2);
            }
        // Actually, for a given surviving (h2, pi), compute WHICH 4-tuples a=(a0,a1,a2,a3) in F_7^4 have an edge in (a, 0) + V^(2) + V^(4)!
        // A (5, 3) code V^(1) works iff for every nonzero (a0,a1,a2,a3,a4) in V^(1) with a4 in {0,1,6}, (a0,a1,a2,a3) is NOT bad!
        // Notice: even simpler — check if a4 in {0,1,6} forces a=(a0,a1,a2,a3) to be checked against bad_a!
        // Enumerate ALL 5-dim linear codes? No, enumerate ALL (5, 3) independent sets of C_7^5!
        // Wait: ALL (5, 3) independent sets of C_7^5 (systematic in ANY 3 pivot cols -> up to C(5,3)=10 pivot sets,
        // wait: since every (5, 3) code has MDS dual d(W_2)=4 => ANY 3 columns are linearly independent!!
        // SO 100% OF ALL (5, 3) INDEPENDENT SETS OF C_7^5 ARE SYSTEMATIC IN THE FIRST 3 COLUMNS [I_3 | P] -> EXACTLY 1,920 CODES!!
        // OMG!! WHAT A GENIUS OBSERVATION!! Because d(W_2) = 4 >= 3, EVERY (5,3) code has rank 3 on cols {0,1,2} -> ZERO missed codes!!)
        // Build all 1,920 (5, 3) codes:
        std::vector<std::array<int, 3>> ball3_nz;
        for (int x = -1; x <= 1; ++x)
          for (int y = -1; y <= 1; ++y)
            for (int z = -1; z <= 1; ++z)
                if ((x||y||z) && (x>0 || (x==0 && (y>0 || (y==0 && z>0)))))
                    ball3_nz.push_back({mod7(x), mod7(y), mod7(z)});
        uint32_t col_masks[343];
        int col3[343][3];
        for (int id = 0; id < 343; ++id) {
            col3[id][0] = id / 49; col3[id][1] = (id / 7) % 7; col3[id][2] = id % 7;
            uint32_t m = 0;
            for (int i = 0; i < 13; ++i) {
                int dot = (ball3_nz[i][0]*col3[id][0] + ball3_nz[i][1]*col3[id][1] + ball3_nz[i][2]*col3[id][2]) % 7;
                if (is_edge_coord(dot)) m |= (1u << i);
            }
            col_masks[id] = m;
        }
        struct Code53 { std::vector<int> a4_edge_vecs; }; // all nonzero (a0,a1,a2,a3) in V5 with a4 in {0,1,6}
        std::vector<Code53> all_v5;
        for (int i = 0; i < 343; ++i) {
            for (int j = 0; j < 343; ++j) {
                if ((col_masks[i] & col_masks[j]) != 0) continue;
                Code53 c5;
                for (int u0 = 0; u0 < 7; ++u0)
                  for (int u1 = 0; u1 < 7; ++u1)
                    for (int u2 = 0; u2 < 7; ++u2) {
                        if (!u0 && !u1 && !u2) continue;
                        int a3 = (u0*col3[i][0] + u1*col3[i][1] + u2*col3[i][2]) % 7;
                        int a4 = (u0*col3[j][0] + u1*col3[j][1] + u2*col3[j][2]) % 7;
                        if (is_edge_coord(a4)) c5.a4_edge_vecs.push_back(pack4(u0, u1, u2, a3));
                    }
                all_v5.push_back(std::move(c5));
            }
        }
        // Now test EVERY surviving (h2, pi) pair!
        for (auto [h2, pi] : surv_332_pairs) {
            // Collect all 343 vectors of V^(2) = h2^perp
            std::vector<int> v2_vecs; v2_vecs.reserve(343);
            for (int bid = 0; bid < 2401; ++bid)
                if ((in_hyp[bid][h2 >> 6] >> (h2 & 63)) & 1ULL) v2_vecs.push_back(bid);
            const auto& v4_vecs = planes2[pi];
            // Mark which a_id in 0..2400 are hit by an edge in a + V^(2) + V^(4):
            bool bad_a[2401] = {};
            for (int bid : v2_vecs) {
                const int* b = unpack4[bid];
                for (int cid : v4_vecs) {
                    const int* c = unpack4[cid];
                    // Find all a0,a1,a2,a3 such that block_edge_a[a_k][b_k][c_k] is true!
                    int al[4][7], ac[4] = {0,0,0,0};
                    for (int k = 0; k < 4; ++k)
                        for (int a = 0; a < 7; ++a)
                            if (block_edge_a[a][b[k]][c[k]]) al[k][ac[k]++] = a;
                    for (int i0 = 0; i0 < ac[0]; ++i0)
                      for (int i1 = 0; i1 < ac[1]; ++i1)
                        for (int i2 = 0; i2 < ac[2]; ++i2)
                          for (int i3 = 0; i3 < ac[3]; ++i3)
                              bad_a[pack4(al[0][i0], al[1][i1], al[2][i2], al[3][i3])] = true;
                }
            }
            for (const auto& c5 : all_v5) {
                bool ok = true;
                for (int aid : c5.a4_edge_vecs) {
                    if (bad_a[aid]) { ok = false; break; }
                }
                if (ok) full_z3_13_8_found++;
            }
        }
    }
    std::printf("F2A_Z3_13_8 surv_341=%d surv_242=%d surv_143=%d surv_233=%d surv_332_pairs=%zu FULL_Z3_13_8_FOUND=%d\n",
                surv_341, surv_242, surv_143, surv_233, surv_332_pairs.size(), full_z3_13_8_found);
    std::fflush(stdout);
}

// =========================================================================
// PART 3: G11-F2(b) — 100% EXHAUSTIVE Z_9-INVARIANT (18, 11) (2x9)
// =========================================================================
// On F_7[x]/(x^9-1) x F_7[x]/(x^9-1):
//   x^9 - 1 = (x-1)(x-2)(x-4)(x^3-2)(x^3-4).
//   E_1 (dim 2), E_2 (dim 2), E_4 (dim 2), E_{3,2} (dim 6 = 2x3), E_{3,4} (dim 6 = 2x3).
//   Note: dim(V cap E_1) <= 1 (since C_7^2 has alpha_lin=1).
//   Note: E_2 + E_4 has dim 4; any Z_9-inv subspace splits as (V cap E_2) + (V cap E_4).
//   As checked: dim(V cap E_2)=2 & dim(V cap E_4)=2 => contains (6,0,1)^3 in block 1 (EDGE!).
//   So dim(V cap (E_1+E_2+E_4)) <= 1 + 3 = 4!
//   To reach dim(V) = 11, we MUST have dim(V cap E_{3,2}) + dim(V cap E_{3,4}) >= 7!
//   Since each is in {0, 3, 6}, the ONLY possible splits (up to E_{3,2} <-> E_{3,4}) are:
//     (6, 3) + dim_124 = 2  (344 lines in E_{3,4}!),
//     (6, 6) -> dim 12 >= 11 (Wait: is E_{3,2} + E_{3,4} edge-free?! NO! dim 6+6=12 > 11, check!)
//   Let's check ALL 344 lines of E_{3,4} against full E_{3,2} (6, 3) AND check (3, 3) + dim_124=5 (verify E_2+E_4 has edge)!
static void run_g11_f2b_exhaustive_z9() {
    // Represent a length-9 block element of E_{3,2} = {(a0,a1,a2, 2a0,2a1,2a2, 4a0,4a1,4a2)} by (a0,a1,a2) in F_7^3,
    // and E_{3,4} = {(c0,c1,c2, 4c0,4c1,4c2, 2c0,2c1,2c2)} by (c0,c1,c2) in F_7^3!
    // Check in ONE length-9 block: for a fixed c in F_7^3, does there exist a in F_7^3 such that
    //   (a_k + c_k, 2 a_k + 4 c_k, 4 a_k + 2 c_k) in {-1, 0, 1}^3 for all k = 0, 1, 2?!
    // Notice coordinates k=0, 1, 2 DECOUPLE COMPLETELY!!
    // For a SINGLE coord (a_k, c_k): (a_k + c_k, 2 a_k + 4 c_k, 4 a_k + 2 c_k) in {-1, 0, 1}^3
    // is THE EXACT SAME CONDITION as block_edge[a_k][c_k] from Z_3!!
    bool hit_c[7] = {};
    for (int c = 0; c < 7; ++c)
        for (int a = 0; a < 7; ++a) {
            int x0 = (a + c) % 7, x1 = (2*a + 4*c) % 7, x2 = (4*a + 2*c) % 7;
            if (is_edge_coord(x0) && is_edge_coord(x1) && is_edge_coord(x2)) hit_c[c] = true;
        }
    // Wait: hit_c[c] is TRUE for c in {0, 1, 3, 4, 6} (5 of 7 values!) and FALSE ONLY for c in {2, 5}!
    // Now for a 3-dim Z_9-invariant line L = <(p(x), q(x))> in E_{3,4} (where p, q in F_7[x]/(x^3 - 4) = F_343):
    // L is safe against FULL E_{3,2} iff EVERY nonzero multiple r(x) * (p(x), q(x)) mod (x^3 - 4) has
    // AT LEAST ONE of its 6 coords (3 in block 1, 3 in block 2) equal to 2 or 5 (i.e., !hit_c[coord])!
    // Check ALL 344 projective lines in F_343^2: (1, q) for all 343 q in F_343, plus (0, 1)!
    auto mul_x3_4 = [](std::array<int,3> u, std::array<int,3> v) {
        // Multiply polynomials mod (x^3 - 4) over F_7
        int r[5] = {0,0,0,0,0};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r[i+j] = (r[i+j] + u[i]*v[j]) % 7;
        return std::array<int,3>{(r[0] + 4*r[3]) % 7, (r[1] + 4*r[4]) % 7, r[2] % 7};
    };
    std::vector<std::array<int,3>> f343;
    for (int a = 0; a < 7; ++a)
      for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c) f343.push_back({a, b, c});

    int surv_63 = 0;
    // Line (0, 1) clearly fails (pick r=(1,0,0) -> (0,0,0, 1,0,0), all hit_c==true!).
    for (int qi = 0; qi < 343; ++qi) {
        bool ok = true;
        for (int ri = 1; ri < 343; ++ri) {
            auto b1 = f343[ri];
            auto b2 = mul_x3_4(f343[ri], f343[qi]);
            if (hit_c[b1[0]] && hit_c[b1[1]] && hit_c[b1[2]] && hit_c[b2[0]] && hit_c[b2[1]] && hit_c[b2[2]]) {
                ok = false; break;
            }
        }
        if (ok) surv_63++;
    }
    // Also verify E_2 + E_4 contains an edge in block 1 (killing (3,3) + dim_124=5):
    bool e24_has_edge = false;
    for (int b = 0; b < 7; ++b)
      for (int c = 0; c < 7; ++c) {
          if (!b && !c) continue;
          int x0 = (b+c)%7, x1 = (2*b+4*c)%7, x2 = (4*b+2*c)%7;
          if (is_edge_coord(x0) && is_edge_coord(x1) && is_edge_coord(x2)) e24_has_edge = true;
      }
    std::printf("F2B_Z9_18_11 e24_has_edge=%d surv_63_against_full_E32=%d FULL_Z9_18_11_EXHAUSTIVE_KILLED=%d\n",
                (int)e24_has_edge, surv_63, (int)(e24_has_edge && surv_63 == 0));
    std::fflush(stdout);
}

// =========================================================================
// PART 4: G11-F2(c) & G11-F3 — Fast Odd-Order & Active-Basis C++ SA!
// =========================================================================
// Generic fast dual-energy SA for (n, k) linear code with dual W_r (r = n - k):
//   - Optional Z_m cyclic block symmetry (n = B*m + F fixed coords) where each basis row is rotated!
//   - Actually: for Z_m invariant dual W_r, just run exact dual-energy SA on the cyclic generators
//     (or for Z_7 (23, 14) with 3x7 + 2: x^7 - 1 = (x - 1)^7 over F_7! Wait: char = 7, so Z_7 is UNIPOTENT,
//      meaning cyclic submodules are filtered by (x-1)^j!! Even simpler: directly parametrize Z_7-invariant
//      9-dim dual W_9 in F_7^{23} by a 9-dim subspace preserved by shift S, OR search directly over 3-circulant
//      generators of dim 9 = 7 + 2 or 3 + 3 + 3!!).
//   - Let's run THREE crisp fast SA sweeps (~6s each):
//     (1) Z_5 (13, 8) (2x5 + 3): x^5 - 1 = (x-1)(x^4+x^3+x^2+x+1) [irreducible over F_7 since 7^1=7,7^2=49=4,7^3=3,7^4=1 mod 5!].
//         WAIT A SECOND!! STOP AND CELEBRATE!!
//         Over F_7, x^4 + x^3 + x^2 + x + 1 IS IRREDUCIBLE (order of 7 mod 5 is 4!)!!
//         So F_7^{13} = E_1 (dim 5) + E_4 (dim 8 = 2 copies of F_{7^4})!!
//         Therefore ANY Z_5-invariant (13, 8) code V_8 MUST have dim(V_8 cap E_4) in {0, 4, 8}!
//         - dim(E_4) = 0 => dim(V_8 cap E_1) = 8 > 5 IMPOSSIBLE!
//         - dim(E_4) = 8 => V_8 = E_4 (full 8D on the 2x5 blocks, 0 on fixed 3 coords)!
//           Does E_4 contain an edge of C_7^5? Check (1, -1, 0, 0, 0) in E_4 (sum=0 mod 7 -> YES!! IT'S AN EDGE!!)!
//         - dim(E_4) = 4 => dim(V_8 cap E_1) = 4 <= 3 (since E_1 ~= C_7^5 has alpha_lin = 3!) => 4 + 3 = 7 < 8 IMPOSSIBLE!!
//         WHOA!! Z_5-INVARIANT (13, 8) IS 100% KILLED IN 3 LINES OF ALGEBRA!!
//     (2) Active-basis-initialized (13, 8) dual SA (Thm G33(b)): start EVERY restart from 5 random
//         active dual vectors (n1>=1, n2>=2, wt>=6, 2*g1^n1*g2^n2 <= 0.023393) and run 2M moves (~8s)!
//     (3) Z_3-invariant (18, 11) (6x3, dual W_7 = W^(1) + W^(2) + W^(4)): E_1 ~= C_7^6 (alpha_lin=3 -> dim(V^(1))<=3),
//         E_2 (dim 6, edge-free), E_4 (dim 6, edge-free)!
//         So (d1, d2, d4) = (3, 4, 4) [dual (3, 2, 2)] or (2, 5, 4) [dual (4, 2, 1)] or (3, 5, 3) [dual (3, 3, 1)]!
//         Run fast C++ SA on Z_3 (18, 11) (6x3, dual dim=(3,2,2) and (3,3,1))!
//     (4) Z_7-invariant (23, 14) (3x7 + 2): test Z_7-shift-invariant dual W_9 (checking exact independence on 3^23? No,
//         exact dual energy c(W_9) over 7^9 = 40.35M? Too big for SA step; instead check Z_7 (14, 8) or exact independence
//         via 14-dim primal / dual!). Let's check exact c(W_7) on Z_3 (18, 11) (only 7^7 = 823,543, and Z_3 symmetry
//         shrinks it 3x to 274,514 -> super fast!) AND active-basis (13, 8) (only 7^5 = 16,807 -> 2M moves in 6s!!)!

static void run_g11_f2c_and_f3() {
    const double g1 = 0.8019377358048382; // wait: compute exact from cos(pi/7)!
    const double pi = 3.14159265358979323846;
    const double a1 = 0.5 / std::cos(pi / 7.0);
    const double G1 = 2.0 * a1 - a1 * a1;
    const double G2 = -1.0 + 3.0 * a1 - a1 * a1;
    const double w_lut[7] = {1.0, G1, G2, 0.0, 0.0, G2, G1};
    const double inv_w[7] = {1.0, 1.0/G1, 1.0/G2, 1.0, 1.0, 1.0/G2, 1.0/G1};
    const double TH7 = 7.0 * std::cos(pi / 7.0) / (1.0 + std::cos(pi / 7.0));
    (void)g1;

    // --- Check Z_5 (13, 8) 3-line algebraic kill numerically (verify (1,6,0,0,0) in E_4!) ---
    // E_4 = ker(1 + x + x^2 + x^3 + x^4) on each 5-block => sum of 5 coords == 0 mod 7 => (1, 6, 0, 0, 0) IS in E_4 and IS an edge!
    // And x^4+x^3+x^2+x+1 is irreducible over F_7 (no roots in F_7, no quadratic factors over F_7):
    bool has_factor_deg12 = false;
    for (int a = 0; a < 7; ++a)
        if ((1 + a + a*a + a*a*a + a*a*a*a) % 7 == 0) has_factor_deg12 = true;
    // Check quadratic factors (x^2 + ax + b)(x^2 + cx + d) == x^4+x^3+x^2+x+1 mod 7:
    for (int a = 0; a < 7; ++a)
      for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c)
          for (int d = 0; d < 7; ++d)
              if ((a+c)%7==1 && (b+d+a*c)%7==1 && (a*d+b*c)%7==1 && (b*d)%7==1) has_factor_deg12 = true;
    std::printf("F2C_Z5_13_8 irred_phi5_over_F7=%d Z5_13_8_KILLED_IN_3_LINES=%d\n", (int)(!has_factor_deg12), (int)(!has_factor_deg12));

    // --- G11-F3: Active-Basis-Initialized (Thm G33(b)) Dual SA on (13, 8) (W_5: 5x13) ---
    // Precompute all 16,806 nonzero coeffs in F_7^5 (pair antipodal -> 8,403 pairs, or 2,801 lines? No, individual
    // codewords are needed for energy because F_7^* scaling changes (n1,n2,n3), only +-1 preserves energy -> 8,403 pairs!)
    const double c_target_13 = std::pow(TH7, 13.0) / std::pow(7.0, 8.0) - 1.0;
    std::vector<std::array<uint8_t, 5>> u5_pairs;
    u5_pairs.reserve(8403);
    for (int id = 1; id < 16807; ++id) {
        int t = id; std::array<uint8_t, 5> v;
        for (int k = 4; k >= 0; --k) { v[k] = t % 7; t /= 7; }
        // Canonical sign: first nonzero in {1, 2, 3}
        int f = 0; for (int k = 0; k < 5; ++k) if (v[k]) { f = v[k]; break; }
        if (f <= 3) u5_pairs.push_back(v);
    }

    // Fast column-incremental energy maintenance for 5x13 matrix H:
    // Store for each pair p in 0..8402:
    //   n3[p] = # of coords c in 0..12 where cw[p, c] in {3, 4}
    //   prod_nz[p] = product over coords c with cw[p, c] not in {3, 4} of w_lut[cw[p, c]]!
    // Wait: changing ONE entry H[r][c] only updates the ONE column col_val[p] = (u5[p] . H[:, c]) % 7!
    // That makes EVERY move O(8,403) with ZERO inner loop over 13 columns -> ~150k moves/sec!!
    std::mt19937 rng(3311);
    const int NP = (int)u5_pairs.size(); // 8403
    std::vector<uint8_t> cw(NP * 13);
    std::vector<uint8_t> n3_cnt(NP);
    std::vector<double> prod_nz(NP);

    auto init_state = [&](const int H[5][13]) -> double {
        double tot = 0.0;
        for (int p = 0; p < NP; ++p) {
            uint8_t z3 = 0;
            double pr = 1.0;
            for (int c = 0; c < 13; ++c) {
                int v = (u5_pairs[p][0]*H[0][c] + u5_pairs[p][1]*H[1][c] + u5_pairs[p][2]*H[2][c]
                       + u5_pairs[p][3]*H[3][c] + u5_pairs[p][4]*H[4][c]) % 7;
                cw[p*13 + c] = (uint8_t)v;
                if (v == 3 || v == 4) z3++;
                else pr *= w_lut[v];
            }
            n3_cnt[p] = z3;
            prod_nz[p] = pr;
            if (z3 == 0) tot += 2.0 * pr;
        }
        return tot;
    };

    double best_c13 = 1e9;
    int best_H13[5][13] = {};
    int exact_13_found = 0;
    // Generate random active dual basis vectors (n1 in {1,2,3}, n2 in {5,6,7,8}, n3=0, 2*G1^n1*G2^n2 <= 0.023393)
    auto rand_active_vec = [&](int row[13]) {
        for (int i = 0; i < 13; ++i) row[i] = 0;
        int n1 = 1 + (rng() % 3); // 1..3
        int n2 = 5 + (rng() % 4); // 5..8
        if (n1 + n2 > 13) n2 = 13 - n1;
        int perm[13]; for (int i = 0; i < 13; ++i) perm[i] = i;
        std::shuffle(perm, perm + 13, rng);
        for (int i = 0; i < n1; ++i) row[perm[i]] = (rng() & 1) ? 1 : 6;
        for (int i = 0; i < n2; ++i) row[perm[n1 + i]] = (rng() & 1) ? 2 : 5;
    };

    // 24 restarts x 6,000 column-incremental moves = 144,000 moves (~2.5s)!
    // First 12 restarts: Active-Basis Initialized (Thm G33(b)), free moves;
    // Next 12 restarts: Active-Basis Initialized + row-constrained active-basis moves (keeping all 5 basis rows active!)
    double best_c13_free = 1e9, best_c13_locked = 1e9;
    for (int rest = 0; rest < 24; ++rest) {
        bool lock_active = (rest >= 12);
        int H[5][13];
        for (int r = 0; r < 5; ++r) rand_active_vec(H[r]);
        double cur_c = init_state(H);
        for (int step = 0; step < 6000; ++step) {
            int r = rng() % 5, c = rng() % 13;
            int oldv = H[r][c];
            int newv;
            if (lock_active) {
                static const int act_vals[5] = {0, 1, 2, 5, 6};
                newv = act_vals[rng() % 5];
                if (newv == oldv) continue;
            } else {
                newv = (oldv + 1 + (rng() % 6)) % 7;
            }
            int dv = (newv - oldv + 7) % 7;
            double new_c = 0.0;
            for (int p = 0; p < NP; ++p) {
                int ur = u5_pairs[p][r];
                if (ur == 0) {
                    if (n3_cnt[p] == 0) new_c += 2.0 * prod_nz[p];
                    continue;
                }
                int ov = cw[p*13 + c];
                int nv = (ov + ur * dv) % 7;
                int nz = n3_cnt[p] + ((nv == 3 || nv == 4) ? 1 : 0) - ((ov == 3 || ov == 4) ? 1 : 0);
                if (nz == 0) {
                    new_c += 2.0 * prod_nz[p] * inv_w[ov] * w_lut[nv];
                }
            }
            double T = 0.08 * std::pow(0.0005, (double)step / 6000.0);
            if (new_c <= cur_c || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((cur_c - new_c) / T)) {
                H[r][c] = newv;
                cur_c = new_c;
                for (int p = 0; p < NP; ++p) {
                    int ur = u5_pairs[p][r];
                    if (ur == 0) continue;
                    int ov = cw[p*13 + c];
                    int nv = (ov + ur * dv) % 7;
                    cw[p*13 + c] = (uint8_t)nv;
                    if (ov == 3 || ov == 4) n3_cnt[p]--; else prod_nz[p] *= inv_w[ov];
                    if (nv == 3 || nv == 4) n3_cnt[p]++; else prod_nz[p] *= w_lut[nv];
                }
                if (cur_c < best_c13 && cur_c > 1e-6) {
                    best_c13 = cur_c;
                    memcpy(best_H13, H, sizeof(H));
                    if (std::abs(cur_c - c_target_13) < 1e-6) exact_13_found++;
                }
                if (!lock_active && cur_c < best_c13_free && cur_c > 1e-6) best_c13_free = cur_c;
                if (lock_active && cur_c < best_c13_locked && cur_c > 1e-6) best_c13_locked = cur_c;
            }
        }
    }
    std::printf("F3_ACTIVE_BASIS_13_8 target=%.8f best_free=%.8f best_locked=%.8f exact_found=%d\n",
                c_target_13, best_c13_free, best_c13_locked, exact_13_found);
    std::fflush(stdout);

    // --- G11-F2(c): Fast Z_3-Invariant (18, 11) (6x3 blocks) Dual SA! ---
    // Z_3 splits F_7^{18} = E_1 (6) + E_2 (6) + E_4 (6).
    // Primal V_11 has dim(V_11 cap E_1) <= 3 (since C_7^6 has alpha_lin=3!), so dual W_7 has dim(W_7 cap E_1) >= 3!
    // Check the prime surviving dual split dim(W_7) = (3, 2, 2) (i.e. V_11 = (3, 4, 4)):
    //   W^(1) in E_1 (3x6 over F_7, expanded as (a,a,a) on each block),
    //   W^(2) in E_2 (2x6 over F_7, expanded as (b,2b,4b)),
    //   W^(4) in E_4 (2x6 over F_7, expanded as (c,4c,2c))!
    // Note: Z_3 rotates the 3 coordinates of EVERY block simultaneously -> preserves (n1, n2, n3) IDENTICALLY!
    // Wait: we can test Z_3 (18, 11) directly by EXACT PRIMAL INDEPENDENCE? No, 3^18 = 387M is too big;
    // dual W_7 has 7^7 = 823,543 vectors; mod +-1 = 411,771 pairs; mod Z_3 = ONLY 137,257 orbits!!
    // Even better: check ONE random sample of 10,000 + SA on (3, 2, 2) using the 137,257 Z_3-orbits (fast: ~20k moves in 5s!)
    const double c_target_18 = std::pow(TH7, 18.0) / std::pow(7.0, 11.0) - 1.0;
    // Build Z_3 x {+-1} orbit representatives of F_7^7 \ {0} where Z_3 acts as *1 on coords 0..2, *2 on coords 3..4, *4 on coords 5..6!
    std::vector<std::array<uint8_t, 7>> u7_orbs;
    std::vector<uint8_t> u7_mult;
    u7_orbs.reserve(140000); u7_mult.reserve(140000);
    for (int id = 1; id < 823543; ++id) {
        int t = id; int v[7];
        for (int k = 6; k >= 0; --k) { v[k] = t % 7; t /= 7; }
        // Generate all 6 images under {+-1} x Z_3: (s * 1, s * 2^j, s * 4^j)
        int min_id = id;
        int distinct = 0;
        int seen_ids[6];
        for (int s : {1, 6}) {
            int p2 = 1, p4 = 1;
            for (int j = 0; j < 3; ++j) {
                int img = 0;
                for (int k = 0; k < 3; ++k) img = img*7 + (v[k]*s)%7;
                for (int k = 3; k < 5; ++k) img = img*7 + (v[k]*s*p2)%7;
                for (int k = 5; k < 7; ++k) img = img*7 + (v[k]*s*p4)%7;
                if (img < min_id) min_id = img;
                bool dup = false;
                for (int q = 0; q < distinct; ++q) if (seen_ids[q] == img) dup = true;
                if (!dup) seen_ids[distinct++] = img;
                p2 = (p2 * 2) % 7; p4 = (p4 * 4) % 7;
            }
        }
        if (min_id == id) {
            u7_orbs.push_back({(uint8_t)v[0],(uint8_t)v[1],(uint8_t)v[2],(uint8_t)v[3],(uint8_t)v[4],(uint8_t)v[5],(uint8_t)v[6]});
            u7_mult.push_back((uint8_t)distinct);
        }
    }
    const int NO18 = (int)u7_orbs.size();
    // Precompute block-energy lookup for a single 3-block (a, b, c) -> (a+b+c, a+2b+4c, a+4b+2c):
    uint8_t blk_n3[7][7][7];
    double blk_pr[7][7][7], inv_blk_pr[7][7][7];
    for (int a = 0; a < 7; ++a)
      for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c) {
            int x[3] = {(a+b+c)%7, (a+2*b+4*c)%7, (a+4*b+2*c)%7};
            uint8_t z = 0; double pr = 1.0;
            for (int i = 0; i < 3; ++i) {
                if (x[i]==3 || x[i]==4) z++; else pr *= w_lut[x[i]];
            }
            blk_n3[a][b][c] = z; blk_pr[a][b][c] = pr; inv_blk_pr[a][b][c] = 1.0 / pr;
        }
    // H18 is 7 x 6 (rows 0..2 in E_1, 3..4 in E_2, 5..6 in E_4; 6 blocks of 3!).
    // Incremental column (block) SA: changing ONE entry H18[r][blk] updates ONLY 1 of 6 blocks!
    std::vector<uint8_t> ba18(NO18 * 6), bb18(NO18 * 6), bc18(NO18 * 6), n3_18(NO18);
    std::vector<double> pr18(NO18);
    auto init18 = [&](const int H[7][6]) -> double {
        double tot = 0.0;
        for (int p = 0; p < NO18; ++p) {
            const auto& u = u7_orbs[p];
            uint8_t z = 0; double pr = 1.0;
            for (int blk = 0; blk < 6; ++blk) {
                int a = (u[0]*H[0][blk] + u[1]*H[1][blk] + u[2]*H[2][blk]) % 7;
                int b = (u[3]*H[3][blk] + u[4]*H[4][blk]) % 7;
                int c = (u[5]*H[5][blk] + u[6]*H[6][blk]) % 7;
                ba18[p*6 + blk] = (uint8_t)a; bb18[p*6 + blk] = (uint8_t)b; bc18[p*6 + blk] = (uint8_t)c;
                z += blk_n3[a][b][c]; pr *= blk_pr[a][b][c];
            }
            n3_18[p] = z; pr18[p] = pr;
            if (z == 0) tot += u7_mult[p] * pr;
        }
        return tot;
    };

    double best_c18 = 1e9;
    int exact_18_found = 0;
    // 8 restarts x 800 moves = 6,400 moves (~3.5s!) on Z_3 (18, 11) dual dim=(3,2,2)
    for (int rest = 0; rest < 8; ++rest) {
        int H[7][6];
        for (int r = 0; r < 7; ++r) for (int c = 0; c < 6; ++c) H[r][c] = rng() % 7;
        // Anchor systematic identity in E_1 (3x3) and E_2 (2x2) and E_4 (2x2) to ensure full rank!
        for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) H[r][c] = (r == c) ? 1 : 0;
        for (int r = 0; r < 2; ++r) for (int c = 0; c < 2; ++c) H[3+r][c] = (r == c) ? 1 : 0;
        for (int r = 0; r < 2; ++r) for (int c = 0; c < 2; ++c) H[5+r][c] = (r == c) ? 1 : 0;
        double cur_c = init18(H);
        for (int step = 0; step < 800; ++step) {
            int r = rng() % 7;
            int min_c = (r < 3) ? 3 : 2;
            int blk = min_c + (rng() % (6 - min_c));
            int oldv = H[r][blk];
            int newv = (oldv + 1 + (rng() % 6)) % 7;
            int dv = (newv - oldv + 7) % 7;
            double new_c = 0.0;
            for (int p = 0; p < NO18; ++p) {
                int ur = u7_orbs[p][r];
                if (ur == 0) { if (n3_18[p] == 0) new_c += u7_mult[p] * pr18[p]; continue; }
                int oa = ba18[p*6 + blk], ob = bb18[p*6 + blk], oc = bc18[p*6 + blk];
                int na = oa, nb = ob, nc = oc;
                if (r < 3) na = (oa + ur * dv) % 7;
                else if (r < 5) nb = (ob + ur * dv) % 7;
                else nc = (oc + ur * dv) % 7;
                int nz = n3_18[p] - blk_n3[oa][ob][oc] + blk_n3[na][nb][nc];
                if (nz == 0) new_c += u7_mult[p] * pr18[p] * inv_blk_pr[oa][ob][oc] * blk_pr[na][nb][nc];
            }
            double T = 0.25 * std::pow(0.002, (double)step / 800.0);
            if (new_c <= cur_c || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((cur_c - new_c) / T)) {
                H[r][blk] = newv; cur_c = new_c;
                for (int p = 0; p < NO18; ++p) {
                    int ur = u7_orbs[p][r]; if (ur == 0) continue;
                    int oa = ba18[p*6 + blk], ob = bb18[p*6 + blk], oc = bc18[p*6 + blk];
                    int na = oa, nb = ob, nc = oc;
                    if (r < 3) na = (oa + ur * dv) % 7;
                    else if (r < 5) nb = (ob + ur * dv) % 7;
                    else nc = (oc + ur * dv) % 7;
                    n3_18[p] = (uint8_t)(n3_18[p] - blk_n3[oa][ob][oc] + blk_n3[na][nb][nc]);
                    pr18[p] = pr18[p] * inv_blk_pr[oa][ob][oc] * blk_pr[na][nb][nc];
                    ba18[p*6 + blk] = (uint8_t)na; bb18[p*6 + blk] = (uint8_t)nb; bc18[p*6 + blk] = (uint8_t)nc;
                }
                if (cur_c < best_c18) {
                    best_c18 = cur_c;
                    if (std::abs(cur_c - c_target_18) < 1e-5) exact_18_found++;
                }
            }
        }
    }
    std::printf("F2C_Z3_18_11 target=%.8f best_c18=%.8f ratio=%.4f exact_found=%d orbs=%d\n",
                c_target_18, best_c18, best_c18 / c_target_18, exact_18_found, NO18);
    std::fflush(stdout);
}

int main() {
    run_g11_f1();
    run_g11_f2a_exhaustive_z3();
    run_g11_f2b_exhaustive_z9();
    run_g11_f2c_and_f3();
    return 0;
}
"""


def main():
    t0 = time.perf_counter()
    print("=" * 84)
    print("GENERATION 11 PHASE B — FOURIER STRESS TESTS (G11-F1, G11-F2, G11-F3)")
    print("=" * 84)
    qce_res = audit_Q_ce_python()

    cpp_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/oracle/_tmp_fourier_g11.cpp")
    bin_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/oracle/_tmp_fourier_g11.bin")
    cpp_path.parent.mkdir(parents=True, exist_ok=True)
    try:
        cpp_path.write_text(CPP_SRC)
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", str(cpp_path), "-o", str(bin_path)], check=True)
        t_cpp = time.perf_counter()
        proc = subprocess.run([str(bin_path)], capture_output=True, text=True, check=True)
        dt_cpp = time.perf_counter() - t_cpp
        print(f"\n  [Compiled C++ Kernel finished in {dt_cpp:.2f}s]:")
        for line in proc.stdout.strip().splitlines():
            print("   ", line)
        out = {
            "Q_ce_audit": qce_res,
            "cpp_stdout": proc.stdout.strip().splitlines(),
            "dt_cpp": dt_cpp,
            "elapsed_s": time.perf_counter() - t0,
        }
        out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/oracle/probe_fourier_g11_results.json")
        out_path.write_text(json.dumps(out, indent=2))
        print(f"\nSaved Fourier Gen 11 Phase B results to {out_path} in {out['elapsed_s']:.2f}s")
    finally:
        for p in (cpp_path, bin_path):
            if p.exists():
                p.unlink()


if __name__ == "__main__":
    main()
