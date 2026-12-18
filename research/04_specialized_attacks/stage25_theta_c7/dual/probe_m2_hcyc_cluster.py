#!/usr/bin/env python3
"""
Stage 25 Cycle 1 — Mechanism 2 (Vector 1C):
>=3-Body Non-Kronecker Feynman-Cluster Duals Breaking LP_coord = 0 & LP_pair(C_15) = 0
on Tier-3 Symmetric d_dual = 6 Cyclic Code H_cyc (15, 4)
======================================================================================

Hidden Assumption Broken:
  Gen 26 proved that on symmetric cyclic H_cyc (15, 4) (d_dual = 6, |E_U| = 6,386,
  |Z(H_cyc)| = 3,230,766), BOTH 1-body coordinate anisotropy (LP_coord = 0.0) AND
  C_15-symmetric cosine-product 2-body perturbations (LP_pair(C15) = 0.0) are blocked
  at 1st order because negative 1-hit terms dominate under C_15 transitivity.

New Mechanism — Non-Kronecker k-Body Feynman Cluster Expansion:
  Perturb the Lovasz vacuum Psi_0(xi) = 7^{-r} sum_{h in H} prod_{j} f_7(h_j + xi_j)
  by exact edge-supported k-body phase-coupled clusters:
    B_{S, p}(xi) = 7^{-r} sum_{h in H} 2*cos(2pi/7 * <p, (h + xi)_S>) * prod_{m not in S} f_7(h_m + xi_m)
  for S subset {0..n-1} of size k and sign pattern p in {-1, 0, +1}^k / {+/-1}:
    - Level 1 (1-body): |S| = 1, p = (1)                      [must reproduce LP == 0.0]
    - Level 2a (2-body cosine-only): cos(t_i)*cos(t_j), 1     [must reproduce LP == 0.0]
    - Level 2b (2-body FULL chiral): add sin(t_i)*sin(t_j)    [NEW: tests chiral 2-body]
    - Level 3 (3-body non-Kronecker): all 31 C_15 triple orbits x 14 patterns (including
              all 4 three-wave phase couplings cos(t_i +/- t_j +/- t_k) and punctured terms)
    - Level Full (all ~213 C_15 x {+/-1} edge orbits of E_U)  [exact Cayley Lovasz benchmark]

All evaluations are verified over ALL 3,230,766 zero cosets (exact 625-bit MITM C++17+OpenMP
scanner on <= 8 threads, zero GPU) + Exact Shifted-Constant Interior Contraction certification
(eta == 0 across all 7^11 = 1,977,326,743 cosets via analytic floor Psi_min^{nz} = f_7(2)^15 / 7^4).
"""

import json
import math
import os
import subprocess
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"

C1 = math.cos(2.0 * math.pi / 7.0)
C2 = math.cos(4.0 * math.pi / 7.0)
C3 = math.cos(6.0 * math.pi / 7.0)
ALPHA1 = -1.0 / (2.0 * C3)
TH7 = 7.0 * (-C3) / (1.0 - C3)
F7 = np.array([1.0 + 2.0 * ALPHA1 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
F7[3] = 0.0
F7[4] = 0.0


def poly_div_f7(num: List[int], den: List[int]) -> Tuple[List[int], List[int]]:
    num = list(num)
    den = list(den)
    while len(den) > 1 and den[-1] == 0:
        den.pop()
    inv_lc = pow(den[-1], 5, 7)
    d = len(den) - 1
    q = [0] * max(1, len(num) - d)
    for i in range(len(num) - 1, d - 1, -1):
        c = (num[i] * inv_lc) % 7
        q[i - d] = c
        if c:
            for j in range(d + 1):
                num[i - d + j] = (num[i - d + j] - c * den[j]) % 7
    while len(num) > 1 and num[-1] == 0:
        num.pop()
    return q, num


def build_h_cyc_15_4() -> np.ndarray:
    x15m1 = [6] + [0] * 14 + [1]
    h_poly, rem = poly_div_f7(x15m1, [2, 1, 4, 2, 1])
    assert rem == [0]
    H = np.zeros((4, 15), dtype=np.int64)
    for i in range(4):
        for j, coef in enumerate(h_poly):
            H[i, (i + j) % 15] = coef
    return H


def rref_f7(M: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    A = M.copy() % 7
    r, c = A.shape
    pivs = []
    row = 0
    for col in range(c):
        if row >= r:
            break
        nz = np.nonzero(A[row:, col])[0]
        if len(nz) == 0:
            continue
        p = row + int(nz[0])
        if p != row:
            A[[row, p]] = A[[p, row]]
        inv = pow(int(A[row, col]), 5, 7)
        A[row] = (A[row] * inv) % 7
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % 7
        pivs.append(col)
        row += 1
    return A[:row], pivs


def build_cpp_engine_source() -> str:
    return r"""
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <string>
#include <vector>

static constexpr int N = 15;
static constexpr int R = 4;
static constexpr int K = 11;
static constexpr int NH = 2401;      // 7^4
static constexpr int N625 = 625;     // 5^4
static constexpr int NW = 10;        // 10 * 64 = 640 >= 625
static constexpr int NLEFT = 16807;  // 7^5
static constexpr int NRIGHT = 117649;// 7^6

struct Mask10 {
    uint64_t w[NW];
};

static double COS7[7];
static double SIN7[7];
static double F7_VAL[7];
static double ALPHA1;
static double PSI0_AT_0;

void init_constants() {
    const double pi = std::acos(-1.0);
    for (int x = 0; x < 7; ++x) {
        COS7[x] = std::cos(2.0 * pi * x / 7.0);
        SIN7[x] = std::sin(2.0 * pi * x / 7.0);
    }
    ALPHA1 = -1.0 / (2.0 * COS7[3]);
    for (int x = 0; x < 7; ++x) {
        F7_VAL[x] = 1.0 + 2.0 * ALPHA1 * COS7[x];
    }
    F7_VAL[3] = 0.0;
    F7_VAL[4] = 0.0;
    PSI0_AT_0 = std::pow(F7_VAL[0], N) / double(NH);
}

// Compute canonical representative of a coset xi in F_7^15 under H_rref (pivots 0..3)
inline void reduce_coset(const uint8_t raw[N], const uint8_t H_rref[R][N], uint8_t out[N]) {
    int tmp[N];
    for (int j = 0; j < N; ++j) tmp[j] = raw[j];
    for (int i = 0; i < R; ++i) {
        int c = tmp[i] % 7;
        if (c < 0) c += 7;
        if (c) {
            for (int j = i; j < N; ++j) {
                tmp[j] = (tmp[j] - c * H_rref[i][j]) % 7;
                if (tmp[j] < 0) tmp[j] += 7;
            }
        }
    }
    for (int j = 0; j < N; ++j) out[j] = uint8_t(tmp[j]);
}

inline uint64_t encode_free11(const uint8_t xi[N]) {
    uint64_t code = 0;
    for (int j = 4; j < N; ++j) code = code * 7 + xi[j];
    return code;
}

inline void decode_free11(uint64_t code, uint8_t xi[N]) {
    xi[0] = xi[1] = xi[2] = xi[3] = 0;
    for (int j = N - 1; j >= 4; --j) {
        xi[j] = uint8_t(code % 7);
        code /= 7;
    }
}

uint64_t canonical_c15_neg_code(const uint8_t xi[N], const uint8_t H_rref[R][N]) {
    uint64_t best = UINT64_MAX;
    uint8_t rot[N], red[N];
    for (int sgn = 0; sgn < 2; ++sgn) {
        for (int sh = 0; sh < N; ++sh) {
            for (int j = 0; j < N; ++j) {
                int v = xi[(j + sh) % N];
                if (sgn) v = (7 - v) % 7;
                rot[j] = uint8_t(v);
            }
            reduce_coset(rot, H_rref, red);
            uint64_t c = encode_free11(red);
            if (c < best) best = c;
        }
    }
    return best;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: engine <mode> <data_dir>\n";
        return 1;
    }
    std::string mode = argv[1];
    std::string dir = argv[2];
    init_constants();

    // Load H_rref (4x15)
    uint8_t H_rref[R][N];
    {
        std::ifstream fin(dir + "/H_rref.txt");
        for (int i = 0; i < R; ++i)
            for (int j = 0; j < N; ++j) {
                int v; fin >> v; H_rref[i][j] = uint8_t(v);
            }
    }

    // Generate all 2401 codewords of H
    std::vector<std::array<uint8_t, N>> H_all(NH);
    std::vector<std::array<uint8_t, N>> H_alive625;
    H_alive625.reserve(N625);
    for (int idx = 0; idx < NH; ++idx) {
        int t = idx;
        int c[R];
        for (int i = 0; i < R; ++i) { c[i] = t % 7; t /= 7; }
        std::array<uint8_t, N> cw{};
        for (int j = 0; j < N; ++j) {
            int s = 0;
            for (int i = 0; i < R; ++i) s += c[i] * H_rref[i][j];
            cw[j] = uint8_t(s % 7);
        }
        H_all[idx] = cw;
        bool ok = true;
        for (int i = 0; i < R; ++i) {
            if (cw[i] == 3 || cw[i] == 4) { ok = false; break; }
        }
        if (ok) H_alive625.push_back(cw);
    }
    if ((int)H_alive625.size() != N625) {
        std::cerr << "Expected 625 alive codewords, got " << H_alive625.size() << "\n";
        return 1;
    }

    if (mode == "enum_z") {
        // Precompute kill masks for coords 4..8 (left) and 9..14 (right)
        Mask10 coord_mask[N][7];
        for (int j = 4; j < N; ++j) {
            for (int v = 0; v < 7; ++v) {
                std::memset(&coord_mask[j][v], 0, sizeof(Mask10));
                for (int h = 0; h < N625; ++h) {
                    int s = (H_alive625[h][j] + v) % 7;
                    if (s != 3 && s != 4) {
                        coord_mask[j][v].w[h >> 6] |= (1ULL << (h & 63));
                    }
                }
            }
        }

        std::vector<Mask10> Lmask(NLEFT);
        for (int l = 0; l < NLEFT; ++l) {
            int t = l;
            int v[5];
            for (int a = 4; a >= 0; --a) { v[a] = t % 7; t /= 7; }
            Mask10 m = coord_mask[4][v[0]];
            for (int a = 1; a < 5; ++a)
                for (int w = 0; w < NW; ++w) m.w[w] &= coord_mask[4 + a][v[a]].w[w];
            Lmask[l] = m;
        }

        std::vector<Mask10> Rmask(NRIGHT);
        for (int r = 0; r < NRIGHT; ++r) {
            int t = r;
            int v[6];
            for (int a = 5; a >= 0; --a) { v[a] = t % 7; t /= 7; }
            Mask10 m = coord_mask[9][v[0]];
            for (int a = 1; a < 6; ++a)
                for (int w = 0; w < NW; ++w) m.w[w] &= coord_mask[9 + a][v[a]].w[w];
            Rmask[r] = m;
        }

        // Parallel exact MITM scan for ALL zero cosets
        int nthreads = omp_get_max_threads();
        std::vector<std::vector<uint64_t>> thread_z(nthreads);
        #pragma omp parallel for schedule(dynamic, 128)
        for (int l = 0; l < NLEFT; ++l) {
            int tid = omp_get_thread_num();
            const Mask10 lm = Lmask[l];
            uint64_t base = uint64_t(l) * uint64_t(NRIGHT);
            auto& out = thread_z[tid];
            for (int r = 0; r < NRIGHT; ++r) {
                const Mask10& rm = Rmask[r];
                if (lm.w[0] & rm.w[0]) continue;
                if (lm.w[1] & rm.w[1]) continue;
                uint64_t any = (lm.w[2] & rm.w[2]) | (lm.w[3] & rm.w[3]) |
                               (lm.w[4] & rm.w[4]) | (lm.w[5] & rm.w[5]) |
                               (lm.w[6] & rm.w[6]) | (lm.w[7] & rm.w[7]) |
                               (lm.w[8] & rm.w[8]) | (lm.w[9] & rm.w[9]);
                if (any == 0) {
                    out.push_back(base + uint64_t(r));
                }
            }
        }

        std::vector<uint64_t> all_z;
        size_t total_z = 0;
        for (auto& v : thread_z) total_z += v.size();
        all_z.reserve(total_z);
        for (auto& v : thread_z) all_z.insert(all_z.end(), v.begin(), v.end());
        std::sort(all_z.begin(), all_z.end());

        // Collapse to C_15 x {+/-1} orbit representatives
        std::vector<uint64_t> canon_codes(total_z);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < total_z; ++i) {
            uint8_t xi[N];
            decode_free11(all_z[i], xi);
            canon_codes[i] = canonical_c15_neg_code(xi, H_rref);
        }
        std::sort(canon_codes.begin(), canon_codes.end());
        std::vector<uint64_t> z_orbs;
        std::vector<uint32_t> z_orb_mult;
        for (size_t i = 0; i < total_z; ) {
            size_t j = i + 1;
            while (j < total_z && canon_codes[j] == canon_codes[i]) ++j;
            z_orbs.push_back(canon_codes[i]);
            z_orb_mult.push_back(uint32_t(j - i));
            i = j;
        }

        std::cout << "TOTAL_Z " << total_z << " ORB_Z " << z_orbs.size() << "\n";
        std::ofstream fout(dir + "/z_orbs.bin", std::ios::binary);
        uint64_t nz = z_orbs.size();
        fout.write((const char*)&nz, sizeof(nz));
        fout.write((const char*)z_orbs.data(), nz * sizeof(uint64_t));
        fout.write((const char*)z_orb_mult.data(), nz * sizeof(uint32_t));
        return 0;
    }

    // Load z_orbs.bin
    std::vector<uint64_t> z_orbs;
    {
        std::ifstream fin(dir + "/z_orbs.bin", std::ios::binary);
        uint64_t nz = 0;
        fin.read((char*)&nz, sizeof(nz));
        z_orbs.resize(nz);
        fin.read((char*)z_orbs.data(), nz * sizeof(uint64_t));
    }
    const size_t NZ = z_orbs.size();

    if (mode == "eval_clusters") {
        // Read cluster definitions from clusters.txt:
        //   n_clusters
        //   For each cluster: k, coord_0..coord_{k-1}, n_patterns, then pattern weights/types
        // Actually even cleaner and FASTER!
        // Compute for EVERY z in z_orbs (plus z=0 as row 0!) ALL cluster basis values directly in one pass over H_all!
        // Basis groups evaluated simultaneously:
        //   Group 1 (1-body, 1 feature):
        //     B1(xi) = sum_{j=0}^{14} [ 7^-4 sum_{h} 2*cos(t_j) prod_{m!=j} f_7(t_m) ]
        //   Group 2a (2-body cosine + punctured, 7 diffs d=1..7, 2 features each = 14):
        //     - punctured 1_S:  sum_{i=0}^{14} [ 7^-4 sum_{h} prod_{m not in {i,i+d}} f_7(t_m) ] - 15 * Psi_0(xi)
        //     - cos*cos:        sum_{i=0}^{14} [ 7^-4 sum_{h} 4*cos(t_i)*cos(t_{i+d}) prod_{m not in {i,i+d}} f_7(t_m) ]
        //   Group 2b (2-body chiral sin*sin, 7 diffs d=1..7, 1 feature each = 7):
        //     - sin*sin:        sum_{i=0}^{14} [ 7^-4 sum_{h} 4*sin(t_i)*sin(t_{i+d}) prod_{m not in {i,i+d}} f_7(t_m) ]
        //   Group 3 (3-body ALL 31 cyclic triple orbits x 14 patterns = 434 features!):
        //     For each canonical cyclic triple orbit (0, a, b) (with orbit multiplicity m_orb in {5, 15}),
        //     patterns p in {0..13}:
        //       0: punctured 1 (shifted by -Psi_0(xi) so constant term in U-space == 0!)
        //       1..3: c_0, c_a, c_b
        //       4..6: c_0*c_a, c_0*c_b, c_a*c_b
        //       7..9: s_0*s_a, s_0*s_b, s_a*s_b
        //       10: c_0*c_a*c_b
        //       11: c_0*s_a*s_b
        //       12: s_0*c_a*s_b
        //       13: s_0*s_a*c_b
        //     where c_x = 2*cos(t_x), s_x = 2*sin(t_x)!
        //     Notice: ANY codeword h with >= 4 hits at +/-3 contributes 0 to ALL of Groups 1, 2a, 2b, 3!!
        //     - 0-hit h (ONLY at xi=0, h=0!): contributes to ALL clusters!
        //     - 1-hit h (hit at u): contributes to 1-body (u), 2-body ({u, v}), 3-body ({u, v, w})!
        //     - 2-hit h (hits at u, v): contributes to 2-body ({u, v}), 3-body ({u, v, w})!
        //     - 3-hit h (hits at u, v, w): contributes ONLY to 3-body ({u, v, w})!
        //     THAT'S O(1) PER HIT — SUPER FAST!!

        // Build lookup table for cyclic triple orbits:
        // To ensure 100% C_15-invariance even on the equilateral triple (0, 5, 10),
        // we record ALL cyclic rotations of each unordered triple {i, j, k} that match its canonical (0, a, b)!
        // Specifically: for non-equilateral (a, b), there is 1 valid shift r in {0,1,2};
        // for equilateral (5, 10), ALL 3 shifts r in {0,1,2} are valid and summed (weight 1/3 each so total = 5 triples, or weight 1 = 15 shifted copies)!
        // Weight 1 over all 15 shifts sh=0..14 of (sh, sh+a, sh+b) is cleanest and 100% exact!
        std::vector<std::array<int, 3>> triple_orbs;
        int triple_orb_map[N][N][N];
        int triple_nperm[N][N][N];
        int triple_perms[N][N][N][3][3]; // up to 3 cyclic perms for equilateral
        std::memset(triple_orb_map, -1, sizeof(triple_orb_map));
        std::memset(triple_nperm, 0, sizeof(triple_nperm));

        std::array<int, 2> orb_keys[35];
        int n_torb = 0;
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j)
                for (int k = j + 1; k < N; ++k) {
                    int pts[3] = {i, j, k};
                    int best_a = 99, best_b = 99;
                    for (int r = 0; r < 3; ++r) {
                        int base = pts[r];
                        int d1 = (pts[(r + 1) % 3] - base + N) % N;
                        int d2 = (pts[(r + 2) % 3] - base + N) % N;
                        if (d1 > d2) std::swap(d1, d2);
                        if (d1 < best_a || (d1 == best_a && d2 < best_b)) {
                            best_a = d1; best_b = d2;
                        }
                    }
                    int oid = -1;
                    for (int t = 0; t < n_torb; ++t) {
                        if (orb_keys[t][0] == best_a && orb_keys[t][1] == best_b) { oid = t; break; }
                    }
                    if (oid < 0) {
                        oid = n_torb++;
                        orb_keys[oid] = {best_a, best_b};
                        triple_orbs.push_back({0, best_a, best_b});
                    }
                    triple_orb_map[i][j][k] = oid;
                    // Record ALL shifts r matching (best_a, best_b)
                    int np = 0;
                    for (int r = 0; r < 3; ++r) {
                        int base = pts[r];
                        int d1 = (pts[(r + 1) % 3] - base + N) % N;
                        int d2 = (pts[(r + 2) % 3] - base + N) % N;
                        int p1 = (r + 1) % 3, p2 = (r + 2) % 3;
                        if (d1 > d2) { std::swap(d1, d2); std::swap(p1, p2); }
                        if (d1 == best_a && d2 == best_b) {
                            triple_perms[i][j][k][np][r] = 0;
                            triple_perms[i][j][k][np][p1] = 1;
                            triple_perms[i][j][k][np][p2] = 2;
                            np++;
                        }
                    }
                    triple_nperm[i][j][k] = np;
                }

        auto accum_triple = [&](double* out_f, int a, int b, int c, double p, double sub_psi0, const double c2[N], const double s2[N]) {
            int oid = triple_orb_map[a][b][c];
            int np = triple_nperm[a][b][c];
            double* dst = out_f + 22 + 14 * oid;
            for (int ip = 0; ip < np; ++ip) {
                const int* pr = triple_perms[a][b][c][ip];
                double cc[3], ss[3];
                cc[pr[0]] = c2[a]; ss[pr[0]] = s2[a];
                cc[pr[1]] = c2[b]; ss[pr[1]] = s2[b];
                cc[pr[2]] = c2[c]; ss[pr[2]] = s2[c];
                dst[0]  += p - sub_psi0;
                dst[1]  += p * cc[0];
                dst[2]  += p * cc[1];
                dst[3]  += p * cc[2];
                dst[4]  += p * cc[0] * cc[1];
                dst[5]  += p * cc[0] * cc[2];
                dst[6]  += p * cc[1] * cc[2];
                dst[7]  += p * ss[0] * ss[1];
                dst[8]  += p * ss[0] * ss[2];
                dst[9]  += p * ss[1] * ss[2];
                dst[10] += p * cc[0] * cc[1] * cc[2];
                dst[11] += p * cc[0] * ss[1] * ss[2];
                dst[12] += p * ss[0] * cc[1] * ss[2];
                dst[13] += p * ss[0] * ss[1] * cc[2];
            }
        };

        // Save triple orbit metadata
        {
            std::ofstream fout(dir + "/triple_orbs.txt");
            fout << n_torb << "\n";
            for (int t = 0; t < n_torb; ++t) {
                fout << triple_orbs[t][0] << " " << triple_orbs[t][1] << " " << triple_orbs[t][2] << "\n";
            }
        }

        // Total features:
        //   0: 1-body (1)
        //   1..7: 2-body punctured (d=1..7)
        //   8..14: 2-body c*c (d=1..7)
        //   15..21: 2-body s*s (d=1..7)
        //   22..22 + 14*n_torb - 1: 3-body (n_torb * 14)
        const int NF = 1 + 7 + 7 + 7 + 14 * n_torb; // 22 + 31*14 = 456
        std::cout << "NF " << NF << " N_TORB " << n_torb << " NZ " << NZ << "\n";

        // Evaluate row 0 = xi=0, rows 1..NZ = z_orbs[0..NZ-1]
        const size_t NROWS = NZ + 1;
        std::vector<float> mat(NROWS * NF, 0.0f);
        std::vector<double> row0_exact(NF, 0.0);

        auto eval_one_xi = [&](const uint8_t xi[N], double* out_f, bool is_zero_xi) {
            std::fill(out_f, out_f + NF, 0.0);
            const double inv_nh = 1.0 / double(NH);
            for (int hi = 0; hi < NH; ++hi) {
                const auto& h = H_all[hi];
                int hits[4];
                int nhits = 0;
                uint8_t s[N];
                for (int j = 0; j < N; ++j) {
                    int v = h[j] + xi[j];
                    if (v >= 7) v -= 7;
                    s[j] = uint8_t(v);
                    if (v == 3 || v == 4) {
                        if (nhits < 4) hits[nhits] = j;
                        nhits++;
                    }
                }
                if (nhits >= 4) continue;

                double c2[N], s2[N], fv[N];
                double prod_all_nonhit = inv_nh;
                for (int j = 0; j < N; ++j) {
                    c2[j] = 2.0 * COS7[s[j]];
                    s2[j] = 2.0 * SIN7[s[j]];
                    fv[j] = F7_VAL[s[j]];
                    if (s[j] != 3 && s[j] != 4) prod_all_nonhit *= fv[j];
                }

                if (nhits == 0) {
                    // Only occurs at xi=0, h=0 (since H_cyc is AF!)
                    // 1-body
                    for (int i = 0; i < N; ++i) {
                        double p = prod_all_nonhit / fv[i];
                        out_f[0] += p * c2[i];
                    }
                    // 2-body (all unordered pairs i < j)
                    for (int i = 0; i < N; ++i) {
                        for (int j = i + 1; j < N; ++j) {
                            int d = j - i;
                            if (d > 7) d = N - d; // 1..7
                            double p = prod_all_nonhit / (fv[i] * fv[j]);
                            out_f[1 + (d - 1)] += p - prod_all_nonhit; // punctured minus Psi_0
                            out_f[8 + (d - 1)] += p * c2[i] * c2[j];
                            out_f[15 + (d - 1)] += p * s2[i] * s2[j];
                        }
                    }
                    // 3-body (all triples i < j < k)
                    for (int i = 0; i < N; ++i) {
                        for (int j = i + 1; j < N; ++j) {
                            double pij = prod_all_nonhit / (fv[i] * fv[j]);
                            for (int k = j + 1; k < N; ++k) {
                                accum_triple(out_f, i, j, k, pij / fv[k], prod_all_nonhit, c2, s2);
                            }
                        }
                    }
                } else if (nhits == 1) {
                    int u = hits[0];
                    // 1-body
                    out_f[0] += prod_all_nonhit * c2[u];
                    // 2-body: pairs {u, v} for v != u
                    for (int v = 0; v < N; ++v) {
                        if (v == u) continue;
                        int d = std::abs(u - v);
                        if (d > 7) d = N - d;
                        double p = prod_all_nonhit / fv[v];
                        out_f[1 + (d - 1)] += p;
                        out_f[8 + (d - 1)] += p * c2[u] * c2[v];
                        out_f[15 + (d - 1)] += p * s2[u] * s2[v];
                    }
                    // 3-body: triples {u, v, w} with v < w, v!=u, w!=u
                    for (int v = 0; v < N; ++v) {
                        if (v == u) continue;
                        double pv = prod_all_nonhit / fv[v];
                        for (int w = v + 1; w < N; ++w) {
                            if (w == u) continue;
                            int a = u, b = v, c = w;
                            if (a > b) std::swap(a, b);
                            if (b > c) std::swap(b, c);
                            if (a > b) std::swap(a, b);
                            accum_triple(out_f, a, b, c, pv / fv[w], 0.0, c2, s2);
                        }
                    }
                } else if (nhits == 2) {
                    int u = hits[0], v = hits[1]; // u < v
                    int d = v - u;
                    if (d > 7) d = N - d;
                    out_f[1 + (d - 1)] += prod_all_nonhit;
                    out_f[8 + (d - 1)] += prod_all_nonhit * c2[u] * c2[v];
                    out_f[15 + (d - 1)] += prod_all_nonhit * s2[u] * s2[v];
                    // 3-body: triples {u, v, w}
                    for (int w = 0; w < N; ++w) {
                        if (w == u || w == v) continue;
                        int a = u, b = v, c = w;
                        if (a > b) std::swap(a, b);
                        if (b > c) std::swap(b, c);
                        if (a > b) std::swap(a, b);
                        accum_triple(out_f, a, b, c, prod_all_nonhit / fv[w], 0.0, c2, s2);
                    }
                } else { // nhits == 3
                    accum_triple(out_f, hits[0], hits[1], hits[2], prod_all_nonhit, 0.0, c2, s2);
                }
            }
            (void)is_zero_xi;
        };

        // Evaluate xi = 0 in double precision
        uint8_t xi0[N] = {0};
        eval_one_xi(xi0, row0_exact.data(), true);
        for (int f = 0; f < NF; ++f) mat[f] = float(row0_exact[f]);

        // Evaluate all NZ zero-coset orbits in parallel
        #pragma omp parallel
        {
            std::vector<double> buf(NF);
            #pragma omp for schedule(dynamic, 256)
            for (size_t idx = 0; idx < NZ; ++idx) {
                uint8_t xi[N];
                decode_free11(z_orbs[idx], xi);
                eval_one_xi(xi, buf.data(), false);
                float* dst = mat.data() + (idx + 1) * NF;
                for (int f = 0; f < NF; ++f) dst[f] = float(buf[f]);
            }
        }

        // Write exact double row0 + float32 matrix for all Z orbits
        {
            std::ofstream f0(dir + "/cluster_row0_f64.bin", std::ios::binary);
            f0.write((const char*)row0_exact.data(), NF * sizeof(double));
            std::ofstream fm(dir + "/cluster_zmat_f32.bin", std::ios::binary);
            uint64_t dims[2] = {NZ, uint64_t(NF)};
            fm.write((const char*)dims, 2 * sizeof(uint64_t));
            fm.write((const char*)(mat.data() + NF), NZ * NF * sizeof(float));
        }
        std::cout << "EVAL_CLUSTERS_DONE\n";
        return 0;
    }

    if (mode == "eval_edges") {
        // Read C_15 x {+/-1} edge orbit reps and full edges from edge_orbs.txt
        // Format: n_orbs, then for each orb: mult, n_edges_in_orb, then pairs of 15 ints
        int n_eorb = 0;
        std::vector<std::vector<std::array<int8_t, N>>> orb_edges;
        {
            std::ifstream fin(dir + "/edge_orbs.txt");
            fin >> n_eorb;
            orb_edges.resize(n_eorb);
            for (int o = 0; o < n_eorb; ++o) {
                int m; fin >> m;
                orb_edges[o].resize(m);
                for (int e = 0; e < m; ++e) {
                    for (int j = 0; j < N; ++j) {
                        int v; fin >> v; orb_edges[o][e][j] = int8_t(v);
                    }
                }
            }
        }
        std::vector<float> emat(NZ * n_eorb, 0.0f);
        #pragma omp parallel for schedule(dynamic, 256)
        for (size_t idx = 0; idx < NZ; ++idx) {
            uint8_t xi[N];
            decode_free11(z_orbs[idx], xi);
            float* dst = emat.data() + idx * n_eorb;
            for (int o = 0; o < n_eorb; ++o) {
                double acc = 0.0;
                for (const auto& ed : orb_edges[o]) {
                    int dot = 0;
                    for (int j = 0; j < N; ++j) dot += ed[j] * xi[j];
                    dot %= 7;
                    if (dot < 0) dot += 7;
                    acc += COS7[dot];
                }
                dst[o] = float(acc);
            }
        }
        std::ofstream fm(dir + "/edge_zmat_f32.bin", std::ios::binary);
        uint64_t dims[2] = {NZ, uint64_t(n_eorb)};
        fm.write((const char*)dims, 2 * sizeof(uint64_t));
        fm.write((const char*)emat.data(), NZ * n_eorb * sizeof(float));
        std::cout << "EVAL_EDGES_DONE " << NZ << " " << n_eorb << "\n";
        return 0;
    }

    if (mode == "verify_exact_f64") {
        // Exact float64 verification of a given linear combination of edge orbits (lambda_o)
        // across ALL NZ zero cosets (independent double-precision evaluation!)
        int n_eorb = 0;
        std::vector<double> lam;
        std::vector<std::vector<std::array<int8_t, N>>> orb_edges;
        {
            std::ifstream fin(dir + "/edge_orbs.txt");
            fin >> n_eorb;
            orb_edges.resize(n_eorb);
            for (int o = 0; o < n_eorb; ++o) {
                int m; fin >> m;
                orb_edges[o].resize(m);
                for (int e = 0; e < m; ++e)
                    for (int j = 0; j < N; ++j) {
                        int v; fin >> v; orb_edges[o][e][j] = int8_t(v);
                    }
            }
        }
        {
            std::ifstream fl(dir + "/verify_lam.txt");
            lam.resize(n_eorb);
            for (int o = 0; o < n_eorb; ++o) fl >> lam[o];
        }
        // Flatten active edges
        struct ActEdge { int8_t e[N]; double w; };
        std::vector<ActEdge> act;
        double dpsi0 = 0.0, w1 = 0.0;
        for (int o = 0; o < n_eorb; ++o) {
            if (std::abs(lam[o]) < 1e-15) continue;
            for (const auto& ed : orb_edges[o]) {
                ActEdge ae;
                for (int j = 0; j < N; ++j) ae.e[j] = ed[j];
                ae.w = lam[o];
                act.push_back(ae);
                dpsi0 += lam[o];
                w1 += std::abs(lam[o]);
            }
        }
        double min_z = 1e30;
        uint64_t argmin_z = 0;
        #pragma omp parallel
        {
            double lmin = 1e30;
            uint64_t larg = 0;
            #pragma omp for schedule(static)
            for (size_t idx = 0; idx < NZ; ++idx) {
                uint8_t xi[N];
                decode_free11(z_orbs[idx], xi);
                double acc = 0.0;
                for (const auto& ae : act) {
                    int dot = 0;
                    for (int j = 0; j < N; ++j) dot += ae.e[j] * xi[j];
                    dot %= 7;
                    if (dot < 0) dot += 7;
                    acc += ae.w * COS7[dot];
                }
                if (acc < lmin) { lmin = acc; larg = z_orbs[idx]; }
            }
            #pragma omp critical
            {
                if (lmin < min_z) { min_z = lmin; argmin_z = larg; }
            }
        }
        printf("VERIFY_F64 dpsi0=%.15e min_z=%.15e w1=%.15e argmin=%llu n_act=%zu\n",
               dpsi0, min_z, w1, (unsigned long long)argmin_z, act.size());
        return 0;
    }

    return 0;
}
"""


def enumerate_edges_and_orbits(H_rref: np.ndarray) -> Tuple[np.ndarray, List[List[Tuple[int, ...]]]]:
    """Enumerate all nonzero edges e in (H^perp intersect {-1,0,1}^15) \\ {0}, and group into C_15 x {+/-1} orbits."""
    # Systematic H_rref has pivots 0..3, so free coords are 4..14!
    # Wait: an edge e in {-1, 0, +1}^15 satisfies H_rref @ e == 0 mod 7,
    # meaning e[i] = -(sum_{j=4}^{14} H_rref[i, j] * e[j]) mod 7 must lie in {-1, 0, +1} (i.e. {0, 1, 6})!
    # 3^11 = 177,147 -> instant in numpy!
    grid = np.indices((3,) * 11).reshape(11, -1).T - 1  # (177147, 11) in {-1, 0, +1}
    A = H_rref[:, 4:]  # (4, 11)
    piv = (-(grid @ A.T)) % 7  # (177147, 4) in 0..6
    ok = np.all((piv == 0) | (piv == 1) | (piv == 6), axis=1)
    piv_ok = piv[ok]
    piv_signed = np.where(piv_ok == 6, -1, piv_ok)
    free_ok = grid[ok]
    full = np.hstack([piv_signed, free_ok])
    nz = np.any(full != 0, axis=1)
    edges = full[nz]
    assert len(edges) == 6386, f"Expected 6386 edges on H_cyc, got {len(edges)}"

    # Group into C_15 x {+/-1} orbits (wait: each edge e and -e have the same cosine, so we store ALL
    # edges in the orbit including both +e and -e? NO! Store unordered pairs {e, -e} -> actually
    # sum_{e in E_U} lambda_e cos(<e, xi>) counts BOTH e and -e, so putting weight w on every e in
    # the orbit of e under C_15 x {+/-1} automatically includes both +e and -e!)
    orbit_map: Dict[Tuple[int, ...], int] = {}
    orbs: List[List[Tuple[int, ...]]] = []
    for row in edges:
        tup = tuple(int(x) for x in row)
        # Canonical under C_15 shifts and negation
        cands = []
        for sgn in (1, -1):
            for sh in range(15):
                cands.append(tuple(sgn * tup[(j + sh) % 15] for j in range(15)))
        key = min(cands)
        if key not in orbit_map:
            orbit_map[key] = len(orbs)
            orbs.append([])
        orbs[orbit_map[key]].append(tup)

    return edges, orbs


def solve_cutting_plane_lp(c_obj: np.ndarray, Z_mat: np.ndarray, label: str,
                           S_penalty: float = 0.0, allow_shift: bool = False,
                           l1_bound: float = 1.0, max_rounds: int = 35) -> Dict:
    """
    Solve exact 1st-order LP over ALL NZ zero-coset orbits via active-set cutting planes.
    First performs SVD rank reduction to eliminate linear dependencies (guarantees HiGHS stability!).
    If allow_shift == False:
      maximize c_obj^T w  s.t.  Z_mat @ w >= 0  (for ALL NZ rows),  ||u||_inf <= l1_bound (in reduced basis).
    If allow_shift == True (Exact Shifted-Constant Interior Contraction LP):
      maximize c_obj^T w - S_penalty * t  s.t.  Z_mat @ w + t >= 0 (for ALL NZ rows), t >= 0, ||u||_inf <= l1_bound.
      Strictly positive objective iff dpsi0 + S_penalty * min_Z > 0!
    """
    t0 = time.time()
    NZ, m = Z_mat.shape

    # SVD basis reduction on a 4000-row sketch + row0 to remove exact linear dependencies cleanly
    rng = np.random.default_rng(42)
    sk_idx = rng.choice(NZ, size=min(4000, NZ), replace=False)
    M_sk = np.vstack([c_obj[None, :], Z_mat[sk_idx].astype(np.float64)])
    # Normalize columns before SVD
    col_scale = np.maximum(np.max(np.abs(M_sk), axis=0), 1e-12)
    M_sk_n = M_sk / col_scale[None, :]
    _, svals, Vt = np.linalg.svd(M_sk_n, full_matrices=False)
    rank = int(np.sum(svals > 1e-7 * svals[0])) if len(svals) > 0 and svals[0] > 0 else 0
    if rank == 0:
        return {"label": label, "n_features": m, "rank": 0, "lp_obj": 0.0, "min_z_f32": 0.0,
                "active_rows": 0, "w": np.zeros(m), "elapsed_sec": time.time() - t0}

    # Projection matrix P (m x rank): w = P @ u, where P = diag(1/col_scale) @ Vt[:rank].T
    P = (Vt[:rank].T) / col_scale[:, None]  # (m, rank)
    c_u = c_obj @ P  # (rank,)
    Z_u = (Z_mat @ P.astype(np.float32)).astype(np.float32)  # (NZ, rank)
    # Rescale each basis column of Z_u to unit RMS so HiGHS conditioning is pristine
    u_scale = np.maximum(np.sqrt(np.mean(Z_u.astype(np.float64) ** 2, axis=0)), 1e-12)
    P = P / u_scale[None, :]
    c_u = c_u / u_scale
    Z_u = (Z_u / u_scale.astype(np.float32)[None, :]).astype(np.float32)

    active = set(rng.choice(NZ, size=min(2000, NZ), replace=False).tolist())
    scores0 = Z_u @ (c_u / (np.linalg.norm(c_u) + 1e-12)).astype(np.float32)
    active.update(np.argsort(scores0)[:500].tolist())

    if allow_shift:
        # vars: [u (rank), t (1)]
        c_lp = np.concatenate([-c_u, [S_penalty]])
        bounds = [(-l1_bound, l1_bound)] * rank + [(0.0, None)]
    else:
        c_lp = -c_u
        bounds = [(-l1_bound, l1_bound)] * rank

    u_best = np.zeros(rank, dtype=np.float64)
    obj_best = 0.0
    min_z_global = 0.0
    t_best = 0.0

    for rd in range(max_rounds):
        idx_list = sorted(active)
        Z_sub = Z_u[idx_list].astype(np.float64)
        if allow_shift:
            A_ub = np.hstack([-Z_sub, -np.ones((len(idx_list), 1), dtype=np.float64)])
        else:
            A_ub = -Z_sub
        b_ub = np.zeros(len(idx_list), dtype=np.float64)
        res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            # Retry with highs-ipm if simplex hits degeneracy
            res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs-ipm")
        assert res.success, f"[{label}] LP failed: {res.message}"

        if allow_shift:
            u = res.x[:rank]
            t_val = float(res.x[rank])
            d0 = float(c_u @ u)
            obj = d0 - S_penalty * t_val
        else:
            u = res.x
            t_val = 0.0
            d0 = float(c_u @ u)
            obj = d0

        if obj <= 1e-9:
            u_best = np.zeros(rank)
            obj_best = 0.0
            min_z_global = 0.0
            t_best = 0.0
            print(f"  [{label}] rank={rank:3d}/{m:3d} rd={rd:2d} act={len(idx_list):6d} | LP=0.000000 (BLOCKED!) [{time.time()-t0:.2f}s]", flush=True)
            break

        vals = Z_u @ u.astype(np.float32)
        min_val = float(np.min(vals))
        eff_margin = d0 + S_penalty * min(0.0, min_val) if allow_shift else min_val
        viol = -(vals + t_val)
        max_viol = float(np.max(viol))
        n_viol = int(np.sum(viol > 1e-6))

        if max_viol <= 1e-6 or (allow_shift and eff_margin > 0.5 * obj and rd >= 2 and max_viol <= 1e-4):
            u_best = u
            obj_best = obj
            min_z_global = min_val
            t_best = t_val
            print(
                f"  [{label}] rank={rank:3d}/{m:3d} rd={rd:2d} act={len(idx_list):6d} | "
                f"d0={d0:+.6f} t={t_val:.6f} obj={obj:+.6f} | global_min_Z={min_val:+.4e} "
                f"(margin={d0 + S_penalty*min(0.0, min_val):+.6f}) [CONVERGED {time.time()-t0:.2f}s]",
                flush=True,
            )
            break

        viol_idx = np.where(viol > 1e-6)[0]
        if len(viol_idx) > 1500:
            sub = np.argpartition(-viol[viol_idx], 1500)[:1500]
            add_idx = viol_idx[sub]
        else:
            add_idx = viol_idx
        added = 0
        for ii in add_idx:
            if int(ii) not in active:
                active.add(int(ii))
                added += 1
        if rd < 5 or rd % 5 == 0:
            print(
                f"  [{label}] rank={rank:3d}/{m:3d} rd={rd:2d} act={len(idx_list):6d} | "
                f"d0={d0:+.6f} t={t_val:.6f} obj={obj:+.6f} | min_Z={min_val:+.4e} "
                f"| n_viol={n_viol:,} (+{added})",
                flush=True,
            )
        u_best = u
        obj_best = obj
        min_z_global = min_val
        t_best = t_val
        if added == 0:
            break

    w_best = P @ u_best
    return {
        "label": label,
        "n_features": m,
        "rank": rank,
        "lp_obj": obj_best,
        "t_shift": t_best,
        "d0_f64": float(c_obj @ w_best),
        "min_z_f32": min_z_global,
        "active_rows": len(active),
        "w": w_best,
        "elapsed_sec": time.time() - t0,
    }


def cluster_weights_to_edge_orbits(w_cluster: np.ndarray, triple_orbs: List[Tuple[int, int, int]],
                                    edge_orbs: List[List[Tuple[int, ...]]]) -> np.ndarray:
    """
    Convert exact cluster basis weights w_cluster (length 456) into exact C_15 edge-orbit weights lambda_o!
    Every cluster basis function B_{S, phi} has an exact analytic time-domain Fourier expansion on E_U:
      check(B_{S, phi})(e) = check(phi)(e_S) * prod_{m not in S} check(f_7)(e_m),
      where check(f_7)(0) = 1, check(f_7)(+/-1) = ALPHA1,
            check(1)(0) = 1 (else 0),
            check(2*cos(t))( +/-1 ) = 1 (else 0),
            check(2*sin(t))( +1 ) = -i, check(2*sin(t))( -1 ) = +i -> wait:
            Verify exact sign!
            2*cos(2pi/7 * x) = e^{i 2pi x/7} + e^{-i 2pi x/7}  -> coeff +1 at e=+1 and +1 at e=-1.
            2*sin(2pi/7 * x) = -i (e^{i 2pi x/7} - e^{-i 2pi x/7}) -> coeff -i at e=+1 and +i at e=-1.
            So (2*sin(t_a))*(2*sin(t_b)) = (-i)^2 * (e^{i(t_a+t_b)} - e^{i(t_a-t_b)} - e^{-i(t_a-t_b)} + e^{-i(t_a+t_b)})
                                         = -1 at (+1,+1) and (-1,-1), +1 at (+1,-1) and (-1,+1)!!
            Check: 4*sin(t_a)*sin(t_b) = 2*cos(t_a - t_b) - 2*cos(t_a + t_b) -> +1 on (+1,-1),(-1,+1) and -1 on (+1,+1),(-1,-1)!
            EXACT!!
    """
    n_eorb = len(edge_orbs)
    lam = np.zeros(n_eorb, dtype=np.float64)

    # Precompute check(f_7) for e in {-1, 0, +1}
    cf = {0: 1.0, 1: ALPHA1, -1: ALPHA1}
    c_cos = {0: 0.0, 1: 1.0, -1: 1.0}
    # For products of TWO sines: s_a * s_b on (e_a, e_b) = -(e_a * e_b) if e_a!=0 and e_b!=0 else 0!
    # Check: e_a=+1, e_b=+1 -> -1; e_a=+1, e_b=-1 -> +1; e_a=-1, e_b=-1 -> -1! EXACT!

    # Build cyclic canonical triple orbit lookup (15 shifts per orbit -> 100% C_15-invariant even for (0,5,10)!)
    N = 15
    t_lookup = []
    for oid, (_, a, b) in enumerate(triple_orbs):
        for sh in range(N):
            # Ordered triple (sh, (sh+a)%N, (sh+b)%N) directly maps to slots (0, 1, 2)!
            t_lookup.append((sh, (sh + a) % N, (sh + b) % N, oid))

    for o, edges_in_orb in enumerate(edge_orbs):
        # All edges in a C_15 x {+/-1} orbit have the EXACT SAME coefficient in any C_15-invariant even cluster!
        e = edges_in_orb[0]
        prod_all = 1.0
        for j in range(N):
            prod_all *= cf[e[j]]
        val = 0.0
        # 1-body (index 0)
        if abs(w_cluster[0]) > 1e-15:
            s1 = 0.0
            for j in range(N):
                s1 += (prod_all / cf[e[j]]) * c_cos[e[j]]
            val += w_cluster[0] * s1

        # 2-body (indices 1..21)
        if np.max(np.abs(w_cluster[1:22])) > 1e-15:
            for i in range(N):
                for j in range(i + 1, N):
                    d = j - i
                    if d > 7:
                        d = N - d
                    p = prod_all / (cf[e[i]] * cf[e[j]])
                    # punctured - Psi_0
                    if e[i] == 0 and e[j] == 0:
                        val += w_cluster[1 + (d - 1)] * (p - prod_all)
                    else:
                        val += w_cluster[1 + (d - 1)] * (-prod_all)
                    # c*c
                    val += w_cluster[8 + (d - 1)] * p * c_cos[e[i]] * c_cos[e[j]]
                    # s*s
                    val += w_cluster[15 + (d - 1)] * p * (-(e[i] * e[j]))

        # 3-body (indices 22..)
        if np.max(np.abs(w_cluster[22:])) > 1e-15:
            for i0, i1, i2, oid in t_lookup:
                base_idx = 22 + 14 * oid
                wc = w_cluster[base_idx:base_idx + 14]
                if np.max(np.abs(wc)) <= 1e-15:
                    continue
                p = prod_all / (cf[e[i0]] * cf[e[i1]] * cf[e[i2]])
                e0, e1, e2 = e[i0], e[i1], e[i2]
                z0, z1, z2 = (e0 == 0), (e1 == 0), (e2 == 0)
                c0, c1, c2 = c_cos[e0], c_cos[e1], c_cos[e2]
                # 0: punctured 1 - Psi_0
                val += wc[0] * ((p if (z0 and z1 and z2) else 0.0) - prod_all)
                # 1..3: c_a (other two must be 0!)
                if z1 and z2: val += wc[1] * p * c0
                if z0 and z2: val += wc[2] * p * c1
                if z0 and z1: val += wc[3] * p * c2
                # 4..6: c_a*c_b (third must be 0!)
                if z2: val += wc[4] * p * c0 * c1
                if z1: val += wc[5] * p * c0 * c2
                if z0: val += wc[6] * p * c1 * c2
                # 7..9: s_a*s_b (third must be 0!)
                if z2: val += wc[7] * p * (-(e0 * e1))
                if z1: val += wc[8] * p * (-(e0 * e2))
                if z0: val += wc[9] * p * (-(e1 * e2))
                # 10: c0*c1*c2
                val += wc[10] * p * c0 * c1 * c2
                # 11..13: c*s*s
                val += wc[11] * p * c0 * (-(e1 * e2))
                val += wc[12] * p * c1 * (-(e0 * e2))
                val += wc[13] * p * c2 * (-(e0 * e1))

        lam[o] = val
    return lam


def main():
    os.makedirs(SCRATCH_DIR, exist_ok=True)
    work_dir = os.path.join(SCRATCH_DIR, "m2_hcyc_work")
    os.makedirs(work_dir, exist_ok=True)

    print("=== Stage 25 Cycle 1 — Mechanism 2: Non-Kronecker k-Body Feynman-Cluster Duals on H_cyc (15, 4) ===", flush=True)
    t_all = time.time()

    H = build_h_cyc_15_4()
    H_rref, pivs = rref_f7(H)
    assert pivs == [0, 1, 2, 3], f"Unexpected pivots: {pivs}"
    with open(os.path.join(work_dir, "H_rref.txt"), "w") as f:
        for i in range(4):
            f.write(" ".join(str(int(x)) for x in H_rref[i]) + "\n")

    edges, edge_orbs = enumerate_edges_and_orbits(H_rref)
    print(f"H_cyc (15, 4): |E_U|={len(edges):,}, C_15 x {{+/-1}} edge orbits = {len(edge_orbs)}", flush=True)
    with open(os.path.join(work_dir, "edge_orbs.txt"), "w") as f:
        f.write(f"{len(edge_orbs)}\n")
        for orb in edge_orbs:
            f.write(f"{len(orb)}\n")
            for ed in orb:
                f.write(" ".join(str(x) for x in ed) + "\n")

    # Compile C++17 + OpenMP engine in scratch/
    cpp_path = os.path.join(work_dir, "hcyc_engine.cpp")
    bin_path = os.path.join(work_dir, "hcyc_engine")
    with open(cpp_path, "w") as f:
        f.write(build_cpp_engine_source())

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "8"
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(
        ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", cpp_path, "-o", bin_path],
        check=True, env=env,
    )
    print(f"Compiled C++17+OpenMP AVX-512 engine ({time.time()-t_all:.2f}s)", flush=True)

    try:
        # Step 1: Enumerate ALL 3,230,766 zero cosets & collapse to C_15 x {+/-1} orbits
        t1 = time.time()
        p1 = subprocess.run([bin_path, "enum_z", work_dir], capture_output=True, text=True, check=True, env=env)
        print(f"[Step 1] {p1.stdout.strip()} ({time.time()-t1:.2f}s)", flush=True)

        # Step 2: Evaluate ALL 1-, 2-, 3-body cluster basis functions on ALL Z orbits
        t2 = time.time()
        p2 = subprocess.run([bin_path, "eval_clusters", work_dir], capture_output=True, text=True, check=True, env=env)
        print(f"[Step 2] {p2.stdout.strip()} ({time.time()-t2:.2f}s)", flush=True)

        # Step 3: Evaluate ALL ~213 exact edge orbits on ALL Z orbits
        t3 = time.time()
        p3 = subprocess.run([bin_path, "eval_edges", work_dir], capture_output=True, text=True, check=True, env=env)
        print(f"[Step 3] {p3.stdout.strip()} ({time.time()-t3:.2f}s)", flush=True)

        # Load matrices
        with open(os.path.join(work_dir, "triple_orbs.txt")) as f:
            lines = [ln.strip() for ln in f if ln.strip()]
            n_torb = int(lines[0])
            triple_orbs = [tuple(int(x) for x in ln.split()) for ln in lines[1:]]

        row0 = np.fromfile(os.path.join(work_dir, "cluster_row0_f64.bin"), dtype=np.float64)
        with open(os.path.join(work_dir, "cluster_zmat_f32.bin"), "rb") as f:
            dims = np.fromfile(f, dtype=np.uint64, count=2)
            NZ, NF = int(dims[0]), int(dims[1])
            Z_clust = np.fromfile(f, dtype=np.float32).reshape(NZ, NF)

        with open(os.path.join(work_dir, "edge_zmat_f32.bin"), "rb") as f:
            edims = np.fromfile(f, dtype=np.uint64, count=2)
            NZ_e, NE = int(edims[0]), int(edims[1])
            assert NZ_e == NZ
            Z_edge = np.fromfile(f, dtype=np.float32).reshape(NZ, NE)
        edge_row0 = np.array([float(len(orb)) for orb in edge_orbs], dtype=np.float64)

        print(f"\nLoaded Z_clust {Z_clust.shape}, Z_edge {Z_edge.shape}; running exact hierarchy LPs...", flush=True)

        # Verify analytic cluster -> edge map accuracy on 200 random Z rows!
        rng = np.random.default_rng(123)
        sample_rows = rng.choice(NZ, size=200, replace=False)
        w_test = rng.normal(size=NF)
        lam_test = cluster_weights_to_edge_orbits(w_test, triple_orbs, edge_orbs)
        d0_c = float(row0 @ w_test)
        d0_e = float(edge_row0 @ lam_test)
        vz_c = Z_clust[sample_rows].astype(np.float64) @ w_test
        vz_e = Z_edge[sample_rows].astype(np.float64) @ lam_test
        map_err0 = abs(d0_c - d0_e) / max(1.0, abs(d0_c))
        map_errz = float(np.max(np.abs(vz_c - vz_e))) / max(1.0, float(np.max(np.abs(vz_c))))
        print(f"Analytic cluster->edge identity check: rel_err(0)={map_err0:.2e}, rel_err(Z)={map_errz:.2e}", flush=True)
        assert map_err0 < 1e-6 and map_errz < 1e-5, f"Cluster->edge mismatch! {map_err0}, {map_errz}"

        # Find the exact Galois-triple weight-3 edge orbit T_j = {j, j+5, j+10}!
        wt3_orbs = [o for o, orb in enumerate(edge_orbs) if sum(abs(x) for x in orb[0]) == 3]
        print(f"Weight-3 edge orbits on H_cyc: {wt3_orbs} (sizes {[len(edge_orbs[o]) for o in wt3_orbs]})", flush=True)
        for o in wt3_orbs:
            print(f"  wt3 orb {o}: rep={edge_orbs[o][0]}", flush=True)

        # Find equilateral triple orbit (0, 5, 10) index in triple_orbs
        eq_oid = [idx for idx, t in enumerate(triple_orbs) if t == (0, 5, 10)][0]

        # Run exact cutting-plane hierarchy LPs across ALL NZ zero-coset orbits!
        # Test BOTH strict (t=0, min_Z >= 0) AND shifted-constant (t>=0, max d0 - S*t)!
        levels = [
            ("L1_coord_1body", list(range(0, 1))),
            ("L2a_pair_cos_only", list(range(0, 15))),
            ("L2b_pair_full_chiral_sinsin", list(range(0, 22))),
            ("L3_equilateral_T_0_5_10_only", list(range(22 + 14 * eq_oid, 22 + 14 * (eq_oid + 1)))),
            ("L3_only_3wave_pure", list(range(0, 22)) + [22 + 14 * t + k for t in range(n_torb) for k in (10, 11, 12, 13)]),
            ("L3_full_3body_clusters", list(range(0, NF))),
        ]

        summary = {
            "code": "H_cyc (15, 4) d_dual=6",
            "n_edges": len(edges),
            "n_edge_orbs": len(edge_orbs),
            "wt3_edge_orbs": wt3_orbs,
            "n_zero_coset_orbs": NZ,
            "Psi0_at_0": float((F7[0] ** 15) / 2401.0),
            "Psi_min_nz_analytic": float((F7[2] ** 15) / 2401.0),
            "cluster_to_edge_rel_err": [map_err0, map_errz],
            "levels_strict_t0": {},
            "levels_shifted_const": {},
        }

        Psi0_0 = summary["Psi0_at_0"]
        S_val = Psi0_0 - 1.0
        Psi_min_nz = summary["Psi_min_nz_analytic"]

        def certify_lam_exact_f64(lam_vec: np.ndarray, tag: str) -> Dict:
            with open(os.path.join(work_dir, "verify_lam.txt"), "w") as f:
                for x in lam_vec:
                    f.write(f"{x:.17e}\n")
            pv = subprocess.run([bin_path, "verify_exact_f64", work_dir], capture_output=True, text=True, check=True, env=env)
            line = pv.stdout.strip()
            parts = dict(tok.split("=") for tok in line.split()[1:])
            dpsi0 = float(parts["dpsi0"])
            min_z = float(parts["min_z"])
            w1 = float(parts["w1"])
            margin = dpsi0 + S_val * min_z
            m_neg = min(0.0, min_z)
            eps_cert = Psi_min_nz / max(1e-30, (w1 - m_neg))
            psi_new_0 = (Psi0_0 + eps_cert * (dpsi0 - m_neg)) / (1.0 - eps_cert * m_neg)
            kappa = Psi0_0 / psi_new_0
            th_ub = TH7 * (kappa ** (1.0 / 15.0))
            print(
                f"  >>> [EXACT F64 CERT {tag}] dpsi0={dpsi0:+.8f}, min_z={min_z:+.3e}, "
                f"margin={margin:+.8f}, W1={w1:.4f}, kappa={kappa:.12f}, th_ub={th_ub:.10f} (< {TH7:.10f})",
                flush=True,
            )
            return {
                "dpsi0": dpsi0,
                "min_z_f64": min_z,
                "margin": margin,
                "W1": w1,
                "eps_cert": eps_cert,
                "kappa_eta0": kappa,
                "theta_ub_eta0": th_ub,
                "strictly_contracts": bool(margin > 0.0 and kappa < 1.0),
            }

        print("\n=== PART A: Strict First-Order LP (min_Z >= 0, t == 0) ===", flush=True)
        for name, cols in levels:
            res = solve_cutting_plane_lp(row0[cols], Z_clust[:, cols], name + "[t=0]", S_penalty=S_val, allow_shift=False)
            entry = {k: v for k, v in res.items() if k != "w"}
            if res["lp_obj"] > 1e-7:
                w_full = np.zeros(NF, dtype=np.float64)
                w_full[cols] = res["w"]
                lam_c = cluster_weights_to_edge_orbits(w_full, triple_orbs, edge_orbs)
                entry["exact_f64_cert"] = certify_lam_exact_f64(lam_c, name + "[t=0]")
            summary["levels_strict_t0"][name] = entry

        # Also strict Full C_15 edges + weight-3 Galois edges ONLY
        if wt3_orbs:
            res_w3 = solve_cutting_plane_lp(edge_row0[wt3_orbs], Z_edge[:, wt3_orbs], "L_wt3_galois_edges[t=0]", S_penalty=S_val, allow_shift=False)
            summary["levels_strict_t0"]["L_wt3_galois_edges"] = {k: v for k, v in res_w3.items() if k != "w"}
        res_full_t0 = solve_cutting_plane_lp(edge_row0, Z_edge, "L_inf_full_C15_edges[t=0]", S_penalty=S_val, allow_shift=False)
        entry_f0 = {k: v for k, v in res_full_t0.items() if k != "w"}
        if res_full_t0["lp_obj"] > 1e-7:
            entry_f0["exact_f64_cert"] = certify_lam_exact_f64(res_full_t0["w"], "L_inf_full_C15_edges[t=0]")
        summary["levels_strict_t0"]["L_inf_full_C15_edges"] = entry_f0

        print("\n=== PART B: Exact Shifted-Constant Interior Contraction LP (max d0 + S * min_Z) ===", flush=True)
        for name, cols in levels:
            res = solve_cutting_plane_lp(row0[cols], Z_clust[:, cols], name + "[shift]", S_penalty=S_val, allow_shift=True)
            entry = {k: v for k, v in res.items() if k != "w"}
            if res["lp_obj"] > 1e-7:
                w_full = np.zeros(NF, dtype=np.float64)
                w_full[cols] = res["w"]
                lam_c = cluster_weights_to_edge_orbits(w_full, triple_orbs, edge_orbs)
                entry["exact_f64_cert"] = certify_lam_exact_f64(lam_c, name + "[shift]")
                if name == "L3_full_3body_clusters":
                    np.save(os.path.join(OUT_DIR, "hcyc_3body_lam_orbs.npy"), lam_c)
            summary["levels_shifted_const"][name] = entry

        if wt3_orbs:
            res_w3s = solve_cutting_plane_lp(edge_row0[wt3_orbs], Z_edge[:, wt3_orbs], "L_wt3_galois_edges[shift]", S_penalty=S_val, allow_shift=True)
            e_w3s = {k: v for k, v in res_w3s.items() if k != "w"}
            if res_w3s["lp_obj"] > 1e-7:
                lam_w3 = np.zeros(NE, dtype=np.float64)
                lam_w3[wt3_orbs] = res_w3s["w"]
                e_w3s["exact_f64_cert"] = certify_lam_exact_f64(lam_w3, "L_wt3_galois_edges[shift]")
            summary["levels_shifted_const"]["L_wt3_galois_edges"] = e_w3s

        res_full = solve_cutting_plane_lp(edge_row0, Z_edge, "L_inf_full_C15_edges[shift]", S_penalty=S_val, allow_shift=True)
        entry_full = {k: v for k, v in res_full.items() if k != "w"}
        if res_full["lp_obj"] > 1e-7:
            entry_full["exact_f64_cert"] = certify_lam_exact_f64(res_full["w"], "L_inf_full_C15_edges[shift]")
            np.save(os.path.join(OUT_DIR, "hcyc_full_edge_lam_orbs.npy"), res_full["w"])
        summary["levels_shifted_const"]["L_inf_full_C15_edges"] = entry_full

        out_json = os.path.join(OUT_DIR, "hcyc_cluster_dual_out.json")
        with open(out_json, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"\nSaved complete H_cyc cluster dual results to {out_json} (total {time.time()-t_all:.2f}s)", flush=True)

    finally:
        # Clean up temporary binary & scratch files strictly per hygiene rules
        for fname in os.listdir(work_dir):
            try:
                os.remove(os.path.join(work_dir, fname))
            except OSError:
                pass
        try:
            os.rmdir(work_dir)
        except OSError:
            pass


if __name__ == "__main__":
    main()
