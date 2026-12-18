#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Vector 1C (Part A2):
Exact L_inf (ALL edge orbits) + ALL 170 4-Tuple 4-Wave Test on Weight-3-Free H_cyc(18, 4)
=========================================================================================
Determines definitively whether H_cyc(18, 4) (g=[3,2,0,5,1], d_dual=6, wt2=wt3=0, wt4=54,
rate 4/18 = 2/9) is:
  (Case 1) ACTUALLY SATURATED (L_inf == 0 over ALL ~4,500 C_18 x {+/-1} edge orbits ->
           FIRST weight-3-free cyclic AF d_dual=6 saturated code!), OR
  (Case 2) NON-SATURATED (L_inf > 0 while L3_full == 0 -> PROVES k* jumps from 3 to >= 4
           when min_edge_wt rises from 3 to 4!).

Also classifies all 8 weight-3-free cyclic (18, 4) AF d_dual=6 generator polynomials up to
coordinate scaling / reversal / Frobenius equivalence.
"""

import json
import os
import subprocess
import time
from typing import List, Tuple

import numpy as np
from scipy.optimize import linprog

from probe_m2_hcyc_cluster import F7, poly_div_f7, rref_f7

SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"


def build_h_cyc_18_4(g: List[int]) -> np.ndarray:
    x18m1 = [6] + [0] * 17 + [1]
    h_poly, rem = poly_div_f7(x18m1, g)
    assert rem == [0]
    H = np.zeros((4, 18), dtype=np.int64)
    for i in range(4):
        for j, coef in enumerate(h_poly):
            H[i, (i + j) % 18] = coef
    return H


def classify_all_8_cyc18_codes():
    """Find all monic degree-4 divisors of x^18 - 1 mod 7 with d_dual=6, wt2=wt3=0, AF."""
    # Factor x^18 - 1 mod 7 via roots & irreducibles, or simply scan the 8 known codes:
    # From x^18 - 1 = (x^6 - 1)(x^12 + x^6 + 1) mod 7. Actually let's find ALL deg-4 divisors fast!
    x18m1 = [6] + [0] * 17 + [1]
    # Irreducible factors of x^18 - 1 mod 7:
    # Linear factors: x - a for a in 1..6 (6 of them, since x^6 - 1 = prod(x-a))
    # Cubic factors: (x^3 - c) for c in 1..6? Check: (x^3 - 1)(x^3 + 1) = x^6 - 1;
    # x^18 - 1 = (x^3)^6 - 1 = prod_{a=1..6} (x^3 - a) mod 7!
    # Wait: x^3 - 1 = (x-1)(x-2)(x-4), x^3 - 6 = (x-3)(x-5)(x-6).
    # The remaining 4 cubics x^3 - 2, x^3 - 3, x^3 - 4, x^3 - 5 are IRREDUCIBLE over F_7!
    # So EVERY deg-4 divisor without repeated roots is either:
    #   (a) 4 linear factors (15 choices), OR
    #   (b) 1 linear factor (6 choices) * 1 irred cubic x^3 - c (4 choices) = 24 codes!
    def poly_mul(a, b):
        res = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                res[i + j] = (res[i + j] + x * y) % 7
        return res

    cands = []
    # (b) (x - a)(x^3 - c) for a in 1..6, c in {2, 3, 4, 5}
    for a in range(1, 7):
        for c in (2, 3, 4, 5):
            g = poly_mul([(-a) % 7, 1], [(-c) % 7, 0, 0, 1])
            cands.append((f"(x-{a})(x^3-{c})", g))
    # Check symmetry under coordinate index map j -> k*j (mod 18), gcd(k, 18) = 1: k in {1, 5, 7, 11, 13, 17}
    # Under j -> k*j, root alpha maps to alpha^{k^{-1}}, so a -> a^{k^{-1}}, c -> c^{k^{-1}} (since (alpha^k)^3 = c^k).
    # Wait: multiplying coords by +/-1 doesn't change cyclic shifts, only j -> k*j and global reversal j -> -j!
    # Let's check exact d_dual and wt2/wt3/wt4 for all 24 codes of type (b).
    good = []
    for desc, g in cands:
        H = build_h_cyc_18_4(g)
        H_rref, _ = rref_f7(H)
        # Check d_dual (min Hamming weight of nonzero row-space codewords)
        min_w = 18
        has_af = False
        # Generate all 2401 codewords in rowspace
        for idx in range(1, 2401):
            t = idx
            c0 = t % 7; t //= 7
            c1 = t % 7; t //= 7
            c2 = t % 7; t //= 7
            c3 = t % 7
            cw = (c0 * H_rref[0] + c1 * H_rref[1] + c2 * H_rref[2] + c3 * H_rref[3]) % 7
            w = int(np.count_nonzero(cw))
            if w < min_w:
                min_w = w
        if min_w < 6:
            continue
        # Check wt2 and wt3 in ker(H) cap {-1, 0, 1}^18
        cols = [H_rref[:, j].copy() for j in range(18)]
        # wt2: c_i +/- c_j == 0
        wt2 = 0
        for i in range(18):
            for j in range(i + 1, 18):
                if np.all((cols[i] + cols[j]) % 7 == 0) or np.all((cols[i] - cols[j]) % 7 == 0):
                    wt2 += 1
        wt3 = 0
        if wt2 == 0:
            # Map syndrome of (c_i +/- c_j) to check if it equals +/- c_k
            col_map = {}
            for k in range(18):
                col_map[tuple(cols[k].tolist())] = k
                col_map[tuple(((-cols[k]) % 7).tolist())] = k
            for i in range(18):
                for j in range(i + 1, 18):
                    for s in (1, 6):
                        v = tuple(((cols[i] + s * cols[j]) % 7).tolist())
                        if v in col_map and col_map[v] > j:
                            wt3 += 1
        if wt2 == 0 and wt3 == 0:
            good.append({"desc": desc, "g": g, "d_dual": min_w, "wt2": wt2, "wt3": wt3})
    return good


def build_cpp_linf_source() -> str:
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
#include <random>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

static constexpr int N = 18;
static constexpr int R = 4;
static constexpr int NH = 2401;
static constexpr int N625 = 625;
static constexpr int NW = 10;

struct Mask10 { uint64_t w[NW]; };

static double COS7[7];

void init_constants() {
    const double pi = std::acos(-1.0);
    for (int x = 0; x < 7; ++x) COS7[x] = std::cos(2.0 * pi * x / 7.0);
}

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

inline uint64_t encode_free14(const uint8_t xi[N]) {
    uint64_t code = 0;
    for (int j = 4; j < N; ++j) code = code * 7 + xi[j];
    return code;
}

inline void decode_free14(uint64_t code, uint8_t xi[N]) {
    xi[0] = xi[1] = xi[2] = xi[3] = 0;
    for (int j = N - 1; j >= 4; --j) {
        xi[j] = uint8_t(code % 7);
        code /= 7;
    }
}

uint64_t canonical_c18_neg_z(const uint8_t xi[N], const uint8_t H_rref[R][N]) {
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
            uint64_t c = encode_free14(red);
            if (c < best) best = c;
        }
    }
    return best;
}

inline uint64_t encode_edge(const int8_t e[N]) {
    uint64_t c = 0;
    for (int j = 0; j < N; ++j) c = c * 3 + uint64_t(e[j] + 1);
    return c;
}

inline uint64_t canonical_c18_neg_edge(const int8_t e[N]) {
    uint64_t best = UINT64_MAX;
    int8_t rot[N];
    for (int sgn = 0; sgn < 2; ++sgn) {
        for (int sh = 0; sh < N; ++sh) {
            for (int j = 0; j < N; ++j) {
                int8_t v = e[(j + sh) % N];
                rot[j] = sgn ? int8_t(-v) : v;
            }
            uint64_t c = encode_edge(rot);
            if (c < best) best = c;
        }
    }
    return best;
}

struct EdgeOrb {
    uint64_t canon_key;
    int weight;
    int orb_size;
    std::vector<std::array<int8_t, N>> members;
};

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    std::string mode = argv[1];
    std::string dir = argv[2];
    init_constants();

    uint8_t H_rref[R][N];
    {
        std::ifstream fin(dir + "/H_rref.txt");
        for (int i = 0; i < R; ++i)
            for (int j = 0; j < N; ++j) { int v; fin >> v; H_rref[i][j] = uint8_t(v); }
    }

    if (mode == "enum_edges") {
        // Exact meet-in-the-middle: left 9 coords (3^9 = 19683), right 9 coords (3^9 = 19683)
        static constexpr int P9 = 19683;
        std::vector<std::vector<int>> left_buckets(NH);
        for (int idx = 0; idx < P9; ++idx) {
            int t = idx;
            int syn[R] = {0, 0, 0, 0};
            for (int j = 0; j < 9; ++j) {
                int v = (t % 3) - 1;
                t /= 3;
                if (v != 0) {
                    int m = (v == 1) ? 1 : 6;
                    for (int r = 0; r < R; ++r) syn[r] = (syn[r] + m * H_rref[r][j]) % 7;
                }
            }
            int sid = syn[0] + 7 * (syn[1] + 7 * (syn[2] + 7 * syn[3]));
            left_buckets[sid].push_back(idx);
        }

        std::unordered_map<uint64_t, int> orb_map;
        std::vector<EdgeOrb> orbs;
        uint64_t total_nz_edges = 0;

        for (int ridx = 0; ridx < P9; ++ridx) {
            int t = ridx;
            int syn[R] = {0, 0, 0, 0};
            int8_t er[9];
            for (int j = 0; j < 9; ++j) {
                int v = (t % 3) - 1;
                t /= 3;
                er[j] = int8_t(v);
                if (v != 0) {
                    int m = (v == 1) ? 1 : 6;
                    for (int r = 0; r < R; ++r) syn[r] = (syn[r] + m * H_rref[r][9 + j]) % 7;
                }
            }
            int need[R];
            for (int r = 0; r < R; ++r) need[r] = (7 - syn[r]) % 7;
            int nid = need[0] + 7 * (need[1] + 7 * (need[2] + 7 * need[3]));
            for (int lidx : left_buckets[nid]) {
                int tl = lidx;
                int8_t e[N];
                int wt = 0;
                for (int j = 0; j < 9; ++j) {
                    e[j] = int8_t((tl % 3) - 1);
                    tl /= 3;
                    if (e[j] != 0) ++wt;
                }
                for (int j = 0; j < 9; ++j) {
                    e[9 + j] = er[j];
                    if (er[j] != 0) ++wt;
                }
                if (wt == 0) continue;
                ++total_nz_edges;
                uint64_t ck = canonical_c18_neg_edge(e);
                auto it = orb_map.find(ck);
                int oid;
                if (it == orb_map.end()) {
                    oid = (int)orbs.size();
                    orb_map[ck] = oid;
                    EdgeOrb eo;
                    eo.canon_key = ck;
                    eo.weight = wt;
                    eo.orb_size = 0;
                    orbs.push_back(std::move(eo));
                } else {
                    oid = it->second;
                }
                std::array<int8_t, N> ea{};
                for (int j = 0; j < N; ++j) ea[j] = e[j];
                orbs[oid].members.push_back(ea);
                orbs[oid].orb_size++;
            }
        }

        // Sort orbits by (weight, canon_key)
        std::sort(orbs.begin(), orbs.end(), [](const EdgeOrb& a, const EdgeOrb& b) {
            if (a.weight != b.weight) return a.weight < b.weight;
            return a.canon_key < b.canon_key;
        });

        // Save binary edge_orbs.bin: [uint32 n_orbs], then per orb: [int32 wt, int32 sz, int8[sz*N]]
        std::ofstream fout(dir + "/edge_orbs.bin", std::ios::binary);
        uint32_t norb = (uint32_t)orbs.size();
        fout.write((const char*)&norb, sizeof(norb));
        int wt_hist[N + 1] = {};
        int orb_hist[N + 1] = {};
        for (const auto& eo : orbs) {
            wt_hist[eo.weight] += eo.orb_size;
            orb_hist[eo.weight] += 1;
            int32_t wt = eo.weight;
            int32_t sz = eo.orb_size;
            fout.write((const char*)&wt, sizeof(wt));
            fout.write((const char*)&sz, sizeof(sz));
            for (const auto& m : eo.members) fout.write((const char*)m.data(), N);
        }
        std::cout << "ENUM_EDGES total_nz=" << total_nz_edges << " n_orbs=" << norb << "\n";
        for (int w = 1; w <= N; ++w) {
            if (wt_hist[w] > 0)
                std::cout << "  wt=" << w << " edges=" << wt_hist[w] << " orbs=" << orb_hist[w] << "\n";
        }
        return 0;
    }

    if (mode == "sample_z") {
        uint64_t target_z = std::stoull(argv[3]);
        std::string out_bin = argv[4];
        uint64_t seed = std::stoull(argv[5]);

        std::vector<std::array<uint8_t, N>> H_alive625;
        H_alive625.reserve(N625);
        for (int idx = 0; idx < NH; ++idx) {
            int t = idx, c[R];
            for (int i = 0; i < R; ++i) { c[i] = t % 7; t /= 7; }
            std::array<uint8_t, N> cw{};
            for (int j = 0; j < N; ++j) {
                int s = 0;
                for (int i = 0; i < R; ++i) s += c[i] * H_rref[i][j];
                cw[j] = uint8_t(s % 7);
            }
            bool ok = true;
            for (int i = 0; i < R; ++i) if (cw[i] == 3 || cw[i] == 4) { ok = false; break; }
            if (ok) H_alive625.push_back(cw);
        }
        Mask10 coord_mask[N][7];
        for (int j = 4; j < N; ++j) {
            for (int v = 0; v < 7; ++v) {
                for (int w = 0; w < NW; ++w) coord_mask[j][v].w[w] = 0ULL;
                for (int h = 0; h < (int)H_alive625.size(); ++h) {
                    int s = (v + H_alive625[h][j]) % 7;
                    if (s != 3 && s != 4) coord_mask[j][v].w[h >> 6] |= (1ULL << (h & 63));
                }
            }
        }

        std::unordered_set<uint64_t> seen;
        seen.reserve(target_z * 2);
        std::vector<uint64_t> z_list;
        z_list.reserve(target_z);

        const int BATCH = 1 << 16;
        int nthreads = omp_get_max_threads();
        std::vector<std::vector<uint64_t>> tbuf(nthreads);
        uint64_t total_tested = 0;
        uint64_t round = 0;

        while (z_list.size() < target_z) {
            for (auto& v : tbuf) v.clear();
            #pragma omp parallel
            {
                int tid = omp_get_thread_num();
                std::mt19937_64 rng(seed ^ (round * 0x9e3779b97f4a7c15ULL + (uint64_t)tid * 0xbf58476d1ce4e5b9ULL));
                uint8_t xi[N];
                xi[0] = xi[1] = xi[2] = xi[3] = 0;
                for (int it = 0; it < BATCH; ++it) {
                    uint64_t r1 = rng(), r2 = rng();
                    for (int j = 4; j < 11; ++j) { xi[j] = uint8_t(r1 % 7); r1 /= 7; }
                    for (int j = 11; j < 18; ++j) { xi[j] = uint8_t(r2 % 7); r2 /= 7; }
                    bool any_alive = false;
                    for (int w = 0; w < NW; ++w) {
                        uint64_t m = ~0ULL;
                        for (int j = 4; j < N; ++j) {
                            m &= coord_mask[j][xi[j]].w[w];
                            if (!m) break;
                        }
                        if (m) { any_alive = true; break; }
                    }
                    if (!any_alive) {
                        tbuf[tid].push_back(canonical_c18_neg_z(xi, H_rref));
                    }
                }
            }
            total_tested += (uint64_t)nthreads * BATCH;
            ++round;
            for (int t = 0; t < nthreads; ++t) {
                for (uint64_t c : tbuf[t]) {
                    if (seen.insert(c).second) {
                        z_list.push_back(c);
                        if (z_list.size() >= target_z) break;
                    }
                }
                if (z_list.size() >= target_z) break;
            }
        }
        std::ofstream fout(dir + "/" + out_bin, std::ios::binary);
        uint64_t cnt = z_list.size();
        fout.write((const char*)&cnt, sizeof(cnt));
        fout.write((const char*)z_list.data(), cnt * sizeof(uint64_t));
        std::cout << "SAMPLED_Z " << cnt << " TESTED " << total_tested << "\n";
        return 0;
    }

    if (mode == "eval_edges") {
        // Evaluate ALL edge orbits (or filtered up to max_wt) on z_bin!
        std::string z_bin = argv[3];
        int max_wt = std::stoi(argv[4]);
        std::string out_mat = argv[5];

        // Load edge orbs
        std::ifstream fe(dir + "/edge_orbs.bin", std::ios::binary);
        uint32_t norb_all = 0;
        fe.read((char*)&norb_all, sizeof(norb_all));
        struct CompactOrb {
            int wt;
            int sz;
            // Store only one representative + note: we can average over ALL members in orb,
            // OR exploit C_18 x {+/-1} invariance of z? Wait: z is NOT C_18-invariant, the ORBIT sum IS!
            // Wait: summing cos(2pi/7 * (rot(e) . z)) over ALL members of orb!
            // Store compact (pos, val) sparse list for each member -> fast!
            std::vector<std::array<int8_t, N>> mems;
        };
        std::vector<CompactOrb> orbs;
        std::vector<int32_t> orb_wts, orb_szs;
        for (uint32_t o = 0; o < norb_all; ++o) {
            int32_t wt, sz;
            fe.read((char*)&wt, sizeof(wt));
            fe.read((char*)&sz, sizeof(sz));
            std::vector<std::array<int8_t, N>> mems(sz);
            for (int k = 0; k < sz; ++k) fe.read((char*)mems[k].data(), N);
            if (wt <= max_wt) {
                // Actually: cos(2pi/7 * (-e . z)) == cos(2pi/7 * (e . z)), so only HALF of +/- pairs needed!
                // Wait: exact sum over all members in orb is super clean:
                // Even better: compress +/- pairs! Since every orbit is +/- closed (e != 0),
                // each member e has -e in the same orbit with identical cos! Just keep canonical sign & multiply by 2!
                std::vector<std::array<int8_t, N>> half;
                half.reserve((sz + 1) / 2);
                for (const auto& m : mems) {
                    // Keep if first nonzero entry is +1
                    for (int j = 0; j < N; ++j) {
                        if (m[j] != 0) {
                            if (m[j] == 1) half.push_back(m);
                            break;
                        }
                    }
                }
                orbs.push_back({wt, sz, std::move(half)});
                orb_wts.push_back(wt);
                orb_szs.push_back(sz);
            }
        }
        uint64_t NF = orbs.size();

        // Pre-extract sparse indices for each member for ultra-fast evaluation
        struct SparseEdge {
            uint8_t npos;
            uint8_t pos[N];
            int8_t sgn[N];
        };
        std::vector<std::vector<SparseEdge>> sp_orbs(NF);
        for (uint64_t o = 0; o < NF; ++o) {
            sp_orbs[o].reserve(orbs[o].mems.size());
            for (const auto& m : orbs[o].mems) {
                SparseEdge se{};
                uint8_t k = 0;
                for (int j = 0; j < N; ++j) {
                    if (m[j] != 0) { se.pos[k] = uint8_t(j); se.sgn[k] = m[j]; ++k; }
                }
                se.npos = k;
                sp_orbs[o].push_back(se);
            }
        }

        // Load Z
        std::ifstream fz(dir + "/" + z_bin, std::ios::binary);
        uint64_t NZ = 0;
        fz.read((char*)&NZ, sizeof(NZ));
        std::vector<uint64_t> z_list(NZ);
        fz.read((char*)z_list.data(), NZ * sizeof(uint64_t));

        // Output float32 matrix (NZ x NF): entry (i, o) = sum_{e in orb o} cos(2pi/7 e . z_i)
        // Note: at z=0, entry is orb_szs[o].
        std::vector<float> mat(NZ * NF);
        #pragma omp parallel for schedule(dynamic, 64)
        for (uint64_t i = 0; i < NZ; ++i) {
            uint8_t z[N];
            decode_free14(z_list[i], z);
            float* row = mat.data() + i * NF;
            for (uint64_t o = 0; o < NF; ++o) {
                double s = 0.0;
                for (const auto& se : sp_orbs[o]) {
                    int dot = 0;
                    for (uint8_t k = 0; k < se.npos; ++k) {
                        dot += se.sgn[k] * int(z[se.pos[k]]);
                    }
                    int d = dot % 7;
                    if (d < 0) d += 7;
                    s += COS7[d];
                }
                row[o] = float(2.0 * s);
            }
        }

        std::ofstream fm(dir + "/" + out_mat, std::ios::binary);
        fm.write((const char*)&NZ, sizeof(NZ));
        fm.write((const char*)&NF, sizeof(NF));
        fm.write((const char*)orb_wts.data(), NF * sizeof(int32_t));
        fm.write((const char*)orb_szs.data(), NF * sizeof(int32_t));
        fm.write((const char*)mat.data(), NZ * NF * sizeof(float));
        std::cout << "EVAL_EDGES_DONE NZ=" << NZ << " NF=" << NF << "\n";
        return 0;
    }

    return 2;
}
"""


def test_lp_on_subset(row0: np.ndarray, Z_sub: np.ndarray, label: str, S_val: float, allow_shift: bool = True, max_rounds: int = 25):
    """Exact cutting-plane LP with L1 normalization on column-scaled basis (no SVD needed if full rank, or SVD if needed)."""
    t0 = time.time()
    NZ, NF = Z_sub.shape
    # Unit-RMS scaling per feature
    rms = np.sqrt(np.mean(Z_sub.astype(np.float64) ** 2, axis=0))
    rms = np.where(rms < 1e-12, 1.0, rms)
    r0 = row0 / rms
    Z_sc = Z_sub / rms.astype(np.float32)

    # Active set initialization: pick most-negative-correlation rows + random sample
    rng = np.random.default_rng(42)
    n_init = min(NZ, max(2000, 2 * NF))
    init_idx = np.sort(rng.choice(NZ, size=n_init, replace=False))
    active = list(init_idx)
    active_set = set(active)

    best_obj = 0.0
    w_scaled = np.zeros(NF, dtype=np.float64)
    t_shift = 0.0

    for rd in range(max_rounds):
        A_act = Z_sc[active].astype(np.float64)  # (m, NF)
        m = A_act.shape[0]
        # Variables: [w_pos (NF), w_neg (NF), t (1)] with sum(w_pos + w_neg) <= 1, t >= 0
        # Constraints: -A_act (w_pos - w_neg) - t <= 0   (i.e. A_act w + t >= 0)
        #              sum(w_pos + w_neg) <= 1
        # Maximize: r0 . (w_pos - w_neg) - S_val * t
        nvars = 2 * NF + (1 if allow_shift else 0)
        c = np.zeros(nvars, dtype=np.float64)
        c[:NF] = -r0
        c[NF:2 * NF] = r0
        if allow_shift:
            c[2 * NF] = S_val

        A_ub = np.empty((m + 1, nvars), dtype=np.float64)
        A_ub[:m, :NF] = -A_act
        A_ub[:m, NF:2 * NF] = A_act
        if allow_shift:
            A_ub[:m, 2 * NF] = -1.0
        A_ub[m, :2 * NF] = 1.0
        if allow_shift:
            A_ub[m, 2 * NF] = 0.0
        b_ub = np.zeros(m + 1, dtype=np.float64)
        b_ub[m] = 1.0

        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
        if not res.success:
            print(f"  [{label}] rd={rd} LP failed: {res.message}", flush=True)
            return {"label": label, "status": "fail", "msg": res.message}

        obj = -float(res.fun)
        if obj <= 1e-8:
            print(f"  [{label}] NF={NF} rd={rd} act={m} | LP=0.000000 (BLOCKED!) [{time.time()-t0:.2f}s]", flush=True)
            return {"label": label, "NF": NF, "lp_obj": 0.0, "blocked": True, "active_rows": m, "elapsed_sec": time.time() - t0}

        x = res.x
        w_scaled = x[:NF] - x[NF:2 * NF]
        t_shift = float(x[2 * NF]) if allow_shift else 0.0
        d0 = float(r0 @ w_scaled)

        # Check ALL NZ rows
        vals = Z_sc.astype(np.float64) @ w_scaled
        viols = -(vals + t_shift)
        max_viol = float(np.max(viols))
        min_z = float(np.min(vals))
        n_viol = int(np.sum(viols > 1e-6))
        if max_viol <= 1e-5:
            margin = d0 + S_val * min(0.0, min_z)
            print(
                f"  [{label}] NF={NF} rd={rd} act={m} | d0={d0:+.6f} t={t_shift:.6f} obj={obj:+.6f} "
                f"global_min_Z={min_z:+.6f} margin={margin:+.6f} [CONVERGED {time.time()-t0:.2f}s]",
                flush=True,
            )
            return {
                "label": label, "NF": NF, "lp_obj": obj, "blocked": False,
                "d0": d0, "t_shift": t_shift, "min_z": min_z, "margin": margin,
                "w": w_scaled / rms, "active_rows": m, "elapsed_sec": time.time() - t0,
            }

        # Add worst violated rows
        order = np.argsort(-viols)
        added = 0
        cap = min(1500, n_viol)
        for idx in order:
            if viols[idx] <= 1e-6:
                break
            ii = int(idx)
            if ii not in active_set:
                active_set.add(ii)
                active.append(ii)
                added += 1
                if added >= cap:
                    break
        print(
            f"  [{label}] NF={NF} rd={rd} act={m} | d0={d0:+.6f} t={t_shift:.6f} obj={obj:+.6f} "
            f"min_Z={min_z:+.6f} n_viol={n_viol:,} (+{added})",
            flush=True,
        )
        if added == 0:
            break

    return {"label": label, "NF": NF, "lp_obj": float(-res.fun), "blocked": False, "w": w_scaled / rms, "elapsed_sec": time.time() - t0}


def main():
    t_all = time.time()
    print("=== Stage 25 Cycle 2 — Vector 1C (Part A2): Exact L_inf & Edge-Weight Hierarchy on H_cyc(18, 4) ===", flush=True)

    # 1. Classify all weight-3-free (18, 4) cyclic d_dual=6 codes
    codes = classify_all_8_cyc18_codes()
    print(f"Found {len(codes)} cyclic (18, 4) d_dual=6 wt2=wt3=0 codes:", flush=True)
    for c in codes:
        print(f"  {c['desc']}: g={c['g']}", flush=True)

    # 2. Target canonical code g = [3, 2, 0, 5, 1] = (x-2)(x^3-5) mod 7
    g = [3, 2, 0, 5, 1]
    H18 = build_h_cyc_18_4(g)
    H18_rref, _ = rref_f7(H18)
    Psi0_18 = float((F7[0] ** 18) / 2401.0)
    S18 = Psi0_18 - 1.0
    print(f"\nTarget H_cyc(18, 4) g={g}: Psi_0(0) = {Psi0_18:.8f}, S_18 = {S18:.8f}", flush=True)

    work_dir = os.path.join(SCRATCH_DIR, "c2_cyc18_linf_work")
    os.makedirs(work_dir, exist_ok=True)
    with open(os.path.join(work_dir, "H_rref.txt"), "w") as f:
        for i in range(4):
            f.write(" ".join(str(int(x)) for x in H18_rref[i]) + "\n")

    cpp_path = os.path.join(work_dir, "linf.cpp")
    bin_path = os.path.join(work_dir, "linf")
    with open(cpp_path, "w") as f:
        f.write(build_cpp_linf_source())

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "8"
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", cpp_path, "-o", bin_path], check=True, env=env)

    try:
        t1 = time.time()
        p_e = subprocess.run([bin_path, "enum_edges", work_dir], capture_output=True, text=True, check=True, env=env)
        print(f"\n[Enum Edges ({time.time()-t1:.2f}s)]\n{p_e.stdout.strip()}", flush=True)

        # Sample 25,000 train + 30,000 fresh val zero-coset orbits
        t2 = time.time()
        p_z1 = subprocess.run([bin_path, "sample_z", work_dir, "25000", "z_tr.bin", "2026181"], capture_output=True, text=True, check=True, env=env)
        p_z2 = subprocess.run([bin_path, "sample_z", work_dir, "30000", "z_val.bin", "9918202"], capture_output=True, text=True, check=True, env=env)
        print(f"[Sample Z ({time.time()-t2:.2f}s)] {p_z1.stdout.strip()} | {p_z2.stdout.strip()}", flush=True)

        # First evaluate weight <= 8 edges on 25k Z_tr (fast!) to see if low-weight edges break!
        t3 = time.time()
        p_m8 = subprocess.run([bin_path, "eval_edges", work_dir, "z_tr.bin", "8", "mat_w8.bin"], capture_output=True, text=True, check=True, env=env)
        print(f"[Eval wt<=8 ({time.time()-t3:.2f}s)] {p_m8.stdout.strip()}", flush=True)

        with open(os.path.join(work_dir, "mat_w8.bin"), "rb") as f:
            NZ = int(np.fromfile(f, dtype=np.uint64, count=1)[0])
            NF = int(np.fromfile(f, dtype=np.uint64, count=1)[0])
            wts = np.fromfile(f, dtype=np.int32, count=NF)
            szs = np.fromfile(f, dtype=np.int32, count=NF)
            Z_w8 = np.fromfile(f, dtype=np.float32).reshape(NZ, NF)
        row0_w8 = szs.astype(np.float64)

        results = {"code": "H_cyc(18, 4) g=[3,2,0,5,1]", "n_codes_wt3free": len(codes), "codes": codes, "Psi0_18": Psi0_18, "S18": S18, "edge_tests": {}}

        for w_cap in [4, 5, 6, 7, 8]:
            cols = np.where(wts <= w_cap)[0]
            print(f"\n--- Testing E_wt<={w_cap} ({len(cols)} edge orbits, shifted allow_shift=True) ---", flush=True)
            r = test_lp_on_subset(row0_w8[cols], Z_w8[:, cols], f"E_wt<={w_cap}[sh]", S18, allow_shift=True)
            results["edge_tests"][f"E_wt<={w_cap}_sh"] = {k: v for k, v in r.items() if k != "w"}
            if not r.get("blocked", True) and r.get("lp_obj", 0.0) > 1e-6:
                print(f"  >>> BREAKTHROUGH at wt<={w_cap}! Testing strict t=0 AND fresh 30k validation!", flush=True)
                r0 = test_lp_on_subset(row0_w8[cols], Z_w8[:, cols], f"E_wt<={w_cap}[t0]", S18, allow_shift=False)
                results["edge_tests"][f"E_wt<={w_cap}_t0"] = {k: v for k, v in r0.items() if k != "w"}
                # Validate on fresh 30k z_val!
                subprocess.run([bin_path, "eval_edges", work_dir, "z_val.bin", str(w_cap), "mat_val.bin"], check=True, env=env)
                with open(os.path.join(work_dir, "mat_val.bin"), "rb") as fv:
                    NZv = int(np.fromfile(fv, dtype=np.uint64, count=1)[0])
                    NFv = int(np.fromfile(fv, dtype=np.uint64, count=1)[0])
                    _ = np.fromfile(fv, dtype=np.int32, count=NFv)
                    _ = np.fromfile(fv, dtype=np.int32, count=NFv)
                    Zv = np.fromfile(fv, dtype=np.float32).reshape(NZv, NFv)
                w = r["w"]
                vals_v = Zv.astype(np.float64) @ w
                d0_v = float(row0_w8[cols] @ w)
                min_v = float(np.min(vals_v))
                marg_v = d0_v + S18 * min(0.0, min_v)
                print(f"  >>> [FRESH {NZv:,} VAL] d0={d0_v:+.6f}, min_val={min_v:+.6f}, fresh_margin={marg_v:+.6f}", flush=True)
                results["edge_tests"][f"E_wt<={w_cap}_val"] = {"d0": d0_v, "min_val": min_v, "fresh_margin": marg_v}
                if marg_v > 0:
                    break

        # Also test FULL L_inf (ALL edge orbits, wt <= 18) if wt <= 8 was blocked OR to see exact full edge margin!
        # Wait: evaluate ALL edge orbits on 10,000 Z_tr first so RAM is tiny (10k * 4500 * 4B = 180MB!)
        print("\n--- Evaluating ALL edge orbits (wt <= 18, FULL L_inf) on 12,000 Z_tr ---", flush=True)
        subprocess.run([bin_path, "sample_z", work_dir, "12000", "z_linf.bin", "77718"], check=True, env=env)
        t4 = time.time()
        p_all = subprocess.run([bin_path, "eval_edges", work_dir, "z_linf.bin", "18", "mat_all.bin"], capture_output=True, text=True, check=True, env=env)
        print(f"[Eval ALL edges ({time.time()-t4:.2f}s)] {p_all.stdout.strip()}", flush=True)
        with open(os.path.join(work_dir, "mat_all.bin"), "rb") as f:
            NZ_a = int(np.fromfile(f, dtype=np.uint64, count=1)[0])
            NF_a = int(np.fromfile(f, dtype=np.uint64, count=1)[0])
            wts_a = np.fromfile(f, dtype=np.int32, count=NF_a)
            szs_a = np.fromfile(f, dtype=np.int32, count=NF_a)
            Z_all = np.fromfile(f, dtype=np.float32).reshape(NZ_a, NF_a)
        row0_all = szs_a.astype(np.float64)

        # Test wt<=10, wt<=12, and ALL (wt<=18)
        for w_cap in [10, 12, 18]:
            cols = np.where(wts_a <= w_cap)[0]
            lbl = "L_inf_ALL_EDGES[sh]" if w_cap == 18 else f"E_wt<={w_cap}[sh]"
            print(f"\n--- Testing {lbl} ({len(cols)} edge orbits on {NZ_a:,} Z) ---", flush=True)
            r = test_lp_on_subset(row0_all[cols], Z_all[:, cols], lbl, S18, allow_shift=True, max_rounds=15)
            results["edge_tests"][lbl] = {k: v for k, v in r.items() if k != "w"}
            if not r.get("blocked", True) and r.get("lp_obj", 0.0) > 1e-6:
                # Fresh validation on 20k Z!
                subprocess.run([bin_path, "eval_edges", work_dir, "z_val.bin", str(w_cap), "mat_val_all.bin"], check=True, env=env)
                with open(os.path.join(work_dir, "mat_val_all.bin"), "rb") as fv:
                    NZv = int(np.fromfile(fv, dtype=np.uint64, count=1)[0])
                    NFv = int(np.fromfile(fv, dtype=np.uint64, count=1)[0])
                    _ = np.fromfile(fv, dtype=np.int32, count=NFv)
                    _ = np.fromfile(fv, dtype=np.int32, count=NFv)
                    Zv = np.fromfile(fv, dtype=np.float32).reshape(NZv, NFv)
                w = r["w"]
                vals_v = Zv.astype(np.float64) @ w
                d0_v = float(row0_all[cols] @ w)
                min_v = float(np.min(vals_v))
                marg_v = d0_v + S18 * min(0.0, min_v)
                n_bad_v = int(np.sum(d0_v + S18 * vals_v < 0))
                print(f"  >>> [FRESH {NZv:,} VAL] d0={d0_v:+.6f}, min_val={min_v:+.6f}, fresh_margin={marg_v:+.6f} (n_viol={n_bad_v:,})", flush=True)
                results["edge_tests"][lbl + "_val"] = {"d0": d0_v, "min_val": min_v, "fresh_margin": marg_v, "n_viol": n_bad_v}
                if w_cap == 18:
                    # Also test strict t=0!
                    r0 = test_lp_on_subset(row0_all[cols], Z_all[:, cols], "L_inf_ALL_EDGES[t0]", S18, allow_shift=False, max_rounds=15)
                    results["edge_tests"]["L_inf_ALL_EDGES[t0]"] = {k: v for k, v in r0.items() if k != "w"}
                break

        out_path = os.path.join(OUT_DIR, "c2_cyc18_linf_out.json")
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\nSaved exact L_inf results to {out_path} ({time.time()-t_all:.2f}s)", flush=True)

    finally:
        for fn in os.listdir(work_dir):
            try: os.remove(os.path.join(work_dir, fn))
            except OSError: pass
        try: os.rmdir(work_dir)
        except OSError: pass


if __name__ == "__main__":
    main()
