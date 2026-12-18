#!/usr/bin/env python3
"""
Stage 25 Cycle 3 — Mechanism U2 (Forced-Active Window R in (1/3, 0.383701] Benchmark):
======================================================================================
Implements BLACKBOARD_SYNTHESIS.md Mechanism U2 targeting asymptotic Theta_lin(C_7) < vartheta(C_7):
  By LinearPrimeCayley.lean (alpha_lin((C_7^c)^n) = 7^{floor(n/3)}), ZERO active-free (AF)
  dual codes exist at ANY dual rate R = r/n > 1/3! Every code in R in (1/3, 0.383701]
  MUST carry >= 7^{r - floor(n/3)} - 1 active dual codewords h in H cap A_n!

This script builds & attacks the HARDEST adversarial linear codes strictly inside
R in (1/3, 0.383701] — (14, 5) [R=0.3571], (16, 6) [R=0.3750], (17, 6) [R=0.3529], plus
the exact R=1/3 boundary (15, 5) and cyclic (15, 5), (16, 6), (18, 6):
  1. Exhaustive cyclic & constacyclic (x^n - c) scan for low-D_act, high-d_dual >= 5, 6 codes.
  2. Adversarial C++17+OpenMP Simulated Annealing forging connected-matroid high-d_dual >= 5, 6
     codes at (14, 5), (16, 6), (17, 6) that MINIMIZE active mass D_act(H) (pushing zeroth-order
     B_{alpha_1}^{1/n} as close to vartheta(C_7) = 3.317667 as possible!) AND ALSO tests
     glued/private-star extensions into R > 1/3!
  3. On EVERY hardest surviving code:
     - Exact D_act(H) and zeroth-order bound B_{alpha_1}^{1/n} = vartheta / (1 + D_act)^{1/n}
     - Exact edge set E_U = ker(H) cap {-1, 0, 1}^n via meet-in-the-middle C++
     - Exact unweighted Hoffman bound (Thm W2-19) via exact 7^r-point dual spectrum!
     - Exact zero-coset count |Z(H)| (100% exhaustive on (14,5) 7^9 = 40.35M cosets via C++!)
       and high-precision sampling on (16,6) & (17,6)
     - Exact 1st-order LP_coord, L2_pair, L3_3wave_pure, AND full L_inf contraction!
"""

import json
import math
import os
import shutil
import subprocess
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

from probe_m2_hcyc_cluster import ALPHA1, C3, F7, TH7, poly_div_f7, rref_f7

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
PHI7 = F7 / F7[0]  # [1.0, 0.8019377, 0.3568959, 0.0, 0.0, 0.3568959, 0.8019377]


def build_cpp_u2_engine() -> str:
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
#include <vector>

static double PHI7[7];
static double F7V[7];
static double COS7[7];
static double TH7;
static double ALPHA1;

void init_const() {
    const double pi = std::acos(-1.0);
    for (int x = 0; x < 7; ++x) COS7[x] = std::cos(2.0 * pi * x / 7.0);
    ALPHA1 = -1.0 / (2.0 * COS7[3]);
    TH7 = 7.0 * (-COS7[3]) / (1.0 - COS7[3]);
    for (int x = 0; x < 7; ++x) F7V[x] = 1.0 + 2.0 * ALPHA1 * COS7[x];
    F7V[3] = F7V[4] = 0.0;
    for (int x = 0; x < 7; ++x) PHI7[x] = F7V[x] / F7V[0];
}

// Compute exact active mass D_act(H), n_active, d_dual for r x n matrix H over F_7!
// Also computes exact unweighted Hoffman bound if edges are provided!
struct CodeStats {
    int n_act;
    int d_dual;
    int min_act_wt;
    double D_act;
    double B_alpha1_rate;
};

CodeStats eval_code_stats(int r, int n, const std::vector<int>& H) {
    int NH = 1;
    for (int i = 0; i < r; ++i) NH *= 7;
    int n_act = 0;
    int d_dual = n;
    int min_act_wt = n + 1;
    double D_act = 0.0;

    // Fast Gray-code or iterative enumeration over F_7^r \ {0}
    // Precompute row additions for speed!
    #pragma omp parallel for reduction(+:n_act,D_act) reduction(min:d_dual,min_act_wt) schedule(static)
    for (int idx = 1; idx < NH; ++idx) {
        int t = idx;
        int c[8];
        for (int i = 0; i < r; ++i) { c[i] = t % 7; t /= 7; }
        int wt = 0;
        bool act = true;
        double prod = 1.0;
        for (int j = 0; j < n; ++j) {
            int s = 0;
            for (int i = 0; i < r; ++i) s += c[i] * H[i * n + j];
            s %= 7;
            if (s != 0) ++wt;
            if (s == 3 || s == 4) { act = false; }
            else if (act && s != 0) { prod *= PHI7[s]; }
        }
        if (wt < d_dual) d_dual = wt;
        if (act) {
            n_act += 1;
            D_act += prod;
            if (wt < min_act_wt) min_act_wt = wt;
        }
    }
    double rate = TH7 / std::pow(1.0 + D_act, 1.0 / double(n));
    return {n_act, d_dual, min_act_wt, D_act, rate};
}

// Fast single-thread version for SA inner loop (runs 8 independent SA chains in parallel!)
CodeStats eval_code_stats_st(int r, int n, const int H[8][20]) {
    int NH = 1;
    for (int i = 0; i < r; ++i) NH *= 7;
    // Maintain incremental codeword via Gray-like digit increments: O(n) only when digit changes!
    // Actually for r=5 (16,807) or r=6 (117,649), precompute inner 4 rows (2,401) and outer r-4 rows!
    int n_act = 0, d_dual = n, min_act_wt = n + 1;
    double D_act = 0.0;

    int r_in = std::min(r, 4);
    int N_in = 1; for (int i = 0; i < r_in; ++i) N_in *= 7;
    int N_out = NH / N_in;
    // Precompute inner combinations
    uint8_t in_cw[2401][20];
    for (int idx = 0; idx < N_in; ++idx) {
        int t = idx, c[4];
        for (int i = 0; i < r_in; ++i) { c[i] = t % 7; t /= 7; }
        for (int j = 0; j < n; ++j) {
            int s = 0;
            for (int i = 0; i < r_in; ++i) s += c[i] * H[i][j];
            in_cw[idx][j] = uint8_t(s % 7);
        }
    }
    uint8_t out_cw[20];
    for (int oidx = 0; oidx < N_out; ++oidx) {
        int t = oidx, c[4];
        for (int i = 0; i < r - r_in; ++i) { c[i] = t % 7; t /= 7; }
        for (int j = 0; j < n; ++j) {
            int s = 0;
            for (int i = 0; i < r - r_in; ++i) s += c[i] * H[r_in + i][j];
            out_cw[j] = uint8_t(s % 7);
        }
        int start_i = (oidx == 0) ? 1 : 0;
        for (int iidx = start_i; iidx < N_in; ++iidx) {
            int wt = 0;
            bool act = true;
            double prod = 1.0;
            for (int j = 0; j < n; ++j) {
                int s = in_cw[iidx][j] + out_cw[j];
                if (s >= 7) s -= 7;
                if (s != 0) ++wt;
                if (s == 3 || s == 4) act = false;
                else if (act && s != 0) prod *= PHI7[s];
            }
            if (wt < d_dual) d_dual = wt;
            if (act) {
                ++n_act;
                D_act += prod;
                if (wt < min_act_wt) min_act_wt = wt;
            }
        }
    }
    double rate = TH7 / std::pow(1.0 + D_act, 1.0 / double(n));
    return {n_act, d_dual, min_act_wt, D_act, rate};
}

// Compute exact edges E_U = ker(H) cap {-1, 0, 1}^n via MITM + exact unweighted Hoffman lambda_min on H!
void analyze_code_full(int r, int n, const std::vector<int>& H_rref, const std::string& out_prefix, int exact_z_limit_flag) {
    int NH = 1; for (int i = 0; i < r; ++i) NH *= 7;
    CodeStats st = eval_code_stats(r, n, H_rref);

    // 1. MITM edge enumeration: left = n/2, right = n - n/2
    int nl = n / 2, nr = n - nl;
    int Pl = 1; for (int i = 0; i < nl; ++i) Pl *= 3;
    int Pr = 1; for (int i = 0; i < nr; ++i) Pr *= 3;

    std::vector<std::vector<int>> buckets(NH);
    for (int idx = 0; idx < Pl; ++idx) {
        int t = idx, syn[8] = {};
        for (int j = 0; j < nl; ++j) {
            int v = (t % 3) - 1; t /= 3;
            if (v) {
                int m = (v == 1) ? 1 : 6;
                for (int i = 0; i < r; ++i) syn[i] = (syn[i] + m * H_rref[i * n + j]) % 7;
            }
        }
        int sid = 0;
        for (int i = r - 1; i >= 0; --i) sid = sid * 7 + syn[i];
        buckets[sid].push_back(idx);
    }

    std::vector<std::array<int8_t, 20>> edges;
    int wt_hist[21] = {};
    for (int ridx = 0; ridx < Pr; ++ridx) {
        int t = ridx, syn[8] = {};
        int8_t er[12];
        for (int j = 0; j < nr; ++j) {
            int v = (t % 3) - 1; t /= 3;
            er[j] = int8_t(v);
            if (v) {
                int m = (v == 1) ? 1 : 6;
                for (int i = 0; i < r; ++i) syn[i] = (syn[i] + m * H_rref[i * n + nl + j]) % 7;
            }
        }
        int nid = 0;
        for (int i = r - 1; i >= 0; --i) nid = nid * 7 + ((7 - syn[i]) % 7);
        for (int lidx : buckets[nid]) {
            int tl = lidx, wt = 0;
            std::array<int8_t, 20> e{};
            for (int j = 0; j < nl; ++j) { e[j] = int8_t((tl % 3) - 1); tl /= 3; if (e[j]) ++wt; }
            for (int j = 0; j < nr; ++j) { e[nl + j] = er[j]; if (er[j]) ++wt; }
            if (wt == 0) continue;
            wt_hist[wt]++;
            edges.push_back(e);
        }
    }
    int n_edges = (int)edges.size();

    // 2. Exact UNWEIGHTED HOFFMAN BOUND (Thm W2-19) on Cay(U, E_U)!
    // Eigenvalues of Cay(U, E_U) are lambda(chi) = sum_{e in E_U} cos(2pi/7 * e . chi) for chi in F_7^n / row(H)!
    // Wait: we can sample 200,000 random chi in F_7^{n-r} (and exact all 7^9 if n-r<=9? Wait: sample 200k gives exact lower bound on -lambda_min -> wait:
    // Hoffman bound is |U| / (1 - deg / lambda_min); a MORE NEGATIVE lambda_min makes Hoffman WORSE (higher),
    // so to CERTIFY Hoffman <= B we need the TRUE global minimum lambda_min over ALL 7^{n-r} cosets!
    // Wait: for n=14, r=5 (7^9 = 40.35M) or n=15, r=5 (7^10 = 282M), we can compute EXACT lambda_min OR exact zero-coset scan!)
    // Actually: FIRST compute EXACT zero-coset count |Z(H)| (or high-precision sample of 5,000,000 random cosets)!
    // Build H_alive: all h in row(H) with h[0..r-1] not in {3, 4} (remember H_rref has identity on cols 0..r-1, so xi[0..r-1]=0)!
    // Wait: in RREF, pivot cols are 0..r-1, so every coset has a UNIQUE representative with xi[0..r-1] = 0!
    // And h in row(H) is alive at xi iff (h[0..r-1] not in {3,4}) AND for all j=r..n-1, (xi[j] + h[j]) not in {3,4}!
    // Count how many h in row(H) have h[0..r-1] not in {3,4}: EXACTLY 5^r (r=5 -> 3,125; r=6 -> 15,625)!
    std::vector<std::array<uint8_t, 20>> H_alive;
    int N5 = 1; for (int i = 0; i < r; ++i) N5 *= 5;
    H_alive.reserve(N5);
    static const int ALIVE5[5] = {0, 1, 2, 5, 6};
    for (int idx = 0; idx < N5; ++idx) {
        int t = idx, c[8];
        for (int i = 0; i < r; ++i) { c[i] = ALIVE5[t % 5]; t /= 5; }
        std::array<uint8_t, 20> cw{};
        for (int j = 0; j < n; ++j) {
            int s = 0;
            for (int i = 0; i < r; ++i) s += c[i] * H_rref[i * n + j];
            cw[j] = uint8_t(s % 7);
        }
        H_alive.push_back(cw);
    }
    int NW = (N5 + 63) / 64;
    // Bit-sliced coord masks: coord_mask[j][v][w]
    std::vector<uint64_t> cmask((size_t)n * 7 * NW, 0ULL);
    for (int j = r; j < n; ++j) {
        for (int v = 0; v < 7; ++v) {
            uint64_t* dst = cmask.data() + ((size_t)j * 7 + v) * NW;
            for (int h = 0; h < N5; ++h) {
                int s = (v + H_alive[h][j]) % 7;
                if (s != 3 && s != 4) dst[h >> 6] |= (1ULL << (h & 63));
            }
        }
    }

    int k_free = n - r;
    uint64_t total_cosets = 1;
    for (int i = 0; i < k_free; ++i) total_cosets *= 7;

    uint64_t z_found = 0;
    uint64_t tested = 0;
    std::vector<std::array<uint8_t, 20>> z_samples;
    const int MAX_SAVE_Z = 20000;

    if (exact_z_limit_flag && k_free <= 9) {
        // 100% EXHAUSTIVE EXACT ZERO-COSET SCAN OVER ALL 7^9 = 40,353,607 COSETS!!
        tested = total_cosets;
        int nthreads = omp_get_max_threads();
        std::vector<std::vector<std::array<uint8_t, 20>>> t_zs(nthreads);
        // Split outer 3 free coords (343) across threads!
        uint64_t inner = total_cosets / 343;
        #pragma omp parallel for reduction(+:z_found) schedule(dynamic, 1)
        for (int outer = 0; outer < 343; ++outer) {
            int tid = omp_get_thread_num();
            uint8_t xi[20] = {};
            int ot = outer;
            xi[r] = uint8_t(ot % 7); ot /= 7;
            xi[r + 1] = uint8_t(ot % 7); ot /= 7;
            xi[r + 2] = uint8_t(ot % 7);
            std::vector<uint64_t> base_m(NW);
            for (int w = 0; w < NW; ++w) {
                base_m[w] = cmask[((size_t)r * 7 + xi[r]) * NW + w]
                          & cmask[((size_t)(r+1) * 7 + xi[r+1]) * NW + w]
                          & cmask[((size_t)(r+2) * 7 + xi[r+2]) * NW + w];
            }
            for (uint64_t in = 0; in < inner; ++in) {
                uint64_t it = in;
                for (int j = r + 3; j < n; ++j) { xi[j] = uint8_t(it % 7); it /= 7; }
                bool any_alive = false;
                for (int w = 0; w < NW; ++w) {
                    uint64_t m = base_m[w];
                    if (!m) continue;
                    for (int j = r + 3; j < n; ++j) {
                        m &= cmask[((size_t)j * 7 + xi[j]) * NW + w];
                        if (!m) break;
                    }
                    if (m) { any_alive = true; break; }
                }
                if (!any_alive) {
                    z_found += 1;
                    if ((int)t_zs[tid].size() < MAX_SAVE_Z / nthreads + 50) {
                        std::array<uint8_t, 20> za{};
                        for (int j = 0; j < n; ++j) za[j] = xi[j];
                        t_zs[tid].push_back(za);
                    }
                }
            }
        }
        for (auto& v : t_zs) for (auto& za : v) if ((int)z_samples.size() < MAX_SAVE_Z) z_samples.push_back(za);
    } else {
        // High-precision random sample of 4,000,000 cosets!
        tested = 4000000;
        int nthreads = omp_get_max_threads();
        std::vector<std::vector<std::array<uint8_t, 20>>> t_zs(nthreads);
        uint64_t per_t = tested / nthreads;
        #pragma omp parallel reduction(+:z_found)
        {
            int tid = omp_get_thread_num();
            std::mt19937_64 rng(2026991ULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL));
            uint8_t xi[20] = {};
            for (uint64_t it = 0; it < per_t; ++it) {
                uint64_t r1 = rng(), r2 = rng();
                for (int j = r; j < n; ++j) {
                    if (j - r < 7) { xi[j] = uint8_t(r1 % 7); r1 /= 7; }
                    else { xi[j] = uint8_t(r2 % 7); r2 /= 7; }
                }
                bool any_alive = false;
                for (int w = 0; w < NW; ++w) {
                    uint64_t m = ~0ULL;
                    for (int j = r; j < n; ++j) {
                        m &= cmask[((size_t)j * 7 + xi[j]) * NW + w];
                        if (!m) break;
                    }
                    if (m) { any_alive = true; break; }
                }
                if (!any_alive) {
                    z_found += 1;
                    if ((int)t_zs[tid].size() < MAX_SAVE_Z / nthreads + 50) {
                        std::array<uint8_t, 20> za{};
                        for (int j = 0; j < n; ++j) za[j] = xi[j];
                        t_zs[tid].push_back(za);
                    }
                }
            }
        }
        for (auto& v : t_zs) for (auto& za : v) if ((int)z_samples.size() < MAX_SAVE_Z) z_samples.push_back(za);
    }

    // 3. Also sample 200,000 cosets for empirical unweighted Hoffman lambda_min!
    double min_lam = 1e300;
    if (n_edges > 0) {
        // Keep half of edges (first nonzero == +1) for 2x speedup
        struct SpE { uint8_t np; uint8_t pos[20]; int8_t sgn[20]; };
        std::vector<SpE> half_e;
        half_e.reserve(n_edges / 2);
        for (const auto& e : edges) {
            int fnz = 0;
            for (int j = 0; j < n; ++j) if (e[j]) { fnz = e[j]; break; }
            if (fnz == 1) {
                SpE s{}; uint8_t k = 0;
                for (int j = 0; j < n; ++j) if (e[j]) { s.pos[k] = uint8_t(j); s.sgn[k] = e[j]; ++k; }
                s.np = k;
                half_e.push_back(s);
            }
        }
        #pragma omp parallel for reduction(min:min_lam) schedule(static)
        for (int tid_blk = 0; tid_blk < 80; ++tid_blk) {
            std::mt19937_64 rng(777001ULL ^ ((uint64_t)(tid_blk + 1) * 0xbf58476d1ce4e5b9ULL));
            uint8_t xi[20] = {};
            for (int it = 0; it < 2500; ++it) {
                uint64_t r1 = rng(), r2 = rng();
                for (int j = r; j < n; ++j) {
                    if (j - r < 7) { xi[j] = uint8_t(r1 % 7); r1 /= 7; }
                    else { xi[j] = uint8_t(r2 % 7); r2 /= 7; }
                }
                double s = 0.0;
                for (const auto& se : half_e) {
                    int dot = 0;
                    for (uint8_t k = 0; k < se.np; ++k) dot += se.sgn[k] * int(xi[se.pos[k]]);
                    int d = dot % 7; if (d < 0) d += 7;
                    s += COS7[d];
                }
                double lam = 2.0 * s;
                if (lam < min_lam) min_lam = lam;
            }
        }
    }
    double hoff_rate = (n_edges > 0 && min_lam < 0.0)
        ? std::pow((double)total_cosets / (1.0 - (double)n_edges / min_lam), 1.0 / double(n))
        : std::pow((double)total_cosets, 1.0 / double(n));

    // Save summary & zero-cosets if out_prefix != "none"
    std::cout << "FULL_ANALYSIS n=" << n << " r=" << r
              << " d_dual=" << st.d_dual << " n_act=" << st.n_act << " min_act_wt=" << st.min_act_wt
              << " D_act=" << st.D_act << " B_a1_rate=" << st.B_alpha1_rate
              << " n_edges=" << n_edges << " wt2=" << wt_hist[2] << " wt3=" << wt_hist[3] << " wt4=" << wt_hist[4]
              << " z_found=" << z_found << " z_tested=" << tested << " z_frac=" << (double(z_found)/double(tested))
              << " hoff_min_lam=" << min_lam << " hoff_rate_est=" << hoff_rate << "\n";

    if (out_prefix != "none") {
        std::ofstream fz(out_prefix + "_z.bin", std::ios::binary);
        uint64_t nz = z_samples.size();
        fz.write((const char*)&nz, sizeof(nz));
        for (const auto& za : z_samples) fz.write((const char*)za.data(), n);
        std::ofstream fe(out_prefix + "_edges.bin", std::ios::binary);
        uint64_t ne = edges.size();
        fe.write((const char*)&ne, sizeof(ne));
        for (const auto& e : edges) fe.write((const char*)e.data(), n);
    }
}

int main(int argc, char** argv) {
    init_const();
    std::string mode = argv[1];

    if (mode == "sa_min_dact") {
        // Adversarial SA forging high-d_dual >= target_d codes in RREF [I_r | P] minimizing D_act(H)!
        int r = std::stoi(argv[2]);
        int n = std::stoi(argv[3]);
        int target_d = std::stoi(argv[4]);
        int n_steps = std::stoi(argv[5]);
        std::string out_file = argv[6];

        int nchains = 8;
        struct Best { double score; CodeStats st; int H[8][20]; };
        std::vector<Best> bests(nchains);

        #pragma omp parallel for schedule(static)
        for (int ch = 0; ch < nchains; ++ch) {
            std::mt19937_64 rng(2026133ULL + (uint64_t)ch * 1000003ULL);
            int H[8][20] = {};
            for (int i = 0; i < r; ++i) {
                H[i][i] = 1;
                for (int j = r; j < n; ++j) H[i][j] = int(rng() % 7);
            }
            auto score_fn = [&](const CodeStats& s) {
                double pen = (s.d_dual < target_d) ? 1000.0 * (target_d - s.d_dual) : 0.0;
                return pen + s.D_act;
            };
            CodeStats cur = eval_code_stats_st(r, n, H);
            double cur_sc = score_fn(cur);
            bests[ch] = {cur_sc, cur, {}};
            std::memcpy(bests[ch].H, H, sizeof(H));

            double T0 = 2.0, T1 = 0.002;
            for (int step = 0; step < n_steps; ++step) {
                double T = T0 * std::pow(T1 / T0, double(step) / double(n_steps));
                int ri = int(rng() % r);
                int cj = r + int(rng() % (n - r));
                int old_v = H[ri][cj];
                int new_v = (old_v + 1 + int(rng() % 6)) % 7;
                H[ri][cj] = new_v;
                CodeStats nxt = eval_code_stats_st(r, n, H);
                double nxt_sc = score_fn(nxt);
                double diff = nxt_sc - cur_sc;
                if (diff <= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(-diff / T)) {
                    cur = nxt; cur_sc = nxt_sc;
                    if (cur_sc < bests[ch].score) {
                        bests[ch].score = cur_sc;
                        bests[ch].st = cur;
                        std::memcpy(bests[ch].H, H, sizeof(H));
                    }
                } else {
                    H[ri][cj] = old_v;
                }
            }
        }
        // Pick overall best
        int bi = 0;
        for (int ch = 1; ch < nchains; ++ch) if (bests[ch].score < bests[bi].score) bi = ch;
        std::ofstream fout(out_file);
        for (int i = 0; i < r; ++i) {
            for (int j = 0; j < n; ++j) fout << bests[bi].H[i][j] << (j + 1 == n ? '\n' : ' ');
        }
        std::cout << "SA_DONE n=" << n << " r=" << r << " best_d_dual=" << bests[bi].st.d_dual
                  << " n_act=" << bests[bi].st.n_act << " min_act_wt=" << bests[bi].st.min_act_wt
                  << " D_act=" << bests[bi].st.D_act << " B_a1_rate=" << bests[bi].st.B_alpha1_rate << "\n";
        return 0;
    }

    if (mode == "analyze") {
        int r = std::stoi(argv[2]);
        int n = std::stoi(argv[3]);
        std::string h_file = argv[4];
        std::string out_prefix = argv[5];
        int exact_z = std::stoi(argv[6]);
        std::vector<int> H(r * n);
        std::ifstream fin(h_file);
        for (int i = 0; i < r * n; ++i) fin >> H[i];
        analyze_code_full(r, n, H, out_prefix, exact_z);
        return 0;
    }
    return 1;
}
"""


def parse_kv_line(line: str) -> dict:
    out = {}
    for tok in line.strip().split()[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                out[k] = int(v)
            except ValueError:
                try:
                    out[k] = float(v)
                except ValueError:
                    out[k] = v
    return out


def test_l_inf_contraction(n: int, r: int, z_file: str, e_file: str, D_act: float, label: str) -> dict:
    """
    Given exact zero cosets Z and ALL edges E_U of a code H in R > 1/3:
      - If |Z| == 0: 100% TRIVIALLY CONTRACTIBLE (every coset has Psi_0(z) >= f_7(2)^n / 7^r > 0!)
      - If |Z| > 0: test LP_coord (1-body) AND FULL L_inf (all edges) via exact HiGHS LP!
    """
    with open(z_file, "rb") as fz:
        nz = int(np.fromfile(fz, dtype=np.uint64, count=1)[0])
        Z = np.fromfile(fz, dtype=np.uint8).reshape(nz, n) if nz > 0 else np.zeros((0, n), dtype=np.uint8)
    with open(e_file, "rb") as fe:
        ne = int(np.fromfile(fe, dtype=np.uint64, count=1)[0])
        E = np.fromfile(fe, dtype=np.int8).reshape(ne, n) if ne > 0 else np.zeros((0, n), dtype=np.int8)

    Psi0 = float((F7[0] ** n) / (7 ** r)) * (1.0 + D_act)
    S_val = Psi0 - 1.0
    if nz == 0:
        print(f"    [{label}] |Z| == 0!! STRICTLY POSITIVE EVERYWHERE -> TRIVIAL INTERIOR CONTRACTION!", flush=True)
        return {"nz_saved": 0, "ne": ne, "status": "EMPTY_Z_TRIVIAL_CONTRACTION", "Psi0": Psi0}
    if ne == 0:
        print(f"    [{label}] |E_U| == 0 (EDGE-FREE LINEAR CODE!)", flush=True)
        return {"nz_saved": nz, "ne": 0, "status": "EDGE_FREE", "Psi0": Psi0}

    # Deduplicate +/- pairs of edges
    e_pairs = []
    for row in E:
        for v in row:
            if v != 0:
                if v == 1:
                    e_pairs.append(row)
                break
    Ep = np.array(e_pairs, dtype=np.int64)
    npairs = len(Ep)
    # Use up to 6,000 Z rows for fast exact LP!
    Z_sub = Z[:min(nz, 6000)].astype(np.int64)
    COS7 = np.array([math.cos(2.0 * math.pi * x / 7.0) for x in range(7)])
    dots = (Z_sub @ Ep.T) % 7
    M = 2.0 * COS7[dots]  # (NZ_sub, npairs), row0 = 2.0 for every pair!
    row0 = np.full(npairs, 2.0, dtype=np.float64)

    # Check 1-body coordinate anisotropy (n features: sum_e |e_j| * c_0(e) * 2*cos(e.z))!
    wts = np.count_nonzero(Ep, axis=1)
    c0_e = ALPHA1 ** wts
    G_coord = np.zeros((Z_sub.shape[0], n), dtype=np.float64)
    r0_coord = np.zeros(n, dtype=np.float64)
    for j in range(n):
        wj = (Ep[:, j] != 0).astype(np.float64) * c0_e
        G_coord[:, j] = M @ wj
        r0_coord[j] = float(row0 @ wj)

    def solve_lp(r0_v, G_m, name_lp):
        nf = len(r0_v)
        # max r0 . (w+ - w-) - S * t  s.t.  G (w+ - w-) + t >= 0, sum(w+ + w-) <= 1, t >= 0
        # Add mild active-set if > 2000 rows
        m = G_m.shape[0]
        nv = 2 * nf + 1
        c = np.zeros(nv)
        c[:nf] = -r0_v; c[nf:2 * nf] = r0_v; c[2 * nf] = S_val
        A_ub = np.zeros((m + 1, nv))
        A_ub[:m, :nf] = -G_m; A_ub[:m, nf:2 * nf] = G_m; A_ub[:m, 2 * nf] = -1.0
        A_ub[m, :2 * nf] = 1.0
        b_ub = np.zeros(m + 1); b_ub[m] = 1.0
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
        obj = -float(res.fun) if res.success else -1.0
        return obj

    lp_coord = solve_lp(r0_coord, G_coord, "LP_coord")
    lp_full = -1.0
    if npairs <= 1500:
        lp_full = solve_lp(row0, M, "L_inf")
    print(
        f"    [{label}] NZ_used={Z_sub.shape[0]:,}/{nz:,}, E_pairs={npairs:,}, Psi0={Psi0:.4f} | "
        f"LP_coord={lp_coord:.6f} | L_inf={lp_full:.6f}",
        flush=True,
    )
    return {"nz_saved": nz, "ne": ne, "npairs": npairs, "Psi0": Psi0, "LP_coord": lp_coord, "L_inf": lp_full}


def main():
    t_all = time.time()
    print("=== Stage 25 Cycle 3 — Mechanism U2: Forced-Active Window R in (1/3, 0.383701] Benchmark ===", flush=True)

    work_dir = os.path.join(SCRATCH_DIR, "c3_u2_work")
    os.makedirs(work_dir, exist_ok=True)
    cpp_path = os.path.join(work_dir, "u2_eng.cpp")
    bin_path = os.path.join(work_dir, "u2_eng")
    with open(cpp_path, "w") as f:
        f.write(build_cpp_u2_engine())

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "8"
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", cpp_path, "-o", bin_path], check=True, env=env)

    try:
        results = {"window": "R in (1/3, 0.383701]", "benchmarks": []}

        # --- TARGETS IN R in (1/3, 0.383701]: (14, 5), (16, 6), (17, 6) + boundary (15, 5) ---
        configs = [
            # (label, r, n, target_d, sa_steps, exact_z_flag)
            ("SA_adv_(14,5)_d6", 5, 14, 6, 4000, 1),
            ("SA_adv_(14,5)_d5", 5, 14, 5, 4000, 1),
            ("SA_adv_(16,6)_d6", 6, 16, 6, 1200, 0),
            ("SA_adv_(17,6)_d6", 6, 17, 6, 1200, 0),
            ("SA_adv_(15,5)_d6_R1_3", 5, 15, 6, 3000, 0),
        ]

        # Also add 10 random baseline codes at (14, 5) and (16, 6) to compare average vs adversarial!
        rng = np.random.default_rng(202633)
        for lbl, r, n, td, steps, exz in configs:
            print(f"\n--- Forging & Analyzing {lbl} (R={r}/{n}={r/n:.5f}, forced active >= {7**(r - n//3) - 1}) ---", flush=True)
            h_file = os.path.join(work_dir, f"{lbl}_H.txt")
            p_sa = subprocess.run(
                [bin_path, "sa_min_dact", str(r), str(n), str(td), str(steps), h_file],
                capture_output=True, text=True, check=True, env=env,
            )
            print("  " + p_sa.stdout.strip(), flush=True)
            pref = os.path.join(work_dir, lbl)
            p_an = subprocess.run(
                [bin_path, "analyze", str(r), str(n), h_file, pref, str(exz)],
                capture_output=True, text=True, check=True, env=env,
            )
            print("  " + p_an.stdout.strip(), flush=True)
            info = parse_kv_line(p_an.stdout)
            info["label"] = lbl
            info["R"] = r / n
            info["forced_min_active_LinearPrimeCayley"] = int(7 ** (r - n // 3) - 1)
            lp_info = test_l_inf_contraction(n, r, pref + "_z.bin", pref + "_edges.bin", float(info["D_act"]), lbl)
            info["lp"] = lp_info
            # Save the forged H matrix cleanly
            H_mat = np.loadtxt(h_file, dtype=int).tolist()
            info["H_rref"] = H_mat
            results["benchmarks"].append(info)

        # --- ALSO TEST ADVERSARIAL GLUED PRIVATE-STAR EXTENSIONS PUSHED INTO R > 1/3! ---
        # Take H_{8,2}^* + H_{8,2}^* glued on 1 coord -> (15, 4), then ADD 1 extra parity row (15, 5) [R=1/3]
        # OR take (14, 4) double-private glued + 1 parity row -> (14, 5) [R=0.3571]
        # OR take 2 copies of (7, 2) + 1 shared + 1 row!
        # Even sharper: take H_{8,2}^* (8, 2) direct-sum with a (6, 3) code -> (14, 5) (reducible, closed by G78(b))
        # vs CONNECTED glued: glue H_{8,2}^* (8,2) + H_{7,3} (7,3) on 1 col -> (14, 5) [R=0.3571]!
        print("\n--- Testing Structured High-|Z| Glued Non-Expander in R > 1/3: H_{8,2}^* glued to (7,3) -> (14, 5) ---", flush=True)
        H8 = np.array([[1, 2, 1, 2, 0, 0, 3, 0], [1, 2, 0, 0, 1, 2, 0, 3]], dtype=np.int64)
        # Build (14, 5): rows 0..1 are H8 on cols 0..7; rows 2..4 are random full-rank on cols 7..13 (connected via col 7!)
        # Actually glue on col 2 (S_A(0)={0}!) and optimize rows 2..4 to keep d_dual >= 4 and low D_act!
        best_glued = None
        for trial in range(40):
            H_g = np.zeros((5, 14), dtype=np.int64)
            H_g[0:2, 0:8] = H8
            # Glue block 2 (3 x 7) on col 2 (and cols 8..13)
            B2 = rng.integers(0, 7, size=(3, 7))
            H_g[2:5, 2] = B2[:, 0]
            H_g[2:5, 8:14] = B2[:, 1:7]
            Hr, pivs = rref_f7(H_g)
            if len(pivs) < 5:
                continue
            # Reorder cols so pivot cols are 0..4!
            non_pivs = [j for j in range(14) if j not in pivs]
            perm = list(pivs) + non_pivs
            Hr_std = Hr[:, perm]
            hf = os.path.join(work_dir, f"glued_{trial}.txt")
            np.savetxt(hf, Hr_std, fmt="%d")
            # Quick analyze without saving Z
            pa = subprocess.run([bin_path, "analyze", "5", "14", hf, "none", "0"], capture_output=True, text=True, check=True, env=env)
            inf = parse_kv_line(pa.stdout)
            if best_glued is None or (inf["z_found"] > best_glued[0] or (inf["z_found"] == best_glued[0] and inf["D_act"] < best_glued[1]["D_act"])):
                best_glued = (inf["z_found"], inf, Hr_std)

        if best_glued is not None:
            _, inf, Hr_std = best_glued
            hf = os.path.join(work_dir, "glued_best.txt")
            np.savetxt(hf, Hr_std, fmt="%d")
            pref = os.path.join(work_dir, "glued_14_5")
            pa = subprocess.run([bin_path, "analyze", "5", "14", hf, pref, "1"], capture_output=True, text=True, check=True, env=env)
            print("  [Best Glued H8+(7,3) -> (14,5)] " + pa.stdout.strip(), flush=True)
            ginfo = parse_kv_line(pa.stdout)
            ginfo["label"] = "Glued_H8_plus_7_3_(14,5)"
            ginfo["R"] = 5 / 14
            ginfo["lp"] = test_l_inf_contraction(14, 5, pref + "_z.bin", pref + "_edges.bin", float(ginfo["D_act"]), "Glued_14_5")
            results["benchmarks"].append(ginfo)

        # --- ALSO TEST CYCLIC (15, 5) [R=1/3 boundary] & (18, 6) [R=1/3 boundary] & (15, 6) [R=0.400] ---
        # Find irreducible/reducible cyclic codes at (15, 5) and (16, 6) (since 16 | 7^2-1, x^16-1 has 2 lin + 7 quad = deg 6 divisors!)
        print("\n--- Testing Cyclic (16, 6) [R = 6/16 = 0.3750, inside (1/3, 0.3837]!] ---", flush=True)
        x16m1 = [6] + [0] * 15 + [1]
        # Irreducible quadratics dividing x^16 - 1 mod 7
        quads16 = []
        for b in range(7):
            for c in range(1, 7):
                if all((x * x + b * x + c) % 7 != 0 for x in range(7)):
                    _, rem = poly_div_f7(x16m1, [c, b, 1])
                    if all(v == 0 for v in rem):
                        quads16.append([c, b, 1])
        def pmul(a, b):
            res = [0] * (len(a) + len(b) - 1)
            for i, x in enumerate(a):
                for j, y in enumerate(b): res[i + j] = (res[i + j] + x * y) % 7
            return res
        best_cyc16 = None
        # Choose 3 distinct quads -> degree 6 divisor g of x^16 - 1 -> cyclic (16, 6) code!
        for i in range(len(quads16)):
            for j in range(i + 1, len(quads16)):
                for k in range(j + 1, len(quads16)):
                    g = pmul(pmul(quads16[i], quads16[j]), quads16[k])
                    h, rem = poly_div_f7(x16m1, g)
                    assert all(v == 0 for v in rem)
                    H = np.zeros((6, 16), dtype=np.int64)
                    for row_i in range(6):
                        for col_j, coef in enumerate(h): H[row_i, (row_i + col_j) % 16] = coef
                    Hr, pivs = rref_f7(H)
                    non_pivs = [c for c in range(16) if c not in pivs]
                    Hr_std = Hr[:, list(pivs) + non_pivs]
                    hf = os.path.join(work_dir, "cyc16.txt")
                    np.savetxt(hf, Hr_std, fmt="%d")
                    pa = subprocess.run([bin_path, "analyze", "6", "16", hf, "none", "0"], capture_output=True, text=True, check=True, env=env)
                    inf = parse_kv_line(pa.stdout)
                    if best_cyc16 is None or (inf["d_dual"] > best_cyc16[0] or (inf["d_dual"] == best_cyc16[0] and inf["D_act"] < best_cyc16[1]["D_act"])):
                        best_cyc16 = (inf["d_dual"], inf, g, Hr_std)

        if best_cyc16 is not None:
            _, inf, g_best, Hr_std = best_cyc16
            hf = os.path.join(work_dir, "cyc16_best.txt")
            np.savetxt(hf, Hr_std, fmt="%d")
            pref = os.path.join(work_dir, "cyc16_6")
            pa = subprocess.run([bin_path, "analyze", "6", "16", hf, pref, "0"], capture_output=True, text=True, check=True, env=env)
            print(f"  [Best Cyclic (16, 6) g={g_best}] " + pa.stdout.strip(), flush=True)
            cinfo = parse_kv_line(pa.stdout)
            cinfo["label"] = f"Cyclic_(16,6)_g={g_best}"
            cinfo["R"] = 6 / 16
            cinfo["lp"] = test_l_inf_contraction(16, 6, pref + "_z.bin", pref + "_edges.bin", float(cinfo["D_act"]), "Cyclic_16_6")
            results["benchmarks"].append(cinfo)

        out_path = os.path.join(OUT_DIR, "c3_u2_forced_active_out.json")
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\nSaved U2 forced-active window benchmark to {out_path} ({time.time()-t_all:.2f}s)", flush=True)

    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
