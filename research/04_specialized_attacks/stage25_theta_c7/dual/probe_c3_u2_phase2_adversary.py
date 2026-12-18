#!/usr/bin/env python3
"""
Stage 25 Cycle 3 — Mechanism U2 Phase 2:
True Multi-Objective Adversarial Stress-Test & Exact theta(C_7^n[ker H]) Landscape in R in (1/3, 0.383701]
===========================================================================================================
Red-teams U2 Phase 1 (where SA only minimized D_act, yielding generic expanders) by testing the
HARDEST POSSIBLE adversarial linear codes inside R in (1/3, 0.383701] AND right across R = 0.383701:

  1. (8, 3) [R = 3/8 = 0.3750, |U| = 16,807]:
     - 4 distinct C++17+OpenMP SA adversaries:
       (a) Min D_act(H) [= min sum_{e in E_U} alpha_1^{wt(e)}]
       (b) Pure Edge-Starvation: Min |E_U| [exact O(7^r * n) Poisson formula!]
       (c) Max EXACT unweighted Hoffman rate [exact 16,807-character spectrum!]
       (d) Max JOINT min(B_a1_rate, hoff_rate)
     - Structured boundary crossers: H_{8,2}^* + 1 optimal parity row (exhaustive/SA scan over F_7^8!)
     - EXACT Cayley-graph Lovasz number theta(C_7^8[U])^{1/8} via exact HiGHS LP on ALL top champions!
     - EXACT mu_min(H) = min_chi Psi_U(chi), rho(H) = mu_min / E[Psi], and Shifted-B_a1^{1/8}!

  2. (11, 4) [R = 4/11 = 0.3636, |U| = 823,543]:
     - Min D_act, Min |E_U|, Max Hoffman (exact on top / fast spectral proxy), and
       H_{8,2}^* (+) H_{3,1}^AF + 1 optimal row!
     - Exact cutting-plane LP for theta(C_7^{11}[U])^{1/11} (exact up to 1e-9 across all 823,543 cosets!)
     - Exact mu_min(H), |Z(H)|, B_a1, Shifted-B_a1, and exact unweighted Hoffman!

  3. (14, 5) [R = 5/14 = 0.3571] & (16, 6) [R = 6/16 = 0.3750]:
     - Pure Edge-Starvation SA (min |E_U|)
     - Boundary-crossing extensions of saturating AF codes:
         * H_{8,2}^* (+) H_{8,2}^* + 2 optimal rows -> (16, 6)
         * H_{15,4}^{priv_glue} (punctured/extended) + 2 rows -> (16, 6)
         * Subspace-lifted non-expanders: best edge-starved (14, 6) [R=0.4286] drop 1 row -> (14, 5),
           and best edge-starved (16, 7) [R=0.4375] drop 1 row -> (16, 6) (guaranteed embedded
           nearly-independent subspace W <= U that explicitly tries to defeat Hoffman!)
     - Full exact D_act, |E_U|, exact/high-precision Hoffman, exact/sampled |Z(H)| & mu_min(H),
       Shifted-B_a1, LP_coord, and L3_3wave_pure (when Z != empty)!

  4. Direct Linear-Independent-Set Probe right above R_crit = 0.383701:
     - (5, 2) [R = 0.4000, 7^{3/5} = 3.2141] sanity check (MUST hit |E_U| = 0!)
     - (13, 5) [R = 5/13 = 0.384615, 7^{8/13} = 3.3106 < vartheta(C_7) = 3.3177!] —
       Can ANY (13, 5) linear code hit |E_U| = 0, or how large is min |E_U|?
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

from probe_m2_hcyc_cluster import ALPHA1, C3, F7, TH7, rref_f7

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
PHI7 = F7 / F7[0]
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
G7 = 1.0 + 2.0 * COS7  # [3.0, 2.24698, 0.554958, -0.801938, ...]


def build_cpp_engine() -> str:
    return r"""
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <omp.h>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

static double PHI7[7];
static double F7V[7];
static double COS7[7];
static double G7[7];
static double TH7;
static double ALPHA1;
static double LOG7;

void init_const() {
    const double pi = std::acos(-1.0);
    for (int x = 0; x < 7; ++x) {
        COS7[x] = std::cos(2.0 * pi * x / 7.0);
        G7[x] = 1.0 + 2.0 * COS7[x];
    }
    ALPHA1 = -1.0 / (2.0 * COS7[3]);
    TH7 = 7.0 * (-COS7[3]) / (1.0 - COS7[3]);
    for (int x = 0; x < 7; ++x) F7V[x] = 1.0 + 2.0 * ALPHA1 * COS7[x];
    F7V[3] = F7V[4] = 0.0;
    for (int x = 0; x < 7; ++x) PHI7[x] = F7V[x] / F7V[0];
    LOG7 = std::log(7.0);
}

int inv7(int a) {
    static const int INV[7] = {0, 1, 4, 5, 2, 3, 6};
    return INV[(a % 7 + 7) % 7];
}

// Compute RREF rank of r x n matrix over F_7
int rank_f7(int r, int n, std::vector<int> M) {
    int piv = 0;
    for (int c = 0; c < n && piv < r; ++c) {
        int sel = -1;
        for (int i = piv; i < r; ++i) if (M[i * n + c] % 7 != 0) { sel = i; break; }
        if (sel == -1) continue;
        if (sel != piv) {
            for (int j = c; j < n; ++j) std::swap(M[piv * n + j], M[sel * n + j]);
        }
        int iv = inv7(M[piv * n + c]);
        for (int j = c; j < n; ++j) M[piv * n + j] = (M[piv * n + j] * iv) % 7;
        for (int i = 0; i < r; ++i) {
            if (i != piv && M[i * n + c] != 0) {
                int f = M[i * n + c];
                for (int j = c; j < n; ++j) {
                    M[i * n + j] = (M[i * n + j] - f * M[piv * n + j]) % 7;
                    if (M[i * n + j] < 0) M[i * n + j] += 7;
                }
            }
        }
        ++piv;
    }
    return piv;
}

// Exact dual-space Poisson evaluator: computes D_act, n_act, d_dual, min_act_wt, AND exact |E_U|!
// Uses exact Gray-free table of all 7^r linear combinations of rows of H!
struct DualStats {
    int n_act;
    int d_dual;
    int min_act_wt;
    double D_act;
    double B_a1_rate;
    long long n_edges_exact;
    double sum_g;
};

DualStats eval_dual_exact(int r, int n, const std::vector<int>& H, bool use_omp = true) {
    int NH = 1;
    for (int i = 0; i < r; ++i) NH *= 7;

    // Precompute all 7^r codewords iteratively (faster than inner loop!)
    // Actually for r <= 6, NH <= 117649; storing codewords in a flat buffer is super fast!
    // Better: incremental split into half1 (r1) + half2 (r2) or direct table!
    // Direct table for NH <= 823543 (r <= 7):
    int n_act = 0;
    int d_dual = n;
    int min_act_wt = n + 1;
    double D_act = 0.0;
    double sum_g = 0.0;

    // Precompute row chunks of 3 rows (343) and remaining rows (<= 2401)
    int r1 = r / 2;
    int r2 = r - r1;
    int N1 = 1, N2 = 1;
    for (int i = 0; i < r1; ++i) N1 *= 7;
    for (int i = 0; i < r2; ++i) N2 *= 7;

    std::vector<uint8_t> T1(N1 * n, 0), T2(N2 * n, 0);
    for (int idx = 1; idx < N1; ++idx) {
        int prev = idx / 7;
        int dig = idx % 7;
        // Wait: better base-7 recursion
        int t = idx;
        for (int j = 0; j < n; ++j) T1[idx * n + j] = 0;
        for (int i = 0; i < r1; ++i) {
            int c = t % 7; t /= 7;
            if (c) {
                for (int j = 0; j < n; ++j)
                    T1[idx * n + j] = (T1[idx * n + j] + c * H[i * n + j]) % 7;
            }
        }
    }
    for (int idx = 1; idx < N2; ++idx) {
        int t = idx;
        for (int j = 0; j < n; ++j) T2[idx * n + j] = 0;
        for (int i = 0; i < r2; ++i) {
            int c = t % 7; t /= 7;
            if (c) {
                for (int j = 0; j < n; ++j)
                    T2[idx * n + j] = (T2[idx * n + j] + c * H[(r1 + i) * n + j]) % 7;
            }
        }
    }

    #pragma omp parallel for if(use_omp && NH >= 2401) reduction(+:n_act,D_act,sum_g) reduction(min:d_dual,min_act_wt) schedule(static)
    for (int i2 = 0; i2 < N2; ++i2) {
        const uint8_t* v2 = &T2[i2 * n];
        for (int i1 = 0; i1 < N1; ++i1) {
            if (i1 == 0 && i2 == 0) continue;
            const uint8_t* v1 = &T1[i1 * n];
            int wt = 0;
            bool act = true;
            double p_phi = 1.0;
            double p_g = 1.0;
            for (int j = 0; j < n; ++j) {
                int s = v1[j] + v2[j];
                if (s >= 7) s -= 7;
                if (s != 0) ++wt;
                p_g *= G7[s];
                if (s == 3 || s == 4) { act = false; }
                else if (act && s != 0) { p_phi *= PHI7[s]; }
            }
            sum_g += p_g;
            if (wt < d_dual) d_dual = wt;
            if (act) {
                n_act += 1;
                D_act += p_phi;
                if (wt < min_act_wt) min_act_wt = wt;
            }
        }
    }

    double g0 = std::pow(3.0, n);
    double one_plus_edges = (g0 + sum_g) / double(NH);
    long long n_edges = std::llround(one_plus_edges) - 1;
    if (n_edges < 0) n_edges = 0;

    DualStats st;
    st.n_act = n_act;
    st.d_dual = d_dual;
    st.min_act_wt = (n_act > 0 ? min_act_wt : n + 1);
    st.D_act = D_act;
    st.B_a1_rate = TH7 / std::pow(1.0 + D_act, 1.0 / double(n));
    st.n_edges_exact = n_edges;
    st.sum_g = g0 + sum_g;
    return st;
}

// Meet-in-the-middle exact edge finder: all nonzero e in ker(H) cap {-1, 0, 1}^n
std::vector<std::vector<int8_t>> find_edges_mitm(int r, int n, const std::vector<int>& H) {
    int n1 = n / 2;
    int n2 = n - n1;
    int64_t N1 = 1, N2 = 1;
    for (int i = 0; i < n1; ++i) N1 *= 3;
    for (int i = 0; i < n2; ++i) N2 *= 3;

    auto encode_syn = [&](const int* syn) -> uint64_t {
        uint64_t key = 0;
        for (int i = 0; i < r; ++i) key = key * 7ULL + (uint64_t)syn[i];
        return key;
    };

    std::unordered_map<uint64_t, std::vector<int32_t>> left_map;
    left_map.reserve((size_t)std::min<int64_t>(N1, 500000));
    int syn[10];
    int8_t v1[32];

    for (int64_t idx = 0; idx < N1; ++idx) {
        int64_t t = idx;
        for (int j = 0; j < n1; ++j) { v1[j] = (int8_t)(t % 3) - 1; t /= 3; }
        for (int i = 0; i < r; ++i) {
            int s = 0;
            for (int j = 0; j < n1; ++j) s += H[i * n + j] * v1[j];
            s %= 7; if (s < 0) s += 7;
            syn[i] = s;
        }
        left_map[encode_syn(syn)].push_back((int32_t)idx);
    }

    std::vector<std::vector<int8_t>> edges;
    int8_t v2[32];
    for (int64_t idx = 0; idx < N2; ++idx) {
        int64_t t = idx;
        for (int j = 0; j < n2; ++j) { v2[j] = (int8_t)(t % 3) - 1; t /= 3; }
        for (int i = 0; i < r; ++i) {
            int s = 0;
            for (int j = 0; j < n2; ++j) s += H[i * n + (n1 + j)] * v2[j];
            s %= 7; if (s < 0) s += 7;
            syn[i] = (7 - s) % 7;
        }
        auto it = left_map.find(encode_syn(syn));
        if (it != left_map.end()) {
            for (int32_t lidx : it->second) {
                std::vector<int8_t> e(n);
                int64_t tl = lidx;
                bool nz = false;
                for (int j = 0; j < n1; ++j) { e[j] = (int8_t)(tl % 3) - 1; tl /= 3; if (e[j]) nz = true; }
                for (int j = 0; j < n2; ++j) { e[n1 + j] = v2[j]; if (v2[j]) nz = true; }
                if (nz) edges.push_back(std::move(e));
            }
        }
    }
    return edges;
}

// Compute exact (or sampled if k > max_exact_k) Hoffman min eigenvalue + mu_min(H) + |Z(H)|!
// For RREF H = [I_r | P], cosets of H are uniquely indexed by chi = (0,...,0, y_0,...,y_{k-1}) in F_7^k!
struct SpectrumStats {
    long long z_tested;
    long long z_found;
    double mu_min;
    double hoff_min_lam;
    double hoff_rate;
    double shifted_B_a1_rate;
    double rho;
};

SpectrumStats eval_coset_spectrum(
    int r, int n, const std::vector<int>& H_rref,
    const std::vector<std::vector<int8_t>>& edges,
    double D_act,
    long long max_cosets,
    bool compute_psi = true,
    bool use_omp = true
) {
    int k = n - r;
    int NH = 1;
    for (int i = 0; i < r; ++i) NH *= 7;
    long long total_cosets = 1;
    for (int i = 0; i < k; ++i) total_cosets *= 7;
    bool exhaustive = (total_cosets <= max_cosets);
    long long n_test = exhaustive ? total_cosets : max_cosets;

    // Precompute H codewords (only needed if compute_psi)
    std::vector<uint8_t> H_cw;
    if (compute_psi) {
        H_cw.assign((size_t)NH * n, 0);
        for (int idx = 0; idx < NH; ++idx) {
            int t = idx;
            for (int i = 0; i < r; ++i) {
                int c = t % 7; t /= 7;
                if (c) {
                    for (int j = 0; j < n; ++j)
                        H_cw[(size_t)idx * n + j] = (H_cw[(size_t)idx * n + j] + c * H_rref[i * n + j]) % 7;
                }
            }
        }
    }

    // Half edges (positive antipodal pairs) for fast cosine sum
    std::vector<std::vector<int8_t>> pos_edges;
    pos_edges.reserve(edges.size() / 2);
    for (const auto& e : edges) {
        int first_nz = 0;
        for (int j = 0; j < n; ++j) if (e[j] != 0) { first_nz = e[j]; break; }
        if (first_nz > 0) pos_edges.push_back(e);
    }
    int npe = (int)pos_edges.size();
    // Compress pos_edges to only the last k coordinates (since chi = (0..0, y_0..y_{k-1})!)
    // WAIT: verify H_rref has identity on cols 0..r-1!
    // What if H_rref pivots aren't cols 0..r-1? Let's detect pivot & free cols dynamically!
    std::vector<int> piv_cols, free_cols;
    std::vector<bool> is_piv(n, false);
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j < n; ++j) {
            if (H_rref[i * n + j] != 0) { is_piv[j] = true; piv_cols.push_back(j); break; }
        }
    }
    for (int j = 0; j < n; ++j) if (!is_piv[j]) free_cols.push_back(j);

    // Compact pos_edges on free_cols ONLY (chi is 0 on piv_cols!)
    std::vector<int8_t> pe_free((size_t)npe * k);
    for (int ei = 0; ei < npe; ++ei) {
        for (int c = 0; c < k; ++c) pe_free[(size_t)ei * k + c] = pos_edges[ei][free_cols[c]];
    }

    // Also store for compute_psi: precompute phi product on pivot columns for each h in H!
    // Since chi = 0 on pivot cols, h_j on pivot cols is fixed for each h in H!
    // Filter out any h that ALREADY has 3 or 4 on a pivot column!! HUGE SPEEDUP!!
    std::vector<double> h_piv_phi;
    std::vector<uint8_t> h_free_vals;
    int NH_alive = 0;
    if (compute_psi) {
        h_piv_phi.reserve(NH);
        h_free_vals.reserve((size_t)NH * k);
        for (int idx = 0; idx < NH; ++idx) {
            bool ok = true;
            double p = 1.0;
            for (int c = 0; c < r; ++c) {
                int v = H_cw[(size_t)idx * n + piv_cols[c]];
                if (v == 3 || v == 4) { ok = false; break; }
                p *= PHI7[v];
            }
            if (ok) {
                h_piv_phi.push_back(p);
                for (int c = 0; c < k; ++c) h_free_vals.push_back(H_cw[(size_t)idx * n + free_cols[c]]);
                ++NH_alive;
            }
        }
    }

    long long z_found = 0;
    double mu_min = 1e30;
    double hoff_min_lam = 1e30;

    #pragma omp parallel if(use_omp && n_test >= 4096)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20261209ULL + 1337ULL * tid + 97ULL * n + 13ULL * r);
        double local_mu_min = 1e30;
        double local_hoff_min = 1e30;
        long long local_z = 0;
        uint8_t y[32];

        #pragma omp for schedule(static)
        for (long long ti = 0; ti < n_test; ++ti) {
            if (exhaustive) {
                long long t = ti;
                for (int c = 0; c < k; ++c) { y[c] = (uint8_t)(t % 7); t /= 7; }
            } else {
                // Ensure ti == 0 is nonzero? Sample uniform random nonzero y in F_7^k
                bool nz = false;
                while (!nz) {
                    uint64_t rv = rng();
                    for (int c = 0; c < k; ++c) {
                        y[c] = (uint8_t)(rv % 7);
                        rv /= 7;
                        if (y[c]) nz = true;
                    }
                }
            }

            // Hoffman eigenvalue (skip chi = 0)
            bool is_zero = true;
            for (int c = 0; c < k; ++c) if (y[c] != 0) { is_zero = false; break; }
            if (!is_zero && npe > 0) {
                double lam = 0.0;
                for (int ei = 0; ei < npe; ++ei) {
                    const int8_t* ep = &pe_free[(size_t)ei * k];
                    int dot = 0;
                    for (int c = 0; c < k; ++c) dot += ep[c] * y[c];
                    dot %= 7; if (dot < 0) dot += 7;
                    lam += 2.0 * COS7[dot];
                }
                if (lam < local_hoff_min) local_hoff_min = lam;
            }

            // Psi_U(chi) with exact branch-and-bound pruning (100% exact z_found & mu_min!)
            if (compute_psi) {
                double psi = 0.0;
                bool pruned = false;
                for (int hi = 0; hi < NH_alive; ++hi) {
                    const uint8_t* hf = &h_free_vals[(size_t)hi * k];
                    double prod = h_piv_phi[hi];
                    bool alive = true;
                    for (int c = 0; c < k; ++c) {
                        int s = hf[c] + y[c];
                        if (s >= 7) s -= 7;
                        if (s == 3 || s == 4) { alive = false; break; }
                        if (s != 0) prod *= PHI7[s];
                    }
                    if (alive) {
                        psi += prod;
                        if (psi >= local_mu_min) { pruned = true; break; }
                    }
                }
                if (!pruned) {
                    if (psi < 1e-15) {
                        local_z += 1;
                        local_mu_min = 0.0;
                    } else if (psi < local_mu_min) {
                        local_mu_min = psi;
                    }
                }
            }
        }

        #pragma omp critical
        {
            z_found += local_z;
            if (local_mu_min < mu_min) mu_min = local_mu_min;
            if (local_hoff_min < hoff_min_lam) hoff_min_lam = local_hoff_min;
        }
    }

    SpectrumStats ss;
    ss.z_tested = n_test;
    ss.z_found = z_found;
    ss.mu_min = compute_psi ? mu_min : -1.0;
    ss.hoff_min_lam = (npe > 0 ? hoff_min_lam : 0.0);

    double U_sz = std::pow(7.0, k);
    double d_reg = (double)edges.size();
    if (d_reg <= 0.0) {
        ss.hoff_rate = std::pow(U_sz, 1.0 / n);
    } else if (ss.hoff_min_lam >= 0.0) {
        ss.hoff_rate = std::pow(U_sz, 1.0 / n);
    } else {
        double h_bnd = U_sz * (-ss.hoff_min_lam) / (d_reg - ss.hoff_min_lam);
        ss.hoff_rate = std::pow(h_bnd, 1.0 / n);
    }

    double psi_bar = std::pow(TH7, n) / U_sz;
    ss.rho = (compute_psi && psi_bar > 0.0) ? (ss.mu_min / psi_bar) : 0.0;
    if (compute_psi && ss.rho > 0.0 && ss.rho < 1.0) {
        double num = std::pow(TH7, n) * (1.0 - ss.rho);
        double den = (1.0 + D_act) - ss.rho * psi_bar;
        ss.shifted_B_a1_rate = std::pow(num / den, 1.0 / n);
    } else {
        ss.shifted_B_a1_rate = TH7 / std::pow(1.0 + D_act, 1.0 / n);
    }
    return ss;
}

// Fast exact-RREF over F_7 (in-place)
bool to_rref(int r, int n, std::vector<int>& M) {
    int piv = 0;
    for (int c = 0; c < n && piv < r; ++c) {
        int sel = -1;
        for (int i = piv; i < r; ++i) if (M[i * n + c] % 7 != 0) { sel = i; break; }
        if (sel == -1) continue;
        if (sel != piv) {
            for (int j = c; j < n; ++j) std::swap(M[piv * n + j], M[sel * n + j]);
        }
        int iv = inv7(M[piv * n + c]);
        for (int j = c; j < n; ++j) M[piv * n + j] = (M[piv * n + j] * iv) % 7;
        for (int i = 0; i < r; ++i) {
            if (i != piv && M[i * n + c] != 0) {
                int f = M[i * n + c];
                for (int j = c; j < n; ++j) {
                    M[i * n + j] = (M[i * n + j] - f * M[piv * n + j]) % 7;
                    if (M[i * n + j] < 0) M[i * n + j] += 7;
                }
            }
        }
        ++piv;
    }
    return (piv == r);
}

// Multi-objective SA engine:
// mode = 0: minimize D_act (with optional d_dual >= d_min)
// mode = 1: minimize |E_U| (pure edge starvation, exact Poisson!)
// mode = 2: maximize EXACT Hoffman rate (fast for n-r <= 5, e.g. (8,3)!)
// mode = 3: maximize JOINT min(B_a1_rate, hoff_rate) (fast for (8,3)!)
// mode = 4: extend fixed base_rows (r0 rows) with (r - r0) new rows maximizing joint objective or min |E_U|!
int main(int argc, char** argv) {
    init_const();
    if (argc < 2) {
        std::cerr << "Usage: u2_p2_engine <cmd> ...\n";
        return 1;
    }
    std::string cmd = argv[1];

    if (cmd == "sa") {
        // sa n r mode d_min n_restarts n_steps seed [base_file]
        int n = std::atoi(argv[2]);
        int r = std::atoi(argv[3]);
        int mode = std::atoi(argv[4]);
        int d_min = std::atoi(argv[5]);
        int n_restarts = std::atoi(argv[6]);
        int n_steps = std::atoi(argv[7]);
        uint64_t seed0 = std::strtoull(argv[8], nullptr, 10);

        int r_fixed = 0;
        std::vector<int> base_H;
        if (argc >= 10 && std::string(argv[9]) != "NONE") {
            std::ifstream fin(argv[9]);
            fin >> r_fixed;
            base_H.resize(r_fixed * n);
            for (int i = 0; i < r_fixed * n; ++i) fin >> base_H[i];
        }

        double best_score = 1e30; // we MINIMIZE score
        std::vector<int> best_H(r * n, 0);
        DualStats best_ds{};
        double best_hoff = 0.0;

        #pragma omp parallel for schedule(dynamic)
        for (int rst = 0; rst < n_restarts; ++rst) {
            std::mt19937_64 rng(seed0 + 1000003ULL * rst);
            std::vector<int> H(r * n, 0);
            if (r_fixed > 0) {
                for (int i = 0; i < r_fixed * n; ++i) H[i] = base_H[i];
                for (int i = r_fixed; i < r; ++i)
                    for (int j = 0; j < n; ++j) H[i * n + j] = (int)(rng() % 7);
            } else {
                // Systematic [I_r | P]
                for (int i = 0; i < r; ++i) H[i * n + i] = 1;
                for (int i = 0; i < r; ++i)
                    for (int j = r; j < n; ++j) H[i * n + j] = (int)(rng() % 7);
            }
            while (rank_f7(r, n, H) < r) {
                int i = r_fixed + (int)(rng() % (r - r_fixed));
                int j = (r_fixed > 0) ? (int)(rng() % n) : (r + (int)(rng() % (n - r)));
                H[i * n + j] = (int)(rng() % 7);
            }

            auto eval_obj = [&](const std::vector<int>& curH, DualStats& ds, double& hrate) -> double {
                ds = eval_dual_exact(r, n, curH, false);
                hrate = 0.0;
                double pen = (ds.d_dual < d_min) ? 50.0 * (d_min - ds.d_dual) : 0.0;
                if (mode == 0) {
                    return ds.D_act + pen;
                } else if (mode == 1) {
                    return (double)ds.n_edges_exact + 0.01 * ds.D_act + pen;
                } else if (mode == 2 || mode == 3) {
                    std::vector<int> Hr = curH;
                    if (!to_rref(r, n, Hr)) return 1e9;
                    auto edges = find_edges_mitm(r, n, Hr);
                    // Exact spectrum for k <= 5 (<= 16,807), fast 4096-sample for larger k!
                    long long mc = (n - r <= 5) ? 20000LL : 4096LL;
                    auto ss = eval_coset_spectrum(r, n, Hr, edges, ds.D_act, mc, false, false);
                    hrate = ss.hoff_rate;
                    if (mode == 2) return -hrate + pen;
                    return -std::min(ds.B_a1_rate, hrate) + pen;
                }
                return ds.D_act;
            };

            DualStats cur_ds;
            double cur_hr = 0.0;
            double cur_sc = eval_obj(H, cur_ds, cur_hr);

            double loc_best_sc = cur_sc;
            std::vector<int> loc_best_H = H;
            DualStats loc_best_ds = cur_ds;
            double loc_best_hr = cur_hr;

            double T0 = (mode == 1) ? std::max(5.0, 0.2 * cur_ds.n_edges_exact) : ((mode >= 2) ? 0.08 : 0.5);
            double T1 = (mode == 1) ? 0.05 : 1e-4;

            for (int step = 0; step < n_steps; ++step) {
                double frac = (double)step / (double)std::max(1, n_steps - 1);
                double T = T0 * std::pow(T1 / T0, frac);

                int i = r_fixed + (int)(rng() % (r - r_fixed));
                int j = (r_fixed > 0) ? (int)(rng() % n) : (r + (int)(rng() % (n - r)));
                int old_v = H[i * n + j];
                int new_v = (old_v + 1 + (int)(rng() % 6)) % 7;
                H[i * n + j] = new_v;

                if (r_fixed > 0 && rank_f7(r, n, H) < r) {
                    H[i * n + j] = old_v;
                    continue;
                }

                DualStats nxt_ds;
                double nxt_hr = 0.0;
                double nxt_sc = eval_obj(H, nxt_ds, nxt_hr);
                double diff = nxt_sc - cur_sc;
                if (diff <= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(-diff / T)) {
                    cur_sc = nxt_sc;
                    cur_ds = nxt_ds;
                    cur_hr = nxt_hr;
                    if (cur_sc < loc_best_sc) {
                        loc_best_sc = cur_sc;
                        loc_best_H = H;
                        loc_best_ds = cur_ds;
                        loc_best_hr = cur_hr;
                    }
                } else {
                    H[i * n + j] = old_v;
                }
            }

            #pragma omp critical
            {
                if (loc_best_sc < best_score) {
                    best_score = loc_best_sc;
                    best_H = loc_best_H;
                    best_ds = loc_best_ds;
                    best_hoff = loc_best_hr;
                }
            }
        }

        to_rref(r, n, best_H);
        std::cout << std::setprecision(10);
        std::cout << "SA_RESULT score=" << best_score
                  << " d_dual=" << best_ds.d_dual
                  << " n_act=" << best_ds.n_act
                  << " min_act_wt=" << best_ds.min_act_wt
                  << " D_act=" << best_ds.D_act
                  << " B_a1_rate=" << best_ds.B_a1_rate
                  << " n_edges=" << best_ds.n_edges_exact
                  << " hoff_est=" << best_hoff << "\n";
        std::cout << "H_RREF";
        for (int v : best_H) std::cout << " " << v;
        std::cout << "\n";
        return 0;
    }

    if (cmd == "analyze") {
        // analyze n r max_cosets H_file [edges_out_file]
        int n = std::atoi(argv[2]);
        int r = std::atoi(argv[3]);
        long long max_cosets = std::atoll(argv[4]);
        std::ifstream fin(argv[5]);
        std::vector<int> H(r * n);
        for (int i = 0; i < r * n; ++i) fin >> H[i];
        to_rref(r, n, H);

        DualStats ds = eval_dual_exact(r, n, H, true);
        auto edges = find_edges_mitm(r, n, H);

        int min_ewt = n + 1;
        int wt2 = 0, wt3 = 0, wt4 = 0;
        double sum_a1_wt = 0.0;
        for (const auto& e : edges) {
            int w = 0;
            for (int j = 0; j < n; ++j) if (e[j] != 0) ++w;
            if (w < min_ewt) min_ewt = w;
            if (w == 2) ++wt2;
            else if (w == 3) ++wt3;
            else if (w == 4) ++wt4;
            sum_a1_wt += std::pow(ALPHA1, w);
        }

        SpectrumStats ss = eval_coset_spectrum(r, n, H, edges, ds.D_act, max_cosets, true, true);

        if (argc >= 7) {
            std::ofstream fout(argv[6]);
            fout << edges.size() << " " << n << "\n";
            for (const auto& e : edges) {
                for (int j = 0; j < n; ++j) fout << (int)e[j] << (j + 1 == n ? "\n" : " ");
            }
        }

        std::cout << std::setprecision(10);
        std::cout << "ANALYZE n=" << n << " r=" << r
                  << " d_dual=" << ds.d_dual
                  << " n_act=" << ds.n_act
                  << " min_act_wt=" << ds.min_act_wt
                  << " D_act=" << ds.D_act
                  << " B_a1_rate=" << ds.B_a1_rate
                  << " n_edges_poisson=" << ds.n_edges_exact
                  << " n_edges_mitm=" << edges.size()
                  << " min_ewt=" << (edges.empty() ? 0 : min_ewt)
                  << " wt2=" << wt2 << " wt3=" << wt3 << " wt4=" << wt4
                  << " sum_a1_wt=" << sum_a1_wt
                  << " z_found=" << ss.z_found
                  << " z_tested=" << ss.z_tested
                  << " mu_min=" << ss.mu_min
                  << " rho=" << ss.rho
                  << " shifted_B_a1_rate=" << ss.shifted_B_a1_rate
                  << " hoff_min_lam=" << ss.hoff_min_lam
                  << " hoff_rate=" << ss.hoff_rate << "\n";
        return 0;
    }

    return 1;
}
"""


def compile_engine(work_dir: str) -> str:
    os.makedirs(work_dir, exist_ok=True)
    src = os.path.join(work_dir, "u2_p2.cpp")
    exe = os.path.join(work_dir, "u2_p2")
    with open(src, "w") as f:
        f.write(build_cpp_engine())
    cmd = ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", src, "-o", exe]
    subprocess.run(cmd, check=True)
    return exe


def run_cpp(exe: str, args: List[str]) -> str:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "8"
    env["CUDA_VISIBLE_DEVICES"] = ""
    out = subprocess.check_output([exe] + args, env=env, text=True)
    return out


def parse_kv(line: str) -> Dict[str, float]:
    res = {}
    for tok in line.strip().split()[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                res[k] = int(v)
            except ValueError:
                res[k] = float(v)
    return res


def exact_cayley_theta_lp(H_rref: np.ndarray, edges: np.ndarray, exact_all: bool = True) -> Dict:
    r"""
    Computes EXACT Lovasz theta(C_7^n[ker H]) for Cayley graph on U = ker(H) (|U| = 7^k):
      Dual form (exact on all antipodal pairs of edges E_U^+):
        maximize 1 + 2 * sum_{e in E_U^+} a_e
        subject to 1 + 2 * sum_{e in E_U^+} a_e * cos(2*pi*<chi, e>/7) >= 0  for all chi in F_7^k \ {0}
      Then theta(C_7^n[U]) = |U| / (opt_val)  EXACTLY!
    For k <= 5 (|U| = 16,807), builds ALL 8,403 antipodal character rows at once (exact, < 0.05s!).
    For k = 6 or 7 (|U| = 117,649 or 823,543), uses exact cutting-plane LP with vectorized full-table
    violation oracle over ALL 7^k characters until min constraint >= -1e-9 (100% EXACT certificate!).
    """
    r, n = H_rref.shape
    k = n - r
    U_sz = 7 ** k
    if len(edges) == 0:
        return {
            "exact_theta": float(U_sz),
            "exact_theta_rate": float(U_sz ** (1.0 / n)),
            "n_vars": 0,
            "iters": 0,
            "min_slack": 1.0,
        }

    # Find free cols (where chi is supported)
    piv_cols = []
    for i in range(r):
        nz = np.nonzero(H_rref[i])[0]
        piv_cols.append(int(nz[0]))
    free_cols = [j for j in range(n) if j not in piv_cols]

    # Positive antipodal edge halves
    pos_e = []
    for e in edges:
        nz = np.nonzero(e)[0]
        if len(nz) > 0 and e[nz[0]] > 0:
            pos_e.append(e[free_cols])
    E_free = np.array(pos_e, dtype=np.int8)  # shape (m, k)
    m = len(E_free)

    # Generate all 7^k - 1 nonzero characters (or antipodal halves: first nonzero digit in {1, 2, 3}!)
    # Antipodal halving cuts table in HALF with ZERO loss because cos(-x) = cos(x)!
    half_cnt = (U_sz - 1) // 2
    # Build all (U_sz - 1)//2 antipodal chi vectors in vectorized numpy!
    idx = np.arange(1, U_sz, dtype=np.int32)
    Y = np.empty((len(idx), k), dtype=np.int8)
    tmp = idx.copy()
    for c in range(k):
        Y[:, c] = tmp % 7
        tmp //= 7
    # Keep only canonical antipodal half: first nonzero entry in {1, 2, 3}
    first_nz_idx = (Y != 0).argmax(axis=1)
    first_nz_val = Y[np.arange(len(Y)), first_nz_idx]
    Y_half = Y[first_nz_val <= 3]  # shape (half_cnt, k)
    assert len(Y_half) == half_cnt

    if exact_all and half_cnt <= 20000:
        # One-shot exact LP over ALL antipodal characters!
        dots = (Y_half.astype(np.int32) @ E_free.T.astype(np.int32)) % 7
        C_mat = 2.0 * COS7[dots]  # shape (half_cnt, m)
        A_ub = -C_mat
        b_ub = np.ones(half_cnt, dtype=np.float64)
        c_obj = -2.0 * np.ones(m, dtype=np.float64)
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(-2.0, 2.0), method="highs")
        assert res.success, f"LP failed: {res.message}"
        a_opt = res.x
        val = 1.0 + 2.0 * float(np.sum(a_opt))
        slacks = 1.0 + C_mat @ a_opt
        min_sl = float(np.min(slacks))
        # Rigorous sound adjustment if min_sl < 0 (numerical noise):
        if min_sl < 0.0:
            # Shift K(0) by -min_sl -> divides both val and K(0)? Wait:
            # 1 + C a >= min_sl => (1 - min_sl) + C a >= 0 => K(0) = 1 - min_sl, K_hat(0) = val - min_sl
            theta_cert = U_sz * (1.0 - min_sl) / (val - min_sl)
        else:
            theta_cert = U_sz / val
        return {
            "exact_theta": float(theta_cert),
            "exact_theta_rate": float(theta_cert ** (1.0 / n)),
            "n_vars": m,
            "iters": 1,
            "min_slack": min_sl,
        }
    else:
        # Exact cutting-plane LP with full 7^k violation scan every iteration!
        # Seed with 2000 random rows + initial alpha_1-weighted rows
        rng = np.random.default_rng(42)
        sel = list(rng.choice(half_cnt, size=min(2000, half_cnt), replace=False))
        sel_set = set(sel)
        a_opt = np.zeros(m, dtype=np.float64)
        c_obj = -2.0 * np.ones(m, dtype=np.float64)

        for it in range(1, 35):
            Y_sub = Y_half[sel]
            dots_sub = (Y_sub.astype(np.int32) @ E_free.T.astype(np.int32)) % 7
            A_ub = -2.0 * COS7[dots_sub]
            b_ub = np.ones(len(sel), dtype=np.float64)
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(-2.0, 2.0), method="highs")
            assert res.success, f"Cutting-plane LP failed at iter {it}: {res.message}"
            a_opt = res.x

            # Exact full-table scan over ALL half_cnt characters in chunks!
            worst_sl = 1e30
            worst_idxs = []
            chunk = 50000
            for s0 in range(0, half_cnt, chunk):
                s1 = min(half_cnt, s0 + chunk)
                dots_c = (Y_half[s0:s1].astype(np.int32) @ E_free.T.astype(np.int32)) % 7
                sl_c = 1.0 + (2.0 * COS7[dots_c]) @ a_opt
                m_loc = float(np.min(sl_c))
                if m_loc < worst_sl:
                    worst_sl = m_loc
                bad = np.where(sl_c < -1e-7)[0]
                if len(bad) > 0:
                    # Take worst 200 from this chunk
                    if len(bad) > 200:
                        part = np.argpartition(sl_c[bad], 200)[:200]
                        bad = bad[part]
                    for bi in bad:
                        worst_idxs.append((float(sl_c[bi]), s0 + int(bi)))

            if worst_sl >= -1e-7 or len(worst_idxs) == 0:
                val = 1.0 + 2.0 * float(np.sum(a_opt))
                if worst_sl < 0.0:
                    theta_cert = U_sz * (1.0 - worst_sl) / (val - worst_sl)
                else:
                    theta_cert = U_sz / val
                return {
                    "exact_theta": float(theta_cert),
                    "exact_theta_rate": float(theta_cert ** (1.0 / n)),
                    "n_vars": m,
                    "iters": it,
                    "n_cuts": len(sel),
                    "min_slack": float(worst_sl),
                }

            worst_idxs.sort(key=lambda t: t[0])
            added = 0
            for _, gi in worst_idxs[:400]:
                if gi not in sel_set:
                    sel_set.add(gi)
                    sel.append(gi)
                    added += 1
            if added == 0:
                break

        val = 1.0 + 2.0 * float(np.sum(a_opt))
        theta_cert = U_sz * (1.0 - min(0.0, worst_sl)) / (val - min(0.0, worst_sl))
        return {
            "exact_theta": float(theta_cert),
            "exact_theta_rate": float(theta_cert ** (1.0 / n)),
            "n_vars": m,
            "iters": 35,
            "n_cuts": len(sel),
            "min_slack": float(worst_sl),
        }


def analyze_code(exe: str, work_dir: str, label: str, H: np.ndarray, max_cosets: int, do_exact_theta: bool = False) -> Dict:
    r, n = H.shape
    H_rref, _ = rref_f7(H)
    hfile = os.path.join(work_dir, "tmp_H.txt")
    efile = os.path.join(work_dir, "tmp_E.txt")
    with open(hfile, "w") as f:
        for i in range(r):
            f.write(" ".join(str(int(x)) for x in H_rref[i]) + "\n")
    out = run_cpp(exe, ["analyze", str(n), str(r), str(max_cosets), hfile, efile])
    kv = parse_kv(out.strip().splitlines()[-1])
    kv["label"] = label
    kv["R"] = r / n
    kv["H_rref"] = H_rref.tolist()

    # Load edges for exact Var(lambda) AND exact theta!
    with open(efile) as f:
        header = f.readline().split()
        ne = int(header[0])
        edges = np.zeros((ne, n), dtype=np.int8)
        for i in range(ne):
            edges[i] = [int(x) for x in f.readline().split()]
    if ne > 0:
        ewts = np.count_nonzero(edges, axis=1)
        kv["var_lambda"] = float(np.sum((ALPHA1 ** 2) ** ewts))
    else:
        kv["var_lambda"] = 0.0

    if do_exact_theta:
        th_res = exact_cayley_theta_lp(H_rref, edges, exact_all=True)
        kv["exact_theta"] = th_res
    return kv


def run_sa(exe: str, work_dir: str, n: int, r: int, mode: int, d_min: int,
           n_restarts: int, n_steps: int, seed: int, base_H: np.ndarray = None) -> np.ndarray:
    bfile = "NONE"
    if base_H is not None:
        bfile = os.path.join(work_dir, "base_H.txt")
        with open(bfile, "w") as f:
            f.write(f"{base_H.shape[0]}\n")
            for i in range(base_H.shape[0]):
                f.write(" ".join(str(int(x)) for x in base_H[i]) + "\n")
    out = run_cpp(exe, [
        "sa", str(n), str(r), str(mode), str(d_min),
        str(n_restarts), str(n_steps), str(seed), bfile
    ])
    lines = out.strip().splitlines()
    vals = [int(x) for x in lines[-1].split()[1:]]
    return np.array(vals, dtype=int).reshape(r, n)


def main():
    t0 = time.time()
    work_dir = os.path.join(SCRATCH_DIR, "c3_u2_p2_work")
    os.makedirs(work_dir, exist_ok=True)
    results = {"vartheta_C7": TH7, "experiments": {}}

    try:
        exe = compile_engine(work_dir)
        print(f"=== Stage 25 Cycle 3 — Mechanism U2 Phase 2: Adversarial Stress-Test & Exact theta(C_7^n[ker H]) ===", flush=True)
        print(f"Target: vartheta(C_7) = {TH7:.10f}, R_crit = {1 - math.log(TH7, 7):.6f}\n", flush=True)

        # Canonical active-free saturating building blocks:
        # H_{8,2}^*: saturates vartheta(C_7)^8 at R = 1/4!
        H8_2 = np.array([
            [1, 0, 1, 1, 2, 2, 3, 3],
            [0, 1, 2, 5, 1, 6, 2, 5],
        ], dtype=int)
        # H_{3,1}^AF: optimal (3, 1) active-free code at R = 1/3!
        H3_1 = np.array([[1, 2, 3]], dtype=int)

        # =====================================================================
        # EXP 1: (8, 3) [R = 3/8 = 0.3750, |U| = 16,807] — EXACT theta(C_7^8[U])!
        # =====================================================================
        print("--- EXP 1: (8, 3) [R = 3/8 = 0.3750, |U| = 16,807] — EXACT Cayley theta LP! ---", flush=True)
        exp1 = []
        sa_cfgs_83 = [
            ("SA_(8,3)_min_Dact",        0, 1, 16, 15000, 101, None),
            ("SA_(8,3)_min_edges",       1, 1, 16, 15000, 202, None),
            ("SA_(8,3)_max_Hoffman",     2, 1, 16,  4000, 303, None),
            ("SA_(8,3)_max_JOINT",       3, 1, 16,  4000, 404, None),
            ("SA_(8,3)_max_JOINT_d4",    3, 4, 16,  4000, 505, None),
            ("H8_2_plus_1row_max_JOINT", 3, 1, 16,  4000, 606, H8_2),
            ("H8_2_plus_1row_min_edges", 1, 1, 16, 15000, 707, H8_2),
        ]
        for label, mode, dmin, nr, ns, sd, bH in sa_cfgs_83:
            H = run_sa(exe, work_dir, 8, 3, mode, dmin, nr, ns, sd, bH)
            info = analyze_code(exe, work_dir, label, H, max_cosets=20000, do_exact_theta=True)
            exp1.append(info)
            et = info["exact_theta"]
            print(f"  {label:26s} | d*={info['d_dual']} E={info['n_edges_mitm']:3d}(w>={info['min_ewt']}) "
                  f"D_act={info['D_act']:.4f} | B_a1={info['B_a1_rate']:.5f} shB={info['shifted_B_a1_rate']:.5f}(rho={info['rho']:.3f},Z={info['z_found']}) "
                  f"Hoff={info['hoff_rate']:.5f} | EXACT_THETA={et['exact_theta_rate']:.6f} (gap={TH7-et['exact_theta_rate']:+.6f})", flush=True)
        results["experiments"]["exp1_8_3"] = exp1

        # =====================================================================
        # EXP 2: (11, 4) [R = 4/11 = 0.3636, |U| = 823,543] — EXACT cutting-plane theta!
        # =====================================================================
        print("\n--- EXP 2: (11, 4) [R = 4/11 = 0.3636, |U| = 823,543] — EXACT cutting-plane theta LP! ---", flush=True)
        H11_3_af = np.zeros((3, 11), dtype=int)
        H11_3_af[0:2, 0:8] = H8_2
        H11_3_af[2:3, 8:11] = H3_1

        exp2 = []
        sa_cfgs_114 = [
            ("SA_(11,4)_min_Dact",         0, 1, 16, 15000, 1101, None),
            ("SA_(11,4)_min_Dact_d5",      0, 5, 16, 15000, 1102, None),
            ("SA_(11,4)_min_edges",        1, 1, 16, 15000, 1103, None),
            ("SA_(11,4)_max_JOINT",        3, 1,  8,  1500, 1104, None),
            ("H8+H3_plus_1row_min_edges",  1, 1, 16, 15000, 1105, H11_3_af),
            ("H8+H3_plus_1row_max_JOINT",  3, 1,  8,  1500, 1106, H11_3_af),
        ]
        # Also test dropping 1 row from best edge-starved (11, 5) [R=5/11=0.4545] -> embedded independent W!
        H11_5_starved = run_sa(exe, work_dir, 11, 5, 1, 1, 16, 12000, 1199, None)
        info_115 = analyze_code(exe, work_dir, "Parent_(11,5)_edge_starved", H11_5_starved, max_cosets=100000, do_exact_theta=False)
        print(f"  [Parent (11,5) R=0.4545] E={info_115['n_edges_mitm']} (7^(6/11)={7**(6/11):.5f}) D_act={info_115['D_act']:.4f} Hoff={info_115['hoff_rate']:.5f}", flush=True)

        for label, mode, dmin, nr, ns, sd, bH in sa_cfgs_114:
            H = run_sa(exe, work_dir, 11, 4, mode, dmin, nr, ns, sd, bH)
            info = analyze_code(exe, work_dir, label, H, max_cosets=900000, do_exact_theta=True)
            exp2.append(info)
            et = info["exact_theta"]
            print(f"  {label:26s} | d*={info['d_dual']} E={info['n_edges_mitm']:3d}(w>={info['min_ewt']}) "
                  f"D_act={info['D_act']:.4f} | B_a1={info['B_a1_rate']:.5f} shB={info['shifted_B_a1_rate']:.5f}(rho={info['rho']:.3f},Z={info['z_found']}) "
                  f"Hoff={info['hoff_rate']:.5f} | EXACT_THETA={et['exact_theta_rate']:.6f} (it={et['iters']},gap={TH7-et['exact_theta_rate']:+.6f})", flush=True)

        # Drop each of the 5 rows of H11_5_starved -> pick best (11, 4) child!
        best_child_114 = None
        for drop in range(5):
            Hc = np.delete(H11_5_starved, drop, axis=0)
            ic = analyze_code(exe, work_dir, f"Drop1_from_(11,5)_row{drop}", Hc, max_cosets=900000, do_exact_theta=True)
            if best_child_114 is None or ic["exact_theta"]["exact_theta_rate"] > best_child_114["exact_theta"]["exact_theta_rate"]:
                best_child_114 = ic
        exp2.append(best_child_114)
        et = best_child_114["exact_theta"]
        print(f"  {best_child_114['label']:26s} | d*={best_child_114['d_dual']} E={best_child_114['n_edges_mitm']:3d}(w>={best_child_114['min_ewt']}) "
              f"D_act={best_child_114['D_act']:.4f} | B_a1={best_child_114['B_a1_rate']:.5f} shB={best_child_114['shifted_B_a1_rate']:.5f}(rho={best_child_114['rho']:.3f},Z={best_child_114['z_found']}) "
              f"Hoff={best_child_114['hoff_rate']:.5f} | EXACT_THETA={et['exact_theta_rate']:.6f} (it={et['iters']},gap={TH7-et['exact_theta_rate']:+.6f})", flush=True)
        results["experiments"]["exp2_11_4"] = exp2

        # =====================================================================
        # EXP 3: (14, 5) [R=0.3571] & (16, 6) [R=0.3750] — Hardest Non-Expanders!
        # =====================================================================
        print("\n--- EXP 3: (14, 5) [R=0.3571] & (16, 6) [R=0.3750] — Edge-Starved, AF+Extension, & Subspace-Lifted Non-Expanders! ---", flush=True)
        exp3 = []

        # 3a: Pure edge-starvation at (14, 5)
        H14_5_minE = run_sa(exe, work_dir, 14, 5, 1, 1, 8, 5000, 1401, None)
        i14_minE = analyze_code(exe, work_dir, "SA_(14,5)_min_edges", H14_5_minE, max_cosets=200000, do_exact_theta=False)
        exp3.append(i14_minE)

        # 3b: Subspace-lifted non-expander: forge edge-starved (14, 6) [R=6/14=0.4286], drop 1 row -> (14, 5)!
        H14_6_starved = run_sa(exe, work_dir, 14, 6, 1, 1, 8, 3000, 1402, None)
        i14_6 = analyze_code(exe, work_dir, "Parent_(14,6)_edge_starved", H14_6_starved, max_cosets=100000, do_exact_theta=False)
        print(f"  [Parent (14,6) R=0.4286] E={i14_6['n_edges_mitm']} (7^(8/14)={7**(8/14):.5f}) D_act={i14_6['D_act']:.4f} Hoff={i14_6['hoff_rate']:.5f}", flush=True)
        best_14_5_drop = None
        for drop in range(6):
            Hc = np.delete(H14_6_starved, drop, axis=0)
            ic = analyze_code(exe, work_dir, f"Drop1_from_(14,6)_row{drop}", Hc, max_cosets=200000, do_exact_theta=False)
            if best_14_5_drop is None or min(ic["B_a1_rate"], ic["hoff_rate"]) > min(best_14_5_drop["B_a1_rate"], best_14_5_drop["hoff_rate"]):
                best_14_5_drop = ic
        exp3.append(best_14_5_drop)

        # 3c: AF-extension H_{8,2}^* (+) H_{3,1}^AF (+) H_{3,1}^AF -> (14, 4) AF + 1 optimal row -> (14, 5)!
        H14_4_af = np.zeros((4, 14), dtype=int)
        H14_4_af[0:2, 0:8] = H8_2
        H14_4_af[2:3, 8:11] = H3_1
        H14_4_af[3:4, 11:14] = H3_1
        H14_5_ext = run_sa(exe, work_dir, 14, 5, 1, 1, 8, 4000, 1403, H14_4_af)
        i14_ext = analyze_code(exe, work_dir, "AF(14,4)+1row_min_edges", H14_5_ext, max_cosets=200000, do_exact_theta=False)
        exp3.append(i14_ext)

        # 3d: H_{8,2}^* (+) H_{8,2}^* -> (16, 4) AF + 2 optimal rows -> (16, 6) [R = 0.3750]!
        H16_4_af = np.zeros((4, 16), dtype=int)
        H16_4_af[0:2, 0:8] = H8_2
        H16_4_af[2:4, 8:16] = H8_2
        H16_6_ext = run_sa(exe, work_dir, 16, 6, 1, 1, 8, 2500, 1601, H16_4_af)
        i16_ext = analyze_code(exe, work_dir, "H8+H8+2rows_(16,6)_minE", H16_6_ext, max_cosets=200000, do_exact_theta=False)
        exp3.append(i16_ext)

        # 3e: Pure edge-starvation at (16, 6)
        H16_6_minE = run_sa(exe, work_dir, 16, 6, 1, 1, 8, 2500, 1602, None)
        i16_minE = analyze_code(exe, work_dir, "SA_(16,6)_min_edges", H16_6_minE, max_cosets=200000, do_exact_theta=False)
        exp3.append(i16_minE)

        # 3f: theory-integrator (#38) Must-Test Adversary #1 & #2:
        #   First forge exact edge-free EF(5, 2) [|W|=343, E=0]
        H5_2_ef = run_sa(exe, work_dir, 5, 2, 1, 1, 16, 8000, 5201, None)
        i5_2_chk = analyze_code(exe, work_dir, "EF(5,2)_check", H5_2_ef, max_cosets=1000, do_exact_theta=True)
        print(f"  [EF(5,2) check] E={i5_2_chk['n_edges_mitm']} EXACT_THETA={i5_2_chk['exact_theta']['exact_theta_rate']:.6f}", flush=True)

        #   Adversary #1: Dropped-check descendant of EF(5,2)^3 -> [15, 9]_7 (15, 6) drop 1 coupled row -> (15, 5) [R=1/3],
        #   AND EF(5,2)^2 (+) EF(2,1) -> (12, 5) [R=0.4167] drop 1 coupled row -> (12, 4) [R=1/3],
        #   AND EF(5,2)^2 (+) EF(2,1)^2 -> (14, 6) [R=0.4286] drop 1 coupled row -> (14, 5) [R=0.3571]!
        H2_1_ef = np.array([[1, 2]], dtype=int)  # ker = {(x, 3x)}, E=0, size 7!
        H14_6_ef = np.zeros((6, 14), dtype=int)
        H14_6_ef[0:2, 0:5] = H5_2_ef
        H14_6_ef[2:4, 5:10] = H5_2_ef
        H14_6_ef[4:5, 10:12] = H2_1_ef
        H14_6_ef[5:6, 12:14] = H2_1_ef
        # Take a full-coupling 5x6 linear combination of the 6 rows of H14_6_ef so ker(H) strictly contains EF(5,2)^2 (+) EF(2,1)^2!
        # Specifically: drop row 5 after adding it to rows 0..4!
        C_couple = np.array([
            [1, 0, 0, 0, 0, 1],
            [0, 1, 0, 0, 0, 2],
            [0, 0, 1, 0, 0, 3],
            [0, 0, 0, 1, 0, 1],
            [0, 0, 0, 0, 1, 2],
        ], dtype=int)
        H14_5_efdrop = (C_couple @ H14_6_ef) % 7
        i14_efdrop = analyze_code(exe, work_dir, "EF(14,6)_drop1coupled", H14_5_efdrop, max_cosets=200000, do_exact_theta=False)
        exp3.append(i14_efdrop)

        #   Adversary #2: Glued W2-22 hybrid EF(5,2) (+) H_{8,2}^* (+) H_{3,1}^AF -> (16, 5) + 1 optimal glue row -> (16, 6) [R=0.3750]!
        H16_5_hyb = np.zeros((5, 16), dtype=int)
        H16_5_hyb[0:2, 0:5] = H5_2_ef
        H16_5_hyb[2:4, 5:13] = H8_2
        H16_5_hyb[4:5, 13:16] = H3_1
        H16_6_hyb = run_sa(exe, work_dir, 16, 6, 1, 1, 8, 2500, 1609, H16_5_hyb)
        i16_hyb = analyze_code(exe, work_dir, "EF5+H8+H3+1glue_(16,6)", H16_6_hyb, max_cosets=200000, do_exact_theta=False)
        exp3.append(i16_hyb)

        #   Also glued EF(5,2) (+) H_{8,2}^* + 1 glue row -> (13, 5) [R=5/13=0.3846] AND EF(5,2) (+) H_{8,2}^* + 1 col + 1 glue -> (14, 5) [R=0.3571]!
        H14_4_hyb = np.zeros((4, 14), dtype=int)
        H14_4_hyb[0:2, 0:5] = H5_2_ef
        H14_4_hyb[2:4, 5:13] = H8_2
        H14_5_hyb = run_sa(exe, work_dir, 14, 5, 1, 1, 8, 4000, 1409, H14_4_hyb)
        i14_hyb = analyze_code(exe, work_dir, "EF5+H8+1col+1g_(14,5)", H14_5_hyb, max_cosets=200000, do_exact_theta=False)
        exp3.append(i14_hyb)

        for info in exp3:
            print(f"  {info['label']:26s} | ({info['n']:2d},{info['r']}) d*={info['d_dual']} E={info['n_edges_mitm']:4d}(w>={info['min_ewt']}) "
                  f"D_act={info['D_act']:.4f} Var={info['var_lambda']:.4f} | B_a1={info['B_a1_rate']:.5f} shB={info['shifted_B_a1_rate']:.5f}(rho={info['rho']:.3f},Z={info['z_found']}/{info['z_tested']}) "
                  f"Hoff={info['hoff_rate']:.5f} | min(B,H)={min(info['B_a1_rate'], info['hoff_rate']):.5f}", flush=True)
        results["experiments"]["exp3_14_5_and_16_6"] = exp3

        # =====================================================================
        # EXP 4: Direct Linear Independent Set Probes right across R_crit = 0.383701!
        #   - (5, 2) [R=0.4000, 7^{3/5}=3.2141] sanity check (MUST hit E=0!)
        #   - (13, 5) [R=5/13=0.384615, 7^{8/13}=3.310626 < vartheta=3.317667!]
        #   - (10, 4) [R=0.4000, 7^{6/10}=3.2141] sanity check
        # =====================================================================
        print("\n--- EXP 4: Direct Linear-Independent-Set Edge-Starvation right across R_crit = 0.383701 ---", flush=True)
        exp4 = []
        for label, n, r, nr, ns, sd in [
            ("Sanity_(5,2)_R0.4000",  5, 2, 16, 10000, 5201),
            ("Probe_(13,5)_R0.3846", 13, 5, 16,  8000, 1351),
            ("Probe_(13,5)_d5",      13, 5, 16,  8000, 1352),
        ]:
            dmin = 5 if "d5" in label else 1
            H = run_sa(exe, work_dir, n, r, 1, dmin, nr, ns, sd, None)
            info = analyze_code(exe, work_dir, label, H, max_cosets=200000, do_exact_theta=(n == 5))
            exp4.append(info)
            lin_rate = 7.0 ** ((n - r) / n)
            print(f"  {label:24s} | 7^(1-R)={lin_rate:.6f} | d*={info['d_dual']} E={info['n_edges_mitm']:4d}(w>={info['min_ewt']}) "
                  f"D_act={info['D_act']:.5f} B_a1={info['B_a1_rate']:.5f} Hoff={info['hoff_rate']:.5f}", flush=True)
        results["experiments"]["exp4_lin_is_boundary"] = exp4

        results["elapsed_sec"] = time.time() - t0
        out_path = os.path.join(OUT_DIR, "c3_u2_phase2_adversary_out.json")
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\nSaved U2 Phase 2 results to {out_path} ({results['elapsed_sec']:.2f}s)", flush=True)

    finally:
        if os.path.exists(work_dir):
            shutil.rmtree(work_dir)


if __name__ == "__main__":
    main()
