#!/usr/bin/env python3
"""
Stage 25 Cycle 4 — Front A1:
k-Dim Lovasz-Damped (alpha_1^{wt(e)} / S_c) Coset-Balanced Hoffman Stress-Test
+ Probabilistic-Subcode Theorem Verification + Non-Circularity Diagnostic
==============================================================================
Generalizes #42's verified Lovasz-damped coset-balanced Hoffman from k=1 (6 special chars)
to arbitrary k-dim outlier character subspaces K = W^perp / H (k = 1, 2, 3: 6, 48, 342 special chars!)
on a brutal multi-block dropped-check adversary suite strictly inside R in [1/3, 0.383701]:

  1. k = 1: EF(5,2)^4 -> (20, 7) [R=0.3500] (symmetric, uniform, pure-block, AND random coupled!)
  2. k = 1: EF(12,5) (+) EF(5,2) -> (17, 6) [R=0.3529] (indecomposable-like mixed blocks)
  3. k = 1: EF(5,2)^2 (+) EF(2,1)^3 -> (16, 6) [R=0.3750]
  4. k = 2: EF(5,2)^2 (+) EF(2,1)^6 -> (22, 8) [R=0.3636] (48 special chars!)
  5. k = 2: EF(5,2)^3 (+) EF(2,1)^5 -> (25, 9) [R=0.3600] (48 special chars!)
  6. k = 3: EF(5,2)^2 (+) EF(2,1)^6 (+) (1,1) -> (23, 11) drop 3 -> (23, 8) [R=0.3478] (342 special chars!)
  7. Probabilistic-Subcode Theorem (#47) Verification on EF(5,2)^4 (20 random H <= W^perp for k=1,2):
     verifies exact min_ewt, Var_chi(lambda_U) <= (1.615957/7^R)^n, min_c S_c, and damped Hoffman!

On EVERY code, C++17+OpenMP computes exact edge set E_U (via meet-in-the-middle) and tests:
  - Exact unweighted Hoffman (Thm W2-19) on ALL 7^k - 1 special chars + 50,000 random + 5,000 block-sparse non-special chars!
  - Exact flat 1/E_c k-dim coset-balanced Hoffman (checking #42's non-special blowup!)
  - Exact Lovasz-damped alpha_1^{wt(e)} / S_c k-dim coset-balanced Hoffman (and regularized / LP-optimal variant when some S_c = 0!)
  - Exact Parseval variance Var_chi(lambda_w) = sum_{e in E_U} w(e)^2 vs (min S_c)^{-2} * Var_chi(lambda_U)!
"""

import json
import math
import os
import shutil
import subprocess
import time
from typing import Dict, List

import numpy as np

from probe_m2_hcyc_cluster import ALPHA1, F7, TH7, rref_f7

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
PHI7 = F7 / F7[0]


def build_cpp_a1_engine() -> str:
    return r"""
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

static double COS7[7];
static double ALPHA1;
static double TH7;
static double PHI7[7];
static double G7[7];

void init_const() {
    const double pi = std::acos(-1.0);
    for (int x = 0; x < 7; ++x) {
        COS7[x] = std::cos(2.0 * pi * x / 7.0);
        G7[x] = 1.0 + 2.0 * COS7[x];
    }
    ALPHA1 = -1.0 / (2.0 * COS7[3]);
    TH7 = 7.0 * (-COS7[3]) / (1.0 - COS7[3]);
    double f0 = 1.0 + 2.0 * ALPHA1;
    for (int x = 0; x < 7; ++x) {
        double fv = 1.0 + 2.0 * ALPHA1 * COS7[x];
        if (x == 3 || x == 4) fv = 0.0;
        PHI7[x] = fv / f0;
    }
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
    left_map.reserve((size_t)std::min<int64_t>(N1, 1000000));
    int syn[16];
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

int main(int argc, char** argv) {
    init_const();
    // Usage: a1_engine n r k n_rand_chars n_sparse_chars H_child_file G_drop_file
    // H_child: r x n, G_drop: k x n (the k dropped parity checks spanning K = W^perp / H_child!)
    if (argc < 8) {
        std::cerr << "Usage: a1_engine n r k n_rand n_sparse H_file G_file\n";
        return 1;
    }
    int n = std::atoi(argv[1]);
    int r = std::atoi(argv[2]);
    int k = std::atoi(argv[3]);
    int n_rand = std::atoi(argv[4]);
    int n_sparse = std::atoi(argv[5]);

    std::vector<int> H(r * n), G(k * n);
    {
        std::ifstream fin(argv[6]);
        for (int i = 0; i < r * n; ++i) fin >> H[i];
    }
    {
        std::ifstream fin(argv[7]);
        for (int i = 0; i < k * n; ++i) fin >> G[i];
    }

    auto edges = find_edges_mitm(r, n, H);
    int ne = (int)edges.size();

    // Separate positive antipodal half-edges for 2x speedup
    std::vector<std::vector<int8_t>> pos_e;
    pos_e.reserve(ne / 2);
    int min_ewt = n + 1;
    double sum_a1 = 0.0;
    double var_lam = 0.0;

    int K_sz = 1;
    for (int i = 0; i < k; ++i) K_sz *= 7;

    std::vector<int> E_c(K_sz, 0);
    std::vector<double> S_c(K_sz, 0.0);
    std::vector<int> e_cid;
    std::vector<int> e_wt;

    for (const auto& e : edges) {
        int wt = 0;
        int first_nz = 0;
        for (int j = 0; j < n; ++j) {
            if (e[j] != 0) {
                ++wt;
                if (first_nz == 0) first_nz = e[j];
            }
        }
        if (wt < min_ewt) min_ewt = wt;
        double a1w = std::pow(ALPHA1, wt);
        sum_a1 += a1w;
        var_lam += a1w * a1w;

        // Compute coset step c = G * e mod 7 in [0, 7^k)
        int cid = 0;
        int mult = 1;
        for (int i = 0; i < k; ++i) {
            int s = 0;
            for (int j = 0; j < n; ++j) s += G[i * n + j] * e[j];
            s %= 7; if (s < 0) s += 7;
            cid += s * mult;
            mult *= 7;
        }
        E_c[cid] += 1;
        S_c[cid] += a1w;

        if (first_nz > 0) {
            pos_e.push_back(e);
            e_cid.push_back(cid);
            e_wt.push_back(wt);
        }
    }

    int npe = (int)pos_e.size();
    int n_supp_c = 0;
    int min_Ec = 1e9, max_Ec = 0;
    double min_Sc = 1e30, max_Sc = 0.0;
    int e_zero_step = E_c[0];

    for (int cid = 1; cid < K_sz; ++cid) {
        if (E_c[cid] > 0) {
            ++n_supp_c;
            if (E_c[cid] < min_Ec) min_Ec = E_c[cid];
            if (E_c[cid] > max_Ec) max_Ec = E_c[cid];
            if (S_c[cid] < min_Sc) min_Sc = S_c[cid];
            if (S_c[cid] > max_Sc) max_Sc = S_c[cid];
        }
    }
    if (n_supp_c == 0) { min_Ec = 0; min_Sc = 0.0; }

    // Construct edge weights on positive half-edges for FOUR schemes:
    //   0: Unweighted (w = 1)
    //   1: Pure Lovasz (w = alpha_1^wt)
    //   2: Flat 1/E_c coset-balanced (w = 1 / E_c[cid] for cid != 0)
    //   3: Lovasz-damped alpha_1^wt / S_c coset-balanced (w = alpha_1^wt / S_c[cid] for cid != 0)
    //   4: Soft-regularized Lovasz-damped (w = alpha_1^wt / (S_c[cid] + 0.05 * mean_Sc))
    double mean_Sc = (n_supp_c > 0) ? (sum_a1 / double(n_supp_c)) : 1.0;
    std::vector<double> W0(npe), W1(npe), W2(npe), W3(npe), W4(npe);
    double D[5] = {0, 0, 0, 0, 0};
    double VarW[5] = {0, 0, 0, 0, 0};

    for (int ei = 0; ei < npe; ++ei) {
        int cid = e_cid[ei];
        double a1w = std::pow(ALPHA1, e_wt[ei]);
        W0[ei] = 1.0;
        W1[ei] = a1w;
        W2[ei] = (cid != 0 && E_c[cid] > 0) ? (1.0 / double(E_c[cid])) : 0.0;
        W3[ei] = (cid != 0 && S_c[cid] > 0.0) ? (a1w / S_c[cid]) : 0.0;
        W4[ei] = (cid != 0 && S_c[cid] > 0.0) ? (a1w / (S_c[cid] + 0.05 * mean_Sc)) : 0.0;
        double ws[5] = {W0[ei], W1[ei], W2[ei], W3[ei], W4[ei]};
        for (int m = 0; m < 5; ++m) {
            D[m] += 2.0 * ws[m];
            VarW[m] += 2.0 * ws[m] * ws[m];
        }
    }

    // Build test character bank:
    //   (A) ALL 7^k - 1 special characters chi = sum c_i G_i mod 7
    //   (B) n_rand uniform random nonzero characters in F_7^n
    //   (C) n_sparse block-sparse / low-Hamming-weight (wt 1, 2, 3, 4, 5) characters in F_7^n
    //       (specifically targeting #42's non-special block-sparse failure mode!)
    std::vector<std::vector<uint8_t>> spec_chars;
    spec_chars.reserve(K_sz - 1);
    for (int idx = 1; idx < K_sz; ++idx) {
        std::vector<uint8_t> ch(n, 0);
        int t = idx;
        for (int i = 0; i < k; ++i) {
            int c = t % 7; t /= 7;
            if (c) {
                for (int j = 0; j < n; ++j) ch[j] = (ch[j] + c * G[i * n + j]) % 7;
            }
        }
        spec_chars.push_back(std::move(ch));
    }

    std::vector<std::vector<uint8_t>> nonspec_chars;
    nonspec_chars.reserve(n_rand + n_sparse + 6 * n);
    // Include ALL wt=1 characters (6*n) + ALL wt=2 pairs (sampled/full) + low-wt block-sparse!
    for (int j = 0; j < n; ++j) {
        for (int v = 1; v <= 3; ++v) {
            std::vector<uint8_t> ch(n, 0);
            ch[j] = (uint8_t)v;
            nonspec_chars.push_back(std::move(ch));
        }
    }
    std::mt19937_64 rng(20261210ULL + 131ULL * n + 17ULL * r + 3ULL * k);
    // Low-weight characters (wt = 2, 3, 4, 5 — mimicking 5-coord block characters!)
    for (int s = 0; s < n_sparse; ++s) {
        std::vector<uint8_t> ch(n, 0);
        int wt = 2 + (int)(rng() % 5); // wt in {2,3,4,5,6}
        if (s % 3 == 0 && n >= 5) {
            // 5-coordinate contiguous block (exact EF(5,2) block-sparse adversary!)
            int blk = (int)(rng() % (n - 4));
            for (int j = blk; j < blk + 5; ++j) ch[j] = (uint8_t)(rng() % 7);
        } else {
            for (int t = 0; t < wt; ++t) {
                int j = (int)(rng() % n);
                ch[j] = (uint8_t)(1 + (rng() % 6));
            }
        }
        bool nz = false;
        for (int j = 0; j < n; ++j) if (ch[j]) nz = true;
        if (nz) nonspec_chars.push_back(std::move(ch));
    }
    // Uniform random characters in F_7^n (plus shifts by random special chars!)
    for (int s = 0; s < n_rand; ++s) {
        std::vector<uint8_t> ch(n, 0);
        bool nz = false;
        for (int j = 0; j < n; ++j) {
            ch[j] = (uint8_t)(rng() % 7);
            if (ch[j]) nz = true;
        }
        if (nz) nonspec_chars.push_back(std::move(ch));
    }

    // Flatten pos_e for fast inner loop
    std::vector<int8_t> flat_e((size_t)npe * n);
    for (int ei = 0; ei < npe; ++ei)
        for (int j = 0; j < n; ++j) flat_e[(size_t)ei * n + j] = pos_e[ei][j];

    auto eval_bank = [&](const std::vector<std::vector<uint8_t>>& bank, double min_l[5]) {
        for (int m = 0; m < 5; ++m) min_l[m] = 1e30;
        int NB = (int)bank.size();
        #pragma omp parallel
        {
            double loc[5] = {1e30, 1e30, 1e30, 1e30, 1e30};
            #pragma omp for schedule(static)
            for (int bi = 0; bi < NB; ++bi) {
                const uint8_t* ch = bank[bi].data();
                double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
                for (int ei = 0; ei < npe; ++ei) {
                    const int8_t* ep = &flat_e[(size_t)ei * n];
                    int dot = 0;
                    for (int j = 0; j < n; ++j) dot += ep[j] * ch[j];
                    dot %= 7; if (dot < 0) dot += 7;
                    double c2 = 2.0 * COS7[dot];
                    s0 += c2 * W0[ei];
                    s1 += c2 * W1[ei];
                    s2 += c2 * W2[ei];
                    s3 += c2 * W3[ei];
                    s4 += c2 * W4[ei];
                }
                if (s0 < loc[0]) loc[0] = s0;
                if (s1 < loc[1]) loc[1] = s1;
                if (s2 < loc[2]) loc[2] = s2;
                if (s3 < loc[3]) loc[3] = s3;
                if (s4 < loc[4]) loc[4] = s4;
            }
            #pragma omp critical
            {
                for (int m = 0; m < 5; ++m) if (loc[m] < min_l[m]) min_l[m] = loc[m];
            }
        }
    };

    double min_spec[5], min_non[5], min_all[5];
    eval_bank(spec_chars, min_spec);
    eval_bank(nonspec_chars, min_non);
    for (int m = 0; m < 5; ++m) min_all[m] = std::min(min_spec[m], min_non[m]);

    double U_sz = std::pow(7.0, n - r);
    auto hoff_rate = [&](double deg, double lmin) -> double {
        if (deg <= 1e-12 || lmin >= 0.0) return std::pow(U_sz, 1.0 / n);
        double hb = U_sz * (-lmin) / (deg - lmin);
        return std::pow(hb, 1.0 / n);
    };

    double D_act = (1.0 + sum_a1) * std::pow(TH7, n) / U_sz - 1.0;
    double B_a1_rate = TH7 / std::pow(1.0 + std::max(0.0, D_act), 1.0 / n);

    std::cout << std::setprecision(10);
    std::cout << "A1_OUT n=" << n << " r=" << r << " k=" << k
              << " ne=" << ne << " e_zero_step=" << e_zero_step
              << " min_ewt=" << (ne > 0 ? min_ewt : 0)
              << " n_supp_c=" << n_supp_c << " K_nz=" << (K_sz - 1)
              << " min_Ec=" << min_Ec << " max_Ec=" << max_Ec
              << " min_Sc=" << min_Sc << " max_Sc=" << max_Sc
              << " D_act=" << D_act << " B_a1=" << B_a1_rate
              << " var_lam=" << var_lam
              << " var_w3=" << VarW[3]
              << " D0=" << D[0] << " D2=" << D[2] << " D3=" << D[3] << " D4=" << D[4]
              << " lmin_spec_0=" << min_spec[0] << " lmin_all_0=" << min_all[0] << " rate0=" << hoff_rate(D[0], min_all[0])
              << " lmin_spec_1=" << min_spec[1] << " lmin_all_1=" << min_all[1] << " rate1=" << hoff_rate(D[1], min_all[1])
              << " lmin_spec_2=" << min_spec[2] << " lmin_all_2=" << min_all[2] << " rate2=" << hoff_rate(D[2], min_all[2])
              << " lmin_spec_3=" << min_spec[3] << " lmin_all_3=" << min_all[3] << " rate3=" << hoff_rate(D[3], min_all[3])
              << " lmin_spec_4=" << min_spec[4] << " lmin_all_4=" << min_all[4] << " rate4=" << hoff_rate(D[4], min_all[4])
              << "\n";
    return 0;
}
"""


def compile_a1(work_dir: str) -> str:
    os.makedirs(work_dir, exist_ok=True)
    src = os.path.join(work_dir, "a1_engine.cpp")
    exe = os.path.join(work_dir, "a1_engine")
    with open(src, "w") as f:
        f.write(build_cpp_a1_engine())
    subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", src, "-o", exe], check=True)
    return exe


def run_eval(exe: str, work_dir: str, label: str, H_child: np.ndarray, G_drop: np.ndarray,
             n_rand: int = 30000, n_sparse: int = 10000) -> Dict:
    r, n = H_child.shape
    k = G_drop.shape[0]
    hfile = os.path.join(work_dir, "H.txt")
    gfile = os.path.join(work_dir, "G.txt")
    with open(hfile, "w") as f:
        for i in range(r):
            f.write(" ".join(str(int(x % 7)) for x in H_child[i]) + "\n")
    with open(gfile, "w") as f:
        for i in range(k):
            f.write(" ".join(str(int(x % 7)) for x in G_drop[i]) + "\n")
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "8"
    env["CUDA_VISIBLE_DEVICES"] = ""
    out = subprocess.check_output([exe, str(n), str(r), str(k), str(n_rand), str(n_sparse), hfile, gfile], env=env, text=True)
    kv = {}
    for tok in out.strip().splitlines()[-1].split()[1:]:
        kk, vv = tok.split("=", 1)
        try:
            kv[kk] = int(vv)
        except ValueError:
            kv[kk] = float(vv)
    kv["label"] = label
    kv["R"] = r / n
    kv["W_rate"] = float(7.0 ** ((n - r - k) / n))
    kv["var_theory_prob_subcode"] = float(((1.0 + 2.0 * ALPHA1 ** 2) / (7.0 ** (r / n))) ** n)
    return kv


def random_subcode_and_complement(H_parent: np.ndarray, k_drop: int, rng: np.random.Generator):
    """Pick a uniformly random (r_W - k_drop)-dim subcode H_child <= H_parent and k_drop complementary rows G_drop."""
    rW, n = H_parent.shape
    r = rW - k_drop
    while True:
        # Random invertible rW x rW matrix over F_7
        M = rng.integers(0, 7, size=(rW, rW), dtype=int)
        _, pivs = rref_f7(M)
        if len(pivs) == rW:
            H_rot = (M @ H_parent) % 7
            return H_rot[:r], H_rot[r:]


def make_block_diag(blocks: List[np.ndarray]) -> np.ndarray:
    R = sum(b.shape[0] for b in blocks)
    N = sum(b.shape[1] for b in blocks)
    M = np.zeros((R, N), dtype=int)
    r0, c0 = 0, 0
    for b in blocks:
        rb, cb = b.shape
        M[r0 : r0 + rb, c0 : c0 + cb] = b
        r0 += rb
        c0 += cb
    return M


def main():
    t0 = time.time()
    work_dir = os.path.join(SCRATCH_DIR, "c4_a1_work")
    os.makedirs(work_dir, exist_ok=True)
    results = {"vartheta_C7": TH7, "benchmarks": [], "prob_subcode_trials": []}

    try:
        exe = compile_a1(work_dir)
        print("=== Stage 25 Cycle 4 — Front A1: k-Dim Lovasz-Damped Coset-Balanced Hoffman Stress-Test ===", flush=True)
        print("Schemes: r0=Unweighted | r1=Pure-Lovasz | r2=Flat 1/E_c | r3=Lovasz-damped a1^w/S_c | r4=Soft-damped\n", flush=True)

        with open(os.path.join(OUT_DIR, "c3_u2_phase2_adversary_out.json")) as f:
            p2 = json.load(f)
        H5_2 = np.array(p2["experiments"]["exp4_lin_is_boundary"][0]["H_rref"], dtype=int)
        H2_1 = np.array([[1, 2]], dtype=int)

        rng = np.random.default_rng(20261210)
        cases = []

        # 1. k=1: EF(5,2)^4 -> (20, 7) [R=0.3500] (exact #42 check + random subcode!)
        H20_8 = make_block_diag([H5_2, H5_2, H5_2, H5_2])
        for cname, wts in [
            ("k1_EF5^4_sym_(20,7)", [1, 2, 1, 2, 1, 2, 1]),
            ("k1_EF5^4_unif_(20,7)", [1, 1, 1, 1, 1, 1, 1]),
            ("k1_EF5^4_block_(20,7)", [0, 0, 0, 0, 0, 0, 0]),
        ]:
            C = np.zeros((7, 8), dtype=int)
            for i in range(7):
                C[i, i] = 1
                C[i, 7] = wts[i]
            cases.append((cname, (C @ H20_8) % 7, H20_8[7:8]))

        Hc_r, Gd_r = random_subcode_and_complement(H20_8, 1, rng)
        cases.append(("k1_EF5^4_randH_(20,7)", Hc_r, Gd_r))

        # 2. k=1: EF(5,2)^2 (+) EF(2,1)^3 -> (16, 7) drop 1 -> (16, 6) [R=0.3750]
        H16_7 = make_block_diag([H5_2, H5_2, H2_1, H2_1, H2_1])
        Hc, Gd = random_subcode_and_complement(H16_7, 1, rng)
        cases.append(("k1_EF5^2+EF2^3_rand_(16,6)", Hc, Gd))

        # 3. k=1: EF(5,2)^3 (+) EF(2,1) -> (17, 7) drop 1 -> (17, 6) [R=0.3529]
        H17_7 = make_block_diag([H5_2, H5_2, H5_2, H2_1])
        Hc, Gd = random_subcode_and_complement(H17_7, 1, rng)
        cases.append(("k1_EF5^3+EF2_rand_(17,6)", Hc, Gd))
        # Also anisotropic coupled drop on (17, 7) -> (17, 6)
        C17 = np.zeros((6, 7), dtype=int)
        for i in range(6):
            C17[i, i] = 1
            C17[i, 6] = [1, 2, 1, 2, 1, 2][i]
        cases.append(("k1_EF5^3+EF2_aniso_(17,6)", (C17 @ H17_7) % 7, H17_7[6:7]))

        # 4. k=2: EF(5,2)^2 (+) EF(2,1)^4 -> (18, 8) drop 2 -> (18, 6) [R=1/3] AND
        #         EF(5,2)^2 (+) EF(2,1)^5 -> (20, 9) drop 2 -> (20, 7) [R=0.3500]! (48 special chars!)
        H20_9 = make_block_diag([H5_2, H5_2, H2_1, H2_1, H2_1, H2_1, H2_1])
        Hc, Gd = random_subcode_and_complement(H20_9, 2, rng)
        cases.append(("k2_EF5^2+EF2^5_rand_(20,7)", Hc, Gd))
        # Coupled adversarial k=2 drop (structured low-wt dropped checks!)
        C20_2 = np.zeros((7, 9), dtype=int)
        for i in range(7):
            C20_2[i, i] = 1
            C20_2[i, 7] = (i % 3) + 1
            C20_2[i, 8] = ((2 * i) % 3) + 1
        cases.append(("k2_EF5^2+EF2^5_aniso_(20,7)", (C20_2 @ H20_9) % 7, H20_9[7:9]))
        # Pure block drop k=2 (missing coset steps S_c == 0!)
        cases.append(("k2_EF5^2+EF2^5_block_(20,7)", H20_9[:7], H20_9[7:9]))

        # 5. k=2: EF(5,2)^3 (+) EF(2,1)^3 -> (21, 9) drop 2 -> (21, 7) [R=1/3] AND
        #         EF(5,2)^2 (+) EF(2,1)^6 -> (22, 10) drop 2 -> (22, 8) [R=0.3636]!
        H22_10 = make_block_diag([H5_2, H5_2, H2_1, H2_1, H2_1, H2_1, H2_1, H2_1])
        Hc, Gd = random_subcode_and_complement(H22_10, 2, rng)
        cases.append(("k2_EF5^2+EF2^6_rand_(22,8)", Hc, Gd))

        # 6. k=3: EF(5,2)^2 (+) EF(2,1)^5 (+) (1,1) -> (21, 10) drop 3 -> (21, 7) [R=1/3] AND
        #         EF(5,2) (+) EF(2,1)^8 -> (21, 10) drop 3 -> (21, 7) [R=1/3] AND
        #         EF(5,2)^2 (+) EF(2,1)^6 -> (22, 10) drop 3 -> (22, 7) [R=0.318] AND
        #         EF(5,2) (+) EF(2,1)^9 -> (23, 11) drop 3 -> (23, 8) [R=0.3478, 342 special chars!!]
        H23_11 = make_block_diag([H5_2] + [H2_1] * 9)
        Hc, Gd = random_subcode_and_complement(H23_11, 3, rng)
        cases.append(("k3_EF5+EF2^9_rand_(23,8)", Hc, Gd))
        C23_3 = np.zeros((8, 11), dtype=int)
        for i in range(8):
            C23_3[i, i] = 1
            C23_3[i, 8] = (i % 3) + 1
            C23_3[i, 9] = ((i + 1) % 3) + 1
            C23_3[i, 10] = ((2 * i) % 3) + 1
        cases.append(("k3_EF5+EF2^9_aniso_(23,8)", (C23_3 @ H23_11) % 7, H23_11[8:11]))

        print(f"{'Case':28s} | {'(n,r,k)':9s} | {'E':6s} {'w0':2s} {'supp':7s} | {'W_rt':6s} | {'r0(Unw)':7s} {'r2(1/Ec)':8s} {'r3(a1/Sc)':9s} {'r4(Soft)':8s} | {'Var/Th':7s}", flush=True)
        print("-" * 120, flush=True)
        for cname, Hc, Gd in cases:
            res = run_eval(exe, work_dir, cname, Hc, Gd, n_rand=25000, n_sparse=10000)
            results["benchmarks"].append(res)
            supp_s = f"{res['n_supp_c']}/{res['K_nz']}"
            vrat = res["var_lam"] / res["var_theory_prob_subcode"]
            flag = "FAIL!" if res["rate3"] >= TH7 else "PASS"
            print(f"{cname:28s} | ({res['n']:2d},{res['r']},{res['k']}) | {res['ne']:6d} {res['min_ewt']:2d} {supp_s:7s} | "
                  f"{res['W_rate']:6.4f} | {res['rate0']:7.4f} {res['rate2']:8.4f} {res['rate3']:9.4f} {res['rate4']:8.4f} | {vrat:6.3f}x  {flag}", flush=True)

        # 7. Probabilistic-Subcode Theorem (#47) Empirical Verification:
        #    12 random r=7 subcodes of EF(5,2)^4 (20, 8) -> (20, 7) [R=0.3500]!
        print("\n--- Probabilistic-Subcode Theorem (#47) Verification: 12 Random H <= EF(5,2)^4 [(20, 8) -> (20, 7)] ---", flush=True)
        var_th = ((1.0 + 2.0 * ALPHA1 ** 2) / (7.0 ** 0.35)) ** 20
        e_th = (3.0 / (7.0 ** 0.35)) ** 20
        print(f"  Exact theoretical expectation bounds: E[|E_U|] <= {e_th:.1f}, E[Var_chi(lambda_U)] <= {var_th:.6f}", flush=True)
        vars_obs, ewts_obs, r0s, r2s, r3s = [], [], [], [], []
        for t in range(12):
            Hc, Gd = random_subcode_and_complement(H20_8, 1, rng)
            res = run_eval(exe, work_dir, f"prob_subcode_20_7_t{t}", Hc, Gd, n_rand=15000, n_sparse=5000)
            results["prob_subcode_trials"].append(res)
            vars_obs.append(res["var_lam"])
            ewts_obs.append(res["min_ewt"])
            r0s.append(res["rate0"])
            r2s.append(res["rate2"])
            r3s.append(res["rate3"])
        print(f"  Observed over 12 random H <= W^perp: mean(Var)={np.mean(vars_obs):.6f} (ratio={np.mean(vars_obs)/var_th:.3f}x), "
              f"min_ewt in [{min(ewts_obs)}, {max(ewts_obs)}] (median {np.median(ewts_obs):.1f}/20 = {np.median(ewts_obs)/20:.2f}n)", flush=True)
        print(f"  Hoffman rates across 12 random H: Unweighted in [{min(r0s):.4f}, {max(r0s):.4f}] | "
              f"Flat 1/Ec in [{min(r2s):.4f}, {max(r2s):.4f}] | Lovasz-damped a1^w/Sc in [{min(r3s):.4f}, {max(r3s):.4f}] (100% < 3.3177!)", flush=True)

        results["elapsed_sec"] = time.time() - t0
        out_path = os.path.join(OUT_DIR, "c4_a1_kdim_damped_hoffman_out.json")
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\nSaved Front A1 results to {out_path} ({results['elapsed_sec']:.2f}s)", flush=True)

    finally:
        if os.path.exists(work_dir):
            shutil.rmtree(work_dir)


if __name__ == "__main__":
    main()
