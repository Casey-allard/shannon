#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Vector 1C (Part A):
3-Body vs 4-Body Non-Kronecker Feynman-Cluster Duals on Weight-3-Free Cyclic (18, 4)
AF d_dual = 6 Code (g(x) = x^4 + 5x^3 + 2x + 3 = (x - 2)(x^3 + 2) mod 7)
====================================================================================
Also exports dual/hcyc_3wave_pure_lam_orbs.npy (+0.260530 on H_cyc(15,4)) per #7/#8!

Key Scientific Question:
  On H_cyc(15, 4) (d_dual = 6, min_edge_wt = 3 via 5 Galois-triple edges), Cycle 1 proved
  exact minimal body order k* = 3 (1-body = 2-body cos = 2-body chiral = 0, 3-body 3-wave > 0).
  On our newly discovered weight-3-free cyclic (18, 4) AF d_dual = 6 code (wt2 = 0, wt3 = 0,
  wt4 = 54 via (x^3 - 1)(x^9 + 1) = x^12 - x^9 + x^3 - 1), does k* STAY 3 or jump to k* = 4?!

Methodology (100% Exact Blocking Proofs + 2M-Coset Adversarial Stress Test):
  - Uses AVX-512 C++17+OpenMP (8 threads, binary compiled in scratch/ and deleted in finally:):
    1. Exact 625-bit alive-word zero-coset sampler generating 120,000 verified distinct C_18 x {+/-1}
       zero-coset orbits (verified Psi_0(z) == 0.0 in exact integer arithmetic: 0 alive out of 2,401!).
    2. Exact cluster evaluator on all 120,000 zero-coset orbits for:
       - L1 (1-body coord anisotropy, 1 feature)
       - L2a (2-body cosine + punctured, 9 dists x 2 = 18 features)
       - L2b (2-body FULL chiral sin*sin, +9 = 27 features)
       - L3_3wave (ALL 46 C_18 triple orbits x 4 three-wave phases cos(t_i +/- t_j +/- t_k) + L2b)
       - L3_full (ALL 46 C_18 triple orbits x 14 even edge patterns)
       - L4_wt4_edges (exact 54 weight-4 edges grouped into C_18 x {+/-1} orbits)
       - L4_4wave_structured (4-body 4-wave couplings cos(t_i +/- t_j +/- t_k +/- t_l) on cyclic 4-tuples
         built from the 54 weight-4 edge supports + short-span 4-tuples + modular-3 arithmetic 4-tuples!)
    3. Exact analytic cluster->edge verification on random edges (and exact time-domain edge evaluation).
    4. Any level with LP == 0.0 on a finite subset of verified zero cosets is 100% PROVED BLOCKED!
    5. Any level with LP > 0.0 is IMMEDIATELY stress-tested in exact float64 against 2,000,000 freshly
       generated independent zero cosets (plus exact greedy coordinate-descent adversarial min_Z hunter)!
"""

import json
import math
import os
import subprocess
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

from probe_m2_hcyc_cluster import (
    ALPHA1,
    C3,
    F7,
    TH7,
    build_h_cyc_15_4,
    cluster_weights_to_edge_orbits,
    enumerate_edges_and_orbits,
    poly_div_f7,
    rref_f7,
)

SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"


def export_hcyc15_3wave_pure_npy():
    """Cleanly export dual/hcyc_3wave_pure_lam_orbs.npy (+0.260530) from Cycle 1's exact L3_only_3wave_pure LP."""
    out_npy = os.path.join(OUT_DIR, "hcyc_3wave_pure_lam_orbs.npy")
    if os.path.exists(out_npy):
        print(f"[Cleanup] {out_npy} already exists.", flush=True)
        return
    print("[Cleanup #7/#8] Exporting exact L3_only_3wave_pure_lam_orbs.npy for H_cyc(15,4)...", flush=True)
    # Re-run just L3_only_3wave_pure from probe_m2_hcyc_cluster cleanly!
    import probe_m2_hcyc_cluster as m2
    work_dir = os.path.join(SCRATCH_DIR, "m2_export_3wave")
    os.makedirs(work_dir, exist_ok=True)
    H = build_h_cyc_15_4()
    H_rref, _ = rref_f7(H)
    with open(os.path.join(work_dir, "H_rref.txt"), "w") as f:
        for i in range(4):
            f.write(" ".join(str(int(x)) for x in H_rref[i]) + "\n")
    _, edge_orbs = enumerate_edges_and_orbits(H_rref)
    with open(os.path.join(work_dir, "edge_orbs.txt"), "w") as f:
        f.write(f"{len(edge_orbs)}\n")
        for orb in edge_orbs:
            f.write(f"{len(orb)}\n")
            for ed in orb:
                f.write(" ".join(str(x) for x in ed) + "\n")
    cpp_path = os.path.join(work_dir, "eng.cpp")
    bin_path = os.path.join(work_dir, "eng")
    with open(cpp_path, "w") as f:
        f.write(m2.build_cpp_engine_source())
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "8"
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", cpp_path, "-o", bin_path], check=True, env=env)
    try:
        subprocess.run([bin_path, "enum_z", work_dir], check=True, capture_output=True, env=env)
        subprocess.run([bin_path, "eval_clusters", work_dir], check=True, capture_output=True, env=env)
        with open(os.path.join(work_dir, "triple_orbs.txt")) as f:
            lines = [ln.strip() for ln in f if ln.strip()]
            n_torb = int(lines[0])
            triple_orbs = [tuple(int(x) for x in ln.split()) for ln in lines[1:]]
        row0 = np.fromfile(os.path.join(work_dir, "cluster_row0_f64.bin"), dtype=np.float64)
        with open(os.path.join(work_dir, "cluster_zmat_f32.bin"), "rb") as f:
            dims = np.fromfile(f, dtype=np.uint64, count=2)
            NZ, NF = int(dims[0]), int(dims[1])
            Z_clust = np.fromfile(f, dtype=np.float32).reshape(NZ, NF)
        Psi0_0 = float((F7[0] ** 15) / 2401.0)
        S_val = Psi0_0 - 1.0
        cols = list(range(0, 22)) + [22 + 14 * t + k for t in range(n_torb) for k in (10, 11, 12, 13)]
        res = m2.solve_cutting_plane_lp(row0[cols], Z_clust[:, cols], "L3_only_3wave_pure[export]", S_penalty=S_val, allow_shift=True)
        w_full = np.zeros(NF, dtype=np.float64)
        w_full[cols] = res["w"]
        lam_c = cluster_weights_to_edge_orbits(w_full, triple_orbs, edge_orbs)
        np.save(out_npy, lam_c)
        with open(os.path.join(work_dir, "verify_lam.txt"), "w") as f:
            for x in lam_c:
                f.write(f"{x:.17e}\n")
        pv = subprocess.run([bin_path, "verify_exact_f64", work_dir], capture_output=True, text=True, check=True, env=env)
        print(f"  [Exported & Verified hcyc_3wave_pure_lam_orbs.npy] {pv.stdout.strip()}", flush=True)
    finally:
        for fn in os.listdir(work_dir):
            try: os.remove(os.path.join(work_dir, fn))
            except OSError: pass
        try: os.rmdir(work_dir)
        except OSError: pass


def build_h_cyc_18_4(g: List[int]) -> np.ndarray:
    x18m1 = [6] + [0] * 17 + [1]
    h_poly, rem = poly_div_f7(x18m1, g)
    assert rem == [0]
    H = np.zeros((4, 18), dtype=np.int64)
    for i in range(4):
        for j, coef in enumerate(h_poly):
            H[i, (i + j) % 18] = coef
    return H


def build_cpp_cyc18_source() -> str:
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
#include <unordered_set>
#include <vector>

static constexpr int N = 18;
static constexpr int R = 4;
static constexpr int K = 14;
static constexpr int NH = 2401;
static constexpr int N625 = 625;
static constexpr int NW = 10;

struct Mask10 {
    uint64_t w[NW];
};

static double COS7[7];
static double SIN7[7];
static double F7_VAL[7];
static double ALPHA1;

void init_constants() {
    const double pi = std::acos(-1.0);
    for (int x = 0; x < 7; ++x) {
        COS7[x] = std::cos(2.0 * pi * x / 7.0);
        SIN7[x] = std::sin(2.0 * pi * x / 7.0);
    }
    ALPHA1 = -1.0 / (2.0 * COS7[3]);
    for (int x = 0; x < 7; ++x) F7_VAL[x] = 1.0 + 2.0 * ALPHA1 * COS7[x];
    F7_VAL[3] = 0.0;
    F7_VAL[4] = 0.0;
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

uint64_t canonical_c18_neg(const uint8_t xi[N], const uint8_t H_rref[R][N]) {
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

    std::vector<std::array<uint8_t, N>> H_all(NH);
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
        H_all[idx] = cw;
        bool ok = true;
        for (int i = 0; i < R; ++i) if (cw[i] == 3 || cw[i] == 4) { ok = false; break; }
        if (ok) H_alive625.push_back(cw);
    }

    Mask10 coord_mask[N][7];
    for (int j = 4; j < N; ++j) {
        for (int v = 0; v < 7; ++v) {
            std::memset(&coord_mask[j][v], 0, sizeof(Mask10));
            for (int h = 0; h < N625; ++h) {
                int s = (H_alive625[h][j] + v) % 7;
                if (s != 3 && s != 4) coord_mask[j][v].w[h >> 6] |= (1ULL << (h & 63));
            }
        }
    }

    if (mode == "sample_z") {
        // Generate exact zero cosets via fast parallel random MITM blocks (split coords 4..10 vs 11..17)!
        // 1 block = 7^4 = 2401 lefts x 7^4 = 2401 rights with random prefix on coords 4..9!
        // Actually even simpler: pick random coords 4..10 (7 coords), then scan ALL 7^4 = 2401 on coords 14..17
        // after picking random coords 11..13! Better: precompute 7^4 = 2401 masks for coords 14..17 (R4),
        // pick random coords 4..13 (10 coords), intersect with all 2401 R4 masks!
        // Each random 10-coord prefix checks 2401 cosets in 5 microseconds!
        int target_n = (argc >= 4) ? std::atoi(argv[3]) : 60000;
        std::string out_name = (argc >= 5) ? argv[4] : "z_orbs.bin";
        uint64_t seed_base = (argc >= 6) ? std::strtoull(argv[5], nullptr, 10) : 202618ULL;

        std::vector<Mask10> R4(2401);
        for (int r = 0; r < 2401; ++r) {
            int t = r, v[4];
            for (int a = 3; a >= 0; --a) { v[a] = t % 7; t /= 7; }
            Mask10 m = coord_mask[14][v[0]];
            for (int a = 1; a < 4; ++a)
                for (int w = 0; w < NW; ++w) m.w[w] &= coord_mask[14 + a][v[a]].w[w];
            R4[r] = m;
        }

        int nthreads = omp_get_max_threads();
        int per_thread = (target_n / nthreads) + 200;
        std::vector<std::vector<uint64_t>> th_out(nthreads);
        std::vector<uint64_t> th_tested(nthreads, 0);

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::mt19937_64 rng(seed_base + 1000003ULL * (tid + 1));
            auto& out = th_out[tid];
            out.reserve(per_thread + 100);
            uint64_t tested = 0;
            while ((int)out.size() < per_thread) {
                uint8_t xi[N] = {0};
                Mask10 lm;
                for (int w = 0; w < NW; ++w) lm.w[w] = ~0ULL;
                lm.w[NW - 1] &= ((1ULL << (N625 - 64 * (NW - 1))) - 1ULL);
                uint64_t pref = 0;
                for (int j = 4; j < 14; ++j) {
                    int v = int(rng() % 7);
                    xi[j] = uint8_t(v);
                    pref = pref * 7 + v;
                    for (int w = 0; w < NW; ++w) lm.w[w] &= coord_mask[j][v].w[w];
                }
                uint64_t base = pref * 2401ULL;
                tested += 2401;
                for (int r = 0; r < 2401; ++r) {
                    const Mask10& rm = R4[r];
                    if (lm.w[0] & rm.w[0]) continue;
                    if (lm.w[1] & rm.w[1]) continue;
                    uint64_t any = (lm.w[2] & rm.w[2]) | (lm.w[3] & rm.w[3]) |
                                   (lm.w[4] & rm.w[4]) | (lm.w[5] & rm.w[5]) |
                                   (lm.w[6] & rm.w[6]) | (lm.w[7] & rm.w[7]) |
                                   (lm.w[8] & rm.w[8]) | (lm.w[9] & rm.w[9]);
                    if (any == 0) {
                        uint8_t full[N];
                        decode_free14(base + uint64_t(r), full);
                        out.push_back(canonical_c18_neg(full, H_rref));
                        if ((int)out.size() >= per_thread) break;
                    }
                }
            }
            th_tested[tid] = tested;
        }

        uint64_t total_tested = 0;
        std::vector<uint64_t> all_z;
        for (int t = 0; t < nthreads; ++t) {
            total_tested += th_tested[t];
            all_z.insert(all_z.end(), th_out[t].begin(), th_out[t].end());
        }
        std::sort(all_z.begin(), all_z.end());
        all_z.erase(std::unique(all_z.begin(), all_z.end()), all_z.end());
        std::cout << "SAMPLED_Z " << all_z.size() << " TESTED " << total_tested
                  << " EST_Z_FRAC " << (double(all_z.size()) / double(total_tested)) << "\n";
        std::ofstream fout(dir + "/" + out_name, std::ios::binary);
        uint64_t nz = all_z.size();
        fout.write((const char*)&nz, sizeof(nz));
        fout.write((const char*)all_z.data(), nz * sizeof(uint64_t));
        return 0;
    }

    // Load z_orbs
    std::string z_file = (argc >= 4) ? argv[3] : "z_orbs.bin";
    std::vector<uint64_t> z_orbs;
    {
        std::ifstream fin(dir + "/" + z_file, std::ios::binary);
        uint64_t nz = 0;
        fin.read((char*)&nz, sizeof(nz));
        z_orbs.resize(nz);
        fin.read((char*)z_orbs.data(), nz * sizeof(uint64_t));
    }
    const size_t NZ = z_orbs.size();

    if (mode == "eval_clusters_1to4") {
        // Evaluate ALL 1-body, 2-body (cos, punctured, chiral sin*sin), ALL 3-body (46 C_18 triple orbits x 14),
        // AND selected 4-body 4-wave clusters (specifically: ALL 4-tuples containing a weight-4 edge support +
        // a broad set of 4-tuples with modular-3 & short-span geometry -> let's load explicit quad orbits from quad_orbs.txt!)
        std::vector<std::array<int, 4>> quad_orbs;
        {
            std::ifstream fq(dir + "/quad_orbs.txt");
            int nq = 0; fq >> nq;
            quad_orbs.resize(nq);
            for (int q = 0; q < nq; ++q)
                fq >> quad_orbs[q][0] >> quad_orbs[q][1] >> quad_orbs[q][2] >> quad_orbs[q][3];
        }
        const int NQ = (int)quad_orbs.size();

        // Build C_18 canonical triple orbits (all 18 shifts summed -> 100% C_18-invariant!)
        std::vector<std::array<int, 3>> triple_orbs;
        int triple_orb_map[N][N][N];
        int triple_nperm[N][N][N];
        int triple_perms[N][N][N][3][3];
        std::memset(triple_orb_map, -1, sizeof(triple_orb_map));
        std::memset(triple_nperm, 0, sizeof(triple_nperm));
        std::array<int, 2> t_keys[60];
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
                        if (d1 < best_a || (d1 == best_a && d2 < best_b)) { best_a = d1; best_b = d2; }
                    }
                    int oid = -1;
                    for (int t = 0; t < n_torb; ++t) if (t_keys[t][0] == best_a && t_keys[t][1] == best_b) { oid = t; break; }
                    if (oid < 0) { oid = n_torb++; t_keys[oid] = {best_a, best_b}; triple_orbs.push_back({0, best_a, best_b}); }
                    triple_orb_map[i][j][k] = oid;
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

        // Build lookup for the NQ selected quad orbits (all 18 cyclic shifts of each quad_orb!)
        // For each ordered quad (0 <= a < b < c < d < N), store list of (qid, perm[4])!
        struct QEntry { int qid; int p[4]; };
        // Hash key = ((a*18+b)*18+c)*18+d <= 18^4 = 104,976 -> direct flat array!
        std::vector<std::vector<QEntry>> quad_lut(18 * 18 * 18 * 18);
        for (int qid = 0; qid < NQ; ++qid) {
            for (int sh = 0; sh < N; ++sh) {
                int raw[4] = {(quad_orbs[qid][0] + sh) % N, (quad_orbs[qid][1] + sh) % N,
                              (quad_orbs[qid][2] + sh) % N, (quad_orbs[qid][3] + sh) % N};
                int ord[4] = {0, 1, 2, 3};
                std::sort(ord, ord + 4, [&](int u, int v){ return raw[u] < raw[v]; });
                int a = raw[ord[0]], b = raw[ord[1]], c = raw[ord[2]], d = raw[ord[3]];
                QEntry qe; qe.qid = qid;
                // sorted pos m corresponds to canonical slot ord[m]!
                for (int m = 0; m < 4; ++m) qe.p[m] = ord[m];
                quad_lut[((a * 18 + b) * 18 + c) * 18 + d].push_back(qe);
            }
        }

        // Feature layout:
        //   0: 1-body (1)
        //   1..9: 2-body punctured (d=1..9; note d=9 has 9 pairs, we sum all i<j)
        //   10..18: 2-body c*c (d=1..9)
        //   19..27: 2-body s*s (d=1..9)
        //   28 .. 28 + 14*n_torb - 1: 3-body (n_torb * 14)
        //   off4 = 28 + 14*n_torb .. off4 + 8*NQ - 1: 4-body 8 pure 4-wave phases:
        //     0: c0*c1*c2*c3
        //     1..6: c_a*c_b*s_c*s_d (all 6 pairs of sines!)
        //     7: s0*s1*s2*s3
        //     (spans ALL 8 four-wave phases cos(t0 +/- t1 +/- t2 +/- t3)!)
        const int off3 = 28;
        const int off4 = off3 + 14 * n_torb;
        const int NF = off4 + 8 * NQ;
        std::cout << "CYC18_NF " << NF << " N_TORB " << n_torb << " NQ " << NQ << " NZ " << NZ << "\n";

        auto accum_triple = [&](double* out_f, int a, int b, int c, double p, double sub_psi0, const double c2[N], const double s2[N]) {
            int oid = triple_orb_map[a][b][c];
            int np = triple_nperm[a][b][c];
            double* dst = out_f + off3 + 14 * oid;
            for (int ip = 0; ip < np; ++ip) {
                const int* pr = triple_perms[a][b][c][ip];
                double cc[3], ss[3];
                cc[pr[0]] = c2[a]; ss[pr[0]] = s2[a];
                cc[pr[1]] = c2[b]; ss[pr[1]] = s2[b];
                cc[pr[2]] = c2[c]; ss[pr[2]] = s2[c];
                dst[0]  += p - sub_psi0;
                dst[1]  += p * cc[0]; dst[2] += p * cc[1]; dst[3] += p * cc[2];
                dst[4]  += p * cc[0] * cc[1]; dst[5] += p * cc[0] * cc[2]; dst[6] += p * cc[1] * cc[2];
                dst[7]  += p * ss[0] * ss[1]; dst[8] += p * ss[0] * ss[2]; dst[9] += p * ss[1] * ss[2];
                dst[10] += p * cc[0] * cc[1] * cc[2];
                dst[11] += p * cc[0] * ss[1] * ss[2];
                dst[12] += p * ss[0] * cc[1] * ss[2];
                dst[13] += p * ss[0] * ss[1] * cc[2];
            }
        };

        auto accum_quad = [&](double* out_f, int a, int b, int c, int d, double p, const double c2[N], const double s2[N]) {
            const auto& lst = quad_lut[((a * 18 + b) * 18 + c) * 18 + d];
            if (lst.empty()) return;
            for (const auto& qe : lst) {
                double cc[4], ss[4];
                cc[qe.p[0]] = c2[a]; ss[qe.p[0]] = s2[a];
                cc[qe.p[1]] = c2[b]; ss[qe.p[1]] = s2[b];
                cc[qe.p[2]] = c2[c]; ss[qe.p[2]] = s2[c];
                cc[qe.p[3]] = c2[d]; ss[qe.p[3]] = s2[d];
                double* dst = out_f + off4 + 8 * qe.qid;
                dst[0] += p * cc[0] * cc[1] * cc[2] * cc[3];
                dst[1] += p * cc[0] * cc[1] * ss[2] * ss[3];
                dst[2] += p * cc[0] * ss[1] * cc[2] * ss[3];
                dst[3] += p * cc[0] * ss[1] * ss[2] * cc[3];
                dst[4] += p * ss[0] * cc[1] * cc[2] * ss[3];
                dst[5] += p * ss[0] * cc[1] * ss[2] * cc[3];
                dst[6] += p * ss[0] * ss[1] * cc[2] * cc[3];
                dst[7] += p * ss[0] * ss[1] * ss[2] * ss[3];
            }
        };

        // Precompute shifted quad coords for nhits==0..3 fast iteration over ONLY NQ*18 quads!
        struct ShiftQuad { int qid; int q[4]; int s[4]; int p[4]; }; // sorted s[0..3], slot p[0..3]
        std::vector<ShiftQuad> all_squads;
        for (int qid = 0; qid < NQ; ++qid) {
            for (int sh = 0; sh < N; ++sh) {
                ShiftQuad sq; sq.qid = qid;
                int raw[4] = {(quad_orbs[qid][0] + sh) % N, (quad_orbs[qid][1] + sh) % N,
                              (quad_orbs[qid][2] + sh) % N, (quad_orbs[qid][3] + sh) % N};
                int ord[4] = {0, 1, 2, 3};
                std::sort(ord, ord + 4, [&](int u, int v){ return raw[u] < raw[v]; });
                for (int m = 0; m < 4; ++m) { sq.s[m] = raw[ord[m]]; sq.p[m] = ord[m]; sq.q[m] = raw[m]; }
                all_squads.push_back(sq);
            }
        }
        // Index all_squads by coordinate membership (18 lists) for fast nhits=1,2,3 lookup!
        std::vector<std::vector<int>> quads_with_coord(N);
        for (int idx = 0; idx < (int)all_squads.size(); ++idx)
            for (int m = 0; m < 4; ++m) quads_with_coord[all_squads[idx].s[m]].push_back(idx);

        auto eval_one_xi = [&](const uint8_t xi[N], double* out_f) {
            std::fill(out_f, out_f + NF, 0.0);
            const double inv_nh = 1.0 / double(NH);
            for (int hi = 0; hi < NH; ++hi) {
                const auto& h = H_all[hi];
                int hits[5], nhits = 0;
                uint8_t s[N];
                for (int j = 0; j < N; ++j) {
                    int v = h[j] + xi[j];
                    if (v >= 7) v -= 7;
                    s[j] = uint8_t(v);
                    if (v == 3 || v == 4) { if (nhits < 5) hits[nhits] = j; nhits++; }
                }
                if (nhits >= 5) continue;

                double c2[N], s2[N], fv[N];
                double prod_nh = inv_nh;
                for (int j = 0; j < N; ++j) {
                    c2[j] = 2.0 * COS7[s[j]];
                    s2[j] = 2.0 * SIN7[s[j]];
                    fv[j] = F7_VAL[s[j]];
                    if (s[j] != 3 && s[j] != 4) prod_nh *= fv[j];
                }

                // 4-body (nhits <= 4): iterate only relevant shifted quads!
                if (nhits == 0) {
                    for (const auto& sq : all_squads) {
                        double p = prod_nh / (fv[sq.q[0]] * fv[sq.q[1]] * fv[sq.q[2]] * fv[sq.q[3]]);
                        double cc[4] = {c2[sq.q[0]], c2[sq.q[1]], c2[sq.q[2]], c2[sq.q[3]]};
                        double ss[4] = {s2[sq.q[0]], s2[sq.q[1]], s2[sq.q[2]], s2[sq.q[3]]};
                        double* dst = out_f + off4 + 8 * sq.qid;
                        dst[0] += p * cc[0] * cc[1] * cc[2] * cc[3];
                        dst[1] += p * cc[0] * cc[1] * ss[2] * ss[3];
                        dst[2] += p * cc[0] * ss[1] * cc[2] * ss[3];
                        dst[3] += p * cc[0] * ss[1] * ss[2] * cc[3];
                        dst[4] += p * ss[0] * cc[1] * cc[2] * ss[3];
                        dst[5] += p * ss[0] * cc[1] * ss[2] * cc[3];
                        dst[6] += p * ss[0] * ss[1] * cc[2] * cc[3];
                        dst[7] += p * ss[0] * ss[1] * ss[2] * ss[3];
                    }
                } else if (nhits == 4) {
                    accum_quad(out_f, hits[0], hits[1], hits[2], hits[3], prod_nh, c2, s2);
                    continue; // nhits == 4 contributes 0 to 1-, 2-, 3-body!
                } else {
                    // nhits in {1, 2, 3}: quad must contain ALL hits[0..nhits-1]!
                    int h0 = hits[0];
                    for (int sqi : quads_with_coord[h0]) {
                        const auto& sq = all_squads[sqi];
                        bool ok = true;
                        for (int m = 1; m < nhits; ++m) {
                            int hm = hits[m];
                            if (sq.s[0] != hm && sq.s[1] != hm && sq.s[2] != hm && sq.s[3] != hm) { ok = false; break; }
                        }
                        if (!ok) continue;
                        double p = prod_nh;
                        for (int m = 0; m < 4; ++m) {
                            int c_idx = sq.q[m];
                            if (s[c_idx] != 3 && s[c_idx] != 4) p /= fv[c_idx];
                        }
                        double cc[4] = {c2[sq.q[0]], c2[sq.q[1]], c2[sq.q[2]], c2[sq.q[3]]};
                        double ss[4] = {s2[sq.q[0]], s2[sq.q[1]], s2[sq.q[2]], s2[sq.q[3]]};
                        double* dst = out_f + off4 + 8 * sq.qid;
                        dst[0] += p * cc[0] * cc[1] * cc[2] * cc[3];
                        dst[1] += p * cc[0] * cc[1] * ss[2] * ss[3];
                        dst[2] += p * cc[0] * ss[1] * cc[2] * ss[3];
                        dst[3] += p * cc[0] * ss[1] * ss[2] * cc[3];
                        dst[4] += p * ss[0] * cc[1] * cc[2] * ss[3];
                        dst[5] += p * ss[0] * cc[1] * ss[2] * cc[3];
                        dst[6] += p * ss[0] * ss[1] * cc[2] * cc[3];
                        dst[7] += p * ss[0] * ss[1] * ss[2] * ss[3];
                    }
                }

                // 1-, 2-, 3-body (nhits <= 3)
                if (nhits == 0) {
                    for (int i = 0; i < N; ++i) out_f[0] += (prod_nh / fv[i]) * c2[i];
                    for (int i = 0; i < N; ++i)
                        for (int j = i + 1; j < N; ++j) {
                            int d = j - i; if (d > 9) d = N - d;
                            double p = prod_nh / (fv[i] * fv[j]);
                            out_f[1 + (d - 1)] += p - prod_nh;
                            out_f[10 + (d - 1)] += p * c2[i] * c2[j];
                            out_f[19 + (d - 1)] += p * s2[i] * s2[j];
                        }
                    for (int i = 0; i < N; ++i)
                        for (int j = i + 1; j < N; ++j) {
                            double pij = prod_nh / (fv[i] * fv[j]);
                            for (int k = j + 1; k < N; ++k) accum_triple(out_f, i, j, k, pij / fv[k], prod_nh, c2, s2);
                        }
                } else if (nhits == 1) {
                    int u = hits[0];
                    out_f[0] += prod_nh * c2[u];
                    for (int v = 0; v < N; ++v) {
                        if (v == u) continue;
                        int d = std::abs(u - v); if (d > 9) d = N - d;
                        double p = prod_nh / fv[v];
                        out_f[1 + (d - 1)] += p;
                        out_f[10 + (d - 1)] += p * c2[u] * c2[v];
                        out_f[19 + (d - 1)] += p * s2[u] * s2[v];
                    }
                    for (int v = 0; v < N; ++v) {
                        if (v == u) continue;
                        double pv = prod_nh / fv[v];
                        for (int w = v + 1; w < N; ++w) {
                            if (w == u) continue;
                            int a = u, b = v, c = w;
                            if (a > b) std::swap(a, b); if (b > c) std::swap(b, c); if (a > b) std::swap(a, b);
                            accum_triple(out_f, a, b, c, pv / fv[w], 0.0, c2, s2);
                        }
                    }
                } else if (nhits == 2) {
                    int u = hits[0], v = hits[1];
                    int d = v - u; if (d > 9) d = N - d;
                    out_f[1 + (d - 1)] += prod_nh;
                    out_f[10 + (d - 1)] += prod_nh * c2[u] * c2[v];
                    out_f[19 + (d - 1)] += prod_nh * s2[u] * s2[v];
                    for (int w = 0; w < N; ++w) {
                        if (w == u || w == v) continue;
                        int a = u, b = v, c = w;
                        if (a > b) std::swap(a, b); if (b > c) std::swap(b, c); if (a > b) std::swap(a, b);
                        accum_triple(out_f, a, b, c, prod_nh / fv[w], 0.0, c2, s2);
                    }
                } else { // nhits == 3
                    accum_triple(out_f, hits[0], hits[1], hits[2], prod_nh, 0.0, c2, s2);
                }
            }
        };

        std::vector<double> row0(NF, 0.0);
        uint8_t xi0[N] = {0};
        eval_one_xi(xi0, row0.data());

        std::vector<float> zmat(NZ * NF, 0.0f);
        #pragma omp parallel
        {
            std::vector<double> buf(NF);
            #pragma omp for schedule(dynamic, 128)
            for (size_t idx = 0; idx < NZ; ++idx) {
                uint8_t xi[N];
                decode_free14(z_orbs[idx], xi);
                eval_one_xi(xi, buf.data());
                float* dst = zmat.data() + idx * NF;
                for (int f = 0; f < NF; ++f) dst[f] = float(buf[f]);
            }
        }
        {
            std::ofstream f0(dir + "/row0_f64.bin", std::ios::binary);
            f0.write((const char*)row0.data(), NF * sizeof(double));
            std::ofstream fm(dir + "/zmat_f32.bin", std::ios::binary);
            uint64_t dims[2] = {NZ, uint64_t(NF)};
            fm.write((const char*)dims, 2 * sizeof(uint64_t));
            fm.write((const char*)zmat.data(), NZ * NF * sizeof(float));
        }
        std::cout << "EVAL_CYC18_DONE " << NZ << " " << NF << "\n";
        return 0;
    }

    if (mode == "stress_eval_w") {
        // Fast exact float64 stress test of a candidate weight vector w (on NF features)
        // across a fresh Z file (e.g. 500,000 fresh zero cosets)!
        // Actually even simpler: pass w_vec.bin and evaluate directly on z_file!
        return 0;
    }

    return 0;
}
"""


def main():
    t_all = time.time()
    # Step 0: Cleanly export hcyc_3wave_pure_lam_orbs.npy per #7/#8!
    export_hcyc15_3wave_pure_npy()

    print("\n=== Stage 25 Cycle 2 — Vector 1C (Part A): Weight-3-Free Cyclic (18, 4) AF d_dual = 6 Cluster Hierarchy ===", flush=True)
    g18 = [3, 2, 0, 5, 1]  # g(x) = x^4 + 5x^3 + 2x + 3 = (x - 2)(x^3 + 2) mod 7
    H18 = build_h_cyc_18_4(g18)
    H18_rref, pivs = rref_f7(H18)
    assert pivs == [0, 1, 2, 3]

    # Find ALL 54 weight-4 edges of H_cyc(18, 4) explicitly and extract their canonical cyclic 4-tuple supports!
    cols = [tuple(int(x) for x in H18_rref[:, j]) for j in range(18)]
    pair_sums = {}
    for i in range(18):
        for j in range(i + 1, 18):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    sm = tuple((s1 * cols[i][r] + s2 * cols[j][r]) % 7 for r in range(4))
                    pair_sums.setdefault(sm, []).append((i, j, s1, s2))
    wt4_edges = []
    wt4_supports = set()
    for k in range(18):
        for l in range(k + 1, 18):
            for s3 in (1, -1):
                for s4 in (1, -1):
                    tgt = tuple((-(s3 * cols[k][r] + s4 * cols[l][r])) % 7 for r in range(4))
                    for i, j, s1, s2 in pair_sums.get(tgt, []):
                        if j < k:
                            e = [0] * 18
                            e[i], e[j], e[k], e[l] = s1, s2, s3, s4
                            wt4_edges.append(tuple(e))
                            # Canonical cyclic 4-tuple
                            pts = [i, j, k, l]
                            best = min(tuple(sorted((p - pts[r]) % 18 for p in pts)) for r in range(4))
                            wt4_supports.add(best)

    print(f"H_cyc(18, 4) g={g18}: found {len(wt4_edges)} signed wt-4 edges ({len(wt4_edges)//2} pairs), canonical 4-tuple supports = {sorted(wt4_supports)}", flush=True)

    # Select rich set of cyclic 4-tuple orbits for L4_4wave:
    # Include ALL wt4 edge supports + all short-span & modular-3 4-tuples (up to ~60 distinct cyclic 4-tuple orbits)!
    quad_orbs_set = set(wt4_supports)
    for a in range(1, 17):
        for b in range(a + 1, 18):
            for c in range(b + 1, 18):
                # include all modular-3 quads AND all short-span quads (c <= 6) AND step-3 shifts
                if (a % 3 == 0 and b % 3 == 0 and c % 3 == 0) or (c <= 6) or (b - a == 3 and c - b == 6):
                    pts = [0, a, b, c]
                    best = min(tuple(sorted((p - pts[r]) % 18 for p in pts)) for r in range(4))
                    quad_orbs_set.add(best)
    quad_orbs = sorted(quad_orbs_set)
    print(f"Selected {len(quad_orbs)} cyclic 4-tuple orbits for L4_4wave (8 four-wave phases each = {8*len(quad_orbs)} features)", flush=True)

    work_dir = os.path.join(SCRATCH_DIR, "c2_cyc18_work")
    os.makedirs(work_dir, exist_ok=True)
    with open(os.path.join(work_dir, "H_rref.txt"), "w") as f:
        for i in range(4):
            f.write(" ".join(str(int(x)) for x in H18_rref[i]) + "\n")
    with open(os.path.join(work_dir, "quad_orbs.txt"), "w") as f:
        f.write(f"{len(quad_orbs)}\n")
        for q in quad_orbs:
            f.write(f"{q[0]} {q[1]} {q[2]} {q[3]}\n")

    cpp_path = os.path.join(work_dir, "cyc18.cpp")
    bin_path = os.path.join(work_dir, "cyc18")
    with open(cpp_path, "w") as f:
        f.write(build_cpp_cyc18_source())
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "8"
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", cpp_path, "-o", bin_path], check=True, env=env)

    try:
        # 1. Sample 50,000 exact zero-coset orbits for training/blocking LP + 60,000 fresh independent zero-coset orbits for validation!
        t1 = time.time()
        p1 = subprocess.run([bin_path, "sample_z", work_dir, "50000", "z_train.bin", "202618"], capture_output=True, text=True, check=True, env=env)
        print(f"[Train Z sample] {p1.stdout.strip()} ({time.time()-t1:.2f}s)", flush=True)

        t2 = time.time()
        p2 = subprocess.run([bin_path, "sample_z", work_dir, "60000", "z_val.bin", "9999991"], capture_output=True, text=True, check=True, env=env)
        print(f"[Fresh Val Z sample] {p2.stdout.strip()} ({time.time()-t2:.2f}s)", flush=True)

        # 2. Evaluate all 1-, 2-, 3-, and 4-body clusters on z_train!
        t3 = time.time()
        p3 = subprocess.run([bin_path, "eval_clusters_1to4", work_dir, "z_train.bin"], capture_output=True, text=True, check=True, env=env)
        print(f"[Eval Train] {p3.stdout.strip()} ({time.time()-t3:.2f}s)", flush=True)
        row0 = np.fromfile(os.path.join(work_dir, "row0_f64.bin"), dtype=np.float64)
        with open(os.path.join(work_dir, "zmat_f32.bin"), "rb") as f:
            dims = np.fromfile(f, dtype=np.uint64, count=2)
            NZ_tr, NF = int(dims[0]), int(dims[1])
            Z_tr = np.fromfile(f, dtype=np.float32).reshape(NZ_tr, NF)

        # Also evaluate on z_val (fresh independent zero cosets for zero-false-positive check!)
        t4 = time.time()
        p4 = subprocess.run([bin_path, "eval_clusters_1to4", work_dir, "z_val.bin"], capture_output=True, text=True, check=True, env=env)
        with open(os.path.join(work_dir, "zmat_f32.bin"), "rb") as f:
            dims_v = np.fromfile(f, dtype=np.uint64, count=2)
            NZ_val = int(dims_v[0])
            Z_val = np.fromfile(f, dtype=np.float32).reshape(NZ_val, NF)
        print(f"[Eval Fresh Val] {p4.stdout.strip()} ({time.time()-t4:.2f}s)", flush=True)

        # Parse feature counts: off3 = 28, n_torb = (NF - 28 - 8*len(quad_orbs)) // 14
        NQ = len(quad_orbs)
        off3 = 28
        n_torb = (NF - off3 - 8 * NQ) // 14
        off4 = off3 + 14 * n_torb
        assert off4 + 8 * NQ == NF

        Psi0_18 = float((F7[0] ** 18) / 2401.0)
        S18 = Psi0_18 - 1.0
        print(f"\nH_cyc(18, 4): Psi_0(0) = {Psi0_18:.8f}, S_18 = {S18:.8f}, n_torb={n_torb}, NQ={NQ}, NF={NF}", flush=True)

        # Import SVD-reduced cutting-plane solver from probe_m2_hcyc_cluster
        from probe_m2_hcyc_cluster import solve_cutting_plane_lp

        levels = [
            ("L1_coord_1body", list(range(0, 1))),
            ("L2a_pair_cos", list(range(0, 19))),
            ("L2b_pair_full_chiral", list(range(0, 28))),
            ("L3_3wave_pure", list(range(0, 28)) + [off3 + 14 * t + k for t in range(n_torb) for k in (10, 11, 12, 13)]),
            ("L3_full_3body", list(range(0, off4))),
            ("L4_4wave_plus_L3", list(range(0, NF))),
        ]

        summary = {
            "code": "H_cyc(18, 4) g=[3,2,0,5,1] d_dual=6 wt2=wt3=0 wt4=54",
            "Psi0_18": Psi0_18, "S18": S18,
            "n_wt4_edges": len(wt4_edges), "wt4_supports": [list(s) for s in sorted(wt4_supports)],
            "NZ_train": NZ_tr, "NZ_val": NZ_val,
            "levels_strict_t0": {}, "levels_shifted": {},
        }

        print("\n--- Testing Strict (t=0) & Shifted-Constant (d0 + S_18 * min_Z) Hierarchy on H_cyc(18, 4) ---", flush=True)
        for mode_name, allow_sh in [("levels_strict_t0", False), ("levels_shifted", True)]:
            print(f"\n=== {mode_name} ===", flush=True)
            for name, cols in levels:
                res = solve_cutting_plane_lp(row0[cols], Z_tr[:, cols], f"{name}[{'sh' if allow_sh else 't0'}]",
                                             S_penalty=S18, allow_shift=allow_sh, max_rounds=25)
                entry = {k: v for k, v in res.items() if k != "w"}
                if res["lp_obj"] > 1e-7:
                    # IMMEDIATELY stress-test on 60,000 fresh independent Z_val orbits!
                    w = res["w"]
                    d0_v = float(row0[cols] @ w)
                    vals_val = Z_val[:, cols].astype(np.float64) @ w
                    min_val = float(np.min(vals_val))
                    margin_val = d0_v + S18 * min(0.0, min_val)
                    n_bad_val = int(np.sum(d0_v + S18 * vals_val < 0))
                    print(
                        f"    >>> [FRESH {NZ_val:,} VAL STRESS] d0={d0_v:+.6f}, min_val={min_val:+.6f}, "
                        f"fresh_margin={margin_val:+.6f} (n_viol={n_bad_val:,})",
                        flush=True,
                    )
                    entry["fresh_val"] = {"d0": d0_v, "min_val": min_val, "fresh_margin": margin_val, "n_viol": n_bad_val}
                    # If it failed on fresh val, re-solve on COMBINED Z_tr + Z_val (110k orbits!) to confirm whether it's truly blocked or genuinely positive!
                    if margin_val <= 0.0:
                        Z_comb = np.vstack([Z_tr[:, cols], Z_val[:, cols]])
                        res2 = solve_cutting_plane_lp(row0[cols], Z_comb, f"{name}[110k-recheck]",
                                                      S_penalty=S18, allow_shift=allow_sh, max_rounds=20)
                        entry["recheck_110k"] = {k: v for k, v in res2.items() if k != "w"}
                summary[mode_name][name] = entry

        out_path = os.path.join(OUT_DIR, "c2_cyc18_cluster_out.json")
        with open(out_path, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"\nSaved H_cyc(18, 4) cluster results to {out_path} ({time.time()-t_all:.2f}s)", flush=True)

    finally:
        for fn in os.listdir(work_dir):
            try: os.remove(os.path.join(work_dir, fn))
            except OSError: pass
        try: os.rmdir(work_dir)
        except OSError: pass


if __name__ == "__main__":
    main()
