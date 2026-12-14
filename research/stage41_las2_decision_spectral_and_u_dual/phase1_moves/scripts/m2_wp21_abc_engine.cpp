// Stage 41 Move 2 - WP 2.1: Equal-Compute A/B/C Bit-Sliced Unweighted Hard-Core MIS Engine
// Supports arbitrary (q, d) in C_q^{boxtimes d} (q in {5, 7}, d in {4, 5, 6}).
// Arms:
//   0 (Arm A - Control): Pure unweighted hard-core MIS (tabu (1,1) + greedy (1,>=2) + ruin-and-recreate).
//   1 (Arm B - Law M3-D1): Exact incremental O(4*C(d,3)) weight-3 (half_q, half_q, half_q) sheet-DFT penalty.
//   2 (Arm C - L^4 Bragg + Anti-Stripe + Anti-Linearity): Exact w<=2 suppression + capped L^4 stop-band
//      Bragg crystallization (soft cap 0.75|C|, anti-linear penalty >0.78|C| blocking B343 collapse).
// Strictly equal wall-clock time budget per seed across all 3 arms (plus equal-epoch mode if time_ms <= 0).
// Compiled with: g++ -O3 -march=native -fopenmp -std=c++20 (binary deleted before Phase-1 close-out).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;

struct Complex {
    double re = 0.0, im = 0.0;
};

struct GraphSpec {
    int q, d, N, deg, half_q;
    std::vector<int> strides;
    std::vector<int8_t> coords;      // N * d
    std::vector<int32_t> adj;        // N * deg
    // Precomputed packed coords (4 bits per coord, fits up to d=16 in uint64)
    std::vector<uint64_t> packed;

    // Weight-3 (half_q, half_q, half_q) modes for Arm B: 4 * C(d, 3) conjugate pairs
    int n_diag3 = 0;
    std::vector<int> diag3_triples;  // n_diag3 * 3 (coord indices)
    std::vector<int8_t> diag3_signs; // n_diag3 * 3 (+1 or -1)
    // Precomputed cos/sin for k=0..q-1 of exp(-2pi i * half_q * s / q)
    double w_cos[7], w_sin[7];
    // General exp(-2pi i * k / q)
    double e_cos[7], e_sin[7];

    // Weight <= 2 modes (conjugate pairs, first nonzero > 0) for Arm C anti-stripe
    int n_w12 = 0;
    std::vector<std::array<int, 2>> w12_idx;
    std::vector<std::array<int8_t, 2>> w12_val; // val[1] == 0 for w=1

    void init(int q_, int d_) {
        q = q_;
        d = d_;
        half_q = (q - 1) / 2;
        N = 1;
        for (int j = 0; j < d; ++j) N *= q;
        deg = 1;
        for (int j = 0; j < d; ++j) deg *= 3;
        deg -= 1;

        strides.resize(d);
        int s = 1;
        for (int j = d - 1; j >= 0; --j) {
            strides[j] = s;
            s *= q;
        }

        coords.resize((size_t)N * d);
        packed.resize(N);
        for (int v = 0; v < N; ++v) {
            int tmp = v;
            uint64_t pk = 0;
            for (int j = d - 1; j >= 0; --j) {
                int c = tmp % q;
                tmp /= q;
                coords[(size_t)v * d + j] = (int8_t)c;
                pk |= (uint64_t(c) << (4 * j));
            }
            packed[v] = pk;
        }

        // Neighbor deltas in {-1, 0, 1}^d \ {0}
        std::vector<std::vector<int8_t>> deltas;
        deltas.reserve(deg);
        int total3 = deg + 1;
        for (int mask = 0; mask < total3; ++mask) {
            std::vector<int8_t> dv(d);
            int tmp = mask;
            bool nz = false;
            for (int j = d - 1; j >= 0; --j) {
                int r = tmp % 3;
                tmp /= 3;
                dv[j] = (int8_t)(r - 1);
                if (dv[j] != 0) nz = true;
            }
            if (nz) deltas.push_back(std::move(dv));
        }

        adj.resize((size_t)N * deg);
        for (int v = 0; v < N; ++v) {
            const int8_t* cv = &coords[(size_t)v * d];
            int32_t* row = &adj[(size_t)v * deg];
            for (int m = 0; m < deg; ++m) {
                int nb = 0;
                for (int j = 0; j < d; ++j) {
                    int c = cv[j] + deltas[m][j];
                    if (c < 0) c += q;
                    else if (c >= q) c -= q;
                    nb += c * strides[j];
                }
                row[m] = nb;
            }
        }

        for (int k = 0; k < q; ++k) {
            double ang = -2.0 * PI * k / (double)q;
            e_cos[k] = std::cos(ang);
            e_sin[k] = std::sin(ang);
            double ang3 = -2.0 * PI * ((half_q * k) % q) / (double)q;
            w_cos[k] = std::cos(ang3);
            w_sin[k] = std::sin(ang3);
        }

        // Enumerate 4 * C(d, 3) diagonal modes: first sign fixed +1 to pick 1 per conjugate pair
        diag3_triples.clear();
        diag3_signs.clear();
        for (int i = 0; i < d; ++i) {
            for (int j = i + 1; j < d; ++j) {
                for (int k = j + 1; k < d; ++k) {
                    for (int s2 : {1, -1}) {
                        for (int s3 : {1, -1}) {
                            diag3_triples.push_back(i);
                            diag3_triples.push_back(j);
                            diag3_triples.push_back(k);
                            diag3_signs.push_back(1);
                            diag3_signs.push_back((int8_t)s2);
                            diag3_signs.push_back((int8_t)s3);
                        }
                    }
                }
            }
        }
        n_diag3 = (int)diag3_triples.size() / 3;

        // Enumerate w=1 and w=2 conjugate pairs (first nonzero coord in 1..half_q)
        w12_idx.clear();
        w12_val.clear();
        for (int i = 0; i < d; ++i) {
            for (int a = 1; a <= half_q; ++a) {
                w12_idx.push_back({i, 0});
                w12_val.push_back({(int8_t)a, 0});
            }
        }
        for (int i = 0; i < d; ++i) {
            for (int j = i + 1; j < d; ++j) {
                for (int a = 1; a <= half_q; ++a) {
                    for (int b = 1; b < q; ++b) {
                        w12_idx.push_back({i, j});
                        w12_val.push_back({(int8_t)a, (int8_t)b});
                    }
                }
            }
        }
        n_w12 = (int)w12_idx.size();
    }

    inline bool is_adjacent(int u, int v) const {
        if (u == v) return true;
        uint64_t pu = packed[u], pv = packed[v];
        for (int j = 0; j < d; ++j) {
            int cu = (int)((pu >> (4 * j)) & 15);
            int cv = (int)((pv >> (4 * j)) & 15);
            int diff = std::abs(cu - cv);
            if (diff > 1 && diff < q - 1) return false;
        }
        return true;
    }
};

// Fast exact separable radix-q DFT on a real 0/1 indicator array of size q^d
static void separable_dft(const GraphSpec& G, const std::vector<uint8_t>& in_set,
                          std::vector<double>& re, std::vector<double>& im) {
    int q = G.q, d = G.d, N = G.N;
    re.assign(N, 0.0);
    im.assign(N, 0.0);
    for (int v = 0; v < N; ++v) re[v] = (double)in_set[v];

    std::vector<double> tmp_re(N), tmp_im(N);
    double C[7][7], S[7][7];
    for (int k = 0; k < q; ++k) {
        for (int x = 0; x < q; ++x) {
            int idx = (k * x) % q;
            C[k][x] = G.e_cos[idx];
            S[k][x] = G.e_sin[idx];
        }
    }

    for (int axis = 0; axis < d; ++axis) {
        int st = G.strides[axis];
        int block = st * q;
        for (int base = 0; base < N; base += block) {
            for (int off = 0; off < st; ++off) {
                double xr[7], xi[7];
                for (int x = 0; x < q; ++x) {
                    int pos = base + x * st + off;
                    xr[x] = re[pos];
                    xi[x] = im[pos];
                }
                for (int k = 0; k < q; ++k) {
                    double sr = 0.0, si = 0.0;
                    for (int x = 0; x < q; ++x) {
                        sr += xr[x] * C[k][x] - xi[x] * S[k][x];
                        si += xr[x] * S[k][x] + xi[x] * C[k][x];
                    }
                    int pos = base + k * st + off;
                    tmp_re[pos] = sr;
                    tmp_im[pos] = si;
                }
            }
        }
        re.swap(tmp_re);
        im.swap(tmp_im);
    }
}

struct SeedResult {
    int seed = 0;
    int arm = 0;
    int best_size = 0;
    int final_size = 0;
    long long swaps_12 = 0;
    long long swaps_11 = 0;
    long long epochs = 0;
    double elapsed_ms = 0.0;
    double stop_band_frac = 0.0;
    double w12_frac = 0.0;
    double linearity_index = 0.0;
    double r_glob_333 = 0.0;
    double r_glob_wd_pure = 0.0;
    double eff_bragg_modes = 0.0;
    std::vector<int> best_verts;
};

static void evaluate_final_spectrum(const GraphSpec& G, const std::vector<int>& verts, SeedResult& res) {
    int q = G.q, d = G.d, N = G.N, half_q = G.half_q;
    std::vector<uint8_t> in_set(N, 0);
    for (int v : verts) in_set[v] = 1;
    // Exact zero-conflict verification!
    for (int v : verts) {
        const int32_t* row = &G.adj[(size_t)v * G.deg];
        for (int m = 0; m < G.deg; ++m) {
            if (in_set[row[m]]) {
                std::fprintf(stderr, "FATAL: conflict detected in final set!\n");
                std::exit(2);
            }
        }
    }

    std::vector<double> re, im;
    separable_dft(G, in_set, re, im);
    int n = (int)verts.size();
    double tot = (double)n * (double)(N - n);
    double gmean = tot / (double)(N - 1);

    double stop_e = 0.0, w12_e = 0.0, l4_stop_w3p = 0.0, stop_w3p_e = 0.0;
    double max_p = 0.0;
    double sum_333 = 0.0; int cnt_333 = 0;
    double sum_wdp = 0.0; int cnt_wdp = 0;

    for (int xi = 1; xi < N; ++xi) {
        double p = re[xi] * re[xi] + im[xi] * im[xi];
        if (p > max_p) max_p = p;
        const int8_t* c = &G.coords[(size_t)xi * d];
        int hw = 0, n3 = 0;
        for (int j = 0; j < d; ++j) {
            int cd = std::min((int)c[j], q - (int)c[j]);
            if (cd != 0) hw++;
            if (cd == half_q) n3++;
        }
        if (hw <= 2) w12_e += p;
        if (n3 >= 1) {
            stop_e += p;
            if (hw >= 3) {
                stop_w3p_e += p;
                l4_stop_w3p += p * p;
            }
        }
        if (hw == 3 && n3 == 3) { sum_333 += p; cnt_333++; }
        if (hw == d && n3 == d) { sum_wdp += p; cnt_wdp++; }
    }

    res.stop_band_frac = stop_e / tot;
    res.w12_frac = w12_e / tot;
    res.linearity_index = std::sqrt(max_p) / (double)n;
    res.r_glob_333 = (cnt_333 > 0) ? ((sum_333 / cnt_333) / gmean) : 0.0;
    res.r_glob_wd_pure = (cnt_wdp > 0) ? ((sum_wdp / cnt_wdp) / gmean) : 0.0;
    res.eff_bragg_modes = (l4_stop_w3p > 0.0) ? ((stop_w3p_e * stop_w3p_e) / l4_stop_w3p) : 0.0;
}

// Run one seed for a specific arm (0=A, 1=B, 2=C) under a strict time budget (or fixed epochs if time_ms<=0)
static SeedResult run_single_seed(const GraphSpec& G, int arm, int seed, double time_budget_ms,
                                  int max_epochs, double beta_reg, int ruin_pct) {
    auto t_start = std::chrono::steady_clock::now();
    std::mt19937_64 rng((uint64_t)seed * 6364136223846793005ULL + 1442695040888963407ULL);
    int q = G.q, d = G.d, N = G.N, deg = G.deg, half_q = G.half_q;

    std::vector<uint8_t> in_set(N, 0);
    std::vector<uint16_t> conf(N, 0);
    std::vector<int> members;
    members.reserve(N / 4);
    std::vector<int> mem_pos(N, -1);

    // Zero-conflict available list for O(1) greedy fill
    std::vector<int> avail;
    avail.reserve(N);
    std::vector<int> avail_pos(N, -1);
    for (int v = 0; v < N; ++v) {
        avail.push_back(v);
        avail_pos[v] = v;
    }

    auto avail_add = [&](int v) {
        if (avail_pos[v] == -1 && !in_set[v] && conf[v] == 0) {
            avail_pos[v] = (int)avail.size();
            avail.push_back(v);
        }
    };
    auto avail_rem = [&](int v) {
        int p = avail_pos[v];
        if (p != -1) {
            int last = avail.back();
            avail[p] = last;
            avail_pos[last] = p;
            avail.pop_back();
            avail_pos[v] = -1;
        }
    };

    // Arm B incremental state: exact weight-3 (half_q, half_q, half_q) complex amplitudes
    std::vector<double> d3_re(G.n_diag3, 0.0), d3_im(G.n_diag3, 0.0);

    // Arm C incremental state: exact w<=2 amplitudes + tracked top-K stop-band Bragg modes
    static constexpr int K_BRAGG = 48;
    std::vector<double> w12_re(G.n_w12, 0.0), w12_im(G.n_w12, 0.0);
    std::vector<int> bragg_modes; // flat indices in 1..N-1
    std::vector<double> br_re(K_BRAGG, 0.0), br_im(K_BRAGG, 0.0);
    std::vector<double> dft_re, dft_im;
    // Precompute phase table for Arm C tracked Bragg modes (updated each macro-epoch)
    std::vector<int8_t> br_coords; // K_BRAGG * d

    auto add_vertex = [&](int v) {
        in_set[v] = 1;
        avail_rem(v);
        mem_pos[v] = (int)members.size();
        members.push_back(v);
        const int32_t* row = &G.adj[(size_t)v * deg];
        for (int m = 0; m < deg; ++m) {
            int u = row[m];
            if (conf[u] == 0) avail_rem(u);
            conf[u]++;
        }
        const int8_t* cv = &G.coords[(size_t)v * d];
        if (arm == 1) {
            for (int t = 0; t < G.n_diag3; ++t) {
                int i = G.diag3_triples[3 * t];
                int j = G.diag3_triples[3 * t + 1];
                int k = G.diag3_triples[3 * t + 2];
                int s = cv[i] + G.diag3_signs[3 * t + 1] * cv[j] + G.diag3_signs[3 * t + 2] * cv[k];
                s %= q; if (s < 0) s += q;
                d3_re[t] += G.w_cos[s];
                d3_im[t] += G.w_sin[s];
            }
        } else if (arm == 2) {
            for (int t = 0; t < G.n_w12; ++t) {
                int i = G.w12_idx[t][0], j = G.w12_idx[t][1];
                int a = G.w12_val[t][0], b = G.w12_val[t][1];
                int dot = (a * cv[i] + b * cv[j]) % q;
                w12_re[t] += G.e_cos[dot];
                w12_im[t] += G.e_sin[dot];
            }
            int nb = (int)bragg_modes.size();
            for (int m = 0; m < nb; ++m) {
                const int8_t* mc = &br_coords[(size_t)m * d];
                int dot = 0;
                for (int j = 0; j < d; ++j) dot += mc[j] * cv[j];
                dot %= q;
                br_re[m] += G.e_cos[dot];
                br_im[m] += G.e_sin[dot];
            }
        }
    };

    auto rem_vertex = [&](int v) {
        in_set[v] = 0;
        int p = mem_pos[v];
        int last = members.back();
        members[p] = last;
        mem_pos[last] = p;
        members.pop_back();
        mem_pos[v] = -1;
        const int32_t* row = &G.adj[(size_t)v * deg];
        for (int m = 0; m < deg; ++m) {
            int u = row[m];
            conf[u]--;
            if (conf[u] == 0 && !in_set[u]) avail_add(u);
        }
        avail_add(v);
        const int8_t* cv = &G.coords[(size_t)v * d];
        if (arm == 1) {
            for (int t = 0; t < G.n_diag3; ++t) {
                int i = G.diag3_triples[3 * t];
                int j = G.diag3_triples[3 * t + 1];
                int k = G.diag3_triples[3 * t + 2];
                int s = cv[i] + G.diag3_signs[3 * t + 1] * cv[j] + G.diag3_signs[3 * t + 2] * cv[k];
                s %= q; if (s < 0) s += q;
                d3_re[t] -= G.w_cos[s];
                d3_im[t] -= G.w_sin[s];
            }
        } else if (arm == 2) {
            for (int t = 0; t < G.n_w12; ++t) {
                int i = G.w12_idx[t][0], j = G.w12_idx[t][1];
                int a = G.w12_val[t][0], b = G.w12_val[t][1];
                int dot = (a * cv[i] + b * cv[j]) % q;
                w12_re[t] -= G.e_cos[dot];
                w12_im[t] -= G.e_sin[dot];
            }
            int nb = (int)bragg_modes.size();
            for (int m = 0; m < nb; ++m) {
                const int8_t* mc = &br_coords[(size_t)m * d];
                int dot = 0;
                for (int j = 0; j < d; ++j) dot += mc[j] * cv[j];
                dot %= q;
                br_re[m] -= G.e_cos[dot];
                br_im[m] -= G.e_sin[dot];
            }
        }
    };

    // Spectral score delta for adding candidate vertex v (HIGHER is BETTER!)
    auto add_spectral_score = [&](int v) -> double {
        if (arm == 0) return 0.0;
        const int8_t* cv = &G.coords[(size_t)v * d];
        if (arm == 1) {
            // Arm B: minimize sum |F_{T,eps}|^2 => maximize -Delta(sum |F|^2)
            double delta_e = 0.0;
            for (int t = 0; t < G.n_diag3; ++t) {
                int i = G.diag3_triples[3 * t];
                int j = G.diag3_triples[3 * t + 1];
                int k = G.diag3_triples[3 * t + 2];
                int s = cv[i] + G.diag3_signs[3 * t + 1] * cv[j] + G.diag3_signs[3 * t + 2] * cv[k];
                s %= q; if (s < 0) s += q;
                delta_e += 2.0 * (d3_re[t] * G.w_cos[s] + d3_im[t] * G.w_sin[s]);
            }
            return -beta_reg * delta_e / (double)std::max(1, (int)members.size());
        } else {
            // Arm C: penalize w<=2 stripes + reward capped L^4 stop-band Bragg crystallization (cap 0.75|C|, penalize >0.78|C|)
            double cur_n = (double)std::max(1, (int)members.size());
            double delta_w12 = 0.0;
            for (int t = 0; t < G.n_w12; ++t) {
                int i = G.w12_idx[t][0], j = G.w12_idx[t][1];
                int a = G.w12_val[t][0], b = G.w12_val[t][1];
                int dot = (a * cv[i] + b * cv[j]) % q;
                delta_w12 += 2.0 * (w12_re[t] * G.e_cos[dot] + w12_im[t] * G.e_sin[dot]);
            }
            double bragg_gain = 0.0;
            double cap_lo = 0.74 * cur_n;
            double cap_hi = 0.78 * cur_n;
            int nb = (int)bragg_modes.size();
            for (int m = 0; m < nb; ++m) {
                const int8_t* mc = &br_coords[(size_t)m * d];
                int dot = 0;
                for (int j = 0; j < d; ++j) dot += mc[j] * cv[j];
                dot %= q;
                double proj = br_re[m] * G.e_cos[dot] + br_im[m] * G.e_sin[dot];
                double amp = std::sqrt(br_re[m] * br_re[m] + br_im[m] * br_im[m]);
                double norm_amp = amp / cur_n;
                if (amp < cap_lo) {
                    // L^4 gradient ~ (amp/n)^2 * proj / n
                    bragg_gain += (norm_amp * norm_amp) * (proj / cur_n);
                } else if (amp > cap_hi) {
                    // Anti-linearity repulsion blocking B343 (lin -> 1.0)
                    bragg_gain -= 2.5 * (norm_amp - 0.78) * (proj / cur_n);
                }
            }
            return beta_reg * (8.0 * bragg_gain - 0.15 * delta_w12 / cur_n);
        }
    };

    // Refresh Arm C's tracked top-K stop-band Bragg modes (w>=3, n_stop>=1, not >0.85|C|) via exact DFT
    auto refresh_bragg_modes = [&]() {
        if (arm != 2 || members.empty()) return;
        separable_dft(G, in_set, dft_re, dft_im);
        int cur_n = (int)members.size();
        double lin_cut = (0.85 * cur_n) * (0.85 * cur_n);
        // Pick top K_BRAGG conjugate-unique stop-band w>=3 modes
        std::vector<std::pair<double, int>> cand;
        cand.reserve(N / 2);
        for (int xi = 1; xi < N; ++xi) {
            // Canonical representative of conjugate pair: xi < N - xi
            if (xi > N - xi) continue;
            const int8_t* c = &G.coords[(size_t)xi * d];
            int hw = 0, n3 = 0;
            for (int j = 0; j < d; ++j) {
                int cd = std::min((int)c[j], q - (int)c[j]);
                if (cd != 0) hw++;
                if (cd == half_q) n3++;
            }
            if (hw >= 3 && n3 >= 1) {
                double p = dft_re[xi] * dft_re[xi] + dft_im[xi] * dft_im[xi];
                // Still track modes slightly above 0.85 so anti-linearity can repel them!
                double score = (p <= lin_cut) ? p : (lin_cut * 1.1 + 0.01 * p);
                cand.push_back({score, xi});
            }
        }
        int keep = std::min(K_BRAGG, (int)cand.size());
        std::nth_element(cand.begin(), cand.begin() + keep, cand.end(),
                         [](const auto& a, const auto& b) { return a.first > b.first; });
        bragg_modes.resize(keep);
        br_coords.resize((size_t)keep * d);
        for (int m = 0; m < keep; ++m) {
            int xi = cand[m].second;
            bragg_modes[m] = xi;
            br_re[m] = dft_re[xi];
            br_im[m] = dft_im[xi];
            std::memcpy(&br_coords[(size_t)m * d], &G.coords[(size_t)xi * d], d);
        }
    };

    // Maximal greedy fill from avail (with spectral guidance for Arms B & C)
    auto greedy_fill = [&]() {
        while (!avail.empty()) {
            int pick = -1;
            if (arm == 0 || avail.size() == 1) {
                // Random sample of up to 8 available vertices, pick one with min degree into avail?
                // Even cleaner & faster: random pick from avail (classic unbiased greedy fill)
                int idx = (int)(rng() % avail.size());
                pick = avail[idx];
            } else {
                // Sample up to 12 available vertices, pick highest spectral score
                int nsamp = std::min((int)avail.size(), 12);
                double best_sc = -1e100;
                for (int s = 0; s < nsamp; ++s) {
                    int v = avail[rng() % avail.size()];
                    double sc = add_spectral_score(v);
                    if (sc > best_sc) {
                        best_sc = sc;
                        pick = v;
                    }
                }
            }
            add_vertex(pick);
        }
    };

    // Cold random start
    greedy_fill();
    if (arm == 2) refresh_bragg_modes();

    std::vector<int> best_verts = members;
    int best_size = (int)members.size();
    std::vector<uint32_t> tabu_until(N, 0);
    uint32_t step = 0;
    long long swaps_12 = 0, swaps_11 = 0, epochs = 0;

    std::vector<int> freed;
    freed.reserve(deg);

    // Local search helper: exhaust (1, >=2) improvements
    auto exhaust_12_swaps = [&](int max_passes) {
        for (int pass = 0; pass < max_passes; ++pass) {
            bool improved = false;
            int msz = (int)members.size();
            // Shuffle traversal order using random start & stride
            int start = (int)(rng() % std::max(1, msz));
            for (int k = 0; k < msz; ++k) {
                int idx = (start + k) % (int)members.size();
                int u = members[idx];
                freed.clear();
                const int32_t* row = &G.adj[(size_t)u * deg];
                for (int m = 0; m < deg; ++m) {
                    int w = row[m];
                    if (conf[w] == 1) freed.push_back(w);
                }
                int nf = (int)freed.size();
                if (nf < 2) continue;
                // Search for a non-adjacent pair (v1, v2) in freed
                int best_v1 = -1, best_v2 = -1;
                double best_pair_sc = -1e100;
                int limit_i = std::min(nf, 20);
                for (int i = 0; i < limit_i; ++i) {
                    int v1 = freed[i];
                    for (int j = i + 1; j < nf; ++j) {
                        int v2 = freed[j];
                        if (!G.is_adjacent(v1, v2)) {
                            if (arm == 0) {
                                best_v1 = v1; best_v2 = v2;
                                break;
                            } else {
                                double sc = add_spectral_score(v1) + add_spectral_score(v2);
                                if (sc > best_pair_sc) {
                                    best_pair_sc = sc;
                                    best_v1 = v1; best_v2 = v2;
                                }
                            }
                        }
                    }
                    if (arm == 0 && best_v1 != -1) break;
                }
                if (best_v1 != -1) {
                    rem_vertex(u);
                    add_vertex(best_v1);
                    add_vertex(best_v2);
                    greedy_fill();
                    swaps_12++;
                    improved = true;
                    if ((int)members.size() > best_size) {
                        best_size = (int)members.size();
                        best_verts = members;
                    }
                    break; // restart pass index safety
                }
            }
            if (!improved) break;
        }
    };

    auto time_exceeded = [&]() -> bool {
        if (time_budget_ms <= 0.0) return false;
        auto now = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(now - t_start).count();
        return ms >= time_budget_ms;
    };

    exhaust_12_swaps(20);

    int plateau_len = (d <= 5) ? 60 : 40;
    while (true) {
        if (time_budget_ms > 0.0 && time_exceeded()) break;
        if (max_epochs > 0 && epochs >= max_epochs) break;
        epochs++;

        if (arm == 2 && (epochs % 3 == 1)) {
            refresh_bragg_modes();
        }

        // Phase 1 of epoch: Tabu (1,1) plateau walk (checking opportunistically for (1,2))
        for (int pstep = 0; pstep < plateau_len; ++pstep) {
            if (time_budget_ms > 0.0 && (pstep & 15) == 0 && time_exceeded()) break;
            step++;
            if (members.empty()) break;

            // Sample up to 16 candidate vertices in C to swap out
            int best_u = -1, best_v = -1, best_v2 = -1;
            double best_sc = -1e100;
            int nsamp = std::min((int)members.size(), 16);
            for (int s = 0; s < nsamp; ++s) {
                int u = members[rng() % members.size()];
                freed.clear();
                const int32_t* row = &G.adj[(size_t)u * deg];
                for (int m = 0; m < deg; ++m) {
                    int w = row[m];
                    if (conf[w] == 1 && tabu_until[w] <= step) freed.push_back(w);
                }
                int nf = (int)freed.size();
                if (nf == 0) continue;
                // Check quick (1,2) first
                if (nf >= 2) {
                    for (int i = 0; i < std::min(nf, 8); ++i) {
                        for (int j = i + 1; j < nf; ++j) {
                            if (!G.is_adjacent(freed[i], freed[j])) {
                                best_u = u; best_v = freed[i]; best_v2 = freed[j];
                                goto do_move;
                            }
                        }
                    }
                }
                // Score best (1,1) replacement among up to 6 freed neighbors
                int kcheck = std::min(nf, 6);
                for (int i = 0; i < kcheck; ++i) {
                    int v = freed[rng() % nf];
                    double sc = 0.0;
                    if (arm == 0) {
                        // Pure MIS tie-break: slight preference for higher freed count + noise
                        sc = 0.1 * (double)nf + (double)(rng() & 1023) / 1024.0;
                    } else {
                        // Non-tautological spectral guidance + small noise
                        // Note: removing u changes score by ~ -add_spectral_score(u)
                        sc = add_spectral_score(v) - add_spectral_score(u)
                             + 0.05 * (double)nf + 0.15 * ((double)(rng() & 1023) / 1024.0);
                    }
                    if (sc > best_sc) {
                        best_sc = sc;
                        best_u = u;
                        best_v = v;
                    }
                }
            }
        do_move:
            if (best_u != -1) {
                rem_vertex(best_u);
                tabu_until[best_u] = step + 12 + (rng() % 12);
                add_vertex(best_v);
                if (best_v2 != -1) {
                    add_vertex(best_v2);
                    greedy_fill();
                    swaps_12++;
                    if ((int)members.size() > best_size) {
                        best_size = (int)members.size();
                        best_verts = members;
                    }
                } else {
                    swaps_11++;
                    if (!avail.empty()) {
                        greedy_fill();
                        if ((int)members.size() > best_size) {
                            best_size = (int)members.size();
                            best_verts = members;
                        }
                    }
                }
            }
        }

        // Phase 2 of epoch: Ruin-and-recreate perturbation (escape local basin!)
        if (!members.empty()) {
            // If drifted too far below best, reset to best_verts periodically
            if ((int)members.size() < best_size - std::max(3, best_size / 25) && (rng() % 3 == 0)) {
                while (!members.empty()) rem_vertex(members.back());
                for (int v : best_verts) add_vertex(v);
            }
            int k_ruin = std::max(2, ((int)members.size() * ruin_pct) / 100);
            // Localized spatial ruin (50%): pick center vertex and drop nearby vertices in C;
            // Random ruin (50%): drop random k_ruin vertices from C.
            if (rng() & 1) {
                int center = members[rng() % members.size()];
                const int8_t* cc = &G.coords[(size_t)center * d];
                std::vector<std::pair<int, int>> dists;
                dists.reserve(members.size());
                for (int u : members) {
                    const int8_t* cu = &G.coords[(size_t)u * d];
                    int l1 = 0;
                    for (int j = 0; j < d; ++j) {
                        int df = std::abs((int)cc[j] - (int)cu[j]);
                        l1 += std::min(df, q - df);
                    }
                    dists.push_back({l1, u});
                }
                int kr = std::min(k_ruin, (int)dists.size());
                std::nth_element(dists.begin(), dists.begin() + kr, dists.end());
                for (int i = 0; i < kr; ++i) rem_vertex(dists[i].second);
            } else {
                for (int i = 0; i < k_ruin && !members.empty(); ++i) {
                    int u = members[rng() % members.size()];
                    rem_vertex(u);
                }
            }
            greedy_fill();
            exhaust_12_swaps(6);
            if ((int)members.size() > best_size) {
                best_size = (int)members.size();
                best_verts = members;
            }
        }
    }

    auto t_end = std::chrono::steady_clock::now();
    SeedResult res;
    res.seed = seed;
    res.arm = arm;
    res.best_size = best_size;
    res.final_size = (int)members.size();
    res.swaps_12 = swaps_12;
    res.swaps_11 = swaps_11;
    res.epochs = epochs;
    res.elapsed_ms = std::chrono::duration<double, std::milli>(t_end - t_start).count();
    res.best_verts = std::move(best_verts);
    evaluate_final_spectrum(G, res.best_verts, res);
    return res;
}

int main(int argc, char** argv) {
    if (argc < 8) {
        std::fprintf(stderr,
            "Usage: %s <q> <d> <n_seeds> <time_ms> <max_epochs> <beta_reg> <ruin_pct> [threads] [arms_csv]\n",
            argv[0]);
        return 1;
    }
    int q = std::atoi(argv[1]);
    int d = std::atoi(argv[2]);
    int n_seeds = std::atoi(argv[3]);
    double time_ms = std::atof(argv[4]);
    int max_epochs = std::atoi(argv[5]);
    double beta_reg = std::atof(argv[6]);
    int ruin_pct = std::atoi(argv[7]);
    int threads = (argc >= 9) ? std::atoi(argv[8]) : 4;
    if (threads > 5) threads = 5;
    omp_set_num_threads(threads);

    std::vector<int> arms = {0, 1, 2};
    if (argc >= 10) {
        arms.clear();
        std::string s(argv[9]);
        for (char c : s) {
            if (c == '0' || c == '1' || c == '2') arms.push_back(c - '0');
        }
    }

    GraphSpec G;
    G.init(q, d);

    std::vector<SeedResult> all_res(arms.size() * n_seeds);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int task = 0; task < (int)(arms.size() * n_seeds); ++task) {
        int a_idx = task / n_seeds;
        int seed = task % n_seeds;
        all_res[task] = run_single_seed(G, arms[a_idx], seed, time_ms, max_epochs, beta_reg, ruin_pct);
    }

    // Print JSON array
    std::printf("[\n");
    for (size_t i = 0; i < all_res.size(); ++i) {
        const auto& r = all_res[i];
        std::printf(
            "  {\"arm\": %d, \"seed\": %d, \"best_size\": %d, \"final_size\": %d, "
            "\"swaps_12\": %lld, \"swaps_11\": %lld, \"epochs\": %lld, \"elapsed_ms\": %.2f, "
            "\"stop_band_frac\": %.6f, \"w12_frac\": %.6f, \"linearity_index\": %.6f, "
            "\"r_glob_333\": %.4f, \"r_glob_wd_pure\": %.4f, \"eff_bragg_modes\": %.2f}%s\n",
            r.arm, r.seed, r.best_size, r.final_size,
            r.swaps_12, r.swaps_11, r.epochs, r.elapsed_ms,
            r.stop_band_frac, r.w12_frac, r.linearity_index,
            r.r_glob_333, r.r_glob_wd_pure, r.eff_bragg_modes,
            (i + 1 < all_res.size()) ? "," : "");
    }
    std::printf("]\n");
    return 0;
}
