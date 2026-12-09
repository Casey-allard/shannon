// Exact [13, 8]_7 Sidon / Subset-Sum-Distinct Solver & [12, 7]_7 Saturation Census
// CPU-only C++17 + OpenMP (14 threads). L1-resident 16,807-bit forbidden difference set.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

namespace {

static constexpr int N_SPACE = 16807; // 7^5
static constexpr int N_OUTER = 343;   // 7^3
static constexpr uint64_t MASK49 = (uint64_t(1) << 49) - 1;

// Precomputed lane masks for 7 lanes of 7 bits inside a 49-bit word
static uint64_t MASK_LO[7];
static uint64_t MASK_HI[7];
static uint16_t ADD343[N_OUTER][N_OUTER];
static uint16_t SUB343[N_OUTER][N_OUTER];

struct Bitset5 {
    alignas(64) uint64_t w[N_OUTER];
};

static inline void init_tables() {
    for (int s = 0; s < 7; ++s) {
        uint64_t lo = 0, hi = 0;
        uint64_t lane_lo = (uint64_t(1) << (7 - s)) - 1;
        uint64_t lane_hi = (((uint64_t(1) << 7) - 1) ^ lane_lo);
        for (int lane = 0; lane < 7; ++lane) {
            lo |= (lane_lo << (7 * lane));
            hi |= (lane_hi << (7 * lane));
        }
        MASK_LO[s] = lo;
        MASK_HI[s] = hi;
    }
    for (int a = 0; a < N_OUTER; ++a) {
        int a0 = a / 49, a1 = (a / 7) % 7, a2 = a % 7;
        for (int b = 0; b < N_OUTER; ++b) {
            int b0 = b / 49, b1 = (b / 7) % 7, b2 = b % 7;
            int s0 = (a0 + b0) % 7, s1 = (a1 + b1) % 7, s2 = (a2 + b2) % 7;
            int d0 = (a0 + 7 - b0) % 7, d1 = (a1 + 7 - b1) % 7, d2 = (a2 + 7 - b2) % 7;
            ADD343[a][b] = static_cast<uint16_t>(s0 * 49 + s1 * 7 + s2);
            SUB343[a][b] = static_cast<uint16_t>(d0 * 49 + d1 * 7 + d2);
        }
    }
}

static inline uint64_t shift49(uint64_t v, int c3, int c4) {
    if (c4 != 0) {
        v = ((v & MASK_LO[c4]) << c4) | ((v & MASK_HI[c4]) >> (7 - c4));
    }
    if (c3 != 0) {
        int sh = 7 * c3;
        v = ((v << sh) | (v >> (49 - sh))) & MASK49;
    }
    return v;
}

struct Vec5 {
    int8_t v[5];
    uint16_t outer_pos;
    uint16_t outer_neg;
    uint8_t c3_pos, c4_pos;
    uint8_t c3_neg, c4_neg;
    uint8_t bit_pos; // 7*v[3] + v[4]
    uint8_t orbit_id;
    int32_t id; // index in canonical list (0..8281)
};

static inline void decode_vec(int idx, int8_t out[5]) {
    int x = idx;
    for (int i = 4; i >= 0; --i) {
        out[i] = static_cast<int8_t>(x % 7);
        x /= 7;
    }
}

static inline int encode_vec(const int8_t v[5]) {
    return (((v[0] * 7 + v[1]) * 7 + v[2]) * 7 + v[3]) * 7 + v[4];
}

static inline bool is_positive_leading(const int8_t v[5]) {
    for (int i = 0; i < 5; ++i) {
        if (v[i] != 0) return (v[i] <= 3);
    }
    return false;
}

static inline bool is_in_D0(const int8_t v[5]) {
    for (int i = 0; i < 5; ++i) {
        if (v[i] != 0 && v[i] != 1 && v[i] != 6) return false;
    }
    return true;
}

static inline void canonicalize_sign(int8_t v[5]) {
    for (int i = 0; i < 5; ++i) {
        if (v[i] != 0) {
            if (v[i] >= 4) {
                for (int j = i; j < 5; ++j) v[j] = static_cast<int8_t>((7 - v[j]) % 7);
            }
            return;
        }
    }
}

static inline Bitset5 make_D0() {
    Bitset5 b;
    std::memset(&b, 0, sizeof(b));
    const int vals[3] = {0, 1, 6};
    uint64_t mask2d = 0;
    for (int x3 : vals) {
        for (int x4 : vals) {
            mask2d |= (uint64_t(1) << (7 * x3 + x4));
        }
    }
    for (int x0 : vals) {
        for (int x1 : vals) {
            for (int x2 : vals) {
                b.w[x0 * 49 + x1 * 7 + x2] = mask2d;
            }
        }
    }
    return b;
}

static inline bool bitset_test(const Bitset5& b, const Vec5& c) {
    return ((b.w[c.outer_pos] >> c.bit_pos) & 1ULL) != 0;
}

// dst = src | (src + c) | (src - c), returns popcount(dst)
static inline int update_diffset(const Bitset5& src, const Vec5& c, Bitset5& dst) {
    const uint16_t* add_row = ADD343[c.outer_pos];
    const uint16_t* sub_row = ADD343[c.outer_neg];
    const int c3p = c.c3_pos, c4p = c.c4_pos;
    const int c3n = c.c3_neg, c4n = c.c4_neg;
    int cnt = 0;
    for (int o = 0; o < N_OUTER; ++o) {
        // dst[o] = src[o] | shift(src[o - c_outer], +c3, +c4) | shift(src[o + c_outer], -c3, -c4)
        uint64_t v = src.w[o]
                   | shift49(src.w[sub_row[o]], c3p, c4p)
                   | shift49(src.w[add_row[o]], c3n, c4n);
        dst.w[o] = v;
        cnt += __builtin_popcountll(v);
    }
    return cnt;
}

// Compute popcount of (src | (src + c) | (src - c)) without writing dst
static inline int count_updated_diffset(const Bitset5& src, const Vec5& c) {
    const uint16_t* add_row = ADD343[c.outer_pos];
    const uint16_t* sub_row = ADD343[c.outer_neg];
    const int c3p = c.c3_pos, c4p = c.c4_pos;
    const int c3n = c.c3_neg, c4n = c.c4_neg;
    int cnt = 0;
    for (int o = 0; o < N_OUTER; ++o) {
        uint64_t v = src.w[o]
                   | shift49(src.w[sub_row[o]], c3p, c4p)
                   | shift49(src.w[add_row[o]], c3n, c4n);
        cnt += __builtin_popcountll(v);
    }
    return cnt;
}

// Independent brute-force verifier: checks all 2^(5+t) subset sums are distinct in F_7^5
static bool verify_edge_free_bruteforce(const std::vector<std::array<int, 5>>& cols) {
    int t = static_cast<int>(cols.size());
    int total = 1 << (5 + t);
    std::vector<uint8_t> seen(N_SPACE, 0);
    // Enumerate all binary combinations of I_5 and cols
    std::vector<int> col_enc(5 + t);
    for (int i = 0; i < 5; ++i) {
        int8_t e[5] = {0, 0, 0, 0, 0};
        e[i] = 1;
        col_enc[i] = encode_vec(e);
    }
    for (int j = 0; j < t; ++j) {
        int8_t e[5];
        for (int i = 0; i < 5; ++i) e[i] = static_cast<int8_t>(cols[j][i]);
        col_enc[5 + j] = encode_vec(e);
    }
    for (int mask = 0; mask < total; ++mask) {
        int s[5] = {0, 0, 0, 0, 0};
        for (int i = 0; i < 5; ++i) {
            if ((mask >> i) & 1) s[i] = (s[i] + 1) % 7;
        }
        for (int j = 0; j < t; ++j) {
            if ((mask >> (5 + j)) & 1) {
                for (int i = 0; i < 5; ++i) s[i] = (s[i] + cols[j][i]) % 7;
            }
        }
        int idx = (((s[0] * 7 + s[1]) * 7 + s[2]) * 7 + s[3]) * 7 + s[4];
        if (seen[idx]) return false;
        seen[idx] = 1;
    }
    return true;
}

struct SymEnv {
    std::vector<Vec5> canon;           // 8,282 canonical vectors outside D_0
    std::vector<int> full_to_id;       // 16807 -> canon id (or -1)
    std::vector<std::array<int8_t, 5>> orbit_reps; // 64 canonical reps
    std::vector<int> orbit_rep_id;     // 64 canon ids
    std::vector<std::array<int, 5>> perms; // 120 perms of {0..4}

    void init() {
        full_to_id.assign(N_SPACE, -1);
        std::map<std::array<int8_t, 5>, int> orb_map;
        // Generate all 64 orbit reps
        for (int a0 = 2; a0 <= 3; ++a0)
            for (int a1 = 0; a1 <= a0; ++a1)
                for (int a2 = 0; a2 <= a1; ++a2)
                    for (int a3 = 0; a3 <= a2; ++a3)
                        for (int a4 = 0; a4 <= a3; ++a4) {
                            std::array<int8_t, 5> rep = {
                                static_cast<int8_t>(a0), static_cast<int8_t>(a1),
                                static_cast<int8_t>(a2), static_cast<int8_t>(a3),
                                static_cast<int8_t>(a4)
                            };
                            int oid = static_cast<int>(orbit_reps.size());
                            orb_map[rep] = oid;
                            orbit_reps.push_back(rep);
                        }

        for (int idx = 0; idx < N_SPACE; ++idx) {
            int8_t v[5];
            decode_vec(idx, v);
            if (!is_positive_leading(v) || is_in_D0(v)) continue;
            Vec5 c;
            for (int i = 0; i < 5; ++i) c.v[i] = v[i];
            c.outer_pos = static_cast<uint16_t>(v[0] * 49 + v[1] * 7 + v[2]);
            int n0 = (7 - v[0]) % 7, n1 = (7 - v[1]) % 7, n2 = (7 - v[2]) % 7;
            c.outer_neg = static_cast<uint16_t>(n0 * 49 + n1 * 7 + n2);
            c.c3_pos = static_cast<uint8_t>(v[3]);
            c.c4_pos = static_cast<uint8_t>(v[4]);
            c.c3_neg = static_cast<uint8_t>((7 - v[3]) % 7);
            c.c4_neg = static_cast<uint8_t>((7 - v[4]) % 7);
            c.bit_pos = static_cast<uint8_t>(7 * v[3] + v[4]);

            std::array<int8_t, 5> abs_v;
            for (int i = 0; i < 5; ++i) abs_v[i] = static_cast<int8_t>(v[i] <= 3 ? v[i] : 7 - v[i]);
            std::sort(abs_v.begin(), abs_v.end(), std::greater<int8_t>());
            c.orbit_id = static_cast<uint8_t>(orb_map.at(abs_v));
            c.id = static_cast<int32_t>(canon.size());
            canon.push_back(c);
            full_to_id[idx] = c.id;
            int8_t negv[5];
            for (int i = 0; i < 5; ++i) negv[i] = static_cast<int8_t>((7 - v[i]) % 7);
            full_to_id[encode_vec(negv)] = c.id;
        }

        orbit_rep_id.resize(orbit_reps.size());
        for (size_t i = 0; i < orbit_reps.size(); ++i) {
            orbit_rep_id[i] = full_to_id[encode_vec(orbit_reps[i].data())];
        }

        std::array<int, 5> p = {0, 1, 2, 3, 4};
        do {
            perms.push_back(p);
        } while (std::next_permutation(p.begin(), p.end()));
    }

    // Return list of canonical c2 ids (orbit representatives under Stab_{B_5}(c1)) with orbit_id(c2) >= oid1
    std::vector<int> get_stab_c2_reps(int oid1, const Bitset5& D1) const {
        const auto& rep1 = orbit_reps[oid1];
        // Collect all B_5 elements (perm, sign_mask) fixing rep1 up to global sign
        struct Elem {
            int p_idx;
            uint8_t smask;
        };
        std::vector<Elem> stab;
        for (int pi = 0; pi < static_cast<int>(perms.size()); ++pi) {
            const auto& p = perms[pi];
            for (uint8_t sm = 0; sm < 32; ++sm) {
                int8_t img[5];
                for (int i = 0; i < 5; ++i) {
                    int8_t x = rep1[p[i]];
                    if ((sm >> i) & 1) x = static_cast<int8_t>((7 - x) % 7);
                    img[i] = x;
                }
                canonicalize_sign(img);
                bool eq = true;
                for (int i = 0; i < 5; ++i) {
                    if (img[i] != rep1[i]) { eq = false; break; }
                }
                if (eq) stab.push_back({pi, sm});
            }
        }
        int c1_id = orbit_rep_id[oid1];
        std::vector<int> reps;
        for (const auto& c2 : canon) {
            if (c2.orbit_id < oid1) continue;
            if (c2.id == c1_id) continue;
            if (bitset_test(D1, c2)) continue;
            // Check if c2.id is minimal in its stab-orbit
            bool is_min = true;
            for (const auto& g : stab) {
                const auto& p = perms[g.p_idx];
                int8_t img[5];
                for (int i = 0; i < 5; ++i) {
                    int8_t x = c2.v[p[i]];
                    if ((g.smask >> i) & 1) x = static_cast<int8_t>((7 - x) % 7);
                    img[i] = x;
                }
                canonicalize_sign(img);
                int img_id = full_to_id[encode_vec(img)];
                if (img_id < c2.id) {
                    is_min = false;
                    break;
                }
            }
            if (is_min) reps.push_back(c2.id);
        }
        return reps;
    }
};

static void print_witness_json(const std::vector<std::array<int, 5>>& cols) {
    std::printf("[");
    for (size_t j = 0; j < cols.size(); ++j) {
        if (j) std::printf(",");
        std::printf("[%d,%d,%d,%d,%d]", cols[j][0], cols[j][1], cols[j][2], cols[j][3], cols[j][4]);
    }
    std::printf("]");
}

static void run_calibrate(const SymEnv& env, int n_cold, int n_minexp, int n_threads) {
    auto t0 = std::chrono::steady_clock::now();
    Bitset5 D0 = make_D0();
    int n_canon = static_cast<int>(env.canon.size());

    // Stats for cold and min-expansion runs
    struct Stats {
        std::vector<int> d_sizes[8]; // t=1..7
        int n_reached_7 = 0;
        int n_attempts = 0;
        int max_free_7 = 0;
        bool found_13_8 = false;
        std::vector<std::array<int, 5>> witness_13_8;
        std::vector<std::array<int, 5>> sample_12_7;
    };

    auto run_batch = [&](int target_12_7, bool min_exp_mode, uint64_t seed_base) -> Stats {
        Stats global_st;
        std::atomic<int> found_cnt{0};
        std::atomic<int> stop_flag{0};
        std::vector<Stats> tls(n_threads);

        #pragma omp parallel num_threads(n_threads)
        {
            int tid = omp_get_thread_num();
            auto& st = tls[tid];
            std::mt19937_64 rng(seed_base + 1000003ULL * static_cast<uint64_t>(tid + 1));
            std::vector<int> avail;
            avail.reserve(n_canon);
            Bitset5 D[8];
            int chosen[8];

            while (!stop_flag.load(std::memory_order_relaxed)) {
                if (found_cnt.load(std::memory_order_relaxed) >= target_12_7) break;
                st.n_attempts++;
                D[0] = D0;
                bool ok = true;
                int sz[8] = {243, 0, 0, 0, 0, 0, 0, 0};

                for (int t = 1; t <= 7; ++t) {
                    avail.clear();
                    for (int i = 0; i < n_canon; ++i) {
                        if (!bitset_test(D[t - 1], env.canon[i])) {
                            avail.push_back(i);
                        }
                    }
                    if (avail.empty()) {
                        ok = false;
                        break;
                    }
                    int pick = -1;
                    if (!min_exp_mode) {
                        pick = avail[rng() % avail.size()];
                    } else {
                        // Sample up to K candidates and pick the one minimizing |D_t|
                        int K = (t <= 4) ? 48 : ((t == 5) ? 96 : static_cast<int>(avail.size()));
                        if (K > static_cast<int>(avail.size())) K = static_cast<int>(avail.size());
                        int best_sz = N_SPACE + 1;
                        int best_c = avail[0];
                        if (K == static_cast<int>(avail.size())) {
                            for (int cid : avail) {
                                int ns = count_updated_diffset(D[t - 1], env.canon[cid]);
                                if (ns < best_sz) { best_sz = ns; best_c = cid; }
                            }
                        } else {
                            for (int s = 0; s < K; ++s) {
                                int cid = avail[rng() % avail.size()];
                                int ns = count_updated_diffset(D[t - 1], env.canon[cid]);
                                if (ns < best_sz) { best_sz = ns; best_c = cid; }
                            }
                        }
                        pick = best_c;
                    }
                    chosen[t] = pick;
                    sz[t] = update_diffset(D[t - 1], env.canon[pick], D[t]);
                }

                if (ok) {
                    st.n_reached_7++;
                    for (int t = 1; t <= 7; ++t) st.d_sizes[t].push_back(sz[t]);
                    int free7 = N_SPACE - sz[7];
                    if (free7 > st.max_free_7) st.max_free_7 = free7;
                    if (st.sample_12_7.empty()) {
                        for (int t = 1; t <= 7; ++t) {
                            std::array<int, 5> col;
                            for (int i = 0; i < 5; ++i) col[i] = env.canon[chosen[t]].v[i];
                            st.sample_12_7.push_back(col);
                        }
                    }
                    if (free7 > 0) {
                        // FOUND [13, 8]_7!
                        for (int i = 0; i < n_canon; ++i) {
                            if (!bitset_test(D[7], env.canon[i])) {
                                st.witness_13_8.clear();
                                for (int t = 1; t <= 7; ++t) {
                                    std::array<int, 5> col;
                                    for (int k = 0; k < 5; ++k) col[k] = env.canon[chosen[t]].v[k];
                                    st.witness_13_8.push_back(col);
                                }
                                std::array<int, 5> col8;
                                for (int k = 0; k < 5; ++k) col8[k] = env.canon[i].v[k];
                                st.witness_13_8.push_back(col8);
                                st.found_13_8 = true;
                                stop_flag.store(1, std::memory_order_relaxed);
                                break;
                            }
                        }
                    }
                    found_cnt.fetch_add(1, std::memory_order_relaxed);
                }
            }
        }

        for (int tid = 0; tid < n_threads; ++tid) {
            global_st.n_attempts += tls[tid].n_attempts;
            global_st.n_reached_7 += tls[tid].n_reached_7;
            if (tls[tid].max_free_7 > global_st.max_free_7) global_st.max_free_7 = tls[tid].max_free_7;
            for (int t = 1; t <= 7; ++t) {
                global_st.d_sizes[t].insert(global_st.d_sizes[t].end(),
                                            tls[tid].d_sizes[t].begin(), tls[tid].d_sizes[t].end());
            }
            if (global_st.sample_12_7.empty() && !tls[tid].sample_12_7.empty()) {
                global_st.sample_12_7 = tls[tid].sample_12_7;
            }
            if (!global_st.found_13_8 && tls[tid].found_13_8) {
                global_st.found_13_8 = true;
                global_st.witness_13_8 = tls[tid].witness_13_8;
            }
        }
        return global_st;
    };

    Stats cold = run_batch(n_cold, false, 20261209ULL);
    Stats minexp = run_batch(n_minexp, true, 99999989ULL);
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    bool verified_12_7 = !cold.sample_12_7.empty() && verify_edge_free_bruteforce(cold.sample_12_7);
    bool verified_13_8 = false;
    std::vector<std::array<int, 5>> w13;
    if (cold.found_13_8) { w13 = cold.witness_13_8; verified_13_8 = verify_edge_free_bruteforce(w13); }
    else if (minexp.found_13_8) { w13 = minexp.witness_13_8; verified_13_8 = verify_edge_free_bruteforce(w13); }

    auto print_stats = [&](const char* name, const Stats& s) {
        std::printf("  \"%s\": {\n", name);
        std::printf("    \"n_attempts\": %d,\n", s.n_attempts);
        std::printf("    \"n_12_7_found\": %d,\n", s.n_reached_7);
        std::printf("    \"success_rate\": %.8f,\n", s.n_attempts ? double(s.n_reached_7) / s.n_attempts : 0.0);
        std::printf("    \"max_free_after_7\": %d,\n", s.max_free_7);
        std::printf("    \"found_13_8\": %s,\n", s.found_13_8 ? "true" : "false");
        std::printf("    \"curve\": [\n");
        for (int t = 1; t <= 7; ++t) {
            auto v = s.d_sizes[t];
            std::sort(v.begin(), v.end());
            int mn = v.empty() ? 0 : v.front();
            int md = v.empty() ? 0 : v[v.size() / 2];
            int mx = v.empty() ? 0 : v.back();
            double mean = 0.0;
            for (int x : v) mean += x;
            if (!v.empty()) mean /= static_cast<double>(v.size());
            std::printf("      {\"t\": %d, \"min_D\": %d, \"median_D\": %d, \"mean_D\": %.2f, \"max_D\": %d, \"min_free\": %d, \"max_free\": %d, \"mean_sat_frac\": %.6f}%s\n",
                        t, mn, md, mean, mx, N_SPACE - mx, N_SPACE - mn, mean / N_SPACE, (t < 7 ? "," : ""));
        }
        std::printf("    ]\n  }");
    };

    std::printf("{\n");
    std::printf("  \"mode\": \"calibrate\",\n");
    std::printf("  \"elapsed_s\": %.3f,\n", elapsed);
    std::printf("  \"verified_sample_12_7\": %s,\n", verified_12_7 ? "true" : "false");
    std::printf("  \"sample_12_7\": ");
    print_witness_json(cold.sample_12_7);
    std::printf(",\n");
    std::printf("  \"verified_13_8\": %s,\n", verified_13_8 ? "true" : "false");
    std::printf("  \"witness_13_8\": ");
    print_witness_json(w13);
    std::printf(",\n");
    print_stats("cold", cold);
    std::printf(",\n");
    print_stats("min_expansion", minexp);
    std::printf("\n}\n");
}

static void run_exact_dfs(const SymEnv& env, double time_cap_s, int n_threads) {
    auto t0 = std::chrono::steady_clock::now();
    Bitset5 D0 = make_D0();
    int n_canon = static_cast<int>(env.canon.size());

    // Build all top-level (oid1, c2_id) branches with exact B_5 + Stab(c1) symmetry breaking
    struct Branch {
        int oid1;
        int c1_id;
        int c2_id;
    };
    std::vector<Branch> branches;
    for (int oid1 = 0; oid1 < static_cast<int>(env.orbit_reps.size()); ++oid1) {
        int c1_id = env.orbit_rep_id[oid1];
        Bitset5 D1;
        update_diffset(D0, env.canon[c1_id], D1);
        auto c2_list = env.get_stab_c2_reps(oid1, D1);
        for (int c2_id : c2_list) {
            branches.push_back({oid1, c1_id, c2_id});
        }
    }
    // Sort branches descending by oid1 so high-oid1 branches (fewest remaining c3..c8!) finish first!
    // Wait: sorting by oid1 descending lets us completely exhaust many entire c1-orbits quickly!
    std::sort(branches.begin(), branches.end(), [](const Branch& a, const Branch& b) {
        if (a.oid1 != b.oid1) return a.oid1 > b.oid1;
        return a.c2_id > b.c2_id;
    });

    int n_branches = static_cast<int>(branches.size());
    std::atomic<int> next_br{0};
    std::atomic<int> completed_br{0};
    std::atomic<int> stop_flag{0};
    std::atomic<int> found_flag{0};

    struct ThreadStats {
        uint64_t nodes[8] = {0};
        int min_D[8];
        int max_free_7 = 0;
        std::vector<std::array<int, 5>> witness_13_8;
        ThreadStats() {
            for (int i = 0; i < 8; ++i) min_D[i] = N_SPACE + 1;
        }
    };
    std::vector<ThreadStats> tls(n_threads);

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        auto& st = tls[tid];
        Bitset5 D[8];
        std::vector<int> cand[8];
        for (int d = 0; d < 8; ++d) cand[d].reserve(n_canon);
        int path[8];

        auto check_time = [&]() -> bool {
            if (stop_flag.load(std::memory_order_relaxed)) return true;
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (dt >= time_cap_s) {
                stop_flag.store(1, std::memory_order_relaxed);
                return true;
            }
            return false;
        };

        // Recursive DFS from depth t (meaning c_1..c_{t-1} chosen, D[t-1] ready, cand[t] has valid candidates)
        auto dfs = [&](auto&& self, int t, int oid1) -> void {
            if (stop_flag.load(std::memory_order_relaxed)) return;
            if ((st.nodes[t - 1] & 4095ULL) == 0 && check_time()) return;

            const auto& cur_cand = cand[t];
            int nc = static_cast<int>(cur_cand.size());
            int need = 8 - t; // including current choice c_t, need (8 - t + 1) total?
            // Wait: at depth t we choose c_t, then need c_{t+1}..c_8 (8 - t more).
            if (nc < need + 1) return;

            auto& next_cand = cand[t + 1];
            for (int idx = 0; idx + need < nc; ++idx) {
                if (stop_flag.load(std::memory_order_relaxed)) return;
                int cid = cur_cand[idx];
                path[t] = cid;
                int sz = update_diffset(D[t - 1], env.canon[cid], D[t]);
                st.nodes[t]++;
                if (sz < st.min_D[t]) st.min_D[t] = sz;

                if (t == 7) {
                    int free7 = N_SPACE - sz;
                    if (free7 > st.max_free_7) st.max_free_7 = free7;
                    if (free7 > 0) {
                        // FOUND [13, 8]_7!
                        for (int j = 0; j < n_canon; ++j) {
                            if (!bitset_test(D[7], env.canon[j])) {
                                st.witness_13_8.clear();
                                for (int k = 1; k <= 7; ++k) {
                                    std::array<int, 5> col;
                                    for (int r = 0; r < 5; ++r) col[r] = env.canon[path[k]].v[r];
                                    st.witness_13_8.push_back(col);
                                }
                                std::array<int, 5> col8;
                                for (int r = 0; r < 5; ++r) col8[r] = env.canon[j].v[r];
                                st.witness_13_8.push_back(col8);
                                found_flag.store(1, std::memory_order_relaxed);
                                stop_flag.store(1, std::memory_order_relaxed);
                                return;
                            }
                        }
                    }
                    continue;
                }

                // Filter remaining candidates > idx
                next_cand.clear();
                for (int j = idx + 1; j < nc; ++j) {
                    int nid = cur_cand[j];
                    if (!bitset_test(D[t], env.canon[nid])) {
                        next_cand.push_back(nid);
                    }
                }
                if (static_cast<int>(next_cand.size()) >= need) {
                    self(self, t + 1, oid1);
                }
            }
        };

        while (!stop_flag.load(std::memory_order_relaxed)) {
            int bi = next_br.fetch_add(1, std::memory_order_relaxed);
            if (bi >= n_branches) break;
            const auto& br = branches[bi];
            path[1] = br.c1_id;
            path[2] = br.c2_id;
            int sz1 = update_diffset(D0, env.canon[br.c1_id], D[1]);
            st.nodes[1]++;
            if (sz1 < st.min_D[1]) st.min_D[1] = sz1;
            int sz2 = update_diffset(D[1], env.canon[br.c2_id], D[2]);
            st.nodes[2]++;
            if (sz2 < st.min_D[2]) st.min_D[2] = sz2;

            cand[3].clear();
            for (int cid = br.c2_id + 1; cid < n_canon; ++cid) {
                if (env.canon[cid].orbit_id < br.oid1) continue;
                if (cid == br.c1_id) continue;
                if (!bitset_test(D[2], env.canon[cid])) {
                    cand[3].push_back(cid);
                }
            }
            if (static_cast<int>(cand[3].size()) >= 6) {
                dfs(dfs, 3, br.oid1);
            }
            if (!stop_flag.load(std::memory_order_relaxed)) {
                completed_br.fetch_add(1, std::memory_order_relaxed);
            }
        }
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    uint64_t tot_nodes[8] = {0};
    int glob_min_D[8];
    for (int i = 0; i < 8; ++i) glob_min_D[i] = N_SPACE + 1;
    int glob_max_free_7 = 0;
    std::vector<std::array<int, 5>> w13;
    for (int tid = 0; tid < n_threads; ++tid) {
        for (int d = 1; d <= 7; ++d) {
            tot_nodes[d] += tls[tid].nodes[d];
            if (tls[tid].min_D[d] < glob_min_D[d]) glob_min_D[d] = tls[tid].min_D[d];
        }
        if (tls[tid].max_free_7 > glob_max_free_7) glob_max_free_7 = tls[tid].max_free_7;
        if (w13.empty() && !tls[tid].witness_13_8.empty()) w13 = tls[tid].witness_13_8;
    }

    bool exhaustive = (completed_br.load() == n_branches) && !found_flag.load();
    bool verified_13_8 = !w13.empty() && verify_edge_free_bruteforce(w13);

    std::printf("{\n");
    std::printf("  \"mode\": \"exact_dfs\",\n");
    std::printf("  \"elapsed_s\": %.3f,\n", elapsed);
    std::printf("  \"time_cap_s\": %.1f,\n", time_cap_s);
    std::printf("  \"n_c1_orbits\": %zu,\n", env.orbit_reps.size());
    std::printf("  \"total_top_branches\": %d,\n", n_branches);
    std::printf("  \"completed_top_branches\": %d,\n", completed_br.load());
    std::printf("  \"branch_coverage_frac\": %.6f,\n", n_branches ? double(completed_br.load()) / n_branches : 0.0);
    std::printf("  \"exhaustive_unsat_dmax_12\": %s,\n", exhaustive ? "true" : "false");
    std::printf("  \"found_13_8\": %s,\n", found_flag.load() ? "true" : "false");
    std::printf("  \"verified_13_8\": %s,\n", verified_13_8 ? "true" : "false");
    std::printf("  \"max_free_after_7\": %d,\n", glob_max_free_7);
    std::printf("  \"witness_13_8\": ");
    print_witness_json(w13);
    std::printf(",\n");
    std::printf("  \"depth_stats\": [\n");
    for (int d = 1; d <= 7; ++d) {
        int md = (glob_min_D[d] <= N_SPACE) ? glob_min_D[d] : -1;
        std::printf("    {\"t\": %d, \"nodes\": %llu, \"min_D\": %d, \"max_free\": %d}%s\n",
                    d, static_cast<unsigned long long>(tot_nodes[d]), md,
                    (md >= 0 ? N_SPACE - md : -1), (d < 7 ? "," : ""));
    }
    std::printf("  ]\n");
    std::printf("}\n");
}

} // namespace

int main(int argc, char** argv) {
    init_tables();
    SymEnv env;
    env.init();

    std::string mode = (argc >= 2) ? argv[1] : "calibrate";
    int n_threads = 14;
    if (mode == "calibrate") {
        int n_cold = (argc >= 3) ? std::atoi(argv[2]) : 10000;
        int n_minexp = (argc >= 4) ? std::atoi(argv[3]) : 2000;
        if (argc >= 5) n_threads = std::atoi(argv[4]);
        run_calibrate(env, n_cold, n_minexp, n_threads);
    } else if (mode == "exact_dfs") {
        double cap = (argc >= 3) ? std::atof(argv[2]) : 145.0;
        if (argc >= 4) n_threads = std::atoi(argv[3]);
        run_exact_dfs(env, cap, n_threads);
    } else {
        std::fprintf(stderr, "Usage: %s [calibrate n_cold n_minexp n_threads | exact_dfs cap_s n_threads]\n", argv[0]);
        return 1;
    }
    return 0;
}
