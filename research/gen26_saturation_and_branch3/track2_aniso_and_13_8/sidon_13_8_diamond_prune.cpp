// Gen 26 Track 2 — Exact [13, 8]_7 Sidon / Subset-Sum-Distinct Solver with
// 100% Lossless Arithmetic-Diamond Pruning (Depth-5 |F_5| >= 20 & Depth-6 Zero-Branching Diamond Check)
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

static uint64_t MASK_LO[7];
static uint64_t MASK_HI[7];
static uint16_t ADD343[N_OUTER][N_OUTER];
static uint16_t SUB343[N_OUTER][N_OUTER];
static uint8_t ADD7[7][7];
static uint8_t SUB7[7][7];

struct Bitset5 {
    alignas(64) uint64_t w[N_OUTER];
};

static inline void init_tables() {
    for (int a = 0; a < 7; ++a) {
        for (int b = 0; b < 7; ++b) {
            ADD7[a][b] = static_cast<uint8_t>((a + b) % 7);
            SUB7[a][b] = static_cast<uint8_t>((a + 7 - b) % 7);
        }
    }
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

// Fast O(1) diamond check: tests whether BOTH (u + v) and (u - v) are NOT in D!
static inline bool is_diamond_pair(const Bitset5& D, const Vec5& u, const Vec5& v) {
    uint16_t o_sum = ADD343[u.outer_pos][v.outer_pos];
    int b_sum = 7 * ADD7[u.c3_pos][v.c3_pos] + ADD7[u.c4_pos][v.c4_pos];
    if ((D.w[o_sum] >> b_sum) & 1ULL) return false;
    uint16_t o_dif = SUB343[u.outer_pos][v.outer_pos];
    int b_dif = 7 * SUB7[u.c3_pos][v.c3_pos] + SUB7[u.c4_pos][v.c4_pos];
    return (((D.w[o_dif] >> b_dif) & 1ULL) == 0);
}

// dst = src | (src + c) | (src - c), returns popcount(dst)
static inline int update_diffset(const Bitset5& src, const Vec5& c, Bitset5& dst) {
    const uint16_t* add_row = ADD343[c.outer_pos];
    const uint16_t* sub_row = ADD343[c.outer_neg];
    const int c3p = c.c3_pos, c4p = c.c4_pos;
    const int c3n = c.c3_neg, c4n = c.c4_neg;
    int cnt = 0;
    for (int o = 0; o < N_OUTER; ++o) {
        uint64_t v = src.w[o]
                   | shift49(src.w[sub_row[o]], c3p, c4p)
                   | shift49(src.w[add_row[o]], c3n, c4n);
        dst.w[o] = v;
        cnt += __builtin_popcountll(v);
    }
    return cnt;
}

static bool verify_edge_free_bruteforce(const std::vector<std::array<int, 5>>& cols) {
    int t = static_cast<int>(cols.size());
    int total = 1 << (5 + t);
    std::vector<uint8_t> seen(N_SPACE, 0);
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

    std::vector<int> get_stab_c2_reps(int oid1, const Bitset5& D1) const {
        const auto& rep1 = orbit_reps[oid1];
        struct Elem { int p_idx; uint8_t smask; };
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
                if (img_id < c2.id) { is_min = false; break; }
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

// ==============================================================================
// Mode 1: Bit-Exact Self-Test Gate (50,000 random depth-6 states + synthetic edge cases)
// ==============================================================================
static void run_selftest(const SymEnv& env, int n_tests, int n_threads) {
    auto t0 = std::chrono::steady_clock::now();
    Bitset5 D0 = make_D0();
    int n_canon = static_cast<int>(env.canon.size());

    // Synthetic adversarial test 1: collinear (v, 2v) completion with |F_6| == 6!
    // Construct a synthetic symmetric bitset D_syn where ONLY {+-v, +-2v, +-3v} are free (|F_6| = 6).
    int syn_collinear_naive = 0, syn_collinear_diamond = 0;
    {
        Bitset5 D_syn;
        for (int o = 0; o < N_OUTER; ++o) D_syn.w[o] = MASK49;
        int8_t v[5] = {2, 0, 0, 0, 0};
        for (int mult = 1; mult <= 6; ++mult) {
            int8_t mv[5];
            for (int i = 0; i < 5; ++i) mv[i] = static_cast<int8_t>((mult * v[i]) % 7);
            int o = mv[0] * 49 + mv[1] * 7 + mv[2];
            int b = 7 * mv[3] + mv[4];
            D_syn.w[o] &= ~(1ULL << b);
        }
        std::vector<int> f_ids;
        for (int i = 0; i < n_canon; ++i) {
            if (!bitset_test(D_syn, env.canon[i])) f_ids.push_back(i);
        }
        // f_ids has size 3 (|F_6| = 6)
        Bitset5 D7;
        for (int cid : f_ids) {
            if (update_diffset(D_syn, env.canon[cid], D7) < N_SPACE) {
                syn_collinear_naive = 1;
                break;
            }
        }
        for (size_t i = 0; i < f_ids.size() && !syn_collinear_diamond; ++i) {
            for (size_t j = i + 1; j < f_ids.size(); ++j) {
                if (is_diamond_pair(D_syn, env.canon[f_ids[i]], env.canon[f_ids[j]])) {
                    syn_collinear_diamond = 1;
                    break;
                }
            }
        }
    }

    // Synthetic adversarial test 2: independent diamond (u, v) with |F_6| == 8!
    int syn_indep_naive = 0, syn_indep_diamond = 0;
    {
        Bitset5 D_syn;
        for (int o = 0; o < N_OUTER; ++o) D_syn.w[o] = MASK49;
        int8_t u[5] = {2, 0, 0, 0, 0};
        int8_t v[5] = {0, 2, 0, 0, 0};
        for (int a : {0, 1, 6}) {
            for (int b : {0, 1, 6}) {
                if (a == 0 && b == 0) continue;
                int8_t w[5];
                for (int i = 0; i < 5; ++i) w[i] = static_cast<int8_t>((a * u[i] + b * v[i]) % 7);
                int o = w[0] * 49 + w[1] * 7 + w[2];
                int bp = 7 * w[3] + w[4];
                D_syn.w[o] &= ~(1ULL << bp);
            }
        }
        std::vector<int> f_ids;
        for (int i = 0; i < n_canon; ++i) {
            if (!bitset_test(D_syn, env.canon[i])) f_ids.push_back(i);
        }
        Bitset5 D7;
        for (int cid : f_ids) {
            if (update_diffset(D_syn, env.canon[cid], D7) < N_SPACE) {
                syn_indep_naive = 1;
                break;
            }
        }
        for (size_t i = 0; i < f_ids.size() && !syn_indep_diamond; ++i) {
            for (size_t j = i + 1; j < f_ids.size(); ++j) {
                if (is_diamond_pair(D_syn, env.canon[f_ids[i]], env.canon[f_ids[j]])) {
                    syn_indep_diamond = 1;
                    break;
                }
            }
        }
    }

    // Random 50,000 depth-6 states: compare Naive D_7 expansion vs Diamond Check on F_6
    std::atomic<int> done_cnt{0};
    std::atomic<int> mismatches{0};
    std::atomic<int> naive_pos{0};
    std::atomic<int> diamond_pos{0};
    std::atomic<int> max_f6_seen{0};
    std::atomic<int> min_f5_seen{N_SPACE};
    std::atomic<int> f6_ge_6_cnt{0};
    std::atomic<int> f6_ge_8_cnt{0};

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20261209ULL + 1000003ULL * static_cast<uint64_t>(tid + 1));
        Bitset5 D[8];
        std::vector<int> avail;
        avail.reserve(n_canon);

        while (true) {
            int my_idx = done_cnt.fetch_add(1, std::memory_order_relaxed);
            if (my_idx >= n_tests) break;

            // Generate a valid random depth-6 state (c_1..c_6)
            int sz5 = 0, sz6 = 0;
            while (true) {
                D[0] = D0;
                bool ok = true;
                for (int t = 1; t <= 6; ++t) {
                    avail.clear();
                    for (int i = 0; i < n_canon; ++i) {
                        if (!bitset_test(D[t - 1], env.canon[i])) avail.push_back(i);
                    }
                    if (avail.empty()) { ok = false; break; }
                    int pick = avail[rng() % avail.size()];
                    int sz = update_diffset(D[t - 1], env.canon[pick], D[t]);
                    if (t == 5) sz5 = sz;
                    if (t == 6) sz6 = sz;
                }
                if (ok) break;
            }
            int f5 = N_SPACE - sz5;
            int f6 = N_SPACE - sz6;
            // Track extremes
            int prev_f6 = max_f6_seen.load(std::memory_order_relaxed);
            while (f6 > prev_f6 && !max_f6_seen.compare_exchange_weak(prev_f6, f6)) {}
            int prev_f5 = min_f5_seen.load(std::memory_order_relaxed);
            while (f5 < prev_f5 && !min_f5_seen.compare_exchange_weak(prev_f5, f5)) {}
            if (f6 >= 6) f6_ge_6_cnt.fetch_add(1, std::memory_order_relaxed);
            if (f6 >= 8) f6_ge_8_cnt.fetch_add(1, std::memory_order_relaxed);

            // Collect F_6 canonical vectors
            avail.clear();
            for (int i = 0; i < n_canon; ++i) {
                if (!bitset_test(D[6], env.canon[i])) avail.push_back(i);
            }

            // Method A: Gen 25 naive D_7 expansion
            bool res_naive = false;
            for (int cid : avail) {
                int sz7 = update_diffset(D[6], env.canon[cid], D[7]);
                if (sz7 < N_SPACE) {
                    res_naive = true;
                    break;
                }
            }

            // Method B: Lossless Arithmetic-Diamond Check on F_6
            bool res_diamond = false;
            if (f6 >= 6) {
                for (size_t i = 0; i < avail.size() && !res_diamond; ++i) {
                    for (size_t j = i + 1; j < avail.size(); ++j) {
                        if (is_diamond_pair(D[6], env.canon[avail[i]], env.canon[avail[j]])) {
                            res_diamond = true;
                            break;
                        }
                    }
                }
            }

            if (res_naive) naive_pos.fetch_add(1, std::memory_order_relaxed);
            if (res_diamond) diamond_pos.fetch_add(1, std::memory_order_relaxed);
            if (res_naive != res_diamond) mismatches.fetch_add(1, std::memory_order_relaxed);
        }
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    bool syn_ok = (syn_collinear_naive == 1 && syn_collinear_diamond == 1 &&
                   syn_indep_naive == 1 && syn_indep_diamond == 1);
    std::printf("{\n");
    std::printf("  \"mode\": \"selftest\",\n");
    std::printf("  \"elapsed_s\": %.3f,\n", elapsed);
    std::printf("  \"n_random_depth6_tested\": %d,\n", n_tests);
    std::printf("  \"discrepancies\": %d,\n", mismatches.load());
    std::printf("  \"naive_positive_hits\": %d,\n", naive_pos.load());
    std::printf("  \"diamond_positive_hits\": %d,\n", diamond_pos.load());
    std::printf("  \"synthetic_collinear_f6_eq_6_naive\": %d,\n", syn_collinear_naive);
    std::printf("  \"synthetic_collinear_f6_eq_6_diamond\": %d,\n", syn_collinear_diamond);
    std::printf("  \"synthetic_indep_f6_eq_8_naive\": %d,\n", syn_indep_naive);
    std::printf("  \"synthetic_indep_f6_eq_8_diamond\": %d,\n", syn_indep_diamond);
    std::printf("  \"synthetic_all_pass\": %s,\n", syn_ok ? "true" : "false");
    std::printf("  \"random_max_F6_seen\": %d,\n", max_f6_seen.load());
    std::printf("  \"random_min_F5_seen\": %d,\n", min_f5_seen.load());
    std::printf("  \"random_F6_ge_6_count\": %d,\n", f6_ge_6_cnt.load());
    std::printf("  \"random_F6_ge_8_count\": %d,\n", f6_ge_8_cnt.load());
    std::printf("  \"exact_lossless_F6_threshold\": 6,\n");
    std::printf("  \"exact_lossless_F5_threshold\": 20\n");
    std::printf("}\n");
}

// ==============================================================================
// Mode 2: Exact Symmetry-Broken DFS with 100% Lossless Arithmetic-Diamond Pruning
// ==============================================================================
static void run_exact_dfs_diamond(const SymEnv& env, double time_cap_s, int n_threads) {
    auto t0 = std::chrono::steady_clock::now();
    Bitset5 D0 = make_D0();
    int n_canon = static_cast<int>(env.canon.size());

    struct Branch { int oid1; int c1_id; int c2_id; };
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
        uint64_t nodes[7] = {0}; // depths 1..6 (depth 7 eliminated by diamond check!)
        uint64_t pruned_d5_lt20 = 0;
        uint64_t d5_between_20_25 = 0;
        uint64_t pruned_d6_lt6 = 0;
        uint64_t d6_diamond_checks = 0;
        uint64_t d6_pairs_tested = 0;
        int min_D[7];
        int max_free_6 = 0;
        std::vector<std::array<int, 5>> witness_13_8;
        ThreadStats() {
            for (int i = 0; i < 7; ++i) min_D[i] = N_SPACE + 1;
        }
    };
    std::vector<ThreadStats> tls(n_threads);

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        auto& st = tls[tid];
        Bitset5 D[7]; // D[0]..D[6] only! Never need D[7]!
        std::vector<int> cand[8];
        for (int d = 0; d < 8; ++d) cand[d].reserve(n_canon);
        int path[7];

        auto check_time = [&]() -> bool {
            if (stop_flag.load(std::memory_order_relaxed)) return true;
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (dt >= time_cap_s) {
                stop_flag.store(1, std::memory_order_relaxed);
                return true;
            }
            return false;
        };

        auto dfs = [&](auto&& self, int t) -> void {
            if (stop_flag.load(std::memory_order_relaxed)) return;
            if ((st.nodes[t - 1] & 4095ULL) == 0 && check_time()) return;

            const auto& cur_cand = cand[t];
            int nc = static_cast<int>(cur_cand.size());
            int need = 8 - t; // need c_{t+1}..c_8 after choosing c_t
            if (nc < need + 1) return;

            auto& next_cand = cand[t + 1];
            for (int idx = 0; idx + need < nc; ++idx) {
                if (stop_flag.load(std::memory_order_relaxed)) return;
                int cid = cur_cand[idx];
                path[t] = cid;
                int sz = update_diffset(D[t - 1], env.canon[cid], D[t]);
                st.nodes[t]++;
                if (sz < st.min_D[t]) st.min_D[t] = sz;

                if (t == 5) {
                    int free5 = N_SPACE - sz;
                    if (free5 < 20) {
                        st.pruned_d5_lt20++;
                        continue;
                    }
                    if (free5 < 26) {
                        st.d5_between_20_25++;
                    }
                }

                if (t == 6) {
                    int free6 = N_SPACE - sz;
                    if (free6 > st.max_free_6) st.max_free_6 = free6;
                    if (free6 < 6) {
                        st.pruned_d6_lt6++;
                        continue;
                    }
                    // Collect remaining candidates > idx in F_6
                    next_cand.clear();
                    for (int j = idx + 1; j < nc; ++j) {
                        int nid = cur_cand[j];
                        if (!bitset_test(D[6], env.canon[nid])) {
                            next_cand.push_back(nid);
                        }
                    }
                    int n7 = static_cast<int>(next_cand.size());
                    if (n7 < 2) continue;

                    // Zero-branching Arithmetic-Diamond check directly on D[6]!
                    st.d6_diamond_checks++;
                    for (int a = 0; a < n7; ++a) {
                        const Vec5& u = env.canon[next_cand[a]];
                        for (int b = a + 1; b < n7; ++b) {
                            st.d6_pairs_tested++;
                            const Vec5& v = env.canon[next_cand[b]];
                            if (is_diamond_pair(D[6], u, v)) {
                                // FOUND [13, 8]_7!
                                st.witness_13_8.clear();
                                for (int k = 1; k <= 6; ++k) {
                                    std::array<int, 5> col;
                                    for (int r = 0; r < 5; ++r) col[r] = env.canon[path[k]].v[r];
                                    st.witness_13_8.push_back(col);
                                }
                                std::array<int, 5> c7, c8;
                                for (int r = 0; r < 5; ++r) { c7[r] = u.v[r]; c8[r] = v.v[r]; }
                                st.witness_13_8.push_back(c7);
                                st.witness_13_8.push_back(c8);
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
                    self(self, t + 1);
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
                dfs(dfs, 3);
            }
            if (!stop_flag.load(std::memory_order_relaxed)) {
                completed_br.fetch_add(1, std::memory_order_relaxed);
            }
        }
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    uint64_t tot_nodes[7] = {0};
    uint64_t tot_p5 = 0, tot_d5_20_25 = 0, tot_p6 = 0, tot_d6_chk = 0, tot_d6_pairs = 0;
    int glob_min_D[7];
    for (int i = 0; i < 7; ++i) glob_min_D[i] = N_SPACE + 1;
    int glob_max_free_6 = 0;
    std::vector<std::array<int, 5>> w13;
    for (int tid = 0; tid < n_threads; ++tid) {
        for (int d = 1; d <= 6; ++d) {
            tot_nodes[d] += tls[tid].nodes[d];
            if (tls[tid].min_D[d] < glob_min_D[d]) glob_min_D[d] = tls[tid].min_D[d];
        }
        tot_p5 += tls[tid].pruned_d5_lt20;
        tot_d5_20_25 += tls[tid].d5_between_20_25;
        tot_p6 += tls[tid].pruned_d6_lt6;
        tot_d6_chk += tls[tid].d6_diamond_checks;
        tot_d6_pairs += tls[tid].d6_pairs_tested;
        if (tls[tid].max_free_6 > glob_max_free_6) glob_max_free_6 = tls[tid].max_free_6;
        if (w13.empty() && !tls[tid].witness_13_8.empty()) w13 = tls[tid].witness_13_8;
    }

    bool exhaustive = (completed_br.load() == n_branches) && !found_flag.load();
    bool verified_13_8 = !w13.empty() && verify_edge_free_bruteforce(w13);

    std::printf("{\n");
    std::printf("  \"mode\": \"exact_dfs_diamond\",\n");
    std::printf("  \"elapsed_s\": %.3f,\n", elapsed);
    std::printf("  \"time_cap_s\": %.1f,\n", time_cap_s);
    std::printf("  \"n_c1_orbits\": %zu,\n", env.orbit_reps.size());
    std::printf("  \"total_top_branches\": %d,\n", n_branches);
    std::printf("  \"completed_top_branches\": %d,\n", completed_br.load());
    std::printf("  \"branch_coverage_frac\": %.6f,\n", n_branches ? double(completed_br.load()) / n_branches : 0.0);
    std::printf("  \"exhaustive_unsat_dmax_12\": %s,\n", exhaustive ? "true" : "false");
    std::printf("  \"found_13_8\": %s,\n", found_flag.load() ? "true" : "false");
    std::printf("  \"verified_13_8\": %s,\n", verified_13_8 ? "true" : "false");
    std::printf("  \"max_F6_seen\": %d,\n", glob_max_free_6);
    std::printf("  \"pruned_d5_F5_lt_20\": %llu,\n", static_cast<unsigned long long>(tot_p5));
    std::printf("  \"d5_F5_in_20_25\": %llu,\n", static_cast<unsigned long long>(tot_d5_20_25));
    std::printf("  \"pruned_d6_F6_lt_6\": %llu,\n", static_cast<unsigned long long>(tot_p6));
    std::printf("  \"d6_diamond_checks\": %llu,\n", static_cast<unsigned long long>(tot_d6_chk));
    std::printf("  \"d6_pairs_tested\": %llu,\n", static_cast<unsigned long long>(tot_d6_pairs));
    std::printf("  \"witness_13_8\": ");
    print_witness_json(w13);
    std::printf(",\n");
    std::printf("  \"depth_stats\": [\n");
    for (int d = 1; d <= 6; ++d) {
        int md = (glob_min_D[d] <= N_SPACE) ? glob_min_D[d] : -1;
        std::printf("    {\"t\": %d, \"nodes\": %llu, \"min_D\": %d, \"max_free\": %d}%s\n",
                    d, static_cast<unsigned long long>(tot_nodes[d]), md,
                    (md >= 0 ? N_SPACE - md : -1), (d < 6 ? "," : ""));
    }
    std::printf("  ]\n");
    std::printf("}\n");
}

} // namespace

int main(int argc, char** argv) {
    init_tables();
    SymEnv env;
    env.init();

    std::string mode = (argc >= 2) ? argv[1] : "selftest";
    int n_threads = 14;
    if (mode == "selftest") {
        int n_tests = (argc >= 3) ? std::atoi(argv[2]) : 50000;
        if (argc >= 4) n_threads = std::atoi(argv[3]);
        run_selftest(env, n_tests, n_threads);
    } else if (mode == "exact_dfs") {
        double cap = (argc >= 3) ? std::atof(argv[2]) : 240.0;
        if (argc >= 4) n_threads = std::atoi(argv[3]);
        run_exact_dfs_diamond(env, cap, n_threads);
    } else {
        std::fprintf(stderr, "Usage: %s [selftest n_tests n_threads | exact_dfs cap_s n_threads]\n", argv[0]);
        return 1;
    }
    return 0;
}
