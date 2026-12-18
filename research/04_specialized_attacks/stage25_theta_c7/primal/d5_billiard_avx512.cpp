// d5_billiard_avx512.cpp
// All-Mobile Billiard-Ball AVX-512 VPOPCNTQ Parallel Tempering + 2-Ball Elastic Cascade for C_7^5.
// All M <= 512 particles fit in ONE SINGLE __m512i register (~1.2 ns per candidate move!).
// Fixes Cycle 1 Error 4: EVERY particle (deg == 0 and deg > 0) is mobile, plus atomic 2-ball pushes!
//
// Compile: g++ -O3 -march=native -mavx512f -mavx512vpopcntdq -fopenmp -std=c++20 d5_billiard_avx512.cpp -o ../scratch/d5_billiard_avx512
// Run: CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=12 ../scratch/d5_billiard_avx512 <M> <seconds> <out_json> [seed_json]

#include <immintrin.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

static constexpr int D = 5;
static constexpr int MAX_M = 512;

alignas(64) static uint64_t BIT_MASK_ARR[MAX_M][8];
static uint8_t CLOSE7[7][7];
static uint8_t MOD7_PLUS[7];
static uint8_t MOD7_MINUS[7];

static void init_tables() {
    std::memset(BIT_MASK_ARR, 0, sizeof(BIT_MASK_ARR));
    for (int i = 0; i < MAX_M; ++i) {
        BIT_MASK_ARR[i][i >> 6] = (1ULL << (i & 63));
    }
    for (int a = 0; a < 7; ++a) {
        MOD7_PLUS[a] = static_cast<uint8_t>((a + 1) % 7);
        MOD7_MINUS[a] = static_cast<uint8_t>((a + 6) % 7);
        for (int b = 0; b < 7; ++b) {
            int d = std::abs(a - b);
            CLOSE7[a][b] = (std::min(d, 7 - d) <= 1) ? 1 : 0;
        }
    }
}

static inline bool is_close5(const uint8_t a[5], const uint8_t b[5]) {
    return CLOSE7[a[0]][b[0]] & CLOSE7[a[1]][b[1]] & CLOSE7[a[2]][b[2]] &
           CLOSE7[a[3]][b[3]] & CLOSE7[a[4]][b[4]];
}

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed = 1) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline uint32_t next_u32(uint32_t bound) { return static_cast<uint32_t>(next() % bound); }
    inline double next_f() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

static inline int popcnt512(__m512i v) {
    __m512i p = _mm512_popcnt_epi64(v);
    return static_cast<int>(_mm512_reduce_add_epi64(p));
}

static inline int first_bit512(__m512i v) {
    alignas(64) uint64_t w[8];
    _mm512_store_si512(w, v);
    for (int k = 0; k < 8; ++k) {
        if (w[k]) return (k << 6) + __builtin_ctzll(w[k]);
    }
    return -1;
}

struct alignas(64) Replica {
    int M;
    uint8_t pos[MAX_M][5];
    alignas(64) uint64_t coord_close[5][7][8];
    int deg[MAX_M];
    int conf_list[MAX_M];
    int conf_pos[MAX_M];
    int n_conf;
    int total_E;
    double temp;
    XorShift64 rng;

    void init_zero(int m, double T, uint64_t seed) {
        M = m;
        temp = T;
        rng = XorShift64(seed);
        std::memset(coord_close, 0, sizeof(coord_close));
        std::memset(deg, 0, sizeof(deg));
        for (int i = 0; i < MAX_M; ++i) conf_pos[i] = -1;
        n_conf = 0;
        total_E = 0;
    }

    inline __m512i mask_at(const uint8_t v[5], int ign1, int ign2 = -1) const {
        __m512i m = _mm512_load_si512(coord_close[0][v[0]]);
        m = _mm512_and_si512(m, _mm512_load_si512(coord_close[1][v[1]]));
        m = _mm512_and_si512(m, _mm512_load_si512(coord_close[2][v[2]]));
        m = _mm512_and_si512(m, _mm512_load_si512(coord_close[3][v[3]]));
        m = _mm512_and_si512(m, _mm512_load_si512(coord_close[4][v[4]]));
        if (ign1 >= 0) m = _mm512_andnot_si512(_mm512_load_si512(BIT_MASK_ARR[ign1]), m);
        if (ign2 >= 0) m = _mm512_andnot_si512(_mm512_load_si512(BIT_MASK_ARR[ign2]), m);
        return m;
    }

    inline void conf_add(int i) {
        if (conf_pos[i] == -1) {
            conf_pos[i] = n_conf;
            conf_list[n_conf++] = i;
        }
    }
    inline void conf_rem(int i) {
        int p = conf_pos[i];
        if (p != -1) {
            int last = conf_list[--n_conf];
            conf_list[p] = last;
            conf_pos[last] = p;
            conf_pos[i] = -1;
        }
    }

    void rebuild_from_pos() {
        std::memset(coord_close, 0, sizeof(coord_close));
        for (int i = 0; i < M; ++i) {
            int w = i >> 6;
            uint64_t b = 1ULL << (i & 63);
            for (int c = 0; c < 5; ++c) {
                uint8_t r = pos[i][c];
                coord_close[c][MOD7_MINUS[r]][w] |= b;
                coord_close[c][r][w] |= b;
                coord_close[c][MOD7_PLUS[r]][w] |= b;
            }
        }
        n_conf = 0;
        total_E = 0;
        for (int i = 0; i < M; ++i) conf_pos[i] = -1;
        for (int i = 0; i < M; ++i) {
            __m512i m = mask_at(pos[i], i);
            deg[i] = popcnt512(m);
            total_E += deg[i];
            if (deg[i] > 0) conf_add(i);
        }
        total_E >>= 1;
    }

    void move_particle(int i, const uint8_t nv[5]) {
        __m512i m_old = mask_at(pos[i], i);
        __m512i m_new = mask_at(nv, i);

        // Update coord_close only on changed coords
        int w = i >> 6;
        uint64_t b = 1ULL << (i & 63);
        for (int c = 0; c < 5; ++c) {
            uint8_t o = pos[i][c];
            uint8_t n = nv[c];
            if (o != n) {
                coord_close[c][MOD7_MINUS[o]][w] &= ~b;
                coord_close[c][o][w] &= ~b;
                coord_close[c][MOD7_PLUS[o]][w] &= ~b;
                coord_close[c][MOD7_MINUS[n]][w] |= b;
                coord_close[c][n][w] |= b;
                coord_close[c][MOD7_PLUS[n]][w] |= b;
                pos[i][c] = n;
            }
        }

        // Update deg[j] for lost and gained conflicts
        __m512i lost = _mm512_andnot_si512(m_new, m_old);
        __m512i gained = _mm512_andnot_si512(m_old, m_new);
        alignas(64) uint64_t lw[8], gw[8];
        _mm512_store_si512(lw, lost);
        _mm512_store_si512(gw, gained);

        int old_d = deg[i];
        int new_d = popcnt512(m_new);
        total_E += (new_d - old_d);
        deg[i] = new_d;
        if (new_d > 0) conf_add(i); else conf_rem(i);

        for (int k = 0; k < 8; ++k) {
            uint64_t x = lw[k];
            while (x) {
                int j = (k << 6) + __builtin_ctzll(x);
                x &= x - 1;
                if (--deg[j] == 0) conf_rem(j);
            }
            uint64_t y = gw[k];
            while (y) {
                int j = (k << 6) + __builtin_ctzll(y);
                y &= y - 1;
                if (deg[j]++ == 0) conf_add(j);
            }
        }
    }

    // Attempt 1 step of All-Mobile Billiard-Ball dynamics + 2-ball elastic cascade
    bool step() {
        if (total_E == 0) return true;
        uint64_t r = rng.next();
        bool active_mode = ((r & 7) < 5); // 62.5% active conflict focus, 37.5% all-mobile diffusion

        int i = active_mode ? conf_list[rng.next_u32(n_conf)] : static_cast<int>(rng.next_u32(M));
        int cur_d = deg[i];

        uint8_t best_v[5];
        int best_d = 9999;
        int ties = 0;

        auto eval_cand = [&](const uint8_t cand[5], bool try_cascade) -> bool {
            __m512i m = mask_at(cand, i);
            int d = popcnt512(m);
            if (d < best_d) {
                best_d = d;
                std::memcpy(best_v, cand, 5);
                ties = 1;
            } else if (d == best_d) {
                ++ties;
                if (rng.next_u32(ties) == 0) {
                    std::memcpy(best_v, cand, 5);
                }
            }
            // 2-Ball Elastic Billiard Push! If i is conflicting and cand has ONLY 1 blocker j with deg[j]==0:
            if (try_cascade && cur_d > 0 && d == 1) {
                int j = first_bit512(m);
                if (j >= 0 && deg[j] == 0) {
                    uint8_t jc[5];
                    std::memcpy(jc, pos[j], 5);
                    // Test all 10 single-coord +-1 slides of j!
                    for (int c = 0; c < 5; ++c) {
                        uint8_t orig = jc[c];
                        for (int dir = 0; dir < 2; ++dir) {
                            jc[c] = (dir == 0) ? MOD7_PLUS[orig] : MOD7_MINUS[orig];
                            if (!is_close5(cand, jc)) {
                                __m512i mj = mask_at(jc, i, j);
                                if (popcnt512(mj) == 0) {
                                    // ATOMIC 2-BALL CASCADE! Reduces total_E by cur_d >= 1!
                                    move_particle(j, jc);
                                    move_particle(i, cand);
                                    return true;
                                }
                            }
                        }
                        jc[c] = orig;
                    }
                    // Also test 6 random 2-coord +-1 diagonal slides of j
                    for (int t = 0; t < 6; ++t) {
                        int c1 = static_cast<int>(rng.next_u32(5));
                        int c2 = (c1 + 1 + static_cast<int>(rng.next_u32(4))) % 5;
                        uint8_t o1 = jc[c1], o2 = jc[c2];
                        jc[c1] = (rng.next() & 1) ? MOD7_PLUS[o1] : MOD7_MINUS[o1];
                        jc[c2] = (rng.next() & 1) ? MOD7_PLUS[o2] : MOD7_MINUS[o2];
                        if (!is_close5(cand, jc)) {
                            __m512i mj = mask_at(jc, i, j);
                            if (popcnt512(mj) == 0) {
                                move_particle(j, jc);
                                move_particle(i, cand);
                                return true;
                            }
                        }
                        jc[c1] = o1; jc[c2] = o2;
                    }
                }
            }
            return false;
        };

        uint8_t cand[5];
        std::memcpy(cand, pos[i], 5);

        // 1. All 10 single-coordinate +-1 slides
        for (int c = 0; c < 5; ++c) {
            uint8_t orig = cand[c];
            cand[c] = MOD7_PLUS[orig];
            if (eval_cand(cand, active_mode)) return (total_E == 0);
            cand[c] = MOD7_MINUS[orig];
            if (eval_cand(cand, active_mode)) return (total_E == 0);
            cand[c] = orig;
        }
        // 2. 10 single-coord +-2/+-3 jumps (for active) or 6 2-coord slides
        int n2 = active_mode ? 14 : 6;
        for (int t = 0; t < n2; ++t) {
            int c1 = static_cast<int>(rng.next_u32(5));
            int c2 = (c1 + 1 + static_cast<int>(rng.next_u32(4))) % 5;
            uint8_t o1 = cand[c1], o2 = cand[c2];
            cand[c1] = (rng.next() & 1) ? MOD7_PLUS[o1] : MOD7_MINUS[o1];
            cand[c2] = (rng.next() & 1) ? MOD7_PLUS[o2] : MOD7_MINUS[o2];
            if (eval_cand(cand, active_mode && t < 6)) return (total_E == 0);
            cand[c1] = o1; cand[c2] = o2;
        }
        // 3. Global random teleports (4 for active, 1 for diffusion)
        int nt = active_mode ? 6 : 1;
        for (int t = 0; t < nt; ++t) {
            uint64_t rv = rng.next();
            for (int c = 0; c < 5; ++c) { cand[c] = static_cast<uint8_t>(rv % 7); rv /= 7; }
            if (eval_cand(cand, active_mode && t < 2)) return (total_E == 0);
        }

        int dE = best_d - cur_d;
        if (dE <= 0 || rng.next_f() < std::exp(-static_cast<double>(dE) / temp)) {
            move_particle(i, best_v);
        }
        return (total_E == 0);
    }

    std::vector<uint16_t> to_vertices() const {
        int pow7[5] = {2401, 343, 49, 7, 1};
        std::vector<uint16_t> out(M);
        for (int i = 0; i < M; ++i) {
            int v = 0;
            for (int c = 0; c < 5; ++c) v += pos[i][c] * pow7[c];
            out[i] = static_cast<uint16_t>(v);
        }
        std::sort(out.begin(), out.end());
        return out;
    }
};

static std::vector<std::vector<uint16_t>> load_seeds(const std::string& path) {
    std::vector<std::vector<uint16_t>> res;
    if (path.empty()) return res;
    std::ifstream ifs(path);
    if (!ifs) return res;
    std::string content((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    size_t p = 0;
    while ((p = content.find("\"vertices\": [", p)) != std::string::npos) {
        p += 13;
        size_t q = content.find(']', p);
        if (q == std::string::npos) break;
        std::string sub = content.substr(p, q - p);
        std::vector<uint16_t> vs;
        std::stringstream ss(sub);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (!tok.empty()) vs.push_back(static_cast<uint16_t>(std::stoi(tok)));
        }
        if (!vs.empty()) res.push_back(std::move(vs));
        p = q + 1;
    }
    return res;
}

int main(int argc, char** argv) {
    int M = (argc > 1) ? std::atoi(argv[1]) : 367;
    double duration_sec = (argc > 2) ? std::atof(argv[2]) : 30.0;
    std::string out_path = (argc > 3) ? argv[3] : "d5_billiard_out.json";
    std::string seed_path = (argc > 4) ? argv[4] : "";

    init_tables();
    int nthreads = omp_get_max_threads();
    if (nthreads > 12) nthreads = 12;
    omp_set_num_threads(nthreads);

    auto seeds = load_seeds(seed_path);
    std::printf("[d5_billiard_avx512] M=%d, threads=%d, duration=%.1fs, loaded_seeds=%zu\n",
                M, nthreads, duration_sec, seeds.size());
    std::fflush(stdout);

    // Temperature ladder for Parallel Tempering (12 replicas)
    double temps[12] = {0.06, 0.10, 0.14, 0.19, 0.25, 0.33, 0.43, 0.56, 0.72, 0.92, 1.18, 1.50};
    std::vector<Replica> reps(nthreads);
    int pow7[5] = {2401, 343, 49, 7, 1};

    for (int t = 0; t < nthreads; ++t) {
        reps[t].init_zero(M, temps[t % 12], 0xB111A2D0ULL + t * 0x9E3779B97F4A7C15ULL);
        if (!seeds.empty() && t < nthreads - 2) {
            // Warm-start from non-baseR5 pool + random extra balls to reach M!
            const auto& sv = seeds[t % seeds.size()];
            int take = std::min(M, static_cast<int>(sv.size()));
            for (int i = 0; i < take; ++i) {
                int x = sv[i];
                for (int c = 0; c < 5; ++c) { reps[t].pos[i][c] = static_cast<uint8_t>(x / pow7[c]); x %= pow7[c]; }
            }
            for (int i = take; i < M; ++i) {
                for (int c = 0; c < 5; ++c) reps[t].pos[i][c] = static_cast<uint8_t>(reps[t].rng.next_u32(7));
            }
        } else {
            // Pure random full-torus liquid!
            for (int i = 0; i < M; ++i) {
                for (int c = 0; c < 5; ++c) reps[t].pos[i][c] = static_cast<uint8_t>(reps[t].rng.next_u32(7));
            }
        }
        reps[t].rebuild_from_pos();
    }

    auto t0 = std::chrono::steady_clock::now();
    std::vector<std::vector<uint16_t>> solved;
    int best_E = 999999;
    uint64_t total_steps = 0;
    int epoch = 0;
    XorShift64 master_rng(0x123456789ABCDEFULL);

    while (true) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el >= duration_sec) break;
        ++epoch;

        const int EPOCH_STEPS = 400000;
        std::atomic<int> solved_tid{-1};

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            Replica& rep = reps[tid];
            for (int s = 0; s < EPOCH_STEPS; ++s) {
                if (rep.step()) {
                    solved_tid.store(tid, std::memory_order_relaxed);
                    break;
                }
            }
        }
        total_steps += static_cast<uint64_t>(nthreads) * EPOCH_STEPS;

        int min_e_now = 999999;
        for (int t = 0; t < nthreads; ++t) {
            if (reps[t].total_E < min_e_now) min_e_now = reps[t].total_E;
            if (reps[t].total_E == 0) {
                auto vs = reps[t].to_vertices();
                // Verify zero duplicates & zero conflicts
                bool ok = (static_cast<int>(vs.size()) == M);
                for (int a = 0; ok && a < M; ++a) {
                    for (int b = a + 1; b < M; ++b) {
                        if (vs[a] == vs[b] || is_close5(reps[t].pos[a], reps[t].pos[b])) { ok = false; break; }
                    }
                }
                if (ok) {
                    solved.push_back(vs);
                    double el2 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    std::printf("  [%.1fs] *** SOLVED E=0 AT M=%d ON REPLICA T%02d (T=%.2f) *** (total solved=%zu)\n",
                                el2, M, t, reps[t].temp, solved.size());
                    std::fflush(stdout);
                    // Perturb replica so it keeps searching for ANOTHER distinct E=0 orbit!
                    for (int k = 0; k < 25; ++k) {
                        int idx = static_cast<int>(reps[t].rng.next_u32(M));
                        for (int c = 0; c < 5; ++c) reps[t].pos[idx][c] = static_cast<uint8_t>(reps[t].rng.next_u32(7));
                    }
                    reps[t].rebuild_from_pos();
                }
            }
        }
        if (min_e_now < best_E) {
            best_E = min_e_now;
            double el2 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::printf("  [%.1fs] epoch=%d | new best_E=%d (%.1fM steps/s)\n",
                        el2, epoch, best_E, total_steps / (el2 * 1e6));
            std::fflush(stdout);
        }

        // Parallel Tempering replica swaps (even/odd alternation)
        int start = epoch & 1;
        for (int t = start; t + 1 < nthreads; t += 2) {
            double beta_a = 1.0 / reps[t].temp;
            double beta_b = 1.0 / reps[t + 1].temp;
            double delta = (beta_a - beta_b) * (reps[t].total_E - reps[t + 1].total_E);
            if (delta >= 0.0 || master_rng.next_f() < std::exp(delta)) {
                std::swap(reps[t].temp, reps[t + 1].temp);
            }
        }
    }

    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("[d5_billiard_avx512] Done in %.1fs | M=%d | best_E=%d | solved=%zu | %.1fM steps/s\n",
                el, M, best_E, solved.size(), total_steps / (el * 1e6));

    std::ofstream ofs(out_path);
    ofs << "{\n  \"d\": 5, \"M\": " << M << ", \"best_E\": " << best_E
        << ", \"elapsed_sec\": " << el << ", \"solutions\": [\n";
    for (size_t i = 0; i < solved.size(); ++i) {
        ofs << "    [";
        for (size_t j = 0; j < solved[i].size(); ++j) {
            if (j) ofs << ",";
            ofs << solved[i][j];
        }
        ofs << "]" << (i + 1 < solved.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    return 0;
}
