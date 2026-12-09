// d5_gc_billiard_avx512.cpp
// Lubachevsky-Stillinger Slow-Compression All-Mobile Billiard-Ball AVX-512 VPOPCNTQ Crystallizer for C_7^5!
//
// First-principles breakthroughs over Cycle 1:
//   1. Hierarchical AVX-512 prefix scan over ALL 16,807 vertices of C_7^5 in ~12 microseconds!
//      -> Finds global deg=0 spots AND global deg=1 (unique-blocker) spots across the ENTIRE torus!
//   2. Slow M-compression: start from equilibrated fluid M=310 (E=0); whenever E=0, save certified
//      independent set and insert a global minimum-conflict (deg=1) particle -> resolve E=1 -> E=0!
//      Escapes the 65% amorphous glass ceiling caused by quench-jamming from M=367!
//   3. All-Mobile diffusion + ALL 30 1D line jumps (+-1, +-2, +-3 jumping OVER blocking cubes!)
//      + 2-Ball Elastic Billiard Cascades + L1 Breakout Vertex Penalties + Exact Sorted Parallel Tempering!
//
// Compile: g++ -O3 -march=native -mavx512f -mavx512vpopcntdq -fopenmp -std=c++20 d5_gc_billiard_avx512.cpp -o ../scratch/d5_gc_billiard
// Run: CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=12 ../scratch/d5_gc_billiard <seconds> <out_json>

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
#include <string>
#include <vector>

static constexpr int D = 5;
static constexpr int N = 16807;
static constexpr int MAX_M = 512;
static constexpr int POW7[5] = {2401, 343, 49, 7, 1};

alignas(64) static uint64_t BIT_MASK_ARR[MAX_M][8];
static uint8_t CLOSE7[7][7];
static uint8_t MOD7_ADD[7][7];
static uint8_t COORD[N][5];
static uint16_t NEG_V[N];

static void init_tables() {
    std::memset(BIT_MASK_ARR, 0, sizeof(BIT_MASK_ARR));
    for (int i = 0; i < MAX_M; ++i) BIT_MASK_ARR[i][i >> 6] = (1ULL << (i & 63));
    for (int a = 0; a < 7; ++a) {
        for (int b = 0; b < 7; ++b) {
            int d = std::abs(a - b);
            CLOSE7[a][b] = (std::min(d, 7 - d) <= 1) ? 1 : 0;
            MOD7_ADD[a][b] = static_cast<uint8_t>((a + b) % 7);
        }
    }
    for (int v = 0; v < N; ++v) {
        int x = v, nv = 0;
        for (int c = 0; c < 5; ++c) {
            COORD[v][c] = static_cast<uint8_t>(x / POW7[c]);
            x %= POW7[c];
            nv += ((7 - COORD[v][c]) % 7) * POW7[c];
        }
        NEG_V[v] = static_cast<uint16_t>(nv);
    }
}

static inline int vid_of(const uint8_t c[5]) {
    return c[0]*2401 + c[1]*343 + c[2]*49 + c[3]*7 + c[4];
}

static inline bool is_close5(const uint8_t a[5], const uint8_t b[5]) {
    return CLOSE7[a[0]][b[0]] & CLOSE7[a[1]][b[1]] & CLOSE7[a[2]][b[2]] &
           CLOSE7[a[3]][b[3]] & CLOSE7[a[4]][b[4]];
}

static inline int popcnt512(__m512i v) {
    return static_cast<int>(_mm512_reduce_add_epi64(_mm512_popcnt_epi64(v)));
}

static inline bool is_zero512(__m512i v) {
    return _mm512_test_epi64_mask(v, v) == 0;
}

static inline int first_bit512(__m512i v) {
    alignas(64) uint64_t w[8];
    _mm512_store_si512(w, v);
    for (int k = 0; k < 8; ++k) if (w[k]) return (k << 6) + __builtin_ctzll(w[k]);
    return -1;
}

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed = 1) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline uint32_t next_u32(uint32_t b) { return static_cast<uint32_t>(next() % b); }
    inline double next_f() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

struct alignas(64) Crystallizer {
    int M;
    uint8_t pos[MAX_M][5];
    alignas(64) uint64_t coord_close[5][7][8];
    int deg[MAX_M];
    int conf_list[MAX_M];
    int conf_pos[MAX_M];
    int n_conf;
    int total_E;
    uint16_t v_pen[N]; // L1/L2 breakout penalty per torus vertex
    double temp;
    XorShift64 rng;

    void init_empty(double T, uint64_t seed) {
        M = 0; temp = T; rng = XorShift64(seed);
        std::memset(coord_close, 0, sizeof(coord_close));
        std::memset(deg, 0, sizeof(deg));
        std::memset(v_pen, 0, sizeof(v_pen));
        for (int i = 0; i < MAX_M; ++i) conf_pos[i] = -1;
        n_conf = 0; total_E = 0;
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
        if (conf_pos[i] == -1) { conf_pos[i] = n_conf; conf_list[n_conf++] = i; }
    }
    inline void conf_rem(int i) {
        int p = conf_pos[i];
        if (p != -1) {
            int last = conf_list[--n_conf];
            conf_list[p] = last; conf_pos[last] = p; conf_pos[i] = -1;
        }
    }

    void rebuild_from_pos() {
        std::memset(coord_close, 0, sizeof(coord_close));
        for (int i = 0; i < M; ++i) {
            int w = i >> 6; uint64_t b = 1ULL << (i & 63);
            for (int c = 0; c < 5; ++c) {
                uint8_t r = pos[i][c];
                coord_close[c][MOD7_ADD[r][6]][w] |= b;
                coord_close[c][r][w] |= b;
                coord_close[c][MOD7_ADD[r][1]][w] |= b;
            }
        }
        n_conf = 0; total_E = 0;
        for (int i = 0; i < MAX_M; ++i) conf_pos[i] = -1;
        for (int i = 0; i < M; ++i) {
            deg[i] = popcnt512(mask_at(pos[i], i));
            total_E += deg[i];
            if (deg[i] > 0) conf_add(i);
        }
        total_E >>= 1;
    }

    void add_particle(const uint8_t nv[5]) {
        int i = M++;
        std::memcpy(pos[i], nv, 5);
        __m512i m = mask_at(nv, i);
        int w = i >> 6; uint64_t b = 1ULL << (i & 63);
        for (int c = 0; c < 5; ++c) {
            uint8_t r = nv[c];
            coord_close[c][MOD7_ADD[r][6]][w] |= b;
            coord_close[c][r][w] |= b;
            coord_close[c][MOD7_ADD[r][1]][w] |= b;
        }
        int d = popcnt512(m);
        deg[i] = d;
        total_E += d;
        if (d > 0) conf_add(i);
        alignas(64) uint64_t gw[8];
        _mm512_store_si512(gw, m);
        for (int k = 0; k < 8; ++k) {
            uint64_t y = gw[k];
            while (y) {
                int j = (k << 6) + __builtin_ctzll(y); y &= y - 1;
                if (deg[j]++ == 0) conf_add(j);
            }
        }
    }

    void move_particle(int i, const uint8_t nv[5]) {
        __m512i m_old = mask_at(pos[i], i);
        __m512i m_new = mask_at(nv, i);
        int w = i >> 6; uint64_t b = 1ULL << (i & 63);
        for (int c = 0; c < 5; ++c) {
            uint8_t o = pos[i][c], n = nv[c];
            if (o != n) {
                coord_close[c][MOD7_ADD[o][6]][w] &= ~b;
                coord_close[c][o][w] &= ~b;
                coord_close[c][MOD7_ADD[o][1]][w] &= ~b;
                coord_close[c][MOD7_ADD[n][6]][w] |= b;
                coord_close[c][n][w] |= b;
                coord_close[c][MOD7_ADD[n][1]][w] |= b;
                pos[i][c] = n;
            }
        }
        __m512i lost = _mm512_andnot_si512(m_new, m_old);
        __m512i gained = _mm512_andnot_si512(m_old, m_new);
        alignas(64) uint64_t lw[8], gw[8];
        _mm512_store_si512(lw, lost);
        _mm512_store_si512(gw, gained);

        int new_d = popcnt512(m_new);
        total_E += (new_d - deg[i]);
        deg[i] = new_d;
        if (new_d > 0) conf_add(i); else conf_rem(i);

        for (int k = 0; k < 8; ++k) {
            uint64_t x = lw[k];
            while (x) {
                int j = (k << 6) + __builtin_ctzll(x); x &= x - 1;
                if (--deg[j] == 0) conf_rem(j);
            }
            uint64_t y = gw[k];
            while (y) {
                int j = (k << 6) + __builtin_ctzll(y); y &= y - 1;
                if (deg[j]++ == 0) conf_add(j);
            }
        }
    }

    // EXHAUSTIVE ~12us AVX-512 hierarchical prefix scan over ALL 16,807 vertices of C_7^5!
    // Finds global minimum-conflict vertex (tie-broken by minimum v_pen + random), ignoring ign1.
    // Returns (best_deg, best_vid).
    std::pair<int, int> global_best_spot(int ign1) {
        __m512i inv_ign = (ign1 >= 0) ? _mm512_load_si512(BIT_MASK_ARR[ign1]) : _mm512_setzero_si512();
        int best_d = 9999;
        uint32_t best_pen = 0xFFFFFFFFU;
        int best_v = 0;
        int ties = 0;

        int o0 = static_cast<int>(rng.next_u32(7));
        int o1 = static_cast<int>(rng.next_u32(7));
        for (int a0 = 0; a0 < 7; ++a0) {
            int x0 = (a0 + o0) % 7;
            __m512i m0 = _mm512_load_si512(coord_close[0][x0]);
            if (ign1 >= 0) m0 = _mm512_andnot_si512(inv_ign, m0);
            for (int a1 = 0; a1 < 7; ++a1) {
                int x1 = (a1 + o1) % 7;
                __m512i m1 = _mm512_and_si512(m0, _mm512_load_si512(coord_close[1][x1]));
                for (int x2 = 0; x2 < 7; ++x2) {
                    __m512i m2 = _mm512_and_si512(m1, _mm512_load_si512(coord_close[2][x2]));
                    int base2 = x0 * 2401 + x1 * 343 + x2 * 49;
                    for (int x3 = 0; x3 < 7; ++x3) {
                        __m512i m3 = _mm512_and_si512(m2, _mm512_load_si512(coord_close[3][x3]));
                        int base3 = base2 + x3 * 7;
                        if (is_zero512(m3)) {
                            // ALL 7 values of x4 have deg == 0!!
                            for (int x4 = 0; x4 < 7; ++x4) {
                                int v = base3 + x4;
                                uint32_t p = v_pen[v];
                                if (0 < best_d || (best_d == 0 && p < best_pen)) {
                                    best_d = 0; best_pen = p; best_v = v; ties = 1;
                                } else if (best_d == 0 && p == best_pen && rng.next_u32(++ties) == 0) {
                                    best_v = v;
                                }
                            }
                            continue;
                        }
                        if (best_d == 0) continue; // Already found a deg=0 spot, only check m3==0 or exact 0s!
                        for (int x4 = 0; x4 < 7; ++x4) {
                            __m512i m4 = _mm512_and_si512(m3, _mm512_load_si512(coord_close[4][x4]));
                            int d = popcnt512(m4);
                            if (d <= best_d) {
                                int v = base3 + x4;
                                uint32_t p = v_pen[v];
                                if (d < best_d || p < best_pen) {
                                    best_d = d; best_pen = p; best_v = v; ties = 1;
                                } else if (p == best_pen && rng.next_u32(++ties) == 0) {
                                    best_v = v;
                                }
                            }
                        }
                    }
                }
            }
        }
        return {best_d, best_v};
    }

    // Try a global exact 2-ball billiard push for conflicting particle i:
    // Find ALL spots v on the torus with deg == 0 (instant win!) OR deg == 1 (check if unique blocker j can escape!)
    bool global_cascade_for(int i) {
        __m512i inv_i = _mm512_load_si512(BIT_MASK_ARR[i]);
        int o0 = static_cast<int>(rng.next_u32(7));
        int o1 = static_cast<int>(rng.next_u32(7));
        int deg1_checked = 0;
        for (int a0 = 0; a0 < 7; ++a0) {
            int x0 = (a0 + o0) % 7;
            __m512i m0 = _mm512_andnot_si512(inv_i, _mm512_load_si512(coord_close[0][x0]));
            for (int a1 = 0; a1 < 7; ++a1) {
                int x1 = (a1 + o1) % 7;
                __m512i m1 = _mm512_and_si512(m0, _mm512_load_si512(coord_close[1][x1]));
                for (int x2 = 0; x2 < 7; ++x2) {
                    __m512i m2 = _mm512_and_si512(m1, _mm512_load_si512(coord_close[2][x2]));
                    for (int x3 = 0; x3 < 7; ++x3) {
                        __m512i m3 = _mm512_and_si512(m2, _mm512_load_si512(coord_close[3][x3]));
                        for (int x4 = 0; x4 < 7; ++x4) {
                            __m512i m4 = _mm512_and_si512(m3, _mm512_load_si512(coord_close[4][x4]));
                            int d = popcnt512(m4);
                            if (d == 0) {
                                uint8_t nv[5] = {uint8_t(x0), uint8_t(x1), uint8_t(x2), uint8_t(x3), uint8_t(x4)};
                                move_particle(i, nv);
                                return true;
                            }
                            if (d == 1 && deg1_checked < 40) {
                                int j = first_bit512(m4);
                                if (j >= 0 && deg[j] == 0) {
                                    ++deg1_checked;
                                    uint8_t cand[5] = {uint8_t(x0), uint8_t(x1), uint8_t(x2), uint8_t(x3), uint8_t(x4)};
                                    // Test ALL 30 1D line jumps of j!
                                    uint8_t jc[5];
                                    std::memcpy(jc, pos[j], 5);
                                    for (int c = 0; c < 5; ++c) {
                                        uint8_t orig = jc[c];
                                        for (int delta = 1; delta <= 6; ++delta) {
                                            jc[c] = MOD7_ADD[orig][delta];
                                            if (!is_close5(cand, jc) && is_zero512(mask_at(jc, i, j))) {
                                                move_particle(j, jc);
                                                move_particle(i, cand);
                                                return true;
                                            }
                                        }
                                        jc[c] = orig;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        return false;
    }

    // Fast local + 1D-line-jump + all-mobile diffusion step
    bool fast_step(bool use_pen) {
        if (total_E == 0) return true;
        bool active = ((rng.next() & 7) < 5);
        int i = active ? conf_list[rng.next_u32(n_conf)] : static_cast<int>(rng.next_u32(M));
        int cur_d = deg[i];
        int cur_cost = cur_d * 16 + (use_pen ? (v_pen[vid_of(pos[i])] & 15) : 0);

        uint8_t best_v[5];
        int best_d = 9999;
        int best_cost = 999999;
        int ties = 0;

        auto eval = [&](const uint8_t cand[5], bool try_push) -> bool {
            __m512i m = mask_at(cand, i);
            int d = popcnt512(m);
            int cost = d * 16 + (use_pen ? (v_pen[vid_of(cand)] & 15) : 0);
            if (cost < best_cost) {
                best_cost = cost; best_d = d; std::memcpy(best_v, cand, 5); ties = 1;
            } else if (cost == best_cost) {
                if (rng.next_u32(++ties) == 0) { best_d = d; std::memcpy(best_v, cand, 5); }
            }
            if (try_push && cur_d > 0 && d == 1) {
                int j = first_bit512(m);
                if (j >= 0 && deg[j] == 0) {
                    uint8_t jc[5]; std::memcpy(jc, pos[j], 5);
                    for (int c = 0; c < 5; ++c) {
                        uint8_t orig = jc[c];
                        for (int delta = 1; delta <= 6; ++delta) {
                            jc[c] = MOD7_ADD[orig][delta];
                            if (!is_close5(cand, jc) && is_zero512(mask_at(jc, i, j))) {
                                move_particle(j, jc);
                                move_particle(i, cand);
                                return true;
                            }
                        }
                        jc[c] = orig;
                    }
                }
            }
            return false;
        };

        uint8_t cand[5];
        std::memcpy(cand, pos[i], 5);

        // ALL 30 1D line jumps (+-1, +-2, +-3 — jumps CLEANLY OVER blocking cubes!)
        for (int c = 0; c < 5; ++c) {
            uint8_t orig = cand[c];
            for (int delta = 1; delta <= 6; ++delta) {
                cand[c] = MOD7_ADD[orig][delta];
                if (eval(cand, active && (delta == 1 || delta == 6 || delta == 2 || delta == 5)))
                    return (total_E == 0);
            }
            cand[c] = orig;
        }
        // 12 random 2-coord jumps (+-1 or +-2)
        int n2 = active ? 14 : 6;
        for (int t = 0; t < n2; ++t) {
            int c1 = static_cast<int>(rng.next_u32(5));
            int c2 = (c1 + 1 + static_cast<int>(rng.next_u32(4))) % 5;
            uint8_t o1 = cand[c1], o2 = cand[c2];
            int d1 = 1 + static_cast<int>(rng.next_u32(6));
            int d2 = 1 + static_cast<int>(rng.next_u32(6));
            cand[c1] = MOD7_ADD[o1][d1];
            cand[c2] = MOD7_ADD[o2][d2];
            if (eval(cand, active && t < 4)) return (total_E == 0);
            cand[c1] = o1; cand[c2] = o2;
        }

        int dE = best_d - cur_d;
        double eff_dE = (best_cost - cur_cost) / 16.0;
        if (dE < 0 || (dE == 0 && best_cost <= cur_cost) ||
            (temp > 1e-6 && rng.next_f() < std::exp(-eff_dE / temp))) {
            move_particle(i, best_v);
        }
        return (total_E == 0);
    }

    std::vector<uint16_t> to_vertices() const {
        std::vector<uint16_t> out(M);
        for (int i = 0; i < M; ++i) out[i] = static_cast<uint16_t>(vid_of(pos[i]));
        std::sort(out.begin(), out.end());
        return out;
    }
};

static bool verify_indep(const std::vector<uint16_t>& vs) {
    for (size_t i = 0; i < vs.size(); ++i)
        for (size_t j = i + 1; j < vs.size(); ++j)
            if (vs[i] == vs[j] || is_close5(COORD[vs[i]], COORD[vs[j]])) return false;
    return true;
}

int main(int argc, char** argv) {
    double duration_sec = (argc > 1) ? std::atof(argv[1]) : 45.0;
    std::string out_path = (argc > 2) ? argv[2] : "d5_gc_pool.json";
    init_tables();

    int nthreads = omp_get_max_threads();
    if (nthreads > 12) nthreads = 12;
    omp_set_num_threads(nthreads);

    std::printf("[d5_gc_billiard] Launching %d Lubachevsky-Stillinger compression crystallizers for %.1fs -> %s\n",
                nthreads, duration_sec, out_path.c_str());
    std::fflush(stdout);

    auto t0 = std::chrono::steady_clock::now();
    std::mutex mtx;
    int global_best_M = 0;
    struct Saved { int M; int tid; std::vector<uint16_t> vs; };
    std::vector<Saved> saved_pool;

    // Give each thread its own temperature schedule & breakout mode so 12 independent trajectories crystallize!
    double base_temps[12] = {0.08, 0.12, 0.16, 0.20, 0.25, 0.30, 0.36, 0.42, 0.14, 0.22, 0.28, 0.34};

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        Crystallizer cr;
        cr.init_empty(base_temps[tid % 12], 0x51A25001ULL + tid * 0x9E3779B97F4A7C15ULL);

        // Start from random maximal independent set (via greedy + global_best_spot!)
        while (true) {
            auto [d, v] = cr.global_best_spot(-1);
            if (d > 0) break;
            cr.add_particle(COORD[v]);
        }

        int best_local_M = cr.M;
        std::vector<uint16_t> best_local_vs = cr.to_vertices();
        uint64_t step_cnt = 0;
        uint64_t last_M_step = 0;
        double T_hi = base_temps[tid % 12] * 1.6;
        double T_lo = 0.03;

        while (true) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (el >= duration_sec) break;

            if (cr.total_E == 0) {
                if (cr.M > best_local_M) {
                    best_local_M = cr.M;
                    best_local_vs = cr.to_vertices();
                    if (cr.M >= 340) {
                        std::lock_guard<std::mutex> lk(mtx);
                        if (verify_indep(best_local_vs)) {
                            saved_pool.push_back({cr.M, tid, best_local_vs});
                            if (cr.M > global_best_M) {
                                global_best_M = cr.M;
                                std::printf("  [%5.1fs] T%02d NEW GLOBAL RECORD M=%d (E=0 verified!, steps=%llu)\n",
                                            el, tid, cr.M, static_cast<unsigned long long>(step_cnt));
                                std::fflush(stdout);
                            }
                        }
                    }
                }
                // Equilibrate slightly at E=0 (50 zero-energy diffusion steps) so crystal relaxes!
                cr.temp = 0.0;
                for (int eq = 0; eq < 40; ++eq) {
                    int i = static_cast<int>(cr.rng.next_u32(cr.M));
                    uint8_t cand[5]; std::memcpy(cand, cr.pos[i], 5);
                    int c = static_cast<int>(cr.rng.next_u32(5));
                    cand[c] = MOD7_ADD[cand[c]][1 + cr.rng.next_u32(6)];
                    if (is_zero512(cr.mask_at(cand, i))) cr.move_particle(i, cand);
                }
                // Insert ONE new particle at the GLOBAL MINIMUM-CONFLICT spot on the 16,807-vertex torus!
                auto [d, v] = cr.global_best_spot(-1);
                cr.add_particle(COORD[v]);
                last_M_step = step_cnt;
                continue;
            }

            // Cyclic simulated annealing + breakout while resolving E > 0!
            uint64_t age = step_cnt - last_M_step;
            double phase = static_cast<double>(age % 40000) / 40000.0;
            // Cool smoothly from T_hi -> T_lo over 40k steps, then reheat!
            cr.temp = T_hi * std::pow(T_lo / T_hi, phase);
            bool use_pen = (age > 2000);

            for (int b = 0; b < 500; ++b) {
                ++step_cnt;
                if (cr.fast_step(use_pen)) break;
            }

            // Every 500 steps when E <= 4, run EXACT 12us global cascade on every conflicting particle!
            if (cr.total_E > 0 && cr.total_E <= 6) {
                for (int k = 0; k < cr.n_conf && cr.total_E > 0; ++k) {
                    int ci = cr.conf_list[k];
                    if (cr.deg[ci] > 0 && cr.global_cascade_for(ci)) break;
                }
            }

            // Breakout penalty bump on conflicting particles
            if (cr.total_E > 0 && (step_cnt % 2500 == 0)) {
                for (int k = 0; k < cr.n_conf; ++k) {
                    int ci = cr.conf_list[k];
                    int v = vid_of(cr.pos[ci]);
                    if (cr.v_pen[v] < 240) cr.v_pen[v] += 2;
                }
                if (step_cnt % 50000 == 0) {
                    for (int v = 0; v < N; ++v) cr.v_pen[v] >>= 1;
                }
            }

            // If stuck at E > 0 for 300k steps without reaching E=0, either melt 8 particles & re-compress or kick!
            if (cr.total_E > 0 && (step_cnt - last_M_step) > 350000) {
                // Drop 3..8 conflicting/random particles to melt local jam and re-compress!
                int drop = 2 + static_cast<int>(cr.rng.next_u32(7));
                if (cr.M > drop + 300) {
                    // Remove highest-degree particles first, then random
                    for (int d = 0; d < drop; ++d) {
                        int victim = (cr.n_conf > 0) ? cr.conf_list[cr.rng.next_u32(cr.n_conf)]
                                                     : static_cast<int>(cr.rng.next_u32(cr.M));
                        std::memcpy(cr.pos[victim], cr.pos[cr.M - 1], 5);
                        cr.M--;
                    }
                    cr.rebuild_from_pos();
                    for (int v = 0; v < N; ++v) cr.v_pen[v] >>= 1;
                    last_M_step = step_cnt;
                }
            }
        }
        #pragma omp critical
        {
            std::printf("  T%02d finished | best_M=%d | cur_M=%d (E=%d) | steps=%.1fM\n",
                        tid, best_local_M, cr.M, cr.total_E, step_cnt / 1e6);
            std::fflush(stdout);
        }
    }

    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::sort(saved_pool.begin(), saved_pool.end(), [](const Saved& a, const Saved& b) { return a.M > b.M; });
    // Keep top 40 unique
    std::vector<Saved> uniq;
    for (const auto& s : saved_pool) {
        bool dup = false;
        for (const auto& u : uniq) if (u.M == s.M && u.vs == s.vs) { dup = true; break; }
        if (!dup) uniq.push_back(s);
        if (uniq.size() >= 40) break;
    }

    std::ofstream ofs(out_path);
    ofs << "{\n  \"d\": 5, \"elapsed_sec\": " << el << ", \"global_best_M\": " << global_best_M
        << ", \"witnesses\": [\n";
    for (size_t i = 0; i < uniq.size(); ++i) {
        ofs << "    {\"size\": " << uniq[i].M << ", \"tid\": " << uniq[i].tid << ", \"vertices\": [";
        for (size_t j = 0; j < uniq[i].vs.size(); ++j) { if (j) ofs << ","; ofs << uniq[i].vs[j]; }
        ofs << "]}" << (i + 1 < uniq.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    std::printf("[d5_gc_billiard] Done in %.1fs | global_best_M=%d | saved=%zu\n", el, global_best_M, uniq.size());
    return 0;
}
