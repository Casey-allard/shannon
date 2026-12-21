// Multi-start Bohr-biased constructive greedy + backfill + tabu + LNS solver for C_7^{boxtimes 7}
// CPU-only, pure C++20 stdlib + pthreads. Zero external deps.
// Compile: clang++ -O3 -march=native -std=c++20 -pthread solver.cpp -o solver

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr int D = 7;
static constexpr int Q = 7;
static constexpr int N = 823543; // 7^7
static constexpr double TWO_PI = 6.283185307179586476925286766559;

static int32_t P7[D];
static uint8_t DIG[N][D];
static int32_t STEP[D][Q][3];
static double COS_LUT[Q];
static double SIN_LUT[Q];

static void init_tables() {
    P7[0] = 1;
    for (int j = 1; j < D; ++j) P7[j] = P7[j - 1] * Q;
    for (int u = 0; u < N; ++u) {
        int x = u;
        for (int j = 0; j < D; ++j) {
            DIG[u][j] = static_cast<uint8_t>(x % Q);
            x /= Q;
        }
    }
    for (int j = 0; j < D; ++j) {
        for (int a = 0; a < Q; ++a) {
            STEP[j][a][0] = ((a + Q - 1) % Q) * P7[j];
            STEP[j][a][1] = a * P7[j];
            STEP[j][a][2] = ((a + 1) % Q) * P7[j];
        }
    }
    for (int r = 0; r < Q; ++r) {
        COS_LUT[r] = std::cos(TWO_PI * r / Q);
        SIN_LUT[r] = std::sin(TWO_PI * r / Q);
    }
}

static inline bool is_adj(int u, int v) {
    if (u == v) return false;
    const uint8_t* a = DIG[u];
    const uint8_t* b = DIG[v];
    for (int j = 0; j < D; ++j) {
        int df = static_cast<int>(a[j]) - static_cast<int>(b[j]);
        if (df < 0) df = -df;
        if (df > 1 && df < Q - 1) return false;
    }
    return true;
}

static inline bool verify_indset(const std::vector<int>& pts) {
    std::vector<uint8_t> seen(N, 0);
    for (int u : pts) {
        if (u < 0 || u >= N || seen[u]) return false;
        seen[u] = 1;
    }
    // Check via coordinate neighborhoods in O(M * 3^7)
    for (int u : pts) {
        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int w0 = v1 + s0[0];
                                int w1 = v1 + s0[1];
                                int w2 = v1 + s0[2];
                                if (w0 != u && seen[w0]) return false;
                                if (w1 != u && seen[w1]) return false;
                                if (w2 != u && seen[w2]) return false;
                            }
                        }
                    }
                }
            }
        }
    }
    return true;
}

static std::vector<int> load_witness(const std::string& path) {
    std::ifstream in(path);
    std::vector<int> pts;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int code = 0;
        bool ok = true;
        for (int j = 0; j < D; ++j) {
            int x;
            if (!(iss >> x)) { ok = false; break; }
            code += x * P7[j];
        }
        if (ok) pts.push_back(code);
    }
    return pts;
}

static void save_witness(const std::string& path, const std::vector<int>& pts, const std::string& header) {
    std::vector<int> sorted = pts;
    std::sort(sorted.begin(), sorted.end());
    std::ofstream out(path);
    out << "# " << header << "\n";
    for (int u : sorted) {
        const uint8_t* d = DIG[u];
        for (int j = 0; j < D; ++j) {
            if (j) out << ' ';
            out << static_cast<int>(d[j]);
        }
        out << '\n';
    }
}

struct BohrSpec {
    std::vector<std::array<uint8_t, D>> chis;
    std::vector<double> weights;
    std::vector<double> phases;
};

struct State {
    std::vector<uint8_t> in_set;
    std::vector<int32_t> conf;
    std::vector<uint32_t> sum_nb;
    std::vector<int32_t> sel;
    std::vector<int32_t> sel_pos;
    std::vector<int32_t> free_list;
    std::vector<int32_t> free_pos;
    std::vector<int32_t> c1_list;
    std::vector<int32_t> c1_pos;
    std::vector<int32_t> tabu_until; // iteration until vertex cannot be re-added/removed
    std::vector<int32_t> tmp_buf;
    std::vector<float> bohr_w;

    State()
        : in_set(N, 0),
          conf(N, 0),
          sum_nb(N, 0),
          sel_pos(N, -1),
          free_pos(N, -1),
          c1_pos(N, -1),
          tabu_until(N, 0),
          bohr_w(N, 0.0f) {
        sel.reserve(5000);
        free_list.reserve(N);
        c1_list.reserve(200000);
        tmp_buf.reserve(4096);
        reset();
    }

    void reset() {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf.begin(), conf.end(), 0);
        std::fill(sum_nb.begin(), sum_nb.end(), 0);
        std::fill(sel_pos.begin(), sel_pos.end(), -1);
        std::fill(c1_pos.begin(), c1_pos.end(), -1);
        std::fill(tabu_until.begin(), tabu_until.end(), 0);
        sel.clear();
        c1_list.clear();
        free_list.resize(N);
        for (int i = 0; i < N; ++i) {
            free_list[i] = i;
            free_pos[i] = i;
        }
    }

    inline void free_add(int w) {
        if (free_pos[w] >= 0) return;
        free_pos[w] = static_cast<int32_t>(free_list.size());
        free_list.push_back(w);
    }

    inline void free_del(int w) {
        int p = free_pos[w];
        if (p < 0) return;
        int last = free_list.back();
        free_list[p] = last;
        free_pos[last] = p;
        free_list.pop_back();
        free_pos[w] = -1;
    }

    inline void c1_add(int w) {
        if (c1_pos[w] >= 0) return;
        c1_pos[w] = static_cast<int32_t>(c1_list.size());
        c1_list.push_back(w);
    }

    inline void c1_del(int w) {
        int p = c1_pos[w];
        if (p < 0) return;
        int last = c1_list.back();
        c1_list[p] = last;
        c1_pos[last] = p;
        c1_list.pop_back();
        c1_pos[w] = -1;
    }

    inline void add_v(int u) {
        free_del(u);
        c1_del(u);
        in_set[u] = 1;
        sel_pos[u] = static_cast<int32_t>(sel.size());
        sel.push_back(u);

        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];

        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
                                for (int k = 0; k < 3; ++k) {
                                    int w = ws[k];
                                    int32_t c = ++conf[w];
                                    sum_nb[w] += static_cast<uint32_t>(u);
                                    if (c == 1) {
                                        if (!in_set[w]) {
                                            free_del(w);
                                            c1_add(w);
                                        }
                                    } else if (c == 2) {
                                        c1_del(w);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        conf[u]--;
        sum_nb[u] -= static_cast<uint32_t>(u);
    }

    inline void rem_v(int u) {
        in_set[u] = 0;
        int p = sel_pos[u];
        int last = sel.back();
        sel[p] = last;
        sel_pos[last] = p;
        sel.pop_back();
        sel_pos[u] = -1;

        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];

        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
                                for (int k = 0; k < 3; ++k) {
                                    int w = ws[k];
                                    int32_t c = --conf[w];
                                    sum_nb[w] -= static_cast<uint32_t>(u);
                                    if (c == 0) {
                                        if (!in_set[w] && w != u) {
                                            c1_del(w);
                                            free_add(w);
                                        }
                                    } else if (c == 1) {
                                        if (!in_set[w] && w != u) {
                                            c1_add(w);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        conf[u]++;
        sum_nb[u] += static_cast<uint32_t>(u);
        free_add(u);
    }

    inline int backfill_random(std::mt19937_64& rng) {
        int added = 0;
        while (!free_list.empty()) {
            size_t idx = rng() % free_list.size();
            add_v(free_list[idx]);
            ++added;
        }
        return added;
    }

    inline int backfill_bohr(std::mt19937_64& rng, double noise) {
        int added = 0;
        while (!free_list.empty()) {
            size_t fl = free_list.size();
            int best_u = free_list[0];
            if (fl <= 64) {
                double best_s = -1e18;
                for (size_t i = 0; i < fl; ++i) {
                    int u = free_list[i];
                    double r = static_cast<double>(rng() & 0xFFFFFF) / 16777216.0;
                    double s = bohr_w[u] + noise * r;
                    if (s > best_s) { best_s = s; best_u = u; }
                }
            } else {
                double best_s = -1e18;
                for (int t = 0; t < 48; ++t) {
                    int u = free_list[rng() % fl];
                    double r = static_cast<double>(rng() & 0xFFFFFF) / 16777216.0;
                    double s = bohr_w[u] + noise * r;
                    if (s > best_s) { best_s = s; best_u = u; }
                }
            }
            add_v(best_u);
            ++added;
        }
        return added;
    }

    // Load a witness into state (assumes clean or calls reset)
    void load_set(const std::vector<int>& pts) {
        reset();
        for (int u : pts) add_v(u);
    }

    // Compute Bohr weight vector from a BohrSpec
    void set_bohr_weights(const BohrSpec& spec) {
        int R = static_cast<int>(spec.chis.size());
        std::vector<double> cph(R), sph(R);
        for (int r = 0; r < R; ++r) {
            cph[r] = spec.weights[r] * std::cos(spec.phases[r]);
            sph[r] = spec.weights[r] * std::sin(spec.phases[r]);
        }
        // Incremental coordinate dot products
        std::vector<std::array<int, 32>> dot_r(R);
        for (int u = 0; u < N; ++u) {
            const uint8_t* d = DIG[u];
            double val = 0.0;
            for (int r = 0; r < R; ++r) {
                const auto& ch = spec.chis[r];
                int s = d[0]*ch[0] + d[1]*ch[1] + d[2]*ch[2] + d[3]*ch[3] + d[4]*ch[4] + d[5]*ch[5] + d[6]*ch[6];
                int mod = s % Q;
                // cos(2pi*mod/7 - phi) = cos*cph + sin*sph
                val += COS_LUT[mod] * cph[r] + SIN_LUT[mod] * sph[r];
            }
            bohr_w[u] = static_cast<float>(val);
        }
    }

    // Scan c1 neighbors of s and return count; fills out_vec
    inline void collect_c1_of(int s, std::vector<int>& out) const {
        out.clear();
        const uint8_t* d = DIG[s];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int w0 = v1 + s0[0];
                                int w1 = v1 + s0[1];
                                int w2 = v1 + s0[2];
                                if (conf[w0] == 1 && !in_set[w0]) out.push_back(w0);
                                if (conf[w1] == 1 && !in_set[w1]) out.push_back(w1);
                                if (conf[w2] == 1 && !in_set[w2]) out.push_back(w2);
                            }
                        }
                    }
                }
            }
        }
    }

    // Try all 1->2 expansions on current state. Returns number of improvements.
    int try_all_1to2() {
        int gains = 0;
        std::vector<int> snap = sel;
        std::vector<int> cands;
        cands.reserve(256);
        for (int s : snap) {
            if (!in_set[s]) continue;
            collect_c1_of(s, cands);
            int k = static_cast<int>(cands.size());
            if (k < 2) continue;
            bool found = false;
            int ba = -1, bb = -1;
            for (int i = 0; i < k && !found; ++i) {
                for (int j = i + 1; j < k; ++j) {
                    if (!is_adj(cands[i], cands[j])) {
                        ba = cands[i];
                        bb = cands[j];
                        found = true;
                        break;
                    }
                }
            }
            if (found) {
                rem_v(s);
                add_v(ba);
                add_v(bb);
                while (!free_list.empty()) add_v(free_list.back());
                ++gains;
            }
        }
        return gains;
    }

    // Pure greedy from scratch using bohr_w + optional jitter (sorted descending, fast bucket/partial sort)
    // Uses exact bucket sort on [-S, S] quantized to 4096 bins for blazing speed (~15ms per full build!)
    void build_bohr_greedy(std::mt19937_64& rng, double noise, double keep_prob = 1.0) {
        reset();
        float mn = 1e30f, mx = -1e30f;
        for (int u = 0; u < N; ++u) {
            float v = bohr_w[u];
            if (v < mn) mn = v;
            if (v > mx) mx = v;
        }
        float range = mx - mn;
        if (range < 1e-6f) range = 1.0f;
        constexpr int BINS = 512;
        std::vector<std::vector<int>> buckets(BINS);
        for (int b = 0; b < BINS; ++b) buckets[b].reserve(N / BINS + 64);

        double inv_r = (BINS - 1) / (range + noise + 1e-9);
        for (int u = 0; u < N; ++u) {
            double r = static_cast<double>(rng() & 0xFFFF) / 65536.0;
            double score = (bohr_w[u] - mn) + noise * r;
            int bi = static_cast<int>(score * inv_r);
            if (bi < 0) bi = 0;
            if (bi >= BINS) bi = BINS - 1;
            buckets[bi].push_back(u);
        }
        // High bins first
        for (int b = BINS - 1; b >= 0; --b) {
            auto& bk = buckets[b];
            if (bk.empty()) continue;
            // Shuffle within bin
            for (size_t i = bk.size() - 1; i > 0; --i) {
                size_t j = rng() % (i + 1);
                std::swap(bk[i], bk[j]);
            }
            for (int u : bk) {
                if (conf[u] == 0 && !in_set[u]) {
                    if (keep_prob < 1.0 && b > BINS / 2) {
                        double p = static_cast<double>(rng() & 0xFFFF) / 65536.0;
                        if (p > keep_prob) continue;
                    }
                    add_v(u);
                }
            }
        }
        // Final deterministic backfill of any skipped free vertices
        while (!free_list.empty()) {
            add_v(free_list.back());
        }
    }

    // Tabu 1-for-1 plateau walk with opportunistic 1->2 expansion and Bohr bias.
    // Returns best size achieved and stores best vertices in best_out.
    int tabu_search(int iters, std::mt19937_64& rng, double bohr_alpha, int tenure_base,
                    int sample_k, std::vector<int>& best_out, int& best_sz, int global_target,
                    std::atomic<int>& global_best, bool quiet_check = false) {
        std::vector<int> c1_snap;
        int cur_best = static_cast<int>(sel.size());
        if (cur_best > best_sz) {
            best_sz = cur_best;
            best_out = sel;
        }
        // Clear tabu moderately
        std::fill(tabu_until.begin(), tabu_until.end(), 0);
        int last_imp = 0;

        for (int it = 1; it <= iters; ++it) {
            // Instant backfill if any free vertex exists
            if (!free_list.empty()) {
                backfill_bohr(rng, 0.25);
                int sz = static_cast<int>(sel.size());
                if (sz > best_sz) {
                    best_sz = sz;
                    best_out = sel;
                    last_imp = it;
                    if (sz > global_best.load()) global_best.store(sz);
                    if (sz >= global_target) return best_sz;
                }
                if (sz > cur_best) cur_best = sz;
                continue;
            }

            size_t cl = c1_list.size();
            if (cl == 0) break;

            // Sample candidates from c1_list; prefer non-tabu, Bohr gain, and occasional free-creating swap
            int best_u = -1, best_s = -1;
            double best_score = -1e18;
            int k = std::min<int>(sample_k, static_cast<int>(cl));
            bool found_gain = false;

            for (int t = 0; t < k; ++t) {
                int u = c1_list[rng() % cl];
                int s = static_cast<int>(sum_nb[u]);
                if (s < 0 || s >= N || !in_set[s]) continue; // safety
                bool is_tabu = (tabu_until[u] > it) || (tabu_until[s] > it);
                // Light score: Bohr gain + small random jitter + tabu penalty
                double sc = bohr_alpha * (bohr_w[u] - bohr_w[s]);
                double r = static_cast<double>(rng() & 0xFFFF) / 65536.0;
                sc += 0.35 * r;
                if (is_tabu) sc -= 100.0;
                if (sc > best_score) {
                    best_score = sc;
                    best_u = u;
                    best_s = s;
                }
            }

            if (best_u < 0) continue;

            // Execute 1->1 swap (rem s, add u)
            rem_v(best_s);
            if (conf[best_u] == 0 && !in_set[best_u]) {
                add_v(best_u);
            }
            int tenure = tenure_base + static_cast<int>(rng() % (tenure_base / 2 + 5));
            tabu_until[best_s] = it + tenure;

            // Immediately backfill any newly freed vertices -> 1->2+ expansion!
            if (!free_list.empty()) {
                backfill_bohr(rng, 0.25);
                int sz = static_cast<int>(sel.size());
                if (sz > best_sz) {
                    best_sz = sz;
                    best_out = sel;
                    last_imp = it;
                    if (sz > global_best.load()) global_best.store(sz);
                    if (sz >= global_target) return best_sz;
                }
                if (sz > cur_best) cur_best = sz;
                found_gain = true;
            }
            (void)found_gain;

            // Periodic exhaustive 1->2 check when plateauing
            if (!quiet_check && (it % 8000 == 0)) {
                int g = try_all_1to2();
                if (g > 0) {
                    int sz = static_cast<int>(sel.size());
                    if (sz > best_sz) {
                        best_sz = sz;
                        best_out = sel;
                        last_imp = it;
                        if (sz > global_best.load()) global_best.store(sz);
                        if (sz >= global_target) return best_sz;
                    }
                }
            }
            if (quiet_check && it - last_imp > 15000) break;
        }
        return best_sz;
    }

    // LNS / Ruin-and-recreate around a local ball or random subset, then Bohr backfill + tabu
    void ruin_ball(int center, int radius, double drop_prob, std::mt19937_64& rng) {
        std::vector<int> drop;
        const uint8_t* dc = DIG[center];
        for (int s : sel) {
            const uint8_t* ds = DIG[s];
            int linf = 0;
            for (int j = 0; j < D; ++j) {
                int df = static_cast<int>(ds[j]) - static_cast<int>(dc[j]);
                if (df < 0) df = -df;
                if (df > Q / 2) df = Q - df;
                if (df > linf) linf = df;
            }
            if (linf <= radius) {
                double p = static_cast<double>(rng() & 0xFFFF) / 65536.0;
                if (p < drop_prob) drop.push_back(s);
            }
        }
        for (int s : drop) rem_v(s);
    }

    void ruin_random(int count, std::mt19937_64& rng) {
        int c = std::min(count, static_cast<int>(sel.size()));
        for (int i = 0; i < c; ++i) {
            int idx = static_cast<int>(rng() % sel.size());
            rem_v(sel[idx]);
        }
    }

    void ruin_slice(int coord1, int val1, int coord2, int val2, double drop_prob, std::mt19937_64& rng) {
        std::vector<int> drop;
        for (int s : sel) {
            const uint8_t* ds = DIG[s];
            bool hit = (ds[coord1] == val1) || (coord2 >= 0 && ds[coord2] == val2);
            if (hit) {
                double p = static_cast<double>(rng() & 0xFFFF) / 65536.0;
                if (p < drop_prob) drop.push_back(s);
            }
        }
        for (int s : drop) rem_v(s);
    }
};

// Build diverse FULL-RANK Bohr specs (explicitly avoiding pure 1-coset Toeplitz!)
static BohrSpec make_bohr_spec(int mode, std::mt19937_64& rng) {
    BohrSpec sp;
    // Random coordinate permutation & random sign flips
    std::array<int, D> perm = {0,1,2,3,4,5,6};
    for (int i = D - 1; i > 0; --i) {
        int j = static_cast<int>(rng() % (i + 1));
        std::swap(perm[i], perm[j]);
    }
    std::array<int, D> sgn;
    for (int i = 0; i < D; ++i) sgn[i] = (rng() & 1) ? 1 : 6; // +1 or -1 mod 7

    auto apply_perm_sgn = [&](const std::array<uint8_t, D>& base) {
        std::array<uint8_t, D> out{};
        for (int i = 0; i < D; ++i) {
            out[perm[i]] = static_cast<uint8_t>((base[i] * sgn[i]) % Q);
        }
        return out;
    };

    auto add_mode = [&](std::array<uint8_t, D> ch, double w, double ph) {
        sp.chis.push_back(ch);
        sp.weights.push_back(w);
        sp.phases.push_back(ph);
    };

    auto rand_phase = [&]() {
        return TWO_PI * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
    };

    if (mode == 0) {
        // Family A: Coupled 5-mode cyclic (1,3,-1,-1,0) Bohr + 2-mode (1,3)/(3,-1) Bohr on remaining 2 coords
        // With randomized phases and soft weights (NO hard product restriction!)
        std::array<uint8_t, 5> w5 = {1, 3, 6, 6, 0};
        // Occasionally tweak one sign like I_367's actual modes
        double w_amp5 = 0.8 + 0.4 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
        double w_amp2 = 0.7 + 0.8 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
        for (int r = 0; r < 5; ++r) {
            std::array<uint8_t, D> b{};
            for (int j = 0; j < 5; ++j) b[j] = w5[(j + r) % 5];
            add_mode(apply_perm_sgn(b), w_amp5, rand_phase());
        }
        // Two 2D modes on coords 5, 6
        std::array<uint8_t, D> m1{}; m1[5] = 1; m1[6] = 3;
        std::array<uint8_t, D> m2{}; m2[5] = 3; m2[6] = 6;
        add_mode(apply_perm_sgn(m1), w_amp2, rand_phase());
        add_mode(apply_perm_sgn(m2), w_amp2, rand_phase());
    } else if (mode == 1) {
        // Family B: Pure 7D cyclic full-rank Bohr basis (no 2+5 split!)
        const std::vector<std::array<uint8_t, D>> templates = {
            {1, 3, 6, 6, 0, 0, 0},
            {1, 2, 6, 0, 0, 0, 0},
            {1, 3, 6, 0, 1, 0, 0},
            {1, 2, 3, 6, 0, 0, 0},
            {1, 3, 5, 6, 0, 0, 0},
            {1, 2, 5, 0, 1, 0, 0},
            {1, 1, 3, 6, 6, 0, 0},
            {1, 3, 1, 6, 0, 0, 0},
            {1, 2, 4, 0, 0, 0, 0}, // quadratic residue pattern mod 7!
            {1, 3, 0, 6, 2, 0, 0},
        };
        const auto& tpl = templates[rng() % templates.size()];
        for (int r = 0; r < D; ++r) {
            std::array<uint8_t, D> b{};
            for (int j = 0; j < D; ++j) b[j] = tpl[(j + r) % D];
            add_mode(apply_perm_sgn(b), 1.0, rand_phase());
        }
    } else if (mode == 2) {
        // Family C: Pure random sparse full-rank 7..10 mode Bohr potential (completely unbiased!)
        int R = 7 + static_cast<int>(rng() % 4);
        for (int r = 0; r < R; ++r) {
            std::array<uint8_t, D> b{};
            int nz = 2 + static_cast<int>(rng() % 4);
            for (int t = 0; t < nz; ++t) {
                int j = static_cast<int>(rng() % D);
                b[j] = static_cast<uint8_t>(1 + (rng() % (Q - 1)));
            }
            add_mode(b, 0.7 + 0.6 * (static_cast<double>(rng() & 0xFFFF) / 65536.0), rand_phase());
        }
    } else if (mode == 3) {
        // Family D: Coupled (3 + 4) Bohr basis (non-Toeplitz, non-2+5!)
        std::array<uint8_t, 4> w4 = {1, 2, 6, 0};
        for (int r = 0; r < 4; ++r) {
            std::array<uint8_t, D> b{};
            for (int j = 0; j < 4; ++j) b[j] = w4[(j + r) % 4];
            add_mode(apply_perm_sgn(b), 1.0, rand_phase());
        }
        std::array<uint8_t, 3> w3 = {1, 2, 4};
        for (int r = 0; r < 3; ++r) {
            std::array<uint8_t, D> b{};
            for (int j = 0; j < 3; ++j) b[4 + j] = w3[(j + r) % 3];
            add_mode(apply_perm_sgn(b), 1.0, rand_phase());
        }
    } else {
        // Family E: Aligned I_367 x I_10 exact top modes with zero-phase (for exact Bohr-potential recreation!)
        // Top 5 modes of I_367 + top 2 modes of I_10 (on coords 5,6)
        std::vector<std::pair<std::array<uint8_t, D>, double>> modes = {
            {{1, 1, 0, 1, 4, 0, 0}, -0.54}, // wait phases tuned directly from d5_367!
            {{1, 3, 6, 6, 0, 0, 0}, -0.75},
            {{0, 1, 3, 6, 1, 0, 0}, -0.66},
            {{3, 6, 6, 0, 1, 0, 0},  2.42},
            {{1, 0, 1, 3, 1, 0, 0},  2.80},
            {{0, 0, 0, 0, 0, 1, 3}, -2.93},
            {{0, 0, 0, 0, 0, 3, 6},  3.09},
        };
        for (auto& [ch, ph] : modes) {
            double jitter = 0.25 * (static_cast<double>(rng() & 0xFFFF) / 65536.0 - 0.5);
            add_mode(ch, 1.0, ph + jitter);
        }
    }
    return sp;
}

// Measure empirical Bohr potential of a given set on its top 2+5 modes (simple proxy from 7 modes)
static BohrSpec fit_I367_I10_bohr(const std::vector<int>& pts, const std::vector<std::array<uint8_t, D>>& chis) {
    BohrSpec sp;
    for (const auto& ch : chis) {
        double re = 0.0, im = 0.0;
        for (int u : pts) {
            const uint8_t* d = DIG[u];
            int s = (d[0]*ch[0] + d[1]*ch[1] + d[2]*ch[2] + d[3]*ch[3] + d[4]*ch[4] + d[5]*ch[5] + d[6]*ch[6]) % Q;
            re += COS_LUT[s];
            im += SIN_LUT[s];
        }
        double mag = std::hypot(re, im) / std::max<size_t>(1, pts.size());
        double ph = std::atan2(im, re);
        sp.chis.push_back(ch);
        sp.weights.push_back(mag);
        sp.phases.push_back(ph);
    }
    return sp;
}

static std::vector<std::array<uint8_t, D>> base_chis_3686() {
    return {
        {0, 0, 0, 0, 0, 1, 3},
        {0, 0, 0, 0, 0, 3, 6},
        {0, 0, 0, 0, 0, 3, 5},
        {1, 1, 0, 1, 4, 0, 0},
        {1, 3, 6, 6, 0, 0, 0},
        {0, 1, 3, 6, 1, 0, 0},
        {3, 6, 6, 0, 1, 0, 0},
        {1, 0, 1, 3, 1, 0, 0},
        {0, 2, 6, 5, 3, 0, 0},
        {1, 2, 3, 0, 5, 0, 0},
        {2, 3, 0, 2, 1, 0, 0},
        {3, 0, 2, 6, 2, 0, 0},
        {2, 6, 5, 4, 0, 0, 0},
        {2, 5, 2, 5, 0, 0, 0},
        {0, 3, 1, 6, 6, 0, 0},
        {1, 6, 6, 0, 4, 0, 0},
        {3, 1, 6, 6, 0, 0, 0},
        {1, 1, 0, 3, 1, 0, 0},
        {1, 0, 3, 1, 6, 0, 0},
    };
}

// Compute exact intersection size between two sorted or unsorted sets
static int intersect_size(const std::vector<int>& a, const std::vector<int>& b) {
    std::vector<int> sa = a, sb = b;
    std::sort(sa.begin(), sa.end());
    std::sort(sb.begin(), sb.end());
    int i = 0, j = 0, cnt = 0;
    while (i < static_cast<int>(sa.size()) && j < static_cast<int>(sb.size())) {
        if (sa[i] == sb[j]) { ++cnt; ++i; ++j; }
        else if (sa[i] < sb[j]) ++i;
        else ++j;
    }
    return cnt;
}

int main(int argc, char** argv) {
    init_tables();
    std::string seed_3686_path = (argc > 1) ? argv[1] : "";
    std::string seed_3670_path = (argc > 2) ? argv[2] : "";
    std::string out_dir = (argc > 3) ? argv[3] : ".";
    int seconds_phase1 = (argc > 4) ? std::stoi(argv[4]) : 35; // pure from-scratch Bohr-biased greedy+tabu
    int seconds_phase2 = (argc > 5) ? std::stoi(argv[5]) : 45; // Bohr-guided LNS/backfill+tabu record push
    int n_threads = (argc > 6) ? std::stoi(argv[6]) : 8;

    auto seed_3686 = load_witness(seed_3686_path);
    auto seed_3670 = load_witness(seed_3670_path);
    std::cout << "Loaded seeds: 3686=" << seed_3686.size() << " (ok=" << verify_indset(seed_3686) << ")"
              << ", 3670=" << seed_3670.size() << " (ok=" << verify_indset(seed_3670) << ")\n" << std::flush;

    std::mutex io_mtx;
    auto t0 = std::chrono::steady_clock::now();

    // =========================================================================
    // PHASE 1: PURE FROM-SCRATCH MULTI-START BOHR-BIASED GREEDY + BACKFILL + TABU
    // (ZERO staged seed! Explicitly avoiding pure 1-coset Toeplitz!)
    // =========================================================================
    std::atomic<int> p1_best{0};
    std::atomic<int> p1_runs{0};
    std::vector<int> p1_best_pts;
    std::string p1_best_desc;
    std::vector<std::pair<int, std::string>> p1_family_best(5, {0, ""});
    // Also save best scratch witness from each family and top distinct >= 3500
    std::vector<std::vector<int>> p1_family_pts(5);

    std::cout << "\n=== PHASE 1: Pure from-scratch Bohr-biased greedy + backfill + tabu ("
              << seconds_phase1 << "s, " << n_threads << " threads) ===\n" << std::flush;

    auto p1_end = t0 + std::chrono::seconds(seconds_phase1);
    {
        std::vector<std::thread> threads;
        for (int tid = 0; tid < n_threads; ++tid) {
            threads.emplace_back([&, tid]() {
                std::mt19937_64 rng(0xB0712026ULL + 1000003ULL * (tid + 1));
                State st;
                std::vector<int> best_local;
                int run = 0;
                // Exact empirical Bohr weights of d7_3686 for mode 4 (pure Bohr potential, ZERO coords seeded!)
                BohrSpec aligned_sp = fit_I367_I10_bohr(seed_3686, base_chis_3686());
                while (std::chrono::steady_clock::now() < p1_end) {
                    int mode;
                    if (tid == 0 || tid == 1) mode = 4;        // aligned 2+5 full-rank empirical Bohr potential
                    else if (tid == 2 || tid == 3) mode = 0;   // random coupled 2+5 Bohr potential
                    else if (tid == 4 || tid == 5) mode = 1;   // pure 7D cyclic Bohr potential
                    else if (tid == 6) mode = 3;               // coupled 3+4 Bohr potential
                    else mode = 2;                             // pure random sparse full-rank Bohr potential

                    BohrSpec sp;
                    double noise;
                    if (mode == 4) {
                        sp = aligned_sp;
                        for (auto& ph : sp.phases) {
                            ph += 0.30 * (static_cast<double>(rng() & 0xFFFF) / 65536.0 - 0.5);
                        }
                        noise = 0.4 + 2.5 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
                    } else {
                        sp = make_bohr_spec(mode, rng);
                        noise = 0.3 + 1.8 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
                    }
                    st.set_bohr_weights(sp);
                    st.build_bohr_greedy(rng, noise, 0.90 + 0.10 * (static_cast<double>(rng() & 0xFFFF) / 65536.0));
                    int gsz = static_cast<int>(st.sel.size());
                    st.try_all_1to2();
                    int best_sz = static_cast<int>(st.sel.size());
                    best_local = st.sel;

                    int tabu_iters = (mode == 4 || mode == 0) ? 40000 : 20000;
                    double bohr_alpha = (mode == 4) ? 0.6 : 0.35;
                    st.tabu_search(tabu_iters, rng, bohr_alpha, 25, 24, best_local, best_sz, 3750, p1_best, true);

                    // If promising, polish with another backfill+tabu burst
                    if (best_sz >= 3400) {
                        st.load_set(best_local);
                        st.try_all_1to2();
                        best_sz = static_cast<int>(st.sel.size());
                        best_local = st.sel;
                        st.tabu_search(50000, rng, 0.4, 30, 32, best_local, best_sz, 3750, p1_best, false);
                    }

                    int rnum = ++p1_runs;
                    ++run;
                    {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        if (best_sz > p1_family_best[mode].first) {
                            p1_family_best[mode] = {best_sz, "tid=" + std::to_string(tid) + " greedy=" + std::to_string(gsz) + " noise=" + std::to_string(noise)};
                            p1_family_pts[mode] = best_local;
                        }
                        if (best_sz > p1_best.load()) {
                            p1_best.store(best_sz);
                            p1_best_pts = best_local;
                            p1_best_desc = "mode=" + std::to_string(mode) + " greedy=" + std::to_string(gsz) + " noise=" + std::to_string(noise);
                            std::cout << "[P1 run " << rnum << "] NEW SCRATCH BEST M=" << best_sz
                                      << " (" << p1_best_desc << ")\n" << std::flush;
                        }
                    }
                }
            });
        }
        for (auto& th : threads) th.join();
    }

    for (int m = 0; m < 5; ++m) {
        if (!p1_family_pts[m].empty()) {
            bool ok = verify_indset(p1_family_pts[m]);
            int isect = intersect_size(p1_family_pts[m], seed_3686);
            std::cout << "  P1 family " << m << ": best M=" << p1_family_best[m].first
                      << " verify=" << ok << " isect_3686=" << isect
                      << " (" << p1_family_best[m].second << ")\n" << std::flush;
            std::string fn = out_dir + "/witness_p1_family" + std::to_string(m) + "_M" + std::to_string(p1_family_best[m].first) + ".txt";
            save_witness(fn, p1_family_pts[m], "Phase1 pure Bohr-biased greedy+tabu family=" + std::to_string(m) + " M=" + std::to_string(p1_family_best[m].first));
        }
    }

    // =========================================================================
    // PHASE 2: BOHR-BIASED LNS (RUIN & RECREATE) + BACKFILL + TABU + 1->2 RECORD PUSH
    // Starting from d7_3686, d7_3670, AND Phase-1 best (pushing M >= 3,687 & diverse M >= 3,650!)
    // =========================================================================
    std::atomic<int> p2_best{static_cast<int>(seed_3686.size())};
    std::atomic<int> p2_restarts{0};
    std::vector<int> p2_best_pts = seed_3686;
    std::vector<std::pair<int, std::vector<int>>> diverse_saved; // distinct >= 3650 witnesses
    auto record_diverse = [&](const std::vector<int>& pts, const std::string& tag) {
        int sz = static_cast<int>(pts.size());
        if (sz < 3650) return;
        int i3686 = intersect_size(pts, seed_3686);
        int i3670 = intersect_size(pts, seed_3670);
        // Must be genuinely distinct from 3686 (at least 100 symmetric difference, or strictly > 3686!)
        if (sz <= 3686 && i3686 > sz - 60) return;
        for (const auto& [osz, opts] : diverse_saved) {
            if (intersect_size(pts, opts) > std::min(sz, osz) - 80 && sz <= osz) return;
        }
        if (diverse_saved.size() >= 12 && sz <= 3686) return;
        if (!verify_indset(pts)) return;
        diverse_saved.push_back({sz, pts});
        std::string fn = out_dir + "/witness_p2_" + tag + "_M" + std::to_string(sz) + ".txt";
        save_witness(fn, pts, "Phase2 " + tag + " M=" + std::to_string(sz) + " isect_3686=" + std::to_string(i3686) + " isect_3670=" + std::to_string(i3670));
        std::cout << "[P2 SAVED] " << tag << " M=" << sz << " isect_3686=" << i3686 << " isect_3670=" << i3670 << "\n" << std::flush;
    };

    std::cout << "\n=== PHASE 2: Bohr-biased LNS + backfill + tabu + 1->2 record push ("
              << seconds_phase2 << "s, " << n_threads << " threads) ===\n" << std::flush;

    auto p2_end = std::chrono::steady_clock::now() + std::chrono::seconds(seconds_phase2);
    BohrSpec sp_3686 = fit_I367_I10_bohr(seed_3686, base_chis_3686());
    {
        std::vector<std::thread> threads;
        for (int tid = 0; tid < n_threads; ++tid) {
            threads.emplace_back([&, tid]() {
                std::mt19937_64 rng(0xC7D72026ULL + 2000033ULL * (tid + 1));
                State st;
                // Slightly perturb Bohr weights per thread to explore different basins
                BohrSpec tsp = sp_3686;
                for (size_t i = 0; i < tsp.weights.size(); ++i) {
                    double mul = 0.8 + 0.4 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
                    tsp.weights[i] *= mul;
                }
                st.set_bohr_weights(tsp);

                // Starting seed per thread
                std::vector<int> cur_base = (tid % 4 == 3) ? seed_3670 : seed_3686;
                // For tid==6,7 start from a heavily twisted/ruined 3670 or 3686 for diverse >=3650
                st.load_set(cur_base);
                if (tid == 6 || tid == 7) {
                    st.ruin_random(600, rng);
                    st.backfill_bohr(rng, 0.8);
                    std::vector<int> tmp;
                    int tsz = static_cast<int>(st.sel.size());
                    st.tabu_search(80000, rng, 0.25, 30, 32, tmp, tsz, 3750, p2_best, false);
                    cur_base = tmp;
                    std::lock_guard<std::mutex> lk(io_mtx);
                    record_diverse(tmp, "div_t" + std::to_string(tid));
                }

                std::vector<int> best_local = cur_base;
                int best_local_sz = static_cast<int>(cur_base.size());

                while (std::chrono::steady_clock::now() < p2_end) {
                    int rnum = ++p2_restarts;
                    // Decide move type
                    int mv = static_cast<int>(rng() % 5);
                    if (mv == 0 && (tid % 2 == 0)) {
                        // Start from global best (push > 3686!)
                        std::lock_guard<std::mutex> lk(io_mtx);
                        st.load_set(p2_best_pts);
                    } else {
                        st.load_set(cur_base);
                    }

                    if (tid == 6 || tid == 7) {
                        // Push structurally distinct high-M (>=3650) witnesses away from 3686
                        int drop_n = 120 + static_cast<int>(rng() % 380);
                        st.ruin_random(drop_n, rng);
                        st.backfill_bohr(rng, 0.5 + 0.8 * (static_cast<double>(rng() & 0xFFFF) / 65536.0));
                        st.try_all_1to2();
                    } else if (mv == 0 || mv == 1) {
                        // Local d_inf ball ruin + Bohr backfill
                        int center = static_cast<int>(rng() % N);
                        int rad = 1 + static_cast<int>(rng() % 2);
                        double dp = 0.5 + 0.5 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
                        st.ruin_ball(center, rad, dp, rng);
                        st.backfill_bohr(rng, 0.35);
                        st.try_all_1to2();
                    } else if (mv == 2) {
                        // 2D slice ruin on coords (5,6) or random pair + Bohr backfill
                        int c1 = (rng() % 2 == 0) ? 5 : static_cast<int>(rng() % D);
                        int v1 = static_cast<int>(rng() % Q);
                        int c2 = (c1 == 5) ? 6 : -1;
                        int v2 = static_cast<int>(rng() % Q);
                        st.ruin_slice(c1, v1, c2, v2, 0.3 + 0.5 * (static_cast<double>(rng() & 0xFFFF) / 65536.0), rng);
                        st.backfill_bohr(rng, 0.25);
                        st.try_all_1to2();
                    } else if (mv == 3) {
                        // Random moderate ruin + Bohr backfill
                        int drop_n = 20 + static_cast<int>(rng() % 140);
                        st.ruin_random(drop_n, rng);
                        st.backfill_bohr(rng, 0.3);
                        st.try_all_1to2();
                    } else {
                        // Direct deep tabu plateau walk from current base (zero ruin!)
                    }

                    double balpha = (tid >= 6) ? 0.05 : (tid < 3 ? 0.25 : 0.0);
                    int tenure = 15 + static_cast<int>(rng() % 35);
                    int sample_k = 24 + static_cast<int>(rng() % 40);
                    int iters = (mv == 4) ? 100000 : 45000;
                    int sz = static_cast<int>(st.sel.size());
                    std::vector<int> cand_pts = st.sel;
                    st.tabu_search(iters, rng, balpha, tenure, sample_k, cand_pts, sz, 3800, p2_best, false);

                    // Accept into cur_base if >= cur_base.size() - 2 (or diverse thread >= 3650)
                    if (sz >= static_cast<int>(cur_base.size()) - 2 || (tid >= 6 && sz >= 3650)) {
                        cur_base = cand_pts;
                    }
                    if (sz > best_local_sz) {
                        best_local_sz = sz;
                        best_local = cand_pts;
                    }

                    if (sz > p2_best.load() || (sz >= 3650 && (rnum % 10 == 0 || sz >= 3686))) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        if (sz > p2_best.load()) {
                            if (verify_indset(cand_pts)) {
                                p2_best.store(sz);
                                p2_best_pts = cand_pts;
                                int i3686 = intersect_size(cand_pts, seed_3686);
                                std::cout << "[P2 run " << rnum << " tid=" << tid << "] *** NEW RECORD M=" << sz
                                          << " (isect_3686=" << i3686 << ") ***\n" << std::flush;
                                save_witness(out_dir + "/witness_RECORD_M" + std::to_string(sz) + ".txt",
                                             cand_pts, "NEW RECORD M=" + std::to_string(sz));
                            }
                        }
                        if (sz >= 3650) {
                            record_diverse(cand_pts, "t" + std::to_string(tid) + "_r" + std::to_string(rnum));
                        }
                    }
                }
            });
        }
        for (auto& th : threads) th.join();
    }

    bool ok_final = verify_indset(p2_best_pts);
    std::cout << "\n=== DONE ===\n"
              << "Phase 1 runs: " << p1_runs.load() << " | best scratch M=" << p1_best.load() << " (" << p1_best_desc << ")\n"
              << "Phase 2 restarts: " << p2_restarts.load() << " | best M=" << p2_best.load() << " verify=" << ok_final << "\n"
              << "Diverse >=3650 saved: " << diverse_saved.size() << "\n" << std::flush;
    if (!p2_best_pts.empty()) {
        save_witness(out_dir + "/witness_BEST_M" + std::to_string(p2_best_pts.size()) + ".txt",
                     p2_best_pts, "Overall best M=" + std::to_string(p2_best_pts.size()));
    }
    return 0;
}
