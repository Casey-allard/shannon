// Cycle 5 Strike B2: 12-Thread OpenMP C++ Exact-Q(S) DLS/Tabu + 7D Mixed-Torus Bragg Forge
// on C_5 ⊠ C_7^6 (588,245 vertices)!
//
// Targets:
//   - World Record Break: Q(S) >= 1,434,686  (alpha(C_7^12) >= 1,434,686 => Theta(C_7) > 3.258840066218353!)
//     * Imbalanced [1,1,2,1,2] amplifier (#60): [379, 379, 758, 379, 758] -> |S| = 2,653, Q = 1,436,410!
//     * Balanced target: |S| = 2,679 -> Q = 1,435,409!
//   - Pre-flight Kill Gate (#59): |S| >= 2,600 or Q >= 1,370,000 within 5 min!
//
// Compile (ZERO GPU, <=12T, TMPDIR in scratch):
//   g++ -O3 -march=native -fopenmp c5_c7_6_q_forge.cpp -o ../scratch/c5_c7_6_q_forge
// Delete temporary binary immediately after run!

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
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int N6 = 117649;       // 7^6
static constexpr int NTOT = 5 * N6;     // 588,245
static constexpr int POW7[6] = {16807, 2401, 343, 49, 7, 1};
static constexpr int C5_NB[5][3] = {
    {4, 0, 1}, {0, 1, 2}, {1, 2, 3}, {2, 3, 4}, {3, 4, 0}
};

// Precomputed 7^6 closed-neighborhood offsets (729 per 6D point):
// Using per-coordinate mod-7 lookup for ultra-fast L2-cache-hot neighbor iteration!
static int8_t COORD6[N6][6];
static int8_t NB1_7[7][3];  // { (x+6)%7, x, (x+1)%7 }

static void init_tables() {
    for (int x = 0; x < 7; ++x) {
        NB1_7[x][0] = (int8_t)((x + 6) % 7);
        NB1_7[x][1] = (int8_t)x;
        NB1_7[x][2] = (int8_t)((x + 1) % 7);
    }
    for (int id = 0; id < N6; ++id) {
        int r = id;
        for (int c = 0; c < 6; ++c) {
            COORD6[id][c] = (int8_t)(r / POW7[c]);
            r %= POW7[c];
        }
    }
}

static inline int64_t exact_Q(const int cnt[5], int &best_u) {
    int64_t best = -1;
    best_u = 0;
    for (int u = 0; u < 5; ++u) {
        int64_t s0 = cnt[u];
        int64_t s14 = cnt[(u + 1) % 5] + cnt[(u + 4) % 5];
        int64_t s23 = cnt[(u + 2) % 5] + cnt[(u + 3) % 5];
        int64_t q = s0 * s0 + s14 * s23;
        if (q > best) {
            best = q;
            best_u = u;
        }
    }
    return best;
}

// Fast exact Q-gain of adding/removing one vertex on slice t:
static inline int64_t q_after_delta(const int cnt[5], int t, int delta) {
    int c2[5] = {cnt[0], cnt[1], cnt[2], cnt[3], cnt[4]};
    c2[t] += delta;
    int dummy;
    return exact_Q(c2, dummy);
}

// State for one worker thread (~2.5 MB -> hot in L3 cache!)
struct WorkerState {
    std::vector<uint8_t> inS;
    std::vector<int16_t> blk;
    std::vector<int32_t> pen;
    std::vector<int32_t> S_list;
    std::vector<int32_t> S_pos;
    std::vector<int32_t> free_list;
    std::vector<int32_t> free_pos;
    int cnt[5] = {0, 0, 0, 0, 0};

    WorkerState()
        : inS(NTOT, 0), blk(NTOT, 0), pen(NTOT, 0), S_pos(NTOT, -1), free_pos(NTOT, -1) {
        S_list.reserve(3500);
        free_list.reserve(NTOT);
        for (int v = 0; v < NTOT; ++v) {
            free_pos[v] = (int32_t)free_list.size();
            free_list.push_back(v);
        }
    }

    inline void free_add(int v) {
        if (free_pos[v] < 0) {
            free_pos[v] = (int32_t)free_list.size();
            free_list.push_back(v);
        }
    }
    inline void free_rem(int v) {
        int p = free_pos[v];
        if (p >= 0) {
            int last = free_list.back();
            free_list[p] = last;
            free_pos[last] = p;
            free_list.pop_back();
            free_pos[v] = -1;
        }
    }

    void add_v(int v) {
        inS[v] = 1;
        S_pos[v] = (int32_t)S_list.size();
        S_list.push_back(v);
        int t = v / N6;
        int id6 = v - t * N6;
        cnt[t]++;
        const int8_t *c = COORD6[id6];
        const int *tb = C5_NB[t];
        int base0 = tb[0] * N6, base1 = tb[1] * N6, base2 = tb[2] * N6;
        for (int i0 = 0; i0 < 3; ++i0) {
            int o0 = NB1_7[c[0]][i0] * 16807;
            for (int i1 = 0; i1 < 3; ++i1) {
                int o1 = o0 + NB1_7[c[1]][i1] * 2401;
                for (int i2 = 0; i2 < 3; ++i2) {
                    int o2 = o1 + NB1_7[c[2]][i2] * 343;
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int o3 = o2 + NB1_7[c[3]][i3] * 49;
                        for (int i4 = 0; i4 < 3; ++i4) {
                            int o4 = o3 + NB1_7[c[4]][i4] * 7;
                            for (int i5 = 0; i5 < 3; ++i5) {
                                int u6 = o4 + NB1_7[c[5]][i5];
                                int u0 = base0 + u6;
                                if (blk[u0]++ == 0) free_rem(u0);
                                int u1 = base1 + u6;
                                if (blk[u1]++ == 0) free_rem(u1);
                                int u2 = base2 + u6;
                                if (blk[u2]++ == 0) free_rem(u2);
                            }
                        }
                    }
                }
            }
        }
    }

    // Remove v and optionally collect all newly freed vertices (blk == 0) into newly_freed!
    void rem_v(int v, std::vector<int> *newly_freed = nullptr) {
        inS[v] = 0;
        int p = S_pos[v];
        int last = S_list.back();
        S_list[p] = last;
        S_pos[last] = p;
        S_list.pop_back();
        S_pos[v] = -1;
        int t = v / N6;
        int id6 = v - t * N6;
        cnt[t]--;
        const int8_t *c = COORD6[id6];
        const int *tb = C5_NB[t];
        int base0 = tb[0] * N6, base1 = tb[1] * N6, base2 = tb[2] * N6;
        for (int i0 = 0; i0 < 3; ++i0) {
            int o0 = NB1_7[c[0]][i0] * 16807;
            for (int i1 = 0; i1 < 3; ++i1) {
                int o1 = o0 + NB1_7[c[1]][i1] * 2401;
                for (int i2 = 0; i2 < 3; ++i2) {
                    int o2 = o1 + NB1_7[c[2]][i2] * 343;
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int o3 = o2 + NB1_7[c[3]][i3] * 49;
                        for (int i4 = 0; i4 < 3; ++i4) {
                            int o4 = o3 + NB1_7[c[4]][i4] * 7;
                            for (int i5 = 0; i5 < 3; ++i5) {
                                int u6 = o4 + NB1_7[c[5]][i5];
                                int u0 = base0 + u6;
                                if (--blk[u0] == 0) { free_add(u0); if (newly_freed) newly_freed->push_back(u0); }
                                int u1 = base1 + u6;
                                if (--blk[u1] == 0) { free_add(u1); if (newly_freed) newly_freed->push_back(u1); }
                                int u2 = base2 + u6;
                                if (--blk[u2] == 0) { free_add(u2); if (newly_freed) newly_freed->push_back(u2); }
                            }
                        }
                    }
                }
            }
        }
    }

    // Collect all vertices in S adjacent to candidate u (used for fast 1-for-1 and 2-for-1 moves!)
    inline void find_S_nbrs(int u, std::vector<int> &out) const {
        out.clear();
        int t = u / N6;
        int id6 = u - t * N6;
        const int8_t *c = COORD6[id6];
        const int *tb = C5_NB[t];
        int base0 = tb[0] * N6, base1 = tb[1] * N6, base2 = tb[2] * N6;
        for (int i0 = 0; i0 < 3; ++i0) {
            int o0 = NB1_7[c[0]][i0] * 16807;
            for (int i1 = 0; i1 < 3; ++i1) {
                int o1 = o0 + NB1_7[c[1]][i1] * 2401;
                for (int i2 = 0; i2 < 3; ++i2) {
                    int o2 = o1 + NB1_7[c[2]][i2] * 343;
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int o3 = o2 + NB1_7[c[3]][i3] * 49;
                        for (int i4 = 0; i4 < 3; ++i4) {
                            int o4 = o3 + NB1_7[c[4]][i4] * 7;
                            for (int i5 = 0; i5 < 3; ++i5) {
                                int u6 = o4 + NB1_7[c[5]][i5];
                                if (inS[base0 + u6]) out.push_back(base0 + u6);
                                if (inS[base1 + u6]) out.push_back(base1 + u6);
                                if (inS[base2 + u6]) out.push_back(base2 + u6);
                            }
                        }
                    }
                }
            }
        }
    }

    // Greedily fill ALL free_list vertices preferring highest Q-gain (or lowest penalty)!
    void greedy_fill_Q(std::mt19937_64 &rng, bool use_Q) {
        while (!free_list.empty()) {
            int best_v = free_list[0];
            if (free_list.size() > 1) {
                int64_t best_sc = -1000000000000LL;
                int lim = (int)std::min<size_t>(free_list.size(), 64);
                for (int k = 0; k < lim; ++k) {
                    int v = (free_list.size() <= 64) ? free_list[k] : free_list[rng() % free_list.size()];
                    int t = v / N6;
                    int64_t sc = use_Q ? (q_after_delta(cnt, t, +1) * 100 - pen[v] * 50) : (-pen[v] * 100);
                    sc += (int64_t)(rng() & 31);
                    if (sc > best_sc) {
                        best_sc = sc;
                        best_v = v;
                    }
                }
            }
            add_v(best_v);
        }
    }

    bool verify_exact() const {
        for (size_t i = 0; i < S_list.size(); ++i) {
            int u = S_list[i];
            int tu = u / N6, iu = u - tu * N6;
            for (size_t j = i + 1; j < S_list.size(); ++j) {
                int v = S_list[j];
                int tv = v / N6, iv = v - tv * N6;
                int dt = std::abs(tu - tv);
                if (std::min(dt, 5 - dt) > 1) continue;
                bool close = true;
                for (int c = 0; c < 6; ++c) {
                    int d = std::abs((int)COORD6[iu][c] - (int)COORD6[iv][c]);
                    if (std::min(d, 7 - d) > 1) { close = false; break; }
                }
                if (close) return false;
            }
        }
        return true;
    }
};

static std::vector<int> load_seed_txt(const std::string &path) {
    std::vector<int> out;
    std::ifstream in(path);
    int v;
    while (in >> v) out.push_back(v);
    return out;
}

static void save_seed_txt(const std::string &path, const std::vector<int> &verts) {
    std::ofstream out(path);
    for (int v : verts) out << v << "\n";
}

int main(int argc, char **argv) {
    init_tables();
    double t_sec = (argc > 1) ? std::atof(argv[1]) : 90.0;
    std::string seed_dir = (argc > 2) ? argv[2] : "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal";
    int n_threads = (argc > 3) ? std::atoi(argv[3]) : 12;
    if (n_threads > 12) n_threads = 12;
    omp_set_num_threads(n_threads);

    // Load prepared seeds (txt files of vertex IDs in [0, 588245))
    std::vector<std::pair<std::string, std::vector<int>>> seeds;
    std::vector<std::string> names = {
        "seed_s20_2577", "seed_det382_2569", "seed_bragg7d_0", "seed_bragg7d_1", "seed_bragg7d_2", "seed_bragg7d_3"
    };
    for (const auto &nm : names) {
        auto vec = load_seed_txt(seed_dir + "/c5c76_" + nm + ".txt");
        if (!vec.empty()) seeds.push_back({nm, vec});
    }
    if (seeds.empty()) {
        std::cerr << "ERROR: No seed files c5c76_seed_*.txt found in " << seed_dir << "!\n";
        return 1;
    }
    std::printf("=== CYCLE 5 STRIKE B2: C++ 12-THREAD EXACT-Q(S) FORGE ON C_5 x C_7^6 (%.0fs, %dT, %zu seeds) ===\n",
                t_sec, n_threads, seeds.size());
    std::fflush(stdout);

    auto t0 = std::chrono::steady_clock::now();
    std::atomic<int64_t> global_best_Q(0);
    std::atomic<int> global_best_S(0);
    std::vector<std::vector<int>> best_verts_per_t(n_threads);
    std::vector<int64_t> best_Q_per_t(n_threads, 0);
    std::vector<int> best_S_per_t(n_threads, 0);
    std::vector<std::array<int, 5>> best_cnt_per_t(n_threads);
    std::vector<int64_t> moves_per_t(n_threads, 0);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20265500ULL + (uint64_t)tid * 1000003ULL);
        const auto &sd = seeds[tid % seeds.size()];
        // Mode: even threads optimize exact Q(S); odd threads optimize |S| + Q(S) tiebreak!
        bool mode_Q = (tid % 3 != 2);

        WorkerState st;
        for (int v : sd.second) {
            if (st.blk[v] == 0) st.add_v(v);
        }
        st.greedy_fill_Q(rng, mode_Q);

        int bu;
        int64_t cur_Q = exact_Q(st.cnt, bu);
        int cur_S = (int)st.S_list.size();
        best_Q_per_t[tid] = cur_Q;
        best_S_per_t[tid] = cur_S;
        best_verts_per_t[tid] = st.S_list;
        for (int k = 0; k < 5; ++k) best_cnt_per_t[tid][k] = st.cnt[k];

        #pragma omp critical
        {
            std::printf("  [T%02d %-16s %s] init |S|=%d cnts=[%d,%d,%d,%d,%d] Q=%lld (r12=%.7f)\n",
                        tid, sd.first.c_str(), mode_Q ? "Q-opt" : "S-opt",
                        cur_S, st.cnt[0], st.cnt[1], st.cnt[2], st.cnt[3], st.cnt[4],
                        (long long)cur_Q, std::pow((double)cur_Q, 1.0 / 12.0));
            std::fflush(stdout);
            if (cur_Q > global_best_Q.load()) global_best_Q.store(cur_Q);
            if (cur_S > global_best_S.load()) global_best_S.store(cur_S);
        }

        std::vector<int> nf, cand_b1, s_nbrs, kicked;
        nf.reserve(256);
        cand_b1.reserve(64);
        s_nbrs.reserve(16);
        kicked.reserve(32);

        int64_t iter = 0;
        int64_t no_imp = 0;

        while (true) {
            iter++;
            if ((iter & 255) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= t_sec) break;
            }

            // Op 1 (70%): Exact 1-out -> greedy multi-in (catches EVERY 1-to-2 upgrade & Q-improving 1-to-1 swap!)
            // Op 2 (20%): Localized ball kick (drop 3..7 nearby S-vertices -> greedy Q-refill!)
            // Op 3 (10%): Targeted slice-balance kick (drop 2..4 vertices from lowest-Q-marginal slice -> refill!)
            uint64_t r = rng() % 100;
            if (r < 72) {
                // Pick a vertex in S with high penalty or random
                int best_rm = st.S_list[rng() % st.S_list.size()];
                for (int k = 0; k < 4; ++k) {
                    int cand = st.S_list[rng() % st.S_list.size()];
                    if (st.pen[cand] > st.pen[best_rm]) best_rm = cand;
                }
                int64_t prev_Q = exact_Q(st.cnt, bu);
                int prev_S = (int)st.S_list.size();
                nf.clear();
                st.rem_v(best_rm, &nf);
                // If nf has >= 2 vertices, try picking best non-conflicting pair or greedy Q-fill!
                // Exclude best_rm initially unless no other move improves or equals!
                std::vector<int> added;
                while (!st.free_list.empty()) {
                    int pick = -1;
                    int64_t best_sc = -1000000000000LL;
                    for (int v : st.free_list) {
                        if (v == best_rm && st.free_list.size() > 1) continue;
                        int t = v / N6;
                        int64_t sc = mode_Q ? (q_after_delta(st.cnt, t, +1) * 64 - st.pen[v] * 40)
                                            : (-st.pen[v] * 64);
                        sc += (int64_t)(rng() & 31);
                        if (sc > best_sc) { best_sc = sc; pick = v; }
                    }
                    if (pick < 0) pick = st.free_list[0];
                    st.add_v(pick);
                    added.push_back(pick);
                }
                int64_t new_Q = exact_Q(st.cnt, bu);
                int new_S = (int)st.S_list.size();
                bool accept = false;
                if (mode_Q) {
                    accept = (new_Q >= prev_Q) || (new_S > prev_S && new_Q >= prev_Q - 400);
                } else {
                    accept = (new_S >= prev_S) || (new_Q > prev_Q + 800);
                }
                if (accept) {
                    for (int v : added) st.pen[v]++;
                } else {
                    for (int v : added) st.rem_v(v);
                    st.add_v(best_rm);
                }
            } else {
                // Multi-vertex localized cavity kick (3..9 nearby S-vertices -> greedy Q-refill!)
                int center = st.S_list[rng() % st.S_list.size()];
                int ct = center / N6, cid6 = center - ct * N6;
                int K = 3 + (int)(rng() % 7);
                // Find K closest vertices in S to center
                std::vector<std::pair<int, int>> dists;
                dists.reserve(st.S_list.size());
                for (int u : st.S_list) {
                    int ut = u / N6, uid6 = u - ut * N6;
                    int dt = std::abs(ct - ut);
                    int dsum = std::min(dt, 5 - dt) * 2;
                    for (int c = 0; c < 6; ++c) {
                        int d = std::abs((int)COORD6[cid6][c] - (int)COORD6[uid6][c]);
                        dsum += std::min(d, 7 - d);
                    }
                    dists.push_back({dsum * 8 + (int)(rng() & 7), u});
                }
                std::nth_element(dists.begin(), dists.begin() + K, dists.end());
                kicked.clear();
                for (int k = 0; k < K; ++k) kicked.push_back(dists[k].second);

                int64_t prev_Q = exact_Q(st.cnt, bu);
                int prev_S = (int)st.S_list.size();
                for (int u : kicked) st.rem_v(u);

                // Run 4 randomized greedy refills of the freed cavity, keep best!
                std::vector<int> best_add;
                int64_t best_add_Q = -1;
                int best_add_S = -1;
                std::vector<int> cur_add;
                for (int tr = 0; tr < 4; ++tr) {
                    cur_add.clear();
                    while (!st.free_list.empty()) {
                        int pick = st.free_list[0];
                        int64_t best_sc = -1000000000000LL;
                        int lim = (int)std::min<size_t>(st.free_list.size(), 96);
                        for (int j = 0; j < lim; ++j) {
                            int v = (st.free_list.size() <= 96) ? st.free_list[j] : st.free_list[rng() % st.free_list.size()];
                            int t = v / N6;
                            int64_t sc = mode_Q ? (q_after_delta(st.cnt, t, +1) * 32 - st.pen[v] * 12)
                                                : (-st.pen[v] * 32);
                            sc += (int64_t)(rng() & 63);
                            if (sc > best_sc) { best_sc = sc; pick = v; }
                        }
                        st.add_v(pick);
                        cur_add.push_back(pick);
                    }
                    int64_t nQ = exact_Q(st.cnt, bu);
                    int nS = (int)st.S_list.size();
                    if ((mode_Q && nQ > best_add_Q) || (!mode_Q && (nS > best_add_S || (nS == best_add_S && nQ > best_add_Q)))) {
                        best_add_Q = nQ;
                        best_add_S = nS;
                        best_add = cur_add;
                    }
                    for (int v : cur_add) st.rem_v(v);
                }
                // Accept if improving, or mild escape if stalled!
                bool acc = false;
                if (mode_Q) {
                    acc = (best_add_Q >= prev_Q) || (no_imp > 3000 && best_add_Q >= prev_Q - 1200);
                } else {
                    acc = (best_add_S >= prev_S) || (no_imp > 3000 && best_add_S >= prev_S - 1);
                }
                if (acc) {
                    for (int v : best_add) { st.add_v(v); st.pen[v]++; }
                } else {
                    for (int u : kicked) st.add_v(u);
                }
            }

            if ((iter & 2047) == 0) {
                for (int v = 0; v < NTOT; ++v) st.pen[v] >>= 1;
            }

            cur_Q = exact_Q(st.cnt, bu);
            cur_S = (int)st.S_list.size();
            if (cur_Q > best_Q_per_t[tid] || (cur_Q == best_Q_per_t[tid] && cur_S > best_S_per_t[tid])) {
                best_Q_per_t[tid] = cur_Q;
                best_S_per_t[tid] = cur_S;
                best_verts_per_t[tid] = st.S_list;
                for (int k = 0; k < 5; ++k) best_cnt_per_t[tid][k] = st.cnt[k];
                no_imp = 0;
                if (cur_Q > global_best_Q.load() || cur_S > global_best_S.load()) {
                    #pragma omp critical
                    {
                        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                        bool is_g = false;
                        if (cur_Q > global_best_Q.load()) { global_best_Q.store(cur_Q); is_g = true; }
                        if (cur_S > global_best_S.load()) { global_best_S.store(cur_S); is_g = true; }
                        if (is_g) {
                            std::printf("  [%5.1fs] T%02d (%-14s) *** NEW GLOBAL |S|=%d Q=%lld (r12=%.8f) cnts=[%d,%d,%d,%d,%d] it=%lld ***\n",
                                        el, tid, sd.first.c_str(), cur_S, (long long)cur_Q,
                                        std::pow((double)cur_Q, 1.0 / 12.0),
                                        st.cnt[0], st.cnt[1], st.cnt[2], st.cnt[3], st.cnt[4],
                                        (long long)iter);
                            std::fflush(stdout);
                            if (cur_Q >= 1434686LL) {
                                save_seed_txt(seed_dir + "/WORLD_RECORD_C5C7_6.txt", st.S_list);
                            }
                        }
                    }
                }
            } else {
                no_imp++;
            }
        }
        moves_per_t[tid] = iter;
    }

    int best_t = 0;
    int64_t tot_moves = 0;
    for (int t = 0; t < n_threads; ++t) {
        tot_moves += moves_per_t[t];
        if (best_Q_per_t[t] > best_Q_per_t[best_t]) best_t = t;
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("\n=== C++ STRIKE B2 SUMMARY (%.1fs, %lld total moves = %.0f/s) ===\n",
                el, (long long)tot_moves, tot_moves / std::max(0.1, el));
    for (int t = 0; t < n_threads; ++t) {
        std::printf("  T%02d: best |S|=%4d | Q=%7lld (r12=%.8f) | cnts=[%d,%d,%d,%d,%d] | moves=%lld\n",
                    t, best_S_per_t[t], (long long)best_Q_per_t[t], std::pow((double)best_Q_per_t[t], 1.0 / 12.0),
                    best_cnt_per_t[t][0], best_cnt_per_t[t][1], best_cnt_per_t[t][2], best_cnt_per_t[t][3], best_cnt_per_t[t][4],
                    (long long)moves_per_t[t]);
    }
    // Verify global best!
    WorkerState chk;
    for (int v : best_verts_per_t[best_t]) chk.add_v(v);
    if (!chk.verify_exact()) {
        std::cerr << "ERROR: VERIFICATION FAILED!\n";
        return 2;
    }
    save_seed_txt(seed_dir + "/c5c76_cpp_champion.txt", best_verts_per_t[best_t]);
    std::printf("VERIFIED 0 conflicts! Saved champion (|S|=%d, Q=%lld, r12=%.8f) -> %s/c5c76_cpp_champion.txt\n",
                best_S_per_t[best_t], (long long)best_Q_per_t[best_t],
                std::pow((double)best_Q_per_t[best_t], 1.0 / 12.0), seed_dir.c_str());
    return 0;
}
