// Factorized Strong-Product Min-Conflict Superfluid Tabu Solver (A ⊠ B)
// O(1) incremental conflict-degree buckets bucket[hi][0..3] and conf_S_list
// with factorized closed-neighborhood loops N_A[u] x N_B[v].

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <string>
#include <vector>

struct FastRNG {
    uint64_t s[2];
    explicit FastRNG(uint64_t seed = 1) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 2; ++i) {
            z += 0x9e3779b97f4a7c15ULL;
            uint64_t x = z;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            s[i] = x ^ (x >> 31);
            if (s[i] == 0) s[i] = 0x123456789abcdefULL + i;
        }
    }
    inline uint64_t next_u64() {
        uint64_t s1 = s[0];
        const uint64_t s0 = s[1];
        s[0] = s0;
        s1 ^= s1 << 23;
        s[1] = s1 ^ s0 ^ (s1 >> 18) ^ (s0 >> 5);
        return s[1] + s0;
    }
    inline uint32_t next_u32() { return static_cast<uint32_t>(next_u64() >> 32); }
    inline int rand_int(int n) {
        return static_cast<int>((static_cast<uint64_t>(next_u32()) * static_cast<uint64_t>(n)) >> 32);
    }
};

struct GraphData {
    int nA = 0;
    int nB = 0;
    int N = 0;
    int w_min = 0;
    int w_max = 0;
    bool has_small = false;
    std::vector<int> offA, nbrA; // closed neighborhoods including self
    std::vector<int> offB, nbrB; // closed neighborhoods including self
    std::vector<int> wB;
    std::vector<uint8_t> hiB;    // 1 iff wB[v] == w_max
    std::vector<int> seed;
    std::vector<int> degA, degB;
};

static GraphData load_graph(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        std::cerr << "Failed to open graph binary: " << path << "\n";
        std::exit(1);
    }
    auto read_i32 = [&](int32_t& v) { in.read(reinterpret_cast<char*>(&v), sizeof(int32_t)); };
    auto read_vec = [&](std::vector<int>& dst, size_t cnt) {
        dst.resize(cnt);
        if (cnt > 0) {
            in.read(reinterpret_cast<char*>(dst.data()), static_cast<std::streamsize>(cnt * sizeof(int32_t)));
        }
    };

    int32_t nA = 0, nB = 0, seed_len = 0;
    read_i32(nA);
    read_i32(nB);
    read_i32(seed_len);

    GraphData g;
    g.nA = nA;
    g.nB = nB;
    g.N = nA * nB;

    read_vec(g.offA, static_cast<size_t>(nA) + 1);
    read_vec(g.nbrA, static_cast<size_t>(g.offA.back()));
    read_vec(g.offB, static_cast<size_t>(nB) + 1);
    read_vec(g.nbrB, static_cast<size_t>(g.offB.back()));
    read_vec(g.wB, static_cast<size_t>(nB));
    read_vec(g.seed, static_cast<size_t>(seed_len));

    if (!in) {
        std::cerr << "Truncated graph binary: " << path << "\n";
        std::exit(1);
    }

    g.w_min = g.wB[0];
    g.w_max = g.wB[0];
    for (int v = 1; v < nB; ++v) {
        g.w_min = std::min(g.w_min, g.wB[v]);
        g.w_max = std::max(g.w_max, g.wB[v]);
    }
    g.has_small = (g.w_min < g.w_max);
    g.hiB.resize(nB);
    for (int v = 0; v < nB; ++v) {
        g.hiB[v] = (g.wB[v] == g.w_max) ? 1 : 0;
    }

    g.degA.resize(nA);
    for (int u = 0; u < nA; ++u) g.degA[u] = g.offA[u + 1] - g.offA[u];
    g.degB.resize(nB);
    for (int v = 0; v < nB; ++v) g.degB[v] = g.offB[v + 1] - g.offB[v];

    return g;
}

struct SuperfluidState {
    const GraphData& g;
    FastRNG rng;

    std::vector<uint8_t> in_S;
    std::vector<uint16_t> conf;
    std::vector<int32_t> tabu_until;

    std::vector<int> S_list, S_pos;
    std::vector<int> conf_S_list, conf_S_pos;
    std::vector<int> bucket[2][4];
    std::vector<int> b_pos;

    int cur_w = 0;
    int s_edges = 0;

    SuperfluidState(const GraphData& gd, uint64_t seed)
        : g(gd),
          rng(seed),
          in_S(gd.N, 0),
          conf(gd.N, 0),
          tabu_until(gd.N, 0),
          S_pos(gd.N, -1),
          conf_S_pos(gd.N, -1),
          b_pos(gd.N, -1) {
        S_list.reserve(gd.N / 4 + 16);
        conf_S_list.reserve(256);
        for (int h = 0; h < 2; ++h) {
            for (int d = 0; d < 4; ++d) {
                bucket[h][d].reserve(gd.N / 4 + 16);
            }
        }
        clear_to_empty();
    }

    static inline void vec_add(std::vector<int>& vec, std::vector<int>& pos, int x) {
        pos[x] = static_cast<int>(vec.size());
        vec.push_back(x);
    }

    static inline void vec_del(std::vector<int>& vec, std::vector<int>& pos, int x) {
        int p = pos[x];
        if (p < 0) return;
        int last = vec.back();
        vec[p] = last;
        pos[last] = p;
        vec.pop_back();
        pos[x] = -1;
    }

    inline int hi_of(int x) const { return g.hiB[x % g.nB]; }
    inline int w_of(int x) const { return g.wB[x % g.nB]; }

    void clear_to_empty() {
        std::fill(in_S.begin(), in_S.end(), 0);
        std::fill(conf.begin(), conf.end(), 0);
        std::fill(tabu_until.begin(), tabu_until.end(), 0);
        std::fill(S_pos.begin(), S_pos.end(), -1);
        std::fill(conf_S_pos.begin(), conf_S_pos.end(), -1);
        S_list.clear();
        conf_S_list.clear();
        for (int h = 0; h < 2; ++h) {
            for (int d = 0; d < 4; ++d) {
                bucket[h][d].clear();
            }
        }
        for (int x = 0; x < g.N; ++x) {
            int h = g.hiB[x % g.nB];
            b_pos[x] = static_cast<int>(bucket[h][0].size());
            bucket[h][0].push_back(x);
        }
        cur_w = 0;
        s_edges = 0;
    }

    inline void add_to_S(int x) {
        int u = x / g.nB;
        int v = x % g.nB;
        int hx = g.hiB[v];
        if (conf[x] < 4) {
            vec_del(bucket[hx][conf[x]], b_pos, x);
        }
        in_S[x] = 1;
        vec_add(S_list, S_pos, x);
        cur_w += g.wB[v];
        s_edges += conf[x];
        if (conf[x] > 0) {
            vec_add(conf_S_list, conf_S_pos, x);
        }

        const int* nA_ptr = g.nbrA.data();
        const int* nB_ptr = g.nbrB.data();
        const uint8_t* hiB_ptr = g.hiB.data();
        const int a0 = g.offA[u], a1 = g.offA[u + 1];
        const int b0 = g.offB[v], b1 = g.offB[v + 1];
        for (int pa = a0; pa < a1; ++pa) {
            int base = nA_ptr[pa] * g.nB;
            for (int pb = b0; pb < b1; ++pb) {
                int vb = nB_ptr[pb];
                int y = base + vb;
                if (y == x) continue;
                uint16_t old_c = conf[y]++;
                if (in_S[y]) {
                    if (old_c == 0) {
                        vec_add(conf_S_list, conf_S_pos, y);
                    }
                } else {
                    int hy = hiB_ptr[vb];
                    if (old_c < 4) {
                        vec_del(bucket[hy][old_c], b_pos, y);
                    }
                    if (old_c + 1 < 4) {
                        vec_add(bucket[hy][old_c + 1], b_pos, y);
                    }
                }
            }
        }
    }

    inline void remove_from_S(int x) {
        vec_del(S_list, S_pos, x);
        if (conf[x] > 0) {
            vec_del(conf_S_list, conf_S_pos, x);
        }
        int u = x / g.nB;
        int v = x % g.nB;
        int hx = g.hiB[v];
        in_S[x] = 0;
        cur_w -= g.wB[v];
        s_edges -= conf[x];
        if (conf[x] < 4) {
            vec_add(bucket[hx][conf[x]], b_pos, x);
        }

        const int* nA_ptr = g.nbrA.data();
        const int* nB_ptr = g.nbrB.data();
        const uint8_t* hiB_ptr = g.hiB.data();
        const int a0 = g.offA[u], a1 = g.offA[u + 1];
        const int b0 = g.offB[v], b1 = g.offB[v + 1];
        for (int pa = a0; pa < a1; ++pa) {
            int base = nA_ptr[pa] * g.nB;
            for (int pb = b0; pb < b1; ++pb) {
                int vb = nB_ptr[pb];
                int y = base + vb;
                if (y == x) continue;
                uint16_t new_c = --conf[y];
                if (in_S[y]) {
                    if (new_c == 0) {
                        vec_del(conf_S_list, conf_S_pos, y);
                    }
                } else {
                    int hy = hiB_ptr[vb];
                    if (new_c + 1 < 4) {
                        vec_del(bucket[hy][new_c + 1], b_pos, y);
                    }
                    if (new_c < 4) {
                        vec_add(bucket[hy][new_c], b_pos, y);
                    }
                }
            }
        }
    }

    void load_solution(const std::vector<int>& sol) {
        clear_to_empty();
        for (int x : sol) {
            if (x < 0 || x >= g.N || in_S[x]) {
                std::cerr << "Invalid/duplicate vertex in load_solution: " << x << "\n";
                std::exit(1);
            }
            add_to_S(x);
        }
    }

    void greedy_pack_free(bool min_deg_bias = false) {
        for (int h = 1; h >= 0; --h) {
            while (!bucket[h][0].empty()) {
                int sz = static_cast<int>(bucket[h][0].size());
                int best_x = bucket[h][0][rng.rand_int(sz)];
                if (min_deg_bias && sz > 1) {
                    int K = std::min(sz, 16);
                    int best_sc = 0x7fffffff;
                    for (int k = 0; k < K; ++k) {
                        int y = (sz <= 16) ? bucket[h][0][k] : bucket[h][0][rng.rand_int(sz)];
                        int sc = (g.degA[y / g.nB] * g.degB[y % g.nB]) * 64 + rng.rand_int(64);
                        if (sc < best_sc) {
                            best_sc = sc;
                            best_x = y;
                        }
                    }
                }
                add_to_S(best_x);
            }
        }
    }

    void verify_state() const {
        std::vector<uint16_t> chk_conf(g.N, 0);
        std::vector<uint8_t> chk_in(g.N, 0);
        int chk_w = 0;
        long long chk_e2 = 0;
        for (int x : S_list) {
            if (x < 0 || x >= g.N || !in_S[x] || chk_in[x]) {
                std::cerr << "verify_state: bad S_list entry\n";
                std::exit(1);
            }
            chk_in[x] = 1;
            int u = x / g.nB;
            int v = x % g.nB;
            chk_w += g.wB[v];
            for (int pa = g.offA[u]; pa < g.offA[u + 1]; ++pa) {
                int base = g.nbrA[pa] * g.nB;
                for (int pb = g.offB[v]; pb < g.offB[v + 1]; ++pb) {
                    int y = base + g.nbrB[pb];
                    if (y == x) continue;
                    chk_conf[y]++;
                }
            }
        }
        int chk_conf_s = 0;
        int chk_bkt[2][4] = {{0, 0, 0, 0}, {0, 0, 0, 0}};
        for (int y = 0; y < g.N; ++y) {
            if (chk_in[y] != in_S[y] || chk_conf[y] != conf[y]) {
                std::cerr << "verify_state: conf/in_S mismatch at y=" << y << "\n";
                std::exit(1);
            }
            if (chk_in[y]) {
                chk_e2 += chk_conf[y];
                if (chk_conf[y] > 0) {
                    if (conf_S_pos[y] < 0) { std::cerr << "verify_state: missing conf_S\n"; std::exit(1); }
                    chk_conf_s++;
                } else {
                    if (conf_S_pos[y] != -1) { std::cerr << "verify_state: stale conf_S\n"; std::exit(1); }
                }
                if (b_pos[y] != -1) { std::cerr << "verify_state: S vertex in bucket\n"; std::exit(1); }
            } else {
                if (chk_conf[y] < 4) {
                    int hy = g.hiB[y % g.nB];
                    if (b_pos[y] < 0 || b_pos[y] >= static_cast<int>(bucket[hy][chk_conf[y]].size()) ||
                        bucket[hy][chk_conf[y]][b_pos[y]] != y) {
                        std::cerr << "verify_state: bucket mismatch at y=" << y << "\n";
                        std::exit(1);
                    }
                    chk_bkt[hy][chk_conf[y]]++;
                } else {
                    if (b_pos[y] != -1) { std::cerr << "verify_state: >=4 vertex in bucket\n"; std::exit(1); }
                }
            }
        }
        if (chk_w != cur_w || (chk_e2 / 2) != s_edges || chk_conf_s != static_cast<int>(conf_S_list.size())) {
            std::cerr << "verify_state: scalar mismatch w=" << cur_w << "/" << chk_w
                      << " e=" << s_edges << "/" << (chk_e2 / 2) << "\n";
            std::exit(1);
        }
        for (int h = 0; h < 2; ++h) {
            for (int d = 0; d < 4; ++d) {
                if (chk_bkt[h][d] != static_cast<int>(bucket[h][d].size())) {
                    std::cerr << "verify_state: bucket size mismatch\n";
                    std::exit(1);
                }
            }
        }
    }

    int pick_from_bucket(int hi, int d, int skip_v, int step, int e_after, int min_edges_at_W) {
        const auto& bkt = bucket[hi][d];
        int sz = static_cast<int>(bkt.size());
        if (sz == 0) return -1;
        const int K = (sz <= 64) ? sz : 48;
        int best_u = -1;
        int best_tie = 0x7fffffff;
        bool aspire = (e_after + d == 0) || (e_after + d < min_edges_at_W);
        for (int k = 0; k < K; ++k) {
            int u = (sz <= 64) ? bkt[k] : bkt[rng.rand_int(sz)];
            if (u == skip_v) continue;
            if (!aspire && tabu_until[u] > step) continue;
            int tie = rng.rand_int(100000);
            if (tie < best_tie) {
                best_tie = tie;
                best_u = u;
            }
        }
        return best_u;
    }

    int pick_force_insert_vertex(int small_pen, bool min_deg_bias) {
        if (!bucket[1][0].empty()) {
            return bucket[1][0][rng.rand_int(static_cast<int>(bucket[1][0].size()))];
        }
        if (!bucket[0][0].empty()) {
            return bucket[0][0][rng.rand_int(static_cast<int>(bucket[0][0].size()))];
        }

        int best_eff = 0x7fffffff;
        for (int d = 1; d <= 3; ++d) {
            if (!bucket[1][d].empty()) best_eff = std::min(best_eff, d * 2);
            if (g.has_small && !bucket[0][d].empty()) best_eff = std::min(best_eff, (d + small_pen) * 2 + 1);
        }

        if (best_eff < 0x7fffffff) {
            // Collect matching non-empty buckets with lowest effective score
            int best_u = -1;
            int64_t best_sc = 0x7fffffffffffffffLL;
            for (int h = 1; h >= 0; --h) {
                for (int d = 1; d <= 3; ++d) {
                    if (bucket[h][d].empty()) continue;
                    int eff = (h == 1) ? (d * 2) : ((d + small_pen) * 2 + 1);
                    if (eff != best_eff) continue;
                    const auto& bkt = bucket[h][d];
                    int sz = static_cast<int>(bkt.size());
                    int K = std::min(sz, 24);
                    for (int k = 0; k < K; ++k) {
                        int u = (sz <= 24) ? bkt[k] : bkt[rng.rand_int(sz)];
                        int64_t sc = min_deg_bias
                            ? (static_cast<int64_t>(g.degA[u / g.nB]) * g.degB[u % g.nB] * 256LL + rng.rand_int(256))
                            : static_cast<int64_t>(rng.rand_int(100000));
                        if (sc < best_sc) {
                            best_sc = sc;
                            best_u = u;
                        }
                    }
                }
            }
            if (best_u >= 0) return best_u;
        }

        // Fallback if all conf <= 3 buckets are empty
        int best_u = -1;
        int64_t best_sc = 0x7fffffffffffffffLL;
        for (int k = 0; k < 64; ++k) {
            int u = rng.rand_int(g.N);
            if (in_S[u]) continue;
            int pen = hi_of(u) ? 0 : small_pen;
            int64_t sc = (static_cast<int64_t>(conf[u] + pen) << 20) + rng.rand_int(1 << 16);
            if (sc < best_sc) {
                best_sc = sc;
                best_u = u;
            }
        }
        return best_u;
    }

    int pick_highest_conf_in_S() {
        int csz = static_cast<int>(conf_S_list.size());
        if (csz == 0) return -1;
        int K = (csz <= 64) ? csz : 64;
        int best_v = -1;
        int64_t best_sc = -1;
        for (int k = 0; k < K; ++k) {
            int v = (csz <= 64) ? conf_S_list[k] : conf_S_list[rng.rand_int(csz)];
            int64_t sc = (static_cast<int64_t>(conf[v]) << 20) +
                         (static_cast<int64_t>(g.w_max - w_of(v)) << 10) + rng.rand_int(1024);
            if (sc > best_sc) {
                best_sc = sc;
                best_v = v;
            }
        }
        return best_v;
    }
};

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <graph.bin> <seconds> <out_sol.txt> [rng_seed]\n";
        return 1;
    }
    std::string bin_path = argv[1];
    double max_sec = std::atof(argv[2]);
    std::string out_path = argv[3];
    uint64_t base_seed = (argc >= 5) ? static_cast<uint64_t>(std::atoll(argv[4])) : 20261208ULL;

    GraphData g = load_graph(bin_path);
    int nthreads = std::min(32, omp_get_max_threads());
    omp_set_num_threads(nthreads);

    std::cout << "[factor_wmis superfluid] nA=" << g.nA << " nB=" << g.nB << " N=" << g.N
              << " w=[" << g.w_min << "," << g.w_max << "] seed_len=" << g.seed.size()
              << " threads=" << nthreads << " budget=" << max_sec << "s\n" << std::flush;

    std::atomic<int> global_best_w{0};
    std::vector<int> global_best_sol;
    std::vector<int> thread_best_w(nthreads, 0);
    std::atomic<uint64_t> total_steps{0};
    auto t0 = std::chrono::steady_clock::now();
    auto last_report = t0;

    if (!g.seed.empty()) {
        SuperfluidState init_st(g, base_seed);
        init_st.load_solution(g.seed);
        init_st.verify_state();
        if (init_st.s_edges != 0) {
            std::cerr << "Initial seed is NOT independent! s_edges=" << init_st.s_edges << "\n";
            return 1;
        }
        init_st.greedy_pack_free(true);
        init_st.verify_state();
        global_best_w.store(init_st.cur_w);
        global_best_sol = init_st.S_list;
        std::ofstream ofs(out_path);
        for (int v : global_best_sol) ofs << v << "\n";
        std::cout << "[init] seed verified w=" << global_best_w.load()
                  << " |S|=" << global_best_sol.size() << "\n" << std::flush;
    }

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        SuperfluidState st(g, base_seed + static_cast<uint64_t>(tid) * 0x9e3779b97f4a7c15ULL + 17ULL);
        int half_thr = nthreads / 2;
        int qtr_thr = half_thr / 2;
        bool is_warm = (tid < half_thr) && !g.seed.empty();
        bool is_cavity = is_warm && (tid >= qtr_thr);
        if (is_warm) {
            st.load_solution(g.seed);
        }
        st.greedy_pack_free((tid & 1) == 0);
        st.verify_state();

        std::vector<int> thr_best_sol = st.S_list;
        int thr_best_w = -1;

        auto snapshot_check = [&]() {
            if (st.s_edges == 0 && st.cur_w > thr_best_w) {
                st.verify_state();
                thr_best_w = st.cur_w;
                thr_best_sol = st.S_list;
                thread_best_w[tid] = thr_best_w;
                if (st.cur_w > global_best_w.load(std::memory_order_relaxed)) {
                    #pragma omp critical (gbest_lock)
                    {
                        if (st.cur_w > global_best_w.load()) {
                            global_best_w.store(st.cur_w);
                            global_best_sol = st.S_list;
                            std::ofstream ofs(out_path);
                            for (int v : global_best_sol) ofs << v << "\n";
                            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                            const char* role = is_warm ? (is_cavity ? "(WC)" : "(WB)") : "(C)";
                            std::cout << "[NEW BEST t=" << el << "s tid=" << tid
                                      << role << "] W=" << st.cur_w
                                      << " |S|=" << global_best_sol.size() << "\n" << std::flush;
                        }
                    }
                }
            }
        };
        snapshot_check();

        int base_tenure = 5 + (tid * 7) % 35;
        int noise_pct = 4 + (tid * 5) % 24;
        int stag_limit = 15000 + (tid % 8) * 15000;
        int small_pen = g.has_small ? ((tid % 3 == 0) ? 0 : ((tid % 3 == 1) ? 1 : 2)) : 0;
        bool min_deg_bias = (tid & 3) == 0;
        int cav_cap = 30 + (tid % 4) * 35;

        // Reusable scratch marks for coherent cavity kicks
        std::vector<uint32_t> markA(g.nA, 0), markB(g.nB, 0);
        uint32_t mark_gen = 1;
        std::vector<int> cav_rem;
        cav_rem.reserve(256);

        int stag = 0;
        int min_edges_at_W = 999999;
        int step = 0;
        uint64_t local_steps = 0;

        while (true) {
            if ((local_steps & 4095ULL) == 0ULL) {
                if (local_steps > 0ULL) {
                    total_steps.fetch_add(4096ULL, std::memory_order_relaxed);
                }
                auto now = std::chrono::steady_clock::now();
                double el = std::chrono::duration<double>(now - t0).count();
                if (el >= max_sec) break;

                if (tid == 0 && std::chrono::duration<double>(now - last_report).count() >= 15.0) {
                    #pragma omp critical (rep_lock)
                    {
                        auto tnow = std::chrono::steady_clock::now();
                        double el_rep = std::chrono::duration<double>(tnow - t0).count();
                        if (std::chrono::duration<double>(tnow - last_report).count() >= 15.0) {
                            last_report = tnow;
                            int wb_max = 0, wc_max = 0, c_max = 0;
                            for (int t = 0; t < nthreads; ++t) {
                                if (t < half_thr && !g.seed.empty()) {
                                    if (t < qtr_thr) wb_max = std::max(wb_max, thread_best_w[t]);
                                    else wc_max = std::max(wc_max, thread_best_w[t]);
                                } else {
                                    c_max = std::max(c_max, thread_best_w[t]);
                                }
                            }
                            uint64_t ts = total_steps.load(std::memory_order_relaxed);
                            std::cout << "[progress t=" << el_rep << "s] global_best=" << global_best_w.load()
                                      << " warm_base=" << wb_max << " warm_cav=" << wc_max
                                      << " cold=" << c_max
                                      << " steps=" << ts << " (" << (ts / std::max(el_rep, 1e-6)) << "/s)\n"
                                      << std::flush;
                        }
                    }
                }
            }

            // Guard step overflow against signed wrap every 1B steps
            if (step > 1000000000) {
                std::fill(st.tabu_until.begin(), st.tabu_until.end(), 0);
                step = 0;
            }
            ++step;
            ++local_steps;

            snapshot_check();

            if (st.s_edges == 0) {
                // Action 1: Force insertion to push W upward
                int u = st.pick_force_insert_vertex(small_pen, min_deg_bias);
                if (u >= 0) {
                    st.add_to_S(u);
                    min_edges_at_W = (st.s_edges > 0) ? st.s_edges : 999999;
                    stag = 0;
                }
            } else if (st.cur_w > thr_best_w + g.w_max + 2 || (stag > stag_limit && st.cur_w > thr_best_w)) {
                // Action 2: Trim excess weight back toward feasibility
                int v = st.pick_highest_conf_in_S();
                if (v >= 0) {
                    st.remove_from_S(v);
                    st.tabu_until[v] = step + base_tenure;
                    min_edges_at_W = (st.s_edges > 0) ? st.s_edges : 999999;
                    stag = 0;
                }
            } else if (stag > 4 * stag_limit) {
                // Long stagnation melt kick
                bool reloaded = false;
                if ((tid & 3) == 0) {
                    std::vector<int> gsnap;
                    int gw = 0;
                    #pragma omp critical (gbest_lock)
                    {
                        gw = global_best_w.load();
                        if (gw > thr_best_w && !global_best_sol.empty()) {
                            gsnap = global_best_sol;
                        }
                    }
                    if (!gsnap.empty()) {
                        st.load_solution(gsnap);
                        thr_best_w = gw;
                        thr_best_sol = gsnap;
                        thread_best_w[tid] = gw;
                        reloaded = true;
                    }
                }
                if (!reloaded && is_cavity && !st.S_list.empty()) {
                    // Coherent localized cavity kick across (A, B) fibers
                    int x0 = !st.conf_S_list.empty()
                        ? st.conf_S_list[st.rng.rand_int(static_cast<int>(st.conf_S_list.size()))]
                        : st.S_list[st.rng.rand_int(static_cast<int>(st.S_list.size()))];
                    int u0 = x0 / g.nB;
                    int v0 = x0 % g.nB;
                    ++mark_gen;
                    if (mark_gen == 0) {
                        std::fill(markA.begin(), markA.end(), 0);
                        std::fill(markB.begin(), markB.end(), 0);
                        mark_gen = 1;
                    }
                    bool mode_slab_B = ((tid & 1) == 0);
                    if (mode_slab_B) {
                        // A x N_B[v0]: all S-vertices with v in N_B[v0]
                        for (int pb = g.offB[v0]; pb < g.offB[v0 + 1]; ++pb) {
                            markB[g.nbrB[pb]] = mark_gen;
                        }
                    } else {
                        // N_A[u0] x N_B^2[v0]: local 2-hop ball in B x 1-hop in A
                        for (int pa = g.offA[u0]; pa < g.offA[u0 + 1]; ++pa) {
                            markA[g.nbrA[pa]] = mark_gen;
                        }
                        for (int pb = g.offB[v0]; pb < g.offB[v0 + 1]; ++pb) {
                            int vb = g.nbrB[pb];
                            markB[vb] = mark_gen;
                            for (int pb2 = g.offB[vb]; pb2 < g.offB[vb + 1]; ++pb2) {
                                markB[g.nbrB[pb2]] = mark_gen;
                            }
                        }
                    }
                    cav_rem.clear();
                    for (int x : st.S_list) {
                        int ux = x / g.nB;
                        int vx = x % g.nB;
                        if (mode_slab_B) {
                            if (markB[vx] == mark_gen) cav_rem.push_back(x);
                        } else {
                            if (markA[ux] == mark_gen && markB[vx] == mark_gen) cav_rem.push_back(x);
                        }
                    }
                    // Shuffle & cap removals to cav_cap
                    int n_rem = static_cast<int>(cav_rem.size());
                    if (n_rem > cav_cap) {
                        for (int i = 0; i < cav_cap; ++i) {
                            int j = i + st.rng.rand_int(n_rem - i);
                            std::swap(cav_rem[i], cav_rem[j]);
                        }
                        n_rem = cav_cap;
                    }
                    for (int i = 0; i < n_rem; ++i) {
                        st.remove_from_S(cav_rem[i]);
                    }
                    st.greedy_pack_free(min_deg_bias);
                } else if (!reloaded) {
                    int k = 5 + st.rng.rand_int(16);
                    for (int i = 0; i < k && !st.S_list.empty(); ++i) {
                        int v = !st.conf_S_list.empty()
                            ? st.conf_S_list[st.rng.rand_int(static_cast<int>(st.conf_S_list.size()))]
                            : st.S_list[st.rng.rand_int(static_cast<int>(st.S_list.size()))];
                        st.remove_from_S(v);
                    }
                }
                min_edges_at_W = (st.s_edges > 0) ? st.s_edges : 999999;
                stag = 0;
            } else {
                // Action 0: Superfluid min-conflict defect swap
                int csz = static_cast<int>(st.conf_S_list.size());
                int v = -1;
                if (csz > 0) {
                    if (st.rng.rand_int(100) < noise_pct) {
                        v = st.conf_S_list[st.rng.rand_int(csz)];
                    } else {
                        v = st.pick_highest_conf_in_S();
                    }
                }
                if (v >= 0) {
                    int wv = st.w_of(v);
                    st.remove_from_S(v);
                    st.tabu_until[v] = step + base_tenure + st.rng.rand_int(11);
                    int e_after = st.s_edges;

                    int u = -1;
                    for (int d = 0; d <= 3; ++d) {
                        u = st.pick_from_bucket(1, d, v, step, e_after, min_edges_at_W);
                        if (u >= 0) break;
                        if (g.has_small) {
                            bool allow_small = (wv < g.w_max) || (d == 0 && e_after == 0 && st.cur_w + g.w_min > thr_best_w);
                            if (allow_small) {
                                u = st.pick_from_bucket(0, d, v, step, e_after, min_edges_at_W);
                                if (u >= 0) break;
                            }
                        }
                    }

                    if (u < 0) {
                        // Fallback scan of 64 random non-S vertices with w(u) >= wv
                        int best_c = 0x7fffffff;
                        int best_nt = -1, best_nt_c = 0x7fffffff;
                        for (int k = 0; k < 64; ++k) {
                            int cand = st.rng.rand_int(g.N);
                            if (cand == v || st.in_S[cand] || st.w_of(cand) < wv) continue;
                            int cc = st.conf[cand];
                            if (st.tabu_until[cand] <= step && cc < best_nt_c) {
                                best_nt_c = cc;
                                best_nt = cand;
                            }
                            if (cc < best_c) {
                                best_c = cc;
                                u = cand;
                            }
                        }
                        if (best_nt >= 0) u = best_nt;
                    }

                    if (u >= 0) {
                        st.add_to_S(u);
                    }
                    if (st.s_edges < min_edges_at_W) {
                        min_edges_at_W = (st.s_edges > 0) ? st.s_edges : 999999;
                        stag = 0;
                    } else {
                        stag++;
                    }
                }
            }
        }
        total_steps.fetch_add(local_steps & 4095ULL, std::memory_order_relaxed);
        snapshot_check();
    }

    double total_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    int wb_best = 0, wc_best = 0, cold_best = 0;
    int half_thr = nthreads / 2;
    int qtr_thr = half_thr / 2;
    for (int t = 0; t < nthreads; ++t) {
        if (t < half_thr && !g.seed.empty()) {
            if (t < qtr_thr) wb_best = std::max(wb_best, thread_best_w[t]);
            else wc_best = std::max(wc_best, thread_best_w[t]);
        } else {
            cold_best = std::max(cold_best, thread_best_w[t]);
        }
    }
    uint64_t ts = total_steps.load();
    std::cout << "[DONE t=" << total_el << "s] global_best=" << global_best_w.load()
              << " |S|=" << global_best_sol.size()
              << " warm_base=" << wb_best << " warm_cav=" << wc_best << " cold=" << cold_best
              << " total_steps=" << ts << " (" << (ts / std::max(total_el, 1e-6)) << "/s)\n" << std::flush;
    return 0;
}
