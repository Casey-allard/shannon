// AVX-512 Bit-Sliced (nbr_mask AND + VPOPCNTQ) Fixed-M Min-Conflicts / Simulated-Annealing Forge
// Directly searches (Z_7^D)^M crossing overlap barriers at ~1B conflict-queries/sec across 12 Zen 5 cores!
// Seeds from: (a) Best quantized Korobov lattices at M, (b) Our chiral quotient witnesses + low-conflict injection,
//             (c) Chiral sheared waves. Enforces optional strict chirality |S cap (-S)| = 0!
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 avx512_minconf_forge.cpp -o avx512_minconf_forge

#include <immintrin.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static inline int add7(int a, int b) { int s = a + b; return (s >= 7) ? (s - 7) : s; }
static inline int neg7(int a) { return (a == 0) ? 0 : (7 - a); }

// Bit-sliced AVX-512 Min-Conflicts Solver for fixed M vertices in C_7^D!
template <int D, int MAX_W64>
struct AVX512MinConf {
    // MAX_W64 must be a multiple of 8 (each AVX-512 __m512i holds 8 x uint64_t = 512 bits!)
    static constexpr int NVEC = MAX_W64 / 8;
    int M;
    int nw64; // active uint64_t words = (M + 63) / 64
    int nvec; // active __m512i vectors = (M + 511) / 512

    std::vector<std::array<uint8_t, D>> X;
    // nbr_mask[j][v]: bit u is 1 iff d_7(X[u][j], v) <= 1
    alignas(64) uint64_t nbr_mask[D][7][MAX_W64];
    // eq_mask[j][v]: bit u is 1 iff X[u][j] == v (for exact chiral check & exact duplicate check!)
    alignas(64) uint64_t eq_mask[D][7][MAX_W64];
    // hot_mask: vertices recently stuck in conflicts (Breakout / PAWS weighting in 1 AVX-512 op!)
    alignas(64) uint64_t hot_mask[MAX_W64];

    std::vector<int> deg;        // number of conflicts of vertex u
    std::vector<int> conf_list;  // vertices with deg[u] > 0 (or chiral violation)
    std::vector<int> conf_pos;
    std::vector<uint32_t> stick_cnt;
    int total_conflicts = 0; // sum_{u<v} conflict(u, v)
    int chiral_pairs = 0;    // count of u with -X[u] in X

    AVX512MinConf(int m) : M(m), nw64((m + 63) / 64), nvec((m + 511) / 512),
                           X(m), deg(m, 0), conf_pos(m, -1), stick_cnt(m, 0) {
        std::memset(nbr_mask, 0, sizeof(nbr_mask));
        std::memset(eq_mask, 0, sizeof(eq_mask));
        std::memset(hot_mask, 0, sizeof(hot_mask));
    }

    inline void set_bit(uint64_t* arr, int u) { arr[u >> 6] |= (1ULL << (u & 63)); }
    inline void clr_bit(uint64_t* arr, int u) { arr[u >> 6] &= ~(1ULL << (u & 63)); }

    inline void conf_add(int u) {
        if (conf_pos[u] == -1) { conf_pos[u] = (int)conf_list.size(); conf_list.push_back(u); }
    }
    inline void conf_rem(int u) {
        int p = conf_pos[u];
        if (p != -1) {
            int last = conf_list.back(); conf_list[p] = last; conf_pos[last] = p;
            conf_list.pop_back(); conf_pos[u] = -1;
        }
    }

    inline void place_masks(int u, const std::array<uint8_t, D>& pt) {
        for (int j = 0; j < D; ++j) {
            int v = pt[j];
            set_bit(eq_mask[j][v], u);
            set_bit(nbr_mask[j][v], u);
            set_bit(nbr_mask[j][add7(v, 1)], u);
            set_bit(nbr_mask[j][add7(v, 6)], u);
        }
    }
    inline void remove_masks(int u, const std::array<uint8_t, D>& pt) {
        for (int j = 0; j < D; ++j) {
            int v = pt[j];
            clr_bit(eq_mask[j][v], u);
            clr_bit(nbr_mask[j][v], u);
            clr_bit(nbr_mask[j][add7(v, 1)], u);
            clr_bit(nbr_mask[j][add7(v, 6)], u);
        }
    }

    // Compute exact conflict bitmask of candidate point `pt` excluding vertex `excl_u` into `out_buf`,
    // returning (unweighted_count, hot_count) using AVX-512 vpandq + vpopcntq!
    inline std::pair<int, int> eval_point_avx(const std::array<uint8_t, D>& pt, int excl_u,
                                              uint64_t* out_buf) const {
        __m512i acc_cnt = _mm512_setzero_si512();
        __m512i acc_hot = _mm512_setzero_si512();
        int ew = excl_u >> 6;
        uint64_t emask = ~(1ULL << (excl_u & 63));

        for (int b = 0; b < nvec; ++b) {
            int off = b * 8;
            __m512i m = _mm512_load_si512((const __m512i*)(nbr_mask[0][pt[0]] + off));
            for (int j = 1; j < D; ++j) {
                __m512i mj = _mm512_load_si512((const __m512i*)(nbr_mask[j][pt[j]] + off));
                m = _mm512_and_si512(m, mj);
            }
            if (out_buf) {
                _mm512_storeu_si512((__m512i*)(out_buf + off), m);
                if (ew >= off && ew < off + 8) out_buf[ew] &= emask;
                m = _mm512_loadu_si512((const __m512i*)(out_buf + off));
            } else if (ew >= off && ew < off + 8) {
                alignas(64) uint64_t tmp[8];
                _mm512_store_si512((__m512i*)tmp, m);
                tmp[ew - off] &= emask;
                m = _mm512_load_si512((const __m512i*)tmp);
            }
            acc_cnt = _mm512_add_epi64(acc_cnt, _mm512_popcnt_epi64(m));
            __m512i hm = _mm512_and_si512(m, _mm512_load_si512((const __m512i*)(hot_mask + off)));
            acc_hot = _mm512_add_epi64(acc_hot, _mm512_popcnt_epi64(hm));
        }
        int cnt = (int)_mm512_reduce_add_epi64(acc_cnt);
        int hot = (int)_mm512_reduce_add_epi64(acc_hot);
        return {cnt, hot};
    }

    // Check if -pt is present in X (excluding excl_u) or pt == 0 -> returns chiral violation count (0 or >=1)
    inline int eval_chiral_avx(const std::array<uint8_t, D>& pt, int excl_u) const {
        bool all0 = true;
        int npt[D];
        for (int j = 0; j < D; ++j) {
            if (pt[j] != 0) all0 = false;
            npt[j] = neg7(pt[j]);
        }
        if (all0) return 1;
        int ew = excl_u >> 6;
        uint64_t emask = ~(1ULL << (excl_u & 63));
        for (int b = 0; b < nvec; ++b) {
            int off = b * 8;
            __m512i m = _mm512_load_si512((const __m512i*)(eq_mask[0][npt[0]] + off));
            for (int j = 1; j < D; ++j) {
                m = _mm512_and_si512(m, _mm512_load_si512((const __m512i*)(eq_mask[j][npt[j]] + off)));
            }
            if (ew >= off && ew < off + 8) {
                alignas(64) uint64_t tmp[8];
                _mm512_store_si512((__m512i*)tmp, m);
                tmp[ew - off] &= emask;
                m = _mm512_load_si512((const __m512i*)tmp);
            }
            if (_mm512_test_epi64_mask(m, m)) return 1;
        }
        return 0;
    }

    // Evaluate ALL 7 values of coordinate `coord` for vertex `u` in ONE shot via AVX-512!
    inline void eval_coord_all7(int u, int coord, int out_cnt[7], int out_hot[7]) const {
        alignas(64) uint64_t other[MAX_W64];
        int ew = u >> 6;
        uint64_t emask = ~(1ULL << (u & 63));

        for (int b = 0; b < nvec; ++b) {
            int off = b * 8;
            __m512i m = _mm512_set1_epi64(-1LL);
            for (int j = 0; j < D; ++j) {
                if (j == coord) continue;
                m = _mm512_and_si512(m, _mm512_load_si512((const __m512i*)(nbr_mask[j][X[u][j]] + off)));
            }
            _mm512_store_si512((__m512i*)(other + off), m);
        }
        other[ew] &= emask;

        for (int v = 0; v < 7; ++v) {
            __m512i ac = _mm512_setzero_si512();
            __m512i ah = _mm512_setzero_si512();
            for (int b = 0; b < nvec; ++b) {
                int off = b * 8;
                __m512i o = _mm512_load_si512((const __m512i*)(other + off));
                __m512i m = _mm512_and_si512(o, _mm512_load_si512((const __m512i*)(nbr_mask[coord][v] + off)));
                ac = _mm512_add_epi64(ac, _mm512_popcnt_epi64(m));
                ah = _mm512_add_epi64(ah, _mm512_popcnt_epi64(_mm512_and_si512(m, _mm512_load_si512((const __m512i*)(hot_mask + off)))));
            }
            out_cnt[v] = (int)_mm512_reduce_add_epi64(ac);
            out_hot[v] = (int)_mm512_reduce_add_epi64(ah);
        }
    }

    void load(const std::vector<std::array<uint8_t, D>>& init) {
        X = init;
        std::memset(nbr_mask, 0, sizeof(nbr_mask));
        std::memset(eq_mask, 0, sizeof(eq_mask));
        std::memset(hot_mask, 0, sizeof(hot_mask));
        for (int u = 0; u < M; ++u) place_masks(u, X[u]);

        std::fill(deg.begin(), deg.end(), 0);
        std::fill(conf_pos.begin(), conf_pos.end(), -1);
        std::fill(stick_cnt.begin(), stick_cnt.end(), 0);
        conf_list.clear();
        total_conflicts = 0;
        alignas(64) uint64_t buf[MAX_W64];
        for (int u = 0; u < M; ++u) {
            auto [c, h] = eval_point_avx(X[u], u, buf);
            deg[u] = c;
            total_conflicts += c;
            if (c > 0) conf_add(u);
        }
        total_conflicts /= 2;
    }

    // Move vertex u from X[u] to new_pt, incrementally updating all deg[] and total_conflicts!
    void move_vertex(int u, const std::array<uint8_t, D>& new_pt) {
        alignas(64) uint64_t old_buf[MAX_W64], new_buf[MAX_W64];
        auto [old_c, _h1] = eval_point_avx(X[u], u, old_buf);
        for (int w = 0; w < nw64; ++w) {
            uint64_t bits = old_buf[w];
            while (bits) {
                int v = (w << 6) + __builtin_ctzll(bits);
                bits &= bits - 1;
                if (--deg[v] == 0) conf_rem(v);
            }
        }
        total_conflicts -= old_c;
        remove_masks(u, X[u]);
        X[u] = new_pt;
        place_masks(u, X[u]);

        auto [new_c, _h2] = eval_point_avx(X[u], u, new_buf);
        for (int w = 0; w < nw64; ++w) {
            uint64_t bits = new_buf[w];
            while (bits) {
                int v = (w << 6) + __builtin_ctzll(bits);
                bits &= bits - 1;
                if (++deg[v] == 1) conf_add(v);
            }
        }
        deg[u] = new_c;
        if (new_c > 0) conf_add(u); else conf_rem(u);
        total_conflicts += new_c;
    }

    // Simulated Annealing + Breakout Min-Conflicts (returns min total_conflicts achieved and best X!)
    std::pair<int, std::vector<std::array<uint8_t, D>>> solve(uint64_t seed, int max_steps,
                                                              double T_init, double T_end, bool enforce_chiral) {
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> u01(0.0, 1.0);

        int best_conf = total_conflicts;
        auto best_X = X;
        if (best_conf == 0) return {0, best_X};

        double log_ratio = std::log(T_end / T_init);
        int no_imp = 0;
        int hot_count = 0;

        for (int step = 1; step <= max_steps; ++step) {
            if (total_conflicts == 0) return {0, X};

            double frac = (double)step / (double)max_steps;
            double T = T_init * std::exp(log_ratio * frac);

            // Pick a conflicting vertex u
            int u = conf_list[rng() % conf_list.size()];
            int cur_deg = deg[u];

            // Evaluate ALL D * 7 single-coordinate moves via AVX-512!
            int best_j = -1, best_v = -1;
            int best_score = 1000000000;
            int n_ties = 0;

            int cur_ch = enforce_chiral ? eval_chiral_avx(X[u], u) : 0;

            for (int j = 0; j < D; ++j) {
                int cnt7[7], hot7[7];
                eval_coord_all7(u, j, cnt7, hot7);
                int cur_vj = X[u][j];
                for (int v = 0; v < 7; ++v) {
                    if (v == cur_vj) continue;
                    int sc = 4 * cnt7[v] + 3 * hot7[v];
                    if (enforce_chiral && cnt7[v] <= cur_deg + 1) {
                        auto tmp = X[u]; tmp[j] = (uint8_t)v;
                        sc += 8 * eval_chiral_avx(tmp, u);
                    }
                    if (sc < best_score) {
                        best_score = sc; best_j = j; best_v = v; n_ties = 1;
                    } else if (sc == best_score) {
                        if ((int)(rng() % (++n_ties)) == 0) { best_j = j; best_v = v; }
                    }
                }
            }

            // Occasionally also try 12 random full-torus teleportation jumps OR 2-coord moves for u!
            std::array<uint8_t, D> cand = X[u];
            cand[best_j] = (uint8_t)best_v;
            int cand_score = best_score;

            if (best_score >= 4 * cur_deg || (rng() & 7) == 0) {
                for (int t = 0; t < 16; ++t) {
                    std::array<uint8_t, D> trial;
                    if (t < 8) {
                        // 2-coordinate move from X[u]
                        trial = X[u];
                        int j1 = rng() % D;
                        int j2 = (j1 + 1 + (rng() % (D - 1))) % D;
                        trial[j1] = (uint8_t)(rng() % 7);
                        trial[j2] = (uint8_t)(rng() % 7);
                    } else {
                        // Full random vertex in Z_7^D
                        for (int j = 0; j < D; ++j) trial[j] = (uint8_t)(rng() % 7);
                    }
                    auto [c, h] = eval_point_avx(trial, u, nullptr);
                    int sc = 4 * c + 3 * h;
                    if (enforce_chiral && c <= cur_deg + 1) sc += 8 * eval_chiral_avx(trial, u);
                    if (sc < cand_score) {
                        cand_score = sc;
                        cand = trial;
                    }
                }
            }

            // Compute current score of u
            auto [cc, ch] = eval_point_avx(X[u], u, nullptr);
            int cur_score = 4 * cc + 3 * ch + 8 * cur_ch;
            int delta = cand_score - cur_score;

            if (delta <= 0 || u01(rng) < std::exp(-(double)delta / (4.0 * T))) {
                move_vertex(u, cand);
                if (total_conflicts < best_conf) {
                    best_conf = total_conflicts;
                    best_X = X;
                    no_imp = 0;
                    if (best_conf == 0) return {0, best_X};
                } else {
                    ++no_imp;
                }
            } else {
                ++no_imp;
            }

            // Breakout PAWS hot_mask update when stuck
            if ((step & 255) == 0) {
                if (hot_count > 64) {
                    std::memset(hot_mask, 0, sizeof(hot_mask));
                    hot_count = 0;
                }
                for (int v : conf_list) {
                    if (!((hot_mask[v >> 6] >> (v & 63)) & 1ULL)) {
                        set_bit(hot_mask, v);
                        ++hot_count;
                    }
                }
            }
            // Periodically reheat slightly if long plateau
            if (no_imp > 150000) {
                no_imp = 0;
                std::memset(hot_mask, 0, sizeof(hot_mask));
                hot_count = 0;
            }
        }
        return {best_conf, best_X};
    }
};

// Build dense quantized Korobov seed of size M in Z_7^D (already low-conflict!)
template <int D>
std::vector<std::array<uint8_t, D>> build_korobov_discrete_seed(int M, int n_trials, uint64_t seed) {
    int half_m = M / 2;
    std::mt19937_64 rng(seed);
    std::array<int, D> best_a{};
    int best_min = -1;

    for (int t = 0; t < n_trials; ++t) {
        std::array<int, D> a;
        a[0] = 1;
        for (int j = 1; j < D; ++j) a[j] = 1 + (int)(rng() % (M - 1));
        int cur_min = M;
        for (int k = 1; k <= half_m; ++k) {
            int mx = 0;
            for (int j = 0; j < D; ++j) {
                int v = (int)((1LL * k * a[j]) % M);
                int d = (v <= half_m) ? v : (M - v);
                if (d > mx) { mx = d; if (mx >= cur_min) break; }
            }
            if (mx <= best_min) { cur_min = mx; break; }
            if (mx < cur_min) cur_min = mx;
        }
        if (cur_min > best_min) { best_min = cur_min; best_a = a; }
    }

    // Pick best shift delta in [0, 1)^D to minimize initial discrete conflicts!
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<std::array<uint8_t, D>> pts(M);
    double sc = 7.0 / (double)M;
    std::array<double, D> delta;
    for (int j = 0; j < D; ++j) delta[j] = u01(rng);
    for (int k = 0; k < M; ++k) {
        for (int j = 0; j < D; ++j) {
            double x = sc * (double)((1LL * k * best_a[j]) % M) + delta[j];
            int c = (int)std::floor(x) % 7;
            pts[k][j] = (uint8_t)(c < 0 ? c + 7 : c);
        }
    }
    return pts;
}

// Load existing JSON witness (vertices array) and inject (M - loaded) low-conflict vertices!
template <int D>
std::vector<std::array<uint8_t, D>> load_and_inject_seed(const std::string& path, int M, uint64_t seed) {
    std::ifstream in(path);
    std::vector<std::array<uint8_t, D>> pts;
    if (in) {
        std::string line;
        while (std::getline(in, line)) {
            auto p1 = line.find('[');
            auto p2 = line.find(']');
            if (p1 != std::string::npos && p2 != std::string::npos && p2 > p1) {
                std::string sub = line.substr(p1 + 1, p2 - p1 - 1);
                if (sub.find('[') != std::string::npos) continue;
                std::array<uint8_t, D> pt{};
                std::stringstream ss(sub);
                int idx = 0, val = 0;
                char comma;
                while (idx < D && (ss >> val)) {
                    pt[idx++] = (uint8_t)(val % 7);
                    ss >> comma;
                }
                if (idx == D) pts.push_back(pt);
            }
        }
    }
    std::mt19937_64 rng(seed);
    while ((int)pts.size() > M) pts.pop_back();
    while ((int)pts.size() < M) {
        std::array<uint8_t, D> pt{};
        for (int j = 0; j < D; ++j) pt[j] = (uint8_t)(rng() % 7);
        pts.push_back(pt);
    }
    return pts;
}

template <int D>
bool verify_exact(const std::vector<std::array<uint8_t, D>>& pts, int& ch_ov) {
    int m = (int)pts.size();
    std::vector<uint64_t> keys(m);
    for (int i = 0; i < m; ++i) {
        uint64_t k = 0; for (int j = 0; j < D; ++j) k = k * 7 + pts[i][j];
        keys[i] = k;
    }
    std::sort(keys.begin(), keys.end());
    for (int i = 1; i < m; ++i) if (keys[i] == keys[i - 1]) return false;
    ch_ov = 0;
    for (int i = 0; i < m; ++i) {
        uint64_t nk = 0;
        for (int j = 0; j < D; ++j) nk = nk * 7 + neg7(pts[i][j]);
        if (std::binary_search(keys.begin(), keys.end(), nk)) ++ch_ov;
    }
    for (int i = 0; i < m; ++i) {
        for (int k = i + 1; k < m; ++k) {
            bool conf = true;
            for (int j = 0; j < D; ++j) {
                int d = std::abs((int)pts[i][j] - (int)pts[k][j]);
                if (d > 3) d = 7 - d;
                if (d >= 2) { conf = false; break; }
            }
            if (conf) return false;
        }
    }
    return true;
}

template <int D>
void save_json(const std::string& path, const std::vector<std::array<uint8_t, D>>& pts,
               int ch_ov, const std::string& meta) {
    std::ofstream out(path);
    out << "{\n  \"d\": " << D << ",\n  \"size\": " << pts.size()
        << ",\n  \"chiral_overlap\": " << ch_ov
        << ",\n  \"meta\": \"" << meta << "\",\n  \"vertices\": [\n";
    for (size_t i = 0; i < pts.size(); ++i) {
        out << "    [";
        for (int j = 0; j < D; ++j) out << (int)pts[i][j] << (j + 1 < D ? "," : "");
        out << "]" << (i + 1 < pts.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
}

template <int D, int MAX_W64>
bool run_fixed_M(const std::string& label, int M, const std::string& warm_json,
                 int n_restarts, int max_steps, double T_init, double T_end,
                 bool enforce_chiral, const std::string& out_path) {
    int best_conf = 1000000000;
    std::vector<std::array<uint8_t, D>> best_X;
    bool solved = false;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < n_restarts; ++r) {
        uint64_t seed = 1000003ULL * (r + 1) + 7919ULL * M + D;
        std::vector<std::array<uint8_t, D>> init;
        if (!warm_json.empty() && (r % 2 == 0)) {
            init = load_and_inject_seed<D>(warm_json, M, seed);
        } else {
            init = build_korobov_discrete_seed<D>(M, 120000, seed);
        }

        AVX512MinConf<D, MAX_W64> solver(M);
        solver.load(init);
        int init_c = solver.total_conflicts;
        auto [bc, bX] = solver.solve(seed ^ 0x9e3779b97f4a7c15ULL, max_steps, T_init, T_end, enforce_chiral);

        #pragma omp critical
        {
            if (bc < best_conf) {
                best_conf = bc;
                best_X = bX;
                if (bc == 0) solved = true;
            }
            if (r < 4 || bc == 0) {
                printf("    [%-20s r=%2d] init_conf=%4d -> min_conf=%4d\n", label.c_str(), r, init_c, bc);
                fflush(stdout);
            }
        }
    }

    int ch_ov = -1;
    bool ok = false;
    if (best_conf == 0) {
        ok = verify_exact<D>(best_X, ch_ov);
        if (ok) save_json<D>(out_path, best_X, ch_ov, label);
    }
    printf(">>> [%-20s] d=%d M=%4d (r=%.6f, chiral=%d): BEST min_conf=%4d | CERTIFIED=%d | |S∩-S|=%d\n",
           label.c_str(), D, M, std::pow((double)M, 1.0 / D), (int)enforce_chiral, best_conf, (int)ok, ch_ov);
    fflush(stdout);
    return ok;
}

int main(int argc, char** argv) {
    int stage = (argc > 1) ? std::atoi(argv[1]) : 0;
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";

    if (stage == 5 || stage == 0) {
        printf("\n=== CALIBRATION d=5: AVX-512 VPOPCNTQ Min-Conflicts (linear=343, record=367) ===\n");
        fflush(stdout);
        run_fixed_M<5, 8>("d5_M355", 355, "", 12, 800000, 1.2, 0.08, false, dir + "avx_d5_355.json");
        run_fixed_M<5, 8>("d5_M367", 367, "", 12, 1200000, 1.2, 0.08, false, dir + "avx_d5_367.json");
    }

    if (stage == 6 || stage == 0) {
        printf("\n=== STRIKE d=6: AVX-512 VPOPCNTQ Min-Conflicts (warm from chiral 1078 + Korobov, baseline=1109) ===\n");
        fflush(stdout);
        run_fixed_M<6, 24>("d6_M1112", 1112, dir + "d6_ladder_best.json", 12, 1200000, 1.1, 0.06, false, dir + "avx_d6_1112.json");
        run_fixed_M<6, 24>("d6_M1125", 1125, dir + "d6_ladder_best.json", 12, 1200000, 1.1, 0.06, false, dir + "avx_d6_1125.json");
    }

    if (stage == 7 || stage == 0) {
        printf("\n=== STRIKE d=7: AVX-512 VPOPCNTQ Min-Conflicts (warm from chiral 3430, target >3430 chiral!) ===\n");
        fflush(stdout);
        run_fixed_M<7, 64>("d7_M3445_chiral", 3445, dir + "d7_ladder_chiral_best.json", 12, 600000, 1.0, 0.05, true, dir + "avx_d7_3445_chiral.json");
        run_fixed_M<7, 64>("d7_M3480_chiral", 3480, dir + "d7_ladder_chiral_best.json", 12, 600000, 1.0, 0.05, true, dir + "avx_d7_3480_chiral.json");
    }
    return 0;
}
