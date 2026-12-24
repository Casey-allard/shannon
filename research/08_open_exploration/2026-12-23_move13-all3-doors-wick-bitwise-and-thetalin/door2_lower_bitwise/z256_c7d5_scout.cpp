// Move 13 — Door 2: Z/256Z uint8_t Coordinate Full C_7^5 (16,807 verts) Cavity-Ejection Scout
// Uses compact uint8_t branchless conflict test ((uint8_t)(a - b + 1) <= 2) + packed neighbor lists
// across 32 CPU threads, seeded from non-baseR5 witness_k5_367.json (only 79/367 overlap U_lowe_K6!).
//
// Build on wick:
//   g++ -O3 -march=native -fopenmp z256_c7d5_scout.cpp -o z256_c7d5_scout

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int Q = 7;
static constexpr int N = 16807; // 7^5
static constexpr int DEG = 242; // 3^5 - 1

static uint8_t COORD[N][5];
static int NBR[N][DEG];

static void init_c7d5() {
    int pow7[5] = {2401, 343, 49, 7, 1};
    for (int v = 0; v < N; ++v) {
        int tmp = v;
        for (int k = 4; k >= 0; --k) { COORD[v][k] = (uint8_t)(tmp % Q); tmp /= Q; }
    }
    int offs[DEG][5];
    int oi = 0;
    for (int a = -1; a <= 1; ++a)
    for (int b = -1; b <= 1; ++b)
    for (int c = -1; c <= 1; ++c)
    for (int d = -1; d <= 1; ++d)
    for (int e = -1; e <= 1; ++e) {
        if (!a && !b && !c && !d && !e) continue;
        offs[oi][0] = a; offs[oi][1] = b; offs[oi][2] = c; offs[oi][3] = d; offs[oi][4] = e;
        oi++;
    }
    #pragma omp parallel for schedule(static)
    for (int v = 0; v < N; ++v) {
        for (int j = 0; j < DEG; ++j) {
            int u = 0;
            for (int k = 0; k < 5; ++k) {
                int c = (COORD[v][k] + offs[j][k] + 7) % 7;
                u += c * pow7[k];
            }
            NBR[v][j] = u;
        }
    }
}

// Branchless Z/256Z conflict test (zero divisions, zero branches inside loop!)
static inline bool adj_z256(int u, int v) {
    if (u == v) return false;
    const uint8_t* a = COORD[u];
    const uint8_t* b = COORD[v];
    // Map {-1, 0, +1} mod 7 -> {0, 1, 2}; non-edge diffs {2, 3, 4, 5} -> {3, 4, 5, 6}.
    // (Note: bitwise OR <= 2 wrongly rejects (0, +1) because 1|2==3; use exact (d > 2) mask!)
    uint8_t d0 = (uint8_t)((a[0] + 8 - b[0]) % 7);
    uint8_t d1 = (uint8_t)((a[1] + 8 - b[1]) % 7);
    uint8_t d2 = (uint8_t)((a[2] + 8 - b[2]) % 7);
    uint8_t d3 = (uint8_t)((a[3] + 8 - b[3]) % 7);
    uint8_t d4 = (uint8_t)((a[4] + 8 - b[4]) % 7);
    return ((d0 > 2) | (d1 > 2) | (d2 > 2) | (d3 > 2) | (d4 > 2)) == 0;
}

static std::vector<int> load_seed_indices(const std::string& path) {
    std::ifstream in(path);
    if (!in) { std::fprintf(stderr, "Cannot open %s\n", path.c_str()); std::exit(1); }
    int pow7[5] = {2401, 343, 49, 7, 1};
    std::vector<int> out;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        int a[5];
        if (iss >> a[0] >> a[1] >> a[2] >> a[3] >> a[4]) {
            int idx = 0;
            for (int k = 0; k < 5; ++k) idx += ((a[k] % 7 + 7) % 7) * pow7[k];
            out.push_back(idx);
        }
    }
    return out;
}

static int verify_sol(const std::vector<int>& s) {
    int bad = 0;
    for (size_t i = 0; i < s.size(); ++i)
        for (size_t j = i + 1; j < s.size(); ++j)
            if (s[i] == s[j] || adj_z256(s[i], s[j])) bad++;
    return bad;
}

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "Usage: %s <seed_coords_txt> [secs]\n", argv[0]); return 1; }
    double secs = (argc >= 3) ? std::atof(argv[2]) : 30.0;
    init_c7d5();
    auto seed = load_seed_indices(argv[1]);
    int bad0 = verify_sol(seed);
    if (bad0 != 0) { std::fprintf(stderr, "SEED INVALID: bad=%d\n", bad0); return 2; }

    auto t0 = std::chrono::steady_clock::now();
    std::atomic<int> global_best((int)seed.size());
    std::vector<int> best_sol = seed;
    std::atomic<uint64_t> global_kicks(0);

    #pragma omp parallel num_threads(32)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(0x517CC1B727220A95ULL ^ ((uint64_t)tid * 1000003ULL));
        std::vector<uint8_t> inS(N, 0);
        std::vector<uint16_t> tight(N, 0);
        std::vector<int> S_list;
        std::vector<int> free_list;
        std::vector<int> pos_free(N, -1);

        auto add_free = [&](int u) {
            if (pos_free[u] < 0 && !inS[u] && tight[u] == 0) {
                pos_free[u] = (int)free_list.size();
                free_list.push_back(u);
            }
        };
        auto rem_free = [&](int u) {
            int p = pos_free[u];
            if (p >= 0) {
                int last = free_list.back();
                free_list[p] = last;
                pos_free[last] = p;
                free_list.pop_back();
                pos_free[u] = -1;
            }
        };
        auto add_v = [&](int v) {
            inS[v] = 1;
            rem_free(v);
            S_list.push_back(v);
            for (int j = 0; j < DEG; ++j) {
                int u = NBR[v][j];
                if (++tight[u] == 1) rem_free(u);
            }
        };
        auto rem_v = [&](int v) {
            inS[v] = 0;
            for (int j = 0; j < DEG; ++j) {
                int u = NBR[v][j];
                if (--tight[u] == 0) add_free(u);
            }
            if (tight[v] == 0) add_free(v);
            for (size_t i = 0; i < S_list.size(); ++i) {
                if (S_list[i] == v) { S_list[i] = S_list.back(); S_list.pop_back(); break; }
            }
        };
        auto reset = [&]() {
            std::fill(inS.begin(), inS.end(), 0);
            std::fill(tight.begin(), tight.end(), 0);
            std::fill(pos_free.begin(), pos_free.end(), -1);
            S_list.clear();
            free_list.clear();
            for (int v = 0; v < N; ++v) add_free(v);
            if (tid < 24) {
                for (int v : seed) add_v(v);
            } else {
                // Pure random restarts from scratch to probe non-seed continents!
                while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
            }
        };
        auto greedy_refill = [&]() {
            while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
        };
        auto one_two_polish = [&]() {
            for (int pass = 0; pass < 2; ++pass) {
                bool imp = false;
                for (size_t si = 0; si < S_list.size(); ++si) {
                    int u = S_list[si];
                    int cands[32]; int nc = 0;
                    for (int j = 0; j < DEG && nc < 32; ++j) {
                        int x = NBR[u][j];
                        if (!inS[x] && tight[x] == 1) cands[nc++] = x;
                    }
                    if (nc < 2) continue;
                    int fa = -1, fb = -1;
                    for (int a = 0; a < nc && fa < 0; ++a)
                        for (int b = a + 1; b < nc; ++b)
                            if (!adj_z256(cands[a], cands[b])) { fa = cands[a]; fb = cands[b]; break; }
                    if (fa >= 0) {
                        rem_v(u);
                        add_v(fa);
                        add_v(fb);
                        greedy_refill();
                        imp = true;
                        break;
                    }
                }
                if (!imp) break;
            }
        };

        reset();
        uint64_t kicks = 0;
        while (true) {
            if ((kicks & 63ULL) == 0ULL) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= secs) break;
            }
            // Local cavity ejection: pick a center vertex in C_7^5, remove its k nearest S-vertices,
            // insert 1-3 tight vertices inside the cavity, greedy refill, polish!
            std::vector<int> removed;
            int k_ej = 3 + (int)(rng() % 8);
            int center = rng() % N;
            std::vector<std::pair<int, int>> dlist;
            dlist.reserve(S_list.size());
            for (int u : S_list) {
                int l1 = 0;
                for (int d = 0; d < 5; ++d) {
                    int df = std::abs((int)COORD[u][d] - (int)COORD[center][d]);
                    l1 += std::min(df, 7 - df);
                }
                dlist.push_back({l1, u});
            }
            std::nth_element(dlist.begin(), dlist.begin() + std::min(k_ej, (int)dlist.size()), dlist.end());
            int cnt = std::min(k_ej, (int)dlist.size());
            for (int i = 0; i < cnt; ++i) {
                removed.push_back(dlist[i].second);
                rem_v(dlist[i].second);
            }
            std::vector<int> added;
            while (!free_list.empty()) {
                int v = free_list[rng() % free_list.size()];
                added.push_back(v);
                add_v(v);
            }
            one_two_polish();
            int sz = (int)S_list.size();
            if (sz > global_best.load()) {
                #pragma omp critical
                {
                    if (sz > global_best.load()) {
                        int b = verify_sol(S_list);
                        if (b == 0) {
                            global_best.store(sz);
                            best_sol = S_list;
                            std::fprintf(stderr, "[C7^5 Z/256Z] NEW BEST %d (bad=0)!\n", sz);
                        }
                    }
                }
            } else if (sz < (int)seed.size() && tid < 24) {
                // Only roll back if we dropped way below plateau (allow -2 exploration)
                if (sz < (int)seed.size() - 2) {
                    reset();
                }
            }
            kicks++;
            if (kicks % 2000 == 0 && tid < 24) reset();
        }
        global_kicks.fetch_add(kicks, std::memory_order_relaxed);
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    int bad = verify_sol(best_sol);
    std::fprintf(stderr, "[C7^5 Z/256Z] best=%zu (bad=%d) kicks=%llu time=%.2fs\n",
                 best_sol.size(), bad, (unsigned long long)global_kicks.load(), elapsed);

    std::cout << "{\n"
              << "  \"graph\": \"C_7^5\", \"n\": " << N
              << ", \"best_size\": " << best_sol.size()
              << ", \"conflicts\": " << bad
              << ", \"total_kicks\": " << global_kicks.load()
              << ", \"elapsed_s\": " << elapsed << ",\n"
              << "  \"best_coords\": [";
    for (size_t i = 0; i < best_sol.size(); ++i) {
        if (i) std::cout << ",";
        const auto* c = COORD[best_sol[i]];
        std::cout << "[" << (int)c[0] << "," << (int)c[1] << "," << (int)c[2] << "," << (int)c[3] << "," << (int)c[4] << "]";
    }
    std::cout << "]\n}\n";
    return 0;
}
