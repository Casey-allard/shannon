// Cycle 6 — STRIKE C3-2 (`#68`, `#70`, `#72` §4.2):
//   Unquotiented Full-Torus C_7^{\boxtimes 7} (823,543 vertices, NO Z_7 quotient, NO 5^7 walls!)
//   Soft Chiral (1,3,6) + Negative-Re Z_7 Wave-Packet Seeding + L2-Cache Incremental (2,1)-Swap / Tabu Forge!
//
// Why this is 100% untried per `#70`/`#72`:
//   - Stage 23 ONLY ran Z_7 quotients (3,426) and hard 5^7/6^7 zero-walls (3,404).
//   - Cycle 3 ONLY scanned skew-circulant 7D Bragg lattices (r_min <= 1.815).
//   - Here we work directly in FULL unquotiented C_7^7 (823,543 vertices) with:
//       (1) Soft chiral (1,3,6) + negative-Re Z_7 wave packets (every mode has >=1 coord in {3,4},
//           so phi_7(xi) = 0 identically! Combines contiguous (1,3,6) shifts + chiral sine phases),
//       (2) Non-circulant 7D Bragg lattice witness from Strike C3-1 (if available),
//       (3) Incremental L2-cache deg_I[823543] array + exact 0-conf additions + exact (2,1)-swaps +
//           escape tabu perturbations across 12 OpenMP threads!
//   - Strict kill gate: target > 3,750 climbing toward 3,904 (88.24% of vartheta^7 -> beats 3.258840!).
//
// Build:
//   CUDA_VISIBLE_DEVICES="" g++ -O3 -march=native -fopenmp -std=c++17 strike_c3_softwave_7d_forge.cpp -o ../scratch/c3_forge_bin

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
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

static constexpr int D = 7;
static constexpr int N7 = 823543; // 7^7
static constexpr int NB7 = 2187;  // 3^7
static constexpr int POW7[7] = {117649, 16807, 2401, 343, 49, 7, 1};

static int8_t ALL_C[N7][7];
static int8_t OFFS[NB7][7];

static void init_tables() {
    for (int v = 0; v < N7; ++v) {
        int r = v;
        for (int c = 6; c >= 0; --c) { ALL_C[v][c] = (int8_t)(r % 7); r /= 7; }
    }
    for (int m = 0; m < NB7; ++m) {
        int r = m;
        for (int c = 6; c >= 0; --c) { OFFS[m][c] = (int8_t)((r % 3) - 1); r /= 3; }
    }
}

// Fast inline closed-neighborhood loop over all 2,187 neighbors of vertex v (using 7 nested 3-element loops!)
template <typename Fn>
static inline void for_each_nb7(int v, Fn &&fn) {
    int c0 = ALL_C[v][0], c1 = ALL_C[v][1], c2 = ALL_C[v][2], c3 = ALL_C[v][3],
        c4 = ALL_C[v][4], c5 = ALL_C[v][5], c6 = ALL_C[v][6];
    static constexpr int M7[9] = {6, 0, 1, 2, 3, 4, 5, 6, 0}; // M7[c + 1 + d] for d in {-1,0,1}
    for (int d0 = 0; d0 < 3; ++d0) {
        int b0 = M7[c0 + d0] * 117649;
        for (int d1 = 0; d1 < 3; ++d1) {
            int b1 = b0 + M7[c1 + d1] * 16807;
            for (int d2 = 0; d2 < 3; ++d2) {
                int b2 = b1 + M7[c2 + d2] * 2401;
                for (int d3 = 0; d3 < 3; ++d3) {
                    int b3 = b2 + M7[c3 + d3] * 343;
                    for (int d4 = 0; d4 < 3; ++d4) {
                        int b4 = b3 + M7[c4 + d4] * 49;
                        for (int d5 = 0; d5 < 3; ++d5) {
                            int b5 = b4 + M7[c5 + d5] * 7;
                            int u0 = b5 + M7[c6 + 0];
                            int u1 = b5 + M7[c6 + 1];
                            int u2 = b5 + M7[c6 + 2];
                            fn(u0); fn(u1); fn(u2);
                        }
                    }
                }
            }
        }
    }
}

static inline bool is_adj7(int u, int v) {
    for (int i = 0; i < 7; ++i) {
        int d = std::abs((int)ALL_C[u][i] - (int)ALL_C[v][i]);
        if (d > 1 && d < 6) return false;
    }
    return true;
}

struct ForgeState {
    std::vector<uint8_t> in_S;
    std::vector<uint16_t> deg; // |N[v] cap S|
    std::vector<int> S_list;
    std::vector<int> pos_in_S;
    std::vector<int> free_list; // vertices with deg == 0
    std::vector<int> pos_in_free;

    ForgeState() : in_S(N7, 0), deg(N7, 0), pos_in_S(N7, -1), pos_in_free(N7, -1) {
        S_list.reserve(5000);
        free_list.reserve(N7);
        for (int v = 0; v < N7; ++v) {
            pos_in_free[v] = v;
            free_list.push_back(v);
        }
    }

    inline void free_add(int v) {
        if (pos_in_free[v] == -1) {
            pos_in_free[v] = (int)free_list.size();
            free_list.push_back(v);
        }
    }
    inline void free_del(int v) {
        int p = pos_in_free[v];
        if (p != -1) {
            int last = free_list.back();
            free_list[p] = last;
            pos_in_free[last] = p;
            free_list.pop_back();
            pos_in_free[v] = -1;
        }
    }

    void add_v(int v) {
        in_S[v] = 1;
        pos_in_S[v] = (int)S_list.size();
        S_list.push_back(v);
        for_each_nb7(v, [&](int u) {
            if (deg[u] == 0) free_del(u);
            deg[u]++;
        });
    }

    void rem_v(int v) {
        in_S[v] = 0;
        int p = pos_in_S[v];
        int last = S_list.back();
        S_list[p] = last;
        pos_in_S[last] = p;
        S_list.pop_back();
        pos_in_S[v] = -1;
        for_each_nb7(v, [&](int u) {
            deg[u]--;
            if (deg[u] == 0) free_add(u);
        });
    }

    void greedy_fill(std::mt19937_64 &rng) {
        while (!free_list.empty()) {
            int idx = (int)(rng() % free_list.size());
            add_v(free_list[idx]);
        }
    }
};

// Generate soft chiral (1,3,6) + negative-Re Z_7 wave-packet seed (unquotiented!)
static std::vector<int> build_softwave_seed(int style, std::mt19937_64 &rng) {
    // Choose a sparse set of Z_7 zero-zone modes (each having >= 1 coord in {3, 4} so phi_7(xi) = 0!)
    // Style 0: Cyclic shifts of (1, 3, 6, 0, 0, 0, 0) + negative-Re chiral phases!
    // Style 1: Cyclic shifts of (6, 1, 3, 6, 0, 0, 0) + (3, 1, 6, 0, 0, 0, 0) (contiguous Stage 23 law!)
    // Style 2: Balanced multi-weight Z_7 modes (3..5 nonzeros including +/-3) with random chiral phases!
    // Style 3: Chiral Bravais-like 7-mode Z_7 basis (7 linearly independent modes in Z_7 -> quasicrystal!)
    struct Mode { int xi[7]; double w; double phase; };
    std::vector<Mode> modes;
    std::uniform_real_distribution<double> uni(0.0, 1.0);

    if (style == 0) {
        int base[7] = {1, 3, 6, 0, 0, 0, 0};
        double ph0 = (rng() & 1) ? M_PI : (M_PI * 0.85); // negative-Re bias!
        for (int s = 0; s < 7; ++s) {
            Mode m; m.w = 1.0 + 0.15 * (uni(rng) - 0.5); m.phase = ph0 + 0.3 * (uni(rng) - 0.5);
            for (int i = 0; i < 7; ++i) m.xi[i] = base[(i + s) % 7];
            modes.push_back(m);
        }
        // Add 7 harmonic cross-modes (3, 2, 5, 0, 0, 0, 0) to break Z_7 symmetry softly!
        int b2[7] = {3, 2, 5, 1, 0, 0, 0};
        for (int s = 0; s < 4; ++s) {
            Mode m; m.w = 0.45; m.phase = M_PI + 0.6 * (uni(rng) - 0.5);
            for (int i = 0; i < 7; ++i) m.xi[i] = b2[(i + s * 2) % 7];
            modes.push_back(m);
        }
    } else if (style == 1) {
        int base[7] = {6, 1, 3, 6, 0, 0, 0};
        for (int s = 0; s < 7; ++s) {
            Mode m; m.w = 1.0; m.phase = M_PI * (0.75 + 0.5 * uni(rng));
            for (int i = 0; i < 7; ++i) m.xi[i] = base[(i + s) % 7];
            modes.push_back(m);
        }
        int b2[7] = {1, 3, 6, 0, 0, 0, 0};
        for (int s = 0; s < 7; ++s) {
            Mode m; m.w = 0.7; m.phase = M_PI * (0.8 + 0.4 * uni(rng));
            for (int i = 0; i < 7; ++i) m.xi[i] = b2[(i + s) % 7];
            modes.push_back(m);
        }
    } else if (style == 2) {
        // 14 random high-coherence Z_7 zero-zone modes (each with 2..4 coords in {3,4}, negative-Re phase!)
        for (int k = 0; k < 14; ++k) {
            Mode m; m.w = 0.6 + 0.8 * uni(rng);
            m.phase = M_PI + 0.8 * (uni(rng) - 0.5);
            bool has34 = false;
            for (int i = 0; i < 7; ++i) {
                int v = (rng() % 10 < 5) ? 0 : (int)(1 + rng() % 6);
                m.xi[i] = v;
                if (v == 3 || v == 4) has34 = true;
            }
            if (!has34) m.xi[rng() % 7] = (rng() & 1) ? 3 : 4;
            modes.push_back(m);
        }
    } else {
        // Style 3: Chiral 7-mode quasicrystal + raised-cosine harmonic
        int B[7][7] = {
            {3,1,6,0,0,0,0}, {0,3,1,6,0,0,0}, {0,0,3,1,6,0,0}, {0,0,0,3,1,6,0},
            {0,0,0,0,3,1,6}, {6,0,0,0,0,3,1}, {1,6,0,0,0,0,3}
        };
        for (int k = 0; k < 7; ++k) {
            Mode m; m.w = 1.0 + 0.2 * (uni(rng) - 0.5);
            m.phase = 2.0 * M_PI * uni(rng);
            for (int i = 0; i < 7; ++i) m.xi[i] = B[k][i];
            modes.push_back(m);
        }
        // Plus 7 random perturbation modes in Z_7
        for (int k = 0; k < 7; ++k) {
            Mode m; m.w = 0.5; m.phase = M_PI + 0.5 * (uni(rng) - 0.5);
            for (int i = 0; i < 7; ++i) m.xi[i] = (int)(rng() % 7);
            m.xi[k] = (rng() & 1) ? 3 : 4;
            modes.push_back(m);
        }
    }

    // Precompute cos(2*pi*r/7 + phase) table per mode
    std::vector<std::array<float, 7>> cos_tab(modes.size());
    for (size_t k = 0; k < modes.size(); ++k)
        for (int r = 0; r < 7; ++r)
            cos_tab[k][r] = (float)(modes[k].w * std::cos(2.0 * M_PI * r / 7.0 + modes[k].phase));

    // Score all 823,543 vertices!
    std::vector<std::pair<float, int>> scored;
    scored.reserve(N7);
    for (int v = 0; v < N7; ++v) {
        float sc = 0.0f;
        for (size_t k = 0; k < modes.size(); ++k) {
            int dot = 0;
            for (int i = 0; i < 7; ++i) dot += modes[k].xi[i] * ALL_C[v][i];
            sc += cos_tab[k][dot % 7];
        }
        // Tiny tie-breaking noise
        scored.push_back({sc + 1e-4f * (float)(rng() & 1023), v});
    }

    // Sort top 120,000 peaks (partial_sort is super fast!) and peel greedily!
    int top_k = 120000;
    std::nth_element(scored.begin(), scored.begin() + top_k, scored.end(),
                     [](const auto &a, const auto &b) { return a.first > b.first; });
    std::sort(scored.begin(), scored.begin() + top_k,
              [](const auto &a, const auto &b) { return a.first > b.first; });

    std::vector<uint8_t> blocked(N7, 0);
    std::vector<int> seed;
    seed.reserve(4000);
    for (int i = 0; i < top_k; ++i) {
        int v = scored[i].second;
        if (!blocked[v]) {
            seed.push_back(v);
            for_each_nb7(v, [&](int u) { blocked[u] = 1; });
        }
    }
    return seed;
}

static bool load_bragg_7d_seed(const std::string &path, std::vector<int> &out) {
    std::ifstream ifs(path);
    if (!ifs) return false;
    std::string txt((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    auto pos = txt.find("\"vertices\"");
    if (pos == std::string::npos) return false;
    // Parse [a,b,c,d,e,f,g] tuples after "vertices"
    size_t p = txt.find('[', pos);
    if (p == std::string::npos) return false;
    p++;
    out.clear();
    while (p < txt.size()) {
        size_t lb = txt.find('[', p);
        if (lb == std::string::npos) break;
        size_t rb = txt.find(']', lb);
        if (rb == std::string::npos) break;
        std::string sub = txt.substr(lb + 1, rb - lb - 1);
        int coords[7], ci = 0;
        std::stringstream ss(sub);
        std::string tok;
        while (std::getline(ss, tok, ',') && ci < 7) coords[ci++] = std::stoi(tok);
        if (ci == 7) {
            int id = 0;
            for (int i = 0; i < 7; ++i) id += coords[i] * POW7[i];
            out.push_back(id);
        }
        p = rb + 1;
    }
    return !out.empty();
}

static bool verify_7d_exact(const std::vector<int> &S) {
    std::vector<uint8_t> mark(N7, 0);
    for (int v : S) {
        if (v < 0 || v >= N7 || mark[v]) return false;
        mark[v] = 1;
    }
    for (int v : S) {
        bool ok = true;
        for_each_nb7(v, [&](int u) { if (u != v && mark[u]) ok = false; });
        if (!ok) return false;
    }
    return true;
}

int main(int argc, char **argv) {
    init_tables();
    double budget_sec = (argc >= 2) ? std::atof(argv[1]) : 75.0;
    int n_threads = 12;

    std::vector<int> bragg_seed;
    bool has_bragg = load_bragg_7d_seed(
        "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c3_best_7d_bragg_witness.json",
        bragg_seed);

    std::cout << "================================================================================\n"
              << "CYCLE 6 STRIKE C3-2: UNQUOTIENTED C_7^7 SOFT CHIRAL (1,3,6) WAVE + L2-CACHE FORGE\n"
              << "Threads=" << n_threads << " | Budget=" << budget_sec << "s | Bragg seed="
              << (has_bragg ? std::to_string(bragg_seed.size()) : "none") << "\n"
              << "================================================================================\n"
              << std::flush;

    auto t0 = std::chrono::steady_clock::now();
    std::mutex mtx;
    int global_best_sz = 0;
    std::vector<int> global_best_S;
    std::string global_best_tag;
    std::atomic<uint64_t> total_swaps{0};
    std::vector<std::tuple<int, int, int, std::string>> thread_summary(n_threads);

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20260707ULL + 100003ULL * (uint64_t)tid);
        std::string tag;
        std::vector<int> init_S;
        if (has_bragg && tid < 3) {
            tag = "bragg_7d_t" + std::to_string(tid);
            init_S = bragg_seed;
        } else {
            int style = tid % 4;
            tag = "softwave_s" + std::to_string(style) + "_t" + std::to_string(tid);
            init_S = build_softwave_seed(style, rng);
        }

        ForgeState st;
        for (int v : init_S) {
            if (st.deg[v] == 0) st.add_v(v);
        }
        st.greedy_fill(rng);
        int init_sz = (int)st.S_list.size();

        int best_sz = init_sz;
        std::vector<int> best_S = st.S_list;
        uint64_t local_moves = 0;

        // Tabu / iterated local search with exact (2,1)-swap detection + plateau rattle + k-kick!
        std::vector<int> cands;
        cands.reserve(256);
        int stag = 0;

        while (true) {
            if ((local_moves & 255) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= budget_sec) break;
            }

            // Pick a random vertex x in S_list and scan its 2,187 neighbors for deg == 1!
            int x = st.S_list[rng() % st.S_list.size()];
            cands.clear();
            for_each_nb7(x, [&](int u) {
                if (u != x && st.deg[u] == 1) cands.push_back(u);
            });

            bool improved = false;
            if (cands.size() >= 2) {
                // Check if ANY pair (u1, u2) in cands is non-adjacent -> INSTANT (2,1) GAIN (+1)!!
                int n_c = (int)cands.size();
                for (int i = 0; i < n_c && !improved; ++i) {
                    for (int j = i + 1; j < n_c; ++j) {
                        if (!is_adj7(cands[i], cands[j])) {
                            st.rem_v(x);
                            st.add_v(cands[i]);
                            st.add_v(cands[j]);
                            st.greedy_fill(rng);
                            improved = true;
                            stag = 0;
                            break;
                        }
                    }
                }
            }

            if (!improved) {
                // (1,1) plateau rattle if cands non-empty, else occasional (k)-destroy-and-repair kick!
                if (!cands.empty() && (rng() % 100) < 88) {
                    int u = cands[rng() % cands.size()];
                    st.rem_v(x);
                    st.add_v(u);
                    st.greedy_fill(rng);
                    stag++;
                } else if (stag > 1500) {
                    // Local spatial cluster kick: pick random center v0, remove 4..10 nearby vertices in S, refill!
                    int kick_k = 4 + (int)(rng() % 7);
                    int center = st.S_list[rng() % st.S_list.size()];
                    std::vector<std::pair<int, int>> dists;
                    dists.reserve(st.S_list.size());
                    for (int y : st.S_list) {
                        int dsum = 0;
                        for (int i = 0; i < 7; ++i) {
                            int df = std::abs((int)ALL_C[y][i] - (int)ALL_C[center][i]);
                            dsum += std::min(df, 7 - df);
                        }
                        dists.push_back({dsum, y});
                    }
                    std::nth_element(dists.begin(), dists.begin() + std::min(kick_k, (int)dists.size()), dists.end());
                    for (int k = 0; k < std::min(kick_k, (int)dists.size()); ++k) {
                        if (st.in_S[dists[k].second]) st.rem_v(dists[k].second);
                    }
                    st.greedy_fill(rng);
                    stag = 0;
                } else {
                    stag++;
                }
            }
            local_moves++;

            if ((int)st.S_list.size() > best_sz) {
                best_sz = (int)st.S_list.size();
                best_S = st.S_list;
                std::lock_guard<std::mutex> lk(mtx);
                if (best_sz > global_best_sz) {
                    global_best_sz = best_sz;
                    global_best_S = best_S;
                    global_best_tag = tag;
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    std::cout << "  [NEW BEST t=" << std::fixed << std::setprecision(1) << el
                              << "s | " << tag << "] |S| = " << best_sz
                              << " (rate=" << std::setprecision(8) << std::pow((double)best_sz, 1.0 / 7.0)
                              << ")" << std::endl;
                }
            }
        }
        total_swaps.fetch_add(local_moves, std::memory_order_relaxed);
        thread_summary[tid] = {tid, init_sz, best_sz, tag};
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    bool ok = verify_7d_exact(global_best_S);

    // Check chirality |S cap (-S)|!
    std::unordered_set<int> sset(global_best_S.begin(), global_best_S.end());
    int neg_ov = 0;
    for (int v : global_best_S) {
        int nv = 0;
        for (int i = 0; i < 7; ++i) nv += ((7 - ALL_C[v][i]) % 7) * POW7[i];
        if (sset.count(nv)) neg_ov++;
    }

    std::cout << "\n[SUMMARY] Elapsed=" << std::fixed << std::setprecision(2) << elapsed
              << "s | moves=" << total_swaps.load() << " ("
              << (uint64_t)(total_swaps.load() / std::max(0.01, elapsed)) << "/s)\n"
              << "  Best |S| = " << global_best_sz << " (" << global_best_tag
              << ", rate=" << std::setprecision(8) << std::pow((double)global_best_sz, 1.0 / 7.0)
              << ", |S cap -S|=" << neg_ov << ", verified=" << (ok ? "PASS" : "FAIL") << ")\n";
    for (auto &[tid, isz, bsz, tg] : thread_summary) {
        std::cout << "    t" << tid << " (" << tg << "): init=" << isz << " -> best=" << bsz << "\n";
    }

    std::ofstream ofs("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c3_softwave_7d_out.json");
    ofs << std::setprecision(10) << "{\n"
        << "  \"d\": 7, \"best_size\": " << global_best_sz
        << ", \"best_tag\": \"" << global_best_tag << "\""
        << ", \"rate\": " << std::pow((double)global_best_sz, 1.0 / 7.0)
        << ", \"neg_overlap\": " << neg_ov
        << ", \"verified\": " << (ok ? "true" : "false")
        << ", \"total_moves\": " << total_swaps.load()
        << ", \"elapsed_sec\": " << elapsed << ",\n  \"threads\": [\n";
    for (int i = 0; i < n_threads; ++i) {
        auto &[tid, isz, bsz, tg] = thread_summary[i];
        ofs << "    {\"tid\": " << tid << ", \"tag\": \"" << tg << "\", \"init\": " << isz
            << ", \"best\": " << bsz << "}" << (i + 1 < n_threads ? "," : "") << "\n";
    }
    ofs << "  ],\n  \"vertices\": [";
    for (size_t i = 0; i < global_best_S.size(); ++i) {
        if (i) ofs << ",";
        ofs << global_best_S[i];
    }
    ofs << "]\n}\n";
    ofs.close();
    return 0;
}
