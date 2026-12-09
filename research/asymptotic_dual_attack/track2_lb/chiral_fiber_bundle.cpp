#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

static constexpr int MAX_D = 12;

struct Vec {
    alignas(16) uint8_t c[16];
};

static inline uint64_t pack_vec(const Vec& v, int d) {
    uint64_t key = 0;
    for (int i = 0; i < d; ++i) {
        key = (key << 3) | static_cast<uint64_t>(v.c[i]);
    }
    return key;
}

static inline Vec add_mod7(const Vec& a, const Vec& b, int d) {
    Vec r{};
    for (int i = 0; i < d; ++i) {
        uint8_t s = a.c[i] + b.c[i];
        r.c[i] = (s >= 7) ? static_cast<uint8_t>(s - 7) : s;
    }
    return r;
}

static inline Vec sub_mod7(const Vec& a, const Vec& b, int d) {
    Vec r{};
    for (int i = 0; i < d; ++i) {
        int s = static_cast<int>(a.c[i]) - static_cast<int>(b.c[i]);
        r.c[i] = static_cast<uint8_t>(s < 0 ? s + 7 : s);
    }
    return r;
}

static inline Vec neg_mod7(const Vec& a, int d) {
    Vec r{};
    for (int i = 0; i < d; ++i) {
        r.c[i] = (a.c[i] == 0) ? 0 : static_cast<uint8_t>(7 - a.c[i]);
    }
    return r;
}

static inline bool c7_adj_or_eq(const Vec& a, const Vec& b, int d) {
    for (int i = 0; i < d; ++i) {
        int diff = static_cast<int>(a.c[i]) - static_cast<int>(b.c[i]);
        if (diff < 0) diff = -diff;
        if (diff > 1 && diff < 6) return false;
    }
    return true;
}

// ============================================================================
// MODE 1: Exp 2B-1 (d = 7) Full 7^7 Torus Soft-Waveguide Chiral Multi-Fiber Strike
// ============================================================================
static constexpr int D7 = 7;
static constexpr int N7 = 823543; // 7^7
static constexpr int POW7[7] = {117649, 16807, 2401, 343, 49, 7, 1};

static inline int encode7(const int c[7]) {
    return c[0]*POW7[0] + c[1]*POW7[1] + c[2]*POW7[2] + c[3]*POW7[3]
         + c[4]*POW7[4] + c[5]*POW7[5] + c[6]*POW7[6];
}

static inline void decode7(int idx, int c[7]) {
    for (int i = 6; i >= 0; --i) {
        c[i] = idx % 7;
        idx /= 7;
    }
}

static int NB7[7][3];
static int NEG7[N7];
static float WAVE7[N7];

static void init_d7_tables() {
    for (int x = 0; x < 7; ++x) {
        NB7[x][0] = (x + 6) % 7;
        NB7[x][1] = x;
        NB7[x][2] = (x + 1) % 7;
    }
    // Soft (1, 3, 6) raised-cosine wave guidance:
    // Sum over the 7 cyclic shifts of k = (1, 3, 6, 0, 0, 0, 0) and (1, 3, 6, 6, 0, 0, 0)
    // Purely soft guidance (no zero-plane hard walls!)
    const int k1[7] = {1, 3, 6, 0, 0, 0, 0};
    const int k2[7] = {1, 3, 6, 6, 0, 0, 0};
    double cos7[7];
    for (int r = 0; r < 7; ++r) {
        cos7[r] = std::cos(2.0 * M_PI * r / 7.0);
    }
    #pragma omp parallel for schedule(static)
    for (int idx = 0; idx < N7; ++idx) {
        int c[7], nc[7];
        decode7(idx, c);
        for (int i = 0; i < 7; ++i) nc[i] = (7 - c[i]) % 7;
        NEG7[idx] = encode7(nc);
        double w = 0.0;
        for (int sh = 0; sh < 7; ++sh) {
            int dot1 = 0, dot2 = 0;
            for (int j = 0; j < 7; ++j) {
                dot1 += k1[j] * c[(j + sh) % 7];
                dot2 += k2[j] * c[(j + sh) % 7];
            }
            w += 0.5 * cos7[dot1 % 7] + 0.5 * cos7[dot2 % 7];
        }
        WAVE7[idx] = static_cast<float>(w / 7.0);
    }
}

static inline void update_conflicts7(int idx, int delta, std::vector<uint16_t>& ccnt) {
    int c[7];
    decode7(idx, c);
    for (int a0 = 0; a0 < 3; ++a0) {
        int i0 = NB7[c[0]][a0] * POW7[0];
        for (int a1 = 0; a1 < 3; ++a1) {
            int i1 = i0 + NB7[c[1]][a1] * POW7[1];
            for (int a2 = 0; a2 < 3; ++a2) {
                int i2 = i1 + NB7[c[2]][a2] * POW7[2];
                for (int a3 = 0; a3 < 3; ++a3) {
                    int i3 = i2 + NB7[c[3]][a3] * POW7[3];
                    for (int a4 = 0; a4 < 3; ++a4) {
                        int i4 = i3 + NB7[c[4]][a4] * POW7[4];
                        for (int a5 = 0; a5 < 3; ++a5) {
                            int i5 = i4 + NB7[c[5]][a5] * POW7[5];
                            for (int a6 = 0; a6 < 3; ++a6) {
                                int nb = i5 + NB7[c[6]][a6];
                                ccnt[nb] = static_cast<uint16_t>(static_cast<int>(ccnt[nb]) + delta);
                            }
                        }
                    }
                }
            }
        }
    }
    ccnt[idx] = static_cast<uint16_t>(static_cast<int>(ccnt[idx]) - delta);
}

static inline bool is_adj7_idx(int u, int v) {
    if (u == v) return false;
    for (int i = 0; i < 7; ++i) {
        int du = u % 7; u /= 7;
        int dv = v % 7; v /= 7;
        int d = du - dv;
        if (d < 0) d = -d;
        if (d > 1 && d < 6) return false;
    }
    return true;
}

static void collect_free_neighbors7(
    int idx,
    const std::vector<uint8_t>& in_set,
    const std::vector<uint16_t>& ccnt,
    std::vector<int>& out_free
) {
    out_free.clear();
    int c[7];
    decode7(idx, c);
    for (int a0 = 0; a0 < 3; ++a0) {
        int i0 = NB7[c[0]][a0] * POW7[0];
        for (int a1 = 0; a1 < 3; ++a1) {
            int i1 = i0 + NB7[c[1]][a1] * POW7[1];
            for (int a2 = 0; a2 < 3; ++a2) {
                int i2 = i1 + NB7[c[2]][a2] * POW7[2];
                for (int a3 = 0; a3 < 3; ++a3) {
                    int i3 = i2 + NB7[c[3]][a3] * POW7[3];
                    for (int a4 = 0; a4 < 3; ++a4) {
                        int i4 = i3 + NB7[c[4]][a4] * POW7[4];
                        for (int a5 = 0; a5 < 3; ++a5) {
                            int i5 = i4 + NB7[c[5]][a5] * POW7[5];
                            for (int a6 = 0; a6 < 3; ++a6) {
                                int nb = i5 + NB7[c[6]][a6];
                                if (nb == 0) continue; // 0 is self-inverse under -I
                                if (!in_set[nb] && ccnt[nb] == 0 && !in_set[NEG7[nb]]) {
                                    out_free.push_back(nb);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

static void collect_conflicts_of_vertex7(
    int idx,
    const std::vector<uint8_t>& in_set,
    std::vector<int>& out_conf
) {
    int c[7];
    decode7(idx, c);
    for (int a0 = 0; a0 < 3; ++a0) {
        int i0 = NB7[c[0]][a0] * POW7[0];
        for (int a1 = 0; a1 < 3; ++a1) {
            int i1 = i0 + NB7[c[1]][a1] * POW7[1];
            for (int a2 = 0; a2 < 3; ++a2) {
                int i2 = i1 + NB7[c[2]][a2] * POW7[2];
                for (int a3 = 0; a3 < 3; ++a3) {
                    int i3 = i2 + NB7[c[3]][a3] * POW7[3];
                    for (int a4 = 0; a4 < 3; ++a4) {
                        int i4 = i3 + NB7[c[4]][a4] * POW7[4];
                        for (int a5 = 0; a5 < 3; ++a5) {
                            int i5 = i4 + NB7[c[5]][a5] * POW7[5];
                            for (int a6 = 0; a6 < 3; ++a6) {
                                int nb = i5 + NB7[c[6]][a6];
                                if (in_set[nb]) out_conf.push_back(nb);
                            }
                        }
                    }
                }
            }
        }
    }
    if (in_set[NEG7[idx]]) out_conf.push_back(NEG7[idx]);
}

static int run_exp2b1(
    const std::string& seed_path,
    const std::string& fiber_path,
    double time_limit_sec,
    const std::string& out_path
) {
    init_d7_tables();

    // Load seed
    std::vector<int> seed_pts;
    {
        std::ifstream fin(seed_path);
        if (!fin) {
            std::cerr << "Error opening seed: " << seed_path << "\n";
            return 1;
        }
        int c[7];
        while (fin >> c[0] >> c[1] >> c[2] >> c[3] >> c[4] >> c[5] >> c[6]) {
            seed_pts.push_back(encode7(c));
        }
    }

    // Load rank-1 fibers (|L|=7)
    std::vector<std::array<std::array<int, 7>, 7>> fibers;
    {
        std::ifstream fin(fiber_path);
        if (!fin) {
            std::cerr << "Error opening fibers: " << fiber_path << "\n";
            return 1;
        }
        int K, F, d_in;
        fin >> K >> F >> d_in;
        if (d_in != 7 || F != 7) {
            std::cerr << "Expected d=7 F=7 fibers for exp2b1, got d=" << d_in << " F=" << F << "\n";
            return 1;
        }
        fibers.resize(K);
        for (int k = 0; k < K; ++k) {
            for (int f = 0; f < 7; ++f) {
                for (int j = 0; j < 7; ++j) fin >> fibers[k][f][j];
            }
        }
    }

    std::cout << "[Exp2B-1] Loaded seed=" << seed_pts.size()
              << ", rank-1 chiral fibers=" << fibers.size()
              << ", threads=" << omp_get_max_threads()
              << ", time_limit=" << time_limit_sec << "s\n" << std::flush;

    auto t_start = std::chrono::steady_clock::now();
    std::atomic<int> global_best_sz(static_cast<int>(seed_pts.size()));
    std::vector<int> global_best_pts = seed_pts;
    omp_lock_t best_lock;
    omp_init_lock(&best_lock);

    std::atomic<uint64_t> total_fiber_accepts(0);
    std::atomic<uint64_t> total_1_2_gains(0);
    std::atomic<uint64_t> total_plateau_moves(0);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20260801ULL + static_cast<uint64_t>(tid) * 1000003ULL);

        // Diverse per-thread parameters: soft-waveguide weight & fiber-switching rate
        float wave_w = (tid % 4 == 0) ? 0.0f : (tid % 4 == 1 ? 0.15f : (tid % 4 == 2 ? 0.35f : 0.60f));
        double p_plat = 0.25 + 0.15 * (tid % 4);
        int fiber_every = (tid % 2 == 0) ? 16 : 32;

        std::vector<uint8_t> in_set(N7, 0);
        std::vector<uint16_t> ccnt(N7, 0);
        std::vector<int> active;
        active.reserve(4500);

        auto load_state = [&](const std::vector<int>& pts) {
            std::fill(in_set.begin(), in_set.end(), 0);
            std::fill(ccnt.begin(), ccnt.end(), 0);
            active.clear();
            for (int v : pts) {
                if (v == 0 || in_set[v] || in_set[NEG7[v]] || ccnt[v] > 0) continue;
                in_set[v] = 1;
                active.push_back(v);
                update_conflicts7(v, +1, ccnt);
            }
        };

        auto add_v = [&](int v) {
            in_set[v] = 1;
            active.push_back(v);
            update_conflicts7(v, +1, ccnt);
        };

        auto remove_at = [&](size_t pos) {
            int v = active[pos];
            in_set[v] = 0;
            update_conflicts7(v, -1, ccnt);
            active[pos] = active.back();
            active.pop_back();
        };

        auto remove_v = [&](int v) {
            in_set[v] = 0;
            update_conflicts7(v, -1, ccnt);
            for (size_t i = 0; i < active.size(); ++i) {
                if (active[i] == v) {
                    active[i] = active.back();
                    active.pop_back();
                    return;
                }
            }
        };

        load_state(seed_pts);

        std::vector<int> free_nb;
        free_nb.reserve(256);
        std::vector<int> packed;
        packed.reserve(32);
        std::vector<int> conf_list;
        conf_list.reserve(128);

        int local_best_sz = static_cast<int>(active.size());
        uint64_t iter = 0;
        uint64_t last_improve_iter = 0;

        while (true) {
            if ((iter & 255) == 0) {
                double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (elapsed >= time_limit_sec) break;
            }
            ++iter;

            // Periodic sync to global best + light chiral perturbation if stalled
            if (iter - last_improve_iter > 40000) {
                omp_set_lock(&best_lock);
                std::vector<int> snap = global_best_pts;
                omp_unset_lock(&best_lock);
                load_state(snap);
                // Remove 3..6 random vertices and refill greedily to explore new basin
                int n_drop = 3 + static_cast<int>(rng() % 4);
                std::vector<int> dropped;
                for (int d_i = 0; d_i < n_drop && !active.empty(); ++d_i) {
                    size_t pos = rng() % active.size();
                    dropped.push_back(active[pos]);
                    remove_at(pos);
                }
                for (int u : dropped) {
                    collect_free_neighbors7(u, in_set, ccnt, free_nb);
                    std::shuffle(free_nb.begin(), free_nb.end(), rng);
                    for (int w : free_nb) {
                        if (!in_set[w] && ccnt[w] == 0 && !in_set[NEG7[w]] && w != 0) {
                            add_v(w);
                        }
                    }
                }
                last_improve_iter = iter;
            }

            // Move A: 1-out / k-in exact local MIS + soft-waveguide plateau walk
            if (!active.empty()) {
                size_t pos = rng() % active.size();
                int u = active[pos];
                remove_at(pos);
                collect_free_neighbors7(u, in_set, ccnt, free_nb);

                // First check if ANY non-adjacent chiral pair exists in free_nb
                int best_a = -1, best_b = -1;
                float best_pair_score = -1e9f;
                int fn = static_cast<int>(free_nb.size());
                if (fn >= 2) {
                    // Sort by soft wave score + small noise
                    if (fn > 48) {
                        std::shuffle(free_nb.begin(), free_nb.end(), rng);
                        fn = 48;
                    }
                    for (int i = 0; i < fn; ++i) {
                        int wi = free_nb[i];
                        for (int j = i + 1; j < fn; ++j) {
                            int wj = free_nb[j];
                            if (wi == NEG7[wj]) continue; // chiral constraint!
                            if (!is_adj7_idx(wi, wj)) {
                                float sc = wave_w * (WAVE7[wi] + WAVE7[wj]) + 0.01f * static_cast<float>(rng() & 255);
                                if (sc > best_pair_score) {
                                    best_pair_score = sc;
                                    best_a = wi;
                                    best_b = wj;
                                }
                            }
                        }
                    }
                }

                if (best_a != -1) {
                    add_v(best_a);
                    add_v(best_b);
                    // Greedily add any more compatible free vertices!
                    for (int w : free_nb) {
                        if (w != best_a && w != best_b && !in_set[w] && ccnt[w] == 0 && !in_set[NEG7[w]]) {
                            add_v(w);
                        }
                    }
                    total_1_2_gains.fetch_add(1, std::memory_order_relaxed);
                    last_improve_iter = iter;
                } else {
                    // Plateau 1-out / 1-in move biased by soft (1,3,6) wave score
                    int chosen = u;
                    if (fn >= 2 && (static_cast<double>(rng() % 10000) / 10000.0) < p_plat) {
                        float best_sc = -1e9f;
                        for (int w : free_nb) {
                            if (w == u) continue;
                            float sc = wave_w * WAVE7[w] + 0.25f * static_cast<float>(rng() % 1000) / 1000.0f;
                            if (sc > best_sc) {
                                best_sc = sc;
                                chosen = w;
                            }
                        }
                        if (chosen != u) total_plateau_moves.fetch_add(1, std::memory_order_relaxed);
                    }
                    add_v(chosen);
                }
            }

            // Move B: Chiral Multi-Fiber (|L|=7) Tunneling
            if (!fibers.empty() && (iter % static_cast<uint64_t>(fiber_every) == 0)) {
                size_t fk = rng() % fibers.size();
                int base_v = static_cast<int>(rng() % N7);
                int bc[7];
                decode7(base_v, bc);
                int fpts[7];
                bool self_chiral = true;
                for (int f = 0; f < 7; ++f) {
                    int tc[7];
                    for (int j = 0; j < 7; ++j) tc[j] = (bc[j] + fibers[fk][f][j]) % 7;
                    fpts[f] = encode7(tc);
                    if (fpts[f] == 0) { self_chiral = false; break; }
                }
                if (self_chiral) {
                    for (int i = 0; i < 7 && self_chiral; ++i) {
                        for (int j = 0; j < 7; ++j) {
                            if (fpts[i] == NEG7[fpts[j]]) { self_chiral = false; break; }
                        }
                    }
                }
                if (self_chiral) {
                    conf_list.clear();
                    for (int f = 0; f < 7; ++f) {
                        collect_conflicts_of_vertex7(fpts[f], in_set, conf_list);
                    }
                    std::sort(conf_list.begin(), conf_list.end());
                    conf_list.erase(std::unique(conf_list.begin(), conf_list.end()), conf_list.end());
                    if (conf_list.size() <= 7) {
                        // Perform 7-point chiral fiber swap!
                        for (int u : conf_list) remove_v(u);
                        for (int f = 0; f < 7; ++f) {
                            if (!in_set[fpts[f]] && ccnt[fpts[f]] == 0 && !in_set[NEG7[fpts[f]]]) {
                                add_v(fpts[f]);
                            }
                        }
                        // Greedily fill any newly freed neighbors of removed vertices
                        for (int u : conf_list) {
                            collect_free_neighbors7(u, in_set, ccnt, free_nb);
                            for (int w : free_nb) {
                                if (!in_set[w] && ccnt[w] == 0 && !in_set[NEG7[w]] && w != 0) {
                                    add_v(w);
                                }
                            }
                        }
                        total_fiber_accepts.fetch_add(1, std::memory_order_relaxed);
                        if (static_cast<int>(active.size()) > local_best_sz) last_improve_iter = iter;
                    }
                }
            }

            if (static_cast<int>(active.size()) > local_best_sz) {
                local_best_sz = static_cast<int>(active.size());
                if (local_best_sz > global_best_sz.load(std::memory_order_relaxed)) {
                    omp_set_lock(&best_lock);
                    if (local_best_sz > global_best_sz.load(std::memory_order_relaxed)) {
                        global_best_sz.store(local_best_sz, std::memory_order_relaxed);
                        global_best_pts = active;
                        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                        std::cout << "  [Exp2B-1 t=" << std::fixed << std::setprecision(1) << el
                                  << "s tid=" << tid << "] NEW CHIRAL d=7 RECORD: " << local_best_sz
                                  << " (root=" << std::setprecision(6) << std::pow(static_cast<double>(local_best_sz), 1.0/7.0)
                                  << ")\n" << std::flush;
                    }
                    omp_unset_lock(&best_lock);
                }
            }
        }
    }

    omp_destroy_lock(&best_lock);

    // Exact verification of global_best_pts
    std::sort(global_best_pts.begin(), global_best_pts.end());
    int dups = 0, edges = 0, neg_ov = 0;
    std::unordered_set<int> pset(global_best_pts.begin(), global_best_pts.end());
    dups = static_cast<int>(global_best_pts.size()) - static_cast<int>(pset.size());
    for (int v : global_best_pts) {
        if (pset.count(NEG7[v])) ++neg_ov;
    }
    int M = static_cast<int>(global_best_pts.size());
    #pragma omp parallel for reduction(+:edges) schedule(dynamic, 32)
    for (int i = 0; i < M; ++i) {
        for (int j = i + 1; j < M; ++j) {
            if (is_adj7_idx(global_best_pts[i], global_best_pts[j])) ++edges;
        }
    }

    std::cout << "[Exp2B-1] DONE: M=" << M << " dups=" << dups << " edges=" << edges
              << " |S cap -S|=" << neg_ov
              << " 1-2_gains=" << total_1_2_gains.load()
              << " fiber_swaps=" << total_fiber_accepts.load()
              << " plateau=" << total_plateau_moves.load() << "\n" << std::flush;

    if (dups != 0 || edges != 0 || neg_ov != 0) {
        std::cerr << "VERIFICATION FAILED in Exp2B-1!\n";
        return 2;
    }

    std::ofstream fout(out_path);
    for (int v : global_best_pts) {
        int c[7];
        decode7(v, c);
        fout << c[0] << " " << c[1] << " " << c[2] << " " << c[3] << " " << c[4] << " " << c[5] << " " << c[6] << "\n";
    }
    return 0;
}

// ============================================================================
// MODE 2: Dimension-General Multi-Fiber Chiral Bundle WMIS Engine (d = 7..10)
// ============================================================================
struct Coset {
    Vec v;
    int f;
};

static int run_bundle(
    int d,
    const std::string& fiber_path,
    int single_only,
    double time_limit_sec,
    const std::string& out_witness_path,
    const std::string& out_meta_path
) {
    // Load K fibers of size F
    int K = 0, F = 0, d_in = 0;
    std::vector<std::vector<Vec>> fibers;
    {
        std::ifstream fin(fiber_path);
        if (!fin) {
            std::cerr << "Error opening fiber file: " << fiber_path << "\n";
            return 1;
        }
        fin >> K >> F >> d_in;
        if (d_in != d) {
            std::cerr << "Dimension mismatch: expected " << d << ", got " << d_in << "\n";
            return 1;
        }
        if (single_only) K = 1;
        fibers.resize(K, std::vector<Vec>(F));
        for (int k = 0; k < K; ++k) {
            for (int i = 0; i < F; ++i) {
                Vec v{};
                for (int j = 0; j < d; ++j) {
                    int x; fin >> x;
                    v.c[j] = static_cast<uint8_t>(x);
                }
                fibers[k][i] = v;
            }
        }
    }

    // Precompute deduplicated sumsets D[a][b] = L_a + L_b (mod 7) and sorted packed keys for O(log|D|) chirality check
    std::vector<std::vector<std::vector<Vec>>> sumsets(K, std::vector<std::vector<Vec>>(K));
    std::vector<std::vector<std::vector<uint64_t>>> sumkeys(K, std::vector<std::vector<uint64_t>>(K));

    #pragma omp parallel for collapse(2) schedule(dynamic)
    for (int a = 0; a < K; ++a) {
        for (int b = 0; b < K; ++b) {
            std::unordered_set<uint64_t> seen;
            seen.reserve(static_cast<size_t>(F) * 8);
            std::vector<Vec> vecs;
            std::vector<uint64_t> keys;
            for (int i = 0; i < F; ++i) {
                for (int j = 0; j < F; ++j) {
                    Vec s = add_mod7(fibers[a][i], fibers[b][j], d);
                    uint64_t key = pack_vec(s, d);
                    if (seen.insert(key).second) {
                        vecs.push_back(s);
                        keys.push_back(key);
                    }
                }
            }
            std::sort(keys.begin(), keys.end());
            sumsets[a][b] = std::move(vecs);
            sumkeys[a][b] = std::move(keys);
        }
    }

    std::cout << "[Bundle d=" << d << " K=" << K << " F=" << F << " single=" << single_only
              << "] Precomputed sumsets (|D_00|=" << sumsets[0][0].size()
              << (K > 1 ? ", |D_01|=" + std::to_string(sumsets[0][1].size()) : "")
              << "), running " << time_limit_sec << "s on " << omp_get_max_threads() << " threads\n" << std::flush;

    auto coset_self_chiral = [&](const Vec& v, int f) -> bool {
        // (v + L_f) cap (-v + L_f) == empty <=> v not in L_f
        uint64_t k = pack_vec(v, d);
        const auto& sk = sumkeys[f][f];
        return !std::binary_search(sk.begin(), sk.end(), k);
    };

    auto cosets_conflict = [&](const Coset& a, const Coset& b) -> bool {
        // 1) Chirality check: (v_a + v_b) in L_a + L_b
        Vec s = add_mod7(a.v, b.v, d);
        uint64_t ks = pack_vec(s, d);
        const auto& sk = sumkeys[a.f][b.f];
        if (std::binary_search(sk.begin(), sk.end(), ks)) return true;
        // 2) C_7^d adjacency check: exists u in D[a.f][b.f] with c7_adj_or_eq(v_a - v_b, u)
        Vec diff = sub_mod7(a.v, b.v, d);
        const auto& D = sumsets[a.f][b.f];
        const size_t nD = D.size();
        for (size_t i = 0; i < nD; ++i) {
            if (c7_adj_or_eq(diff, D[i], d)) return true;
        }
        return false;
    };

    auto t_start = std::chrono::steady_clock::now();
    std::atomic<int> global_best_n(0);
    std::vector<Coset> global_best;
    omp_lock_t best_lock;
    omp_init_lock(&best_lock);

    std::atomic<uint64_t> total_proposals(0);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(99887766ULL + static_cast<uint64_t>(d) * 10007ULL + static_cast<uint64_t>(tid) * 7919ULL + static_cast<uint64_t>(single_only) * 131ULL);

        std::vector<Coset> cur;
        cur.reserve(1024);
        int local_best_n = 0;
        uint64_t props = 0;
        uint64_t last_imp = 0;

        // Per-thread diversity: probability of proposing same-fiber vs cross-fiber
        double p_cross = (K == 1) ? 0.0 : (tid % 4 == 0 ? 0.15 : (tid % 4 == 1 ? 0.35 : (tid % 4 == 2 ? 0.60 : 0.85)));
        double p_plat = 0.25 + 0.15 * (tid % 4);

        auto rand_coset = [&](int pref_f) -> Coset {
            Coset c{};
            c.f = (pref_f >= 0 && pref_f < K) ? pref_f : static_cast<int>(rng() % static_cast<uint64_t>(K));
            do {
                for (int j = 0; j < d; ++j) c.v.c[j] = static_cast<uint8_t>(rng() % 7);
            } while (!coset_self_chiral(c.v, c.f));
            return c;
        };

        auto near_coset = [&](const Coset& base, bool allow_switch) -> Coset {
            Coset c = base;
            if (allow_switch && K > 1 && (static_cast<double>(rng() % 1000) / 1000.0) < p_cross) {
                c.f = static_cast<int>(rng() % static_cast<uint64_t>(K));
            }
            int n_ch = 1 + static_cast<int>(rng() % 3);
            for (int t = 0; t < n_ch; ++t) {
                int j = static_cast<int>(rng() % static_cast<uint64_t>(d));
                int delta = 1 + static_cast<int>(rng() % 6);
                c.v.c[j] = static_cast<uint8_t>((c.v.c[j] + delta) % 7);
            }
            if (!coset_self_chiral(c.v, c.f)) return rand_coset(c.f);
            return c;
        };

        // Fast greedy initialization
        for (int tries = 0; tries < 20000; ++tries) {
            int f_pick = (K == 1) ? 0 : ((tries < 8000 && tid % 2 == 0) ? 0 : static_cast<int>(rng() % static_cast<uint64_t>(K)));
            Coset cand = rand_coset(f_pick);
            bool ok = true;
            for (const auto& ex : cur) {
                if (cosets_conflict(cand, ex)) { ok = false; break; }
            }
            if (ok) cur.push_back(cand);
        }

        while (true) {
            if ((props & 511) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (el >= time_limit_sec) break;
            }
            ++props;

            // Periodic sync + ruin-and-recreate if stalled
            if (props - last_imp > 150000 && global_best_n.load(std::memory_order_relaxed) > 0) {
                omp_set_lock(&best_lock);
                cur = global_best;
                omp_unset_lock(&best_lock);
                int n_drop = 2 + static_cast<int>(rng() % 4);
                for (int t = 0; t < n_drop && !cur.empty(); ++t) {
                    size_t idx = rng() % cur.size();
                    cur[idx] = cur.back();
                    cur.pop_back();
                }
                last_imp = props;
            }

            // Propose candidate coset (50% global random, 50% near-existing Keller shear)
            Coset cand;
            if (!cur.empty() && (rng() & 1)) {
                cand = near_coset(cur[rng() % cur.size()], true);
            } else {
                int f_pick = (K == 1) ? 0 : (((static_cast<double>(rng() % 1000) / 1000.0) < p_cross)
                             ? static_cast<int>(rng() % static_cast<uint64_t>(K)) : 0);
                cand = rand_coset(f_pick);
            }

            int conf_cnt = 0;
            int conf_idx = -1;
            const int cur_n = static_cast<int>(cur.size());
            for (int i = 0; i < cur_n; ++i) {
                if (cosets_conflict(cand, cur[i])) {
                    ++conf_cnt;
                    conf_idx = i;
                    if (conf_cnt >= 2) break;
                }
            }

            if (conf_cnt == 0) {
                cur.push_back(cand);
                last_imp = props;
            } else if (conf_cnt == 1) {
                // Try 1-out / 2-in: search 24 candidates near cur[conf_idx] for a second coset
                // that ONLY conflicts with cur[conf_idx] and not with cand!
                Coset victim = cur[conf_idx];
                bool gained = false;
                for (int b = 0; b < 24; ++b) {
                    Coset cand2 = (b < 16) ? near_coset(victim, true) : rand_coset(-1);
                    if (cosets_conflict(cand, cand2)) continue;
                    bool ok2 = true;
                    for (int i = 0; i < cur_n; ++i) {
                        if (i == conf_idx) continue;
                        if (cosets_conflict(cand2, cur[i])) { ok2 = false; break; }
                    }
                    if (ok2) {
                        cur[conf_idx] = cand;
                        cur.push_back(cand2);
                        gained = true;
                        last_imp = props;
                        break;
                    }
                }
                if (!gained && (static_cast<double>(rng() % 10000) / 10000.0) < p_plat) {
                    cur[conf_idx] = cand;
                }
            }

            if (static_cast<int>(cur.size()) > local_best_n) {
                local_best_n = static_cast<int>(cur.size());
                if (local_best_n > global_best_n.load(std::memory_order_relaxed)) {
                    omp_set_lock(&best_lock);
                    if (local_best_n > global_best_n.load(std::memory_order_relaxed)) {
                        global_best_n.store(local_best_n, std::memory_order_relaxed);
                        global_best = cur;
                        int total_pts = local_best_n * F;
                        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                        std::cout << "  [Bundle d=" << d << " K=" << K << " t=" << std::fixed << std::setprecision(1) << el
                                  << "s] NEW BEST: " << local_best_n << " cosets = " << total_pts
                                  << " pts (root=" << std::setprecision(6) << std::pow(static_cast<double>(total_pts), 1.0/d)
                                  << ")\n" << std::flush;
                    }
                    omp_unset_lock(&best_lock);
                }
            }
        }
        total_proposals.fetch_add(props, std::memory_order_relaxed);
    }

    omp_destroy_lock(&best_lock);

    // Exact coset-level verification of global_best
    int n_cosets = static_cast<int>(global_best.size());
    int coset_conflicts = 0;
    int self_chiral_fail = 0;
    std::vector<int> fiber_hist(K, 0);
    for (int i = 0; i < n_cosets; ++i) {
        fiber_hist[global_best[i].f]++;
        if (!coset_self_chiral(global_best[i].v, global_best[i].f)) ++self_chiral_fail;
        for (int j = i + 1; j < n_cosets; ++j) {
            if (cosets_conflict(global_best[i], global_best[j])) ++coset_conflicts;
        }
    }

    // Expand to raw integer points and check duplicates + chirality (and brute-force edges for N <= 25000)
    std::vector<Vec> all_pts;
    all_pts.reserve(static_cast<size_t>(n_cosets) * static_cast<size_t>(F));
    std::unordered_set<uint64_t> pkeys;
    pkeys.reserve(static_cast<size_t>(n_cosets) * static_cast<size_t>(F) * 2);
    int pt_dups = 0;
    for (const auto& c : global_best) {
        for (int i = 0; i < F; ++i) {
            Vec p = add_mod7(c.v, fibers[c.f][i], d);
            uint64_t pk = pack_vec(p, d);
            if (!pkeys.insert(pk).second) ++pt_dups;
            all_pts.push_back(p);
        }
    }
    int neg_ov = 0;
    for (const auto& p : all_pts) {
        if (pkeys.count(pack_vec(neg_mod7(p, d), d))) ++neg_ov;
    }

    int bf_edges = 0;
    if (all_pts.size() <= 25000) {
        int M = static_cast<int>(all_pts.size());
        #pragma omp parallel for reduction(+:bf_edges) schedule(dynamic, 32)
        for (int i = 0; i < M; ++i) {
            for (int j = i + 1; j < M; ++j) {
                if (c7_adj_or_eq(all_pts[i], all_pts[j], d)) ++bf_edges;
            }
        }
    }

    int dom_cnt = 0;
    int active_fibers = 0;
    for (int k = 0; k < K; ++k) {
        if (fiber_hist[k] > dom_cnt) dom_cnt = fiber_hist[k];
        if (fiber_hist[k] > 0) ++active_fibers;
    }
    double cross_survival = (n_cosets > 0) ? static_cast<double>(n_cosets - dom_cnt) / static_cast<double>(n_cosets) : 0.0;

    std::cout << "[Bundle d=" << d << " K=" << K << " F=" << F << "] DONE: cosets=" << n_cosets
              << " N=" << all_pts.size() << " root=" << std::fixed << std::setprecision(6)
              << std::pow(static_cast<double>(all_pts.size()), 1.0 / d)
              << " coset_conf=" << coset_conflicts << " dups=" << pt_dups
              << " bf_edges=" << bf_edges << " |S cap -S|=" << neg_ov
              << " active_fibers=" << active_fibers << "/" << K
              << " cross_survival=" << std::setprecision(4) << cross_survival
              << " props=" << total_proposals.load() << "\n" << std::flush;

    if (coset_conflicts != 0 || self_chiral_fail != 0 || pt_dups != 0 || bf_edges != 0 || neg_ov != 0) {
        std::cerr << "VERIFICATION FAILED in run_bundle!\n";
        return 2;
    }

    if (!out_witness_path.empty() && out_witness_path != "NONE") {
        std::ofstream fout(out_witness_path);
        for (const auto& p : all_pts) {
            for (int j = 0; j < d; ++j) {
                if (j > 0) fout << " ";
                fout << static_cast<int>(p.c[j]);
            }
            fout << "\n";
        }
    }

    if (!out_meta_path.empty() && out_meta_path != "NONE") {
        std::ofstream fmeta(out_meta_path);
        fmeta << "{\n"
              << "  \"d\": " << d << ",\n"
              << "  \"K\": " << K << ",\n"
              << "  \"F\": " << F << ",\n"
              << "  \"single_only\": " << single_only << ",\n"
              << "  \"n_cosets\": " << n_cosets << ",\n"
              << "  \"N_d\": " << all_pts.size() << ",\n"
              << "  \"N_d_root\": " << std::fixed << std::setprecision(6) << std::pow(static_cast<double>(all_pts.size()), 1.0 / d) << ",\n"
              << "  \"coset_conflicts\": " << coset_conflicts << ",\n"
              << "  \"dups\": " << pt_dups << ",\n"
              << "  \"bf_edges\": " << bf_edges << ",\n"
              << "  \"neg_overlap\": " << neg_ov << ",\n"
              << "  \"active_fibers\": " << active_fibers << ",\n"
              << "  \"cross_fiber_survival_rate\": " << std::setprecision(6) << cross_survival << ",\n"
              << "  \"total_proposals\": " << total_proposals.load() << ",\n"
              << "  \"fiber_hist\": [";
        for (int k = 0; k < K; ++k) {
            if (k > 0) fmeta << ", ";
            fmeta << fiber_hist[k];
        }
        fmeta << "]\n}\n";
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage:\n"
                  << "  " << argv[0] << " exp2b1 <seed_txt> <fiber_txt> <time_sec> <out_txt>\n"
                  << "  " << argv[0] << " bundle <d> <fiber_txt> <single_only:0|1> <time_sec> <out_txt|NONE> <out_meta_json>\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "exp2b1" && argc == 6) {
        return run_exp2b1(argv[2], argv[3], std::stod(argv[4]), argv[5]);
    } else if (mode == "bundle" && argc == 8) {
        return run_bundle(std::stoi(argv[2]), argv[3], std::stoi(argv[4]), std::stod(argv[5]), argv[6], argv[7]);
    } else {
        std::cerr << "Invalid arguments.\n";
        return 1;
    }
}
