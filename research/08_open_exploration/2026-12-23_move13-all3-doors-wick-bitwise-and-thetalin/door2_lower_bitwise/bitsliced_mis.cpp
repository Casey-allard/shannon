// Move 13 — Door 2: AVX-512 Bit-Sliced Packed uint64_t MIS Search on U_lowe_K6 / K7 / K8
// Zero float matmuls: pure &, |, ^, ~, __builtin_popcountll across 32 CPU threads.
// Moves: (1,2) swaps, (2,3) swaps, and V_k multi-injection kicks (r=2..6 vertices from new frame).
//
// Build on wick:
//   g++ -O3 -march=native -fopenmp bitsliced_mis.cpp -o bitsliced_mis
// Run:
//   CUDA_VISIBLE_DEVICES="" ./bitsliced_mis <frames_dir> <seed_k5_txt>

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

struct Vert {
    uint8_t c[5];
    bool operator==(const Vert& o) const {
        return c[0]==o.c[0] && c[1]==o.c[1] && c[2]==o.c[2] && c[3]==o.c[3] && c[4]==o.c[4];
    }
};

static inline bool is_adj(const Vert& a, const Vert& b) {
    bool same = true;
    for (int k = 0; k < 5; ++k) {
        uint8_t d = (uint8_t)((a.c[k] - b.c[k] + 7) % 7);
        if (d != 0) same = false;
        if (d > 1 && d < 6) return false;
    }
    return !same;
}

static std::vector<Vert> load_verts(const std::string& path) {
    std::ifstream in(path);
    if (!in) { std::fprintf(stderr, "Cannot open %s\n", path.c_str()); std::exit(1); }
    std::vector<Vert> vs;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        int a[5];
        if (iss >> a[0] >> a[1] >> a[2] >> a[3] >> a[4]) {
            Vert v;
            for (int k = 0; k < 5; ++k) v.c[k] = (uint8_t)((a[k] % 7 + 7) % 7);
            vs.push_back(v);
        }
    }
    return vs;
}

struct GraphBits {
    int n;
    int W; // number of uint64_t words
    std::vector<Vert> verts;
    std::vector<uint64_t> adj; // row v at adj[v*W .. (v+1)*W-1], excludes self
    std::vector<int> v_new;    // vertices not in prev frame U_{k-1}
    std::vector<int> seed_idx;

    inline const uint64_t* row(int v) const { return &adj[(size_t)v * W]; }
    inline bool edge(int u, int v) const { return (adj[(size_t)u * W + (v >> 6)] >> (v & 63)) & 1ULL; }
};

static GraphBits build_graph(const std::string& u_path, const std::string& prev_path, const std::string& seed_path) {
    GraphBits G;
    G.verts = load_verts(u_path);
    G.n = (int)G.verts.size();
    G.W = (G.n + 63) / 64;
    G.adj.assign((size_t)G.n * G.W, 0ULL);

    #pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < G.n; ++i) {
        uint64_t* ri = &G.adj[(size_t)i * G.W];
        for (int j = 0; j < G.n; ++j) {
            if (i != j && is_adj(G.verts[i], G.verts[j])) {
                ri[j >> 6] |= (1ULL << (j & 63));
            }
        }
    }

    auto prev_vs = load_verts(prev_path);
    for (int i = 0; i < G.n; ++i) {
        bool in_prev = false;
        for (const auto& pv : prev_vs) {
            if (G.verts[i] == pv) { in_prev = true; break; }
        }
        if (!in_prev) G.v_new.push_back(i);
    }

    auto seed_vs = load_verts(seed_path);
    for (const auto& sv : seed_vs) {
        for (int i = 0; i < G.n; ++i) {
            if (G.verts[i] == sv) { G.seed_idx.push_back(i); break; }
        }
    }
    // Verify seed independence
    for (size_t i = 0; i < G.seed_idx.size(); ++i) {
        for (size_t j = i + 1; j < G.seed_idx.size(); ++j) {
            if (G.edge(G.seed_idx[i], G.seed_idx[j])) {
                std::fprintf(stderr, "SEED CONFLICT!\n"); std::exit(2);
            }
        }
    }
    return G;
}

static int verify_is(const GraphBits& G, const std::vector<int>& sol) {
    int bad = 0;
    for (size_t i = 0; i < sol.size(); ++i) {
        for (size_t j = i + 1; j < sol.size(); ++j) {
            if (sol[i] == sol[j] || G.edge(sol[i], sol[j])) bad++;
        }
    }
    return bad;
}

struct SolState {
    const GraphBits* G;
    int W, n;
    std::vector<uint64_t> inS;     // bitmask of S
    std::vector<int> S_list;
    std::vector<int> tightness;    // number of neighbors in S
    std::vector<uint64_t> free_mask; // vertices not in S and tightness == 0
    std::vector<uint64_t> tight1;    // vertices not in S and tightness == 1

    explicit SolState(const GraphBits& g) : G(&g), W(g.W), n(g.n), inS(g.W, 0), tightness(g.n, 0), free_mask(g.W, 0), tight1(g.W, 0) {
        for (int v = 0; v < n; ++v) free_mask[v >> 6] |= (1ULL << (v & 63));
    }

    inline void add(int v) {
        inS[v >> 6] |= (1ULL << (v & 63));
        free_mask[v >> 6] &= ~(1ULL << (v & 63));
        tight1[v >> 6] &= ~(1ULL << (v & 63));
        S_list.push_back(v);
        const uint64_t* rv = G->row(v);
        for (int w = 0; w < W; ++w) {
            uint64_t bits = rv[w];
            while (bits) {
                int u = (w << 6) + __builtin_ctzll(bits);
                bits &= bits - 1;
                int t = ++tightness[u];
                if (t == 1) {
                    free_mask[w] &= ~(1ULL << (u & 63));
                    if (!((inS[w] >> (u & 63)) & 1ULL)) tight1[w] |= (1ULL << (u & 63));
                } else if (t == 2) {
                    tight1[w] &= ~(1ULL << (u & 63));
                }
            }
        }
    }

    inline void remove(int v) {
        inS[v >> 6] &= ~(1ULL << (v & 63));
        const uint64_t* rv = G->row(v);
        for (int w = 0; w < W; ++w) {
            uint64_t bits = rv[w];
            while (bits) {
                int u = (w << 6) + __builtin_ctzll(bits);
                bits &= bits - 1;
                int t = --tightness[u];
                if (t == 0) {
                    tight1[w] &= ~(1ULL << (u & 63));
                    if (!((inS[w] >> (u & 63)) & 1ULL)) free_mask[w] |= (1ULL << (u & 63));
                } else if (t == 1) {
                    if (!((inS[w] >> (u & 63)) & 1ULL)) tight1[w] |= (1ULL << (u & 63));
                }
            }
        }
        if (tightness[v] == 0) free_mask[v >> 6] |= (1ULL << (v & 63));
        else if (tightness[v] == 1) tight1[v >> 6] |= (1ULL << (v & 63));
        for (size_t i = 0; i < S_list.size(); ++i) {
            if (S_list[i] == v) { S_list[i] = S_list.back(); S_list.pop_back(); break; }
        }
    }

    inline int pop_free() const {
        int s = 0;
        for (int w = 0; w < W; ++w) s += __builtin_popcountll(free_mask[w]);
        return s;
    }

    void greedy_fill(std::mt19937_64& rng) {
        std::vector<int> cands;
        while (true) {
            cands.clear();
            int best_deg = 1e9;
            for (int w = 0; w < W; ++w) {
                uint64_t bits = free_mask[w];
                while (bits) {
                    int u = (w << 6) + __builtin_ctzll(bits);
                    bits &= bits - 1;
                    // Degree inside free_mask via pure bitwise popcount!
                    const uint64_t* ru = G->row(u);
                    int deg = 0;
                    for (int k = 0; k < W; ++k) deg += __builtin_popcountll(ru[k] & free_mask[k]);
                    if (deg < best_deg) {
                        best_deg = deg;
                        cands.clear();
                        cands.push_back(u);
                    } else if (deg == best_deg) {
                        cands.push_back(u);
                    }
                }
            }
            if (cands.empty()) break;
            add(cands[rng() % cands.size()]);
        }
    }

    // Bit-sliced (1, 2) swaps: remove u in S, look for non-adjacent pair in (tight1 & adj(u))
    bool one_two_swaps(std::mt19937_64& rng) {
        bool improved = false;
        std::vector<int> order = S_list;
        std::shuffle(order.begin(), order.end(), rng);
        std::vector<int> cand;
        std::vector<uint64_t> mask(W);
        for (int u : order) {
            if (!((inS[u >> 6] >> (u & 63)) & 1ULL)) continue;
            const uint64_t* ru = G->row(u);
            cand.clear();
            for (int w = 0; w < W; ++w) {
                uint64_t m = tight1[w] & ru[w];
                mask[w] = m;
                while (m) {
                    cand.push_back((w << 6) + __builtin_ctzll(m));
                    m &= m - 1;
                }
            }
            if (cand.size() < 2) continue;
            // Check if any pair in cand is non-adjacent using pure bitwise (mask & ~adj(a))
            int found_a = -1, found_b = -1;
            for (size_t i = 0; i < cand.size() && found_a < 0; ++i) {
                int a = cand[i];
                const uint64_t* ra = G->row(a);
                for (int w = 0; w < W; ++w) {
                    uint64_t avail = mask[w] & ~ra[w];
                    // Clear self bit
                    if (w == (a >> 6)) avail &= ~(1ULL << (a & 63));
                    if (avail) {
                        found_a = a;
                        found_b = (w << 6) + __builtin_ctzll(avail);
                        break;
                    }
                }
            }
            if (found_a >= 0) {
                remove(u);
                add(found_a);
                add(found_b);
                greedy_fill(rng);
                improved = true;
            }
        }
        return improved;
    }

    // Targeted (2, 3) swaps: pick u1 in S, check paired u2 in S with overlapping tight2 neighborhoods!
    bool two_three_swap_sample(std::mt19937_64& rng, int trials) {
        std::vector<uint64_t> tight2(W, 0);
        for (int v = 0; v < n; ++v) {
            if (tightness[v] == 2 && !((inS[v >> 6] >> (v & 63)) & 1ULL))
                tight2[v >> 6] |= (1ULL << (v & 63));
        }
        std::vector<uint64_t> pool(W);
        std::vector<int> cand;
        for (int t = 0; t < trials && S_list.size() >= 2; ++t) {
            int i1 = rng() % S_list.size();
            int u1 = S_list[i1];
            // Pick u2 sharing a tight2 vertex with u1
            const uint64_t* r1 = G->row(u1);
            int shared = -1;
            for (int w = 0; w < W && shared < 0; ++w) {
                uint64_t m = r1[w] & tight2[w];
                if (m) {
                    int idx = (w << 6) + __builtin_ctzll(m);
                    // Find other neighbor of idx in S
                    const uint64_t* ridx = G->row(idx);
                    for (int ww = 0; ww < W; ++ww) {
                        uint64_t mm = ridx[ww] & inS[ww];
                        if (ww == (u1 >> 6)) mm &= ~(1ULL << (u1 & 63));
                        if (mm) { shared = (ww << 6) + __builtin_ctzll(mm); break; }
                    }
                }
            }
            if (shared < 0) continue;
            int u2 = shared;
            const uint64_t* r2 = G->row(u2);
            cand.clear();
            for (int w = 0; w < W; ++w) {
                uint64_t m = ((tight1[w] & (r1[w] | r2[w])) | (tight2[w] & r1[w] & r2[w]));
                pool[w] = m;
                while (m) { cand.push_back((w << 6) + __builtin_ctzll(m)); m &= m - 1; }
            }
            if (cand.size() < 3) continue;
            // Fast 3-IS check in cand using bitwise masks
            int fa = -1, fb = -1, fc = -1;
            for (size_t i = 0; i < cand.size() && fa < 0; ++i) {
                int a = cand[i];
                const uint64_t* ra = G->row(a);
                for (int w = 0; w < W; ++w) {
                    uint64_t mb = pool[w] & ~ra[w];
                    if (w == (a >> 6)) mb &= ~(1ULL << (a & 63));
                    while (mb && fa < 0) {
                        int b = (w << 6) + __builtin_ctzll(mb);
                        mb &= mb - 1;
                        if (b <= a) continue;
                        const uint64_t* rb = G->row(b);
                        for (int ww = w; ww < W; ++ww) {
                            uint64_t mc = pool[ww] & ~ra[ww] & ~rb[ww];
                            if (ww == (a >> 6)) mc &= ~(1ULL << (a & 63));
                            if (ww == (b >> 6)) mc &= ~(1ULL << (b & 63));
                            if (mc) {
                                int c = (ww << 6) + __builtin_ctzll(mc);
                                if (c > b) { fa = a; fb = b; fc = c; break; }
                            }
                        }
                    }
                    if (fa >= 0) break;
                }
            }
            if (fa >= 0) {
                remove(u1); remove(u2);
                add(fa); add(fb); add(fc);
                greedy_fill(rng);
                return true;
            }
        }
        return false;
    }
};

static void run_graph(const std::string& label, const GraphBits& G, double secs, bool comma) {
    auto t0 = std::chrono::steady_clock::now();
    std::atomic<int> global_best((int)G.seed_idx.size());
    std::vector<int> best_sol = G.seed_idx;
    std::atomic<uint64_t> global_kicks(0);
    std::atomic<uint64_t> global_swaps23(0);

    #pragma omp parallel num_threads(32)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(0xD1B54A32D192ED03ULL ^ ((uint64_t)tid * 999983ULL) ^ ((uint64_t)G.n * 31337ULL));
        SolState S(G);
        auto init_from_seed = [&]() {
            S = SolState(G);
            for (int v : G.seed_idx) S.add(v);
            S.greedy_fill(rng);
        };
        init_from_seed();
        uint64_t kicks = 0, s23 = 0;

        while (true) {
            if ((kicks & 31ULL) == 0ULL) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= secs) break;
            }
            std::vector<int> backup = S.S_list;
            int mode = (tid + (int)kicks) % 4;

            if (mode < 2 && !G.v_new.empty()) {
                // V_k multi-injection kick: inject r=2..6 vertices from independent new frame V_k!
                int r_inj = 2 + (int)(rng() % 5);
                std::vector<int> inj;
                for (int t = 0; t < r_inj; ++t) {
                    int v = G.v_new[rng() % G.v_new.size()];
                    if (std::find(inj.begin(), inj.end(), v) == inj.end()) inj.push_back(v);
                }
                for (int v : inj) {
                    if ((S.inS[v >> 6] >> (v & 63)) & 1ULL) continue;
                    // Evict all S-neighbors of v
                    const uint64_t* rv = G.row(v);
                    std::vector<int> ev;
                    for (int w = 0; w < G.W; ++w) {
                        uint64_t m = rv[w] & S.inS[w];
                        while (m) { ev.push_back((w << 6) + __builtin_ctzll(m)); m &= m - 1; }
                    }
                    for (int u : ev) S.remove(u);
                    S.add(v);
                }
                S.greedy_fill(rng);
            } else {
                // Plateau perturbation: pick 1..3 vertices of tightness 1..4, force insert, evict S-neighbors
                int r_p = 1 + (int)(rng() % 3);
                for (int t = 0; t < r_p; ++t) {
                    int v = rng() % G.n;
                    if ((S.inS[v >> 6] >> (v & 63)) & 1ULL) continue;
                    if (S.tightness[v] > 5) continue;
                    const uint64_t* rv = G.row(v);
                    std::vector<int> ev;
                    for (int w = 0; w < G.W; ++w) {
                        uint64_t m = rv[w] & S.inS[w];
                        while (m) { ev.push_back((w << 6) + __builtin_ctzll(m)); m &= m - 1; }
                    }
                    for (int u : ev) S.remove(u);
                    S.add(v);
                }
                S.greedy_fill(rng);
            }

            while (S.one_two_swaps(rng)) {}
            if (S.two_three_swap_sample(rng, 250)) {
                s23++;
                while (S.one_two_swaps(rng)) {}
            }

            int sz = (int)S.S_list.size();
            if (sz > global_best.load()) {
                #pragma omp critical
                {
                    if (sz > global_best.load()) {
                        int bad = verify_is(G, S.S_list);
                        if (bad == 0) {
                            global_best.store(sz);
                            best_sol = S.S_list;
                            std::fprintf(stderr, "[%s] NEW BEST %d (bad=%d)!\n", label.c_str(), sz, bad);
                        }
                    }
                }
            } else if (sz < (int)backup.size()) {
                // Accept plateau equal size; rollback if strictly smaller
                S = SolState(G);
                for (int v : backup) S.add(v);
            }
            kicks++;
            // Occasional fresh seed reset
            if ((kicks % 5000) == 0 && (int)S.S_list.size() <= (int)G.seed_idx.size()) {
                init_from_seed();
            }
        }
        global_kicks.fetch_add(kicks, std::memory_order_relaxed);
        global_swaps23.fetch_add(s23, std::memory_order_relaxed);
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    int bad = verify_is(G, best_sol);
    std::fprintf(stderr, "[%s] n=%d |V_new|=%zu best=%d (bad=%d) kicks=%llu s23=%llu time=%.2fs\n",
                 label.c_str(), G.n, G.v_new.size(), global_best.load(), bad,
                 (unsigned long long)global_kicks.load(), (unsigned long long)global_swaps23.load(), elapsed);

    std::cout << "  {\n"
              << "    \"graph\": \"" << label << "\", \"n\": " << G.n
              << ", \"n_words_u64\": " << G.W
              << ", \"n_v_new\": " << G.v_new.size()
              << ", \"best_size\": " << best_sol.size()
              << ", \"conflicts\": " << bad
              << ", \"total_kicks\": " << global_kicks.load()
              << ", \"swaps_23_hits\": " << global_swaps23.load()
              << ", \"elapsed_s\": " << elapsed << ",\n"
              << "    \"best_coords\": [";
    for (size_t i = 0; i < best_sol.size(); ++i) {
        if (i) std::cout << ",";
        const auto& c = G.verts[best_sol[i]].c;
        std::cout << "[" << (int)c[0] << "," << (int)c[1] << "," << (int)c[2] << "," << (int)c[3] << "," << (int)c[4] << "]";
    }
    std::cout << "]\n  }" << (comma ? "," : "") << "\n";
    std::cout.flush();
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "Usage: %s <frames_dir> <seed_k5_txt>\n", argv[0]);
        return 1;
    }
    std::string fdir = argv[1];
    std::string seed = argv[2];
    auto G6 = build_graph(fdir + "/U_lowe_K6.txt", fdir + "/U_lowe_K5.txt", seed);
    auto G7 = build_graph(fdir + "/U_lowe_K7.txt", fdir + "/U_lowe_K6.txt", seed);
    auto G8 = build_graph(fdir + "/U_lowe_K8.txt", fdir + "/U_lowe_K7.txt", seed);

    std::cout << "{\n  \"graphs\": [\n";
    run_graph("U_lowe_K6", G6, 30.0, true);
    run_graph("U_lowe_K7", G7, 30.0, true);
    run_graph("U_lowe_K8", G8, 30.0, false);
    std::cout << "  ]\n}\n";
    return 0;
}
