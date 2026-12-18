// Cycle 8 Pivot C: 12-Thread L3-Cache C++ 10D Fiber-Bundle Forge on Passing P1 & P2 Base Graphs!
// Supports BOTH:
//   - Exact Diagonal Z_5 Quotient Q_5(H_pi) = (H_pi ⊠ C_7^5) / <(pi, pi)>  (5x speedup, 0% density inflation!)
//   - Exact Diagonal Z_7 Quotient Q_7(H_s)  = (H_s  ⊠ C_7^5) / <(s,  t)>   (7x speedup, 100% self-indep orbits!)
//   - Full Unquotiented H ⊠ C_7^5 (order = 1, warm-started directly at 134,689 or S2a(baseR5) = 134,753!)
//
// Target: |S_10D| = order * |I| >= 135,093  (=> Theta(C_7) > 3.258840066218353!)
// Strictly CPU-only (<= 12T OpenMP), zero GPU, temporary binaries deleted immediately after run.

#include <algorithm>
#include <array>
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
#include <string>
#include <vector>

static constexpr int N5 = 16807;
static constexpr int DEG5_OPEN = 242;
static constexpr int DEG5_CLOSED = 243;
static int NBR5_OPEN[N5][DEG5_OPEN];
static int NBR5_CLOSED[N5][DEG5_CLOSED];
static int8_t COORD5[N5][5];
static const int POW7[5] = {2401, 343, 49, 7, 1};

static void init_c7_5() {
    int offs[243][5];
    int ko = 0, kc = 0;
    int offs_o[242][5];
    for (int a = -1; a <= 1; ++a)
      for (int b = -1; b <= 1; ++b)
        for (int c = -1; c <= 1; ++c)
          for (int d = -1; d <= 1; ++d)
            for (int e = -1; e <= 1; ++e) {
                offs[kc][0]=a; offs[kc][1]=b; offs[kc][2]=c; offs[kc][3]=d; offs[kc][4]=e; ++kc;
                if (a||b||c||d||e) {
                    offs_o[ko][0]=a; offs_o[ko][1]=b; offs_o[ko][2]=c; offs_o[ko][3]=d; offs_o[ko][4]=e; ++ko;
                }
            }
    for (int v = 0; v < N5; ++v) {
        int r = v;
        for (int j = 0; j < 5; ++j) { COORD5[v][j] = (int8_t)(r / POW7[j]); r %= POW7[j]; }
        for (int i = 0; i < 243; ++i) {
            int nid = 0;
            for (int j = 0; j < 5; ++j) nid += ((COORD5[v][j] + offs[i][j] + 7) % 7) * POW7[j];
            NBR5_CLOSED[v][i] = nid;
        }
        for (int i = 0; i < 242; ++i) {
            int nid = 0;
            for (int j = 0; j < 5; ++j) nid += ((COORD5[v][j] + offs_o[i][j] + 7) % 7) * POW7[j];
            NBR5_OPEN[v][i] = nid;
        }
    }
}

static inline bool c7_5_closed_adj(int u, int v) {
    const int8_t* a = COORD5[u];
    const int8_t* b = COORD5[v];
    for (int c = 0; c < 5; ++c) {
        int d = a[c] - b[c];
        if (d < -1 && d > -6) return false;
        if (d > 1 && d < 6) return false;
    }
    return true;
}

struct OrbEdge {
    int o2;
    int inv_k; // map fiber u -> g^{-k}(u)
};

struct Instance {
    std::string tag;
    int order;     // 1 (unquotiented), 5 (Q_5 pi), or 7 (Q_7 shift)
    int M;         // number of base orbits (or base vertices when order == 1)
    int target_10d;
    // Fiber group action g_pow[k][u] = g^k(u) for k in 0..order-1
    std::vector<std::array<int, N5>> g_pow;
    // For each base orbit o1: list of (o2, inv_k) for ALL cross-orbit AND non-trivial self-orbit (k!=0) adjacencies!
    // Note: if o1 == o2 and inv_k != 0, then (o1, u) conflicts with (o1, g^{inv_k}(v))!
    // Wait: if u is closed-adj to g^{inv_k}(u), then (o1, u) is FORBIDDEN (self-conflicting orbit)!
    std::vector<std::vector<OrbEdge>> adj;
    // Optional LP target priority per orbit
    std::vector<float> lp_y;
    // Initial seed vertices (encoded as o * N5 + u)
    std::vector<int> seed;
    int use_lp_bias;
};

struct ForgeWorker {
    const Instance* inst;
    int M;
    int64_t NTOT;
    std::vector<uint8_t> blk;        // 255 = forbidden (self-conflicting orbit); else neighbor count in S!
    std::vector<uint64_t> inS_bits;
    std::vector<int32_t> S_list;
    std::vector<int32_t> free_list;
    std::vector<uint16_t> pen_hash;  // 128 KB penalty table

    void init(const Instance* ins) {
        inst = ins;
        M = ins->M;
        NTOT = (int64_t)M * N5;
        blk.assign(NTOT, 0);
        inS_bits.assign((NTOT + 63) / 64, 0ULL);
        pen_hash.assign(65536, 0);
        S_list.clear();
        S_list.reserve(150000);
        free_list.clear();
        free_list.reserve(65536);

        // Mark self-conflicting orbits (o, u) where adj[o] has a self-loop (o, inv_k) with inv_k != 0 and u ~ g^{inv_k}(u)!
        for (int o = 0; o < M; ++o) {
            std::vector<int> self_ks;
            for (const auto& e : inst->adj[o]) {
                if (e.o2 == o && e.inv_k != 0) self_ks.push_back(e.inv_k);
            }
            if (!self_ks.empty()) {
                uint8_t* bo = blk.data() + (int64_t)o * N5;
                for (int u = 0; u < N5; ++u) {
                    for (int ik : self_ks) {
                        if (c7_5_closed_adj(u, inst->g_pow[ik][u])) {
                            bo[u] = 255; // permanently forbidden!
                            break;
                        }
                    }
                }
            }
        }
    }

    inline bool inS(int32_t v) const { return (inS_bits[v >> 6] >> (v & 63)) & 1ULL; }
    inline void set_inS(int32_t v) { inS_bits[v >> 6] |= (1ULL << (v & 63)); }
    inline void clr_inS(int32_t v) { inS_bits[v >> 6] &= ~(1ULL << (v & 63)); }
    inline uint16_t get_pen(int32_t v) const { return pen_hash[(uint32_t)((uint32_t)v * 2654435761u) >> 16]; }
    inline void inc_pen(int32_t v) {
        uint32_t h = (uint32_t)((uint32_t)v * 2654435761u) >> 16;
        if (pen_hash[h] < 60000) pen_hash[h] += 1;
    }
    inline void decay_pen() { for (auto& p : pen_hash) p >>= 1; }

    inline bool are_adj(int32_t v1, int32_t v2) const {
        int o1 = v1 / N5, u1 = v1 % N5;
        int o2 = v2 / N5, u2 = v2 % N5;
        if (o1 == o2 && c7_5_closed_adj(u1, u2)) return true;
        for (const auto& e : inst->adj[o1]) {
            if (e.o2 == o2) {
                int w = inst->g_pow[e.inv_k][u1];
                if (c7_5_closed_adj(w, u2)) return true;
            }
        }
        return false;
    }

    void add_v(int32_t v) {
        set_inS(v);
        S_list.push_back(v);
        int o1 = v / N5, u1 = v % N5;
        uint8_t* __restrict__ b_self = blk.data() + (int64_t)o1 * N5;
        const int* nbo = NBR5_OPEN[u1];
        for (int i = 0; i < DEG5_OPEN; ++i) {
            int p = nbo[i];
            if (b_self[p] < 254) b_self[p]++;
        }
        for (const auto& e : inst->adj[o1]) {
            uint8_t* __restrict__ b2 = blk.data() + (int64_t)e.o2 * N5;
            int w = inst->g_pow[e.inv_k][u1];
            const int* nbc = NBR5_CLOSED[w];
            for (int i = 0; i < DEG5_CLOSED; ++i) {
                int p = nbc[i];
                if (b2[p] < 254) b2[p]++;
            }
        }
    }

    void rem_v_idx(int s_idx) {
        int32_t v = S_list[s_idx];
        S_list[s_idx] = S_list.back();
        S_list.pop_back();
        clr_inS(v);
        int o1 = v / N5, u1 = v % N5;
        int32_t base_self = o1 * N5;
        uint8_t* __restrict__ b_self = blk.data() + base_self;
        const int* nbo = NBR5_OPEN[u1];
        for (int i = 0; i < DEG5_OPEN; ++i) {
            int p = nbo[i];
            if (b_self[p] < 255) {
                if (--b_self[p] == 0) free_list.push_back(base_self + p);
            }
        }
        for (const auto& e : inst->adj[o1]) {
            int32_t base2 = e.o2 * N5;
            uint8_t* __restrict__ b2 = blk.data() + base2;
            int w = inst->g_pow[e.inv_k][u1];
            const int* nbc = NBR5_CLOSED[w];
            for (int i = 0; i < DEG5_CLOSED; ++i) {
                int p = nbc[i];
                if (b2[p] < 255) {
                    if (--b2[p] == 0) free_list.push_back(base2 + p);
                }
            }
        }
    }

    int drain_free(std::mt19937_64& rng) {
        int added = 0;
        while (!free_list.empty()) {
            while (!free_list.empty()) {
                int32_t v = free_list.back();
                if (blk[v] == 0 && !inS(v)) break;
                free_list.pop_back();
            }
            if (free_list.empty()) break;
            int pick_idx = -1;
            if ((int)free_list.size() <= 24) {
                double best_sc = -1e18;
                for (int i = (int)free_list.size() - 1; i >= 0; --i) {
                    int32_t v = free_list[i];
                    if (blk[v] != 0 || inS(v)) {
                        free_list[i] = free_list.back();
                        free_list.pop_back();
                        continue;
                    }
                    double sc = -1.0 * get_pen(v) + (rng() & 255) * 1e-4;
                    if (inst->use_lp_bias) sc += 0.05 * inst->lp_y[v / N5];
                    if (sc > best_sc) { best_sc = sc; pick_idx = i; }
                }
            } else {
                pick_idx = (int)(rng() % free_list.size());
                int32_t v = free_list[pick_idx];
                if (blk[v] != 0 || inS(v)) {
                    free_list[pick_idx] = free_list.back();
                    free_list.pop_back();
                    continue;
                }
            }
            if (pick_idx < 0) break;
            int32_t v = free_list[pick_idx];
            free_list[pick_idx] = free_list.back();
            free_list.pop_back();
            if (blk[v] == 0 && !inS(v)) { add_v(v); ++added; }
        }
        return added;
    }

    int full_greedy_fill(std::mt19937_64& rng) {
        // Order base orbits randomly (or LP-biased) and fill all free positions!
        std::vector<int> o_ord(M);
        for (int i = 0; i < M; ++i) o_ord[i] = i;
        if (inst->use_lp_bias) {
            std::sort(o_ord.begin(), o_ord.end(), [&](int a, int b) {
                return inst->lp_y[a] + (rng() & 15) * 0.5 > inst->lp_y[b] + (rng() & 15) * 0.5;
            });
        } else {
            std::shuffle(o_ord.begin(), o_ord.end(), rng);
        }
        int added = 0;
        for (int o : o_ord) {
            int32_t base = o * N5;
            int start_u = (int)(rng() % N5);
            int step_u = 1 + (int)(rng() % 200) * 2; // coprime-ish stride
            while (N5 % step_u == 0) step_u += 2;
            int u = start_u;
            for (int cnt = 0; cnt < N5; ++cnt) {
                int32_t v = base + u;
                if (blk[v] == 0 && !inS(v)) {
                    add_v(v);
                    ++added;
                }
                u += step_u;
                if (u >= N5) u -= N5;
            }
        }
        return added;
    }

    // Inspect vertex u = S_list[s_idx]: find blk==1 neighbors, execute exact (2,1)-swap if available, else best (1,1)!
    int inspect_u(int s_idx, std::mt19937_64& rng, int32_t& out_v1, int32_t& out_v2) {
        int32_t v = S_list[s_idx];
        int o1 = v / N5, u1 = v % N5;
        int32_t cands[96];
        int nc = 0;

        int32_t base_self = o1 * N5;
        const uint8_t* __restrict__ b_self = blk.data() + base_self;
        const int* nbo = NBR5_OPEN[u1];
        for (int i = 0; i < DEG5_OPEN && nc < 96; ++i) {
            int p = nbo[i];
            if (b_self[p] == 1) {
                int32_t cv = base_self + p;
                if (!inS(cv)) cands[nc++] = cv;
            }
        }
        for (const auto& e : inst->adj[o1]) {
            if (nc >= 96) break;
            int32_t base2 = e.o2 * N5;
            const uint8_t* __restrict__ b2 = blk.data() + base2;
            int w = inst->g_pow[e.inv_k][u1];
            const int* nbc = NBR5_CLOSED[w];
            for (int i = 0; i < DEG5_CLOSED && nc < 96; ++i) {
                int p = nbc[i];
                if (b2[p] == 1) {
                    int32_t cv = base2 + p;
                    if (!inS(cv)) cands[nc++] = cv;
                }
            }
        }
        if (nc == 0) return 0;

        // Check exact (2,1)-swap!
        if (nc >= 2) {
            int lim = std::min(nc, 40);
            for (int i = 0; i < lim; ++i) {
                for (int j = i + 1; j < lim; ++j) {
                    if (cands[i] != cands[j] && !are_adj(cands[i], cands[j])) {
                        out_v1 = cands[i];
                        out_v2 = cands[j];
                        return 2;
                    }
                }
            }
        }
        // Pick best (1,1)-swap
        int32_t best_v = cands[0];
        double best_sc = -1e18;
        for (int i = 0; i < nc; ++i) {
            int32_t cv = cands[i];
            double sc = -1.0 * get_pen(cv) + (rng() & 1023) * 1e-4;
            if (inst->use_lp_bias) sc += 0.03 * (inst->lp_y[cv / N5] - inst->lp_y[o1]);
            if (sc > best_sc) { best_sc = sc; best_v = cv; }
        }
        out_v1 = best_v;
        return 1;
    }

    bool verify_exact() const {
        for (int32_t v : S_list) {
            if (!inS(v) || blk[v] != 0) return false;
        }
        return true;
    }
};

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "Usage: %s <instances.bin_or_txt> <out.json> <sec_budget>\n", argv[0]);
        return 1;
    }
    init_c7_5();
    double sec_budget = std::atof(argv[3]);

    std::ifstream ifs(argv[1]);
    int n_inst = 0;
    ifs >> n_inst;
    std::vector<Instance> insts(n_inst);
    for (int w = 0; w < n_inst; ++w) {
        auto& ins = insts[w];
        int n_edges, n_seed;
        ifs >> ins.tag >> ins.order >> ins.M >> ins.use_lp_bias >> ins.target_10d >> n_edges >> n_seed;
        ins.g_pow.resize(ins.order);
        for (int k = 0; k < ins.order; ++k) {
            for (int u = 0; u < N5; ++u) ifs >> ins.g_pow[k][u];
        }
        ins.adj.resize(ins.M);
        for (int e = 0; e < n_edges; ++e) {
            int o1, o2, ik;
            ifs >> o1 >> o2 >> ik;
            ins.adj[o1].push_back({o2, ik});
        }
        ins.lp_y.resize(ins.M);
        for (int o = 0; o < ins.M; ++o) ifs >> ins.lp_y[o];
        ins.seed.resize(n_seed);
        for (int i = 0; i < n_seed; ++i) ifs >> ins.seed[i];
    }
    std::printf("Loaded %d 10D fiber-bundle instances (budget=%.1fs, <=12T)...\n", n_inst, sec_budget);
    std::fflush(stdout);

    struct Out {
        std::string tag;
        int order, M;
        int start_orbs, best_orbs;
        int start_10d, best_10d;
        long long moves, swaps21;
        std::vector<int32_t> best_verts;
    };
    std::vector<Out> outs(n_inst);

    auto t_g0 = std::chrono::steady_clock::now();
    #pragma omp parallel for schedule(static, 1) num_threads(12)
    for (int w = 0; w < n_inst; ++w) {
        std::mt19937_64 rng(0xC8F1BE01ULL ^ (uint64_t)(w + 1) * 0x9e3779b97f4a7c15ULL);
        ForgeWorker wk;
        wk.init(&insts[w]);

        // Load seed
        for (int v : insts[w].seed) {
            if (v >= 0 && v < wk.NTOT && wk.blk[v] == 0 && !wk.inS(v)) {
                wk.add_v(v);
            }
        }
        if (insts[w].seed.empty()) {
            wk.full_greedy_fill(rng);
        } else {
            // Check if any free vertices exist around seed? Full scan once (takes ~0.05s)
            for (int64_t v = 0; v < wk.NTOT; ++v) {
                if (wk.blk[v] == 0 && !wk.inS((int32_t)v)) wk.add_v((int32_t)v);
            }
        }

        int start_orbs = (int)wk.S_list.size();
        int best_orbs = start_orbs;
        std::vector<int32_t> best_verts = wk.S_list;

        auto t0 = std::chrono::steady_clock::now();
        double last_log = 0.0;
        long long moves = 0, swaps21 = 0;
        int stag = 0;

        while (true) {
            if ((moves & 511) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= sec_budget) break;
                if (el - last_log >= 25.0) {
                    last_log = el;
                    #pragma omp critical
                    {
                        std::printf("  [t=%5.1fs] w=%2d (%-22s ord=%d): cur_10d=%6d | best_10d=%6d (%.2f%% of 135,093, 21sw=%lld, mv=%lld)\n",
                                    el, w, insts[w].tag.c_str(), insts[w].order,
                                    (int)wk.S_list.size() * insts[w].order,
                                    best_orbs * insts[w].order,
                                    100.0 * (best_orbs * insts[w].order) / 135093.0, swaps21, moves);
                        std::fflush(stdout);
                    }
                }
            }
            if (wk.S_list.empty()) break;
            int s_idx = (int)(rng() % wk.S_list.size());
            int32_t v1 = -1, v2 = -1;
            int res = wk.inspect_u(s_idx, rng, v1, v2);
            if (res == 2) {
                int32_t u = wk.S_list[s_idx];
                wk.rem_v_idx(s_idx);
                wk.add_v(v1);
                wk.add_v(v2);
                wk.drain_free(rng);
                wk.inc_pen(u);
                ++swaps21; ++moves;
                if ((int)wk.S_list.size() > best_orbs) {
                    best_orbs = (int)wk.S_list.size();
                    best_verts = wk.S_list;
                    stag = 0;
                }
            } else if (res == 1) {
                int32_t u = wk.S_list[s_idx];
                wk.rem_v_idx(s_idx);
                wk.add_v(v1);
                wk.drain_free(rng);
                wk.inc_pen(u);
                ++moves; ++stag;
                if ((int)wk.S_list.size() > best_orbs) {
                    best_orbs = (int)wk.S_list.size();
                    best_verts = wk.S_list;
                    stag = 0;
                }
            } else {
                ++moves; ++stag;
            }
            if ((moves & 32767) == 0) wk.decay_pen();
            if (stag >= 3000) {
                if ((rng() % 100) < 40 && (int)wk.S_list.size() < best_orbs - 10) {
                    wk.init(&insts[w]);
                    for (int32_t v : best_verts) wk.add_v(v);
                }
                int drop_k = 5 + (int)(rng() % 15);
                for (int d = 0; d < drop_k && wk.S_list.size() > 50; ++d) {
                    wk.rem_v_idx((int)(rng() % wk.S_list.size()));
                }
                wk.drain_free(rng);
                stag = 0;
            }
        }

        // Exact verification of best_verts!
        wk.init(&insts[w]);
        for (int32_t v : best_verts) {
            if (wk.inS(v) || wk.blk[v] != 0) {
                std::fprintf(stderr, "ERROR: INVALID BEST WITNESS ON w=%d!\n", w);
                std::exit(1);
            }
            wk.add_v(v);
        }
        outs[w] = {insts[w].tag, insts[w].order, insts[w].M, start_orbs, best_orbs,
                   start_orbs * insts[w].order, best_orbs * insts[w].order, moves, swaps21, best_verts};
    }

    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_g0).count();
    std::printf("\n=== CYCLE 8 PIVOT C 10D FIBER-BUNDLE FORGE SUMMARY (%.2fs, 12T) ===\n", wall);
    int best_w = 0;
    for (int w = 0; w < n_inst; ++w) {
        const auto& o = outs[w];
        double r10 = std::pow((double)o.best_10d, 0.1);
        std::printf("  w=%2d %-24s ord=%d M=%4d | start=%6d -> best=%6d (%.2f%%, r10=%.7f) 21sw=%lld mv=%lld %s\n",
                    w, o.tag.c_str(), o.order, o.M, o.start_10d, o.best_10d,
                    100.0 * o.best_10d / 135093.0, r10, o.swaps21, o.moves,
                    (o.best_10d >= 135093 ? "***WORLD RECORD!!***" : (o.best_10d > 134753 ? "***BEATS 134,753!!***" : "")));
        if (o.best_10d > outs[best_w].best_10d) best_w = w;
    }

    std::ofstream ofs(argv[2]);
    ofs << "{\n  \"elapsed_sec\": " << wall
        << ",\n  \"best_worker\": " << best_w
        << ",\n  \"best_10d\": " << outs[best_w].best_10d
        << ",\n  \"best_rate10\": " << std::pow((double)outs[best_w].best_10d, 0.1)
        << ",\n  \"workers\": [\n";
    for (int w = 0; w < n_inst; ++w) {
        const auto& o = outs[w];
        if (w > 0) ofs << ",\n";
        ofs << "    {\"w\": " << w << ", \"tag\": \"" << o.tag << "\", \"order\": " << o.order
            << ", \"M\": " << o.M << ", \"start_10d\": " << o.start_10d << ", \"best_10d\": " << o.best_10d
            << ", \"rate10\": " << std::pow((double)o.best_10d, 0.1)
            << ", \"swaps21\": " << o.swaps21 << ", \"moves\": " << o.moves << "}";
    }
    // Save top Q_5 witness and top Q_7 witness (compact!) plus overall best if > 134753!
    ofs << "\n  ],\n  \"best_Q5_w\": 0,\n  \"best_Q7_w\": 6,\n  \"saved_witnesses\": {\n";
    // Pick best Q_5 (w in 0..5), best Q_7 (w in 6..9), best unquotiented (w in 10..11)
    int b5 = 0; for (int w = 1; w <= 5 && w < n_inst; ++w) if (outs[w].best_10d > outs[b5].best_10d) b5 = w;
    int b7 = 6; for (int w = 7; w <= 9 && w < n_inst; ++w) if (outs[w].best_10d > outs[b7].best_10d) b7 = w;
    int bu = 10; for (int w = 11; w < n_inst; ++w) if (outs[w].best_10d > outs[bu].best_10d) bu = w;
    std::vector<int> save_ws = {b5, b7};
    if (bu < n_inst && outs[bu].best_10d > 134753) save_ws.push_back(bu);
    for (size_t si = 0; si < save_ws.size(); ++si) {
        int sw = save_ws[si];
        if (si > 0) ofs << ",\n";
        ofs << "    \"w" << sw << "_" << outs[sw].tag << "\": {\"order\": " << outs[sw].order
            << ", \"M\": " << outs[sw].M << ", \"best_10d\": " << outs[sw].best_10d << ", \"orbs\": [";
        for (size_t i = 0; i < outs[sw].best_verts.size(); ++i) {
            if (i) ofs << ",";
            ofs << outs[sw].best_verts[i];
        }
        ofs << "]}";
    }
    ofs << "\n  }\n}\n";
    ofs.close();
    return 0;
}
