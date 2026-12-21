// Exact W_367 x (S_10 / T_10) fiber-surgery solver for C_7^{boxtimes 7}.
// Exploits the exact decomposition discovered in witness_wa_c2_d7_from3686.txt:
//   S_8' = {(0,4),(1,1),(1,6),(2,3),(3,5),(5,4),(6,6)}  (7 cells)
//   S_42 = {(4,2)}                                       (1 cell)
//   S_2  = {(4,0),(6,1)}                                 (2 cells)
//   S_3  = {(3,0),(6,2)}                                 (2 cells)
//   A    = {(0,5),(1,3),(3,4),(5,5)}                     (4 cells)
//   B    = {(2,1),(2,6),(6,3)}                           (3 cells)
//   C    = {(0,0),(5,0)}                                 (2 cells)
//
// Given W0 (|W0|=367) with swap pairs (u_i, u_i') where cov_{W0}(u_i') == 1
// and unique cover u_i in W0, partitioned into (P5, P4) and (P6, P7) such that:
//   - P4 is independent, non-adj to (W0 \ P5) (incl. P6)
//   - P7 is independent, non-adj to (W0 \ P6) (incl. P5)
// And ANY W1 (|W1|=367) partitioned into P1' (non-adj to P5 U P7) and
// P3' (non-adj to P4 U P6):
//   M = 8*|W0| + 2*|W1| + (3*|P4| - |P5|) + 2*|P7|
//     = 3670 + 2*(|P5| + |P6|)  (when |P4|=|P5|, |P7|=|P6|)
//
// So |P5|+|P6| >= 9 with |W1|=367 gives M >= 3,688!
// Even |W1|=366 with |P5|+|P6| >= 10 gives M >= 3,688!
// Even MORE: check if |P5|+|P6| >= 9 allows |W1|=366 -> M = 3686, or |W1|=367 -> M = 3688!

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
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr int D5 = 5;
static constexpr int Q = 7;
static constexpr int N5 = 16807; // 7^5
static constexpr int DEG5 = 243; // 3^5
static constexpr int POW5[D5] = {1, 7, 49, 343, 2401};

static uint8_t C5[N5][D5];
static int32_t NB5[N5][DEG5]; // 16807 * 243 * 4 = 16 MB — tiny and blazing fast!

static void init_c5() {
    for (int v = 0; v < N5; ++v) {
        int t = v;
        for (int j = 0; j < D5; ++j) {
            C5[v][j] = uint8_t(t % Q);
            t /= Q;
        }
    }
    for (int v = 0; v < N5; ++v) {
        int cnt = 0;
        int d[D5][3];
        for (int j = 0; j < D5; ++j) {
            int x = C5[v][j];
            d[j][0] = ((x + 6) % 7) * POW5[j];
            d[j][1] = x * POW5[j];
            d[j][2] = ((x + 1) % 7) * POW5[j];
        }
        for (int a4 = 0; a4 < 3; ++a4)
        for (int a3 = 0; a3 < 3; ++a3)
        for (int a2 = 0; a2 < 3; ++a2)
        for (int a1 = 0; a1 < 3; ++a1)
        for (int a0 = 0; a0 < 3; ++a0) {
            NB5[v][cnt++] = d[0][a0] + d[1][a1] + d[2][a2] + d[3][a3] + d[4][a4];
        }
    }
}

static inline int enc5(const std::array<int, 5>& a) {
    int v = 0;
    for (int j = 0; j < 5; ++j) v += a[j] * POW5[j];
    return v;
}

static inline bool adj5_eq(int u, int v) {
    for (int j = 0; j < 5; ++j) {
        int d = int(C5[u][j]) - int(C5[v][j]);
        if (d < 0) d = -d;
        if (d > 1 && d < 6) return false;
    }
    return true;
}

// Fast 5D state
struct State5 {
    uint8_t hit[N5];
    uint16_t xor_id[N5];
    uint8_t in_I[N5];
    int32_t pos[N5];
    std::vector<int> I;

    void clear() {
        std::fill(hit, hit + N5, 0);
        std::fill(xor_id, xor_id + N5, 0);
        std::fill(in_I, in_I + N5, 0);
        std::fill(pos, pos + N5, -1);
        I.clear();
    }
    void load(const std::vector<int>& pts) {
        clear();
        for (int v : pts) add(v);
    }
    void add(int v) {
        uint16_t id = uint16_t(I.size());
        pos[v] = id;
        in_I[v] = 1;
        I.push_back(v);
        const int32_t* nb = NB5[v];
        for (int i = 0; i < DEG5; ++i) {
            int w = nb[i];
            hit[w]++;
            xor_id[w] ^= id;
        }
    }
    void rem_at(int id) {
        int last = int(I.size()) - 1;
        int v = I[id];
        in_I[v] = 0;
        pos[v] = -1;
        const int32_t* nb = NB5[v];
        for (int i = 0; i < DEG5; ++i) {
            int w = nb[i];
            hit[w]--;
            xor_id[w] ^= uint16_t(id);
        }
        if (id != last) {
            int lv = I[last];
            I[id] = lv;
            pos[lv] = id;
            uint16_t dx = uint16_t(id ^ last);
            const int32_t* nbl = NB5[lv];
            for (int i = 0; i < DEG5; ++i) xor_id[nbl[i]] ^= dx;
        }
        I.pop_back();
    }
    void add_fast(int v) {
        pos[v] = int32_t(I.size());
        in_I[v] = 1;
        I.push_back(v);
        const int32_t* nb = NB5[v];
        for (int i = 0; i < DEG5; ++i) hit[nb[i]]++;
    }
    void rem_fast_at(int id) {
        int last = int(I.size()) - 1;
        int v = I[id];
        in_I[v] = 0;
        pos[v] = -1;
        const int32_t* nb = NB5[v];
        for (int i = 0; i < DEG5; ++i) hit[nb[i]]--;
        if (id != last) {
            int lv = I[last];
            I[id] = lv;
            pos[lv] = id;
        }
        I.pop_back();
    }
    std::vector<std::pair<int,int>> get_swap_pairs() const {
        // Returns (u in I, u' not in I) where hit[u']==1 and unique cover is u
        std::vector<std::pair<int,int>> out;
        for (int v = 0; v < N5; ++v) {
            if (hit[v] == 1 && !in_I[v]) {
                int u = I[xor_id[v]];
                out.push_back({u, v});
            }
        }
        return out;
    }
    int distinct_swappable() const {
        std::vector<uint8_t> seen(I.size(), 0);
        int cnt = 0;
        for (int v = 0; v < N5; ++v) {
            if (hit[v] == 1 && !in_I[v]) {
                int id = xor_id[v];
                if (!seen[id]) { seen[id] = 1; ++cnt; }
            }
        }
        return cnt;
    }
    int verify_ind() const {
        for (int u : I) if (hit[u] != 1) return 1;
        return 0;
    }
};

// Full 7D verification and writer
static bool verify_and_save_7d(const std::string& path,
                               const std::vector<std::array<int, 7>>& pts) {
    // Check uniqueness + all pairs lee_7 <= 1
    std::vector<uint8_t> seen(823543, 0);
    auto enc7 = [](const std::array<int, 7>& a) {
        int v = 0, p = 1;
        for (int j = 0; j < 7; ++j) { v += a[j] * p; p *= 7; }
        return v;
    };
    for (const auto& a : pts) {
        int id = enc7(a);
        if (seen[id]) {
            std::cerr << "[ERR] Duplicate 7D vertex!\n";
            return false;
        }
        seen[id] = 1;
    }
    for (size_t i = 0; i < pts.size(); ++i) {
        for (size_t j = i + 1; j < pts.size(); ++j) {
            bool adj = true;
            for (int k = 0; k < 7; ++k) {
                int d = std::abs(pts[i][k] - pts[j][k]);
                if (d > 1 && d < 6) { adj = false; break; }
            }
            if (adj) {
                std::cerr << "[ERR] Conflict in 7D at pair " << i << "," << j << "\n";
                return false;
            }
        }
    }
    std::ofstream out(path);
    for (const auto& a : pts) {
        for (int k = 0; k < 7; ++k) {
            if (k) out << ' ';
            out << a[k];
        }
        out << '\n';
    }
    return true;
}

static std::vector<std::array<int, 7>> assemble_7d(
    const std::vector<int>& W0,
    const std::vector<int>& P5, const std::vector<int>& P4,
    const std::vector<int>& P6, const std::vector<int>& P7,
    const std::vector<int>& P1, const std::vector<int>& P3)
{
    static const std::vector<std::pair<int,int>> S8m = {{0,4},{1,1},{1,6},{2,3},{3,5},{5,4},{6,6}};
    static const std::pair<int,int> S42 = {4,2};
    static const std::vector<std::pair<int,int>> S2 = {{4,0},{6,1}};
    static const std::vector<std::pair<int,int>> S3 = {{3,0},{6,2}};
    static const std::vector<std::pair<int,int>> A  = {{0,5},{1,3},{3,4},{5,5}};
    static const std::vector<std::pair<int,int>> B  = {{2,1},{2,6},{6,3}};
    static const std::vector<std::pair<int,int>> C  = {{0,0},{5,0}};

    std::vector<uint8_t> in56(N5, 0);
    for (int u : P5) in56[u] = 1;
    for (int u : P6) in56[u] = 1;

    std::vector<std::array<int, 7>> pts;
    auto push = [&](int u, const std::pair<int,int>& xy) {
        std::array<int, 7> p;
        for (int j = 0; j < 5; ++j) p[j] = C5[u][j];
        p[5] = xy.first;
        p[6] = xy.second;
        pts.push_back(p);
    };

    for (int u : W0) {
        if (!in56[u]) {
            for (auto& xy : S8m) push(u, xy);
            push(u, S42);
        }
    }
    for (int u : P5) {
        for (auto& xy : A) push(u, xy);
        for (auto& xy : C) push(u, xy);
        push(u, S42);
    }
    for (int u : P4) {
        for (auto& xy : B) push(u, xy);
    }
    for (int u : P6) {
        for (auto& xy : A) push(u, xy);
        for (auto& xy : B) push(u, xy);
        push(u, S42);
    }
    for (int u : P7) {
        for (auto& xy : C) push(u, xy);
    }
    for (int u : P1) {
        for (auto& xy : S2) push(u, xy);
    }
    for (int u : P3) {
        for (auto& xy : S3) push(u, xy);
    }
    return pts;
}

// Given (P5, P4, P6, P7), search for a valid W1 of size >= target_W1 in
// Z_7^5 \ (N[P5 U P7] ∩ N[P4 U P6]) using fast soft-conflict SA/tabu in C_7^5!
// Returns (best_W1_size, P1, P3).
static bool solve_W1(const std::vector<int>& P5, const std::vector<int>& P4,
                     const std::vector<int>& P6, const std::vector<int>& P7,
                     int target_W1, int max_restarts, int steps_per_restart,
                     std::mt19937_64& rng,
                     std::vector<int>& out_P1, std::vector<int>& out_P3) {
    uint8_t ban1[N5] = {}; // cannot be in P1 (S_2)
    uint8_t ban3[N5] = {}; // cannot be in P3 (S_3)
    for (int u : P5) for (int i = 0; i < DEG5; ++i) ban1[NB5[u][i]] = 1;
    for (int u : P7) for (int i = 0; i < DEG5; ++i) ban1[NB5[u][i]] = 1;
    for (int u : P4) for (int i = 0; i < DEG5; ++i) ban3[NB5[u][i]] = 1;
    for (int u : P6) for (int i = 0; i < DEG5; ++i) ban3[NB5[u][i]] = 1;

    std::vector<int> allowed;
    allowed.reserve(N5);
    uint8_t is_allowed[N5] = {};
    for (int v = 0; v < N5; ++v) {
        if (!(ban1[v] && ban3[v])) {
            allowed.push_back(v);
            is_allowed[v] = 1;
        }
    }
    if (int(allowed.size()) < target_W1) return false;

    State5 st;
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    for (int r = 0; r < max_restarts; ++r) {
        st.clear();
        std::vector<int> perm = allowed;
        std::shuffle(perm.begin(), perm.end(), rng);
        for (int v : perm) if (st.hit[v] == 0) st.add_fast(v);
        // Top up to target_W1 with min-hit allowed vertices
        while (int(st.I.size()) < target_W1) {
            int bh = 999;
            std::vector<int> cs;
            for (int v : allowed) {
                if (!st.in_I[v]) {
                    int h = st.hit[v];
                    if (h < bh) { bh = h; cs.clear(); cs.push_back(v); }
                    else if (h == bh) cs.push_back(v);
                }
            }
            if (cs.empty()) break;
            st.add_fast(cs[rng() % cs.size()]);
        }
        if (int(st.I.size()) < target_W1) continue;

        int C = 0;
        std::vector<int> conf;
        for (int u : st.I) if (st.hit[u] > 1) { C += st.hit[u] - 1; conf.push_back(u); }
        C /= 2;
        if (C == 0) {
            out_P1.clear(); out_P3.clear();
            for (int u : st.I) {
                if (!ban1[u]) out_P1.push_back(u);
                else out_P3.push_back(u);
            }
            return true;
        }

        // Fast conflict-minimization SA with pool of allowed hit<=1 vertices!
        std::vector<int> pool;
        pool.reserve(4096);
        auto ref_pool = [&]() {
            pool.clear();
            for (int v : allowed) if (!st.in_I[v] && st.hit[v] <= 1) pool.push_back(v);
            if (pool.size() < 400) {
                for (int v : allowed) if (!st.in_I[v] && st.hit[v] == 2) pool.push_back(v);
            }
            conf.clear();
            C = 0;
            for (int u : st.I) if (st.hit[u] > 1) { C += st.hit[u] - 1; conf.push_back(u); }
            C /= 2;
        };
        ref_pool();

        for (int step = 0; step < steps_per_restart; ++step) {
            if (C == 0) break;
            if (conf.empty()) ref_pool();
            if (C == 0) break;
            int u = conf[rng() % conf.size()];
            if (st.pos[u] < 0 || st.hit[u] <= 1) { ref_pool(); continue; }
            int gain = st.hit[u] - 1;
            st.rem_fast_at(st.pos[u]);

            double T = 1.0 * std::pow(0.08, double(step) / double(steps_per_restart));
            int bv = -1, bh = 999;
            int psz = int(pool.size());
            int ns = std::min(psz, 48);
            for (int s = 0; s < ns; ++s) {
                int idx = int(rng() % psz);
                int v = pool[idx];
                if (st.in_I[v] || st.hit[v] > 2) {
                    pool[idx] = pool.back(); pool.pop_back(); --psz;
                    if (psz == 0) break;
                    continue;
                }
                int h = st.hit[v];
                if (h < bh) { bh = h; bv = v; if (bh == 0) break; }
            }
            if (bv < 0) {
                // fallback sample allowed
                for (int s = 0; s < 100; ++s) {
                    int v = allowed[rng() % allowed.size()];
                    if (!st.in_I[v] && st.hit[v] < bh) { bh = st.hit[v]; bv = v; if (bh == 0) break; }
                }
            }
            int dC = bh - gain;
            if (bv >= 0 && (dC <= 0 || u01(rng) < std::exp(-double(dC) / T))) {
                st.add_fast(bv);
                C += dC;
                if (st.hit[bv] > 1) conf.push_back(bv);
                if (!st.in_I[u] && st.hit[u] <= 2) pool.push_back(u);
                if (C == 0) {
                    out_P1.clear(); out_P3.clear();
                    for (int x : st.I) {
                        if (!ban1[x]) out_P1.push_back(x);
                        else out_P3.push_back(x);
                    }
                    return true;
                }
            } else {
                st.add_fast(u);
            }
            if ((step & 255) == 0 || psz < 50) ref_pool();
        }
    }
    return false;
}

static std::mutex g_mtx;
static std::atomic<int> g_best_M{3686};
static std::atomic<bool> g_found_better{false};
static std::string g_out_dir;

// Test a given W0 (367 vertices) by checking its swap pairs!
static void test_W0(const std::vector<int>& W0, int tid, std::mt19937_64& rng,
                    int target_min_k, int w1_restarts, int w1_steps) {
    State5 st;
    st.load(W0);
    if (st.verify_ind() != 0) return;
    auto pairs = st.get_swap_pairs();
    // Deduplicate by u (keep 1 swap partner per u, or try random partner if multiple!)
    std::vector<std::vector<int>> partners(W0.size());
    for (auto& pr : pairs) partners[st.pos[pr.first]].push_back(pr.second);
    std::vector<int> sw_ids;
    for (size_t i = 0; i < W0.size(); ++i) if (!partners[i].empty()) sw_ids.push_back(int(i));
    int k = int(sw_ids.size());
    if (k < target_min_k) return;

    // Try several random assignments of pairs to side 0 (P5,P4) or side 1 (P6,P7)!
    // Filter so P4 is independent & non-adj to P6, and P7 is independent & non-adj to P5!
    // Actually: pick a maximal compatible set first!
    int ntries = (k >= 10) ? 16 : 8;
    for (int tr = 0; tr < ntries; ++tr) {
        std::vector<int> P5, P4, P6, P7;
        // Random subset of size k >= target_min_k (try all k first, then random split!)
        std::vector<std::pair<int,int>> chosen;
        for (int id : sw_ids) {
            int u = W0[id];
            int up = partners[id][rng() % partners[id].size()];
            chosen.push_back({u, up});
        }
        std::shuffle(chosen.begin(), chosen.end(), rng);

        // Assign sides: first try 100% side 0 (smallest forbidden set!), then random splits!
        for (size_t i = 0; i < chosen.size(); ++i) {
            int u = chosen[i].first, up = chosen[i].second;
            int side;
            if (tr == 0) side = 0;
            else if (tr == 1) side = 1;
            else if (tr == 2) side = (i < chosen.size() / 2) ? 0 : 1;
            else side = int(rng() % 2);

            auto fits = [&](int s) {
                if (s == 0) {
                    // up in P4 must be non-adj to all P4 and all P6, and u in P5 non-adj to all P7
                    for (int x : P4) if (adj5_eq(up, x)) return false;
                    for (int x : P6) if (adj5_eq(up, x)) return false;
                    for (int x : P7) if (adj5_eq(u, x)) return false;
                    return true;
                } else {
                    for (int x : P7) if (adj5_eq(up, x)) return false;
                    for (int x : P5) if (adj5_eq(up, x)) return false;
                    for (int x : P4) if (adj5_eq(u, x)) return false;
                    return true;
                }
            };
            if (fits(side)) {
                if (side == 0) { P5.push_back(u); P4.push_back(up); }
                else { P6.push_back(u); P7.push_back(up); }
            } else if (fits(1 - side)) {
                if (1 - side == 0) { P5.push_back(u); P4.push_back(up); }
                else { P6.push_back(u); P7.push_back(up); }
            }
        }
        int keff = int(P5.size() + P6.size());
        if (keff < target_min_k) continue;

        int target_W1 = 367;
        int M_cand = 3670 + 2 * keff;
        if (M_cand <= g_best_M.load()) continue;

        std::vector<int> P1, P3;
        if (solve_W1(P5, P4, P6, P7, target_W1, w1_restarts, w1_steps, rng, P1, P3)) {
            auto pts = assemble_7d(W0, P5, P4, P6, P7, P1, P3);
            int M_real = int(pts.size());
            std::string fname = g_out_dir + "/witness_fiber_d7_M" + std::to_string(M_real) + ".txt";
            if (verify_and_save_7d(fname, pts)) {
                std::lock_guard<std::mutex> lk(g_mtx);
                if (M_real > g_best_M.load()) {
                    g_best_M.store(M_real);
                    g_found_better.store(true);
                }
                std::cout << "!!! [t" << tid << "] VERIFIED NEW RECORD M=" << M_real
                          << " (k=" << keff << ": P5=" << P5.size() << ", P6=" << P6.size()
                          << ", W1=" << (P1.size() + P3.size())
                          << ", rate=" << std::setprecision(12) << std::pow(double(M_real), 1.0/7.0)
                          << ") saved to " << fname << std::endl;
            }
        }
    }
}

// Worker: walk/generate diverse W_367 sets in C_7^5 using plateau swaps & soft-SA,
// biased toward HIGH |F1(W0)| (number of distinct 1-hit swappable vertices)!
static void run_W0_hunter(int tid, const std::vector<int>& seed_W0, const std::vector<int>& seed_W1,
                          double seconds) {
    std::mt19937_64 rng(0xABCDEF0123456789ULL ^ (uint64_t(tid + 1) * 0x9E3779B97F4A7C15ULL)
                        ^ uint64_t(std::chrono::steady_clock::now().time_since_epoch().count()));
    auto deadline = std::chrono::steady_clock::now() + std::chrono::duration<double>(seconds);

    // First test the known seed_W1 (k=9!) and seed_W0 (k=8) if tid == 0!
    if (tid == 0) {
        std::cout << "[t0] Testing seed_W1 directly (expect k=9 -> M=3688 if W1' exists)..." << std::endl;
        test_W0(seed_W1, tid, rng, 9, 400, 12000);
        std::cout << "[t0] Finished direct test of seed_W1." << std::endl;
    }

    State5 st;
    int max_k_seen = 0;
    uint64_t w367_found = 0;
    uint64_t tested_ge9 = 0;

    while (std::chrono::steady_clock::now() < deadline) {
        // Start from seed_W0, seed_W1, or a fresh random-restart W_367!
        int pick = int(rng() % 3);
        if (pick == 0) st.load(seed_W0);
        else if (pick == 1) st.load(seed_W1);
        else st.load(seed_W0);

        // Kick out 5..40 vertices and greedily / SA-refill to 367 to get diverse W_367!
        int kicks = (pick == 2) ? (40 + int(rng() % 80)) : (10 + int(rng() % 35));
        for (int i = 0; i < kicks && !st.I.empty(); ++i) st.rem_fast_at(int(rng() % st.I.size()));
        std::vector<int> frees;
        for (int v = 0; v < N5; ++v) if (st.hit[v] == 0) frees.push_back(v);
        std::shuffle(frees.begin(), frees.end(), rng);
        for (int v : frees) if (st.hit[v] == 0) st.add_fast(v);

        // Top up to 367 via quick soft-conflict SA if < 367
        if (int(st.I.size()) < 367) {
            while (int(st.I.size()) < 367) {
                int bh = 999, bv = -1;
                for (int s = 0; s < 300; ++s) {
                    int v = int(rng() % N5);
                    if (!st.in_I[v] && st.hit[v] < bh) { bh = st.hit[v]; bv = v; if (bh == 0) break; }
                }
                if (bv < 0) break;
                st.add_fast(bv);
            }
            int C = 0;
            for (int u : st.I) if (st.hit[u] > 1) C += st.hit[u] - 1;
            C /= 2;
            std::vector<int> conf;
            for (int step = 0; step < 15000 && C > 0; ++step) {
                if (conf.empty()) {
                    C = 0;
                    for (int u : st.I) if (st.hit[u] > 1) { C += st.hit[u] - 1; conf.push_back(u); }
                    C /= 2;
                    if (C == 0) break;
                }
                int u = conf[rng() % conf.size()];
                if (st.pos[u] < 0 || st.hit[u] <= 1) { conf.clear(); continue; }
                int gain = st.hit[u] - 1;
                st.rem_fast_at(st.pos[u]);
                int bh = 999, bv = -1;
                for (int s = 0; s < 120; ++s) {
                    int v = int(rng() % N5);
                    if (!st.in_I[v] && st.hit[v] < bh) { bh = st.hit[v]; bv = v; if (bh == 0) break; }
                }
                if (bv >= 0 && bh <= gain + ((rng() % 10 == 0) ? 1 : 0)) {
                    st.add_fast(bv);
                    C += bh - gain;
                    if (st.hit[bv] > 1) conf.push_back(bv);
                } else st.add_fast(u);
            }
            if (C != 0) continue;
        }

        // Now st.I is a valid 367-vertex independent set in C_7^5!
        auto tmp = st.I;
        st.load(tmp);
        if (st.verify_ind() != 0 || st.I.size() != 367) continue;
        w367_found++;

        // Hill-climb on distinct_swappable() using 1-out/1-in plateau swaps!
        int cur_k = st.distinct_swappable();
        if (cur_k > max_k_seen) max_k_seen = cur_k;

        for (int s = 0; s < 60; ++s) {
            auto pairs = st.get_swap_pairs();
            if (pairs.empty()) break;
            auto pr = pairs[rng() % pairs.size()];
            int u = pr.first, v = pr.second;
            int id = st.pos[u];
            st.rem_at(id);
            st.add(v);
            int nk = st.distinct_swappable();
            if (nk >= cur_k || (rng() % 4 == 0 && nk >= cur_k - 1)) {
                cur_k = nk;
                if (cur_k > max_k_seen) {
                    max_k_seen = cur_k;
                    std::lock_guard<std::mutex> lk(g_mtx);
                    std::cout << "[t" << tid << "] New max swappable k=" << max_k_seen
                              << " (potential M=" << (3670 + 2 * max_k_seen) << ")" << std::endl;
                }
                if (cur_k >= 9) {
                    tested_ge9++;
                    test_W0(st.I, tid, rng, 9, (cur_k >= 11 ? 300 : 120), 10000);
                }
            } else {
                // Revert
                st.rem_at(st.pos[v]);
                st.add(u);
            }
            if (std::chrono::steady_clock::now() >= deadline) break;
        }
    }

    std::lock_guard<std::mutex> lk(g_mtx);
    std::cout << "[t" << tid << "] w367_found=" << w367_found
              << " max_k=" << max_k_seen << " tested_ge9=" << tested_ge9 << std::endl;
}

static void extract_W0_W1(const std::string& path, std::vector<int>& W0, std::vector<int>& W1) {
    std::ifstream in(path);
    std::vector<int> cnt5(N5, 0);
    std::vector<std::array<int, 7>> pts;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream iss(line);
        std::array<int, 7> a{};
        if (!(iss >> a[0] >> a[1] >> a[2] >> a[3] >> a[4] >> a[5] >> a[6])) continue;
        pts.push_back(a);
    }
    // W0 = all 5-tuples appearing at (4,2); W1 = all 5-tuples appearing at (4,0) or (3,0)!
    std::vector<uint8_t> in0(N5, 0), in1(N5, 0);
    for (auto& a : pts) {
        int u = enc5({a[0], a[1], a[2], a[3], a[4]});
        if (a[5] == 4 && a[6] == 2) in0[u] = 1;
        if ((a[5] == 4 && a[6] == 0) || (a[5] == 3 && a[6] == 0)) in1[u] = 1;
    }
    W0.clear(); W1.clear();
    for (int u = 0; u < N5; ++u) {
        if (in0[u]) W0.push_back(u);
        if (in1[u]) W1.push_back(u);
    }
}

int main(int argc, char** argv) {
    init_c5();
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <d7_3686.txt> <out_dir> [seconds=60]\n";
        return 1;
    }
    g_out_dir = argv[2];
    double seconds = (argc >= 4) ? std::stod(argv[3]) : 60.0;
    std::vector<int> W0, W1;
    extract_W0_W1(argv[1], W0, W1);
    std::cout << "Extracted |W0|=" << W0.size() << " |W1|=" << W1.size() << std::endl;

    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) ths.emplace_back(run_W0_hunter, t, W0, W1, seconds);
    for (auto& th : ths) th.join();

    std::cout << "DONE. Best M=" << g_best_M.load() << " found_better=" << g_found_better.load() << std::endl;
    return 0;
}
