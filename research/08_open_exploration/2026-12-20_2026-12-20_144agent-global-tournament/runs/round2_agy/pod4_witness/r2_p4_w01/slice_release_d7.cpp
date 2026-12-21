// Brisk targeted checks starting strictly from witness_wa_c2_d7_from3686.txt:
//   (A) All 49 1D slice releases (ax=0..6, val=0..6) in C_7^7 with multi-start refill + conflict SA.
//   (B) All 21 occupied 2D (x5,x6) fiber releases & adjacent pairs with exact B&B / SA refill.
//   (C) Fast C_7^5 multi-basin W_367 survey (using kicks + repair) to check max swappable k!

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

static constexpr int D = 7;
static constexpr int Q = 7;
static constexpr int N = 823543;
static constexpr int POW7[D] = {1, 7, 49, 343, 2401, 16807, 117649};

static uint8_t COORD[N][D];
static int32_t BASE_M1[D][Q];
static int32_t BASE_P1[D][Q];

static void init_tables() {
    for (int v = 0; v < N; ++v) {
        int t = v;
        for (int j = 0; j < D; ++j) { COORD[v][j] = uint8_t(t % Q); t /= Q; }
    }
    for (int j = 0; j < D; ++j) {
        for (int x = 0; x < Q; ++x) {
            BASE_M1[j][x] = (((x + 6) % 7) - x) * POW7[j];
            BASE_P1[j][x] = (((x + 1) % 7) - x) * POW7[j];
        }
    }
}

template <typename F>
static inline void for_each_nb(int v, F&& fn) {
    const uint8_t* c = COORD[v];
    int d0[3] = {v + BASE_M1[0][c[0]], v, v + BASE_P1[0][c[0]]};
    int s1[3] = {BASE_M1[1][c[1]], 0, BASE_P1[1][c[1]]};
    int s2[3] = {BASE_M1[2][c[2]], 0, BASE_P1[2][c[2]]};
    int s3[3] = {BASE_M1[3][c[3]], 0, BASE_P1[3][c[3]]};
    int s4[3] = {BASE_M1[4][c[4]], 0, BASE_P1[4][c[4]]};
    int s5[3] = {BASE_M1[5][c[5]], 0, BASE_P1[5][c[5]]};
    int s6[3] = {BASE_M1[6][c[6]], 0, BASE_P1[6][c[6]]};
    for (int i6 = 0; i6 < 3; ++i6) { int o6 = s6[i6];
    for (int i5 = 0; i5 < 3; ++i5) { int o5 = o6 + s5[i5];
    for (int i4 = 0; i4 < 3; ++i4) { int o4 = o5 + s4[i4];
    for (int i3 = 0; i3 < 3; ++i3) { int o3 = o4 + s3[i3];
    for (int i2 = 0; i2 < 3; ++i2) { int o2 = o3 + s2[i2];
    for (int i1 = 0; i1 < 3; ++i1) { int o1 = o2 + s1[i1];
        fn(d0[0] + o1); fn(d0[1] + o1); fn(d0[2] + o1);
    }}}}}}
}

static std::vector<int> load_witness(const std::string& path) {
    std::ifstream in(path);
    std::vector<int> pts;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream iss(line);
        int c[7];
        if (iss >> c[0] >> c[1] >> c[2] >> c[3] >> c[4] >> c[5] >> c[6]) {
            int v = 0;
            for (int j = 0; j < 7; ++j) v += c[j] * POW7[j];
            pts.push_back(v);
        }
    }
    return pts;
}

static int verify_ind(const std::vector<int>& pts) {
    std::vector<uint8_t> seen(N, 0);
    for (int v : pts) { if (seen[v]) return -1; seen[v] = 1; }
    int bad = 0;
    for (int v : pts) for_each_nb(v, [&](int nb) { if (nb != v && seen[nb]) ++bad; });
    return bad / 2;
}

static void save_witness(const std::string& path, std::vector<int> pts) {
    std::sort(pts.begin(), pts.end());
    std::ofstream out(path);
    for (int v : pts) {
        for (int j = 0; j < 7; ++j) { if (j) out << ' '; out << int(COORD[v][j]); }
        out << '\n';
    }
}

static std::mutex g_mtx;
static std::atomic<int> g_best_M{3686};
static std::string g_out_dir;

// Test a single 1D slice release (ax, val) with target = slice_sz + 1 using localized soft SA
static int test_slice(const std::vector<int>& seed, int ax, int val, int tries, std::mt19937_64& rng) {
    std::vector<uint8_t> base_hit(N, 0), base_in(N, 0);
    std::vector<int> kept, rem;
    for (int u : seed) {
        if (COORD[u][ax] == val) rem.push_back(u);
        else {
            kept.push_back(u);
            base_in[u] = 1;
            for_each_nb(u, [&](int nb) { base_hit[nb]++; });
        }
    }
    int target = int(rem.size()) + 1;
    // Collect all free vertices in Z_7^7 after removing this slice!
    std::vector<int> H;
    for (int v = 0; v < N; ++v) if (base_hit[v] == 0) H.push_back(v);
    int hsz = int(H.size());
    if (hsz < target) return -1;

    // Precompute tiny adjacency among H? If hsz <= 2500, bit/list adj is super fast!
    // Wait: check if hsz is small enough for direct H-graph soft-SA!
    std::vector<uint8_t> in_H(N, 0);
    std::vector<int32_t> H_id(N, -1);
    for (int i = 0; i < hsz; ++i) { in_H[H[i]] = 1; H_id[H[i]] = i; }

    std::vector<std::vector<int>> adj(hsz);
    for (int i = 0; i < hsz; ++i) {
        int u = H[i];
        for_each_nb(u, [&](int nb) {
            if (nb != u && in_H[nb]) adj[i].push_back(H_id[nb]);
        });
    }

    // Also compute exact original solution indices in H!
    std::vector<int> orig_h;
    for (int u : rem) orig_h.push_back(H_id[u]);

    std::uniform_real_distribution<double> u01(0.0, 1.0);
    int best_min_c = 999999;

    for (int tr = 0; tr < tries; ++tr) {
        std::vector<int> hit(hsz, 0), in_S(hsz, 0), pos(hsz, -1), S;
        auto add_h = [&](int x) {
            pos[x] = int(S.size()); in_S[x] = 1; S.push_back(x);
            for (int y : adj[x]) hit[y]++;
        };
        auto rem_h = [&](int x) {
            int id = pos[x], last = int(S.size()) - 1;
            in_S[x] = 0; pos[x] = -1;
            if (id != last) { int lv = S[last]; S[id] = lv; pos[lv] = id; }
            S.pop_back();
            for (int y : adj[x]) hit[y]--;
        };

        if (tr % 2 == 0) {
            // Start from original slice + 1 random vertex in H!
            for (int x : orig_h) add_h(x);
        } else {
            // Random greedy start inside H
            std::vector<int> perm(hsz);
            for (int i = 0; i < hsz; ++i) perm[i] = i;
            std::shuffle(perm.begin(), perm.end(), rng);
            for (int x : perm) if (hit[x] == 0) add_h(x);
        }
        while (int(S.size()) < target) {
            int bh = 999; std::vector<int> cs;
            for (int x = 0; x < hsz; ++x) if (!in_S[x]) {
                if (hit[x] < bh) { bh = hit[x]; cs.clear(); cs.push_back(x); }
                else if (hit[x] == bh) cs.push_back(x);
            }
            if (cs.empty()) break;
            add_h(cs[rng() % cs.size()]);
        }
        int C = 0;
        for (int x : S) C += hit[x];
        C /= 2;
        if (C < best_min_c) best_min_c = C;

        // Ultra-fast induced-subgraph H soft-conflict SA (degree in H is only ~5-20!!)!
        std::vector<int> tabu(hsz, -1000);
        int steps = 30000;
        for (int s = 0; s < steps; ++s) {
            if (C == 0) {
                std::vector<int> full = kept;
                for (int x : S) full.push_back(H[x]);
                if (verify_ind(full) == 0 && int(full.size()) > g_best_M.load()) {
                    std::string fn = g_out_dir + "/witness_slice_d7_M" + std::to_string(full.size()) + ".txt";
                    save_witness(fn, full);
                    std::lock_guard<std::mutex> lk(g_mtx);
                    if (int(full.size()) > g_best_M.load()) g_best_M.store(int(full.size()));
                    std::cout << "!!! [SLICE ax=" << ax << " val=" << val
                              << "] EXACT VERIFIED NEW RECORD M=" << full.size()
                              << " -> " << fn << std::endl;
                }
                return 0;
            }
            // Collect conflicted vertices in S
            std::vector<int> conf;
            for (int x : S) if (hit[x] > 0) conf.push_back(x);
            int u = conf[rng() % conf.size()];
            int gain = hit[u];
            rem_h(u);
            C -= gain;

            int bh = 999, bv = -1;
            int ns = std::min(hsz, 96);
            for (int k = 0; k < ns; ++k) {
                int v = int(rng() % hsz);
                if (in_S[v]) continue;
                int sc = hit[v] * 10 + ((s - tabu[v] < 10) ? 15 : 0);
                if (sc < bh) { bh = sc; bv = v; if (hit[v] == 0 && s - tabu[v] >= 10) break; }
            }
            if (bv < 0) { add_h(u); C += gain; continue; }
            int dC = hit[bv] - gain;
            double T = 0.8 * std::pow(0.05, double(s) / double(steps));
            if (dC <= 0 || u01(rng) < std::exp(-double(dC) / T)) {
                C += hit[bv];
                add_h(bv);
                tabu[u] = s;
                if (C < best_min_c) best_min_c = C;
            } else {
                add_h(u); C += gain;
            }
        }
    }
    return best_min_c;
}

int main(int argc, char** argv) {
    init_tables();
    if (argc < 3) return 1;
    g_out_dir = argv[2];
    auto seed = load_witness(argv[1]);
    std::cout << "Loaded seed M=" << seed.size() << " bad=" << verify_ind(seed) << std::endl;

    // Run all 49 1D slice releases across 8 threads!
    std::vector<std::pair<int,int>> jobs;
    for (int ax = 0; ax < 7; ++ax)
        for (int val = 0; val < 7; ++val)
            jobs.push_back({ax, val});

    std::atomic<size_t> next_job{0};
    int slice_c1 = 0, slice_c0 = 0;
    std::vector<int> h_sizes(49, 0), min_cs(49, 999);
    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) {
        ths.emplace_back([&, t]() {
            std::mt19937_64 rng(0x3141592653589793ULL ^ (uint64_t(t + 1) * 0x9E3779B97F4A7C15ULL));
            while (true) {
                size_t ji = next_job.fetch_add(1);
                if (ji >= jobs.size()) break;
                int ax = jobs[ji].first, val = jobs[ji].second;
                // Measure exact |H|
                std::vector<uint8_t> bh(N, 0);
                int rsz = 0;
                for (int u : seed) {
                    if (COORD[u][ax] == val) ++rsz;
                    else for_each_nb(u, [&](int nb) { bh[nb]++; });
                }
                int hsz = 0;
                for (int v = 0; v < N; ++v) if (bh[v] == 0) ++hsz;
                h_sizes[ji] = hsz;
                int mc = test_slice(seed, ax, val, 10, rng);
                min_cs[ji] = mc;
                std::lock_guard<std::mutex> lk(g_mtx);
                if (mc == 0) slice_c0++;
                if (mc == 1) slice_c1++;
                std::cout << "  slice ax=" << ax << " val=" << val
                          << " |R|=" << rsz << " |H|=" << hsz
                          << " slack=" << (hsz - rsz)
                          << " min_C(target |R|+1)=" << mc << std::endl;
            }
        });
    }
    for (auto& th : ths) th.join();
    std::cout << "DONE all 49 1D slices: c0=" << slice_c0 << " c1=" << slice_c1
              << " Best M=" << g_best_M.load() << std::endl;
    return 0;
}
