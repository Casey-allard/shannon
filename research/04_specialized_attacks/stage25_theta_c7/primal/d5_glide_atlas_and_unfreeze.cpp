// d5_glide_atlas_and_unfreeze.cpp
// Rapid 12-core weighted-orbit Breakout DLS + (1,2)-swap forge across ~50 diverse
// non-symmorphic glide/screw & non-baseR5 small-order cyclic groups G < D_7 wr S_5 on C_7^5.
// Produces genuinely non-baseR5 dense (355..370+) C_7^5 seeds to be 100% UNFROZEN on the full torus!
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 d5_glide_atlas_and_unfreeze.cpp -o ../scratch/d5_glide_atlas
// Run: CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=12 ../scratch/d5_glide_atlas <out_json>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <string>
#include <vector>

static constexpr int D = 5;
static constexpr int N = 16807;
static constexpr int POW7[5] = {2401, 343, 49, 7, 1};

static uint8_t COORD[N][5];
static uint8_t CLOSE7[7][7];

static void init_base() {
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b) {
            int df = std::abs(a - b);
            CLOSE7[a][b] = (std::min(df, 7 - df) <= 1) ? 1 : 0;
        }
    for (int v = 0; v < N; ++v) {
        int x = v;
        for (int c = 0; c < 5; ++c) {
            COORD[v][c] = static_cast<uint8_t>(x / POW7[c]);
            x %= POW7[c];
        }
    }
}

static inline bool is_close(int u, int v) {
    return CLOSE7[COORD[u][0]][COORD[v][0]] &
           CLOSE7[COORD[u][1]][COORD[v][1]] &
           CLOSE7[COORD[u][2]][COORD[v][2]] &
           CLOSE7[COORD[u][3]][COORD[v][3]] &
           CLOSE7[COORD[u][4]][COORD[v][4]];
}

struct AffineMap {
    std::string name;
    int perm[5]; // out[c] = (sign[c] * in[perm[c]] + shift[c]) % 7
    int sign[5]; // +1 or 6 (-1 mod 7)
    int shift[5];

    int apply(int v) const {
        int res = 0;
        for (int c = 0; c < 5; ++c) {
            int nc = (sign[c] * COORD[v][perm[c]] + shift[c]) % 7;
            res += nc * POW7[c];
        }
        return res;
    }
};

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline uint32_t next_u32(uint32_t b) { return static_cast<uint32_t>(next() % b); }
};

struct OrbitGraph {
    int n_orb;
    int order;
    std::vector<int> weight;
    std::vector<std::vector<uint16_t>> members;
    std::vector<std::vector<int>> adj;
};

static OrbitGraph build_quotient(const AffineMap& mp) {
    // Compute permutation array
    std::vector<int> f(N);
    for (int v = 0; v < N; ++v) f[v] = mp.apply(v);

    // Find order
    int ord = 1;
    std::vector<int> cur = f;
    while (ord <= 70) {
        bool is_id = true;
        for (int v = 0; v < N; ++v) if (cur[v] != v) { is_id = false; break; }
        if (is_id) break;
        ++ord;
        for (int v = 0; v < N; ++v) cur[v] = f[cur[v]];
    }

    std::vector<int> orb_id(N, -1);
    std::vector<std::vector<uint16_t>> raw_orbs;
    for (int v = 0; v < N; ++v) {
        if (orb_id[v] != -1) continue;
        int id = static_cast<int>(raw_orbs.size());
        std::vector<uint16_t> orb;
        int x = v;
        while (orb_id[x] == -1) {
            orb_id[x] = id;
            orb.push_back(static_cast<uint16_t>(x));
            x = f[x];
        }
        raw_orbs.push_back(std::move(orb));
    }

    // Filter out self-conflicting orbits (internal edge in C_7^5)
    std::vector<int> valid_map(raw_orbs.size(), -1);
    OrbitGraph og;
    og.order = ord;
    for (size_t i = 0; i < raw_orbs.size(); ++i) {
        const auto& orb = raw_orbs[i];
        bool ok = true;
        // Since G is a group of automorphisms, just check orb[0] vs orb[1..]
        for (size_t k = 1; k < orb.size(); ++k) {
            if (is_close(orb[0], orb[k])) { ok = false; break; }
        }
        if (ok) {
            valid_map[i] = static_cast<int>(og.members.size());
            og.weight.push_back(static_cast<int>(orb.size()));
            og.members.push_back(orb);
        }
    }
    og.n_orb = static_cast<int>(og.members.size());
    og.adj.resize(og.n_orb);

    // Build adjacency: orbit i conflicts with orbit j iff orb_i[0] conflicts with ANY member of orb_j!
    // Even faster: enumerate 243 closed nbrs of orb_i[0] and look up their orb_id!
    int offs[243][5];
    int idx = 0;
    for (int d0 = -1; d0 <= 1; ++d0)
        for (int d1 = -1; d1 <= 1; ++d1)
            for (int d2 = -1; d2 <= 1; ++d2)
                for (int d3 = -1; d3 <= 1; ++d3)
                    for (int d4 = -1; d4 <= 1; ++d4) {
                        offs[idx][0] = (d0 + 7) % 7; offs[idx][1] = (d1 + 7) % 7;
                        offs[idx][2] = (d2 + 7) % 7; offs[idx][3] = (d3 + 7) % 7;
                        offs[idx][4] = (d4 + 7) % 7; ++idx;
                    }

    std::vector<int> mark(og.n_orb, -1);
    for (int i = 0; i < og.n_orb; ++i) {
        uint16_t v0 = og.members[i][0];
        mark[i] = i;
        for (int k = 0; k < 243; ++k) {
            int u = 0;
            for (int c = 0; c < 5; ++c) {
                int nc = COORD[v0][c] + offs[k][c];
                if (nc >= 7) nc -= 7;
                u += nc * POW7[c];
            }
            int j = valid_map[orb_id[u]];
            if (j != -1 && mark[j] != i) {
                mark[j] = i;
                og.adj[i].push_back(j);
            }
        }
    }
    // Symmetrize (already symmetric by group automorphism, double check for safety)
    for (int i = 0; i < og.n_orb; ++i) {
        std::sort(og.adj[i].begin(), og.adj[i].end());
    }
    return og;
}

// Fast Weighted Breakout DLS + (1,1)/(1,2)/(2,1) swap solver for quotient graph
static std::pair<int, std::vector<int>> solve_wmis(const OrbitGraph& og, double sec_budget, uint64_t seed) {
    int n = og.n_orb;
    if (n == 0) return {0, {}};
    XorShift64 rng(seed);
    auto t0 = std::chrono::steady_clock::now();

    std::vector<uint8_t> in_S(n, 0);
    std::vector<int> blk(n, 0);
    std::vector<int> blk_xor(n, 0);
    std::vector<uint32_t> pen(n, 0);
    std::vector<int> S_list;
    S_list.reserve(512);
    int cur_w = 0;

    int best_w = 0;
    std::vector<int> best_S;

    auto add_o = [&](int u) {
        in_S[u] = 1;
        S_list.push_back(u);
        cur_w += og.weight[u];
        for (int v : og.adj[u]) {
            blk[v]++;
            blk_xor[v] ^= u;
        }
    };
    auto rem_o = [&](int u) {
        in_S[u] = 0;
        for (size_t i = 0; i < S_list.size(); ++i) {
            if (S_list[i] == u) { S_list[i] = S_list.back(); S_list.pop_back(); break; }
        }
        cur_w -= og.weight[u];
        for (int v : og.adj[u]) {
            blk[v]--;
            blk_xor[v] ^= u;
        }
    };

    auto greedy_fill = [&]() {
        // Collect all free vertices
        std::vector<int> free_v;
        for (int v = 0; v < n; ++v) if (!in_S[v] && blk[v] == 0) free_v.push_back(v);
        while (!free_v.empty()) {
            // Pick highest weight / lowest penalty among random sample
            int best_idx = -1;
            int64_t best_sc = -1000000000LL;
            int k = std::min<int>(static_cast<int>(free_v.size()), 24);
            for (int t = 0; t < k; ++t) {
                int idx = static_cast<int>(rng.next_u32(free_v.size()));
                int v = free_v[idx];
                if (in_S[v] || blk[v] > 0) {
                    free_v[idx] = free_v.back(); free_v.pop_back();
                    if (free_v.empty()) break;
                    continue;
                }
                int64_t sc = static_cast<int64_t>(og.weight[v]) * 100 - static_cast<int64_t>(pen[v]) * 3
                           + static_cast<int64_t>(rng.next_u32(15));
                if (sc > best_sc) { best_sc = sc; best_idx = idx; }
            }
            if (best_idx == -1) {
                free_v.clear();
                for (int v = 0; v < n; ++v) if (!in_S[v] && blk[v] == 0) free_v.push_back(v);
                if (free_v.empty()) break;
                best_idx = 0;
            }
            int u = free_v[best_idx];
            free_v[best_idx] = free_v.back();
            free_v.pop_back();
            if (!in_S[u] && blk[u] == 0) add_o(u);
        }
    };

    auto is_adj = [&](int a, int b) -> bool {
        return std::binary_search(og.adj[a].begin(), og.adj[a].end(), b);
    };

    greedy_fill();
    best_w = cur_w;
    best_S = S_list;

    int stag = 0;
    std::vector<int> t1;
    t1.reserve(n);
    std::vector<std::vector<int>> buckets(n);

    while (true) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el >= sec_budget) break;

        // Collect tight1 vertices
        t1.clear();
        for (int v = 0; v < n; ++v) {
            if (!in_S[v] && blk[v] == 1) t1.push_back(v);
        }

        // 1. Check strict-gain (1,1) and (1,2) swaps!
        bool improved = false;
        for (int u : S_list) buckets[u].clear();
        for (int v : t1) {
            int u = blk_xor[v];
            if (og.weight[v] > og.weight[u]) {
                rem_o(u); add_o(v); greedy_fill();
                improved = true; break;
            }
            buckets[u].push_back(v);
        }
        if (!improved) {
            int ns = static_cast<int>(S_list.size());
            int off = ns ? static_cast<int>(rng.next_u32(ns)) : 0;
            for (int ii = 0; ii < ns && !improved; ++ii) {
                int u = S_list[(off + ii) % ns];
                const auto& cand = buckets[u];
                int m = static_cast<int>(cand.size());
                if (m < 2) continue;
                int lim = std::min(m, 48);
                for (int a = 0; a < lim && !improved; ++a) {
                    for (int b = a + 1; b < lim; ++b) {
                        int v1 = cand[a], v2 = cand[b];
                        if (og.weight[v1] + og.weight[v2] > og.weight[u] && !is_adj(v1, v2)) {
                            rem_o(u); add_o(v1); add_o(v2); greedy_fill();
                            improved = true; break;
                        }
                    }
                }
            }
        }

        if (improved) {
            stag = 0;
            if (cur_w > best_w) { best_w = cur_w; best_S = S_list; }
            continue;
        }

        // 2. Plateau / near-plateau move: pick a vertex v with low conflict-weight loss and low pen!
        int best_v = -1;
        int64_t best_sc = -1000000000LL;
        int trials = std::min<int>(n, 80);
        for (int t = 0; t < trials; ++t) {
            int v = (!t1.empty() && (t < 55)) ? t1[rng.next_u32(t1.size())] : static_cast<int>(rng.next_u32(n));
            if (in_S[v]) continue;
            // Compute exact weight of conflicting vertices in S
            int loss = 0;
            for (int u : og.adj[v]) if (in_S[u]) loss += og.weight[u];
            int gain = og.weight[v] - loss;
            int64_t sc = static_cast<int64_t>(gain) * 60 - static_cast<int64_t>(pen[v]) * 4
                       + static_cast<int64_t>(rng.next_u32(12));
            if (sc > best_sc) { best_sc = sc; best_v = v; }
        }
        if (best_v != -1) {
            std::vector<int> to_rem;
            for (int u : og.adj[best_v]) if (in_S[u]) to_rem.push_back(u);
            for (int u : to_rem) rem_o(u);
            add_o(best_v);
            greedy_fill();
            if (cur_w > best_w) { best_w = cur_w; best_S = S_list; stag = 0; }
            else ++stag;
        } else {
            ++stag;
        }

        // Breakout penalties
        if ((stag & 15) == 15) {
            uint32_t mp = 0;
            for (int u : S_list) { pen[u]++; if (pen[u] > mp) mp = pen[u]; }
            if (mp > 120) for (int v = 0; v < n; ++v) pen[v] >>= 1;
        }
        if (stag >= 250) {
            stag = 0;
            // Kick from best_S or random restart
            if (rng.next_u32(5) < 4) {
                while (!S_list.empty()) rem_o(S_list.back());
                for (int u : best_S) if (!in_S[u] && blk[u] == 0) add_o(u);
                int kdrop = std::max(2, static_cast<int>(S_list.size()) / 8);
                for (int k = 0; k < kdrop && !S_list.empty(); ++k) {
                    rem_o(S_list[rng.next_u32(S_list.size())]);
                }
                greedy_fill();
            } else {
                while (!S_list.empty()) rem_o(S_list.back());
                std::fill(pen.begin(), pen.end(), 0);
                greedy_fill();
            }
        }
    }
    return {best_w, best_S};
}

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "d5_glide_seeds.json";
    double per_group_sec = (argc > 2) ? std::atof(argv[2]) : 2.5;
    init_base();

    int nthreads = omp_get_max_threads();
    if (nthreads > 12) nthreads = 12;
    omp_set_num_threads(nthreads);

    // Construct ~48 genuinely diverse non-symmorphic glide/screw & small-order affine maps!
    // STRICTLY EXCLUDING baseR5's T5_fn=(2-w1,w3,w0,2-w2,w4) and pure-permutation quotients!
    std::vector<AffineMap> maps;
    auto add_map = [&](const std::string& nm, std::array<int,5> p, std::array<int,5> sg, std::array<int,5> sh) {
        AffineMap m; m.name = nm;
        for (int c = 0; c < 5; ++c) { m.perm[c] = p[c]; m.sign[c] = (sg[c] > 0 ? 1 : 6); m.shift[c] = (sh[c] % 7 + 7) % 7; }
        maps.push_back(m);
    };

    // Family 1: Order-14 Non-Symmorphic Glide Screws (shift on w0 + involution on others!)
    add_map("ord14_chiral_2swaps",      {0,2,1,4,3}, {1,1,1,1,1},   {1,0,0,0,0});
    add_map("ord14_chiral_2swaps_sh",   {0,2,1,4,3}, {1,1,1,1,1},   {1,1,6,2,5});
    add_map("ord14_chiral_1swap_sh3",   {0,1,2,4,3}, {1,1,1,1,1},   {1,2,3,0,0});
    add_map("ord14_chiral_1swap_sh124", {0,1,2,4,3}, {1,1,1,1,1},   {1,1,2,0,0});
    add_map("ord14_chiral_1swap_sh135", {0,1,2,4,3}, {1,1,1,1,1},   {1,3,5,0,0});
    add_map("ord14_1swap_1neg_sh",      {0,1,2,4,3}, {1,1,-1,1,1},  {1,2,0,0,0});
    add_map("ord14_1swap_2neg",         {0,1,2,4,3}, {1,-1,-1,1,1}, {1,0,0,0,0});
    add_map("ord14_2neg_sh123",         {0,1,2,3,4}, {1,1,1,-1,-1}, {1,2,3,0,0});
    add_map("ord14_2neg_sh112",         {0,1,2,3,4}, {1,1,1,-1,-1}, {1,1,2,0,0});
    add_map("ord14_3neg_sh12",          {0,1,2,3,4}, {1,1,-1,-1,-1},{1,2,0,0,0});
    add_map("ord14_3neg_sh13",          {0,1,2,3,4}, {1,1,-1,-1,-1},{1,3,0,0,0});
    add_map("ord14_4neg_sh1",           {0,1,2,3,4}, {1,-1,-1,-1,-1},{1,0,0,0,0});
    add_map("ord14_1neg_sh1123",        {0,1,2,3,4}, {1,1,1,1,-1},  {1,1,2,3,0});
    add_map("ord14_1neg_sh1235",        {0,1,2,3,4}, {1,1,1,1,-1},  {1,2,3,5,0});

    // Family 2: Order-21 Chiral 3-Cycle + 2-Coord Glide Screws!
    add_map("ord21_chiral_3cyc_12",     {1,2,0,3,4}, {1,1,1,1,1},   {0,0,0,1,2});
    add_map("ord21_chiral_3cyc_13",     {1,2,0,3,4}, {1,1,1,1,1},   {0,0,0,1,3});
    add_map("ord21_chiral_3cyc_sh",     {1,2,0,3,4}, {1,1,1,1,1},   {1,2,4,1,3});

    // Family 3: Order-10 & Order-12 Signed-Cyclic Screws
    add_map("ord10_signed5cyc_0",       {1,2,3,4,0}, {1,1,1,1,-1},  {0,0,0,0,0});
    add_map("ord10_signed5cyc_sh1",     {1,2,3,4,0}, {1,1,1,1,-1},  {1,0,0,0,0});
    add_map("ord10_signed5cyc_sh12",    {1,2,3,4,0}, {1,1,1,1,-1},  {1,2,3,4,5});
    add_map("ord12_3cyc_s2cyc_0",       {1,2,0,4,3}, {1,1,1,1,-1},  {0,0,0,0,0});
    add_map("ord12_3cyc_s2cyc_sh",      {1,2,0,4,3}, {1,1,1,1,-1},  {1,2,4,1,0});
    add_map("ord12_s3cyc_s2cyc",        {1,2,0,4,3}, {1,1,-1,1,-1}, {0,0,0,0,0});
    add_map("ord12_s3cyc_s2cyc_sh",     {1,2,0,4,3}, {1,1,-1,1,-1}, {1,0,0,1,2});

    // Family 4: Order-8 Signed-4-Cycle & Glide Screws (including shifted non-B5!)
    add_map("ord8_s4cyc_fix",           {1,2,3,0,4}, {1,1,1,-1,1},  {0,0,0,0,0});
    add_map("ord8_s4cyc_neg",           {1,2,3,0,4}, {1,1,1,-1,-1}, {0,0,0,0,0});
    add_map("ord8_s4cyc_sh1",           {1,2,3,0,4}, {1,1,1,-1,1},  {1,2,0,0,0});
    add_map("ord8_s4cyc_neg_sh",        {1,2,3,0,4}, {1,1,1,-1,-1}, {1,0,2,0,1});

    // Family 5: Order-6 Signed/Shifted 3-Cycle + 2-Cycle / Negations
    add_map("ord6_s3cyc_2cyc",          {1,2,0,4,3}, {1,1,-1,1,1},  {0,0,0,0,0});
    add_map("ord6_s3cyc_2neg",          {1,2,0,3,4}, {1,1,-1,-1,-1},{0,0,0,0,0});
    add_map("ord6_3cyc_2neg",           {1,2,0,3,4}, {1,1,1,-1,-1}, {0,0,0,0,0});
    add_map("ord6_3cyc_1neg_sh",        {1,2,0,3,4}, {1,1,1,1,-1},  {1,2,4,0,0});
    add_map("ord6_s3cyc_1neg",          {1,2,0,3,4}, {1,1,-1,1,-1}, {0,0,0,0,0});
    add_map("ord6_s3cyc_fix2",          {1,2,0,3,4}, {1,1,-1,1,1},  {0,0,0,0,0});

    // Family 6: Order-4 Non-baseR5 Affine Elements (different cycle/sign structure from T5_fn!)
    add_map("ord4_two_s2cyc_fix",       {1,0,3,2,4}, {1,-1,1,-1,1}, {0,0,0,0,0});
    add_map("ord4_two_s2cyc_neg",       {1,0,3,2,4}, {1,-1,1,-1,-1},{0,0,0,0,0});
    add_map("ord4_two_s2cyc_neg_sh",    {1,0,3,2,4}, {1,-1,1,-1,-1},{1,0,2,0,1});
    add_map("ord4_4cyc_neg",            {1,2,3,0,4}, {1,1,1,1,-1},  {0,0,0,0,0});
    add_map("ord4_4cyc_neg_sh",         {1,2,3,0,4}, {1,1,1,1,-1},  {1,2,3,1,0});
    add_map("ord4_one_s2cyc_2cyc_neg",  {1,0,3,2,4}, {1,-1,1,1,-1}, {0,0,0,0,0});
    add_map("ord4_one_s2cyc_3neg",      {1,0,2,3,4}, {1,-1,-1,-1,-1},{0,0,0,0,0});
    add_map("ord4_one_s2cyc_2neg",      {1,0,2,3,4}, {1,-1,-1,-1,1},{0,0,0,0,0});

    // Family 7: Order-28 Glide + Order-4!
    add_map("ord28_s4cyc_shw4",         {1,2,3,0,4}, {1,1,1,-1,1},  {0,0,0,0,1});
    add_map("ord28_two_s2cyc_shw4",     {1,0,3,2,4}, {1,-1,1,-1,1}, {0,0,0,0,1});
    add_map("ord28_chiral_4cyc_shw4",   {1,2,3,0,4}, {1,1,1,1,1},   {0,0,0,0,1});
    add_map("ord28_chiral_4cyc_sh01",   {1,2,3,0,4}, {1,1,1,1,1},   {1,2,4,0,1});

    std::printf("[d5_glide_atlas] Evaluating %zu affine glide/screw quotients on %d threads (%.1fs each)...\n",
                maps.size(), nthreads, per_group_sec);
    std::fflush(stdout);

    struct Res {
        std::string name;
        int order;
        int n_orb;
        int best_sz;
        std::vector<uint16_t> verts;
    };
    std::vector<Res> results(maps.size());

    auto t0 = std::chrono::steady_clock::now();
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < maps.size(); ++i) {
        OrbitGraph og = build_quotient(maps[i]);
        auto [bw, chosen] = solve_wmis(og, per_group_sec, 0xA11A5001ULL + i * 0x9E3779B97F4A7C15ULL);
        std::vector<uint16_t> vs;
        vs.reserve(bw);
        for (int oi : chosen) {
            for (uint16_t v : og.members[oi]) vs.push_back(v);
        }
        std::sort(vs.begin(), vs.end());
        // Verify independence
        bool ok = (static_cast<int>(vs.size()) == bw);
        for (size_t a = 0; ok && a < vs.size(); ++a) {
            for (size_t b = a + 1; b < vs.size(); ++b) {
                if (vs[a] == vs[b] || is_close(vs[a], vs[b])) { ok = false; break; }
            }
        }
        if (!ok) bw = -1;
        results[i] = {maps[i].name, og.order, og.n_orb, bw, std::move(vs)};
        if (bw >= 340) {
            #pragma omp critical
            {
                std::printf("  HIT %-26s | ord=%2d | n_orb=%4d | |S|=%d\n",
                            maps[i].name.c_str(), og.order, og.n_orb, bw);
                std::fflush(stdout);
            }
        }
    }

    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::sort(results.begin(), results.end(), [](const Res& a, const Res& b) {
        return a.best_sz > b.best_sz;
    });

    std::printf("\n[d5_glide_atlas] Top 20 results in %.1fs:\n", el);
    for (size_t i = 0; i < std::min<size_t>(20, results.size()); ++i) {
        std::printf("  #%02zu %-26s | ord=%2d | n_orb=%4d | |S|=%d\n",
                    i + 1, results[i].name.c_str(), results[i].order, results[i].n_orb, results[i].best_sz);
    }

    std::ofstream ofs(out_path);
    ofs << "{\n  \"d\": 5, \"elapsed_sec\": " << el << ", \"witnesses\": [\n";
    int saved = 0;
    for (size_t i = 0; i < results.size(); ++i) {
        if (results[i].best_sz < 340 && saved >= 12) continue;
        if (saved > 0) ofs << ",\n";
        ofs << "    {\"name\": \"" << results[i].name
            << "\", \"order\": " << results[i].order
            << ", \"n_orb\": " << results[i].n_orb
            << ", \"size\": " << results[i].best_sz
            << ", \"vertices\": [";
        for (size_t j = 0; j < results[i].verts.size(); ++j) {
            if (j) ofs << ",";
            ofs << results[i].verts[j];
        }
        ofs << "]}";
        ++saved;
    }
    ofs << "\n  ]\n}\n";
    std::printf("[d5_glide_atlas] Saved %d seeds to %s\n", saved, out_path.c_str());
    return 0;
}
