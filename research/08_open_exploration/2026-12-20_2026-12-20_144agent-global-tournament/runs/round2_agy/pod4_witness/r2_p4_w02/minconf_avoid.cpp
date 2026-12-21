#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

static constexpr int Q = 7;
static constexpr int D = 5;
static constexpr int N = 16807;
static constexpr int DEG = 243;
static constexpr int WORDS = (N + 63) / 64;

static int NB[N][DEG];
static std::array<std::array<int, D>, N> COORD;

inline int encode(const std::array<int, D>& c) {
    int x = 0;
    for (int i = 0; i < D; ++i) x = x * Q + c[i];
    return x;
}

void init_graph() {
    for (int x = 0; x < N; ++x) {
        int t = x;
        for (int i = D - 1; i >= 0; --i) { COORD[x][i] = t % Q; t /= Q; }
    }
    int offs[DEG][D];
    int idx = 0;
    for (int a = -1; a <= 1; ++a)
    for (int b = -1; b <= 1; ++b)
    for (int c = -1; c <= 1; ++c)
    for (int d = -1; d <= 1; ++d)
    for (int e = -1; e <= 1; ++e) {
        offs[idx][0] = a; offs[idx][1] = b; offs[idx][2] = c; offs[idx][3] = d; offs[idx][4] = e;
        ++idx;
    }
    for (int x = 0; x < N; ++x) {
        for (int k = 0; k < DEG; ++k) {
            std::array<int, D> nc;
            for (int i = 0; i < D; ++i) nc[i] = (COORD[x][i] + offs[k][i] + Q) % Q;
            NB[x][k] = encode(nc);
        }
    }
}

inline bool adj5(int u, int v) {
    for (int i = 0; i < D; ++i) {
        int d = COORD[u][i] - COORD[v][i];
        if (d < 0) d = -d;
        if (d > 3) d = Q - d;
        if (d > 1) return false;
    }
    return true;
}

std::vector<int> load_w5(const std::string& path) {
    std::ifstream in(path);
    std::vector<int> out;
    std::array<int, D> c;
    while (in >> c[0] >> c[1] >> c[2] >> c[3] >> c[4]) out.push_back(encode(c));
    return out;
}

inline std::array<uint64_t, WORDS> mk_bits(int v) {
    std::array<uint64_t, WORDS> bs; bs.fill(0);
    for (int k = 0; k < DEG; ++k) { int y = NB[v][k]; bs[y >> 6] |= (1ULL << (y & 63)); }
    return bs;
}

void write_d7(const std::string& path, const std::vector<int>& W, const std::vector<int>& Wp,
              const std::vector<int>& s0, const std::vector<int>& s1, const std::vector<int>& s2) {
    std::array<uint8_t, N> in_s1; in_s1.fill(0);
    for (int v : s1) in_s1[v] = 1;
    std::vector<int> B0;
    for (int v : W) if (!in_s1[v]) B0.push_back(v);

    std::array<uint8_t, N> ns0; ns0.fill(0);
    for (int v : s0) for (int k = 0; k < DEG; ++k) ns0[NB[v][k]] = 1;
    std::vector<int> B1, s3;
    for (int v : Wp) {
        if (ns0[v]) s3.push_back(v);
        else B1.push_back(v);
    }

    std::ofstream out(path);
    auto emit = [&](const std::vector<std::pair<int,int>>& cells, const std::vector<int>& pts) {
        for (auto [r, c] : cells)
            for (int v : pts) {
                for (int i = 0; i < D; ++i) out << COORD[v][i] << ' ';
                out << r << ' ' << c << '\n';
            }
    };
    emit({{0,4},{1,1},{1,6},{2,3},{3,5},{5,4},{6,6}}, B0);
    emit({{4,2}}, W);
    emit({{4,0},{6,1}}, B1);
    emit({{3,0},{6,2}}, s3);
    emit({{0,0},{5,0}}, s0);
    emit({{0,5},{1,3},{3,4},{5,5}}, s1);
    emit({{2,1},{2,6},{6,3}}, s2);
    int total = 7*(int)B0.size() + (int)W.size() + 2*(int)B1.size() + 2*(int)s3.size()
              + 2*(int)s0.size() + 4*(int)s1.size() + 3*(int)s2.size();
    std::cout << "WROTE d=7 " << path << " M=" << total
              << " (|W|=" << W.size() << ", k=" << s1.size() << ", |Wp|=" << Wp.size() << ")\n" << std::flush;
}

// Fast tabu WalkSAT min-conflicts for FIXED size M inside safe = Z_7^5 \ both!
// Allows e > 0 temporarily (e.g. e = 1, 2, 3...) to tunnel across barriers, strictly never touches `both`!
int main(int argc, char** argv) {
    init_graph();
    if (argc < 8) {
        std::cerr << "usage: minconf_avoid <W_primary> <Wp_init> <split_rank> <target_M> <rng_seed> <max_steps> <out_d7> [perm] [sgn] [sx0..sx4]\n";
        return 1;
    }
    auto W = load_w5(argv[1]);
    auto Winit = load_w5(argv[2]);
    int split_rank = std::stoi(argv[3]);
    int target_M = std::stoi(argv[4]);
    uint64_t seed = std::stoull(argv[5]);
    long long max_steps = std::stoll(argv[6]);
    std::string out_d7 = argv[7];
    std::mt19937_64 rng(seed);

    if (argc >= 15) {
        std::array<int, D> perm, shift;
        for (int i = 0; i < D; ++i) perm[i] = argv[8][i] - '0';
        int sgn = std::stoi(argv[9]);
        for (int i = 0; i < D; ++i) shift[i] = std::stoi(argv[10 + i]);
        for (int& v : Winit) {
            std::array<int, D> nc;
            for (int i = 0; i < D; ++i) {
                int val = COORD[v][perm[i]];
                if ((sgn >> i) & 1) val = (Q - val) % Q;
                nc[i] = (val + shift[i]) % Q;
            }
            v = encode(nc);
        }
    }

    // Extract swappable pairs & split
    std::array<int16_t, N> covW; covW.fill(0);
    for (int x : W) for (int k = 0; k < DEG; ++k) covW[NB[x][k]]++;
    std::vector<std::pair<int,int>> raw;
    for (int u : W) {
        for (int k = 0; k < DEG; ++k) {
            int y = NB[u][k];
            if (y != u && covW[y] == 1) { raw.push_back({u, y}); break; }
        }
    }
    int m = (int)raw.size();
    std::vector<std::vector<int>> g(m);
    for (int i = 0; i < m; ++i)
        for (int j = i + 1; j < m; ++j)
            if (adj5(raw[i].second, raw[j].second)) { g[i].push_back(j); g[j].push_back(i); }
    std::vector<int> comp(m, -1), ccol(m, -1); int nc = 0;
    for (int s = 0; s < m; ++s) {
        if (comp[s] != -1) continue;
        comp[s] = nc; ccol[s] = 0; std::vector<int> stk = {s};
        while (!stk.empty()) {
            int x = stk.back(); stk.pop_back();
            for (int y : g[x]) if (comp[y] == -1) { comp[y] = nc; ccol[y] = 1 - ccol[x]; stk.push_back(y); }
        }
        ++nc;
    }
    std::vector<std::array<uint64_t, WORDS>> cu(m), cv(m);
    for (int i = 0; i < m; ++i) { cu[i] = mk_bits(raw[i].first); cv[i] = mk_bits(raw[i].second); }

    std::vector<std::pair<int, uint64_t>> splits;
    int total_splits = (nc <= 12) ? (1 << (nc - 1)) : 512;
    for (int t = 0; t < total_splits; ++t) {
        uint64_t mask = (nc <= 12) ? (uint64_t)t : rng();
        std::array<uint64_t, WORDS> m0, m2; m0.fill(0); m2.fill(0);
        for (int i = 0; i < m; ++i) {
            int fl = (int)((mask >> comp[i]) & 1ULL) ^ ccol[i];
            const auto& a0 = fl ? cv[i] : cu[i];
            const auto& a2 = fl ? cu[i] : cv[i];
            for (int w = 0; w < WORDS; ++w) { m0[w] |= a0[w]; m2[w] |= a2[w]; }
        }
        int sz = 0;
        for (int w = 0; w < WORDS; ++w) sz += __builtin_popcountll(m0[w] & m2[w]);
        splits.push_back({sz, mask});
    }
    std::sort(splits.begin(), splits.end());
    int pick = split_rank % (int)splits.size();
    uint64_t mask = splits[pick].second;
    std::array<uint64_t, WORDS> m0, m2; m0.fill(0); m2.fill(0);
    std::vector<int> s0, s1, s2;
    for (int i = 0; i < m; ++i) {
        s1.push_back(raw[i].first);
        int fl = (int)((mask >> comp[i]) & 1ULL) ^ ccol[i];
        s0.push_back(fl ? raw[i].second : raw[i].first);
        s2.push_back(fl ? raw[i].first : raw[i].second);
        const auto& a0 = fl ? cv[i] : cu[i];
        const auto& a2 = fl ? cu[i] : cv[i];
        for (int w = 0; w < WORDS; ++w) { m0[w] |= a0[w]; m2[w] |= a2[w]; }
    }
    std::array<uint8_t, N> both;
    std::vector<int> safe; safe.reserve(N);
    for (int x = 0; x < N; ++x) {
        both[x] = (uint8_t)(((m0[x>>6] & m2[x>>6]) >> (x&63)) & 1ULL);
        if (!both[x]) safe.push_back(x);
    }
    if (argc < 15) {
        int best_h = 9999; std::array<int, D> bsh = {0,0,0,0,0};
        for (int sx = 0; sx < N; ++sx) {
            auto sc = COORD[sx]; int h = 0;
            for (int v : Winit) {
                int y = 0; for (int i = 0; i < D; ++i) y = y * Q + ((COORD[v][i] + sc[i]) % Q);
                h += both[y]; if (h >= best_h) break;
            }
            if (h < best_h) { best_h = h; bsh = sc; if (h == 0) break; }
        }
        for (int& v : Winit) {
            std::array<int, D> nc2;
            for (int i = 0; i < D; ++i) nc2[i] = (COORD[v][i] + bsh[i]) % Q;
            v = encode(nc2);
        }
    }

    // Build initial fixed-size array `cur` of size `target_M` strictly inside `safe`!
    std::vector<int> cur;
    std::array<int16_t, N> cov; cov.fill(0);
    std::array<uint8_t, N> inC; inC.fill(0);
    auto add_v = [&](int v) { inC[v] = 1; cur.push_back(v); for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++; };
    for (int v : Winit) if (!both[v] && !inC[v] && cov[v] == 0 && (int)cur.size() < target_M) add_v(v);
    // Add any free safe vertices
    for (int x : safe) if (!inC[x] && cov[x] == 0 && (int)cur.size() < target_M) add_v(x);
    // Fill remaining slots with lowest-cov safe vertices!
    while ((int)cur.size() < target_M) {
        int best_x = -1, best_c = 999;
        for (int tr = 0; tr < 400; ++tr) {
            int x = safe[rng() % safe.size()];
            if (!inC[x] && cov[x] < best_c) { best_c = cov[x]; best_x = x; if (best_c <= 1) break; }
        }
        if (best_x < 0) continue;
        add_v(best_x);
    }

    auto count_edges = [&]() {
        int e = 0; for (int v : cur) e += (cov[v] - 1); return e / 2;
    };
    int edges = count_edges();
    int best_e = edges;
    std::vector<int> best_cur = cur;
    std::cout << "k=" << m << " split=" << pick << " |both|=" << splits[pick].first
              << " target_M=" << target_M << " START edges=" << edges
              << " (would give M=" << (3670 + 2*m - 2*(367 - target_M)) << ")\n" << std::flush;
    if (edges == 0) {
        write_d7(out_d7, W, cur, s0, s1, s2);
        return 0;
    }

    // True low-temperature SA + Tabu min-conflicts! Keeps edges strictly in [0..8] instead of drifting to 85!
    std::vector<long long> tabu_add(N, 0);
    std::vector<int> bad_pos, low_pool;
    auto rebuild_low = [&]() {
        low_pool.clear();
        for (int x : safe) if (!inC[x] && cov[x] <= 1) low_pool.push_back(x);
    };
    rebuild_low();
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    for (long long step = 0; step < max_steps; ++step) {
        if (edges == 0) {
            // Double check exact edge count!
            int ec = count_edges();
            if (ec == 0) {
                std::cout << "  *** SOLVED edges=0 at step=" << step << "!! ***\n" << std::flush;
                write_d7(out_d7, W, cur, s0, s1, s2);
                return 0;
            }
            edges = ec;
        }
        // Periodic rebuild of low_pool & restart if drifting above best_e + 5
        if ((step & 0x7F) == 0) rebuild_low();
        if (edges > best_e + 5 || (step > 0 && (step % 15000 == 0))) {
            cur = best_cur; cov.fill(0); inC.fill(0);
            for (int v : cur) { inC[v] = 1; for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++; }
            edges = count_edges();
            rebuild_low();
        }
        double T = 0.25 + 0.35 * std::pow(0.5, (double)(step % 15000) / 3500.0);

        bad_pos.clear();
        for (int i = 0; i < target_M; ++i) if (cov[cur[i]] > 1) bad_pos.push_back(i);
        // 85% pick a conflicting vertex, 15% pick a random vertex (to shift slack!)
        int wi = (bad_pos.empty() || (rng() % 20) < 3) ? (int)(rng() % target_M) : bad_pos[rng() % bad_pos.size()];
        int old_v = cur[wi];
        int rem_e = cov[old_v] - 1;

        // Collect best non-tabu move (preferring de <= 0, otherwise smallest de)
        int best_y = -1, best_de = 999, best_tie = 0;
        auto eval_cand = [&](int y) {
            if (y == old_v || both[y] || inC[y]) return;
            int add_e = cov[y] - (adj5(old_v, y) ? 1 : 0);
            int de = add_e - rem_e;
            if (de > 2) return;
            if (tabu_add[y] > step && (edges + de >= best_e)) return;
            if (de < best_de) { best_de = de; best_y = y; best_tie = 1; }
            else if (de == best_de) { ++best_tie; if ((rng() % best_tie) == 0) best_y = y; }
        };
        for (int k = 0; k < DEG; ++k) eval_cand(NB[old_v][k]);
        if (!low_pool.empty()) {
            int ns = std::min((int)low_pool.size(), 96);
            for (int t = 0; t < ns; ++t) eval_cand(low_pool[rng() % low_pool.size()]);
        }
        if (best_y < 0) continue;
        // Metropolis accept on best_de!
        if (best_de > 0 && u01(rng) >= std::exp(-(double)best_de / T)) continue;

        inC[old_v] = 0;
        for (int k = 0; k < DEG; ++k) cov[NB[old_v][k]]--;
        inC[best_y] = 1;
        for (int k = 0; k < DEG; ++k) cov[NB[best_y][k]]++;
        cur[wi] = best_y;
        edges += best_de;
        tabu_add[old_v] = step + 8 + (rng() % 20);

        if (edges < best_e) {
            best_e = edges;
            best_cur = cur;
            std::cout << "  step=" << step << " NEW BEST edges=" << best_e << "\n" << std::flush;
        }
        if (step > 0 && step % 100000 == 0) {
            std::cout << "  [minconf_sa] step=" << step << " cur_e=" << edges << " best_e=" << best_e << " low=" << low_pool.size() << "\n" << std::flush;
        }
    }
    std::cout << "DONE best_e=" << best_e << "\n";
    return 2;
}
