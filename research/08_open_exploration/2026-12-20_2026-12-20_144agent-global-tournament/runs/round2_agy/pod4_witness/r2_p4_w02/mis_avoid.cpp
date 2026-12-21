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

void save_w5(const std::string& path, const std::vector<int>& w) {
    std::ofstream out(path);
    for (int v : w) {
        for (int i = 0; i < D; ++i) out << COORD[v][i] << (i + 1 < D ? ' ' : '\n');
    }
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

// Strict independent set I inside G_sub = Z_7^5 \ both!
// Uses fast ILS with:
//   - Greedy grow (add any free vertex in G_sub)
//   - (1,2)-swap / (1,1)-plateau swap with tabu list on recently removed vertices
//   - Localized kick (add a tight vertex v in G_sub, remove its conflicting neighbors in I, re-greedily grow!)
//   Note: adding a vertex v in G_sub that hits 1..2 vertices in I and re-maximizing is EXACTLY the classic
//   Andrade-Resende-Werneck (ARW) / PLS MIS algorithm!
int main(int argc, char** argv) {
    init_graph();
    if (argc < 7) {
        std::cerr << "usage: mis_avoid <W_primary> <Wp_init> <target_size> <rng_seed> <max_iters> <out_d7> [perm_str] [sgn] [sx0..sx4]\n";
        return 1;
    }
    auto W = load_w5(argv[1]);
    auto Winit = load_w5(argv[2]);
    int target = std::stoi(argv[3]);
    uint64_t seed = std::stoull(argv[4]);
    long long max_iters = std::stoll(argv[5]);
    std::string out_d7 = argv[6];
    std::mt19937_64 rng(seed);

    // Optional symmetry + shift transform of Winit
    if (argc >= 14) {
        std::array<int, D> perm, shift;
        for (int i = 0; i < D; ++i) perm[i] = argv[7][i] - '0';
        int sgn = std::stoi(argv[8]);
        for (int i = 0; i < D; ++i) shift[i] = std::stoi(argv[9 + i]);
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

    // Extract best bipartite swappable pairs (u, v) from W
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

    // Find split with smallest |both|
    int best_bsz = N + 1;
    std::array<uint8_t, N> both; both.fill(0);
    std::vector<int> s0, s1, s2;
    for (auto& p : raw) s1.push_back(p.first);
    int trials = (nc <= 12) ? (1 << (nc - 1)) : 1024;
    for (int t = 0; t < trials; ++t) {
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
        if (sz < best_bsz) {
            best_bsz = sz;
            s0.clear(); s2.clear();
            for (int i = 0; i < m; ++i) {
                int fl = (int)((mask >> comp[i]) & 1ULL) ^ ccol[i];
                s0.push_back(fl ? raw[i].second : raw[i].first);
                s2.push_back(fl ? raw[i].first : raw[i].second);
            }
            for (int x = 0; x < N; ++x) both[x] = (uint8_t)(((m0[x>>6] & m2[x>>6]) >> (x&63)) & 1ULL);
        }
    }
    std::cout << "k=" << m << " comps=" << nc << " |both|=" << best_bsz << "\n" << std::flush;

    // Build safe list (G_sub = Z_7^5 \ both)
    std::vector<int> safe;
    safe.reserve(N);
    for (int x = 0; x < N; ++x) if (!both[x]) safe.push_back(x);

    // Build initial independent set in G_sub by dropping any vertices of Winit in `both`
    std::vector<int> I;
    std::array<int16_t, N> cov; cov.fill(0);
    std::array<uint8_t, N> inI; inI.fill(0);
    auto add_v = [&](int v) {
        inI[v] = 1; I.push_back(v);
        for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++;
    };
    auto rem_idx = [&](int pos) {
        int v = I[pos];
        inI[v] = 0;
        for (int k = 0; k < DEG; ++k) cov[NB[v][k]]--;
        I[pos] = I.back(); I.pop_back();
    };
    auto rem_v = [&](int v) {
        inI[v] = 0;
        for (int k = 0; k < DEG; ++k) cov[NB[v][k]]--;
        for (int i = 0; i < (int)I.size(); ++i) if (I[i] == v) { I[i] = I.back(); I.pop_back(); break; }
    };

    for (int v : Winit) if (!both[v] && cov[v] == 0) add_v(v);
    // Greedy top-up in safe
    std::vector<int> free_list;
    auto greedy_fill = [&]() {
        free_list.clear();
        for (int x : safe) if (cov[x] == 0) free_list.push_back(x);
        while (!free_list.empty()) {
            int j = (int)(rng() % free_list.size());
            int v = free_list[j];
            free_list[j] = free_list.back(); free_list.pop_back();
            if (cov[v] == 0) add_v(v);
        }
    };
    greedy_fill();

    int best_sz = (int)I.size();
    std::vector<int> best_I = I;
    std::cout << "Start |I|=" << I.size() << " (target=" << target << ", safe=" << safe.size() << ")\n" << std::flush;
    if (best_sz >= target) {
        write_d7(out_d7, W, best_I, s0, s1, s2);
    }

    // Track tight-1 vertices (cov[x] == 1 and !both[x]) for fast ARW (1,2)-swaps and plateau (1,1)-swaps!
    std::vector<int> tight1, tight2;
    std::vector<long long> tabu(N, 0);
    std::vector<int> saved_I;
    std::array<int16_t, N> saved_cov;

    // Alternating local search + kick (ILS-ARW)
    for (long long it = 0; it < max_iters; ++it) {
        // Every iteration: try to find (1,2)-swap or (1,1)-swap using tight1 vertices
        bool improved = false;
        // Scan random subset of safe vertices for cov==1 (fast!)
        tight1.clear();
        for (int x : safe) if (cov[x] == 1 && tabu[x] <= it) tight1.push_back(x);

        if (!tight1.empty()) {
            // Pick up to 64 random tight1 candidates and check if swapping in x frees >= 1 other free vertex!
            int tries = std::min((int)tight1.size(), 96);
            int chosen_x = -1, chosen_u = -1;
            int best_freed = -1;
            std::vector<int> freed_pool;
            for (int t = 0; t < tries; ++t) {
                int x = tight1[rng() % tight1.size()];
                // Find the unique u in I adjacent to x
                int u = -1;
                for (int k = 0; k < DEG; ++k) {
                    int y = NB[x][k];
                    if (inI[y]) { u = y; break; }
                }
                if (u < 0) continue;
                // Count vertices in NB[u] that are safe, cov == 1, and NOT adj to x!
                int fcnt = 0;
                int f1 = -1;
                bool has_pair = false;
                for (int k = 0; k < DEG; ++k) {
                    int y = NB[u][k];
                    if (y != u && !both[y] && cov[y] == 1 && !adj5(x, y)) {
                        if (fcnt == 0) f1 = y;
                        else if (!has_pair && !adj5(f1, y)) has_pair = true;
                        ++fcnt;
                        if (has_pair) break;
                    }
                }
                if (has_pair) {
                    // Instant (1,2)-swap!
                    rem_v(u);
                    tabu[u] = it + 20 + (rng() % 20);
                    add_v(x);
                    greedy_fill();
                    improved = true;
                    break;
                }
                if (fcnt > best_freed) { best_freed = fcnt; chosen_x = x; chosen_u = u; }
            }
            if (!improved && chosen_x >= 0 && (rng() % 10) < 8) {
                // Plateau (1,1)-swap!
                rem_v(chosen_u);
                tabu[chosen_u] = it + 15 + (rng() % 25);
                add_v(chosen_x);
                greedy_fill();
            }
        }

        if ((int)I.size() > best_sz) {
            best_sz = (int)I.size();
            best_I = I;
            std::cout << "  it=" << it << " NEW BEST |I|=" << best_sz << " -> M=" << (3670 + 2*m - 2*(367-best_sz)) << "!\n" << std::flush;
            if (best_sz >= target) {
                write_d7(out_d7, W, best_I, s0, s1, s2);
                if (best_sz >= 367) break;
            }
        }

        // Periodic kick: force-add 1..3 vertices from safe with cov in {1,2} and repair!
        if (!improved && (it % 250 == 0) && it > 0) {
            if ((int)I.size() < best_sz - 3 || (it % 2500 == 0)) {
                // Restart from best_I with a bigger kick (3..6 forced vertices)
                I = best_I;
                cov.fill(0); inI.fill(0);
                for (int v : I) { inI[v] = 1; for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++; }
                int nk = 2 + (int)(rng() % 4);
                for (int t = 0; t < nk; ++t) {
                    int x = safe[rng() % safe.size()];
                    if (inI[x]) continue;
                    // Remove all conflicting vertices in I
                    for (int k = 0; k < DEG; ++k) {
                        int y = NB[x][k];
                        if (inI[y]) rem_v(y);
                    }
                    add_v(x);
                }
                greedy_fill();
            } else {
                // Small 1-vertex kick (cov == 2)
                for (int tr = 0; tr < 32; ++tr) {
                    int x = safe[rng() % safe.size()];
                    if (cov[x] == 2 && tabu[x] <= it) {
                        for (int k = 0; k < DEG; ++k) {
                            int y = NB[x][k];
                            if (inI[y]) { rem_v(y); tabu[y] = it + 10; }
                        }
                        add_v(x);
                        greedy_fill();
                        break;
                    }
                }
            }
        }

        if (it > 0 && it % 2000 == 0) {
            std::cout << "  [mis_avoid] it=" << it << " cur=" << I.size() << " best=" << best_sz << "\n" << std::flush;
        }
    }
    std::cout << "DONE best_sz=" << best_sz << " (M=" << (3670 + 2*m - 2*(367-best_sz)) << ")\n";
    return 0;
}
