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

// Fast exact ARW + (1,2)-swap + (2,3)-swap + dynamic tight-pool + slab-preserving kick!
// Tests `split_rank` (0 = smallest |both|, 1 = 2nd smallest, ...)
int main(int argc, char** argv) {
    init_graph();
    if (argc < 8) {
        std::cerr << "usage: mis_avoid_v2 <W_primary> <Wp_init> <split_rank> <target_size> <rng_seed> <max_iters> <out_d7> [perm] [sgn] [sx0..sx4]\n";
        return 1;
    }
    auto W = load_w5(argv[1]);
    auto Winit = load_w5(argv[2]);
    int split_rank = std::stoi(argv[3]);
    int target = std::stoi(argv[4]);
    uint64_t seed = std::stoull(argv[5]);
    long long max_iters = std::stoll(argv[6]);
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
    // Find best shift of Winit against this split!
    int best_h = 9999; std::array<int, D> bsh = {0,0,0,0,0};
    for (int sx = 0; sx < N; ++sx) {
        auto sc = COORD[sx]; int h = 0;
        for (int v : Winit) {
            int y = 0; for (int i = 0; i < D; ++i) y = y * Q + ((COORD[v][i] + sc[i]) % Q);
            h += both[y]; if (h >= best_h) break;
        }
        if (h < best_h) { best_h = h; bsh = sc; if (h == 0) break; }
    }
    if (argc < 15) {
        for (int& v : Winit) {
            std::array<int, D> nc2;
            for (int i = 0; i < D; ++i) nc2[i] = (COORD[v][i] + bsh[i]) % Q;
            v = encode(nc2);
        }
    }
    std::cout << "split_rank=" << pick << " |both|=" << splits[pick].first << " min_shift_h=" << best_h << "\n" << std::flush;

    // Fast incremental MIS in G_sub = safe
    std::vector<int> I;
    std::array<int16_t, N> cov; cov.fill(0);
    std::array<uint8_t, N> inI; inI.fill(0);
    auto add_v = [&](int v) {
        inI[v] = 1; I.push_back(v);
        for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++;
    };
    auto rem_v = [&](int v) {
        inI[v] = 0;
        for (int k = 0; k < DEG; ++k) cov[NB[v][k]]--;
        for (int i = 0; i < (int)I.size(); ++i) if (I[i] == v) { I[i] = I.back(); I.pop_back(); break; }
    };
    auto greedy_fill = [&]() {
        // Fill any free vertex in safe (usually 0..3 of them)
        std::vector<int> fl;
        for (int x : safe) if (cov[x] == 0) fl.push_back(x);
        while (!fl.empty()) {
            int j = (int)(rng() % fl.size());
            int v = fl[j]; fl[j] = fl.back(); fl.pop_back();
            if (cov[v] == 0) add_v(v);
        }
    };

    for (int v : Winit) if (!both[v] && cov[v] == 0) add_v(v);
    greedy_fill();

    // Save the slab-clean starting solution!
    std::vector<int> best_I = I;
    int best_sz = (int)I.size();
    std::cout << "START |I|=" << best_sz << " (M=" << (3670 + 2*m - 2*(367-best_sz)) << ")\n" << std::flush;
    if (best_sz >= target) write_d7(out_d7, W, best_I, s0, s1, s2);

    // Exhaustive check helper: try all (1,2)-swaps on current I!
    auto try_exhaustive_12 = [&]() -> bool {
        for (int u : I) {
            std::vector<int> f1;
            for (int k = 0; k < DEG; ++k) {
                int y = NB[u][k];
                if (y != u && !both[y] && cov[y] == 1) f1.push_back(y);
            }
            if (f1.size() >= 2) {
                for (size_t a = 0; a < f1.size(); ++a) {
                    for (size_t b = a + 1; b < f1.size(); ++b) {
                        if (!adj5(f1[a], f1[b])) {
                            rem_v(u);
                            add_v(f1[a]);
                            add_v(f1[b]);
                            greedy_fill();
                            return true;
                        }
                    }
                }
            }
        }
        return false;
    };

    // Main loop: tight (1,1)-plateau random walk + exhaustive (1,2) + localized (2,3) ruin-and-recreate!
    // Never collapses |I| below best_sz - 1!
    std::vector<long long> tabu(N, 0);
    std::vector<int> tight1, cands_r;
    std::vector<int> saved_I;
    std::array<int16_t, N> saved_cov;
    std::array<uint8_t, N> saved_inI;

    for (long long it = 0; it < max_iters; ++it) {
        // 1) Exhaustive (1,2) check whenever |I| == best_sz and it % 20 == 0
        if ((int)I.size() == best_sz && (it % 20 == 0)) {
            if (try_exhaustive_12()) {
                if ((int)I.size() > best_sz) {
                    best_sz = (int)I.size(); best_I = I;
                    std::cout << "  it=" << it << " (1,2) JACKPOT |I|=" << best_sz << " -> M=" << (3670 + 2*m - 2*(367-best_sz)) << "!\n" << std::flush;
                    if (best_sz >= target) {
                        write_d7(out_d7, W, best_I, s0, s1, s2);
                        if (best_sz >= 367) return 0;
                    }
                }
                continue;
            }
        }

        // 2) Localized ruin-and-recreate inside G_sub (r = 2..8, centered on a random vertex of I!)
        // Keeps |I| >= best_sz (STRICT plateau/climb!)
        if ((it % 3) != 0) {
            int r = 2 + (int)(rng() % 7); // 2..8
            int center = I[rng() % I.size()];
            std::vector<std::pair<int,int>> near;
            near.reserve(I.size());
            for (int v : I) {
                int d1 = 0;
                for (int j = 0; j < D; ++j) { int dd = std::abs(COORD[v][j] - COORD[center][j]); if (dd > 3) dd = Q - dd; d1 += dd; }
                near.push_back({d1 + (int)(rng() % 2), v});
            }
            std::nth_element(near.begin(), near.begin() + r, near.end());
            saved_I = I; saved_cov = cov; saved_inI = inI;
            for (int t = 0; t < r; ++t) rem_v(near[t].second);
            // Collect free vertices in safe (ONLY the NB of removed vertices — 100x faster than scanning N!)
            std::vector<int> free_loc;
            for (int t = 0; t < r; ++t) {
                int u = near[t].second;
                for (int k = 0; k < DEG; ++k) {
                    int y = NB[u][k];
                    if (!both[y] && cov[y] == 0) free_loc.push_back(y);
                }
            }
            std::sort(free_loc.begin(), free_loc.end());
            free_loc.erase(std::unique(free_loc.begin(), free_loc.end()), free_loc.end());
            bool ok = false;
            std::vector<int> chosen;
            for (int tr = 0; tr < 12; ++tr) {
                chosen.clear();
                for (int i = (int)free_loc.size() - 1; i > 0; --i) std::swap(free_loc[i], free_loc[rng() % (i + 1)]);
                for (int x : free_loc) {
                    bool good = true;
                    for (int c : chosen) if (adj5(x, c)) { good = false; break; }
                    if (good) { chosen.push_back(x); }
                }
                if ((int)chosen.size() >= r) {
                    for (int x : chosen) add_v(x);
                    greedy_fill();
                    ok = true;
                    break;
                }
            }
            if (!ok) {
                I = saved_I; cov = saved_cov; inI = saved_inI;
            } else if ((int)I.size() > best_sz) {
                best_sz = (int)I.size(); best_I = I;
                std::cout << "  it=" << it << " (LNS) JACKPOT |I|=" << best_sz << " -> M=" << (3670 + 2*m - 2*(367-best_sz)) << "!\n" << std::flush;
                if (best_sz >= target) {
                    write_d7(out_d7, W, best_I, s0, s1, s2);
                    if (best_sz >= 367) return 0;
                }
            }
        } else {
            // 3) Fast random (1,1)-plateau swap
            tight1.clear();
            for (int u : I) {
                for (int k = 0; k < DEG; ++k) {
                    int y = NB[u][k];
                    if (y != u && !both[y] && cov[y] == 1 && tabu[y] <= it) {
                        tight1.push_back(u); break;
                    }
                }
            }
            if (!tight1.empty()) {
                int u = tight1[rng() % tight1.size()];
                cands_r.clear();
                for (int k = 0; k < DEG; ++k) {
                    int y = NB[u][k];
                    if (y != u && !both[y] && cov[y] == 1 && tabu[y] <= it) cands_r.push_back(y);
                }
                int x = cands_r[rng() % cands_r.size()];
                rem_v(u);
                tabu[u] = it + 10 + (rng() % 15);
                add_v(x);
                greedy_fill();
                if ((int)I.size() > best_sz) {
                    best_sz = (int)I.size(); best_I = I;
                    std::cout << "  it=" << it << " (1,1) JACKPOT |I|=" << best_sz << " -> M=" << (3670 + 2*m - 2*(367-best_sz)) << "!\n" << std::flush;
                    if (best_sz >= target) {
                        write_d7(out_d7, W, best_I, s0, s1, s2);
                        if (best_sz >= 367) return 0;
                    }
                }
            }
        }

        if (it > 0 && it % 10000 == 0) {
            std::cout << "  [v2] it=" << it << " cur=" << I.size() << " best=" << best_sz << "\n" << std::flush;
        }
    }
    std::cout << "DONE best_sz=" << best_sz << " (M=" << (3670 + 2*m - 2*(367-best_sz)) << ")\n";
    return 0;
}
