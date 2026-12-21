#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int Q = 7;
static constexpr int D = 5;
static constexpr int N = 16807; // 7^5
static constexpr int DEG = 243; // 3^5 (closed neighborhood size)

static std::array<int, D> POW5 = {2401, 343, 49, 7, 1};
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

struct Pair {
    int w_idx;
    int u;
    std::vector<int> alts;
};

std::vector<Pair> get_swaps(const std::vector<int>& w, std::array<int16_t, N>& cov) {
    cov.fill(0);
    for (int v : w) for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++;
    std::vector<Pair> out;
    for (int i = 0; i < (int)w.size(); ++i) {
        int u = w[i];
        std::vector<int> alts;
        for (int k = 0; k < DEG; ++k) {
            int y = NB[u][k];
            if (y != u && cov[y] == 1) alts.push_back(y);
        }
        if (!alts.empty()) out.push_back({i, u, std::move(alts)});
    }
    return out;
}

// Fast count of swappable vertices for a valid independent set w
int count_swaps(const std::vector<int>& w, const std::array<int16_t, N>& cov) {
    int cnt = 0;
    for (int u : w) {
        for (int k = 0; k < DEG; ++k) {
            int y = NB[u][k];
            if (y != u && cov[y] == 1) { ++cnt; break; }
        }
    }
    return cnt;
}

// Find a valid 2-coloring of conflict graph on chosen v_i's (greedy/backtrack)
bool find_split_for_subset(const std::vector<std::pair<int,int>>& uv, std::vector<int>& color) {
    int m = (int)uv.size();
    std::vector<std::vector<int>> g(m);
    for (int i = 0; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            if (adj5(uv[i].second, uv[j].second)) {
                g[i].push_back(j);
                g[j].push_back(i);
            }
        }
    }
    color.assign(m, -1);
    for (int s = 0; s < m; ++s) {
        if (color[s] != -1) continue;
        color[s] = 0;
        std::vector<int> stk = {s};
        while (!stk.empty()) {
            int x = stk.back(); stk.pop_back();
            for (int y : g[x]) {
                if (color[y] == -1) { color[y] = 1 - color[x]; stk.push_back(y); }
                else if (color[y] == color[x]) return false;
            }
        }
    }
    return true;
}

// Compute max bipartite-2-colorable count using first alt (also checks cross conflicts!)
int effective_k(const std::vector<Pair>& pairs) {
    int m = (int)pairs.size();
    if (m == 0) return 0;
    // Check if there are any cross u-v conflicts (rare)
    std::vector<std::pair<int,int>> uv;
    for (auto& p : pairs) uv.push_back({p.u, p.alts[0]});
    std::vector<int> col;
    if (find_split_for_subset(uv, col)) return m;
    // Otherwise subtract odd-cycle hits greedily
    std::vector<uint8_t> keep(m, 1);
    for (int i = 0; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            if (adj5(uv[i].first, uv[j].second) || adj5(uv[i].second, uv[j].first)) {
                keep[j] = 0;
            }
        }
    }
    int kept = 0;
    for (int i = 0; i < m; ++i) kept += keep[i];
    return kept;
}

// Fast repair / SA in C_7^5 \ both (size fixed at 367, or allow +/- and refill)
// Minimize: 100 * internal_edges + 10 * hits_in_both (wait: we want BOTH == 0)
int repair_avoid_both(std::vector<int>& w, const std::array<uint8_t, N>& both,
                      std::mt19937_64& rng, long long max_steps, bool verbose = false) {
    int M = (int)w.size();
    std::array<int16_t, N> cov; cov.fill(0);
    std::array<uint8_t, N> inw; inw.fill(0);
    for (int v : w) {
        inw[v] = 1;
        for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++;
    }
    // Count internal conflicts (double-counted) and both hits
    int edges = 0;
    int bhits = 0;
    for (int v : w) {
        edges += (cov[v] - 1);
        bhits += both[v];
    }
    edges /= 2;
    auto energy = [&](int e, int b) { return e * 100 + b * 100; };
    int best_e = edges + bhits;
    std::vector<int> best_w = w;

    // Precompute list of safe vertices (not in both)
    std::vector<int> safe;
    safe.reserve(N);
    for (int x = 0; x < N; ++x) if (!both[x]) safe.push_back(x);

    // Precompute list of vertices in conflict or in both
    std::vector<int> cand_pos;
    cand_pos.reserve(M);

    double T = 0.55;
    for (long long step = 0; step < max_steps; ++step) {
        if (edges == 0 && bhits == 0) {
            best_w = w; best_e = 0;
            if (verbose) std::cout << "  SOLVED at step " << step << "!\n" << std::flush;
            return 0;
        }
        if ((step & 0xFFFF) == 0 && step > 0) {
            long long ph = step % 400000;
            T = 0.18 + 0.50 * std::pow(0.5, (double)ph / 100000.0);
            if (ph == 0 && edges + bhits > best_e + 4) {
                // restart from best_w!
                w = best_w;
                cov.fill(0); inw.fill(0);
                edges = 0; bhits = 0;
                for (int v : w) { inw[v] = 1; for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++; }
                for (int v : w) { edges += (cov[v] - 1); bhits += both[v]; }
                edges /= 2;
            }
        }
        // Pick a vertex to move: prefer bad vertex (in edge or in both)
        int wi = -1;
        if (edges + bhits > 0 && (rng() % 10) < 8) {
            cand_pos.clear();
            for (int i = 0; i < M; ++i) {
                int v = w[i];
                if (cov[v] > 1 || both[v]) cand_pos.push_back(i);
            }
            if (!cand_pos.empty()) wi = cand_pos[rng() % cand_pos.size()];
        }
        if (wi < 0) wi = (int)(rng() % M);
        int old_v = w[wi];

        // Pick a replacement vertex y: either free (cov==0 and !both) or cov==1 touching old_v
        int y = -1;
        int mode = (int)(rng() % 4);
        if (mode < 2) {
            // Try random neighbor of old_v (smart local move!)
            for (int tr = 0; tr < 6; ++tr) {
                int z = NB[old_v][rng() % DEG];
                if (!inw[z] && !both[z] && cov[z] <= 1) { y = z; break; }
            }
        }
        if (y < 0) {
            // Pick random safe vertex with small cov
            for (int tr = 0; tr < 16; ++tr) {
                int z = safe[rng() % safe.size()];
                if (!inw[z] && cov[z] <= (mode == 3 ? 2 : 1)) { y = z; break; }
            }
        }
        if (y < 0) continue;

        // Compute delta edges and delta bhits
        int rem_e = cov[old_v] - 1;
        int add_e = cov[y] - (adj5(old_v, y) ? 1 : 0);
        int de = add_e - rem_e;
        int db = (int)both[y] - (int)both[old_v];
        int dE = de + db;

        if (dE <= 0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(-(double)dE / T)) {
            // Apply move
            inw[old_v] = 0;
            for (int k = 0; k < DEG; ++k) cov[NB[old_v][k]]--;
            inw[y] = 1;
            for (int k = 0; k < DEG; ++k) cov[NB[y][k]]++;
            w[wi] = y;
            edges += de;
            bhits += db;
            if (edges + bhits < best_e) {
                best_e = edges + bhits;
                best_w = w;
                if (verbose) std::cout << "  step=" << step << " best_bad=" << best_e << " (e=" << edges << ", b=" << bhits << ")\n" << std::flush;
            }
        }
        if (verbose && step > 0 && step % 500000 == 0) {
            std::cout << "  [repair] step=" << step << " cur=" << (edges+bhits) << " (e=" << edges << ",b=" << bhits << ") best=" << best_e << " T=" << T << "\n" << std::flush;
        }
    }
    w = best_w;
    return best_e;
}

void write_d7_witness(const std::string& path, const std::vector<int>& W, const std::vector<int>& Wp,
                      const std::vector<int>& s0, const std::vector<int>& s1, const std::vector<int>& s2) {
    // Exact Orbit 0, r=2 template from d7_3686:
    std::vector<std::pair<int,int>> T0 = {{0,4},{1,1},{1,6},{2,3},{3,5},{4,2},{5,4},{6,6}};
    std::vector<std::pair<int,int>> T1 = {{4,0},{6,1}};
    std::vector<std::pair<int,int>> Ts0 = {{0,0},{5,0}};
    std::vector<std::pair<int,int>> Ts1 = {{0,5},{1,3},{3,4},{5,5}}; // (4,2) already inside W!
    std::vector<std::pair<int,int>> Ts2 = {{2,1},{2,6},{6,3}};
    std::vector<std::pair<int,int>> Ts3 = {{3,0},{6,2}};

    std::array<uint8_t, N> in_s1; in_s1.fill(0);
    for (int v : s1) in_s1[v] = 1;
    std::vector<int> B0;
    for (int v : W) if (!in_s1[v]) B0.push_back(v);

    std::array<uint8_t, N> n_s0; n_s0.fill(0);
    for (int v : s0) for (int k = 0; k < DEG; ++k) n_s0[NB[v][k]] = 1;
    std::vector<int> B1, s3;
    for (int v : Wp) {
        if (n_s0[v]) s3.push_back(v);
        else B1.push_back(v);
    }

    std::ofstream out(path);
    auto emit = [&](const std::vector<std::pair<int,int>>& cells, const std::vector<int>& pts) {
        for (auto [r, c] : cells) {
            for (int v : pts) {
                for (int i = 0; i < D; ++i) out << COORD[v][i] << ' ';
                out << r << ' ' << c << '\n';
            }
        }
    };
    // T0 minus (4,2) gets B0; (4,2) gets W (= B0 ∪ s1)!
    std::vector<std::pair<int,int>> T0_minus = {{0,4},{1,1},{1,6},{2,3},{3,5},{5,4},{6,6}};
    emit(T0_minus, B0);
    emit({{4,2}}, W);
    emit(T1, B1);
    emit(Ts0, s0);
    emit(Ts1, s1);
    emit(Ts2, s2);
    emit(Ts3, s3);
    int total = 7*(int)B0.size() + (int)W.size() + 2*(int)B1.size() + 2*(int)s0.size() + 4*(int)s1.size() + 3*(int)s2.size() + 2*(int)s3.size();
    std::cout << "WROTE d=7 witness " << path << " with M=" << total << " (k=" << s1.size() << ", |B1|=" << B1.size() << ", |s3|=" << s3.size() << ")\n";
}

// Mode: find_splitter <W_primary> <W_init> <seed> <max_steps> <out_d7>
int cmd_find_splitter(const std::string& w_path, const std::string& winit_path,
                      uint64_t seed, long long max_steps, const std::string& out_d7) {
    auto W = load_w5(w_path);
    auto Winit = load_w5(winit_path);
    std::array<int16_t, N> cov;
    auto pairs = get_swaps(W, cov);
    std::cout << "Loaded W (M=" << W.size() << "), swappable pairs=" << pairs.size() << "\n" << std::flush;
    std::vector<std::pair<int,int>> uv;
    for (auto& p : pairs) uv.push_back({p.u, p.alts[0]});
    std::vector<int> col;
    if (!find_split_for_subset(uv, col)) {
        std::cout << "First-alt conflict graph not 2-colorable!\n";
        return 1;
    }
    // Check cross conflicts
    for (int i = 0; i < (int)uv.size(); ++i)
        for (int j = 0; j < (int)uv.size(); ++j)
            if (i != j && adj5(uv[i].first, uv[j].second)) {
                std::cout << "Cross conflict between " << i << " and " << j << "!\n";
                return 1;
            }
    // Build connected components for choosing best split minimizing |both|
    int m = (int)uv.size();
    std::vector<std::vector<int>> g(m);
    for (int i = 0; i < m; ++i)
        for (int j = i + 1; j < m; ++j)
            if (adj5(uv[i].second, uv[j].second)) { g[i].push_back(j); g[j].push_back(i); }
    std::vector<int> comp(m, -1), ccol(m, -1);
    int ncomp = 0;
    for (int s = 0; s < m; ++s) {
        if (comp[s] != -1) continue;
        comp[s] = ncomp; ccol[s] = 0;
        std::vector<int> stk = {s};
        while (!stk.empty()) {
            int x = stk.back(); stk.pop_back();
            for (int y : g[x]) {
                if (comp[y] == -1) { comp[y] = ncomp; ccol[y] = 1 - ccol[x]; stk.push_back(y); }
            }
        }
        ++ncomp;
    }
    std::cout << "Valid bipartite components: " << ncomp << " (" << (1LL << std::min(ncomp - 1, 20)) << " splits)\n";
    // Precompute cov_u, cov_v bitsets using uint64_t
    constexpr int WORDS = (N + 63) / 64;
    auto mk_bits = [&](int v) {
        std::array<uint64_t, WORDS> bs; bs.fill(0);
        for (int k = 0; k < DEG; ++k) { int y = NB[v][k]; bs[y >> 6] |= (1ULL << (y & 63)); }
        return bs;
    };
    std::vector<std::array<uint64_t, WORDS>> cu(m), cv(m);
    for (int i = 0; i < m; ++i) { cu[i] = mk_bits(uv[i].first); cv[i] = mk_bits(uv[i].second); }

    std::mt19937_64 rng(seed);
    int best_both_sz = N + 1;
    std::vector<int> best_s0, best_s2, best_s1;
    for (auto& p : pairs) best_s1.push_back(p.u);
    std::array<uint8_t, N> best_both; best_both.fill(0);

    int trials = (ncomp <= 12) ? (1 << (ncomp - 1)) : 2048;
    for (int t = 0; t < trials; ++t) {
        uint64_t mask = (ncomp <= 12) ? (uint64_t)t : rng();
        std::array<uint64_t, WORDS> m0, m2; m0.fill(0); m2.fill(0);
        for (int i = 0; i < m; ++i) {
            int flip = (int)((mask >> comp[i]) & 1ULL) ^ ccol[i];
            const auto& a0 = flip ? cv[i] : cu[i];
            const auto& a2 = flip ? cu[i] : cv[i];
            for (int w = 0; w < WORDS; ++w) { m0[w] |= a0[w]; m2[w] |= a2[w]; }
        }
        int sz = 0;
        for (int w = 0; w < WORDS; ++w) sz += __builtin_popcountll(m0[w] & m2[w]);
        if (sz < best_both_sz) {
            best_both_sz = sz;
            best_s0.clear(); best_s2.clear();
            for (int i = 0; i < m; ++i) {
                int flip = (int)((mask >> comp[i]) & 1ULL) ^ ccol[i];
                best_s0.push_back(flip ? uv[i].second : uv[i].first);
                best_s2.push_back(flip ? uv[i].first : uv[i].second);
            }
            for (int x = 0; x < N; ++x) best_both[x] = (uint8_t)(((m0[x >> 6] & m2[x >> 6]) >> (x & 63)) & 1ULL);
        }
    }
    std::cout << "Best split |both| = " << best_both_sz << " (" << (100.0 * best_both_sz / N) << "%)\n" << std::flush;

    // Find best shift of Winit against best_both first!
    int best_hit = 9999;
    std::array<int, D> best_shift = {0,0,0,0,0};
    // Quick random 3000 shifts (or all 16807 — 16807 * 367 = 6M ops = 10 ms!!)
    for (int sx = 0; sx < N; ++sx) {
        auto sc = COORD[sx];
        int hit = 0;
        for (int v : Winit) {
            int y = 0;
            for (int i = 0; i < D; ++i) y = y * Q + ((COORD[v][i] + sc[i]) % Q);
            hit += best_both[y];
            if (hit >= best_hit) break;
        }
        if (hit < best_hit) { best_hit = hit; best_shift = sc; if (best_hit == 0) break; }
    }
    std::cout << "Best shift of Winit has hits=" << best_hit << "\n" << std::flush;
    std::vector<int> Wp(Winit.size());
    for (size_t idx = 0; idx < Winit.size(); ++idx) {
        std::array<int, D> nc;
        for (int i = 0; i < D; ++i) nc[i] = (COORD[Winit[idx]][i] + best_shift[i]) % Q;
        Wp[idx] = encode(nc);
    }

    int rem = repair_avoid_both(Wp, best_both, rng, max_steps, true);
    if (rem == 0) {
        write_d7_witness(out_d7, W, Wp, best_s0, best_s1, best_s2);
        return 0;
    }
    std::cout << "Did not reach 0 (best_bad=" << rem << ")\n";
    return 2;
}

// Mode: hunt_floppy <seed.txt> <rng_seed> <steps> <out_w5.txt>
// Walks on the manifold of valid 367-vertex independent sets in C_7^5 maximizing effective swappable k!
int cmd_hunt_floppy(const std::string& seed_path, uint64_t rng_seed, long long steps, const std::string& out_w5) {
    auto w = load_w5(seed_path);
    std::mt19937_64 rng(rng_seed);
    std::array<int16_t, N> cov; cov.fill(0);
    std::array<uint8_t, N> inw; inw.fill(0);
    for (int v : w) {
        inw[v] = 1;
        for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++;
    }
    int cur_k = count_swaps(w, cov);
    int best_k = cur_k;
    std::vector<int> best_w = w;
    std::cout << "Start W5 (M=" << w.size() << "): k=" << cur_k << "\n" << std::flush;

    // SA on exact independent sets via:
    //   - 1-for-1 swaps (fast)
    //   - random ruin-and-recreate (drop r vertices, refill to 367 greedily) -> moves between basins!
    auto try_ruin_recreate = [&](std::vector<int>& cand, int r, int tries) -> bool {
        // Save copy of w
        std::vector<int> removed;
        std::array<int16_t, N> c2 = cov;
        std::array<uint8_t, N> i2 = inw;
        // Pick a center vertex and drop r vertices near it (or random)
        int center = w[rng() % w.size()];
        std::vector<std::pair<int,int>> dists;
        dists.reserve(w.size());
        bool localized = (rng() % 2) == 0;
        if (localized) {
            for (int i = 0; i < (int)w.size(); ++i) {
                int v = w[i];
                int d1 = 0;
                for (int j = 0; j < D; ++j) {
                    int dd = std::abs(COORD[v][j] - COORD[center][j]);
                    if (dd > 3) dd = Q - dd;
                    d1 += dd;
                }
                dists.push_back({d1 + (int)(rng() % 2), i});
            }
            std::nth_element(dists.begin(), dists.begin() + r, dists.end());
            for (int t = 0; t < r; ++t) {
                int idx = dists[t].second;
                int v = w[idx];
                removed.push_back(idx);
                i2[v] = 0;
                for (int k = 0; k < DEG; ++k) c2[NB[v][k]]--;
            }
        } else {
            std::vector<int> idxs(w.size());
            for (int i = 0; i < (int)w.size(); ++i) idxs[i] = i;
            for (int t = 0; t < r; ++t) {
                int j = t + (int)(rng() % (w.size() - t));
                std::swap(idxs[t], idxs[j]);
                int idx = idxs[t];
                int v = w[idx];
                removed.push_back(idx);
                i2[v] = 0;
                for (int k = 0; k < DEG; ++k) c2[NB[v][k]]--;
            }
        }
        // Collect all currently free vertices (c2 == 0)
        std::vector<int> free_v;
        for (int x = 0; x < N; ++x) if (c2[x] == 0) free_v.push_back(x);
        if ((int)free_v.size() < r) return false;
        // Try greedy random refills (up to `tries` times)
        for (int tr = 0; tr < tries; ++tr) {
            std::vector<int> chosen;
            std::vector<int> pool = free_v;
            // Random shuffle
            for (int i = (int)pool.size() - 1; i > 0; --i) {
                std::swap(pool[i], pool[rng() % (i + 1)]);
            }
            for (int x : pool) {
                bool ok = true;
                for (int c : chosen) if (adj5(x, c)) { ok = false; break; }
                if (ok) {
                    chosen.push_back(x);
                    if ((int)chosen.size() == r) break;
                }
            }
            if ((int)chosen.size() == r) {
                cand = w;
                for (int t = 0; t < r; ++t) cand[removed[t]] = chosen[t];
                return true;
            }
        }
        return false;
    };

    // Fast tracking of swappable vertex indices: we also just run count_swaps (367 * 243 = 89k ops? no, ~0.03 ms!)
    std::vector<int> cand;
    // Also maintain a small SA temperature on k!
    double T = 1.2;
    long long accepted = 0;
    for (long long step = 0; step < steps; ++step) {
        if ((step & 0x3FF) == 0 && step > 0) {
            T = 0.25 + 1.0 * std::pow(0.5, (double)(step % 20000) / 5000.0);
        }
        // Choose move: either 1-for-1 (if cur_k > 0) or ruin-and-recreate (r in 2..6)
        bool ok = false;
        if (cur_k > 0 && (rng() % 5) == 0) {
            auto swaps = get_swaps(w, cov);
            if (!swaps.empty()) {
                auto& p = swaps[rng() % swaps.size()];
                int y = p.alts[rng() % p.alts.size()];
                cand = w;
                cand[p.w_idx] = y;
                ok = true;
            }
        } else {
            int r = 2 + (int)(rng() % 5); // 2..6
            ok = try_ruin_recreate(cand, r, 6);
        }
        if (!ok) continue;

        // Recompute cov for cand and count swaps
        std::array<int16_t, N> c_new; c_new.fill(0);
        for (int v : cand) for (int k = 0; k < DEG; ++k) c_new[NB[v][k]]++;
        int nk = count_swaps(cand, c_new);
        int dk = nk - cur_k;
        if (dk >= 0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((double)dk / T)) {
            w = cand;
            cov = c_new;
            inw.fill(0);
            for (int v : w) inw[v] = 1;
            cur_k = nk;
            ++accepted;
            if (cur_k > best_k) {
                best_k = cur_k;
                best_w = w;
                auto pairs = get_swaps(best_w, cov);
                int ek = effective_k(pairs);
                std::cout << "  step=" << step << " NEW BEST k=" << best_k << " (eff_k=" << ek << ", acc=" << accepted << ")\n" << std::flush;
                save_w5(out_w5, best_w);
            }
        }
        if (step > 0 && step % 5000 == 0) {
            std::cout << "  [progress] step=" << step << " cur_k=" << cur_k << " best_k=" << best_k << " acc=" << accepted << "\n" << std::flush;
        }
    }
    save_w5(out_w5, best_w);
    std::array<int16_t, N> cfin;
    auto pairs = get_swaps(best_w, cfin);
    std::cout << "DONE best_k=" << best_k << " eff_k=" << effective_k(pairs) << " accepted=" << accepted << "\n";
    return 0;
}

int main(int argc, char** argv) {
    init_graph();
    if (argc < 2) { std::cerr << "usage: find_splitter | hunt_floppy\n"; return 1; }
    std::string mode = argv[1];
    if (mode == "find_splitter" && argc >= 7) {
        return cmd_find_splitter(argv[2], argv[3], std::stoull(argv[4]), std::stoll(argv[5]), argv[6]);
    }
    if (mode == "hunt_floppy" && argc >= 6) {
        return cmd_hunt_floppy(argv[2], std::stoull(argv[3]), std::stoll(argv[4]), argv[5]);
    }
    std::cerr << "bad args\n";
    return 1;
}
