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

struct Pair { int w_idx; int u; std::vector<int> alts; };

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

void write_d7_witness(const std::string& path, const std::vector<int>& W, const std::vector<int>& Wp,
                      const std::vector<int>& s0, const std::vector<int>& s1, const std::vector<int>& s2) {
    std::vector<std::pair<int,int>> T0_minus = {{0,4},{1,1},{1,6},{2,3},{3,5},{5,4},{6,6}};
    std::vector<std::pair<int,int>> T1 = {{4,0},{6,1}};
    std::vector<std::pair<int,int>> Ts0 = {{0,0},{5,0}};
    std::vector<std::pair<int,int>> Ts1 = {{0,5},{1,3},{3,4},{5,5}};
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
    emit(T0_minus, B0);
    emit({{4,2}}, W);
    emit(T1, B1);
    emit(Ts0, s0);
    emit(Ts1, s1);
    emit(Ts2, s2);
    emit(Ts3, s3);
    int total = 7*(int)B0.size() + (int)W.size() + 2*(int)B1.size() + 2*(int)s0.size() + 4*(int)s1.size() + 3*(int)s2.size() + 2*(int)s3.size();
    std::cout << "WROTE d=7 witness " << path << " M=" << total
              << " (k=" << s1.size() << ", |B0|=" << B0.size() << ", |B1|=" << B1.size() << ", |s3|=" << s3.size() << ")\n" << std::flush;
}

// Strict independent-set (e == 0) ruin-and-recreate minimizing bhits in `both`!
// Also allows a vertex swap into `both`? No, strictly penalizes `both` and refills preferring !both!
int solve_avoid_both_indep(std::vector<int>& w, const std::array<uint8_t, N>& both,
                           std::mt19937_64& rng, long long max_steps, int allow_bhit_walk = 1) {
    int M = (int)w.size();
    std::array<int16_t, N> cov; cov.fill(0);
    for (int v : w) for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++;
    int bhits = 0;
    for (int v : w) bhits += both[v];
    int best_b = bhits;
    std::vector<int> best_w = w;

    std::vector<int> cand;
    std::vector<int> bad_idxs;
    std::vector<int> free_good, free_bad;
    std::vector<int> removed;

    for (long long step = 0; step < max_steps; ++step) {
        if (bhits == 0) {
            std::cout << "  SOLVED (e=0, b=0) at step=" << step << "!\n" << std::flush;
            return 0;
        }
        // Build removal set: pick 0..all bad vertices + r_extra neighbors
        removed.clear();
        std::array<int16_t, N> c2 = cov;
        bad_idxs.clear();
        for (int i = 0; i < M; ++i) if (both[w[i]]) bad_idxs.push_back(i);

        std::array<uint8_t, 512> used; used.fill(0);
        int n_drop_bad = (bad_idxs.empty()) ? 0 : (1 + (int)(rng() % std::min((int)bad_idxs.size(), 4)));
        for (int t = 0; t < n_drop_bad; ++t) {
            int j = t + (int)(rng() % ((int)bad_idxs.size() - t));
            std::swap(bad_idxs[t], bad_idxs[j]);
            int idx = bad_idxs[t];
            used[idx] = 1;
            removed.push_back(idx);
        }
        // Center near one of the dropped bad vertices (or random vertex if exploring)
        int center = w[removed.empty() ? (rng() % M) : removed[rng() % removed.size()]];
        int r_extra = 2 + (int)(rng() % 5); // 2..6 extra nearby vertices
        std::vector<std::pair<int,int>> near;
        near.reserve(M);
        for (int i = 0; i < M; ++i) {
            if (used[i]) continue;
            int v = w[i];
            int d1 = 0;
            for (int j = 0; j < D; ++j) {
                int dd = std::abs(COORD[v][j] - COORD[center][j]);
                if (dd > 3) dd = Q - dd;
                d1 += dd;
            }
            near.push_back({d1 + (int)(rng() % 2), i});
        }
        if ((int)near.size() > r_extra) std::nth_element(near.begin(), near.begin() + r_extra, near.end());
        for (int t = 0; t < std::min(r_extra, (int)near.size()); ++t) {
            removed.push_back(near[t].second);
        }
        int r = (int)removed.size();
        for (int idx : removed) {
            int v = w[idx];
            for (int k = 0; k < DEG; ++k) c2[NB[v][k]]--;
        }
        // Collect free vertices split into !both (good) and both (bad)
        free_good.clear(); free_bad.clear();
        for (int x = 0; x < N; ++x) {
            if (c2[x] == 0) {
                if (both[x]) free_bad.push_back(x);
                else free_good.push_back(x);
            }
        }
        if ((int)(free_good.size() + free_bad.size()) < r) continue;

        // First try PURE good refill (strictly !both)
        bool found = false;
        std::vector<int> chosen;
        int cur_rem_b = 0;
        for (int idx : removed) cur_rem_b += both[w[idx]];
        int max_add_b = allow_bhit_walk ? (cur_rem_b + ((rng() % 8 == 0) ? 1 : 0)) : (cur_rem_b - 1);
        if (max_add_b < 0) max_add_b = 0;

        for (int tr = 0; tr < 16; ++tr) {
            chosen.clear();
            // Shuffle free_good
            for (int i = (int)free_good.size() - 1; i > 0; --i) std::swap(free_good[i], free_good[rng() % (i + 1)]);
            for (int x : free_good) {
                bool ok = true;
                for (int c : chosen) if (adj5(x, c)) { ok = false; break; }
                if (ok) { chosen.push_back(x); if ((int)chosen.size() == r) break; }
            }
            if ((int)chosen.size() == r) { found = true; break; }
            // Allow at most max_add_b from free_bad if needed to walk!
            if (max_add_b > 0 && !free_bad.empty() && tr >= 8) {
                for (int i = (int)free_bad.size() - 1; i > 0; --i) std::swap(free_bad[i], free_bad[rng() % (i + 1)]);
                int added_b = 0;
                for (int x : free_bad) {
                    if (added_b >= max_add_b) break;
                    bool ok = true;
                    for (int c : chosen) if (adj5(x, c)) { ok = false; break; }
                    if (ok) { chosen.push_back(x); ++added_b; if ((int)chosen.size() == r) break; }
                }
                if ((int)chosen.size() == r) { found = true; break; }
            }
        }
        if (!found) continue;

        int new_b = bhits;
        for (int idx : removed) new_b -= both[w[idx]];
        for (int x : chosen) new_b += both[x];

        if (new_b <= bhits || (allow_bhit_walk && new_b <= best_b + 3 && (rng() % 5) == 0)) {
            for (int t = 0; t < r; ++t) {
                int idx = removed[t];
                int old_v = w[idx];
                int nv = chosen[t];
                for (int k = 0; k < DEG; ++k) cov[NB[old_v][k]]--;
                for (int k = 0; k < DEG; ++k) cov[NB[nv][k]]++;
                w[idx] = nv;
            }
            bhits = new_b;
            if (bhits < best_b) {
                best_b = bhits;
                best_w = w;
                std::cout << "  step=" << step << " NEW BEST b=" << best_b << " (e=0!)\n" << std::flush;
            }
        }
        if (step > 0 && step % 5000 == 0) {
            std::cout << "  [indep_repair] step=" << step << " cur_b=" << bhits << " best_b=" << best_b << "\n" << std::flush;
            if (bhits > best_b + 3) {
                w = best_w; bhits = best_b;
                cov.fill(0);
                for (int v : w) for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++;
            }
        }
    }
    w = best_w;
    return best_b;
}

// Mode: solve_splitter <W_primary> <W_init> <seed> <steps> <out_d7>
// Tests top-4 bipartite splits (choosing best shift of W_init for each!)
int cmd_solve_splitter(const std::string& w_path, const std::string& winit_path,
                       uint64_t seed, long long steps, const std::string& out_d7) {
    auto W = load_w5(w_path);
    auto Winit = load_w5(winit_path);
    std::array<int16_t, N> cov;
    auto pairs = get_swaps(W, cov);
    int m = (int)pairs.size();
    std::cout << "Loaded W (M=" << W.size() << "), swappable pairs m=" << m << "\n" << std::flush;

    // Build maximal compatible subset of pairs using first alt (if any cross/odd conflict, greedily prune)
    std::vector<std::pair<int,int>> uv;
    std::vector<uint8_t> keep(m, 1);
    for (int i = 0; i < m; ++i)
        for (int j = i + 1; j < m; ++j)
            if (adj5(pairs[i].u, pairs[j].alts[0]) || adj5(pairs[j].u, pairs[i].alts[0])) keep[j] = 0;
    for (int i = 0; i < m; ++i) if (keep[i]) uv.push_back({pairs[i].u, pairs[i].alts[0]});
    m = (int)uv.size();
    // Build alt-alt conflict graph and 2-color components (drop any odd-cycle vertex greedily)
    std::vector<std::vector<int>> g(m);
    for (int i = 0; i < m; ++i)
        for (int j = i + 1; j < m; ++j)
            if (adj5(uv[i].second, uv[j].second)) { g[i].push_back(j); g[j].push_back(i); }
    std::vector<int> comp(m, -1), ccol(m, -1);
    std::vector<uint8_t> alive(m, 1);
    int ncomp = 0;
    for (int s = 0; s < m; ++s) {
        if (comp[s] != -1) continue;
        comp[s] = ncomp; ccol[s] = 0;
        std::vector<int> stk = {s};
        while (!stk.empty()) {
            int x = stk.back(); stk.pop_back();
            for (int y : g[x]) {
                if (!alive[y]) continue;
                if (comp[y] == -1) { comp[y] = ncomp; ccol[y] = 1 - ccol[x]; stk.push_back(y); }
                else if (comp[y] == ncomp && ccol[y] == ccol[x]) { alive[y] = 0; }
            }
        }
        ++ncomp;
    }
    std::vector<std::pair<int,int>> uv2;
    std::vector<int> comp2, ccol2;
    for (int i = 0; i < m; ++i) if (alive[i]) { uv2.push_back(uv[i]); comp2.push_back(comp[i]); ccol2.push_back(ccol[i]); }
    uv = uv2; comp = comp2; ccol = ccol2; m = (int)uv.size();
    // Re-index comps 0..K-1
    std::vector<int> cmap(ncomp, -1); int K = 0;
    for (int& c : comp) { if (cmap[c] == -1) cmap[c] = K++; c = cmap[c]; }
    std::cout << "Compatible bipartite pairs k_eff=" << m << ", comps=" << K << "\n" << std::flush;

    // Bitsets for |both|
    auto mk_bits = [&](int v) {
        std::array<uint64_t, WORDS> bs; bs.fill(0);
        for (int k = 0; k < DEG; ++k) { int y = NB[v][k]; bs[y >> 6] |= (1ULL << (y & 63)); }
        return bs;
    };
    std::vector<std::array<uint64_t, WORDS>> cu(m), cv(m);
    for (int i = 0; i < m; ++i) { cu[i] = mk_bits(uv[i].first); cv[i] = mk_bits(uv[i].second); }

    std::mt19937_64 rng(seed);
    struct SplitInfo { int bsz; int min_hit; std::array<int, D> shift; uint64_t mask; std::array<uint8_t, N> both; };
    std::vector<SplitInfo> cands;
    int trials = (K <= 10) ? (1 << (K - 1)) : 512;
    for (int t = 0; t < trials; ++t) {
        uint64_t mask = (K <= 10) ? (uint64_t)t : rng();
        std::array<uint64_t, WORDS> m0, m2; m0.fill(0); m2.fill(0);
        for (int i = 0; i < m; ++i) {
            int flip = (int)((mask >> comp[i]) & 1ULL) ^ ccol[i];
            const auto& a0 = flip ? cv[i] : cu[i];
            const auto& a2 = flip ? cu[i] : cv[i];
            for (int w = 0; w < WORDS; ++w) { m0[w] |= a0[w]; m2[w] |= a2[w]; }
        }
        int sz = 0;
        for (int w = 0; w < WORDS; ++w) sz += __builtin_popcountll(m0[w] & m2[w]);
        if (cands.size() < 8 || sz < cands.back().bsz) {
            SplitInfo si; si.bsz = sz; si.mask = mask; si.min_hit = 9999; si.shift = {0,0,0,0,0};
            for (int x = 0; x < N; ++x) si.both[x] = (uint8_t)(((m0[x >> 6] & m2[x >> 6]) >> (x & 63)) & 1ULL);
            cands.push_back(std::move(si));
            std::sort(cands.begin(), cands.end(), [](const SplitInfo& a, const SplitInfo& b){ return a.bsz < b.bsz; });
            if (cands.size() > 8) cands.pop_back();
        }
    }
    // Score top-8 splits by min shift overlap with Winit!
    for (auto& si : cands) {
        for (int sx = 0; sx < N; ++sx) {
            auto sc = COORD[sx];
            int hit = 0;
            for (int v : Winit) {
                int y = 0;
                for (int i = 0; i < D; ++i) y = y * Q + ((COORD[v][i] + sc[i]) % Q);
                hit += si.both[y];
                if (hit >= si.min_hit) break;
            }
            if (hit < si.min_hit) { si.min_hit = hit; si.shift = sc; if (hit == 0) break; }
        }
        std::cout << "  split |both|=" << si.bsz << " min_hit(Winit+t)=" << si.min_hit << "\n" << std::flush;
    }
    std::sort(cands.begin(), cands.end(), [](const SplitInfo& a, const SplitInfo& b){
        if (a.min_hit != b.min_hit) return a.min_hit < b.min_hit;
        return a.bsz < b.bsz;
    });

    // Try solving top-4 splits!
    std::vector<int> s1;
    for (auto& p : uv) s1.push_back(p.first);
    for (int ci = 0; ci < std::min((int)cands.size(), 4); ++ci) {
        auto& si = cands[ci];
        std::cout << "Trying split #" << ci << " (|both|=" << si.bsz << ", start_b=" << si.min_hit << ")\n" << std::flush;
        std::vector<int> Wp(Winit.size());
        for (size_t idx = 0; idx < Winit.size(); ++idx) {
            std::array<int, D> nc;
            for (int i = 0; i < D; ++i) nc[i] = (COORD[Winit[idx]][i] + si.shift[i]) % Q;
            Wp[idx] = encode(nc);
        }
        int rem = solve_avoid_both_indep(Wp, si.both, rng, steps, 1);
        if (rem == 0) {
            std::vector<int> s0, s2;
            for (int i = 0; i < m; ++i) {
                int flip = (int)((si.mask >> comp[i]) & 1ULL) ^ ccol[i];
                s0.push_back(flip ? uv[i].second : uv[i].first);
                s2.push_back(flip ? uv[i].first : uv[i].second);
            }
            write_d7_witness(out_d7, W, Wp, s0, s1, s2);
            return 0;
        }
    }
    return 2;
}

// Mode: hunt_cool <seed.txt> <rng_seed> <steps> <T> <out_w5.txt>
int cmd_hunt_cool(const std::string& seed_path, uint64_t rng_seed, long long steps, double T0, const std::string& out_w5) {
    auto w = load_w5(seed_path);
    std::mt19937_64 rng(rng_seed);
    std::array<int16_t, N> cov; cov.fill(0);
    for (int v : w) for (int k = 0; k < DEG; ++k) cov[NB[v][k]]++;
    int cur_k = count_swaps(w, cov);
    int best_k = cur_k;
    std::vector<int> best_w = w;
    std::cout << "hunt_cool start k=" << cur_k << " T=" << T0 << "\n" << std::flush;

    std::vector<int> free_v, removed, chosen;
    std::vector<std::pair<int,int>> near;
    long long acc = 0;
    for (long long step = 0; step < steps; ++step) {
        double T = T0;
        if ((rng() % 4) == 0 && cur_k > 0) {
            // Fast 1-for-1 move on a random swappable vertex
            auto swaps = get_swaps(w, cov);
            if (swaps.empty()) continue;
            auto& p = swaps[rng() % swaps.size()];
            int nv = p.alts[rng() % p.alts.size()];
            int ov = p.u;
            std::array<int16_t, N> c_new = cov;
            for (int k = 0; k < DEG; ++k) c_new[NB[ov][k]]--;
            for (int k = 0; k < DEG; ++k) c_new[NB[nv][k]]++;
            int old_v_save = w[p.w_idx];
            w[p.w_idx] = nv;
            int nk = count_swaps(w, c_new);
            int dk = nk - cur_k;
            if (dk >= 0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((double)dk / T)) {
                cov = c_new; cur_k = nk; ++acc;
                if (cur_k > best_k) {
                    best_k = cur_k; best_w = w; save_w5(out_w5, best_w);
                    std::cout << "  step=" << step << " NEW BEST k=" << best_k << " acc=" << acc << "\n" << std::flush;
                }
            } else {
                w[p.w_idx] = old_v_save;
            }
            continue;
        }
        // Ruin-and-recreate r in 2..6
        int r = 2 + (int)(rng() % 5);
        std::array<int16_t, N> c2 = cov;
        removed.clear();
        int center = w[rng() % w.size()];
        if ((rng() % 2) == 0) {
            near.clear();
            for (int i = 0; i < (int)w.size(); ++i) {
                int v = w[i], d1 = 0;
                for (int j = 0; j < D; ++j) { int dd = std::abs(COORD[v][j] - COORD[center][j]); if (dd > 3) dd = Q - dd; d1 += dd; }
                near.push_back({d1 + (int)(rng() % 2), i});
            }
            std::nth_element(near.begin(), near.begin() + r, near.end());
            for (int t = 0; t < r; ++t) removed.push_back(near[t].second);
        } else {
            std::array<uint8_t, 512> used; used.fill(0);
            while ((int)removed.size() < r) {
                int idx = (int)(rng() % w.size());
                if (!used[idx]) { used[idx] = 1; removed.push_back(idx); }
            }
        }
        for (int idx : removed) { int v = w[idx]; for (int k = 0; k < DEG; ++k) c2[NB[v][k]]--; }
        free_v.clear();
        for (int x = 0; x < N; ++x) if (c2[x] == 0) free_v.push_back(x);
        if ((int)free_v.size() < r) continue;
        bool ok_fill = false;
        for (int tr = 0; tr < 6; ++tr) {
            chosen.clear();
            for (int i = (int)free_v.size() - 1; i > 0; --i) std::swap(free_v[i], free_v[rng() % (i + 1)]);
            for (int x : free_v) {
                bool ok = true;
                for (int c : chosen) if (adj5(x, c)) { ok = false; break; }
                if (ok) { chosen.push_back(x); if ((int)chosen.size() == r) break; }
            }
            if ((int)chosen.size() == r) { ok_fill = true; break; }
        }
        if (!ok_fill) continue;
        std::array<int16_t, N> c_new = c2;
        std::vector<int> saved(r);
        for (int t = 0; t < r; ++t) {
            saved[t] = w[removed[t]];
            w[removed[t]] = chosen[t];
            for (int k = 0; k < DEG; ++k) c_new[NB[chosen[t]][k]]++;
        }
        int nk = count_swaps(w, c_new);
        int dk = nk - cur_k;
        if (dk >= 0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((double)dk / T)) {
            cov = c_new; cur_k = nk; ++acc;
            if (cur_k > best_k) {
                best_k = cur_k; best_w = w; save_w5(out_w5, best_w);
                std::cout << "  step=" << step << " NEW BEST k=" << best_k << " acc=" << acc << "\n" << std::flush;
            }
        } else {
            for (int t = 0; t < r; ++t) w[removed[t]] = saved[t];
        }
        if (step > 0 && step % 5000 == 0) {
            std::cout << "  [hunt_cool] step=" << step << " cur_k=" << cur_k << " best_k=" << best_k << " acc=" << acc << "\n" << std::flush;
        }
    }
    save_w5(out_w5, best_w);
    std::cout << "DONE best_k=" << best_k << " acc=" << acc << "\n";
    return 0;
}

int main(int argc, char** argv) {
    init_graph();
    if (argc < 2) return 1;
    std::string mode = argv[1];
    if (mode == "solve_splitter" && argc >= 7) {
        return cmd_solve_splitter(argv[2], argv[3], std::stoull(argv[4]), std::stoll(argv[5]), argv[6]);
    }
    if (mode == "hunt_cool" && argc >= 7) {
        return cmd_hunt_cool(argv[2], std::stoull(argv[3]), std::stoll(argv[4]), std::stod(argv[5]), argv[6]);
    }
    return 1;
}
