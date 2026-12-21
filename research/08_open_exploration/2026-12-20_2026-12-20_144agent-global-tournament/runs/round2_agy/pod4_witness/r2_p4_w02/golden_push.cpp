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

struct SymMap {
    std::string name;
    std::array<int, N> fwd;
    std::array<int, N> inv;
};

SymMap build_sym(const std::string& name, std::array<int, D> perm, int sgn, std::array<int, D> sh) {
    SymMap sm; sm.name = name;
    for (int x = 0; x < N; ++x) {
        std::array<int, D> nc;
        for (int i = 0; i < D; ++i) {
            int val = COORD[x][perm[i]];
            if ((sgn >> i) & 1) val = (Q - val) % Q;
            nc[i] = (val + sh[i]) % Q;
        }
        int y = encode(nc);
        sm.fwd[x] = y;
        sm.inv[y] = x;
    }
    return sm;
}

inline std::array<uint64_t, WORDS> mk_bits(int v) {
    std::array<uint64_t, WORDS> bs; bs.fill(0);
    for (int k = 0; k < DEG; ++k) { int y = NB[v][k]; bs[y >> 6] |= (1ULL << (y & 63)); }
    return bs;
}

struct EvalRes {
    int k;
    int b;
    int M;
    int sym_idx;
    std::vector<int> s0, s1, s2;
    std::vector<int> hit_preimg; // preimages in W of vertices in S(W) ∩ both
    std::vector<int> hit_pairs;  // pair indices touching hits
    std::array<uint8_t, N> both;
};

EvalRes eval_single_sym(const std::vector<int>& W, const std::array<int16_t, N>& covW,
                        const std::vector<SymMap>& syms) {
    EvalRes res; res.k = 0; res.b = 999; res.M = 0; res.sym_idx = 0;
    std::vector<std::pair<int,int>> raw;
    for (int u : W) {
        for (int k = 0; k < DEG; ++k) {
            int y = NB[u][k];
            if (y != u && covW[y] == 1) { raw.push_back({u, y}); break; }
        }
    }
    int m = (int)raw.size();
    if (m == 0) return res;
    // Drop cross conflicts
    std::vector<uint8_t> alive(m, 1);
    for (int i = 0; i < m; ++i) if (alive[i])
        for (int j = i + 1; j < m; ++j) if (alive[j])
            if (adj5(raw[i].first, raw[j].second) || adj5(raw[j].first, raw[i].second)) alive[j] = 0;
    std::vector<std::vector<int>> g(m);
    for (int i = 0; i < m; ++i) if (alive[i])
        for (int j = i + 1; j < m; ++j) if (alive[j])
            if (adj5(raw[i].second, raw[j].second)) { g[i].push_back(j); g[j].push_back(i); }
    std::vector<int> tc(m, -1), tcol(m, -1); int nc = 0;
    for (int s = 0; s < m; ++s) {
        if (!alive[s] || tc[s] != -1) continue;
        tc[s] = nc; tcol[s] = 0; std::vector<int> stk = {s};
        while (!stk.empty()) {
            int x = stk.back(); stk.pop_back();
            for (int y : g[x]) {
                if (!alive[y]) continue;
                if (tc[y] == -1) { tc[y] = nc; tcol[y] = 1 - tcol[x]; stk.push_back(y); }
                else if (tc[y] == nc && tcol[y] == tcol[x]) alive[y] = 0;
            }
        }
        ++nc;
    }
    std::vector<std::pair<int,int>> uv;
    std::vector<int> comp, ccol;
    std::vector<int> cmap(nc, -1); int K = 0;
    for (int i = 0; i < m; ++i) {
        if (!alive[i]) continue;
        if (cmap[tc[i]] == -1) cmap[tc[i]] = K++;
        uv.push_back(raw[i]); comp.push_back(cmap[tc[i]]); ccol.push_back(tcol[i]);
    }
    int km = (int)uv.size();
    res.k = km;
    if (km == 0) return res;
    std::vector<std::array<uint64_t, WORDS>> cu(km), cv(km);
    for (int i = 0; i < km; ++i) { cu[i] = mk_bits(uv[i].first); cv[i] = mk_bits(uv[i].second); }

    std::vector<std::array<uint64_t, WORDS>> sym_bs(syms.size());
    for (size_t si = 0; si < syms.size(); ++si) {
        sym_bs[si].fill(0);
        for (int x : W) {
            int y = syms[si].fwd[x];
            sym_bs[si][y >> 6] |= (1ULL << (y & 63));
        }
    }

    int trials = (K <= 8) ? (1 << (K - 1)) : 64;
    for (int t = 0; t < trials; ++t) {
        uint64_t mask = (uint64_t)t;
        std::array<uint64_t, WORDS> m0, m2; m0.fill(0); m2.fill(0);
        for (int i = 0; i < km; ++i) {
            int fl = (int)((mask >> comp[i]) & 1ULL) ^ ccol[i];
            const auto& a0 = fl ? cv[i] : cu[i];
            const auto& a2 = fl ? cu[i] : cv[i];
            for (int w = 0; w < WORDS; ++w) { m0[w] |= a0[w]; m2[w] |= a2[w]; }
        }
        std::array<uint64_t, WORDS> both_w;
        for (int w = 0; w < WORDS; ++w) both_w[w] = m0[w] & m2[w];
        for (size_t si = 0; si < syms.size(); ++si) {
            int h = 0;
            for (int w = 0; w < WORDS; ++w) h += __builtin_popcountll(both_w[w] & sym_bs[si][w]);
            int M_val = 3670 + 2 * (km - h);
            if (M_val > res.M) {
                res.M = M_val; res.b = h; res.sym_idx = (int)si;
                res.s0.clear(); res.s1.clear(); res.s2.clear();
                for (int i = 0; i < km; ++i) {
                    res.s1.push_back(uv[i].first);
                    int fl = (int)((mask >> comp[i]) & 1ULL) ^ ccol[i];
                    res.s0.push_back(fl ? uv[i].second : uv[i].first);
                    res.s2.push_back(fl ? uv[i].first : uv[i].second);
                }
                for (int x = 0; x < N; ++x) res.both[x] = (uint8_t)((both_w[x>>6] >> (x&63)) & 1ULL);
                res.hit_preimg.clear();
                for (int x : W) {
                    int y = syms[si].fwd[x];
                    if (res.both[y]) res.hit_preimg.push_back(x);
                }
            }
        }
    }
    return res;
}

void write_d7(const std::string& path, const std::vector<int>& W, const SymMap& sm, const EvalRes& ev) {
    std::array<uint8_t, N> in_s1; in_s1.fill(0);
    for (int v : ev.s1) in_s1[v] = 1;
    std::vector<int> B0;
    for (int v : W) if (!in_s1[v]) B0.push_back(v);

    std::array<uint8_t, N> ns0; ns0.fill(0);
    for (int v : ev.s0) for (int k = 0; k < DEG; ++k) ns0[NB[v][k]] = 1;
    std::vector<int> B1, s3;
    int dropped = 0;
    for (int x : W) {
        int y = sm.fwd[x];
        if (ev.both[y]) { ++dropped; continue; }
        if (ns0[y]) s3.push_back(y);
        else B1.push_back(y);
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
    emit({{0,0},{5,0}}, ev.s0);
    emit({{0,5},{1,3},{3,4},{5,5}}, ev.s1);
    emit({{2,1},{2,6},{6,3}}, ev.s2);
    int total = 7*(int)B0.size() + (int)W.size() + 2*(int)B1.size() + 2*(int)s3.size()
              + 2*(int)ev.s0.size() + 4*(int)ev.s1.size() + 3*(int)ev.s2.size();
    std::cout << "*** WROTE d=7 " << path << " M=" << total << " (k=" << ev.k << ", b=" << ev.b << ", dropped=" << dropped << ", sym=" << sm.name << ") ***\n" << std::flush;
}

int main(int argc, char** argv) {
    init_graph();
    if (argc < 5) {
        std::cerr << "usage: golden_push <seed_w5> <rng_seed> <steps> <out_d7>\n";
        return 1;
    }
    auto W = load_w5(argv[1]);
    uint64_t seed = std::stoull(argv[2]);
    long long steps = std::stoll(argv[3]);
    std::string out_d7 = argv[4];
    std::mt19937_64 rng(seed);

    std::vector<SymMap> syms;
    syms.push_back(build_sym("S2*", {1,3,0,2,4}, 9,  {2,0,0,2,0}));
    syms.push_back(build_sym("S*",  {0,2,4,1,3}, 13, {4,5,4,0,2}));

    std::array<int16_t, N> covW; covW.fill(0);
    for (int v : W) for (int k = 0; k < DEG; ++k) covW[NB[v][k]]++;

    auto cur = eval_single_sym(W, covW, syms);
    int best_M = cur.M;
    std::vector<int> best_W = W;
    std::cout << "START M=" << cur.M << " (k=" << cur.k << ", b=" << cur.b << ", sym=" << syms[cur.sym_idx].name << ")\n" << std::flush;
    if (best_M >= 3688) write_d7(out_d7, W, syms[cur.sym_idx], cur);

    std::vector<int> cand, removed, free_v, chosen;
    std::array<int16_t, N> c_new;
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double T = 1.1;

    for (long long step = 0; step < steps; ++step) {
        if ((step & 0x3FF) == 0 && step > 0) {
            T = 0.4 + 0.9 * std::pow(0.5, (double)(step % 15000) / 4000.0);
        }
        int r = 2 + (int)(rng() % 5); // 2..6
        removed.clear();
        std::array<uint8_t, 512> used; used.fill(0);
        // 50% target a hit preimage! 50% random center!
        int center = -1;
        if (!cur.hit_preimg.empty() && (rng() % 2) == 0) {
            int hv = cur.hit_preimg[rng() % cur.hit_preimg.size()];
            for (int i = 0; i < (int)W.size(); ++i) if (W[i] == hv) { removed.push_back(i); used[i] = 1; center = hv; break; }
        }
        if (center < 0) center = W[rng() % W.size()];
        if ((rng() % 3) != 0) {
            std::vector<std::pair<int,int>> near; near.reserve(W.size());
            for (int i = 0; i < (int)W.size(); ++i) {
                if (used[i]) continue;
                int v = W[i], d1 = 0;
                for (int j = 0; j < D; ++j) { int dd = std::abs(COORD[v][j] - COORD[center][j]); if (dd > 3) dd = Q - dd; d1 += dd; }
                near.push_back({d1 + (int)(rng() % 2), i});
            }
            int need = r - (int)removed.size();
            if (need > 0) {
                std::nth_element(near.begin(), near.begin() + need, near.end());
                for (int t = 0; t < need; ++t) removed.push_back(near[t].second);
            }
        } else {
            while ((int)removed.size() < r) {
                int idx = (int)(rng() % W.size());
                if (!used[idx]) { used[idx] = 1; removed.push_back(idx); }
            }
        }
        std::array<int16_t, N> c2 = covW;
        for (int idx : removed) { int v = W[idx]; for (int k = 0; k < DEG; ++k) c2[NB[v][k]]--; }
        free_v.clear();
        for (int x = 0; x < N; ++x) if (c2[x] == 0) free_v.push_back(x);
        if ((int)free_v.size() < r) continue;
        bool ok_fill = false;
        for (int tr = 0; tr < 8; ++tr) {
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
        cand = W; c_new = c2;
        for (int t = 0; t < r; ++t) {
            cand[removed[t]] = chosen[t];
            for (int k = 0; k < DEG; ++k) c_new[NB[chosen[t]][k]]++;
        }
        auto ev = eval_single_sym(cand, c_new, syms);
        int dM = ev.M - cur.M;
        if (dM >= 0 || u01(rng) < std::exp((double)dM / T)) {
            W = cand; covW = c_new; cur = ev;
            if (cur.M > best_M) {
                best_M = cur.M; best_W = W;
                std::cout << "  step=" << step << " *** NEW RECORD M=" << best_M << " (k=" << cur.k << ", b=" << cur.b << ", sym=" << syms[cur.sym_idx].name << ") ***\n" << std::flush;
                if (best_M >= 3687) write_d7(out_d7, W, syms[cur.sym_idx], cur);
            }
        }
        if (step > 0 && step % 5000 == 0) {
            std::cout << "  [golden] step=" << step << " cur_M=" << cur.M << " (k=" << cur.k << ",b=" << cur.b << ") best_M=" << best_M << "\n" << std::flush;
            if (cur.M < best_M - 10) {
                W = best_W; covW.fill(0);
                for (int v : W) for (int k = 0; k < DEG; ++k) covW[NB[v][k]]++;
                cur = eval_single_sym(W, covW, syms);
            }
        }
    }
    std::cout << "DONE best_M=" << best_M << "\n";
    return 0;
}
