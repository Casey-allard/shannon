#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

static constexpr int D = 6;
static constexpr int K = 7;
static constexpr int N = 117649;
static constexpr int DEG = 728;

static int POW7[D];
static uint8_t coords[N][D];
static uint8_t dist_adj[K][K];
static int8_t adj_coord[K][3];

void init_globals() {
    POW7[0] = 1;
    for (int i = 1; i < D; ++i) POW7[i] = POW7[i - 1] * K;
    for (int a = 0; a < K; ++a) {
        adj_coord[a][0] = static_cast<int8_t>((a + K - 1) % K);
        adj_coord[a][1] = static_cast<int8_t>(a);
        adj_coord[a][2] = static_cast<int8_t>((a + 1) % K);
        for (int b = 0; b < K; ++b) {
            int d = a > b ? a - b : b - a;
            dist_adj[a][b] = (d <= 1 || d == 6) ? 1 : 0;
        }
    }
    for (int v = 0; v < N; ++v) {
        int x = v;
        for (int i = 0; i < D; ++i) {
            coords[v][i] = static_cast<uint8_t>(x % K);
            x /= K;
        }
    }
}

inline bool is_adj(int a, int b) {
    if (a == b) return false;
    const uint8_t* ca = coords[a];
    const uint8_t* cb = coords[b];
    return dist_adj[ca[0]][cb[0]] & dist_adj[ca[1]][cb[1]] &
           dist_adj[ca[2]][cb[2]] & dist_adj[ca[3]][cb[3]] &
           dist_adj[ca[4]][cb[4]] & dist_adj[ca[5]][cb[5]];
}

template <typename Fn>
inline void for_each_nbr(int v, Fn&& fn) {
    const uint8_t* cv = coords[v];
    const int8_t* a0 = adj_coord[cv[0]];
    const int8_t* a1 = adj_coord[cv[1]];
    const int8_t* a2 = adj_coord[cv[2]];
    const int8_t* a3 = adj_coord[cv[3]];
    const int8_t* a4 = adj_coord[cv[4]];
    const int8_t* a5 = adj_coord[cv[5]];
    for (int i5 = 0; i5 < 3; ++i5) {
        int b5 = a5[i5] * 16807;
        for (int i4 = 0; i4 < 3; ++i4) {
            int b4 = b5 + a4[i4] * 2401;
            for (int i3 = 0; i3 < 3; ++i3) {
                int b3 = b4 + a3[i3] * 343;
                for (int i2 = 0; i2 < 3; ++i2) {
                    int b2 = b3 + a2[i2] * 49;
                    for (int i1 = 0; i1 < 3; ++i1) {
                        int b1 = b2 + a1[i1] * 7;
                        for (int i0 = 0; i0 < 3; ++i0) {
                            int nb = b1 + a0[i0];
                            if (nb != v) fn(nb);
                        }
                    }
                }
            }
        }
    }
}

std::vector<int> load_code(const std::string& path) {
    std::ifstream in(path);
    std::vector<int> pts;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        for (char& ch : line) if (ch == ',') ch = ' ';
        std::istringstream iss(line);
        int v = 0, c, k = 0;
        while (iss >> c) v += c * POW7[k++];
        if (k == D) pts.push_back(v);
    }
    std::sort(pts.begin(), pts.end());
    return pts;
}

void save_code(const std::string& path, const std::vector<int>& pts, const std::string& header) {
    std::ofstream out(path);
    out << "# " << header << "\n";
    for (int v : pts)
        for (int i = 0; i < D; ++i)
            out << (int)coords[v][i] << (i + 1 < D ? " " : "\n");
}

bool has_is(const int* cands, int n, int need, int start) {
    if (need <= 0) return true;
    if (n - start < need) return false;
    if (need == 1) return true;
    if (need == 2) {
        for (int i = start; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (!is_adj(cands[i], cands[j])) return true;
        return false;
    }
    int next_c[256];
    for (int i = start; i < n - need + 1; ++i) {
        int vi = cands[i], m = 0;
        for (int j = i + 1; j < n; ++j)
            if (!is_adj(vi, cands[j]) && m < 256) next_c[m++] = cands[j];
        if (m >= need - 1 && has_is(next_c, m, need - 1, 0)) return true;
    }
    return false;
}

inline uint64_t pack2(int a, int b) { return ((uint64_t)a << 16) | (uint64_t)b; }
inline uint64_t pack3(int a, int b, int c) { return ((uint64_t)a << 32) | ((uint64_t)b << 16) | (uint64_t)c; }

// Quick exact check of 0-1, 1-2, 2-3, 3-4 on a candidate M-code
struct Rigidity {
    int f0 = 0, imp12 = 0, imp23 = 0, imp34 = 0;
    int f1 = 0, f2 = 0, f3 = 0;
    int triples_checked = 0;
};

Rigidity check_rigidity_34(const std::vector<int>& pts) {
    Rigidity r;
    int M = (int)pts.size();
    std::vector<int> idx_of(N, -1);
    for (int i = 0; i < M; ++i) idx_of[pts[i]] = i;
    std::vector<uint8_t> cc(N, 0), in_I(N, 0);
    for (int u : pts) {
        in_I[u] = 1;
        for_each_nbr(u, [&](int nb) { cc[nb]++; });
    }
    std::vector<std::vector<int>> F1(M);
    std::unordered_map<uint64_t, std::vector<int>> F2, F3;
    std::vector<std::vector<int>> f2n(M);
    for (int v = 0; v < N; ++v) {
        if (in_I[v]) continue;
        int c = cc[v];
        if (c == 0) ++r.f0;
        else if (c == 1) {
            ++r.f1;
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) F1[idx_of[nb]].push_back(v); });
        } else if (c == 2) {
            ++r.f2;
            int ids[2], k = 0;
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) ids[k++] = idx_of[nb]; });
            if (ids[0] > ids[1]) std::swap(ids[0], ids[1]);
            auto& vec = F2[pack2(ids[0], ids[1])];
            if (vec.empty()) { f2n[ids[0]].push_back(ids[1]); f2n[ids[1]].push_back(ids[0]); }
            vec.push_back(v);
        } else if (c == 3) {
            ++r.f3;
            int ids[3], k = 0;
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) ids[k++] = idx_of[nb]; });
            std::sort(ids, ids + 3);
            F3[pack3(ids[0], ids[1], ids[2])].push_back(v);
        }
    }
    for (int u = 0; u < M; ++u)
        if ((int)F1[u].size() >= 2 && has_is(F1[u].data(), (int)F1[u].size(), 2, 0)) ++r.imp12;

    std::vector<int> buf;
    for (const auto& kv : F2) {
        int u = (int)(kv.first >> 16), v = (int)(kv.first & 0xffff);
        buf.clear();
        buf.insert(buf.end(), F1[u].begin(), F1[u].end());
        buf.insert(buf.end(), F1[v].begin(), F1[v].end());
        buf.insert(buf.end(), kv.second.begin(), kv.second.end());
        if ((int)buf.size() >= 3 && has_is(buf.data(), (int)buf.size(), 3, 0)) ++r.imp23;
    }

    std::vector<uint64_t> triples;
    triples.reserve(F3.size() + 8000);
    for (const auto& kv : F3) triples.push_back(kv.first);
    for (int u = 0; u < M; ++u) {
        const auto& nb = f2n[u];
        for (size_t i = 0; i < nb.size(); ++i)
            for (size_t j = i + 1; j < nb.size(); ++j) {
                int t[3] = {u, nb[i], nb[j]};
                std::sort(t, t + 3);
                triples.push_back(pack3(t[0], t[1], t[2]));
            }
    }
    std::sort(triples.begin(), triples.end());
    triples.erase(std::unique(triples.begin(), triples.end()), triples.end());
    for (uint64_t key : triples) {
        int u = (int)((key >> 32) & 0xffff), v = (int)((key >> 16) & 0xffff), w = (int)(key & 0xffff);
        auto iuv = F2.find(pack2(u, v)), iuw = F2.find(pack2(u, w)), ivw = F2.find(pack2(v, w)), i3 = F3.find(key);
        int tot = (int)F1[u].size() + (int)F1[v].size() + (int)F1[w].size()
                + (iuv != F2.end() ? (int)iuv->second.size() : 0)
                + (iuw != F2.end() ? (int)iuw->second.size() : 0)
                + (ivw != F2.end() ? (int)ivw->second.size() : 0)
                + (i3 != F3.end() ? (int)i3->second.size() : 0);
        if (tot < 4) continue;
        ++r.triples_checked;
        buf.clear();
        buf.insert(buf.end(), F1[u].begin(), F1[u].end());
        buf.insert(buf.end(), F1[v].begin(), F1[v].end());
        buf.insert(buf.end(), F1[w].begin(), F1[w].end());
        if (iuv != F2.end()) buf.insert(buf.end(), iuv->second.begin(), iuv->second.end());
        if (iuw != F2.end()) buf.insert(buf.end(), iuw->second.begin(), iuw->second.end());
        if (ivw != F2.end()) buf.insert(buf.end(), ivw->second.begin(), ivw->second.end());
        if (i3 != F3.end()) buf.insert(buf.end(), i3->second.begin(), i3->second.end());
        if (has_is(buf.data(), (int)buf.size(), 4, 0)) ++r.imp34;
    }
    return r;
}

// Fast exact 4-out/5-in check on connected 4-tuples (only for codes already 0..3 rigid)
struct FourOutResult {
    long long quads_enumerated = 0;
    long long quads_checked = 0;
    int max_c4 = 0;
    int imp_4_5 = 0;
    bool hit_limit = false;
};

FourOutResult check_4_5(const std::vector<int>& pts, long long max_quads = 10000000LL) {
    FourOutResult res;
    int M = (int)pts.size();
    std::vector<int> idx_of(N, -1);
    for (int i = 0; i < M; ++i) idx_of[pts[i]] = i;
    std::vector<uint8_t> cc(N, 0), in_I(N, 0);
    for (int u : pts) { in_I[u] = 1; for_each_nbr(u, [&](int nb) { cc[nb]++; }); }

    // Hyperedge adjacency: connect u, v if they share an F2, F3, or F4 vertex
    std::vector<std::vector<int>> F1(M);
    std::unordered_map<uint64_t, std::vector<int>> F2, F3;
    std::vector<std::vector<int>> adj_h(M);
    // Track F4 via flat sorted list of (a,b,c,d,v)
    struct F4Rec { uint16_t a, b, c, d; int v; };
    std::vector<F4Rec> F4;
    F4.reserve(16384);

    for (int v = 0; v < N; ++v) {
        if (in_I[v]) continue;
        int c = cc[v];
        if (c == 1) {
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) F1[idx_of[nb]].push_back(v); });
        } else if (c == 2) {
            int ids[2], k = 0;
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) ids[k++] = idx_of[nb]; });
            if (ids[0] > ids[1]) std::swap(ids[0], ids[1]);
            F2[pack2(ids[0], ids[1])].push_back(v);
            adj_h[ids[0]].push_back(ids[1]); adj_h[ids[1]].push_back(ids[0]);
        } else if (c == 3) {
            int ids[3], k = 0;
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) ids[k++] = idx_of[nb]; });
            std::sort(ids, ids + 3);
            F3[pack3(ids[0], ids[1], ids[2])].push_back(v);
            for (int i = 0; i < 3; ++i)
                for (int j = i + 1; j < 3; ++j) { adj_h[ids[i]].push_back(ids[j]); adj_h[ids[j]].push_back(ids[i]); }
        } else if (c == 4) {
            int ids[4], k = 0;
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) ids[k++] = idx_of[nb]; });
            std::sort(ids, ids + 4);
            F4.push_back({(uint16_t)ids[0], (uint16_t)ids[1], (uint16_t)ids[2], (uint16_t)ids[3], v});
            for (int i = 0; i < 4; ++i)
                for (int j = i + 1; j < 4; ++j) { adj_h[ids[i]].push_back(ids[j]); adj_h[ids[j]].push_back(ids[i]); }
        }
    }
    // Check ONLY F4-supported quads + 3-edge trees? Notice F4 itself gives the direct 4-coupling quads!
    // And for full exactness, we also check connected 4-subsets in adj_h (if small enough — count first!)
    std::vector<std::vector<int>> adj_f2(M);
    for (const auto& kv : F2) {
        int u = (int)(kv.first >> 16), v = (int)(kv.first & 0xffff);
        adj_f2[u].push_back(v); adj_f2[v].push_back(u);
    }
    // Deduplicate adj_h
    for (int i = 0; i < M; ++i) {
        std::sort(adj_h[i].begin(), adj_h[i].end());
        adj_h[i].erase(std::unique(adj_h[i].begin(), adj_h[i].end()), adj_h[i].end());
    }

    // First: check EVERY quad directly present in F4 (100% of F4 vertices!)
    std::sort(F4.begin(), F4.end(), [](const F4Rec& x, const F4Rec& y) {
        if (x.a != y.a) return x.a < y.a;
        if (x.b != y.b) return x.b < y.b;
        if (x.c != y.c) return x.c < y.c;
        return x.d < y.d;
    });
    std::vector<int> buf;
    auto eval_quad = [&](int a, int b, int c, int d, const int* f4v, int nf4) {
        buf.clear();
        for (int u : {a, b, c, d}) buf.insert(buf.end(), F1[u].begin(), F1[u].end());
        int q[4] = {a, b, c, d};
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j) {
                auto it = F2.find(pack2(q[i], q[j]));
                if (it != F2.end()) buf.insert(buf.end(), it->second.begin(), it->second.end());
            }
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j)
                for (int k = j + 1; k < 4; ++k) {
                    auto it = F3.find(pack3(q[i], q[j], q[k]));
                    if (it != F3.end()) buf.insert(buf.end(), it->second.begin(), it->second.end());
                }
        for (int i = 0; i < nf4; ++i) buf.push_back(f4v[i]);
        if ((int)buf.size() < 5) return;
        if ((int)buf.size() > res.max_c4) res.max_c4 = (int)buf.size();
        ++res.quads_checked;
        if (has_is(buf.data(), (int)buf.size(), 5, 0)) ++res.imp_4_5;
    };

    for (size_t i = 0; i < F4.size(); ) {
        size_t j = i;
        int f4v[64], nf4 = 0;
        while (j < F4.size() && F4[j].a == F4[i].a && F4[j].b == F4[i].b && F4[j].c == F4[i].c && F4[j].d == F4[i].d) {
            if (nf4 < 64) f4v[nf4++] = F4[j].v;
            ++j;
        }
        ++res.quads_enumerated;
        eval_quad(F4[i].a, F4[i].b, F4[i].c, F4[i].d, f4v, nf4);
        i = j;
    }

    // Second: check ALL connected 4-subsets in the F2-graph + F3-graph! (Use exact F2+F3 connectivity, skip F4 since already checked)
    // A connected 4-vertex hypergraph with edge sizes 2,3 and no size-4 edge is a connected 4-subset in the 2-section of F2 ∪ F3!
    // (Wait: if max_quads exceeded, report hit_limit = true)
    // Also we only need quads containing no F4 (or just overwrite? fine to check)
    std::vector<int> f23_count(M, 0);
    std::vector<std::vector<int>> adj23(M);
    for (const auto& kv : F2) {
        int u = (int)(kv.first >> 16), v = (int)(kv.first & 0xffff);
        adj23[u].push_back(v); adj23[v].push_back(u);
    }
    for (const auto& kv : F3) {
        int u = (int)((kv.first >> 32) & 0xffff), v = (int)((kv.first >> 16) & 0xffff), w = (int)(kv.first & 0xffff);
        adj23[u].push_back(v); adj23[v].push_back(u);
        adj23[u].push_back(w); adj23[w].push_back(u);
        adj23[v].push_back(w); adj23[w].push_back(v);
    }
    for (int i = 0; i < M; ++i) {
        std::sort(adj23[i].begin(), adj23[i].end());
        adj23[i].erase(std::unique(adj23[i].begin(), adj23[i].end()), adj23[i].end());
    }
    // Check specifically F2-only connected 4-vertex stars and paths (and F3+F2/F3 pairs) using fast BFS/expansion from min vertex v0
    int dummy[1] = {0};
    std::vector<uint8_t> in_ext(M, 0);
    for (int v0 = 0; v0 < M && !res.hit_limit; ++v0) {
        // Stars of 3 neighbors > v0, plus paths v0 - a - b - c
        // Exact ESU (Enumerate Subgraphs) for k=4 in adj23!
        int sub[4]; sub[0] = v0;
        std::vector<int> ext1;
        for (int u : adj23[v0]) if (u > v0) { ext1.push_back(u); in_ext[u] = 1; }
        for (size_t i1 = 0; i1 < ext1.size() && !res.hit_limit; ++i1) {
            int v1 = ext1[i1]; sub[1] = v1;
            std::vector<int> ext2(ext1.begin() + i1 + 1, ext1.end());
            std::vector<int> added2;
            for (int u : adj23[v1]) if (u > v0 && !in_ext[u]) {
                bool seen = false;
                for (int x : adj23[v0]) if (x == u) { seen = true; break; }
                if (!seen) { ext2.push_back(u); added2.push_back(u); in_ext[u] = 2; }
            }
            for (size_t i2 = 0; i2 < ext2.size() && !res.hit_limit; ++i2) {
                int v2 = ext2[i2]; sub[2] = v2;
                std::vector<int> ext3(ext2.begin() + i2 + 1, ext2.end());
                std::vector<int> added3;
                for (int u : adj23[v2]) if (u > v0 && !in_ext[u]) {
                    bool seen = false;
                    for (int x : adj23[v0]) if (x == u) { seen = true; break; }
                    if (!seen) for (int x : adj23[v1]) if (x == u) { seen = true; break; }
                    if (!seen) { ext3.push_back(u); added3.push_back(u); in_ext[u] = 3; }
                }
                for (int v3 : ext3) {
                    ++res.quads_enumerated;
                    if (res.quads_enumerated > max_quads) { res.hit_limit = true; break; }
                    int q[4] = {v0, v1, v2, v3};
                    std::sort(q, q + 4);
                    // Quick size bound before building buf!
                    int tot = (int)F1[q[0]].size() + (int)F1[q[1]].size() + (int)F1[q[2]].size() + (int)F1[q[3]].size();
                    if (tot + 3 < 5) {
                        // still might have multiple F2/F3, so compute exact count
                    }
                    int edge_tot = 0;
                    for (int i = 0; i < 4; ++i)
                        for (int j = i + 1; j < 4; ++j) {
                            auto it = F2.find(pack2(q[i], q[j]));
                            if (it != F2.end()) edge_tot += (int)it->second.size();
                        }
                    for (int i = 0; i < 4; ++i)
                        for (int j = i + 1; j < 4; ++j)
                            for (int k = j + 1; k < 4; ++k) {
                                auto it = F3.find(pack3(q[i], q[j], q[k]));
                                if (it != F3.end()) edge_tot += (int)it->second.size();
                            }
                    if (tot + edge_tot < 5) continue;
                    eval_quad(q[0], q[1], q[2], q[3], dummy, 0);
                }
                for (int u : added3) in_ext[u] = 0;
            }
            for (int u : added2) in_ext[u] = 0;
        }
        for (int u : ext1) in_ext[u] = 0;
    }
    return res;
}

// Fast MIS solver on R_C (2139 vertices, target 401)
void attack_RC(const std::vector<int>& C, const std::vector<int>& init_sub_pts, const std::string& out_dir, double seconds) {
    std::vector<uint8_t> blocked(N, 0);
    for (int u : C) { blocked[u] = 1; for_each_nbr(u, [&](int nb) { blocked[nb] = 1; }); }
    std::vector<int> R;
    std::unordered_map<int, int> mapR;
    for (int v = 0; v < N; ++v) if (!blocked[v]) { mapR[v] = (int)R.size(); R.push_back(v); }
    int n = (int)R.size();
    std::vector<std::vector<int>> adj(n);
    int words = (n + 63) >> 6;
    std::vector<uint64_t> bits((size_t)n * words, 0);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (is_adj(R[i], R[j])) {
                adj[i].push_back(j); adj[j].push_back(i);
                bits[(size_t)i * words + (j >> 6)] |= (1ULL << (j & 63));
                bits[(size_t)j * words + (i >> 6)] |= (1ULL << (i & 63));
            }
    auto adj_b = [&](int a, int b) -> bool {
        return (bits[(size_t)a * words + (b >> 6)] >> (b & 63)) & 1ULL;
    };
    std::vector<int> init_idx;
    for (int v : init_sub_pts) if (mapR.count(v)) init_idx.push_back(mapR[v]);
    std::cout << "=== Attacking R_C backbone: |C|=" << C.size() << " |R_C|=" << n << " init=" << init_idx.size() << " target=" << (init_idx.size() + 1) << " ===\n" << std::flush;

    std::atomic<int> global_best{(int)init_idx.size()};
    std::atomic<uint64_t> total_steps{0};
    std::mutex mu;
    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) {
        ths.emplace_back([&, t]() {
            std::mt19937_64 rng(0xabcdef0123456789ULL ^ ((uint64_t)(t + 1) * 0x9e3779b97f4a7c15ULL));
            auto t0 = std::chrono::steady_clock::now();
            std::vector<int> cc(n, 0), in_s(n, 0), osum(n, 0), I, F0, F1, pI(n, -1), pF0(n, -1), pF1(n, -1);
            std::vector<int> head(n, -1), nxt(n, -1), tabu(n, 0), touched;
            auto reset = [&]() {
                std::fill(cc.begin(), cc.end(), 0); std::fill(in_s.begin(), in_s.end(), 0);
                std::fill(osum.begin(), osum.end(), 0); std::fill(pI.begin(), pI.end(), -1);
                std::fill(pF0.begin(), pF0.end(), -1); std::fill(pF1.begin(), pF1.end(), -1);
                I.clear(); F0.clear(); F1.clear();
                for (int i = 0; i < n; ++i) { pF0[i] = i; F0.push_back(i); }
            };
            auto addF0 = [&](int v) { if (pF0[v] < 0) { pF0[v] = (int)F0.size(); F0.push_back(v); } };
            auto remF0 = [&](int v) { int p = pF0[v]; if (p >= 0) { int l = F0.back(); F0[p] = l; pF0[l] = p; F0.pop_back(); pF0[v] = -1; } };
            auto addF1 = [&](int v) { if (pF1[v] < 0) { pF1[v] = (int)F1.size(); F1.push_back(v); } };
            auto remF1 = [&](int v) { int p = pF1[v]; if (p >= 0) { int l = F1.back(); F1[p] = l; pF1[l] = p; F1.pop_back(); pF1[v] = -1; } };
            auto addV = [&](int v) {
                in_s[v] = 1; remF0(v); remF1(v); pI[v] = (int)I.size(); I.push_back(v);
                for (int nb : adj[v]) {
                    int old = cc[nb]++; osum[nb] += v;
                    if (!in_s[nb]) { if (old == 0) { remF0(nb); addF1(nb); } else if (old == 1) remF1(nb); }
                }
            };
            auto remV = [&](int v) {
                in_s[v] = 0; int p = pI[v]; int l = I.back(); I[p] = l; pI[l] = p; I.pop_back(); pI[v] = -1;
                if (cc[v] == 0) addF0(v); else if (cc[v] == 1) addF1(v);
                for (int nb : adj[v]) {
                    int old = cc[nb]--; osum[nb] -= v;
                    if (!in_s[nb]) { if (old == 1) { remF1(nb); addF0(nb); } else if (old == 2) addF1(nb); }
                }
            };
            auto fill = [&]() { while (!F0.empty()) addV(F0[rng() % F0.size()]); };

            reset();
            if (t < 4) {
                for (int v : init_idx) if (cc[v] == 0) addV(v);
            }
            fill();
            std::vector<int> best = I;
            int stag = 0, step = 0;
            while (true) {
                if ((step & 1023) == 0) {
                    if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= seconds) break;
                }
                ++step;
                // (1,2)
                touched.clear();
                for (int i = 0; i < (int)F1.size(); ++i) {
                    int x = F1[i]; int u = osum[x];
                    if (head[u] == -1) touched.push_back(u);
                    nxt[i] = head[u]; head[u] = i;
                }
                int bu = -1, bx = -1, by = -1;
                for (int u : touched) {
                    int i1 = head[u];
                    if (nxt[i1] != -1 && bu < 0) {
                        for (int a = i1; a != -1 && bu < 0; a = nxt[a]) {
                            int va = F1[a];
                            for (int b = nxt[a]; b != -1; b = nxt[b]) {
                                int vb = F1[b];
                                if (!adj_b(va, vb)) { bu = u; bx = va; by = vb; break; }
                            }
                        }
                    }
                    head[u] = -1;
                }
                if (bu >= 0) {
                    remV(bu); addV(bx); addV(by); fill(); stag = 0;
                } else if (F1.empty() || stag > 1000) {
                    int k = 1 + (int)(rng() % 5);
                    if (stag > 3000) {
                        reset();
                        if (rng() & 1) for (int v : best) if (cc[v] == 0) addV(v);
                        fill();
                        k = 3 + (int)(rng() % 8);
                    }
                    for (int i = 0; i < k; ++i) {
                        int x = (int)(rng() % n);
                        if (in_s[x]) continue;
                        std::vector<int> kill;
                        for (int nb : adj[x]) if (in_s[nb]) kill.push_back(nb);
                        for (int nb : kill) remV(nb);
                        addV(x);
                    }
                    fill();
                    stag = 0;
                } else {
                    int pick = -1;
                    for (int tr = 0; tr < std::min((int)F1.size(), 16); ++tr) {
                        int x = F1[rng() % F1.size()];
                        if (tabu[x] <= step) { pick = x; break; }
                    }
                    if (pick < 0) pick = F1[rng() % F1.size()];
                    int u = osum[pick];
                    tabu[u] = step + 12 + (int)(rng() % 18);
                    remV(u); addV(pick); fill();
                    ++stag;
                }
                if ((int)I.size() > (int)best.size()) {
                    best = I;
                    stag = 0;
                    int prev = global_best.load();
                    if ((int)best.size() > prev) {
                        std::lock_guard<std::mutex> lk(mu);
                        if ((int)best.size() > global_best.load()) {
                            global_best.store((int)best.size());
                            int totalM = (int)C.size() + (int)best.size();
                            std::cout << "[R_C NEW BEST] sub=" << best.size() << " total_M=" << totalM << "\n" << std::flush;
                            if (totalM >= 1119) {
                                std::vector<int> full = C;
                                for (int v : best) full.push_back(R[v]);
                                save_code(out_dir + "/champion_d6_RC_M" + std::to_string(totalM) + ".txt", full,
                                          "d=6 C_7^6 independent set M=" + std::to_string(totalM) + " via R_C backbone");
                            }
                        }
                    }
                }
            }
            total_steps.fetch_add(step, std::memory_order_relaxed);
        });
    }
    for (auto& th : ths) th.join();
    std::cout << "R_C done: steps=" << total_steps.load() << " best_sub=" << global_best.load()
              << " total_M=" << (C.size() + global_best.load()) << "\n" << std::flush;
}

int main(int argc, char** argv) {
    init_globals();
    std::string out_dir = ".";
    if (argc >= 2) out_dir = argv[1];
    const std::string r1 = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/";
    auto A = load_code(r1 + "d6_stage25_1118.txt");
    auto B = load_code(r1 + "d6_stage25_1118_cycle2.txt");
    auto S1 = load_code("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt");
    auto S2 = load_code(r1 + "seed_d6_1109.txt");
    auto M1119 = load_code(out_dir + "/champion_d6_M1119.txt");

    // Common backbone C and symmetric difference
    std::vector<int> C, DA, DB;
    std::set_intersection(A.begin(), A.end(), B.begin(), B.end(), std::back_inserter(C));
    std::set_difference(A.begin(), A.end(), B.begin(), B.end(), std::back_inserter(DA));
    std::set_difference(B.begin(), B.end(), A.begin(), A.end(), std::back_inserter(DB));

    // Bipartite components of DA vs DB
    int nA = (int)DA.size(), nB = (int)DB.size();
    std::vector<int> cA(nA, -1), cB(nB, -1);
    std::vector<std::pair<std::vector<int>, std::vector<int>>> comps;
    for (int i = 0; i < nA; ++i) {
        if (cA[i] >= 0) continue;
        int cid = (int)comps.size();
        comps.emplace_back();
        std::queue<std::pair<int, int>> q;
        cA[i] = cid; q.push({0, i}); comps[cid].first.push_back(DA[i]);
        while (!q.empty()) {
            auto [s, u] = q.front(); q.pop();
            if (s == 0) {
                for (int v = 0; v < nB; ++v) if (cB[v] < 0 && is_adj(DA[u], DB[v])) {
                    cB[v] = cid; comps[cid].second.push_back(DB[v]); q.push({1, v});
                }
            } else {
                for (int v = 0; v < nA; ++v) if (cA[v] < 0 && is_adj(DA[v], DB[u])) {
                    cA[v] = cid; comps[cid].first.push_back(DA[v]); q.push({0, v});
                }
            }
        }
    }

    // 1) Screen 200 random M=1118 crossovers from the 2^55 family for ANY 0-1, 1-2, 2-3, 3-4 break!
    std::cout << "=== Screening 200 random 2^55 crossover M=1118 codes (exact 0..3-out rigidity) ===\n" << std::flush;
    std::mt19937_64 rng(20261220ULL);
    int cross_breaks = 0, min_f1 = 999999, max_f1 = 0;
    double sum_f1 = 0;
    for (int trial = 0; trial < 200; ++trial) {
        std::vector<int> X = C;
        for (const auto& cp : comps) {
            const auto& side = (rng() & 1) ? cp.first : cp.second;
            X.insert(X.end(), side.begin(), side.end());
        }
        std::sort(X.begin(), X.end());
        auto rig = check_rigidity_34(X);
        if (rig.f1 < min_f1) min_f1 = rig.f1;
        if (rig.f1 > max_f1) max_f1 = rig.f1;
        sum_f1 += rig.f1;
        if (rig.f0 > 0 || rig.imp12 > 0 || rig.imp23 > 0 || rig.imp34 > 0) {
            ++cross_breaks;
            std::cout << "[CROSSOVER BREAK!!] trial=" << trial << " f0=" << rig.f0
                      << " imp12=" << rig.imp12 << " imp23=" << rig.imp23 << " imp34=" << rig.imp34 << "\n" << std::flush;
            save_code(out_dir + "/crossover_break_trial" + std::to_string(trial) + ".txt", X,
                      "d=6 M=1118 crossover with improving move!");
            if (cross_breaks >= 5) break;
        }
    }
    std::cout << "Crossovers checked=200 breaks=" << cross_breaks
              << " f1_range=[" << min_f1 << "," << max_f1 << "] f1_mean=" << (sum_f1 / 200.0) << "\n" << std::flush;

    // 2) Attack R_C (2139 vertices, target >= 401 -> M >= 1119) for 20s on 8 threads
    attack_RC(C, DA, out_dir, 20.0);

    // 3) Check F4-supported quads + F2/F3 connected 4-tuples on stage22_1109, r1_seed_1109, s25_1118, s25_1118_c2
    std::cout << "=== Checking exact 4-out/5-in on connected 4-tuples (cap 10M quads/code) ===\n" << std::flush;
    for (auto& [nm, pts] : std::vector<std::pair<std::string, std::vector<int>>>{
             {"stage22_1109", S1}, {"r1_seed_1109", S2}, {"s25_1118", A}, {"s25_1118_c2", B}, {"champion_M1119", M1119}}) {
        auto t0 = std::chrono::steady_clock::now();
        auto fr = check_4_5(pts, 10000000LL);
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "  " << nm << ": quads_enum=" << fr.quads_enumerated
                  << " quads_checked=" << fr.quads_checked
                  << " max_c4=" << fr.max_c4
                  << " imp_4_5=" << fr.imp_4_5
                  << " hit_limit=" << (fr.hit_limit ? "true" : "false")
                  << " sec=" << sec << "\n" << std::flush;
    }
    return 0;
}
