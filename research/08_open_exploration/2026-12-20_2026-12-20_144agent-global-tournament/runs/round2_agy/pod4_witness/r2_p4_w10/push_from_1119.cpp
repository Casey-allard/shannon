#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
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

int verify_code(const std::vector<int>& pts) {
    std::vector<int> s = pts;
    std::sort(s.begin(), s.end());
    for (size_t i = 1; i < s.size(); ++i) if (s[i] == s[i - 1]) return -1;
    int conf = 0;
    for (size_t i = 0; i < s.size(); ++i)
        for (size_t j = i + 1; j < s.size(); ++j)
            if (is_adj(s[i], s[j])) ++conf;
    return conf;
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

void audit_exact_34(const std::string& label, const std::vector<int>& pts) {
    int M = (int)pts.size();
    std::vector<int> idx_of(N, -1);
    for (int i = 0; i < M; ++i) idx_of[pts[i]] = i;
    std::vector<uint8_t> cc(N, 0), in_I(N, 0);
    for (int u : pts) { in_I[u] = 1; for_each_nbr(u, [&](int nb) { cc[nb]++; }); }
    std::array<int, 8> hist{};
    std::vector<std::vector<int>> F1(M);
    std::unordered_map<uint64_t, std::vector<int>> F2, F3;
    std::vector<std::vector<int>> f2n(M);
    for (int v = 0; v < N; ++v) {
        if (in_I[v]) continue;
        int c = cc[v];
        if (c < 8) hist[c]++;
        if (c == 1) {
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) F1[idx_of[nb]].push_back(v); });
        } else if (c == 2) {
            int ids[2], k = 0;
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) ids[k++] = idx_of[nb]; });
            if (ids[0] > ids[1]) std::swap(ids[0], ids[1]);
            auto& vec = F2[pack2(ids[0], ids[1])];
            if (vec.empty()) { f2n[ids[0]].push_back(ids[1]); f2n[ids[1]].push_back(ids[0]); }
            vec.push_back(v);
        } else if (c == 3) {
            int ids[3], k = 0;
            for_each_nbr(v, [&](int nb) { if (idx_of[nb] >= 0) ids[k++] = idx_of[nb]; });
            std::sort(ids, ids + 3);
            F3[pack3(ids[0], ids[1], ids[2])].push_back(v);
        }
    }
    int imp12 = 0, imp23 = 0, imp34 = 0, p23 = 0, t34 = 0;
    for (int u = 0; u < M; ++u)
        if ((int)F1[u].size() >= 2 && has_is(F1[u].data(), (int)F1[u].size(), 2, 0)) ++imp12;
    std::vector<int> buf;
    for (const auto& kv : F2) {
        int u = (int)(kv.first >> 16), v = (int)(kv.first & 0xffff);
        buf.clear();
        buf.insert(buf.end(), F1[u].begin(), F1[u].end());
        buf.insert(buf.end(), F1[v].begin(), F1[v].end());
        buf.insert(buf.end(), kv.second.begin(), kv.second.end());
        if ((int)buf.size() >= 3) { ++p23; if (has_is(buf.data(), (int)buf.size(), 3, 0)) ++imp23; }
    }
    std::vector<uint64_t> triples;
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
        ++t34;
        buf.clear();
        buf.insert(buf.end(), F1[u].begin(), F1[u].end());
        buf.insert(buf.end(), F1[v].begin(), F1[v].end());
        buf.insert(buf.end(), F1[w].begin(), F1[w].end());
        if (iuv != F2.end()) buf.insert(buf.end(), iuv->second.begin(), iuv->second.end());
        if (iuw != F2.end()) buf.insert(buf.end(), iuw->second.begin(), iuw->second.end());
        if (ivw != F2.end()) buf.insert(buf.end(), ivw->second.begin(), ivw->second.end());
        if (i3 != F3.end()) buf.insert(buf.end(), i3->second.begin(), i3->second.end());
        if (has_is(buf.data(), (int)buf.size(), 4, 0)) ++imp34;
    }
    std::cout << "AUDIT " << label << ": M=" << M << " F0=" << hist[0] << " F1=" << hist[1]
              << " F2=" << hist[2] << " (" << F2.size() << " pairs) F3=" << hist[3]
              << " (" << F3.size() << " triples) F4=" << hist[4]
              << " imp12=" << imp12 << " imp23=" << imp23 << " (checked " << p23 << ")"
              << " imp34=" << imp34 << " (connected=" << triples.size() << ", checked " << t34 << ")\n" << std::flush;
}

struct ISState {
    uint8_t cc[N];
    uint8_t in_I[N];
    uint32_t owner_sum[N];
    int pos_I[N], pos_F0[N], pos_F1[N];
    std::vector<int> I, F0, F1;
    ISState() { clear(); }
    void clear() {
        std::fill(cc, cc + N, 0); std::fill(in_I, in_I + N, 0); std::fill(owner_sum, owner_sum + N, 0);
        std::fill(pos_I, pos_I + N, -1); std::fill(pos_F0, pos_F0 + N, -1); std::fill(pos_F1, pos_F1 + N, -1);
        I.clear(); F0.clear(); F1.clear();
        for (int v = 0; v < N; ++v) { pos_F0[v] = v; F0.push_back(v); }
    }
    inline void add_F0(int v) { if (pos_F0[v] < 0) { pos_F0[v] = (int)F0.size(); F0.push_back(v); } }
    inline void rem_F0(int v) { int p = pos_F0[v]; if (p >= 0) { int l = F0.back(); F0[p] = l; pos_F0[l] = p; F0.pop_back(); pos_F0[v] = -1; } }
    inline void add_F1(int v) { if (pos_F1[v] < 0) { pos_F1[v] = (int)F1.size(); F1.push_back(v); } }
    inline void rem_F1(int v) { int p = pos_F1[v]; if (p >= 0) { int l = F1.back(); F1[p] = l; pos_F1[l] = p; F1.pop_back(); pos_F1[v] = -1; } }
    void add_v(int v) {
        in_I[v] = 1; rem_F0(v); rem_F1(v); pos_I[v] = (int)I.size(); I.push_back(v);
        for_each_nbr(v, [&](int nb) {
            int old = cc[nb]++; owner_sum[nb] += (uint32_t)v;
            if (!in_I[nb]) { if (old == 0) { rem_F0(nb); add_F1(nb); } else if (old == 1) rem_F1(nb); }
        });
    }
    void rem_v(int v) {
        in_I[v] = 0; int p = pos_I[v]; int l = I.back(); I[p] = l; pos_I[l] = p; I.pop_back(); pos_I[v] = -1;
        if (cc[v] == 0) add_F0(v); else if (cc[v] == 1) add_F1(v);
        for_each_nbr(v, [&](int nb) {
            int old = cc[nb]--; owner_sum[nb] -= (uint32_t)v;
            if (!in_I[nb]) { if (old == 1) { rem_F1(nb); add_F0(nb); } else if (old == 2) add_F1(nb); }
        });
    }
    void load(const std::vector<int>& pts) { clear(); for (int v : pts) if (!in_I[v] && cc[v] == 0) add_v(v); }
    void fill(std::mt19937_64& rng) { while (!F0.empty()) add_v(F0[rng() % F0.size()]); }
    bool try_12(std::vector<int>& head, std::vector<int>& nxt, std::vector<int>& touched) {
        touched.clear();
        for (int i = 0; i < (int)F1.size(); ++i) {
            int u = (int)owner_sum[F1[i]];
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
                        if (!is_adj(va, vb)) { bu = u; bx = va; by = vb; break; }
                    }
                }
            }
            head[u] = -1;
        }
        if (bu >= 0) {
            rem_v(bu); add_v(bx); add_v(by);
            while (!F0.empty()) add_v(F0.back());
            return true;
        }
        return false;
    }
    bool try_23() {
        int M = (int)I.size();
        std::vector<std::vector<int>> f1_by_u(M);
        for (int x : F1) { int id = pos_I[owner_sum[x]]; if (id >= 0) f1_by_u[id].push_back(x); }
        std::vector<std::pair<uint64_t, int>> f2;
        f2.reserve(4096);
        for (int v = 0; v < N; ++v) {
            if (in_I[v] || cc[v] != 2) continue;
            int ids[2], k = 0;
            for_each_nbr(v, [&](int nb) { if (in_I[nb]) ids[k++] = pos_I[nb]; });
            if (k == 2) {
                if (ids[0] > ids[1]) std::swap(ids[0], ids[1]);
                f2.emplace_back(pack2(ids[0], ids[1]), v);
            }
        }
        std::sort(f2.begin(), f2.end());
        int cands[128];
        for (size_t i = 0; i < f2.size(); ) {
            uint64_t key = f2[i].first;
            int u = (int)(key >> 16), v = (int)(key & 0xffff);
            int m = 0;
            for (int x : f1_by_u[u]) if (m < 128) cands[m++] = x;
            for (int x : f1_by_u[v]) if (m < 128) cands[m++] = x;
            size_t j = i;
            while (j < f2.size() && f2[j].first == key) { if (m < 128) cands[m++] = f2[j].second; ++j; }
            i = j;
            if (m < 3) continue;
            for (int a = 0; a < m - 2; ++a)
                for (int b = a + 1; b < m - 1; ++b) {
                    if (is_adj(cands[a], cands[b])) continue;
                    for (int c = b + 1; c < m; ++c)
                        if (!is_adj(cands[a], cands[c]) && !is_adj(cands[b], cands[c])) {
                            int vu = I[u], vv = I[v];
                            rem_v(vu); rem_v(vv);
                            add_v(cands[a]); add_v(cands[b]); add_v(cands[c]);
                            while (!F0.empty()) add_v(F0.back());
                            return true;
                        }
                }
        }
        return false;
    }
};

struct Pool {
    std::mutex mu;
    int best_M = 0;
    std::vector<std::vector<int>> champions; // pool of distinct best-size codes
    std::string out_dir;

    void submit(const std::vector<int>& pts, const std::string& src) {
        int M = (int)pts.size();
        if (M < best_M) return;
        std::lock_guard<std::mutex> lk(mu);
        if (M < best_M) return;
        if (M == best_M && champions.size() >= 32) return;
        std::vector<int> s = pts;
        std::sort(s.begin(), s.end());
        if (M > best_M) {
            int conf = verify_code(s);
            if (conf != 0) return;
            best_M = M;
            champions.clear();
            champions.push_back(s);
            std::cout << "[NEW RECORD!!] M=" << M << " rate=" << std::pow((double)M, 1.0/6.0)
                      << " from " << src << " (verified 0 conflicts)\n" << std::flush;
            save_code(out_dir + "/champion_d6_M" + std::to_string(M) + ".txt", s,
                      "d=6 C_7^6 independent set M=" + std::to_string(M) + " source=" + src);
        } else {
            // Check diversity (symmetric difference >= 20)
            bool novel = true;
            for (const auto& ch : champions) {
                int common = 0;
                size_t i = 0, j = 0;
                while (i < ch.size() && j < s.size()) {
                    if (ch[i] == s[j]) { ++common; ++i; ++j; }
                    else if (ch[i] < s[j]) ++i;
                    else ++j;
                }
                if (M - common < 20) { novel = false; break; }
            }
            if (novel) {
                int conf = verify_code(s);
                if (conf != 0) return;
                champions.push_back(s);
                if (M >= 1119 && champions.size() <= 4) {
                    save_code(out_dir + "/champion_d6_M" + std::to_string(M) + "_v" + std::to_string(champions.size()) + ".txt",
                              s, "d=6 C_7^6 diverse M=" + std::to_string(M) + " source=" + src);
                }
                std::cout << "[NEW DIVERSE M=" << M << "] count=" << champions.size() << " from " << src << "\n" << std::flush;
            }
        }
    }

    std::vector<int> sample_best(std::mt19937_64& rng) {
        std::lock_guard<std::mutex> lk(mu);
        return champions[rng() % champions.size()];
    }
};

int main(int argc, char** argv) {
    init_globals();
    std::string out_dir = argc >= 2 ? argv[1] : ".";
    double seconds = argc >= 3 ? std::stod(argv[2]) : 90.0;
    auto c1119 = load_code(out_dir + "/champion_d6_M1119.txt");
    audit_exact_34("champion_M1119", c1119);

    Pool pool;
    pool.out_dir = out_dir;
    pool.submit(c1119, "init_1119");

    std::atomic<uint64_t> total_steps{0}, total_12{0}, total_23{0};
    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) {
        ths.emplace_back([&, t]() {
            std::mt19937_64 rng(0xfeedfacecafebabeULL ^ ((uint64_t)(t + 1) * 0x9e3779b97f4a7c15ULL));
            auto t0 = std::chrono::steady_clock::now();
            auto st_ptr = std::make_unique<ISState>();
            ISState& st = *st_ptr;
            std::vector<int> head(N, -1), nxt(N, -1), touched, tabu(N, 0);
            int stag_lim = 600 + t * 250; // diverse plateau patience: 600..2350
            int step = 0, stag = 0, kicks = 0;
            st.load(c1119);
            st.fill(rng);
            int my_best = (int)st.I.size();
            std::vector<int> best_local = st.I;

            while (true) {
                if ((step & 255) == 0) {
                    if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= seconds) break;
                }
                ++step;

                if (st.try_12(head, nxt, touched)) {
                    total_12.fetch_add(1, std::memory_order_relaxed);
                    stag = 0;
                    if ((int)st.I.size() >= pool.best_M) {
                        pool.submit(st.I, "t" + std::to_string(t) + ":12");
                        if ((int)st.I.size() > my_best) { my_best = (int)st.I.size(); best_local = st.I; }
                    }
                    continue;
                }
                if (stag > 0 && (stag % 250 == 0)) {
                    if (st.try_23()) {
                        total_23.fetch_add(1, std::memory_order_relaxed);
                        stag = 0;
                        if ((int)st.I.size() >= pool.best_M) {
                            pool.submit(st.I, "t" + std::to_string(t) + ":23");
                            if ((int)st.I.size() > my_best) { my_best = (int)st.I.size(); best_local = st.I; }
                        }
                        continue;
                    }
                }
                if (st.F1.empty() || stag >= stag_lim) {
                    ++kicks;
                    if (kicks % 4 == 0) {
                        auto base = (rng() % 3 == 0) ? best_local : pool.sample_best(rng);
                        st.load(base);
                        st.fill(rng);
                    }
                    int mode = (int)(rng() % 4);
                    if (mode == 0) {
                        // Force-insert 2..8 vertices from F1 or random
                        int k = 2 + (int)(rng() % 7);
                        for (int i = 0; i < k; ++i) {
                            int x = (!st.F1.empty() && (rng() & 1)) ? st.F1[rng() % st.F1.size()] : (int)(rng() % N);
                            if (st.in_I[x]) continue;
                            std::vector<int> kill;
                            for_each_nbr(x, [&](int nb) { if (st.in_I[nb]) kill.push_back(nb); });
                            for (int nb : kill) st.rem_v(nb);
                            st.add_v(x);
                        }
                    } else if (mode == 1) {
                        // Spatial ball ruin (r=2)
                        int center = (int)(rng() % N);
                        std::vector<int> kill;
                        for (int u : st.I) {
                            bool ok = true;
                            for (int c = 0; c < D; ++c) {
                                int d = std::abs((int)coords[u][c] - (int)coords[center][c]);
                                if (d > 2 && d < 5) { ok = false; break; }
                            }
                            if (ok) kill.push_back(u);
                        }
                        for (int u : kill) st.rem_v(u);
                    } else if (mode == 2) {
                        // Focus ruin around a coord-0 weak slice ({4,6} or random slice)
                        int sl = (rng() & 1) ? 4 : 6;
                        std::vector<int> cands;
                        for (int u : st.I) if (coords[u][0] == sl || coords[u][0] == (sl + 1) % 7) cands.push_back(u);
                        std::shuffle(cands.begin(), cands.end(), rng);
                        int drop = std::min((int)cands.size(), 15 + (int)(rng() % 45));
                        for (int i = 0; i < drop; ++i) st.rem_v(cands[i]);
                    } else {
                        int drop = 12 + (int)(rng() % 40);
                        for (int i = 0; i < drop && !st.I.empty(); ++i) st.rem_v(st.I[rng() % st.I.size()]);
                    }
                    st.fill(rng);
                    stag = 0;
                    if ((int)st.I.size() >= pool.best_M) {
                        pool.submit(st.I, "t" + std::to_string(t) + ":kick");
                        if ((int)st.I.size() > my_best) { my_best = (int)st.I.size(); best_local = st.I; }
                    }
                    continue;
                }
                int pick = -1;
                for (int tr = 0; tr < std::min((int)st.F1.size(), 16); ++tr) {
                    int x = st.F1[rng() % st.F1.size()];
                    if (tabu[x] <= step) { pick = x; break; }
                }
                if (pick < 0) pick = st.F1[rng() % st.F1.size()];
                int u = (int)st.owner_sum[pick];
                tabu[u] = step + 18 + (int)(rng() % 30);
                st.rem_v(u); st.add_v(pick); st.fill(rng);
                ++stag;
                if ((int)st.I.size() >= pool.best_M) {
                    pool.submit(st.I, "t" + std::to_string(t) + ":plat");
                    if ((int)st.I.size() > my_best) { my_best = (int)st.I.size(); best_local = st.I; }
                }
            }
            total_steps.fetch_add(step, std::memory_order_relaxed);
        });
    }
    for (auto& th : ths) th.join();

    std::cout << "PUSH DONE: steps=" << total_steps.load() << " imp12=" << total_12.load()
              << " imp23=" << total_23.load() << " best_M=" << pool.best_M
              << " diverse_champions=" << pool.champions.size() << "\n" << std::flush;
    audit_exact_34("final_champion", pool.champions[0]);
    return 0;
}
