#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr int D = 6;
static constexpr int K = 7;
static constexpr int N = 117649; // 7^6
static constexpr int DEG = 728;  // 3^6 - 1

static int POW7[D];
static uint8_t coords[N][D];
static uint8_t dist_adj[K][K];
static int8_t adj_coord[K][3]; // (c-1, c, c+1) mod 7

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
    return pts;
}

void save_code(const std::string& path, const std::vector<int>& pts, const std::string& header) {
    std::ofstream out(path);
    out << "# " << header << "\n";
    for (int v : pts) {
        for (int i = 0; i < D; ++i) {
            out << (int)coords[v][i] << (i + 1 < D ? " " : "\n");
        }
    }
}

int verify_code_independent(const std::vector<int>& pts) {
    std::vector<int> sorted = pts;
    std::sort(sorted.begin(), sorted.end());
    for (size_t i = 1; i < sorted.size(); ++i)
        if (sorted[i] == sorted[i - 1]) return -1;
    int conflicts = 0;
    for (size_t i = 0; i < sorted.size(); ++i)
        for (size_t j = i + 1; j < sorted.size(); ++j)
            if (is_adj(sorted[i], sorted[j])) ++conflicts;
    return conflicts;
}

// Fast cache-resident independent set state
struct ISState {
    uint8_t cc[N];
    uint8_t in_I[N];
    uint32_t owner_sum[N];
    int pos_I[N];
    int pos_F0[N];
    int pos_F1[N];
    std::vector<int> I;
    std::vector<int> F0;
    std::vector<int> F1;

    ISState() { clear(); }

    void clear() {
        std::fill(cc, cc + N, 0);
        std::fill(in_I, in_I + N, 0);
        std::fill(owner_sum, owner_sum + N, 0);
        std::fill(pos_I, pos_I + N, -1);
        std::fill(pos_F0, pos_F0 + N, -1);
        std::fill(pos_F1, pos_F1 + N, -1);
        I.clear(); I.reserve(1300);
        F0.clear(); F0.reserve(N);
        F1.clear(); F1.reserve(16384);
        for (int v = 0; v < N; ++v) {
            pos_F0[v] = v;
            F0.push_back(v);
        }
    }

    inline void add_F0(int v) {
        if (pos_F0[v] >= 0) return;
        pos_F0[v] = (int)F0.size();
        F0.push_back(v);
    }
    inline void rem_F0(int v) {
        int p = pos_F0[v];
        if (p < 0) return;
        int last = F0.back();
        F0[p] = last;
        pos_F0[last] = p;
        F0.pop_back();
        pos_F0[v] = -1;
    }
    inline void add_F1(int v) {
        if (pos_F1[v] >= 0) return;
        pos_F1[v] = (int)F1.size();
        F1.push_back(v);
    }
    inline void rem_F1(int v) {
        int p = pos_F1[v];
        if (p < 0) return;
        int last = F1.back();
        F1[p] = last;
        pos_F1[last] = p;
        F1.pop_back();
        pos_F1[v] = -1;
    }

    void add_v(int v) {
        in_I[v] = 1;
        rem_F0(v);
        rem_F1(v);
        pos_I[v] = (int)I.size();
        I.push_back(v);
        for_each_nbr(v, [&](int nb) {
            int old = cc[nb]++;
            owner_sum[nb] += static_cast<uint32_t>(v);
            if (!in_I[nb]) {
                if (old == 0) {
                    rem_F0(nb);
                    add_F1(nb);
                } else if (old == 1) {
                    rem_F1(nb);
                }
            }
        });
    }

    void rem_v(int v) {
        in_I[v] = 0;
        int p = pos_I[v];
        int last = I.back();
        I[p] = last;
        pos_I[last] = p;
        I.pop_back();
        pos_I[v] = -1;
        if (cc[v] == 0) add_F0(v);
        else if (cc[v] == 1) add_F1(v);
        for_each_nbr(v, [&](int nb) {
            int old = cc[nb]--;
            owner_sum[nb] -= static_cast<uint32_t>(v);
            if (!in_I[nb]) {
                if (old == 1) {
                    rem_F1(nb);
                    add_F0(nb);
                } else if (old == 2) {
                    add_F1(nb);
                }
            }
        });
    }

    void load(const std::vector<int>& pts) {
        clear();
        for (int v : pts) {
            if (!in_I[v] && cc[v] == 0) add_v(v);
        }
    }

    void greedy_fill(std::mt19937_64& rng) {
        while (!F0.empty()) {
            int idx = static_cast<int>(rng() % F0.size());
            add_v(F0[idx]);
        }
    }

    // Try all (1,2) swaps via F1 grouping by owner_sum; returns true if improved
    bool try_one_two(std::vector<int>& head, std::vector<int>& nxt) {
        // Bucket F1 vertices by owner_sum[x] (which is in [0..N-1]!)
        // head[u] initialized to -1 (we track touched u's)
        static thread_local std::vector<int> touched;
        touched.clear();
        for (int i = 0; i < (int)F1.size(); ++i) {
            int x = F1[i];
            int u = static_cast<int>(owner_sum[x]);
            if (head[u] == -1) touched.push_back(u);
            nxt[i] = head[u];
            head[u] = i;
        }
        bool improved = false;
        int best_u = -1, best_x = -1, best_y = -1;
        for (int u : touched) {
            int i1 = head[u];
            if (nxt[i1] != -1) {
                for (int a = i1; a != -1 && !improved; a = nxt[a]) {
                    int va = F1[a];
                    for (int b = nxt[a]; b != -1; b = nxt[b]) {
                        int vb = F1[b];
                        if (!is_adj(va, vb)) {
                            best_u = u; best_x = va; best_y = vb;
                            improved = true;
                            break;
                        }
                    }
                }
            }
            if (improved) break;
        }
        for (int u : touched) head[u] = -1;
        if (improved) {
            rem_v(best_u);
            add_v(best_x);
            add_v(best_y);
            while (!F0.empty()) add_v(F0.back());
        }
        return improved;
    }

    // Try (2,3) swaps whenever stuck (scans pairs with nonempty F2)
    bool try_two_three(int max_pairs = 50000) {
        // Build F1 list per vertex in I
        std::vector<int> idx_of_buf(N, -1); // actually use local small hash/map via pos_I
        int M = (int)I.size();
        std::vector<std::vector<int>> f1_by_u(M);
        for (int x : F1) {
            int u = owner_sum[x];
            int id = pos_I[u];
            if (id >= 0) f1_by_u[id].push_back(x);
        }
        // Build F2 pairs by scanning vertices with cc[v]==2? (fast: only N=117649!)
        // Wait: cc[v]==2 scan takes ~0.1ms!
        std::vector<std::pair<uint64_t, int>> f2_items;
        f2_items.reserve(8192);
        for (int v = 0; v < N; ++v) {
            if (in_I[v] || cc[v] != 2) continue;
            int ids[2], k = 0;
            for_each_nbr(v, [&](int nb) {
                if (in_I[nb]) { ids[k++] = pos_I[nb]; }
            });
            if (k == 2) {
                int a = ids[0], b = ids[1];
                if (a > b) std::swap(a, b);
                f2_items.emplace_back(((uint64_t)a << 16) | (uint64_t)b, v);
            }
        }
        std::sort(f2_items.begin(), f2_items.end());
        int checked = 0;
        int cands[128];
        for (size_t i = 0; i < f2_items.size() && checked < max_pairs; ) {
            uint64_t key = f2_items[i].first;
            int u = (int)(key >> 16), v = (int)(key & 0xffff);
            size_t j = i;
            int m = 0;
            for (int x : f1_by_u[u]) if (m < 128) cands[m++] = x;
            for (int x : f1_by_u[v]) if (m < 128) cands[m++] = x;
            while (j < f2_items.size() && f2_items[j].first == key) {
                if (m < 128) cands[m++] = f2_items[j].second;
                ++j;
            }
            i = j;
            if (m < 3) continue;
            ++checked;
            for (int a = 0; a < m - 2; ++a) {
                for (int b = a + 1; b < m - 1; ++b) {
                    if (is_adj(cands[a], cands[b])) continue;
                    for (int c = b + 1; c < m; ++c) {
                        if (!is_adj(cands[a], cands[c]) && !is_adj(cands[b], cands[c])) {
                            int vu = I[u], vv = I[v];
                            rem_v(vu); rem_v(vv);
                            add_v(cands[a]); add_v(cands[b]); add_v(cands[c]);
                            while (!F0.empty()) add_v(F0.back());
                            return true;
                        }
                    }
                }
            }
        }
        return false;
    }
};

// Subgraph MIS solver for multi-slice / box release (fast CSR + (1,2) + plateau tabu + ILS)
struct SubgraphMIS {
    int n;
    std::vector<int> orig_v;
    std::vector<std::vector<int>> adj;

    void build(const std::vector<int>& verts) {
        orig_v = verts;
        n = (int)verts.size();
        adj.assign(n, {});
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                if (is_adj(verts[i], verts[j])) {
                    adj[i].push_back(j);
                    adj[j].push_back(i);
                }
            }
        }
    }

    std::vector<int> solve(const std::vector<int>& init_sub, int target, uint64_t seed, int max_steps) {
        std::mt19937_64 rng(seed);
        std::vector<int> cc(n, 0), in_s(n, 0), osum(n, 0);
        std::vector<int> I, F0, F1;
        std::vector<int> pI(n, -1), pF0(n, -1), pF1(n, -1);
        for (int i = 0; i < n; ++i) { pF0[i] = i; F0.push_back(i); }

        auto addF0 = [&](int v) { if (pF0[v] < 0) { pF0[v] = (int)F0.size(); F0.push_back(v); } };
        auto remF0 = [&](int v) { int p = pF0[v]; if (p >= 0) { int l = F0.back(); F0[p] = l; pF0[l] = p; F0.pop_back(); pF0[v] = -1; } };
        auto addF1 = [&](int v) { if (pF1[v] < 0) { pF1[v] = (int)F1.size(); F1.push_back(v); } };
        auto remF1 = [&](int v) { int p = pF1[v]; if (p >= 0) { int l = F1.back(); F1[p] = l; pF1[l] = p; F1.pop_back(); pF1[v] = -1; } };

        auto addV = [&](int v) {
            in_s[v] = 1; remF0(v); remF1(v);
            pI[v] = (int)I.size(); I.push_back(v);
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
        auto fill = [&]() {
            while (!F0.empty()) addV(F0[rng() % F0.size()]);
        };
        for (int v : init_sub) if (!in_s[v] && cc[v] == 0) addV(v);
        fill();

        std::vector<int> best = I;
        if ((int)best.size() >= target) {
            std::vector<int> res; for (int v : best) res.push_back(orig_v[v]); return res;
        }

        // Fast adj matrix check via hash or adj vector? n <= ~4500 so bool flat or bitset works great!
        // Build bitset rows!
        int words = (n + 63) >> 6;
        std::vector<uint64_t> bits((size_t)n * words, 0);
        for (int i = 0; i < n; ++i)
            for (int j : adj[i]) bits[(size_t)i * words + (j >> 6)] |= (1ULL << (j & 63));
        auto adj_b = [&](int a, int b) -> bool {
            return (bits[(size_t)a * words + (b >> 6)] >> (b & 63)) & 1ULL;
        };

        std::vector<int> head(n, -1), nxt(n, -1), touched;
        std::vector<int> tabu(n, 0);
        int stag = 0;
        for (int step = 1; step <= max_steps; ++step) {
            // Try (1,2)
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
                remV(bu); addV(bx); addV(by); fill();
                stag = 0;
                if ((int)I.size() > (int)best.size()) {
                    best = I;
                    if ((int)best.size() >= target) break;
                }
                continue;
            }

            if (F1.empty() || stag > 400) {
                // Perturb: kick 1..3 vertices from outside I
                int k = 1 + (int)(rng() % 3);
                if (stag > 1200) {
                    // Revert toward best + larger kick
                    while (!I.empty()) remV(I.back());
                    for (int v : best) if (cc[v] == 0) addV(v);
                    fill();
                    k = 2 + (int)(rng() % 5);
                    stag = 0;
                } else {
                    stag = 0;
                }
                for (int t = 0; t < k; ++t) {
                    int x = (int)(rng() % n);
                    if (in_s[x]) continue;
                    std::vector<int> kill;
                    for (int nb : adj[x]) if (in_s[nb]) kill.push_back(nb);
                    for (int nb : kill) remV(nb);
                    addV(x);
                }
                fill();
                if ((int)I.size() > (int)best.size()) {
                    best = I;
                    if ((int)best.size() >= target) break;
                }
                continue;
            }

            // Pick plateau (1,1) swap from F1
            int pick = -1;
            int tries = std::min((int)F1.size(), 16);
            for (int t = 0; t < tries; ++t) {
                int x = F1[rng() % F1.size()];
                if (tabu[x] <= step) { pick = x; break; }
            }
            if (pick < 0) pick = F1[rng() % F1.size()];
            int u = osum[pick];
            tabu[u] = step + 10 + (int)(rng() % 12);
            remV(u);
            addV(pick);
            fill();
            ++stag;
            if ((int)I.size() > (int)best.size()) {
                best = I;
                stag = 0;
                if ((int)best.size() >= target) break;
            }
        }

        std::vector<int> res;
        res.reserve(best.size());
        for (int v : best) res.push_back(orig_v[v]);
        return res;
    }
};

struct GlobalBest {
    std::mutex mu;
    int best_M = 0;
    std::vector<int> best_pts;
    std::string best_source;
    std::string out_dir;

    void report(int M, const std::vector<int>& pts, const std::string& src) {
        std::lock_guard<std::mutex> lk(mu);
        if (M > best_M) {
            int conf = verify_code_independent(pts);
            if (conf != 0) {
                std::cerr << "[WARN] Candidate M=" << M << " from " << src << " failed verify conf=" << conf << "\n";
                return;
            }
            best_M = M;
            best_pts = pts;
            best_source = src;
            std::cout << "[NEW BEST] M=" << M << " from " << src << " (verified 0 conflicts)\n" << std::flush;
            if (M >= 1119) {
                save_code(out_dir + "/champion_d6_M" + std::to_string(M) + ".txt", pts,
                          "d=6 C_7^6 independent set M=" + std::to_string(M) + " source=" + src);
            }
        }
    }
};

// Worker Mode 1: ARW / PLS Plateau + BLS / Multi-Kick LNS
void run_bls_worker(int tid, const std::vector<int>& seed_pts, const std::string& seed_name,
                    double seconds, GlobalBest& gb, std::atomic<uint64_t>& total_steps,
                    std::atomic<uint64_t>& total_1_2, std::atomic<uint64_t>& total_2_3,
                    std::atomic<int>& thread_best) {
    std::mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL));
    auto t0 = std::chrono::steady_clock::now();
    auto st_ptr = std::make_unique<ISState>();
    ISState& st = *st_ptr;
    st.load(seed_pts);
    st.greedy_fill(rng);
    std::vector<int> best_local = st.I;
    std::vector<int> head(N, -1), nxt(N, -1);
    std::vector<int> tabu(N, 0);
    int step = 0, stag = 0, kicks = 0;
    int my_best = (int)best_local.size();
    gb.report(my_best, best_local, seed_name + ":init");

    while (true) {
        if ((step & 255) == 0) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (el >= seconds) break;
        }
        ++step;

        if (st.try_one_two(head, nxt)) {
            total_1_2.fetch_add(1, std::memory_order_relaxed);
            stag = 0;
            if ((int)st.I.size() > my_best) {
                my_best = (int)st.I.size();
                best_local = st.I;
                gb.report(my_best, best_local, seed_name + ":bls_t" + std::to_string(tid));
            }
            continue;
        }

        // Occasionally check (2,3) swap when stuck!
        if (stag > 0 && (stag % 400 == 0)) {
            if (st.try_two_three(30000)) {
                total_2_3.fetch_add(1, std::memory_order_relaxed);
                stag = 0;
                if ((int)st.I.size() > my_best) {
                    my_best = (int)st.I.size();
                    best_local = st.I;
                    gb.report(my_best, best_local, seed_name + ":bls23_t" + std::to_string(tid));
                }
                continue;
            }
        }

        if (st.F1.empty() || stag >= 1500) {
            ++kicks;
            // Revert to best_local ~60% of the time when kicking deeply
            if (kicks % 5 == 0) {
                st.load(best_local);
                st.greedy_fill(rng);
            }
            int mode = (int)(rng() % 3);
            if (mode == 0) {
                // Force-insert k vertices from F1 or random
                int k = 2 + (int)(rng() % 6);
                for (int i = 0; i < k; ++i) {
                    int x = (!st.F1.empty() && (rng() & 1)) ? st.F1[rng() % st.F1.size()] : (int)(rng() % N);
                    if (st.in_I[x]) continue;
                    std::vector<int> kill;
                    for_each_nbr(x, [&](int nb) { if (st.in_I[nb]) kill.push_back(nb); });
                    for (int nb : kill) st.rem_v(nb);
                    st.add_v(x);
                }
            } else if (mode == 1) {
                // Spatial ball ruin around a random vertex (r=2 in L_inf)
                int center = (int)(rng() % N);
                std::vector<int> kill;
                for (int u : st.I) {
                    bool inb = true;
                    for (int c = 0; c < D; ++c) {
                        int d = std::abs((int)coords[u][c] - (int)coords[center][c]);
                        if (d > 2 && d < 5) { inb = false; break; }
                    }
                    if (inb) kill.push_back(u);
                }
                for (int u : kill) st.rem_v(u);
            } else {
                // Slice perturbation: drop random subset of 1 slice or random k vertices in I
                int drop_k = 10 + (int)(rng() % 35);
                for (int i = 0; i < drop_k && !st.I.empty(); ++i) {
                    st.rem_v(st.I[rng() % st.I.size()]);
                }
            }
            st.greedy_fill(rng);
            stag = 0;
            if ((int)st.I.size() > my_best) {
                my_best = (int)st.I.size();
                best_local = st.I;
                gb.report(my_best, best_local, seed_name + ":kick_t" + std::to_string(tid));
            }
            continue;
        }

        // Plateau (1,1) swap
        int pick = -1;
        int tries = std::min((int)st.F1.size(), 16);
        for (int t = 0; t < tries; ++t) {
            int x = st.F1[rng() % st.F1.size()];
            if (tabu[x] <= step) { pick = x; break; }
        }
        if (pick < 0) pick = st.F1[rng() % st.F1.size()];
        int u = static_cast<int>(st.owner_sum[pick]);
        tabu[u] = step + 20 + (int)(rng() % 30);
        st.rem_v(u);
        st.add_v(pick);
        st.greedy_fill(rng);
        ++stag;
        if ((int)st.I.size() > my_best) {
            my_best = (int)st.I.size();
            best_local = st.I;
            stag = 0;
            gb.report(my_best, best_local, seed_name + ":plat_t" + std::to_string(tid));
        }
    }
    total_steps.fetch_add(step, std::memory_order_relaxed);
    thread_best.store(my_best, std::memory_order_relaxed);
}

// Worker Mode 2: Soft-Conflict Simulated Annealing at fixed target M = 1119
void run_soft_sa(int tid, const std::vector<int>& seed_pts, const std::string& seed_name,
                 int target_M, double seconds, GlobalBest& gb, std::atomic<int>& best_min_conf,
                 std::atomic<uint64_t>& total_iters) {
    std::mt19937_64 rng(0x517cc1b727220a95ULL ^ ((uint64_t)(tid + 1) * 0x94d049bb133111ebULL));
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = std::chrono::steady_clock::now();

    std::vector<uint8_t> lcc(N, 0), lin(N, 0);
    std::vector<int> I;
    I.reserve(target_M + 8);
    int cur_conf = 0;

    auto add_s = [&](int v) {
        lin[v] = 1;
        cur_conf += lcc[v];
        I.push_back(v);
        for_each_nbr(v, [&](int nb) { lcc[nb]++; });
    };
    auto rem_s = [&](int idx) {
        int v = I[idx];
        lin[v] = 0;
        cur_conf -= lcc[v];
        I[idx] = I.back();
        I.pop_back();
        for_each_nbr(v, [&](int nb) { lcc[nb]--; });
    };

    for (int v : seed_pts) if (!lin[v]) add_s(v);
    while ((int)I.size() < target_M) {
        // Pick minimum-conflict vertex outside I
        int bv = -1, bc = 999;
        for (int t = 0; t < 200; ++t) {
            int v = (int)(rng() % N);
            if (!lin[v] && lcc[v] < bc) { bc = lcc[v]; bv = v; if (bc <= 1) break; }
        }
        if (bv >= 0) add_s(bv);
    }

    int min_c = cur_conf;
    uint64_t it = 0;
    double T0 = 0.85, T1 = 0.08, T = T0;
    while (true) {
        if ((it & 4095) == 0) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (el >= seconds) break;
            double phase = std::fmod(el, 15.0) / 15.0;
            T = T0 * std::pow(T1 / T0, phase);
        }
        ++it;

        // Pick a vertex in I (bias toward conflicted vertices 70% of the time!)
        int rem_idx = -1;
        if (cur_conf > 0 && (rng() % 10) < 7) {
            for (int t = 0; t < 16; ++t) {
                int idx = (int)(rng() % I.size());
                if (lcc[I[idx]] > 0) { rem_idx = idx; break; }
            }
        }
        if (rem_idx < 0) rem_idx = (int)(rng() % I.size());
        int u = I[rem_idx];

        // Pick a candidate v outside I with small lcc[v]
        int v = -1;
        int best_dc = 999;
        if ((rng() & 3) != 0) {
            for (int t = 0; t < 8; ++t) {
                int cand = (int)(rng() % N);
                if (lin[cand]) continue;
                int c = lcc[cand];
                if (c <= 2) { v = cand; break; }
                if (c < best_dc) { best_dc = c; v = cand; }
            }
        } else {
            // Local move near u (distance <= 2)
            v = 0;
            for (int d = 0; d < D; ++d) {
                int delta = (int)(rng() % 5) - 2;
                int nc = ((int)coords[u][d] + delta + K) % K;
                v += nc * POW7[d];
            }
            if (lin[v]) continue;
        }
        if (v < 0 || lin[v]) continue;

        int adj_uv = is_adj(u, v) ? 1 : 0;
        int delta_E = (lcc[v] - adj_uv) - lcc[u];
        if (delta_E <= 0 || u01(rng) < std::exp(-delta_E / T)) {
            rem_s(rem_idx);
            add_s(v);
            if (cur_conf < min_c) {
                min_c = cur_conf;
                int prev = best_min_conf.load(std::memory_order_relaxed);
                while (min_c < prev && !best_min_conf.compare_exchange_weak(prev, min_c)) {}
                if (cur_conf == 0) {
                    gb.report((int)I.size(), I, seed_name + ":soft_sa_t" + std::to_string(tid));
                    // Push even higher!
                    ++target_M;
                    int bv = -1, bc = 999;
                    for (int cand = 0; cand < N; ++cand) {
                        if (!lin[cand] && lcc[cand] < bc) { bc = lcc[cand]; bv = cand; if (bc <= 1) break; }
                    }
                    if (bv >= 0) add_s(bv);
                    min_c = cur_conf;
                }
            }
        }
    }
    total_iters.fetch_add(it, std::memory_order_relaxed);
}

// Phase: Exact multi-slice release LNS across coordinates & slice subsets
struct SliceResult {
    std::string seed;
    int coord;
    std::vector<int> slices;
    int old_in_S;
    int residual_V;
    int new_in_S;
    int delta;
};

std::vector<SliceResult> run_slice_release(const std::string& seed_name, const std::vector<int>& seed_pts,
                                           GlobalBest& gb, int max_steps_per_sub) {
    std::vector<uint8_t> in_I(N, 0);
    for (int v : seed_pts) in_I[v] = 1;

    struct Job { int coord; std::vector<int> slices; };
    std::vector<Job> jobs;
    // All 1-slice, 2-consecutive-slice, 2-nonadj-slice, 3-consecutive-slice, and 3-indep-slice jobs on every coord
    for (int c = 0; c < D; ++c) {
        for (int s = 0; s < K; ++s) {
            jobs.push_back({c, {s, (s + 1) % K}});
            jobs.push_back({c, {s, (s + 1) % K, (s + 2) % K}});
        }
        // 3 independent slices {0,2,5} etc.
        jobs.push_back({c, {0, 2, 4}});
        jobs.push_back({c, {1, 3, 5}});
        jobs.push_back({c, {0, 2, 5}});
        jobs.push_back({c, {0, 3, 5}});
        jobs.push_back({c, {1, 4, 6}});
    }

    std::vector<SliceResult> results(jobs.size());
    std::atomic<size_t> next_job{0};
    int nthreads = 8;
    std::vector<std::thread> ths;
    for (int t = 0; t < nthreads; ++t) {
        ths.emplace_back([&, t]() {
            while (true) {
                size_t ji = next_job.fetch_add(1);
                if (ji >= jobs.size()) break;
                const auto& job = jobs[ji];
                bool in_S[K] = {false};
                for (int s : job.slices) in_S[s] = true;

                // Collect fixed vertices and count conflicts from fixed vertices
                std::vector<uint8_t> blocked(N, 0);
                std::vector<int> fixed_pts, old_pts;
                for (int v : seed_pts) {
                    if (in_S[coords[v][job.coord]]) old_pts.push_back(v);
                    else {
                        fixed_pts.push_back(v);
                        for_each_nbr(v, [&](int nb) { blocked[nb] = 1; });
                    }
                }
                std::vector<int> R;
                std::vector<int> init_sub;
                R.reserve(4096);
                for (int v = 0; v < N; ++v) {
                    if (!in_S[coords[v][job.coord]]) continue;
                    if (!blocked[v]) {
                        int idx = (int)R.size();
                        R.push_back(v);
                        if (in_I[v]) init_sub.push_back(idx);
                    }
                }
                SliceResult sr{seed_name, job.coord, job.slices, (int)old_pts.size(), (int)R.size(), (int)old_pts.size(), 0};
                if ((int)R.size() <= 4500 && !R.empty()) {
                    SubgraphMIS sm;
                    sm.build(R);
                    auto best_sub = sm.solve(init_sub, (int)old_pts.size() + 1,
                                             0x123456789abcdefULL ^ ((ji + 1) * 0x9e3779b97f4a7c15ULL) ^ t,
                                             max_steps_per_sub);
                    sr.new_in_S = (int)best_sub.size();
                    sr.delta = sr.new_in_S - sr.old_in_S;
                    if (sr.delta > 0) {
                        std::vector<int> full = fixed_pts;
                        full.insert(full.end(), best_sub.begin(), best_sub.end());
                        gb.report((int)full.size(), full, seed_name + ":slice_c" + std::to_string(job.coord));
                    }
                }
                results[ji] = sr;
            }
        });
    }
    for (auto& th : ths) th.join();
    return results;
}

int main(int argc, char** argv) {
    init_globals();
    std::string mode = "all";
    std::string out_dir = ".";
    double bls_sec = 25.0;
    double sa_sec = 30.0;
    int slice_steps = 80000;
    if (argc >= 2) out_dir = argv[1];
    if (argc >= 3) bls_sec = std::stod(argv[2]);
    if (argc >= 4) sa_sec = std::stod(argv[3]);
    if (argc >= 5) slice_steps = std::stoi(argv[4]);

    const std::string r1 = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/";
    std::vector<std::pair<std::string, std::string>> seeds = {
        {"stage22_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"},
        {"r1_seed_1109", r1 + "seed_d6_1109.txt"},
        {"s25_1118", r1 + "d6_stage25_1118.txt"},
        {"s25_1118_c2", r1 + "d6_stage25_1118_cycle2.txt"},
    };

    GlobalBest gb;
    gb.out_dir = out_dir;

    std::vector<std::pair<std::string, std::vector<int>>> loaded;
    for (auto& sp : seeds) {
        auto pts = load_code(sp.second);
        loaded.push_back({sp.first, pts});
        gb.report((int)pts.size(), pts, sp.first + ":staged");
    }

    auto t_start = std::chrono::steady_clock::now();
    std::cout << "=== PHASE A: BLS/Plateau/Kick-LNS + (1,2) + (2,3) from staged seeds ===\n" << std::flush;
    // 8 threads: 2 from stage22_1109, 2 from r1_seed_1109, 2 from s25_1118, 2 from s25_1118_c2
    std::atomic<uint64_t> bls_steps{0}, bls_12{0}, bls_23{0};
    std::vector<std::atomic<int>> bls_best(8);
    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) {
        auto& sd = loaded[t / 2];
        ths.emplace_back(run_bls_worker, t, std::cref(sd.second), sd.first, bls_sec,
                         std::ref(gb), std::ref(bls_steps), std::ref(bls_12), std::ref(bls_23), std::ref(bls_best[t]));
    }
    for (auto& th : ths) th.join();
    std::cout << "BLS done: steps=" << bls_steps.load() << " imp_1_2=" << bls_12.load()
              << " imp_2_3=" << bls_23.load() << " thread_bests=[";
    for (int t = 0; t < 8; ++t) std::cout << bls_best[t].load() << (t < 7 ? "," : "");
    std::cout << "] global_best=" << gb.best_M << "\n" << std::flush;

    std::cout << "=== PHASE B: Multi-slice release LNS (2-consec, 3-consec, 3-indep on all 6 coords) ===\n" << std::flush;
    int total_slice_jobs = 0, slice_improvements = 0;
    std::vector<SliceResult> all_slice_wins;
    for (auto& sd : loaded) {
        auto res = run_slice_release(sd.first, sd.second, gb, slice_steps);
        int wins = 0, max_delta = -999, max_resV = 0, ran = 0;
        for (auto& sr : res) {
            if (sr.residual_V <= 4500 && sr.residual_V > 0) ++ran;
            if (sr.residual_V > max_resV) max_resV = sr.residual_V;
            if (sr.delta > max_delta) max_delta = sr.delta;
            if (sr.delta > 0) { ++wins; all_slice_wins.push_back(sr); }
        }
        total_slice_jobs += ran;
        slice_improvements += wins;
        std::cout << "  " << sd.first << ": ran=" << ran << "/" << res.size()
                  << " wins=" << wins << " max_delta=" << max_delta
                  << " max_residual_V=" << max_resV << "\n" << std::flush;
    }

    std::cout << "=== PHASE C: Soft-conflict SA targeting M=1119 ===\n" << std::flush;
    std::atomic<int> sa_min_conf{999999};
    std::atomic<uint64_t> sa_iters{0};
    std::vector<std::thread> sath;
    for (int t = 0; t < 8; ++t) {
        // 4 threads from s25_1118, 4 threads from s25_1118_c2 (and if bls found something better, use best_pts!)
        const auto& pts = (t < 2) ? loaded[0].second : (t < 4) ? loaded[1].second : (t < 6) ? loaded[2].second : loaded[3].second;
        const std::string& nm = (t < 2) ? loaded[0].first : (t < 4) ? loaded[1].first : (t < 6) ? loaded[2].first : loaded[3].first;
        sath.emplace_back(run_soft_sa, t, std::cref(pts), nm, 1119, sa_sec,
                          std::ref(gb), std::ref(sa_min_conf), std::ref(sa_iters));
    }
    for (auto& th : sath) th.join();
    double total_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();

    std::cout << "SA done: iters=" << sa_iters.load() << " min_conf_at_1119=" << sa_min_conf.load()
              << " global_best=" << gb.best_M << " total_sec=" << total_sec << "\n" << std::flush;

    // Write JSON summary
    std::ofstream jout(out_dir + "/search_stats.json");
    jout << "{\n";
    jout << "  \"global_best_M\": " << gb.best_M << ",\n";
    jout << "  \"global_best_source\": \"" << gb.best_source << "\",\n";
    jout << "  \"bls_seconds_per_thread\": " << bls_sec << ",\n";
    jout << "  \"bls_total_steps\": " << bls_steps.load() << ",\n";
    jout << "  \"bls_imp_1_2\": " << bls_12.load() << ",\n";
    jout << "  \"bls_imp_2_3\": " << bls_23.load() << ",\n";
    jout << "  \"bls_thread_bests\": [";
    for (int t = 0; t < 8; ++t) jout << bls_best[t].load() << (t < 7 ? "," : "");
    jout << "],\n";
    jout << "  \"slice_jobs_ran\": " << total_slice_jobs << ",\n";
    jout << "  \"slice_wins\": " << slice_improvements << ",\n";
    jout << "  \"slice_win_details\": [";
    for (size_t i = 0; i < all_slice_wins.size(); ++i) {
        const auto& w = all_slice_wins[i];
        jout << "{\"seed\":\"" << w.seed << "\",\"coord\":" << w.coord << ",\"slices\":[";
        for (size_t k = 0; k < w.slices.size(); ++k) jout << w.slices[k] << (k + 1 < w.slices.size() ? "," : "");
        jout << "],\"old\":" << w.old_in_S << ",\"new\":" << w.new_in_S << ",\"resV\":" << w.residual_V << "}"
             << (i + 1 < all_slice_wins.size() ? "," : "");
    }
    jout << "],\n";
    jout << "  \"sa_seconds_per_thread\": " << sa_sec << ",\n";
    jout << "  \"sa_target_M\": 1119,\n";
    jout << "  \"sa_total_iters\": " << sa_iters.load() << ",\n";
    jout << "  \"sa_min_conflicts_at_1119\": " << sa_min_conf.load() << ",\n";
    jout << "  \"total_wall_seconds\": " << total_sec << "\n";
    jout << "}\n";
    return 0;
}
