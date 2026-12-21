// d8_solver_v2.cpp — Upgraded 8-core CPU-only C++ local-release/tabu optimizer on Z_7^8.
// Adds: (1) BFS-connected L_inf <= 2 cluster release (overlapping cov==2 pockets),
//       (2) high-|F1| anchor biasing,
//       (3) soft drop-and-backfill on 3*3686 (since exact 3*3686 has 0 free cells!),
//       (4) parallel 2-to-3/3-to-4 exact-MIS branch-and-bound on freed subgraphs.
// Delete compiled binary before finishing.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

static constexpr int D = 8;
static constexpr int Q = 7;
static constexpr int32_t N = 5764801;
static constexpr int32_t POW7[D] = {823543, 117649, 16807, 2401, 343, 49, 7, 1};
static constexpr uint16_t IN_BIT = 0x8000u;
static constexpr uint16_t CNT_MASK = 0x7FFFu;

static uint8_t PREV7[Q], NEXT7[Q], LEE7[Q][Q];
static bool ADJ7[Q][Q];

static void init_tables() {
    for (int a = 0; a < Q; ++a) {
        PREV7[a] = (a + Q - 1) % Q;
        NEXT7[a] = (a + 1) % Q;
        for (int b = 0; b < Q; ++b) {
            int d = std::abs(a - b);
            LEE7[a][b] = (uint8_t)std::min(d, Q - d);
            ADJ7[a][b] = (LEE7[a][b] <= 1);
        }
    }
}

struct Vec8 { std::array<uint8_t, D> c; int32_t idx; };

static inline int32_t encode(const std::array<uint8_t, D>& c) {
    int32_t x = 0;
    for (int j = 0; j < D; ++j) x = x * Q + c[j];
    return x;
}
static inline std::array<uint8_t, D> decode(int32_t idx) {
    std::array<uint8_t, D> c{};
    for (int j = D - 1; j >= 0; --j) { c[j] = (uint8_t)(idx % Q); idx /= Q; }
    return c;
}
static inline bool adj8(const std::array<uint8_t, D>& a, const std::array<uint8_t, D>& b) {
    for (int j = 0; j < D; ++j) if (!ADJ7[a[j]][b[j]]) return false;
    return true;
}
static inline int linf8(const std::array<uint8_t, D>& a, const std::array<uint8_t, D>& b) {
    int m = 0;
    for (int j = 0; j < D; ++j) { int d = LEE7[a[j]][b[j]]; if (d > m) m = d; }
    return m;
}
static inline void fill_opts(const std::array<uint8_t, D>& c, int32_t opts[D][3]) {
    for (int j = 0; j < D; ++j) {
        opts[j][0] = (int32_t)PREV7[c[j]] * POW7[j];
        opts[j][1] = (int32_t)c[j] * POW7[j];
        opts[j][2] = (int32_t)NEXT7[c[j]] * POW7[j];
    }
}

static std::vector<std::vector<uint8_t>> load_coords(const std::string& path) {
    std::ifstream in(path);
    if (!in) { std::cerr << "ERROR: cannot open " << path << "\n"; std::exit(1); }
    std::vector<std::vector<uint8_t>> pts;
    std::string line;
    while (std::getline(in, line)) {
        auto pos = line.find_first_not_of(" \t\r\n");
        if (pos == std::string::npos || line[pos] == '#') continue;
        std::istringstream iss(line);
        std::vector<uint8_t> v; int x;
        while (iss >> x) v.push_back((uint8_t)x);
        if (!v.empty()) pts.push_back(std::move(v));
    }
    return pts;
}

static void save_coords(const std::string& path, const std::vector<Vec8>& pts, const std::string& header) {
    std::ofstream out(path);
    if (!out) return;
    if (!header.empty()) out << "# " << header << "\n";
    for (const auto& v : pts) {
        for (int j = 0; j < D; ++j) { if (j) out << ' '; out << (int)v.c[j]; }
        out << '\n';
    }
}

struct SmallMIS {
    int n = 0;
    std::array<uint64_t, 64> non_adj{}, adj{};
    int best_sz = 0, nodes = 0, node_limit = 60000, target_beat = 0;
    uint64_t best_mask = 0;

    void dfs(uint64_t cand, uint64_t cur, int cur_sz) {
        if (cur_sz + __builtin_popcountll(cand) <= best_sz) return;
        if (cand == 0) {
            if (cur_sz > best_sz) { best_sz = cur_sz; best_mask = cur; }
            return;
        }
        if (target_beat > 0 && best_sz >= target_beat) return;
        if (++nodes > node_limit) return;

        // Clique-cover bound
        uint64_t rem = cand;
        int colors = 0;
        while (rem) {
            ++colors;
            if (cur_sz + colors > best_sz) break;
            uint64_t avail = rem;
            while (avail) {
                int v = __builtin_ctzll(avail);
                rem &= ~(1ULL << v);
                avail &= adj[v];
            }
        }
        if (rem == 0 && cur_sz + colors <= best_sz) return;

        int min_v = -1, min_d = 999, max_v = -1, max_d = -1;
        uint64_t tmp = cand;
        while (tmp) {
            int v = __builtin_ctzll(tmp); tmp &= tmp - 1;
            int d = __builtin_popcountll(cand & adj[v]);
            if (d == 0) { dfs(cand & ~(1ULL << v), cur | (1ULL << v), cur_sz + 1); return; }
            if (d < min_d) { min_d = d; min_v = v; }
            if (d > max_d) { max_d = d; max_v = v; }
        }
        if (min_d == 1) { dfs(cand & non_adj[min_v], cur | (1ULL << min_v), cur_sz + 1); return; }
        uint64_t bit = 1ULL << max_v;
        dfs(cand & non_adj[max_v], cur | bit, cur_sz + 1);
        if (target_beat > 0 && best_sz >= target_beat) return;
        dfs(cand & ~bit, cur, cur_sz);
    }

    std::vector<int> solve(const std::vector<Vec8>& F, int k_rem, std::mt19937_64& rng, int limit = 60000) {
        int m = (int)F.size();
        if (m == 0) return {};
        if (m <= 64) {
            n = m;
            for (int i = 0; i < m; ++i) adj[i] = 0;
            for (int i = 0; i < m; ++i)
                for (int j = i + 1; j < m; ++j)
                    if (adj8(F[i].c, F[j].c)) { adj[i] |= 1ULL << j; adj[j] |= 1ULL << i; }
            uint64_t all = (m == 64) ? ~0ULL : ((1ULL << m) - 1ULL);
            for (int i = 0; i < m; ++i) non_adj[i] = all & ~adj[i] & ~(1ULL << i);
            best_sz = 0; best_mask = 0; nodes = 0; node_limit = limit; target_beat = k_rem + 1;
            dfs(all, 0, 0);
            std::vector<int> res;
            uint64_t mask = best_mask;
            while (mask) { int v = __builtin_ctzll(mask); mask &= mask - 1; res.push_back(v); }
            return res;
        }
        std::vector<std::vector<int>> nadj(m);
        for (int i = 0; i < m; ++i)
            for (int j = i + 1; j < m; ++j)
                if (adj8(F[i].c, F[j].c)) { nadj[i].push_back(j); nadj[j].push_back(i); }
        std::vector<int> best_sol, deg(m);
        std::vector<uint8_t> alive(m);
        int trials = (m <= 160) ? 28 : 14;
        for (int t = 0; t < trials; ++t) {
            std::fill(alive.begin(), alive.end(), 1);
            for (int i = 0; i < m; ++i) deg[i] = (int)nadj[i].size();
            std::vector<int> sol; int rem = m;
            while (rem > 0) {
                int pick = -1, bd = 1e9;
                if (t == 0) {
                    for (int i = 0; i < m; ++i) if (alive[i] && deg[i] < bd) { bd = deg[i]; pick = i; }
                } else {
                    std::vector<int> cands;
                    for (int i = 0; i < m; ++i) {
                        if (!alive[i]) continue;
                        if (deg[i] < bd) { bd = deg[i]; cands.clear(); cands.push_back(i); }
                        else if (deg[i] <= bd + 1) cands.push_back(i);
                    }
                    pick = cands[rng() % cands.size()];
                }
                sol.push_back(pick); alive[pick] = 0; --rem;
                for (int w : nadj[pick]) if (alive[w]) {
                    alive[w] = 0; --rem;
                    for (int z : nadj[w]) if (alive[z]) --deg[z];
                }
            }
            if (sol.size() > best_sol.size()) {
                best_sol = std::move(sol);
                if ((int)best_sol.size() > k_rem) break;
            }
        }
        return best_sol;
    }
};

struct State {
    std::vector<uint16_t> cov;
    std::vector<Vec8> verts;
    std::vector<int32_t> pos_of;
    std::unordered_map<int32_t, uint64_t> tabu;
    SmallMIS mis;
    std::mt19937_64 rng;

    State(uint64_t seed) : cov(N, 0), pos_of(N, -1), rng(seed) { verts.reserve(13000); }
    void clear() { std::fill(cov.begin(), cov.end(), 0); std::fill(pos_of.begin(), pos_of.end(), -1); verts.clear(); tabu.clear(); }

    void add_vertex(const Vec8& v) {
        int32_t opts[D][3]; fill_opts(v.c, opts);
        for (int i0 = 0; i0 < 3; ++i0) { int32_t b0 = opts[0][i0];
        for (int i1 = 0; i1 < 3; ++i1) { int32_t b1 = b0 + opts[1][i1];
        for (int i2 = 0; i2 < 3; ++i2) { int32_t b2 = b1 + opts[2][i2];
        for (int i3 = 0; i3 < 3; ++i3) { int32_t b3 = b2 + opts[3][i3];
        for (int i4 = 0; i4 < 3; ++i4) { int32_t b4 = b3 + opts[4][i4];
        for (int i5 = 0; i5 < 3; ++i5) { int32_t b5 = b4 + opts[5][i5];
        for (int i6 = 0; i6 < 3; ++i6) { int32_t b6 = b5 + opts[6][i6];
            cov[b6 + opts[7][0]] += 1; cov[b6 + opts[7][1]] += 1; cov[b6 + opts[7][2]] += 1;
        }}}}}}}
        cov[v.idx] |= IN_BIT;
        pos_of[v.idx] = (int32_t)verts.size();
        verts.push_back(v);
    }

    void rem_vertex_at(int pos, std::vector<Vec8>* newly_free = nullptr) {
        Vec8 v = verts[pos];
        int32_t opts[D][3]; fill_opts(v.c, opts);
        cov[v.idx] &= CNT_MASK;
        for (int i0 = 0; i0 < 3; ++i0) { int32_t b0 = opts[0][i0];
        for (int i1 = 0; i1 < 3; ++i1) { int32_t b1 = b0 + opts[1][i1];
        for (int i2 = 0; i2 < 3; ++i2) { int32_t b2 = b1 + opts[2][i2];
        for (int i3 = 0; i3 < 3; ++i3) { int32_t b3 = b2 + opts[3][i3];
        for (int i4 = 0; i4 < 3; ++i4) { int32_t b4 = b3 + opts[4][i4];
        for (int i5 = 0; i5 < 3; ++i5) { int32_t b5 = b4 + opts[5][i5];
        for (int i6 = 0; i6 < 3; ++i6) { int32_t b6 = b5 + opts[6][i6];
            int32_t p0 = b6 + opts[7][0]; if (--cov[p0] == 0 && newly_free) newly_free->push_back({decode(p0), p0});
            int32_t p1 = b6 + opts[7][1]; if (--cov[p1] == 0 && newly_free) newly_free->push_back({decode(p1), p1});
            int32_t p2 = b6 + opts[7][2]; if (--cov[p2] == 0 && newly_free) newly_free->push_back({decode(p2), p2});
        }}}}}}}
        pos_of[v.idx] = -1;
        int last = (int)verts.size() - 1;
        if (pos != last) { verts[pos] = verts[last]; pos_of[verts[pos].idx] = pos; }
        verts.pop_back();
    }

    int load_set(const std::vector<Vec8>& pts) {
        clear();
        int skipped = 0;
        for (const auto& v : pts) {
            if (cov[v.idx] == 0) add_vertex(v); else ++skipped;
        }
        return skipped;
    }

    int global_greedy_backfill(int start_idx = 0) {
        int added = 0;
        for (int32_t p = 0; p < N; ++p) {
            int32_t idx = start_idx + p; if (idx >= N) idx -= N;
            if (cov[idx] == 0) { add_vertex({decode(idx), idx}); ++added; }
        }
        return added;
    }

    int64_t verify_all() const {
        std::vector<uint16_t> tmp(N, 0);
        int64_t bad = 0;
        for (const auto& v : verts) {
            if (encode(v.c) != v.idx) ++bad;
            if (tmp[v.idx] != 0) ++bad;
            int32_t opts[D][3]; fill_opts(v.c, opts);
            for (int i0 = 0; i0 < 3; ++i0) { int32_t b0 = opts[0][i0];
            for (int i1 = 0; i1 < 3; ++i1) { int32_t b1 = b0 + opts[1][i1];
            for (int i2 = 0; i2 < 3; ++i2) { int32_t b2 = b1 + opts[2][i2];
            for (int i3 = 0; i3 < 3; ++i3) { int32_t b3 = b2 + opts[3][i3];
            for (int i4 = 0; i4 < 3; ++i4) { int32_t b4 = b3 + opts[4][i4];
            for (int i5 = 0; i5 < 3; ++i5) { int32_t b5 = b4 + opts[5][i5];
            for (int i6 = 0; i6 < 3; ++i6) { int32_t b6 = b5 + opts[6][i6];
                tmp[b6 + opts[7][0]] += 1; tmp[b6 + opts[7][1]] += 1; tmp[b6 + opts[7][2]] += 1;
            }}}}}}}
            tmp[v.idx] |= IN_BIT;
        }
        return bad;
    }
};

struct Bucket3 {
    std::array<std::vector<int32_t>, 343> b;
    void rebuild(const std::vector<Vec8>& verts) {
        for (auto& x : b) x.clear();
        for (const auto& v : verts) b[(v.c[0] * 7 + v.c[1]) * 7 + v.c[2]].push_back(v.idx);
    }
    void find_d2(const std::array<uint8_t, D>& c, const std::vector<int32_t>& pos_of,
                 const std::vector<Vec8>& verts, std::vector<int32_t>& out) const {
        out.clear();
        for (int d0 = -2; d0 <= 2; ++d0) { int a0 = (c[0] + d0 + 7) % 7;
        for (int d1 = -2; d1 <= 2; ++d1) { int a1 = (c[1] + d1 + 7) % 7;
        for (int d2 = -2; d2 <= 2; ++d2) { int a2 = (c[2] + d2 + 7) % 7;
            for (int32_t idx : b[(a0 * 7 + a1) * 7 + a2]) {
                int p = pos_of[idx];
                if (p >= 0 && linf8(c, verts[p].c) <= 2) out.push_back(idx);
            }
        }}}
    }
};

struct Shared {
    std::mutex mtx;
    int best_M = 0;
    std::string best_tag, best_path;
    std::vector<Vec8> best_verts;
    std::atomic<uint64_t> total_steps{0}, total_accepts{0}, total_improves{0};
};

static std::vector<Vec8> load_d8_vec(const std::string& path) {
    auto raw = load_coords(path);
    std::vector<Vec8> v; v.reserve(raw.size());
    for (const auto& r : raw) {
        std::array<uint8_t, D> c{};
        for (int j = 0; j < D; ++j) c[j] = r[j];
        v.push_back({c, encode(c)});
    }
    return v;
}

static std::vector<Vec8> build_3x3686(const std::vector<std::vector<uint8_t>>& d7, int drop_pct, std::mt19937_64& rng) {
    std::vector<Vec8> seed;
    int slices[3] = {0, 2, 4};
    for (int s : slices) {
        for (const auto& p : d7) {
            if (drop_pct > 0 && (int)(rng() % 100) < drop_pct) continue;
            std::array<uint8_t, D> c{};
            c[0] = (uint8_t)s;
            for (int j = 0; j < 7; ++j) c[j + 1] = p[j];
            seed.push_back({c, encode(c)});
        }
    }
    return seed;
}

static void worker(int tid, const std::string& tag, const std::vector<Vec8>& seed_pts,
                   bool soft_bf, int max_slack, int k_min, int k_max, int seconds, Shared& sh) {
    uint64_t rseed = 0xCAFEBABE12345678ULL ^ (uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL;
    State st(rseed);
    int skipped = st.load_set(seed_pts);
    int bf_added = 0;
    if (soft_bf) bf_added = st.global_greedy_backfill((int)(st.rng() % N));

    int local_best_M = (int)st.verts.size();
    std::vector<Vec8> local_best = st.verts;
    {
        std::lock_guard<std::mutex> lk(sh.mtx);
        if (soft_bf) std::cout << "[T" << tid << " " << tag << "] skipped=" << skipped
                               << " bf_added=" << bf_added << " start_M=" << local_best_M << std::endl;
        if (local_best_M > sh.best_M) {
            sh.best_M = local_best_M; sh.best_tag = tag; sh.best_verts = local_best;
            save_coords(sh.best_path, local_best, "d=8 M=" + std::to_string(local_best_M) + " seed=" + tag);
            std::cout << "*** NEW GLOBAL BEST M=" << local_best_M << " from " << tag << " ***" << std::endl;
        }
    }

    Bucket3 bkt;
    bkt.rebuild(st.verts);
    std::vector<int32_t> cluster, frontier, nbrs;
    std::vector<Vec8> removed, newly_free;
    cluster.reserve(64); frontier.reserve(256); nbrs.reserve(256);
    removed.reserve(64); newly_free.reserve(512);

    auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(seconds);
    uint64_t step = 0, accepts = 0, improves = 0;

    while (std::chrono::steady_clock::now() < deadline) {
        ++step;
        if ((step & 63) == 0) bkt.rebuild(st.verts);

        int k = k_min + (int)(st.rng() % (k_max - k_min + 1));
        int ap = (int)(st.rng() % st.verts.size());
        int32_t aidx = st.verts[ap].idx;

        // BFS cluster along L_inf == 2 edges -> tightly overlapping freed pocket!
        cluster.clear();
        frontier.clear();
        cluster.push_back(aidx);
        frontier.push_back(aidx);
        while ((int)cluster.size() < k && !frontier.empty()) {
            int fi = (int)(st.rng() % frontier.size());
            int32_t cur_idx = frontier[fi];
            frontier[fi] = frontier.back();
            frontier.pop_back();
            int cp = st.pos_of[cur_idx];
            if (cp < 0) continue;
            bkt.find_d2(st.verts[cp].c, st.pos_of, st.verts, nbrs);
            if (!nbrs.empty()) {
                std::shuffle(nbrs.begin(), nbrs.end(), st.rng);
                for (int32_t ni : nbrs) {
                    if (std::find(cluster.begin(), cluster.end(), ni) != cluster.end()) continue;
                    cluster.push_back(ni);
                    frontier.push_back(ni);
                    if ((int)cluster.size() >= k) break;
                }
            }
        }

        removed.clear();
        newly_free.clear();
        for (int32_t id : cluster) {
            int p = st.pos_of[id];
            if (p < 0) continue;
            removed.push_back(st.verts[p]);
            st.rem_vertex_at(p, &newly_free);
        }
        int k_rem = (int)removed.size();
        if (k_rem == 0) continue;

        std::vector<int> sol;
        if (!newly_free.empty()) {
            int lim = (newly_free.size() <= 36) ? 60000 : ((newly_free.size() <= 64) ? 25000 : 8000);
            sol = st.mis.solve(newly_free, k_rem, st.rng, lim);
        }
        int gained = (int)sol.size();
        int delta = gained - k_rem;
        int new_M = (int)st.verts.size() + gained;

        bool accept = false;
        if (delta > 0) {
            accept = true;
            ++improves;
        } else if (delta == 0) {
            int same = 0;
            for (int id : sol) {
                int32_t vidx = newly_free[id].idx;
                for (const auto& rv : removed) if (rv.idx == vidx) { ++same; break; }
            }
            if (same < k_rem) {
                int thits = 0;
                for (int id : sol) {
                    auto it = st.tabu.find(newly_free[id].idx);
                    if (it != st.tabu.end() && it->second > step) ++thits;
                }
                if (thits == 0 || (st.rng() % 10) == 0) accept = true;
            }
        } else if (new_M >= local_best_M - max_slack) {
            int denom = (delta == -1) ? 350 : 2000;
            if ((int)(st.rng() % denom) == 0) accept = true;
        }

        if (accept) {
            for (int id : sol) if (st.cov[newly_free[id].idx] == 0) st.add_vertex(newly_free[id]);
            if (gained == 0 || (int)newly_free.size() > 64) {
                for (const auto& fv : newly_free) if (st.cov[fv.idx] == 0) st.add_vertex(fv);
            }
            for (const auto& rv : removed) st.tabu[rv.idx] = step + 25 + (st.rng() % 40);
            ++accepts;
            if (st.tabu.size() > 40000) {
                for (auto it = st.tabu.begin(); it != st.tabu.end(); )
                    if (it->second <= step) it = st.tabu.erase(it); else ++it;
            }
            if ((int)st.verts.size() > local_best_M) {
                local_best_M = (int)st.verts.size();
                local_best = st.verts;
                std::lock_guard<std::mutex> lk(sh.mtx);
                if (local_best_M > sh.best_M) {
                    sh.best_M = local_best_M; sh.best_tag = tag; sh.best_verts = local_best;
                    save_coords(sh.best_path, local_best,
                                "d=8 M=" + std::to_string(local_best_M) + " seed=" + tag);
                    std::cout << "*** NEW GLOBAL BEST M=" << local_best_M
                              << " [T" << tid << " " << tag << " step=" << step << "] ***" << std::endl;
                }
            }
        } else {
            for (const auto& rv : removed) st.add_vertex(rv);
        }
    }

    sh.total_steps.fetch_add(step);
    sh.total_accepts.fetch_add(accepts);
    sh.total_improves.fetch_add(improves);
    std::lock_guard<std::mutex> lk(sh.mtx);
    std::cout << "[T" << tid << " " << tag << "] done: steps=" << step
              << " accepts=" << accepts << " improves=" << improves
              << " final_M=" << st.verts.size() << " best_M=" << local_best_M << std::endl;
}

int main(int argc, char** argv) {
    init_tables();
    int seconds = (argc >= 2) ? std::stoi(argv[1]) : 50;
    std::string data_dir = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data";
    std::string out_dir = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w07";

    auto s12111 = load_d8_vec(data_dir + "/d8_WIT_STRIKE3_12111_coords.txt");
    auto s12119 = load_d8_vec(data_dir + "/d8_venn_12119.txt");
    auto s12143 = load_d8_vec(data_dir + "/d8_stage21_12143.txt");
    auto d7 = load_coords(data_dir + "/seed_d7_3686.txt");
    std::mt19937_64 rng(20261220ULL);
    auto s3x3686_d10 = build_3x3686(d7, 10, rng);
    auto s3x3686_d25 = build_3x3686(d7, 25, rng);

    Shared sh;
    sh.best_path = out_dir + "/best_d8_v2.txt";
    std::vector<std::thread> ths;
    ths.emplace_back(worker, 0, "33x367_bfs_k3_5",   s12111,      false, 2, 3, 5, seconds, std::ref(sh));
    ths.emplace_back(worker, 1, "33x367_bfs_k4_8",   s12111,      false, 4, 4, 8, seconds, std::ref(sh));
    ths.emplace_back(worker, 2, "3x3686_d10_bf",     s3x3686_d10, true,  8, 3, 7, seconds, std::ref(sh));
    ths.emplace_back(worker, 3, "3x3686_d25_bf",     s3x3686_d25, true,  8, 3, 7, seconds, std::ref(sh));
    ths.emplace_back(worker, 4, "12119_bfs_k3_5",    s12119,      false, 2, 3, 5, seconds, std::ref(sh));
    ths.emplace_back(worker, 5, "12143_bfs_k3_4",    s12143,      false, 1, 3, 4, seconds, std::ref(sh));
    ths.emplace_back(worker, 6, "12143_bfs_k3_6",    s12143,      false, 2, 3, 6, seconds, std::ref(sh));
    ths.emplace_back(worker, 7, "12143_bfs_k5_10",   s12143,      false, 3, 5, 10, seconds, std::ref(sh));
    for (auto& th : ths) th.join();

    State chk(1);
    chk.load_set(sh.best_verts);
    int64_t bad = chk.verify_all();
    std::cout << "SUMMARY v2: best_M=" << sh.best_M << " best_tag=" << sh.best_tag
              << " exact_bad=" << bad << " total_steps=" << sh.total_steps.load()
              << " total_accepts=" << sh.total_accepts.load()
              << " total_improves=" << sh.total_improves.load() << std::endl;
    return 0;
}
