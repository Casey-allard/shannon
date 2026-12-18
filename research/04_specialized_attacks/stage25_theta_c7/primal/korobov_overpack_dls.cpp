// Zero-Scramble Overpacked Korobov -> Optimal-Shift Floor-Peel -> Full-Torus DLS (d = 5, 6)
// + Localized Cross-Fiber Pocket Ruin-and-Recreate on d=6 (1,089) & d=7 Chiral (3,564)
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 korobov_overpack_dls.cpp -o korobov_overpack_dls

#include <omp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

static constexpr double L_TOR = 7.0;
static inline double wrap7(double x) { x = std::fmod(x, L_TOR); return (x < 0.0) ? (x + L_TOR) : x; }
static inline int add7(int a, int b) { int s = a + b; return (s >= 7) ? (s - 7) : s; }
static inline int neg7(int a) { return (a == 0) ? 0 : (7 - a); }

template <int D>
std::vector<std::array<uint8_t, D>> load_json_vertices(const std::string& path) {
    std::ifstream in(path);
    std::vector<std::array<uint8_t, D>> pts;
    if (!in) return pts;
    std::string line;
    while (std::getline(in, line)) {
        size_t pos = 0;
        while ((pos = line.find('[', pos)) != std::string::npos) {
            size_t end = line.find(']', pos + 1);
            if (end == std::string::npos) break;
            std::string sub = line.substr(pos + 1, end - pos - 1);
            if (sub.find('[') != std::string::npos) { pos += 1; continue; }
            std::array<uint8_t, D> pt{};
            std::stringstream ss(sub);
            int idx = 0, val = 0; char ch; bool ok = true;
            while (idx < D) {
                if (!(ss >> val)) { ok = false; break; }
                pt[idx++] = (uint8_t)((val % 7 + 7) % 7);
                if (idx < D) { if (!(ss >> ch) || ch != ',') { ok = false; break; } }
            }
            if (ok && idx == D) pts.push_back(pt);
            pos = end + 1;
        }
    }
    return pts;
}

template <int D>
bool verify_exact(const std::vector<std::array<uint8_t, D>>& pts, int& chiral_ov) {
    int m = (int)pts.size();
    std::vector<uint64_t> keys(m);
    for (int i = 0; i < m; ++i) {
        uint64_t k = 0; for (int j = 0; j < D; ++j) k = k * 7 + pts[i][j];
        keys[i] = k;
    }
    std::sort(keys.begin(), keys.end());
    for (int i = 1; i < m; ++i) if (keys[i] == keys[i - 1]) return false;
    chiral_ov = 0;
    for (int i = 0; i < m; ++i) {
        uint64_t nk = 0; for (int j = 0; j < D; ++j) nk = nk * 7 + neg7(pts[i][j]);
        if (std::binary_search(keys.begin(), keys.end(), nk)) ++chiral_ov;
    }
    bool ok = true;
    #pragma omp parallel for schedule(dynamic, 64) reduction(&&:ok)
    for (int i = 0; i < m; ++i) {
        if (!ok) continue;
        for (int k = i + 1; k < m; ++k) {
            bool conf = true;
            for (int j = 0; j < D; ++j) {
                int d = std::abs((int)pts[i][j] - (int)pts[k][j]);
                if (d > 3) d = 7 - d;
                if (d >= 2) { conf = false; break; }
            }
            if (conf) { ok = false; break; }
        }
    }
    return ok;
}

template <int D>
void save_json(const std::string& path, const std::vector<std::array<uint8_t, D>>& pts,
               int chiral_ov, const std::string& meta) {
    std::ofstream out(path);
    out << "{\n  \"d\": " << D << ",\n  \"size\": " << pts.size()
        << ",\n  \"rate\": " << std::pow((double)pts.size(), 1.0 / D)
        << ",\n  \"chiral_overlap\": " << chiral_ov
        << ",\n  \"meta\": \"" << meta << "\",\n  \"vertices\": [\n";
    for (size_t i = 0; i < pts.size(); ++i) {
        out << "    [";
        for (int j = 0; j < D; ++j) out << (int)pts[i][j] << (j + 1 < D ? "," : "");
        out << "]" << (i + 1 < pts.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
}

// Fast Korobov scan + best-shift discrete floor-peel (ZERO FIRE scrambling!)
template <int D>
struct KorobovCand {
    int m;
    std::array<int, D> a;
    double r_min;
};

template <int D>
std::vector<KorobovCand<D>> top_korobov(int m, int n_trials, int keep_top, uint64_t seed) {
    int half_m = m / 2;
    std::vector<KorobovCand<D>> all;
    #pragma omp parallel
    {
        std::mt19937_64 rng(seed + 1000003ULL * omp_get_thread_num());
        std::vector<KorobovCand<D>> loc;
        int cur_floor = 1;
        int per_t = n_trials / omp_get_num_threads();
        for (int t = 0; t < per_t; ++t) {
            std::array<int, D> a; a[0] = 1;
            for (int j = 1; j < D; ++j) a[j] = 1 + (int)(rng() % (m - 1));
            int cur_min = m;
            bool ok = true;
            for (int k = 1; k <= half_m; ++k) {
                int mx = 0;
                for (int j = 0; j < D; ++j) {
                    int v = (int)((1LL * k * a[j]) % m);
                    int d = (v <= half_m) ? v : (m - v);
                    if (d > mx) { mx = d; if (mx >= cur_min) break; }
                }
                if (mx < cur_floor) { ok = false; break; }
                if (mx < cur_min) cur_min = mx;
            }
            if (ok) {
                loc.push_back({m, a, (7.0 * cur_min) / (double)m});
                if ((int)loc.size() > keep_top * 4) {
                    std::nth_element(loc.begin(), loc.begin() + keep_top, loc.end(),
                                     [](const auto& x, const auto& y) { return x.r_min > y.r_min; });
                    loc.resize(keep_top);
                    cur_floor = std::max(cur_floor, (int)std::floor(loc.back().r_min * m / 7.0));
                }
            }
        }
        #pragma omp critical
        { all.insert(all.end(), loc.begin(), loc.end()); }
    }
    std::sort(all.begin(), all.end(), [](const auto& x, const auto& y) { return x.r_min > y.r_min; });
    if ((int)all.size() > keep_top) all.resize(keep_top);
    return all;
}

// Optimal shift floor-peel with optional gentle chiral sine shear (amp = 0 or small!)
template <int D>
std::vector<std::array<uint8_t, D>> optimal_floor_peel(const KorobovCand<D>& cand, int n_shifts,
                                                       double shear_amp, uint64_t seed) {
    int m = cand.m;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double sc = 7.0 / (double)m;

    std::vector<std::array<double, D>> base(m);
    for (int k = 0; k < m; ++k)
        for (int j = 0; j < D; ++j)
            base[k][j] = sc * (double)((1LL * k * cand.a[j]) % m);

    if (shear_amp > 0.0) {
        int ax = rng() % D, bx = (ax + 1 + (rng() % (D - 1))) % D;
        double phi = 2.0 * M_PI * u01(rng);
        for (int k = 0; k < m; ++k)
            base[k][ax] = wrap7(base[k][ax] + shear_amp * std::sin(2.0 * M_PI * base[k][bx] / L_TOR + phi));
    }

    std::vector<std::array<uint8_t, D>> best_pts;
    std::vector<std::array<uint8_t, D>> pts(m);

    for (int sh = 0; sh < n_shifts; ++sh) {
        double dlt[D];
        for (int j = 0; j < D; ++j) dlt[j] = (sh == 0) ? 0.137 : u01(rng);
        for (int k = 0; k < m; ++k)
            for (int j = 0; j < D; ++j) {
                int c = (int)std::floor(wrap7(base[k][j] + dlt[j])) % 7;
                pts[k][j] = (uint8_t)(c < 0 ? c + 7 : c);
            }
        // Build conflict graph among m points
        std::vector<std::vector<int>> adj(m);
        int nedges = 0;
        for (int i = 0; i < m; ++i)
            for (int k = i + 1; k < m; ++k) {
                bool conf = true;
                for (int j = 0; j < D; ++j) {
                    int dd = std::abs((int)pts[i][j] - (int)pts[k][j]);
                    if (dd > 3) dd = 7 - dd;
                    if (dd >= 2) { conf = false; break; }
                }
                if (conf) { adj[i].push_back(k); adj[k].push_back(i); ++nedges; }
            }
        std::vector<uint8_t> alive(m, 1);
        if (nedges > 0) {
            std::vector<int> deg(m);
            for (int i = 0; i < m; ++i) deg[i] = (int)adj[i].size();
            while (true) {
                int bu = -1, bd = 0;
                for (int i = 0; i < m; ++i) if (alive[i] && deg[i] > bd) { bd = deg[i]; bu = i; }
                if (bu == -1) break;
                alive[bu] = 0;
                for (int v : adj[bu]) if (alive[v]) --deg[v];
            }
        }
        std::vector<std::array<uint8_t, D>> cur;
        cur.reserve(m);
        for (int i = 0; i < m; ++i) if (alive[i]) cur.push_back(pts[i]);
        if (cur.size() > best_pts.size()) best_pts = std::move(cur);
    }
    return best_pts;
}

// Full-Torus DLS with Localized Ball Ruin-and-Recreate & Tight2 Ejection!
template <int D>
struct FullTorusDLS {
    static constexpr int N = (D == 5) ? 16807 : ((D == 6) ? 117649 : 823543);
    int p7[D];
    std::vector<uint8_t> in_set;
    std::vector<uint16_t> conf_cnt;
    std::vector<uint32_t> xor_conf;
    std::vector<int> active, active_pos;
    std::vector<int> free_list, free_pos;
    std::vector<int> tight1, tight1_pos;
    std::vector<int> tight2, tight2_pos;
    std::vector<uint32_t> pen;
    std::vector<int> tabu;

    FullTorusDLS()
        : in_set(N, 0), conf_cnt(N, 0), xor_conf(N, 0),
          active_pos(N, -1), free_pos(N, -1), tight1_pos(N, -1), tight2_pos(N, -1),
          pen(N, 0), tabu(N, 0) {
        p7[0] = 1; for (int j = 1; j < D; ++j) p7[j] = p7[j - 1] * 7;
    }

    inline void ladd(std::vector<int>& l, std::vector<int>& p, int u) {
        if (p[u] == -1) { p[u] = (int)l.size(); l.push_back(u); }
    }
    inline void lrem(std::vector<int>& l, std::vector<int>& p, int u) {
        int i = p[u]; if (i != -1) { int last = l.back(); l[i] = last; p[last] = i; l.pop_back(); p[u] = -1; }
    }
    inline int neg_id(int u) const {
        int res = 0, t = u;
        for (int j = 0; j < D; ++j) { int c = t % 7; t /= 7; res += (c == 0 ? 0 : (7 - c)) * p7[j]; }
        return res;
    }
    inline bool conflict(int u, int v) const {
        for (int j = 0; j < D; ++j) {
            int d = std::abs(((u / p7[j]) % 7) - ((v / p7[j]) % 7));
            if (d > 3) d = 7 - d;
            if (d >= 2) return false;
        }
        return true;
    }
    template <typename Fn>
    inline void for_nbrs(int u, Fn&& fn) const {
        int vals[D][3], tmp = u;
        for (int j = 0; j < D; ++j) {
            int x = tmp % 7; tmp /= 7;
            vals[j][0] = x * p7[j];
            vals[j][1] = ((x == 6) ? 0 : (x + 1)) * p7[j];
            vals[j][2] = ((x == 0) ? 6 : (x - 1)) * p7[j];
        }
        if constexpr (D == 5) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c) for (int e=0;e<3;++e) for (int f=0;f<3;++f)
                fn(vals[0][a]+vals[1][b]+vals[2][c]+vals[3][e]+vals[4][f]);
        } else if constexpr (D == 6) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c) for (int e=0;e<3;++e) for (int f=0;f<3;++f) for (int g=0;g<3;++g)
                fn(vals[0][a]+vals[1][b]+vals[2][c]+vals[3][e]+vals[4][f]+vals[5][g]);
        } else if constexpr (D == 7) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c) for (int e=0;e<3;++e) for (int f=0;f<3;++f) for (int g=0;g<3;++g) for (int h=0;h<3;++h)
                fn(vals[0][a]+vals[1][b]+vals[2][c]+vals[3][e]+vals[4][f]+vals[5][g]+vals[6][h]);
        }
    }

    void reset() {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf_cnt.begin(), conf_cnt.end(), 0);
        std::fill(xor_conf.begin(), xor_conf.end(), 0);
        std::fill(active_pos.begin(), active_pos.end(), -1);
        std::fill(tight1_pos.begin(), tight1_pos.end(), -1);
        std::fill(tight2_pos.begin(), tight2_pos.end(), -1);
        std::fill(pen.begin(), pen.end(), 0);
        std::fill(tabu.begin(), tabu.end(), 0);
        active.clear(); tight1.clear(); tight2.clear();
        free_list.resize(N);
        for (int i = 0; i < N; ++i) { free_list[i] = i; free_pos[i] = i; }
    }

    inline void add_v(int u) {
        in_set[u] = 1; active_pos[u] = (int)active.size(); active.push_back(u);
        for_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v];
            if (c == 0) { lrem(free_list, free_pos, v); if (!in_set[v]) ladd(tight1, tight1_pos, v); }
            else if (c == 1) { lrem(tight1, tight1_pos, v); if (!in_set[v]) ladd(tight2, tight2_pos, v); }
            else if (c == 2) lrem(tight2, tight2_pos, v);
            conf_cnt[v] = c + 1; xor_conf[v] ^= (uint32_t)u;
        });
    }
    inline void rem_v(int u) {
        in_set[u] = 0; int i = active_pos[u], last = active.back();
        active[i] = last; active_pos[last] = i; active.pop_back(); active_pos[u] = -1;
        for_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v]; conf_cnt[v] = c - 1; xor_conf[v] ^= (uint32_t)u;
            if (c == 1) { lrem(tight1, tight1_pos, v); ladd(free_list, free_pos, v); }
            else if (c == 2) { lrem(tight2, tight2_pos, v); if (!in_set[v]) ladd(tight1, tight1_pos, v); }
            else if (c == 3) { if (!in_set[v]) ladd(tight2, tight2_pos, v); }
        });
    }

    void fill_free(std::mt19937_64& rng, bool enforce_chiral) {
        while (!free_list.empty()) {
            int bu = -1; uint32_t bp = 0xFFFFFFFFU;
            int sz = (int)free_list.size();
            for (int s = 0; s < std::min(sz, 8); ++s) {
                int u = free_list[(sz <= 8) ? s : (int)(rng() % sz)];
                if (enforce_chiral && (neg_id(u) == u || in_set[neg_id(u)])) continue;
                if (pen[u] < bp) { bp = pen[u]; bu = u; }
            }
            if (bu == -1) {
                bool found = false;
                for (int u : free_list) {
                    if (neg_id(u) != u && !in_set[neg_id(u)]) { add_v(u); found = true; break; }
                }
                if (!found) break;
            } else add_v(bu);
        }
    }

    std::vector<std::array<uint8_t, D>> polish(const std::vector<std::array<uint8_t, D>>& init_pts,
                                               uint64_t seed, int max_steps, bool enforce_chiral,
                                               bool localized_pocket_mode = false) {
        std::mt19937_64 rng(seed);
        reset();
        for (const auto& pt : init_pts) {
            int id = 0; for (int j = 0; j < D; ++j) id += pt[j] * p7[j];
            if (conf_cnt[id] == 0) {
                if (!enforce_chiral || (neg_id(id) != id && !in_set[neg_id(id)])) add_v(id);
            }
        }
        fill_free(rng, enforce_chiral);
        std::vector<int> best = active;
        int plat = 0, pen_delay = 0;

        for (int st = 1; st <= max_steps; ++st) {
            // 1. Instant (1,2)-swap!
            bool imp = false;
            if (!tight1.empty()) {
                int nt = std::min((int)tight1.size(), 24);
                for (int t = 0; t < nt; ++t) {
                    int y = tight1[rng() % tight1.size()];
                    if (enforce_chiral && (neg_id(y) == y || in_set[neg_id(y)])) continue;
                    int x = (int)xor_conf[y];
                    int zf = -1;
                    for_nbrs(x, [&](int z) {
                        if (zf == -1 && z != y && z != x && conf_cnt[z] == 1 && !conflict(y, z)) {
                            if (!enforce_chiral || (neg_id(z) != z && !in_set[neg_id(z)] && neg_id(z) != y)) zf = z;
                        }
                    });
                    if (zf != -1) {
                        rem_v(x); add_v(y); add_v(zf);
                        fill_free(rng, enforce_chiral);
                        imp = true; plat = 0;
                        if (active.size() > best.size()) best = active;
                        break;
                    }
                }
            }
            if (imp) continue;

            // 2. Plateau (1,1)-swap
            if (plat < 20 && !tight1.empty()) {
                int by = -1; uint32_t bp = 0xFFFFFFFFU;
                int sz = (int)tight1.size();
                for (int s = 0; s < std::min(sz, 32); ++s) {
                    int y = tight1[rng() % sz];
                    if (tabu[y] > st) continue;
                    if (enforce_chiral && (neg_id(y) == y || in_set[neg_id(y)])) continue;
                    if (pen[y] < bp) { bp = pen[y]; by = y; }
                }
                if (by != -1) {
                    int x = (int)xor_conf[by];
                    rem_v(x); tabu[x] = st + 6 + (int)(rng() % 5);
                    add_v(by);
                    fill_free(rng, enforce_chiral);
                    ++plat;
                    if (active.size() > best.size()) { best = active; plat = 0; }
                    continue;
                }
            }

            // 3. Localized Pocket Ruin-and-Recreate OR Tight2 Ejection!
            for (int x : active) pen[x]++;
            if (++pen_delay >= 40) { pen_delay = 0; for (int i = 0; i < N; ++i) pen[i] >>= 1; }
            plat = 0;

            if (localized_pocket_mode && (st % 5 == 0)) {
                // Restore best half the time, then pick a tight2/tight3 off-fiber center w,
                // evict ALL active vertices within L_inf <= 2 of w, force-insert w, and refill!
                if ((rng() & 1) && active.size() < best.size()) {
                    reset();
                    for (int u : best) add_v(u);
                }
                int center = (!tight2.empty()) ? tight2[rng() % tight2.size()] : (int)(rng() % N);
                if (!enforce_chiral || (neg_id(center) != center && !in_set[neg_id(center)])) {
                    // Evict all active neighbors of center, plus 3-6 active vertices at dist <= 2 from center!
                    int cc[D]; int t = center;
                    for (int j = 0; j < D; ++j) { cc[j] = t % 7; t /= 7; }
                    std::vector<int> blk, near;
                    for_nbrs(center, [&](int v) { if (in_set[v]) blk.push_back(v); });
                    for (int u : active) {
                        int tu = u, dmax = 0;
                        for (int j = 0; j < D; ++j) {
                            int dd = std::abs((tu % 7) - cc[j]);
                            if (dd > 3) dd = 7 - dd;
                            if (dd > dmax) dmax = dd;
                            tu /= 7;
                        }
                        if (dmax == 2) near.push_back(u);
                    }
                    for (int b : blk) if (in_set[b]) { rem_v(b); tabu[b] = st + 10; }
                    std::shuffle(near.begin(), near.end(), rng);
                    int kn = std::min((int)near.size(), 4 + (int)(rng() % 6));
                    for (int i = 0; i < kn; ++i) if (in_set[near[i]]) { rem_v(near[i]); tabu[near[i]] = st + 10; }
                    if (conf_cnt[center] == 0) add_v(center);
                    fill_free(rng, enforce_chiral);
                    if (active.size() > best.size()) best = active;
                    continue;
                }
            }

            if (!tight2.empty()) {
                int by = -1; uint32_t bp = 0xFFFFFFFFU;
                int sz = (int)tight2.size();
                for (int s = 0; s < std::min(sz, 32); ++s) {
                    int y = tight2[rng() % sz];
                    if (tabu[y] > st) continue;
                    if (enforce_chiral && (neg_id(y) == y || in_set[neg_id(y)])) continue;
                    if (pen[y] < bp) { bp = pen[y]; by = y; }
                }
                if (by != -1) {
                    int b1 = -1, b2 = -1;
                    for_nbrs(by, [&](int v) { if (in_set[v]) { if (b1 == -1) b1 = v; else b2 = v; } });
                    if (b1 != -1 && b2 != -1) {
                        rem_v(b1); rem_v(b2); tabu[b1] = st + 7; tabu[b2] = st + 7;
                        add_v(by);
                        fill_free(rng, enforce_chiral);
                        if (active.size() > best.size()) best = active;
                        continue;
                    }
                }
            }
        }

        std::vector<std::array<uint8_t, D>> out(best.size());
        for (size_t i = 0; i < best.size(); ++i) {
            int t = best[i];
            for (int j = 0; j < D; ++j) { out[i][j] = (uint8_t)(t % 7); t /= 7; }
        }
        return out;
    }
};

template <int D>
void run_overpack_sweep(const std::vector<int>& m_list, int trials, int polish_steps,
                        int save_thresh, const std::string& prefix) {
    printf("\n=== ZERO-SCRAMBLE OVERPACKED KOROBOV -> OPTIMAL FLOOR-PEEL -> FULL-TORUS DLS (d=%d) ===\n", D);
    fflush(stdout);
    int global_best = 0, global_ch = -1;
    std::vector<std::array<uint8_t, D>> global_pts;

    for (int m : m_list) {
        auto cands = top_korobov<D>(m, trials, 12, 100003ULL * D + 997ULL * m);
        int best_peel = 0, best_pol = 0, best_ch = -1;
        std::vector<std::array<uint8_t, D>> bpts;

        #pragma omp parallel for schedule(dynamic, 1)
        for (int ci = 0; ci < (int)cands.size(); ++ci) {
            double sh_amp = (ci % 3 == 0) ? 0.0 : (0.04 * (ci % 3));
            auto peeled = optimal_floor_peel<D>(cands[ci], 64, sh_amp, 77777ULL * (ci + 1) + m);
            int psz0 = (int)peeled.size();
            FullTorusDLS<D> dls;
            auto pol = dls.polish(peeled, 999999ULL * (ci + 1) + m, polish_steps, false, false);
            int ch = -1;
            bool ok = verify_exact<D>(pol, ch);
            #pragma omp critical
            {
                if (psz0 > best_peel) best_peel = psz0;
                if (ok && (int)pol.size() > best_pol) {
                    best_pol = (int)pol.size(); best_ch = ch; bpts = std::move(pol);
                }
            }
        }
        printf("  [d=%d m=%4d top_r=%.4f] best_floor_peel=%4d -> FULL_DLS=%4d (r=%.6f, |S∩-S|=%d)\n",
               D, m, cands[0].r_min, best_peel, best_pol, std::pow((double)best_pol, 1.0 / D), best_ch);
        fflush(stdout);
        if (best_pol > global_best) { global_best = best_pol; global_ch = best_ch; global_pts = std::move(bpts); }
    }
    if (global_best >= save_thresh) {
        save_json<D>(prefix + "_best.json", global_pts, global_ch, "overpacked_korobov_floorpeel_dls");
        printf(">>> SAVED %s_best.json: size=%d (r=%.6f, |S∩-S|=%d)\n",
               prefix.c_str(), global_best, std::pow((double)global_best, 1.0 / D), global_ch);
        fflush(stdout);
    }
}

int main() {
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";

    // 1. d=5 Zero-Scramble Overpacked Korobov -> Floor-Peel -> DLS (calibration: can we beat 355..367 fresh?)
    run_overpack_sweep<5>({355, 367, 378, 390}, 2000000, 35000, 355, dir + "overpack_d5");

    // 2. d=6 Zero-Scramble Overpacked Korobov -> Floor-Peel -> DLS (target > 1,109!)
    run_overpack_sweep<6>({1090, 1130, 1170, 1210}, 2000000, 30000, 1090, dir + "overpack_d6");

    // 3. Localized Cross-Fiber Pocket Ruin-and-Recreate on d=6 (1,089) & d=7 Chiral (3,564)!
    printf("\n=== LOCALIZED CROSS-FIBER POCKET RUIN-AND-RECREATE (d=6 from 1,089 & d=7 from Chiral 3,564) ===\n");
    fflush(stdout);
    auto d6_seed = load_json_vertices<6>(dir + "d6_chiral_twisted_best.json");
    if (!d6_seed.empty()) {
        int b6 = 0, b6_ch = -1;
        std::vector<std::array<uint8_t, 6>> b6_pts;
        #pragma omp parallel for schedule(dynamic, 1)
        for (int r = 0; r < 12; ++r) {
            FullTorusDLS<6> dls;
            auto pol = dls.polish(d6_seed, 333333ULL * (r + 1), 60000, (r < 6), true);
            int ch = -1; bool ok = verify_exact<6>(pol, ch);
            #pragma omp critical
            {
                if (ok && (int)pol.size() > b6) { b6 = (int)pol.size(); b6_ch = ch; b6_pts = std::move(pol); }
            }
        }
        printf("  [d6 pocket-ruin from 1,089] BEST=%d (r=%.6f, |S∩-S|=%d)\n", b6, std::pow((double)b6, 1.0/6.0), b6_ch);
        if (b6 > 1089) save_json<6>(dir + "d6_pocket_best.json", b6_pts, b6_ch, "d6_pocket_ruin");
        fflush(stdout);
    }

    auto d7_seed = load_json_vertices<7>(dir + "d7_chiral_twisted_best.json");
    if (!d7_seed.empty()) {
        int b7 = 0, b7_ch = -1;
        std::vector<std::array<uint8_t, 7>> b7_pts;
        #pragma omp parallel for schedule(dynamic, 1)
        for (int r = 0; r < 12; ++r) {
            FullTorusDLS<7> dls;
            auto pol = dls.polish(d7_seed, 444444ULL * (r + 1), 25000, (r < 8), true);
            int ch = -1; bool ok = verify_exact<7>(pol, ch);
            #pragma omp critical
            {
                if (ok && (int)pol.size() > b7) { b7 = (int)pol.size(); b7_ch = ch; b7_pts = std::move(pol); }
            }
        }
        printf("  [d7 pocket-ruin from 3,564] BEST=%d (r=%.6f, |S∩-S|=%d)\n", b7, std::pow((double)b7, 1.0/7.0), b7_ch);
        if (b7 > 3564) save_json<7>(dir + "d7_pocket_best.json", b7_pts, b7_ch, "d7_pocket_ruin");
        fflush(stdout);
    }
    return 0;
}
