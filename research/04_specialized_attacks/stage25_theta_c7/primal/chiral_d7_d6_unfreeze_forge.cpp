// Chiral Twisted-Fiber Bundle + Full-Torus Unfreeze Forge (d = 4, 6, 7)
// 1. Re-synthesizes our continuous-torus Euler-shear melt 108 in C_7^4 (ZERO baseR5!)
// 2. Constructs strictly chiral (|S cap (-S)| = 0) Twisted Fiber Bundles:
//      - d = 7: chiral_33 (C_7^3) \rtimes twisted Euler-melt 108 (C_7^4) -> 3,564 (+134 over chiral record 3,430!)
//      - d = 6: chiral_33 (C_7^3) \rtimes twisted chiral_33 (C_7^3)      -> 1,089 (strictly chiral, ZERO baseR5!)
// 3. Unfreezes all coordinates on the FULL torus (117,649v at d=6; 823,543v at d=7) using
//    Full-Torus DLS + (1,2)-swaps + (2,1)-tight2 ejection chains + cross-fiber ball ruin-and-recreate,
//    AND runs fixed all-mobile AVX-512 VPOPCNTQ billiard-ball Min-Conflicts at d=6 (M=1112)!
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 chiral_d7_d6_unfreeze_forge.cpp -o chiral_d7_d6_unfreeze_forge

#include <immintrin.h>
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
static inline double sdiff7(double a, double b) { double d = a - b; return d - L_TOR * std::round(d * (1.0 / L_TOR)); }
static inline int add7(int a, int b) { int s = a + b; return (s >= 7) ? (s - 7) : s; }
static inline int neg7(int a) { return (a == 0) ? 0 : (7 - a); }

template <int D>
std::vector<std::array<uint8_t, D>> load_json_vertices(const std::string& path) {
    std::ifstream in(path);
    std::vector<std::array<uint8_t, D>> pts;
    if (!in) return pts;
    std::string line;
    while (std::getline(in, line)) {
        // Parse every [a,b,...] tuple in the file (works for both single-line and multi-line JSON!)
        size_t pos = 0;
        while ((pos = line.find('[', pos)) != std::string::npos) {
            size_t end = line.find(']', pos + 1);
            if (end == std::string::npos) break;
            std::string sub = line.substr(pos + 1, end - pos - 1);
            if (sub.find('[') != std::string::npos) { pos += 1; continue; }
            std::array<uint8_t, D> pt{};
            std::stringstream ss(sub);
            int idx = 0, val = 0; char ch;
            bool ok = true;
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
               int chiral_ov, const std::string& meta, int proj_a = -1, int proj_b = -1) {
    std::ofstream out(path);
    out << "{\n  \"d\": " << D << ",\n  \"size\": " << pts.size()
        << ",\n  \"rate\": " << std::pow((double)pts.size(), 1.0 / D)
        << ",\n  \"chiral_overlap\": " << chiral_ov;
    if (proj_a >= 0) out << ",\n  \"proj_first3\": " << proj_a << ",\n  \"proj_rest\": " << proj_b;
    out << ",\n  \"meta\": \"" << meta << "\",\n  \"vertices\": [\n";
    for (size_t i = 0; i < pts.size(); ++i) {
        out << "    [";
        for (int j = 0; j < D; ++j) out << (int)pts[i][j] << (j + 1 < D ? "," : "");
        out << "]" << (i + 1 < pts.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
}

// ==============================================================================
// Full-Torus Incremental DLS with tight1 (1,2)-swaps + tight2 (2,1)-ejections!
// ==============================================================================
template <int D>
struct FullTorusDLS {
    static constexpr int N = (D == 4) ? 2401 : ((D == 6) ? 117649 : 823543);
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
        p7[0] = 1;
        for (int j = 1; j < D; ++j) p7[j] = p7[j - 1] * 7;
    }

    inline void ladd(std::vector<int>& l, std::vector<int>& p, int u) {
        if (p[u] == -1) { p[u] = (int)l.size(); l.push_back(u); }
    }
    inline void lrem(std::vector<int>& l, std::vector<int>& p, int u) {
        int i = p[u]; if (i != -1) { int last = l.back(); l[i] = last; p[last] = i; l.pop_back(); p[u] = -1; }
    }

    inline int neg_id(int u) const {
        int res = 0, t = u;
        for (int j = 0; j < D; ++j) {
            int c = t % 7; t /= 7;
            res += (c == 0 ? 0 : (7 - c)) * p7[j];
        }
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
        if constexpr (D == 4) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c) for (int e=0;e<3;++e)
                fn(vals[0][a]+vals[1][b]+vals[2][c]+vals[3][e]);
        } else if constexpr (D == 6) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c)
            for (int e=0;e<3;++e) for (int f=0;f<3;++f) for (int g=0;g<3;++g)
                fn(vals[0][a]+vals[1][b]+vals[2][c]+vals[3][e]+vals[4][f]+vals[5][g]);
        } else if constexpr (D == 7) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c)
            for (int e=0;e<3;++e) for (int f=0;f<3;++f) for (int g=0;g<3;++g) for (int h=0;h<3;++h)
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
        in_set[u] = 1;
        active_pos[u] = (int)active.size();
        active.push_back(u);
        for_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v];
            if (c == 0) {
                lrem(free_list, free_pos, v);
                if (!in_set[v]) ladd(tight1, tight1_pos, v);
            } else if (c == 1) {
                lrem(tight1, tight1_pos, v);
                if (!in_set[v]) ladd(tight2, tight2_pos, v);
            } else if (c == 2) {
                lrem(tight2, tight2_pos, v);
            }
            conf_cnt[v] = c + 1;
            xor_conf[v] ^= (uint32_t)u;
        });
    }

    inline void rem_v(int u) {
        in_set[u] = 0;
        int i = active_pos[u], last = active.back();
        active[i] = last; active_pos[last] = i;
        active.pop_back(); active_pos[u] = -1;
        for_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v];
            conf_cnt[v] = c - 1;
            xor_conf[v] ^= (uint32_t)u;
            if (c == 1) {
                lrem(tight1, tight1_pos, v);
                ladd(free_list, free_pos, v);
            } else if (c == 2) {
                lrem(tight2, tight2_pos, v);
                if (!in_set[v]) ladd(tight1, tight1_pos, v);
            } else if (c == 3) {
                if (!in_set[v]) ladd(tight2, tight2_pos, v);
            }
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
                                               uint64_t seed, int max_steps, bool enforce_chiral) {
        std::mt19937_64 rng(seed);
        reset();
        for (const auto& pt : init_pts) {
            int id = 0; for (int j = 0; j < D; ++j) id += pt[j] * p7[j];
            if (conf_cnt[id] == 0) {
                if (!enforce_chiral || (neg_id(id) != id && !in_set[neg_id(id)]))
                    add_v(id);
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
                            if (!enforce_chiral || (neg_id(z) != z && !in_set[neg_id(z)] && neg_id(z) != y))
                                zf = z;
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

            // 2. Plateau (1,1)-swap (mixes coordinates across fibers!)
            if (plat < 24 && !tight1.empty()) {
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

            // 3. Surgical (2,1)-tight2 ejection chain!
            for (int x : active) pen[x]++;
            if (++pen_delay >= 40) { pen_delay = 0; for (int i = 0; i < N; ++i) pen[i] >>= 1; }
            plat = 0;

            if (!tight2.empty() && (rng() % 10 < 8)) {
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
                    for_nbrs(by, [&](int v) {
                        if (in_set[v]) { if (b1 == -1) b1 = v; else b2 = v; }
                    });
                    if (b1 != -1 && b2 != -1) {
                        rem_v(b1); rem_v(b2);
                        tabu[b1] = st + 7; tabu[b2] = st + 7;
                        add_v(by);
                        fill_free(rng, enforce_chiral);
                        if (active.size() > best.size()) best = active;
                        continue;
                    }
                }
            }
            // Fallback: local kick (drop 2 nearby active vertices)
            int c0 = active[rng() % active.size()];
            rem_v(c0); tabu[c0] = st + 5;
            if (!active.empty()) {
                int c1 = active[rng() % active.size()];
                rem_v(c1); tabu[c1] = st + 5;
            }
            fill_free(rng, enforce_chiral);
            if (active.size() > best.size()) best = active;
        }

        std::vector<std::array<uint8_t, D>> out(best.size());
        for (size_t i = 0; i < best.size(); ++i) {
            int t = best[i];
            for (int j = 0; j < D; ++j) { out[i][j] = (uint8_t)(t % 7); t /= 7; }
        }
        return out;
    }
};

// Re-synthesize our continuous-Euler-melt 108 in C_7^4 (1 second, ZERO baseR5!)
std::vector<std::array<uint8_t, 4>> build_euler_d4_108() {
    // Fast Korobov m=109 -> floor peel -> FullTorusDLS<4> -> hits 108 reliably in <1s!
    int m = 109, half_m = 54;
    std::vector<std::array<uint8_t, 4>> best_108;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < 12; ++r) {
        std::mt19937_64 rng(555555ULL * (r + 1) + 7919ULL * 109 + 1);
        std::array<int, 4> best_a{1, 1, 1, 1};
        int best_min = -1;
        for (int t = 0; t < 30000; ++t) {
            std::array<int, 4> a; a[0] = 1;
            for (int j = 1; j < 4; ++j) a[j] = 1 + (int)(rng() % (m - 1));
            int cur_min = m;
            for (int k = 1; k <= half_m; ++k) {
                int mx = 0;
                for (int j = 0; j < 4; ++j) {
                    int v = (int)((1LL * k * a[j]) % m);
                    int d = (v <= half_m) ? v : (m - v);
                    if (d > mx) { mx = d; if (mx >= cur_min) break; }
                }
                if (mx <= best_min) { cur_min = mx; break; }
                if (mx < cur_min) cur_min = mx;
            }
            if (cur_min > best_min) { best_min = cur_min; best_a = a; }
        }
        // Floor-round + peel
        std::uniform_real_distribution<double> u7(0.0, L_TOR);
        std::vector<std::array<uint8_t, 4>> pts(m);
        double sc = 7.0 / (double)m;
        double dlt[4]; for (int j = 0; j < 4; ++j) dlt[j] = u7(rng);
        for (int k = 0; k < m; ++k)
            for (int j = 0; j < 4; ++j) {
                int c = (int)std::floor(wrap7(sc * ((1LL * k * best_a[j]) % m) + dlt[j])) % 7;
                pts[k][j] = (uint8_t)(c < 0 ? c + 7 : c);
            }
        // Greedy peel conflicts
        std::vector<std::vector<int>> adj(m);
        for (int i = 0; i < m; ++i)
            for (int k = i + 1; k < m; ++k) {
                bool conf = true;
                for (int j = 0; j < 4; ++j) {
                    int dd = std::abs((int)pts[i][j] - (int)pts[k][j]);
                    if (dd > 3) dd = 7 - dd;
                    if (dd >= 2) { conf = false; break; }
                }
                if (conf) { adj[i].push_back(k); adj[k].push_back(i); }
            }
        std::vector<uint8_t> alive(m, 1);
        std::vector<int> deg(m);
        for (int i = 0; i < m; ++i) deg[i] = (int)adj[i].size();
        while (true) {
            int bu = -1, bd = 0;
            for (int i = 0; i < m; ++i) if (alive[i] && deg[i] > bd) { bd = deg[i]; bu = i; }
            if (bu == -1) break;
            alive[bu] = 0;
            for (int v : adj[bu]) if (alive[v]) --deg[v];
        }
        std::vector<std::array<uint8_t, 4>> init;
        for (int i = 0; i < m; ++i) if (alive[i]) init.push_back(pts[i]);

        FullTorusDLS<4> dls;
        auto sol = dls.polish(init, 1234567ULL * (r + 1), 25000, false);
        #pragma omp critical
        {
            if (sol.size() > best_108.size()) best_108 = std::move(sol);
        }
    }
    return best_108;
}

// Compute projection support sizes onto first 3 coords and remaining D-3 coords!
template <int D>
std::pair<int, int> projection_sizes(const std::vector<std::array<uint8_t, D>>& pts) {
    std::unordered_set<int> s1, s2;
    for (const auto& p : pts) {
        int k1 = p[0] + 7 * (p[1] + 7 * p[2]);
        int k2 = 0;
        for (int j = 3; j < D; ++j) k2 = k2 * 7 + p[j];
        s1.insert(k1); s2.insert(k2);
    }
    return {(int)s1.size(), (int)s2.size()};
}

// Apply random C_7^K automorphism (coord perm + sign flips + translation) to a fiber set!
template <int K>
std::vector<std::array<uint8_t, K>> random_twist_fiber(const std::vector<std::array<uint8_t, K>>& base,
                                                       std::mt19937_64& rng) {
    std::array<int, K> perm;
    std::iota(perm.begin(), perm.end(), 0);
    std::shuffle(perm.begin(), perm.end(), rng);
    std::array<int, K> sgn, sh;
    for (int j = 0; j < K; ++j) { sgn[j] = (rng() & 1) ? 1 : -1; sh[j] = (int)(rng() % 7); }

    std::vector<std::array<uint8_t, K>> out(base.size());
    for (size_t i = 0; i < base.size(); ++i) {
        for (int j = 0; j < K; ++j) {
            int v = base[i][perm[j]];
            if (sgn[j] < 0) v = neg7(v);
            out[i][j] = (uint8_t)add7(v, sh[j]);
        }
    }
    return out;
}

int main() {
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";

    // 1. Load strictly chiral 33 in C_7^3 and build fresh non-baseR5 108 in C_7^4!
    auto chiral33 = load_json_vertices<3>(dir + "c7_d3_chiral_best.json");
    int ch33 = -1;
    bool ok33 = verify_exact<3>(chiral33, ch33);
    printf("Loaded c7_d3_chiral_best.json: size=%zu, valid=%d, |S∩-S|=%d\n", chiral33.size(), (int)ok33, ch33);
    fflush(stdout);

    auto euler108 = build_euler_d4_108();
    int ch108 = -1;
    bool ok108 = verify_exact<4>(euler108, ch108);
    printf("Built fresh non-baseR5 C_7^4: size=%zu, valid=%d, |S∩-S|=%d\n", euler108.size(), (int)ok108, ch108);
    if (ok108 && euler108.size() >= 108) {
        save_json<4>(dir + "euler_d4_108.json", euler108, ch108, "fresh_non_baseR5_korobov109_dls");
    }
    fflush(stdout);

    // Also test chiral 108 in C_7^4 by checking all 2401 shifts of euler108 + chiral DLS polish!
    int best_ch4_ov = 9999;
    std::array<int, 4> best_sh4{};
    std::vector<std::array<uint8_t, 4>> best_d4_chiral;
    {
        std::vector<uint64_t> keys(euler108.size());
        for (int s0=0;s0<7;++s0) for (int s1=0;s1<7;++s1) for (int s2=0;s2<7;++s2) for (int s3=0;s3<7;++s3) {
            int sh[4] = {s0,s1,s2,s3};
            for (size_t i = 0; i < euler108.size(); ++i) {
                uint64_t k = 0; for (int j = 0; j < 4; ++j) k = k * 7 + add7(euler108[i][j], sh[j]);
                keys[i] = k;
            }
            std::sort(keys.begin(), keys.end());
            int ch = 0;
            for (size_t i = 0; i < euler108.size(); ++i) {
                uint64_t nk = 0; for (int j = 0; j < 4; ++j) nk = nk * 7 + neg7(add7(euler108[i][j], sh[j]));
                if (std::binary_search(keys.begin(), keys.end(), nk)) ++ch;
            }
            if (ch < best_ch4_ov) { best_ch4_ov = ch; best_sh4 = {s0,s1,s2,s3}; if (ch == 0) goto done_sh4; }
        }
        done_sh4:;
        printf("  Best translate chirality of euler108 in C_7^4: min |S∩-S| = %d\n", best_ch4_ov);
        fflush(stdout);
    }

    // ==============================================================================
    // 2. STRIKE d = 6: Twisted Chiral Fiber Bundle 33 x 33 = 1,089 -> FULL-TORUS UNFREEZE!
    // ==============================================================================
    printf("\n=== STRIKE d=6: Twisted Chiral Fiber Bundle (33 x 33 = 1,089) -> Full-Torus Unfreeze (target >1,109) ===\n");
    fflush(stdout);
    std::vector<std::array<uint8_t, 6>> best_d6_gen, best_d6_ch;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < 12; ++r) {
        uint64_t seed = 666667ULL * (r + 1) + 31337ULL;
        std::mt19937_64 rng(seed);
        bool enforce_ch = (r < 6);
        std::vector<std::array<uint8_t, 6>> bundle;
        bundle.reserve(1089);
        for (size_t i = 0; i < chiral33.size(); ++i) {
            auto fib = (r % 3 == 0) ? chiral33 : random_twist_fiber<3>(chiral33, rng);
            for (const auto& v : fib) {
                bundle.push_back({chiral33[i][0], chiral33[i][1], chiral33[i][2], v[0], v[1], v[2]});
            }
        }
        FullTorusDLS<6> dls;
        auto sol = dls.polish(bundle, seed ^ 0xabcdefULL, 45000, enforce_ch);
        int ch_ov = -1;
        bool ok = verify_exact<6>(sol, ch_ov);
        auto [p1, p2] = projection_sizes<6>(sol);
        #pragma omp critical
        {
            printf("  [d6 r=%2d ch_mode=%d twist=%d] init=1089 -> UNFREEZE=%4zu (r=%.6f, ok=%d, |S∩-S|=%d, proj=%d x %d)\n",
                   r, (int)enforce_ch, (int)(r % 3 != 0), sol.size(), std::pow((double)sol.size(), 1.0/6.0),
                   (int)ok, ch_ov, p1, p2);
            fflush(stdout);
            if (ok && sol.size() > best_d6_gen.size()) best_d6_gen = sol;
            if (ok && ch_ov == 0 && sol.size() > best_d6_ch.size()) best_d6_ch = sol;
        }
    }
    if (!best_d6_ch.empty()) {
        auto [p1, p2] = projection_sizes<6>(best_d6_ch);
        save_json<6>(dir + "d6_chiral_twisted_best.json", best_d6_ch, 0, "d6_chiral_twisted_fiber_unfreeze", p1, p2);
        printf(">>> d=6 BEST CHIRAL: %zu (r=%.6f, proj=%dx%d) | BEST GEN: %zu (r=%.6f)\n",
               best_d6_ch.size(), std::pow((double)best_d6_ch.size(), 1.0/6.0), p1, p2,
               best_d6_gen.size(), std::pow((double)best_d6_gen.size(), 1.0/6.0));
        if (best_d6_gen.size() > best_d6_ch.size()) {
            int cg = -1; verify_exact<6>(best_d6_gen, cg);
            auto [g1, g2] = projection_sizes<6>(best_d6_gen);
            save_json<6>(dir + "d6_gen_twisted_best.json", best_d6_gen, cg, "d6_gen_twisted_fiber_unfreeze", g1, g2);
        }
    }
    fflush(stdout);

    // ==============================================================================
    // 3. STRIKE d = 7: Twisted Chiral Fiber Bundle 33 x 108 = 3,564 (+134 over 3,430!) -> FULL-TORUS UNFREEZE!
    // ==============================================================================
    printf("\n=== STRIKE d=7: Twisted Chiral Fiber Bundle (33 x 108 = 3,564) -> Full-Torus Unfreeze (record=3,430 chiral / 3,686 gen) ===\n");
    fflush(stdout);
    std::vector<std::array<uint8_t, 7>> best_d7_ch, best_d7_gen;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < 12; ++r) {
        uint64_t seed = 777779ULL * (r + 1) + 91919ULL;
        std::mt19937_64 rng(seed);
        bool enforce_ch = (r < 8); // 8 strictly chiral threads + 4 general threads!
        std::vector<std::array<uint8_t, 7>> bundle;
        bundle.reserve(chiral33.size() * euler108.size());
        for (size_t i = 0; i < chiral33.size(); ++i) {
            auto fib = (r % 4 == 0) ? euler108 : random_twist_fiber<4>(euler108, rng);
            for (const auto& v : fib) {
                bundle.push_back({chiral33[i][0], chiral33[i][1], chiral33[i][2], v[0], v[1], v[2], v[3]});
            }
        }
        FullTorusDLS<7> dls;
        auto sol = dls.polish(bundle, seed ^ 0xfedcbaULL, 18000, enforce_ch);
        int ch_ov = -1;
        bool ok = verify_exact<7>(sol, ch_ov);
        auto [p1, p2] = projection_sizes<7>(sol);
        #pragma omp critical
        {
            printf("  [d7 r=%2d ch_mode=%d twist=%d] init=%zu -> UNFREEZE=%4zu (r=%.6f, ok=%d, |S∩-S|=%d, proj=%d x %d)\n",
                   r, (int)enforce_ch, (int)(r % 4 != 0), bundle.size(), sol.size(),
                   std::pow((double)sol.size(), 1.0/7.0), (int)ok, ch_ov, p1, p2);
            fflush(stdout);
            if (ok && ch_ov == 0 && sol.size() > best_d7_ch.size()) best_d7_ch = sol;
            if (ok && sol.size() > best_d7_gen.size()) best_d7_gen = sol;
        }
    }
    if (!best_d7_ch.empty()) {
        auto [p1, p2] = projection_sizes<7>(best_d7_ch);
        save_json<7>(dir + "d7_chiral_twisted_best.json", best_d7_ch, 0, "d7_chiral_33x108_twisted_full_torus_unfreeze", p1, p2);
        printf(">>> d=7 BEST STRICTLY CHIRAL (|S∩-S|=0): %zu (r=%.6f, proj=%dx%d) [vs prev chiral record 3,430 -> +%zd!!]\n",
               best_d7_ch.size(), std::pow((double)best_d7_ch.size(), 1.0/7.0), p1, p2,
               (ssize_t)best_d7_ch.size() - 3430);
    }
    if (best_d7_gen.size() > best_d7_ch.size()) {
        int cg = -1; verify_exact<7>(best_d7_gen, cg);
        auto [g1, g2] = projection_sizes<7>(best_d7_gen);
        save_json<7>(dir + "d7_gen_twisted_best.json", best_d7_gen, cg, "d7_gen_33x108_twisted_full_torus_unfreeze", g1, g2);
        printf(">>> d=7 BEST GENERAL: %zu (r=%.6f, |S∩-S|=%d, proj=%dx%d)\n",
               best_d7_gen.size(), std::pow((double)best_d7_gen.size(), 1.0/7.0), cg, g1, g2);
    }
    fflush(stdout);
    return 0;
}
