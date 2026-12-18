// Full-Torus Chiral & General DLS Polish on Non-Product Port-Coupled Champions:
//   d=6: d6_h6_3x3_champion.json (1,095, proj 68x68 -> attack >1,109!)
//   d=7: d7_h6_3x4_champion.json (3,570, proj 68x219 -> push higher!)
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 polish_champions.cpp -o polish_champions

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

static inline int neg7(int a) { return (a == 0) ? 0 : (7 - a); }

template <int D>
std::vector<std::array<uint8_t, D>> load_json_vertices(const std::string& path) {
    std::ifstream in(path);
    std::vector<std::array<uint8_t, D>> pts;
    if (!in) return pts;
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    auto vpos = content.find("\"vertices\"");
    if (vpos == std::string::npos) return pts;
    size_t pos = content.find('[', vpos);
    if (pos == std::string::npos) return pts;
    pos += 1;
    while ((pos = content.find('[', pos)) != std::string::npos) {
        size_t end = content.find(']', pos + 1);
        if (end == std::string::npos) break;
        std::string sub = content.substr(pos + 1, end - pos - 1);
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
    std::unordered_set<int> s1, s2;
    for (const auto& p : pts) {
        int k1 = p[0] + 7 * (p[1] + 7 * p[2]);
        int k2 = 0; for (int j = 3; j < D; ++j) k2 = k2 * 7 + p[j];
        s1.insert(k1); s2.insert(k2);
    }
    std::ofstream out(path);
    out << "{\n  \"d\": " << D << ",\n  \"size\": " << pts.size()
        << ",\n  \"rate\": " << std::pow((double)pts.size(), 1.0 / D)
        << ",\n  \"chiral_overlap\": " << chiral_ov
        << ",\n  \"proj_first3\": " << s1.size()
        << ",\n  \"proj_rest\": " << s2.size()
        << ",\n  \"meta\": \"" << meta << "\",\n  \"vertices\": [\n";
    for (size_t i = 0; i < pts.size(); ++i) {
        out << "    [";
        for (int j = 0; j < D; ++j) out << (int)pts[i][j] << (j + 1 < D ? "," : "");
        out << "]" << (i + 1 < pts.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
}

template <int D>
struct FullTorusDLS {
    static constexpr int N = (D == 6) ? 117649 : 823543;
    int p7[D];
    std::vector<uint8_t> in_set;
    std::vector<uint16_t> conf_cnt;
    std::vector<uint32_t> xor_conf;
    std::vector<int> active, active_pos, free_list, free_pos, tight1, tight1_pos, tight2, tight2_pos;
    std::vector<uint32_t> pen;
    std::vector<int> tabu;

    FullTorusDLS()
        : in_set(N, 0), conf_cnt(N, 0), xor_conf(N, 0),
          active_pos(N, -1), free_pos(N, -1), tight1_pos(N, -1), tight2_pos(N, -1), pen(N, 0), tabu(N, 0) {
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
        if constexpr (D == 6) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c) for (int e=0;e<3;++e) for (int f=0;f<3;++f) for (int g=0;g<3;++g)
                fn(vals[0][a]+vals[1][b]+vals[2][c]+vals[3][e]+vals[4][f]+vals[5][g]);
        } else {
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
                                               uint64_t seed, int max_steps, bool enforce_chiral) {
        std::mt19937_64 rng(seed);
        reset();
        for (const auto& pt : init_pts) {
            int id = 0; for (int j = 0; j < D; ++j) id += pt[j] * p7[j];
            if (conf_cnt[id] == 0) add_v(id);
        }
        fill_free(rng, enforce_chiral);
        std::vector<int> best = active;
        int plat = 0, pen_delay = 0;

        for (int st = 1; st <= max_steps; ++st) {
            bool imp = false;
            if (!tight1.empty()) {
                int nt = std::min((int)tight1.size(), 32);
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
            for (int x : active) pen[x]++;
            if (++pen_delay >= 40) { pen_delay = 0; for (int i = 0; i < N; ++i) pen[i] >>= 1; }
            plat = 0;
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

int main() {
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";

    auto s6 = load_json_vertices<6>(dir + "d6_h6_3x3_champion.json");
    printf("Loaded d6_h6_3x3_champion: %zu verts -> polishing 12T on full 6D torus...\n", s6.size());
    fflush(stdout);
    std::vector<std::array<uint8_t, 6>> best6 = s6;
    int best6_ch = 0;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < 12; ++r) {
        FullTorusDLS<6> dls;
        auto pol = dls.polish(s6, 123456ULL * (r + 1), 80000, (r < 6));
        int ch = -1; bool ok = verify_exact<6>(pol, ch);
        #pragma omp critical
        {
            printf("  [d6 r=%2d ch_mode=%d] %zu -> %zu (r=%.6f, ok=%d, |S∩-S|=%d)\n",
                   r, (int)(r < 6), s6.size(), pol.size(), std::pow((double)pol.size(), 1.0/6.0), (int)ok, ch);
            fflush(stdout);
            if (ok && pol.size() > best6.size()) { best6 = pol; best6_ch = ch; }
        }
    }
    if (best6.size() > s6.size()) {
        save_json<6>(dir + "d6_h6_3x3_polished_champion.json", best6, best6_ch, "d6_h6_3x3_full_torus_polished");
        printf(">>> UPGRADED d=6 CHAMPION: %zu -> %zu (r=%.6f, |S∩-S|=%d)!\n",
               s6.size(), best6.size(), std::pow((double)best6.size(), 1.0/6.0), best6_ch);
    }

    auto s7 = load_json_vertices<7>(dir + "d7_h6_3x4_champion.json");
    printf("\nLoaded d7_h6_3x4_champion: %zu verts -> polishing 12T on full 7D torus...\n", s7.size());
    fflush(stdout);
    std::vector<std::array<uint8_t, 7>> best7_ch = s7, best7_gen = s7;
    int best7_gen_ch = 0;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < 12; ++r) {
        FullTorusDLS<7> dls;
        auto pol = dls.polish(s7, 987654ULL * (r + 1), 35000, (r < 8));
        int ch = -1; bool ok = verify_exact<7>(pol, ch);
        #pragma omp critical
        {
            printf("  [d7 r=%2d ch_mode=%d] %zu -> %zu (r=%.6f, ok=%d, |S∩-S|=%d)\n",
                   r, (int)(r < 8), s7.size(), pol.size(), std::pow((double)pol.size(), 1.0/7.0), (int)ok, ch);
            fflush(stdout);
            if (ok && ch == 0 && pol.size() > best7_ch.size()) best7_ch = pol;
            if (ok && pol.size() > best7_gen.size()) { best7_gen = pol; best7_gen_ch = ch; }
        }
    }
    if (best7_ch.size() > s7.size()) {
        save_json<7>(dir + "d7_h6_3x4_chiral_polished_champion.json", best7_ch, 0, "d7_h6_3x4_chiral_full_torus_polished");
        printf(">>> UPGRADED d=7 CHIRAL CHAMPION: %zu -> %zu (r=%.6f, |S∩-S|=0)!\n",
               s7.size(), best7_ch.size(), std::pow((double)best7_ch.size(), 1.0/7.0));
    }
    if (best7_gen.size() > best7_ch.size()) {
        save_json<7>(dir + "d7_h6_3x4_gen_polished_champion.json", best7_gen, best7_gen_ch, "d7_h6_3x4_gen_full_torus_polished");
        printf(">>> UPGRADED d=7 GENERAL CHAMPION: %zu -> %zu (r=%.6f, |S∩-S|=%d)!\n",
               s7.size(), best7_gen.size(), std::pow((double)best7_gen.size(), 1.0/7.0), best7_gen_ch);
    }
    return 0;
}
