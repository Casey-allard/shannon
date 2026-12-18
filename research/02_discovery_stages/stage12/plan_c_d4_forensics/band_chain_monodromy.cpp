// Inspect exact Aut(C_7^3) monodromy & conflict structure of N=115 (D_max=1) 243 chains,
// plus D_max=2 split census across all 1,016 orbits!

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <omp.h>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using u64 = uint64_t;
static constexpr u64 ALL49 = (1ULL << 49) - 1ULL;
static inline int popc(u64 x) { return __builtin_popcountll(x); }
static inline int ctz(u64 x) { return __builtin_ctzll(x); }

static std::array<u64, 49> CLOSED_NBR49;
static void init_graph() {
    for (int r = 0; r < 7; ++r)
        for (int c = 0; c < 7; ++c) {
            u64 m = 0;
            for (int dr : {-1, 0, 1})
                for (int dc : {-1, 0, 1})
                    m |= (1ULL << (((r + dr + 7) % 7) * 7 + ((c + dc + 7) % 7)));
            CLOSED_NBR49[r * 7 + c] = m;
        }
}
static inline bool is_indep_49(u64 x) {
    u64 m = x;
    while (m) { int v = ctz(m); m &= m - 1; if ((CLOSED_NBR49[v] & x) != (1ULL << v)) return false; }
    return true;
}

struct Set343 {
    u64 s[7];
    bool operator==(const Set343& o) const { for (int i=0;i<7;++i) if(s[i]!=o.s[i]) return false; return true; }
    bool operator<(const Set343& o) const { for (int i=0;i<7;++i) if(s[i]!=o.s[i]) return s[i]<o.s[i]; return false; }
};
struct Set343Hash {
    size_t operator()(const Set343& x) const noexcept {
        u64 h = 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 7; ++i) {
            u64 k = x.s[i] + 0x9e3779b97f4a7c15ULL;
            k = (k ^ (k >> 30)) * 0xbf58476d1ce4e5b9ULL;
            k = (k ^ (k >> 27)) * 0x94d049bb133111ebULL;
            h ^= k ^ (k >> 31); h = (h << 13) | (h >> 51);
        }
        return (size_t)h;
    }
};

static inline int count_conflicts_343(const Set343& a, const Set343& b) {
    // Count overlapping points + adjacent pairs between a and b in C_7^3
    std::vector<int> pa, pb;
    for (int z = 0; z < 7; ++z) {
        u64 ma = a.s[z]; while (ma) { int v = ctz(ma); ma &= ma - 1; pa.push_back(z * 49 + v); }
        u64 mb = b.s[z]; while (mb) { int v = ctz(mb); mb &= mb - 1; pb.push_back(z * 49 + v); }
    }
    int c = 0;
    for (int u : pa) {
        int u0 = u / 49, u1 = (u % 49) / 7, u2 = u % 7;
        for (int v : pb) {
            int v0 = v / 49, v1 = (v % 49) / 7, v2 = v % 7;
            auto adj = [](int x, int y) { int d = std::abs(x - y); return d <= 1 || d == 6; };
            if (adj(u0, v0) && adj(u1, v1) && adj(u2, v2)) c++;
        }
    }
    return c;
}

static const int PERMS6[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
struct Aut3 { uint8_t p, sm, t0, t1, t2; };

static inline int apply_aut3_pt(const Aut3& g, int v) {
    int c[3] = {v / 49, (v % 49) / 7, v % 7};
    int s0 = (g.sm & 1) ? 6 : 1, s1 = (g.sm & 2) ? 6 : 1, s2 = (g.sm & 4) ? 6 : 1;
    return ((s0 * c[PERMS6[g.p][0]] + g.t0) % 7) * 49 +
           ((s1 * c[PERMS6[g.p][1]] + g.t1) % 7) * 7 +
           ((s2 * c[PERMS6[g.p][2]] + g.t2) % 7);
}
static inline Set343 apply_aut3_set(const Aut3& g, const Set343& x) {
    Set343 out{};
    for (int z = 0; z < 7; ++z) {
        u64 m = x.s[z];
        while (m) { int v = ctz(m); m &= m - 1; int w = apply_aut3_pt(g, z * 49 + v); out.s[w / 49] |= (1ULL << (w % 49)); }
    }
    return out;
}
static inline Aut3 compose_aut3(const Aut3& a, const Aut3& b) {
    int z = apply_aut3_pt(a, apply_aut3_pt(b, 0));
    int zc[3] = {z / 49, (z % 49) / 7, z % 7};
    int basis[3] = {49, 7, 1}, tgt_ax[3]{}, tgt_sgn[3]{};
    for (int k = 0; k < 3; ++k) {
        int q = apply_aut3_pt(a, apply_aut3_pt(b, basis[k]));
        int qc[3] = {q / 49, (q % 49) / 7, q % 7};
        for (int i = 0; i < 3; ++i) {
            int d = (qc[i] - zc[i] + 7) % 7;
            if (d == 1 || d == 6) { tgt_ax[i] = k; tgt_sgn[i] = (d == 6) ? 1 : 0; }
        }
    }
    int p_idx = 0;
    for (int pi = 0; pi < 6; ++pi)
        if (PERMS6[pi][0] == tgt_ax[0] && PERMS6[pi][1] == tgt_ax[1] && PERMS6[pi][2] == tgt_ax[2]) { p_idx = pi; break; }
    return {(uint8_t)p_idx, (uint8_t)(tgt_sgn[0] | (tgt_sgn[1] << 1) | (tgt_sgn[2] << 2)),
            (uint8_t)zc[0], (uint8_t)zc[1], (uint8_t)zc[2]};
}
static inline Aut3 inv_aut3(const Aut3& g) {
    int p0 = PERMS6[g.p][0], p1 = PERMS6[g.p][1], p2 = PERMS6[g.p][2];
    int s[3] = {(g.sm & 1) ? 6 : 1, (g.sm & 2) ? 6 : 1, (g.sm & 4) ? 6 : 1};
    int inv_p[3]; inv_p[p0] = 0; inv_p[p1] = 1; inv_p[p2] = 2;
    int inv_pi = 0;
    for (int pi = 0; pi < 6; ++pi)
        if (PERMS6[pi][0] == inv_p[0] && PERMS6[pi][1] == inv_p[1] && PERMS6[pi][2] == inv_p[2]) { inv_pi = pi; break; }
    int tv[3] = {g.t0, g.t1, g.t2};
    return {(uint8_t)inv_pi,
            (uint8_t)(((s[inv_p[0]] == 6) ? 1 : 0) | ((s[inv_p[1]] == 6) ? 2 : 0) | ((s[inv_p[2]] == 6) ? 4 : 0)),
            (uint8_t)((7 - (s[inv_p[0]] * tv[inv_p[0]]) % 7) % 7),
            (uint8_t)((7 - (s[inv_p[1]] * tv[inv_p[1]]) % 7) % 7),
            (uint8_t)((7 - (s[inv_p[2]] * tv[inv_p[2]]) % 7) % 7)};
}
struct CanonAny { Set343 canon; Aut3 to_canon; int stab_size; };
static CanonAny canonicalize_any(const Set343& x) {
    std::vector<int> pts;
    for (int z = 0; z < 7; ++z) { u64 m = x.s[z]; while (m) { int v = ctz(m); m &= m - 1; pts.push_back(z * 49 + v); } }
    int k = (int)pts.size();
    std::vector<int> best_idx(k, 999), cur_idx(k);
    Aut3 best_g{}; int best_cnt = 0;
    for (int a = 0; a < k; ++a) {
        int ax = pts[a] / 49, ay = (pts[a] % 49) / 7, az = pts[a] % 7;
        for (int p = 0; p < 6; ++p) {
            int p0 = PERMS6[p][0], p1 = PERMS6[p][1], p2 = PERMS6[p][2];
            for (int sm = 0; sm < 8; ++sm) {
                int s0 = (sm & 1) ? 6 : 1, s1 = (sm & 2) ? 6 : 1, s2 = (sm & 4) ? 6 : 1;
                for (int i = 0; i < k; ++i) {
                    int c[3] = {pts[i] / 49, (pts[i] % 49) / 7, pts[i] % 7};
                    int d[3] = {(c[0] - ax + 7) % 7, (c[1] - ay + 7) % 7, (c[2] - az + 7) % 7};
                    cur_idx[i] = ((s0 * d[p0]) % 7) * 49 +
                                 ((s1 * d[p1]) % 7) * 7 +
                                 ((s2 * d[p2]) % 7);
                }
                std::sort(cur_idx.begin(), cur_idx.end());
                if (cur_idx < best_idx) {
                    best_idx = cur_idx; best_cnt = 1;
                    int sh[3] = {ax, ay, az};
                    best_g = {(uint8_t)p, (uint8_t)sm,
                              (uint8_t)((7 - (s0 * sh[p0]) % 7) % 7),
                              (uint8_t)((7 - (s1 * sh[p1]) % 7) % 7),
                              (uint8_t)((7 - (s2 * sh[p2]) % 7) % 7)};
                } else if (cur_idx == best_idx) best_cnt++;
            }
        }
    }
    Set343 canon{};
    for (int id : best_idx) canon.s[id / 49] |= (1ULL << (id % 49));
    return {canon, best_g, best_cnt};
}

int main() {
    omp_set_num_threads(10);
    init_graph();

    std::vector<Set343> ref_orbits(1016);
    std::vector<std::array<int, 33>> ref_pts(1016);
    {
        std::ifstream ifs("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt");
        std::string line; int oid = 0;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line); int id, stab, sz; iss >> id >> stab >> sz;
            Set343 m{}; for (int z = 0; z < 7; ++z) iss >> std::hex >> m.s[z] >> std::dec;
            ref_orbits[oid] = m;
            int n = 0; for (int z = 0; z < 7; ++z) { u64 w = m.s[z]; while (w) { int v = ctz(w); w &= w - 1; ref_pts[oid][n++] = z * 49 + v; } }
            oid++;
        }
    }

    std::array<std::array<uint8_t, 49>, 392> aut2_lut;
    int gi0 = 0;
    for (int sr : {1, 6}) for (int tr = 0; tr < 7; ++tr)
        for (int sc : {1, 6}) for (int tc = 0; tc < 7; ++tc)
            for (int sw : {0, 1}) {
                for (int v = 0; v < 49; ++v) {
                    int r1 = (sr * (v / 7) + tr) % 7, c1 = (sc * (v % 7) + tc) % 7;
                    if (sw) std::swap(r1, c1);
                    aut2_lut[gi0][v] = (uint8_t)(r1 * 7 + c1);
                }
                gi0++;
            }
    auto apply2_fast = [&](int gi, u64 m) -> u64 {
        u64 out = 0; while (m) { int v = ctz(m); m &= m - 1; out |= (1ULL << aut2_lut[gi][v]); } return out;
    };

    std::map<u64, std::vector<u64>> dict_canon_map;
    for (int oid = 0; oid < 1016; ++oid) {
        for (int ax = 0; ax < 3; ++ax) {
            std::array<u64, 7> sl{};
            for (int i = 0; i < 33; ++i) {
                int v = ref_pts[oid][i]; int c[3] = {v / 49, (v % 49) / 7, v % 7};
                sl[c[ax]] |= (1ULL << (c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3]));
            }
            for (int t = 0; t < 7; ++t) {
                u64 A = sl[t], B = sl[(t + 1) % 7], U = A | B, Ub = ~0ULL;
                for (int gi = 0; gi < 392; ++gi) Ub = std::min(Ub, apply2_fast(gi, U));
                auto& vec = dict_canon_map[Ub];
                for (int gi = 0; gi < 392; ++gi)
                    if (apply2_fast(gi, U) == Ub) { vec.push_back(apply2_fast(gi, A)); vec.push_back(apply2_fast(gi, B)); }
            }
        }
    }
    std::vector<u64> canon_U_list; std::unordered_map<u64, int> canon_U_id; std::vector<std::vector<uint16_t>> ac49_valid_loc(364);
    for (auto& kv : dict_canon_map) {
        std::sort(kv.second.begin(), kv.second.end()); kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end());
        int uid = (int)canon_U_list.size(); canon_U_id[kv.first] = uid; canon_U_list.push_back(kv.first);
        int bits[10], k = 0; u64 u = kv.first; while (u) { bits[k++] = ctz(u); u &= u - 1; }
        for (u64 m : kv.second) {
            uint16_t loc = 0; for (int i = 0; i < k; ++i) if ((m >> bits[i]) & 1ULL) loc |= (1 << i);
            ac49_valid_loc[uid].push_back(loc);
        }
    }
    struct OWI { int u_id[21], k[21], pmap[21][10]; };
    std::vector<OWI> win_info(1016);
    for (int oid = 0; oid < 1016; ++oid) {
        for (int ax = 0; ax < 3; ++ax) {
            std::array<u64, 7> sl{}; std::array<std::array<int, 49>, 7> idx_map; for (auto& row : idx_map) row.fill(-1);
            for (int i = 0; i < 33; ++i) {
                int v = ref_pts[oid][i]; int c[3] = {v / 49, (v % 49) / 7, v % 7};
                int rc = c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3]; sl[c[ax]] |= (1ULL << rc); idx_map[c[ax]][rc] = i;
            }
            for (int t = 0; t < 7; ++t) {
                int widx = ax * 7 + t; u64 U = sl[t] | sl[(t + 1) % 7], Ub = ~0ULL; int bgi = -1;
                for (int gi = 0; gi < 392; ++gi) { u64 im = apply2_fast(gi, U); if (im < Ub) { Ub = im; bgi = gi; } }
                win_info[oid].u_id[widx] = canon_U_id.at(Ub);
                int rc_to_oi[49]; std::fill(std::begin(rc_to_oi), std::end(rc_to_oi), -1);
                for (int rc = 0; rc < 49; ++rc) if ((U >> rc) & 1ULL) rc_to_oi[aut2_lut[bgi][rc]] = (idx_map[t][rc] >= 0) ? idx_map[t][rc] : idx_map[(t + 1) % 7][rc];
                int k = 0; u64 uu = Ub; while (uu) { int b = ctz(uu); uu &= uu - 1; win_info[oid].pmap[widx][k++] = rc_to_oi[b]; }
                win_info[oid].k[widx] = k;
            }
        }
    }

    auto find_splits = [&](int D_max, int min_a, int max_a) {
        std::vector<std::pair<int, u64>> res;
        #pragma omp parallel
        {
            std::vector<std::pair<int, u64>> loc;
            #pragma omp for schedule(dynamic, 4)
            for (int oid = 0; oid < 1016; ++oid) {
                const auto& wi = win_info[oid];
                u64 win_bm[21];
                for (int w = 0; w < 21; ++w) { u64 bm = 0; for (int i = 0; i < wi.k[w]; ++i) bm |= (1ULL << wi.pmap[w][i]); win_bm[w] = bm; }
                auto dfs = [&](auto&& self, u64 one_m, u64 zero_m, uint32_t gm, uint32_t bm) -> void {
                    while (true) {
                        int p1 = popc(one_m), p0 = popc(zero_m);
                        if (p1 > max_a || 33 - p0 < min_a || (one_m & zero_m)) return;
                        int bax[3] = {popc(bm & 0x7FU), popc((bm >> 7) & 0x7FU), popc((bm >> 14) & 0x7FU)};
                        if (bax[0] > D_max || bax[1] > D_max || bax[2] > D_max) return;
                        for (int ax = 0; ax < 3; ++ax) if (bax[ax] == D_max) gm |= ((0x7FU << (7 * ax)) & ~bm);
                        bool ch = false;
                        for (int w = 0; w < 21; ++w) {
                            if ((bm >> w) & 1U) continue;
                            uint16_t loc1 = 0, loc0 = 0; int k = wi.k[w];
                            for (int i = 0; i < k; ++i) {
                                int b = wi.pmap[w][i];
                                if ((one_m >> b) & 1ULL) loc1 |= (1 << i);
                                if ((zero_m >> b) & 1ULL) loc0 |= (1 << i);
                            }
                            uint16_t f1 = (1U << k) - 1U, f0 = f1; int cnt = 0;
                            for (uint16_t cand : ac49_valid_loc[wi.u_id[w]])
                                if ((cand & loc1) == loc1 && ((~cand) & loc0) == loc0) { f1 &= cand; f0 &= ~cand; cnt++; }
                            if (cnt == 0) { if ((gm >> w) & 1U) return; bm |= (1U << w); ch = true; break; }
                            if ((gm >> w) & 1U) {
                                for (int i = 0; i < k; ++i) {
                                    int b = wi.pmap[w][i];
                                    if ((f1 >> i) & 1U) if (!((one_m >> b) & 1ULL)) { one_m |= (1ULL << b); ch = true; }
                                    if ((f0 >> i) & 1U) if (!((zero_m >> b) & 1ULL)) { zero_m |= (1ULL << b); ch = true; }
                                }
                            }
                        }
                        if (!ch) break;
                    }
                    u64 det = one_m | zero_m;
                    if (popc(det) == 33) {
                        int p1 = popc(one_m);
                        if (p1 < min_a || p1 > max_a) return;
                        int bax[3] = {};
                        for (int w = 0; w < 21; ++w) {
                            uint16_t loc = 0;
                            for (int i = 0; i < wi.k[w]; ++i) if ((one_m >> wi.pmap[w][i]) & 1ULL) loc |= (1 << i);
                            bool ok = false;
                            for (uint16_t c : ac49_valid_loc[wi.u_id[w]]) if (c == loc) { ok = true; break; }
                            if (!ok) if (++bax[w / 7] > D_max) return;
                        }
                        loc.push_back({oid, one_m});
                        return;
                    }
                    uint32_t und = ((1U << 21) - 1U) & ~(gm | bm);
                    int bw = -1; double bsc = 1e9;
                    for (int w = 0; w < 21; ++w) {
                        if (!((und >> w) & 1U)) continue;
                        int rb = popc(win_bm[w] & ~det);
                        if (rb == 0) { gm |= (1U << w); continue; }
                        uint16_t loc1 = 0, loc0 = 0;
                        for (int i = 0; i < wi.k[w]; ++i) {
                            int b = wi.pmap[w][i];
                            if ((one_m >> b) & 1ULL) loc1 |= (1 << i);
                            if ((zero_m >> b) & 1ULL) loc0 |= (1 << i);
                        }
                        int cnt = 0;
                        for (uint16_t c : ac49_valid_loc[wi.u_id[w]]) if ((c & loc1) == loc1 && ((~c) & loc0) == loc0) cnt++;
                        double sc = (double)cnt / (double)(1 << rb);
                        if (sc < bsc) { bsc = sc; bw = w; }
                    }
                    if (bw >= 0) {
                        self(self, one_m, zero_m, gm | (1U << bw), bm);
                        self(self, one_m, zero_m, gm, bm | (1U << bw));
                        return;
                    }
                    int b = ctz(((1ULL << 33) - 1ULL) & ~det);
                    self(self, one_m | (1ULL << b), zero_m, gm, bm);
                    self(self, one_m, zero_m | (1ULL << b), gm, bm);
                };
                dfs(dfs, 0ULL, 0ULL, 0U, 0U);
            }
            #pragma omp critical
            res.insert(res.end(), loc.begin(), loc.end());
        }
        return res;
    };

    // 1. D_max=0, D_max=1, D_max=2 split census across ALL 1,016 orbits!
    auto sp0 = find_splits(0, 16, 17);
    auto sp1 = find_splits(1, 16, 17);
    auto sp2 = find_splits(2, 15, 18);
    std::cout << "D_max=0 (16/17) total splits: " << sp0.size() << "\n";
    std::cout << "D_max=1 (16/17) total splits: " << sp1.size() << "\n";
    std::map<int, int> sp2_by_a, sp2_by_oid;
    for (auto& pr : sp2) { sp2_by_a[popc(pr.second)]++; sp2_by_oid[pr.first]++; }
    std::cout << "D_max=2 (15..18) total splits: " << sp2.size() << " across " << sp2_by_oid.size() << " orbits | by |A|:";
    for (auto& kv : sp2_by_a) std::cout << " " << kv.first << ":" << kv.second;
    std::cout << "\n";

    // 2. Monodromy of the unique N=115 D_max=1 split (Orbit #206)!
    std::vector<Aut3> aut3_all;
    for (uint8_t p = 0; p < 6; ++p)
        for (uint8_t sm = 0; sm < 8; ++sm)
            for (uint8_t t0 = 0; t0 < 7; ++t0)
                for (uint8_t t1 = 0; t1 < 7; ++t1)
                    for (uint8_t t2 = 0; t2 < 7; ++t2)
                        aut3_all.push_back({p, sm, t0, t1, t2});

    assert(sp1.size() == 2);
    Set343 S0{}, S1{};
    int oid0 = sp1[0].first;
    u64 m0 = sp1[0].second;
    if (popc(m0) != 16) { oid0 = sp1[1].first; m0 = sp1[1].second; }
    for (int i = 0; i < 33; ++i) {
        int v = ref_pts[oid0][i];
        if ((m0 >> i) & 1ULL) S0.s[v / 49] |= (1ULL << (v % 49));
        else S1.s[v / 49] |= (1ULL << (v % 49));
    }
    std::cout << "N=115 unique 33-orbit: #" << oid0 << " mask=0x" << std::hex << m0 << std::dec << "\n";
    // Print bad windows of (S0, S1)
    for (int ax = 0; ax < 3; ++ax) {
        std::cout << "  ax=" << ax << " window sizes (S0|S1):";
        std::array<u64, 7> sl0{}, sl1{};
        for (int z = 0; z < 7; ++z) {
            u64 a = S0.s[z]; while(a){int v=ctz(a); a&=a-1; int c[3]={z,v/7,v%7}; sl0[c[ax]]|=(1ULL<<(c[(ax+1)%3]*7+c[(ax+2)%3]));}
            u64 b = S1.s[z]; while(b){int v=ctz(b); b&=b-1; int c[3]={z,v/7,v%7}; sl1[c[ax]]|=(1ULL<<(c[(ax+1)%3]*7+c[(ax+2)%3]));}
        }
        for (int t = 0; t < 7; ++t) {
            u64 u = sl0[t] | sl0[(t+1)%7] | sl1[t] | sl1[(t+1)%7];
            std::cout << " " << popc(u);
        }
        std::cout << "\n";
    }

    // Find ALL Aut3 elements g sending S1 -> S1_canon and S0 -> S0_canon!
    auto ca0 = canonicalize_any(S0), ca1 = canonicalize_any(S1);
    std::cout << "  |Stab(S0)|=" << ca0.stab_size << " |Stab(S1)|=" << ca1.stab_size << "\n";
    // Also: S1 (size 17) appears in (S0, S1) and (S1, S2) where (S1, S2) = sig(S1, S0)! Wait:
    // Because split(17, 16) is the EXACT reverse of split(16, 17)? Let's check!
    Set343 R_A{}, R_B{};
    int oid1 = (sp1[0].first == oid0 && popc(sp1[0].second) == 17) ? sp1[0].first : sp1[1].first;
    u64 m1 = (sp1[0].first == oid0 && popc(sp1[0].second) == 17) ? sp1[0].second : sp1[1].second;
    for (int i = 0; i < 33; ++i) {
        int v = ref_pts[oid1][i];
        if ((m1 >> i) & 1ULL) R_A.s[v / 49] |= (1ULL << (v % 49));
        else R_B.s[v / 49] |= (1ULL << (v % 49));
    }
    auto cR = canonicalize_any(R_A);
    // Map R_A -> S1 via g = inv(ca1.to_canon) o sig o cR.to_canon
    std::vector<Aut3> stab1;
    for (const auto& g : aut3_all) if (apply_aut3_set(g, ca1.canon) == ca1.canon) stab1.push_back(g);

    std::vector<Set343> s2_cands;
    std::vector<Aut3> step2_aut; // h sending S0 -> S2!
    for (const auto& sig : stab1) {
        Aut3 g_R_to_S1 = compose_aut3(inv_aut3(ca1.to_canon), compose_aut3(sig, cR.to_canon));
        Set343 S2 = apply_aut3_set(g_R_to_S1, R_B);
        s2_cands.push_back(S2);
        // Check if S2 == g_R_to_S1(R_B) == h(S0)? Wait: R_B is in same orbit as S0!
        auto c2 = canonicalize_any(S2);
        Aut3 h = compose_aut3(inv_aut3(c2.to_canon), ca0.to_canon);
        assert(apply_aut3_set(h, S0) == S2);
        step2_aut.push_back(h);
        std::cout << "  Step S0->S2 via Aut3: perm=" << (int)h.p << " sign=" << (int)h.sm
                  << " shift=(" << (int)h.t0 << "," << (int)h.t1 << "," << (int)h.t2 << ")\n";
    }

    // Check conflict counts across all 243 (S_6, S_0) closures!
    std::map<int, int> conf_hist;
    std::vector<Set343> cur_S6{S0};
    // Actually enumerate all 243 chains S0->S1->S2->S3->S4->S5->S6
    std::vector<Aut3> stab0;
    for (const auto& g : aut3_all) if (apply_aut3_set(g, ca0.canon) == ca0.canon) stab0.push_back(g);

    auto c0_canon_B = apply_aut3_set(ca0.to_canon, S1);
    auto ext_2 = [&](const Set343& X0, const Set343& X1) -> std::vector<Set343> {
        auto cx1 = canonicalize_any(X1);
        std::vector<Set343> out;
        for (const auto& sig : stab1) {
            Aut3 g = compose_aut3(inv_aut3(cx1.to_canon), compose_aut3(sig, cR.to_canon));
            out.push_back(apply_aut3_set(g, R_B));
        }
        (void)X0;
        return out;
    };
    auto ext_even_to_odd = [&](const Set343& X2) -> std::vector<Set343> {
        auto cx2 = canonicalize_any(X2);
        std::vector<Set343> out;
        for (const auto& sig : stab0) {
            Aut3 g = compose_aut3(inv_aut3(cx2.to_canon), sig);
            out.push_back(apply_aut3_set(g, c0_canon_B));
        }
        return out;
    };

    for (const auto& S2 : ext_2(S0, S1)) {
        for (const auto& S3 : ext_even_to_odd(S2)) {
            for (const auto& S4 : ext_2(S2, S3)) {
                for (const auto& S5 : ext_even_to_odd(S4)) {
                    for (const auto& S6 : ext_2(S4, S5)) {
                        int c = count_conflicts_343(S6, S0);
                        conf_hist[c]++;
                    }
                }
            }
        }
    }
    std::cout << "  Conflict count histogram between S_6 and S_0 across all 243 open chains:\n";
    for (auto& kv : conf_hist) std::cout << "    conflicts=" << kv.first << ": " << kv.second << " chains\n";
    return 0;
}
