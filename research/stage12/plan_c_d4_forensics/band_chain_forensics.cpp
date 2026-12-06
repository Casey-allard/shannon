// Exact band-chain survival curve & forensic depth profiler for C_7^4 (N=115, D_max=1).
// Logs exact number of surviving (B_0), (B_0,B_1), ..., (B_0..B_5) chains and where mod-7 closure fails!

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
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

static inline u64 closed_nbr49(u64 x) {
    u64 out = 0;
    while (x) { int v = ctz(x); x &= x - 1; out |= CLOSED_NBR49[v]; }
    return out;
}

static inline bool is_indep_49(u64 x) {
    u64 m = x;
    while (m) {
        int v = ctz(m); m &= m - 1;
        if ((CLOSED_NBR49[v] & x) != (1ULL << v)) return false;
    }
    return true;
}

struct Set343 {
    u64 s[7];
    bool operator==(const Set343& o) const {
        for (int i = 0; i < 7; ++i) if (s[i] != o.s[i]) return false;
        return true;
    }
    bool operator<(const Set343& o) const {
        for (int i = 0; i < 7; ++i) if (s[i] != o.s[i]) return s[i] < o.s[i];
        return false;
    }
};

struct Set343Hash {
    size_t operator()(const Set343& x) const noexcept {
        u64 h = 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 7; ++i) {
            u64 k = x.s[i] + 0x9e3779b97f4a7c15ULL;
            k = (k ^ (k >> 30)) * 0xbf58476d1ce4e5b9ULL;
            k = (k ^ (k >> 27)) * 0x94d049bb133111ebULL;
            h ^= k ^ (k >> 31);
            h = (h << 13) | (h >> 51);
        }
        return (size_t)h;
    }
};

static inline int pop343(const Set343& x) {
    int t = 0; for (int i = 0; i < 7; ++i) t += popc(x.s[i]); return t;
}
static inline Set343 or343(const Set343& a, const Set343& b) {
    Set343 r; for (int i = 0; i < 7; ++i) r.s[i] = a.s[i] | b.s[i]; return r;
}
static inline bool disjoint343(const Set343& a, const Set343& b) {
    for (int i = 0; i < 7; ++i) if (a.s[i] & b.s[i]) return false;
    return true;
}
static inline bool is_indep_343(const Set343& x) {
    for (int i = 0; i < 7; ++i) {
        u64 a = x.s[i], b = x.s[(i + 1) % 7];
        if ((a & ~ALL49) || (a & b) || !is_indep_49(a | b)) return false;
    }
    return true;
}
static inline Set343 closed_nbr343(const Set343& x) {
    Set343 out{};
    for (int z = 0; z < 7; ++z) {
        if (!x.s[z]) continue;
        u64 n = closed_nbr49(x.s[z]);
        out.s[(z + 6) % 7] |= n;
        out.s[z] |= n;
        out.s[(z + 1) % 7] |= n;
    }
    return out;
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
        while (m) {
            int v = ctz(m); m &= m - 1;
            int w = apply_aut3_pt(g, z * 49 + v);
            out.s[w / 49] |= (1ULL << (w % 49));
        }
    }
    return out;
}

static inline Aut3 compose_aut3(const Aut3& a, const Aut3& b) {
    int z = apply_aut3_pt(a, apply_aut3_pt(b, 0));
    int zc[3] = {z / 49, (z % 49) / 7, z % 7};
    int basis[3] = {49, 7, 1};
    int tgt_ax[3]{}, tgt_sgn[3]{};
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
    for (int z = 0; z < 7; ++z) {
        u64 m = x.s[z];
        while (m) { int v = ctz(m); m &= m - 1; pts.push_back(z * 49 + v); }
    }
    int k = (int)pts.size();
    std::vector<int> best_idx(k, 999), cur_idx(k);
    Aut3 best_g{};
    int best_cnt = 0;
    for (int a = 0; a < k; ++a) {
        int ax = pts[a] / 49, ay = (pts[a] % 49) / 7, az = pts[a] % 7;
        for (int p = 0; p < 6; ++p) {
            int p0 = PERMS6[p][0], p1 = PERMS6[p][1], p2 = PERMS6[p][2];
            for (int sm = 0; sm < 8; ++sm) {
                int s0 = (sm & 1) ? 6 : 1, s1 = (sm & 2) ? 6 : 1, s2 = (sm & 4) ? 6 : 1;
                for (int i = 0; i < k; ++i) {
                    int c[3] = {pts[i] / 49, (pts[i] % 49) / 7, pts[i] % 7};
                    cur_idx[i] = ((s0 * (c[p0] - ax + 7)) % 7) * 49 +
                                 ((s1 * (c[p1] - ay + 7)) % 7) * 7 +
                                 ((s2 * (c[p2] - az + 7)) % 7);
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
    const int target_N = 115;
    const int D_max = 1;

    std::vector<Set343> ref_orbits(1016);
    std::vector<std::array<int, 33>> ref_pts(1016);
    {
        std::ifstream ifs("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt");
        assert(ifs.good());
        std::string line;
        int oid = 0;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            int id, stab, sz; iss >> id >> stab >> sz;
            Set343 m{};
            for (int z = 0; z < 7; ++z) iss >> std::hex >> m.s[z] >> std::dec;
            ref_orbits[oid] = m;
            int n = 0;
            for (int z = 0; z < 7; ++z) {
                u64 w = m.s[z];
                while (w) { int v = ctz(w); w &= w - 1; ref_pts[oid][n++] = z * 49 + v; }
            }
            oid++;
        }
        assert(oid == 1016);
    }

    // Build aut2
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
        u64 out = 0;
        while (m) { int v = ctz(m); m &= m - 1; out |= (1ULL << aut2_lut[gi][v]); }
        return out;
    };

    std::map<u64, std::vector<u64>> dict_canon_map;
    for (int oid = 0; oid < 1016; ++oid) {
        for (int ax = 0; ax < 3; ++ax) {
            std::array<u64, 7> sl{};
            for (int i = 0; i < 33; ++i) {
                int v = ref_pts[oid][i];
                int c[3] = {v / 49, (v % 49) / 7, v % 7};
                sl[c[ax]] |= (1ULL << (c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3]));
            }
            for (int t = 0; t < 7; ++t) {
                u64 A = sl[t], B = sl[(t + 1) % 7], U = A | B;
                u64 Ub = ~0ULL;
                for (int gi = 0; gi < 392; ++gi) Ub = std::min(Ub, apply2_fast(gi, U));
                auto& vec = dict_canon_map[Ub];
                for (int gi = 0; gi < 392; ++gi)
                    if (apply2_fast(gi, U) == Ub) { vec.push_back(apply2_fast(gi, A)); vec.push_back(apply2_fast(gi, B)); }
            }
        }
    }
    std::vector<u64> canon_U_list;
    std::unordered_map<u64, int> canon_U_id;
    std::vector<std::vector<uint16_t>> ac49_valid_loc(364);
    for (auto& kv : dict_canon_map) {
        std::sort(kv.second.begin(), kv.second.end());
        kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end());
        int uid = (int)canon_U_list.size();
        canon_U_id[kv.first] = uid;
        canon_U_list.push_back(kv.first);
        int bits[10], k = 0;
        u64 u = kv.first;
        while (u) { bits[k++] = ctz(u); u &= u - 1; }
        for (u64 m : kv.second) {
            uint16_t loc = 0;
            for (int i = 0; i < k; ++i) if ((m >> bits[i]) & 1ULL) loc |= (1 << i);
            ac49_valid_loc[uid].push_back(loc);
        }
    }

    struct OWI { int u_id[21], k[21], pmap[21][10]; };
    std::vector<OWI> win_info(1016);
    for (int oid = 0; oid < 1016; ++oid) {
        for (int ax = 0; ax < 3; ++ax) {
            std::array<u64, 7> sl{};
            std::array<std::array<int, 49>, 7> idx_map;
            for (auto& row : idx_map) row.fill(-1);
            for (int i = 0; i < 33; ++i) {
                int v = ref_pts[oid][i];
                int c[3] = {v / 49, (v % 49) / 7, v % 7};
                int rc = c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3];
                sl[c[ax]] |= (1ULL << rc);
                idx_map[c[ax]][rc] = i;
            }
            for (int t = 0; t < 7; ++t) {
                int widx = ax * 7 + t;
                u64 U = sl[t] | sl[(t + 1) % 7], Ub = ~0ULL;
                int bgi = -1;
                for (int gi = 0; gi < 392; ++gi) {
                    u64 im = apply2_fast(gi, U);
                    if (im < Ub) { Ub = im; bgi = gi; }
                }
                win_info[oid].u_id[widx] = canon_U_id.at(Ub);
                int rc_to_oi[49]; std::fill(std::begin(rc_to_oi), std::end(rc_to_oi), -1);
                for (int rc = 0; rc < 49; ++rc)
                    if ((U >> rc) & 1ULL)
                        rc_to_oi[aut2_lut[bgi][rc]] = (idx_map[t][rc] >= 0) ? idx_map[t][rc] : idx_map[(t + 1) % 7][rc];
                int k = 0; u64 uu = Ub;
                while (uu) { int b = ctz(uu); uu &= uu - 1; win_info[oid].pmap[widx][k++] = rc_to_oi[b]; }
                win_info[oid].k[widx] = k;
            }
        }
    }

    // CSP for splits (16, 17) and (17, 16) with bad_cnt[ax] <= 1
    std::vector<std::pair<int, u64>> splits_16, splits_17;
    #pragma omp parallel
    {
        std::vector<std::pair<int, u64>> l16, l17;
        #pragma omp for schedule(dynamic, 4)
        for (int oid = 0; oid < 1016; ++oid) {
            const auto& wi = win_info[oid];
            u64 win_bm[21];
            for (int w = 0; w < 21; ++w) {
                u64 bm = 0; for (int i = 0; i < wi.k[w]; ++i) bm |= (1ULL << wi.pmap[w][i]); win_bm[w] = bm;
            }
            auto dfs = [&](auto&& self, u64 one_m, u64 zero_m, uint32_t gm, uint32_t bm) -> void {
                while (true) {
                    int p1 = popc(one_m), p0 = popc(zero_m);
                    if (p1 > 17 || 33 - p0 < 16 || (one_m & zero_m)) return;
                    int bax[3] = {popc(bm & 0x7FU), popc((bm >> 7) & 0x7FU), popc((bm >> 14) & 0x7FU)};
                    if (bax[0] > 1 || bax[1] > 1 || bax[2] > 1) return;
                    for (int ax = 0; ax < 3; ++ax) if (bax[ax] == 1) gm |= ((0x7FU << (7 * ax)) & ~bm);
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
                    if (p1 != 16 && p1 != 17) return;
                    int bax[3] = {};
                    for (int w = 0; w < 21; ++w) {
                        uint16_t loc = 0;
                        for (int i = 0; i < wi.k[w]; ++i) if ((one_m >> wi.pmap[w][i]) & 1ULL) loc |= (1 << i);
                        bool ok = false;
                        for (uint16_t c : ac49_valid_loc[wi.u_id[w]]) if (c == loc) { ok = true; break; }
                        if (!ok) if (++bax[w / 7] > 1) return;
                    }
                    if (p1 == 16) l16.push_back({oid, one_m});
                    else l17.push_back({oid, one_m});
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
        {
            splits_16.insert(splits_16.end(), l16.begin(), l16.end());
            splits_17.insert(splits_17.end(), l17.begin(), l17.end());
        }
    }

    std::cout << "[N=115 D_max=1 CSP] splits(16,17)=" << splits_16.size()
              << " splits(17,16)=" << splits_17.size() << "\n";

    // Build transition index by canonA for (16,17) and (17,16)
    std::vector<Aut3> aut3_all;
    for (uint8_t p = 0; p < 6; ++p)
        for (uint8_t sm = 0; sm < 8; ++sm)
            for (uint8_t t0 = 0; t0 < 7; ++t0)
                for (uint8_t t1 = 0; t1 < 7; ++t1)
                    for (uint8_t t2 = 0; t2 < 7; ++t2)
                        aut3_all.push_back({p, sm, t0, t1, t2});

    std::unordered_map<Set343, std::vector<Aut3>, Set343Hash> stabs;
    auto get_stab = [&](const Set343& c) -> const std::vector<Aut3>& {
        auto it = stabs.find(c);
        if (it != stabs.end()) return it->second;
        std::vector<Aut3> st;
        for (const auto& g : aut3_all) if (apply_aut3_set(g, c) == c) st.push_back(g);
        return stabs.emplace(c, std::move(st)).first->second;
    };

    struct Split { int oid; Set343 A, B, canonA, B_in_cA; };
    struct Key { int a; Set343 cA; bool operator==(const Key& o) const { return a == o.a && cA == o.cA; } };
    struct KeyH { size_t operator()(const Key& k) const noexcept { return std::hash<int>{}(k.a) ^ (Set343Hash{}(k.cA) * 0x9e3779b97f4a7c15ULL); } };
    std::unordered_map<Key, std::vector<Split>, KeyH> by_cA;
    std::vector<Split> list16;

    for (int a : {16, 17}) {
        const auto& vec = (a == 16) ? splits_16 : splits_17;
        for (const auto& pr : vec) {
            Set343 A{}, B{};
            for (int i = 0; i < 33; ++i) {
                int v = ref_pts[pr.first][i];
                if ((pr.second >> i) & 1ULL) A.s[v / 49] |= (1ULL << (v % 49));
                else B.s[v / 49] |= (1ULL << (v % 49));
            }
            auto ca = canonicalize_any(A);
            Set343 B_in_cA = apply_aut3_set(ca.to_canon, B);
            Split sp{pr.first, A, B, ca.canon, B_in_cA};
            by_cA[{a, ca.canon}].push_back(sp);
            if (a == 16) list16.push_back(sp);
            get_stab(ca.canon);
        }
    }
    std::cout << "Distinct canonical 16/17 slices across D_max=1 splits: " << stabs.size() << "\n";

    // Now trace chain depths L=1 (B_0: S0,S1), L=2 (B_0,B_1: S0..S2), ..., L=6 (S0..S6) and cyclic closure!
    // Profile: (16, 17, 16, 17, 16, 17, 16)
    int prof[7] = {16, 17, 16, 17, 16, 17, 16};
    std::atomic<uint64_t> depth_cnt[8]{}; // depth_cnt[k] = number of surviving partial chains of k slices (k=2..7) + closed=depth_cnt[0]
    depth_cnt[2].store(list16.size());

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < list16.size(); ++i) {
        std::array<Set343, 7> Q{};
        Q[0] = list16[i].A;
        Q[1] = list16[i].B;
        auto ext = [&](auto&& self, int idx) -> void {
            // Q[0..idx] are fixed; extend to idx+1 using 33-band (idx, idx+1) for idx=1..5!
            if (idx == 6) {
                // Check closing edge (S_6, S_0) independence!
                if (disjoint343(Q[6], Q[0]) && is_indep_343(or343(Q[6], Q[0]))) {
                    depth_cnt[0].fetch_add(1, std::memory_order_relaxed);
                }
                return;
            }
            auto ca = canonicalize_any(Q[idx]);
            auto it = by_cA.find({prof[idx], ca.canon});
            if (it == by_cA.end()) return;
            Aut3 g_inv = inv_aut3(ca.to_canon);
            const auto& st = get_stab(ca.canon);
            for (const auto& sp : it->second) {
                for (const auto& sig : st) {
                    Aut3 h = compose_aut3(g_inv, sig);
                    Set343 cand = apply_aut3_set(h, sp.B_in_cA);
                    if (!disjoint343(Q[idx], cand)) continue;
                    // Also check Q[idx+1] against Q[0] if idx+1 == 6? Let's count at idx+1 first!
                    depth_cnt[idx + 2].fetch_add(1, std::memory_order_relaxed);
                    Q[idx + 1] = cand;
                    self(self, idx + 1);
                }
            }
        };
        ext(ext, 1);
    }

    std::cout << "=== N=115 Band-Chain Survival Curve (Profile 16,17,16,17,16,17,16) ===\n";
    for (int k = 2; k <= 7; ++k) {
        std::cout << "  Slices S_0..S_" << (k - 1) << " (" << (k - 1) << " consecutive 33-bands): "
                  << depth_cnt[k].load() << "\n";
    }
    std::cout << "  Closed mod-7 (S_6 + S_0 <= 32 independent): " << depth_cnt[0].load() << "\n";
    return 0;
}
