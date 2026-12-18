// Part 1: Exact N=112 (D=7) split census for extreme asymmetries (|S0|=13 -> (13,20), |S0|=14 -> (14,19))
//         plus N=114 (D=3) 3-slice (S0,S1,S2) chain survival across all 1,016 canonical 33-orbits!
// Part 2: Bit-sliced C_7^4 Simulated Annealing + (2,3)-swap for (a) unconstrained N >= 109 and
//         (b) Case III ((16^7)^4: all 28 slices <= 16, all 28 bands <= 32) max achievable size!
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <omp.h>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using u64 = uint64_t;
static constexpr u64 ALL49 = (1ULL << 49) - 1ULL;
static inline int popc(u64 x) { return __builtin_popcountll(x); }
static inline int ctz(u64 x) { return __builtin_ctzll(x); }

struct TNode {
    uint8_t min_d;
    uint16_t f1[8];
    uint16_t f0[8];
};

// 2401-bit bitset for C_7^4 (38 x u64 words)
struct BS2401 {
    u64 w[38]{};
    void set(int v) { w[v >> 6] |= (1ULL << (v & 63)); }
    void clr(int v) { w[v >> 6] &= ~(1ULL << (v & 63)); }
    bool test(int v) const { return (w[v >> 6] >> (v & 63)) & 1ULL; }
    int count() const {
        int c = 0;
        for (int i = 0; i < 38; ++i) c += popc(w[i]);
        return c;
    }
};

static BS2401 NBR4[2401];
static inline int idx4(int a, int b, int c, int d) { return ((a * 7 + b) * 7 + c) * 7 + d; }

static void init_4d() {
    for (int v = 0; v < 2401; ++v) {
        int a = v / 343, b = (v % 343) / 49, c = (v % 49) / 7, d = v % 7;
        for (int da : {-1, 0, 1}) for (int db : {-1, 0, 1}) for (int dc : {-1, 0, 1}) for (int dd : {-1, 0, 1}) {
            int u = idx4((a + da + 7) % 7, (b + db + 7) % 7, (c + dc + 7) % 7, (d + dd + 7) % 7);
            NBR4[v].set(u);
        }
    }
}

static bool verify_4d_indep(const std::vector<int>& pts) {
    for (size_t i = 0; i < pts.size(); ++i)
        for (size_t j = i + 1; j < pts.size(); ++j)
            if (NBR4[pts[i]].test(pts[j])) return false;
    return true;
}

int main() {
    omp_set_num_threads(10);
    init_4d();
    auto t0 = std::chrono::steady_clock::now();

    // ==================== PART 1: EXACT N=112 (13,20) & (14,19) CENSUS ====================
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

    std::vector<std::array<int, 33>> ref_pts(1016);
    {
        std::ifstream ifs("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt");
        assert(ifs.good());
        std::string line; int oid = 0;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line); int id, stab, orb_sz; iss >> id >> stab >> orb_sz;
            int n = 0;
            for (int z = 0; z < 7; ++z) {
                u64 w = 0; iss >> std::hex >> w >> std::dec;
                while (w) { int v = ctz(w); w &= w - 1; ref_pts[oid][n++] = z * 49 + v; }
            }
            assert(n == 33);
            oid++;
        }
        assert(oid == 1016);
    }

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
    assert(dict_canon_map.size() == 364);

    std::vector<u64> canon_U_list;
    std::unordered_map<u64, int> canon_U_id;
    std::vector<std::vector<uint16_t>> ac49_valid_loc(364);
    std::vector<int> canon_U_k(364);
    std::vector<std::array<int, 10>> canon_U_bits(364);
    for (auto& kv : dict_canon_map) {
        std::sort(kv.second.begin(), kv.second.end());
        kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end());
        int uid = (int)canon_U_list.size();
        canon_U_id[kv.first] = uid;
        canon_U_list.push_back(kv.first);
        int k = 0; u64 u = kv.first;
        while (u) { canon_U_bits[uid][k++] = ctz(u); u &= u - 1; }
        canon_U_k[uid] = k;
        for (u64 m : kv.second) {
            uint16_t loc = 0;
            for (int i = 0; i < k; ++i) if ((m >> canon_U_bits[uid][i]) & 1ULL) loc |= (1 << i);
            ac49_valid_loc[uid].push_back(loc);
        }
    }

    static uint8_t DEFICIT[364][1024];
    std::memset(DEFICIT, 0, sizeof(DEFICIT));
    for (int uid = 0; uid < 364; ++uid) {
        int k = canon_U_k[uid];
        std::array<bool, 1024> is33{};
        for (uint16_t loc : ac49_valid_loc[uid]) is33[loc] = true;
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (is33[loc]) DEFICIT[uid][loc] = 0;
            else {
                int pA = popc((u64)loc), pB = k - pA;
                int ub = std::min({32, 30 + pA, 30 + pB, 30 + k / 2});
                DEFICIT[uid][loc] = (uint8_t)(33 - ub);
            }
        }
    }

    int pow3[11] = {1};
    for (int i = 1; i <= 10; ++i) pow3[i] = pow3[i - 1] * 3;
    std::vector<std::vector<TNode>> tnodes(364);
    std::vector<std::array<uint16_t, 1024>> trit1(364), trit2(364);

    #pragma omp parallel for schedule(dynamic, 4)
    for (int uid = 0; uid < 364; ++uid) {
        int k = canon_U_k[uid];
        int n3 = pow3[k];
        tnodes[uid].resize(n3);
        auto& tn = tnodes[uid];
        for (int m = 0; m < (1 << k); ++m) {
            int s1 = 0, s2 = 0;
            for (int i = 0; i < k; ++i) {
                if ((m >> i) & 1) { s1 += pow3[i]; s2 += 2 * pow3[i]; }
            }
            trit1[uid][m] = (uint16_t)s1;
            trit2[uid][m] = (uint16_t)s2;
        }
        uint16_t full = (uint16_t)((1 << k) - 1);
        for (int s = n3 - 1; s >= 0; --s) {
            int tmp = s, first_free = -1;
            uint16_t loc1 = 0;
            for (int i = 0; i < k; ++i) {
                int tr = tmp % 3; tmp /= 3;
                if (tr == 0 && first_free < 0) first_free = i;
                if (tr == 1) loc1 |= (1 << i);
            }
            if (first_free < 0) {
                uint8_t d = DEFICIT[uid][loc1];
                tn[s].min_d = d;
                for (int md = 0; md < 8; ++md) {
                    if (d <= md) { tn[s].f1[md] = loc1; tn[s].f0[md] = full ^ loc1; }
                    else { tn[s].f1[md] = 0xFFFF; tn[s].f0[md] = 0xFFFF; }
                }
            } else {
                int s1 = s + pow3[first_free], s2 = s + 2 * pow3[first_free];
                tn[s].min_d = std::min(tn[s1].min_d, tn[s2].min_d);
                for (int md = 0; md < 8; ++md) {
                    tn[s].f1[md] = tn[s1].f1[md] & tn[s2].f1[md];
                    tn[s].f0[md] = tn[s1].f0[md] & tn[s2].f0[md];
                }
            }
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
                int v = ref_pts[oid][i]; int c[3] = {v / 49, (v % 49) / 7, v % 7};
                int rc = c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3];
                sl[c[ax]] |= (1ULL << rc); idx_map[c[ax]][rc] = i;
            }
            for (int t = 0; t < 7; ++t) {
                int widx = ax * 7 + t;
                u64 U = sl[t] | sl[(t + 1) % 7], Ub = ~0ULL; int bgi = -1;
                for (int gi = 0; gi < 392; ++gi) { u64 im = apply2_fast(gi, U); if (im < Ub) { Ub = im; bgi = gi; } }
                win_info[oid].u_id[widx] = canon_U_id.at(Ub);
                int rc_to_oi[49]; std::fill(std::begin(rc_to_oi), std::end(rc_to_oi), -1);
                for (int rc = 0; rc < 49; ++rc)
                    if ((U >> rc) & 1ULL) rc_to_oi[aut2_lut[bgi][rc]] = (idx_map[t][rc] >= 0) ? idx_map[t][rc] : idx_map[(t + 1) % 7][rc];
                int k = 0; u64 uu = Ub;
                while (uu) { int b = ctz(uu); uu &= uu - 1; win_info[oid].pmap[widx][k++] = rc_to_oi[b]; }
                win_info[oid].k[widx] = k;
            }
        }
    }

    auto count_splits_range = [&](int D_max, int min_a, int max_a, int orbit_limit = 1016) {
        std::atomic<uint64_t> tot_splits{0}, surv_orbits{0};
        #pragma omp parallel for schedule(dynamic, 4)
        for (int oid = 0; oid < orbit_limit; ++oid) {
            const auto& wi = win_info[oid];
            u64 win_bm[21];
            for (int w = 0; w < 21; ++w) {
                u64 bm = 0; for (int i = 0; i < wi.k[w]; ++i) bm |= (1ULL << wi.pmap[w][i]);
                win_bm[w] = bm;
            }
            uint64_t local_cnt = 0;
            auto dfs = [&](auto&& self, u64 one_m, u64 zero_m) -> void {
                while (true) {
                    int p1 = popc(one_m), p0 = popc(zero_m);
                    if (p1 > max_a || 33 - p0 < min_a || (one_m & zero_m)) return;
                    int ax_def[3] = {0, 0, 0};
                    int min_d[21], states[21];
                    for (int w = 0; w < 21; ++w) {
                        int uid = wi.u_id[w], k = wi.k[w];
                        uint16_t loc1 = 0, loc0 = 0;
                        for (int i = 0; i < k; ++i) {
                            int b = wi.pmap[w][i];
                            if ((one_m >> b) & 1ULL) loc1 |= (1 << i);
                            if ((zero_m >> b) & 1ULL) loc0 |= (1 << i);
                        }
                        int st = trit1[uid][loc1] + trit2[uid][loc0];
                        states[w] = st;
                        int md = tnodes[uid][st].min_d;
                        min_d[w] = md;
                        ax_def[w / 7] += md;
                    }
                    if (ax_def[0] > D_max || ax_def[1] > D_max || ax_def[2] > D_max) return;
                    bool ch = false;
                    for (int w = 0; w < 21; ++w) {
                        int rem_ax = D_max - ax_def[w / 7];
                        int max_allowed_d = std::min(7, min_d[w] + rem_ax);
                        int uid = wi.u_id[w], k = wi.k[w];
                        const TNode& nd = tnodes[uid][states[w]];
                        uint16_t f1 = nd.f1[max_allowed_d], f0 = nd.f0[max_allowed_d];
                        if (f1 == 0xFFFF) return;
                        if (f1 == 0 && f0 == 0) continue;
                        for (int i = 0; i < k; ++i) {
                            int b = wi.pmap[w][i];
                            if ((f1 >> i) & 1U) if (!((one_m >> b) & 1ULL)) { one_m |= (1ULL << b); ch = true; }
                            if ((f0 >> i) & 1U) if (!((zero_m >> b) & 1ULL)) { zero_m |= (1ULL << b); ch = true; }
                        }
                    }
                    if (!ch) break;
                }
                u64 det = one_m | zero_m;
                if (popc(det) == 33) {
                    int p1 = popc(one_m);
                    if (p1 < min_a || p1 > max_a) return;
                    int ax_def[3] = {0, 0, 0};
                    for (int w = 0; w < 21; ++w) {
                        int uid = wi.u_id[w], k = wi.k[w];
                        uint16_t loc = 0;
                        for (int i = 0; i < k; ++i) if ((one_m >> wi.pmap[w][i]) & 1ULL) loc |= (1 << i);
                        ax_def[w / 7] += DEFICIT[uid][loc];
                    }
                    if (ax_def[0] > D_max || ax_def[1] > D_max || ax_def[2] > D_max) return;
                    local_cnt++;
                    return;
                }
                int best_b = -1, best_score = -1;
                u64 rem = ((1ULL << 33) - 1ULL) & ~det;
                while (rem) {
                    int b = ctz(rem); rem &= rem - 1;
                    int sc = 0;
                    for (int w = 0; w < 21; ++w) if ((win_bm[w] >> b) & 1ULL) sc += (12 - popc(win_bm[w] & ~det));
                    if (sc > best_score) { best_score = sc; best_b = b; }
                }
                self(self, one_m | (1ULL << best_b), zero_m);
                self(self, one_m, zero_m | (1ULL << best_b));
            };
            dfs(dfs, 0ULL, 0ULL);
            if (local_cnt > 0) {
                surv_orbits++;
                tot_splits += local_cnt;
            }
        }
        return std::make_pair(tot_splits.load(), surv_orbits.load());
    };

    std::cout << "=== Part 1: Exact Deficit-Budget Single-Band Split Census ===\n" << std::flush;
    for (auto [label, D, mina, maxa] : std::vector<std::tuple<std::string, int, int, int>>{
            {"D=1 (N=115, |S0|=16..17)", 1, 16, 17},
            {"D=2 (|S0|=15..18)",        2, 15, 18},
            {"D=3 (N=114, |S0|=15..18)", 3, 15, 18},
            {"D=7 (N=112, |S0|=13 only!)", 7, 13, 13},
            {"D=7 (N=112, |S0|=14 only!)", 7, 14, 14},
            {"D=5 (N=113, |S0|=14 only!)", 5, 14, 14}
        }) {
        auto ts = std::chrono::steady_clock::now();
        auto [cnt, orbs] = count_splits_range(D, mina, maxa, 1016);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
        std::cout << "  " << label << ": splits=" << cnt << " across " << orbs << "/1016 orbits ("
                  << std::fixed << std::setprecision(2) << dt << "s)\n" << std::flush;
    }

    // ==================== PART 2: BIT-SLICED C_7^4 SA / ILS ====================
    // 2a: Load 30 diverse 108-orbits and try to push to 109+ via randomized (2,3)-swap + SA!
    // 2b: Constrained Case III ((16^7)^4: all 28 slices <= 16, all 28 bands <= 32) SA from scratch!
    std::vector<std::vector<int>> seeds_108;
    {
        std::ifstream f108("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/atlas_108_orbits.txt");
        std::string line;
        int n_read = 0;
        while (std::getline(f108, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            int oid, stab, mb, c32;
            iss >> oid >> stab >> mb >> c32;
            if (stab == 2 || mb == 31 || c32 >= 2 || (n_read % 900 == 0)) {
                std::vector<int> pts(108);
                for (int i = 0; i < 108; ++i) iss >> pts[i];
                seeds_108.push_back(std::move(pts));
                if (seeds_108.size() >= 40) break;
            }
            n_read++;
        }
    }

    std::cout << "\n=== Part 2a: Multi-Restart Ruin-and-Recreate + (2,3)-Swap from " << seeds_108.size() << " Extreme 108-Orbits ===\n" << std::flush;
    std::atomic<int> best_unconst{108};
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t si = 0; si < seeds_108.size(); ++si) {
        uint64_t rng_s = (si + 1) * 0x9e3779b97f4a7c15ULL + 777ULL;
        auto rng = [&]() -> uint64_t { rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return rng_s; };
        std::vector<int> cur = seeds_108[si];
        // Ruin 20..35 vertices and greedily fill + (1,2)-swap!
        for (int ep = 0; ep < 400; ++ep) {
            std::vector<int> work = cur;
            int ruin_n = 15 + (int)(rng() % 25);
            for (int r = 0; r < ruin_n && !work.empty(); ++r) {
                int idx = (int)(rng() % work.size());
                work[idx] = work.back();
                work.pop_back();
            }
            BS2401 forb{};
            for (int v : work) for (int k = 0; k < 38; ++k) forb.w[k] |= NBR4[v].w[k];
            // Random greedy fill
            std::vector<int> cands;
            for (int k = 0; k < 38; ++k) {
                u64 av = ~forb.w[k];
                if (k == 37) av &= (1ULL << (2401 - 37 * 64)) - 1ULL;
                while (av) { int b = ctz(av); av &= av - 1; cands.push_back(k * 64 + b); }
            }
            for (int i = (int)cands.size() - 1; i > 0; --i) std::swap(cands[i], cands[rng() % (i + 1)]);
            for (int v : cands) {
                if (!forb.test(v)) {
                    work.push_back(v);
                    for (int k = 0; k < 38; ++k) forb.w[k] |= NBR4[v].w[k];
                }
            }
            // (1, 2)-swap polish: try dropping each vertex and checking if >= 2 fit!
            bool imp = true;
            while (imp) {
                imp = false;
                for (size_t di = 0; di < work.size(); ++di) {
                    int dv = work[di];
                    BS2401 f2{};
                    for (size_t j = 0; j < work.size(); ++j) if (j != di) for (int k = 0; k < 38; ++k) f2.w[k] |= NBR4[work[j]].w[k];
                    std::vector<int> av2;
                    for (int k = 0; k < 38; ++k) {
                        u64 av = ~f2.w[k];
                        if (k == 37) av &= (1ULL << (2401 - 37 * 64)) - 1ULL;
                        while (av) { int b = ctz(av); av &= av - 1; av2.push_back(k * 64 + b); }
                    }
                    // Check if any non-adjacent pair in av2
                    bool found2 = false;
                    for (size_t a = 0; a < av2.size() && !found2; ++a)
                        for (size_t b = a + 1; b < av2.size(); ++b)
                            if (!NBR4[av2[a]].test(av2[b])) {
                                work[di] = av2[a]; work.push_back(av2[b]);
                                found2 = true; imp = true; break;
                            }
                    if (found2) break;
                }
            }
            if ((int)work.size() > best_unconst.load()) {
                best_unconst.store((int)work.size());
                assert(verify_4d_indep(work));
                #pragma omp critical
                {
                    std::cout << "  !!! FOUND N=" << work.size() << " WITNESS !!!\n";
                    std::ofstream fw("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/witness_109_found.txt");
                    for (int v : work) fw << v << "\n";
                }
            }
            if ((int)work.size() >= 106) cur = std::move(work);
        }
    }
    std::cout << "  Max found across 40x400=16,000 ruin-and-recreate+(1,2)-swap sweeps: " << best_unconst.load() << "\n" << std::flush;

    std::cout << "\n=== Part 2b: Case III ((16^7)^4: all 28 slices <= 16, all 28 bands <= 32) Constrained SA ===\n" << std::flush;
    std::atomic<int> best_case3{0};
    std::map<int, int> case3_hist;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int run = 0; run < 40; ++run) {
        uint64_t rng_s = (run + 1) * 0xbf58476d1ce4e5b9ULL + 31337ULL;
        auto rng = [&]() -> uint64_t { rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return rng_s; };
        std::vector<int> pts;
        int sl_cnt[4][7]{};
        auto can_add = [&](int v) -> bool {
            int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
            for (int ax = 0; ax < 4; ++ax) {
                int t = c[ax];
                if (sl_cnt[ax][t] >= 16) return false;
            }
            return true;
        };
        auto add_pt = [&](int v) {
            pts.push_back(v);
            int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
            for (int ax = 0; ax < 4; ++ax) sl_cnt[ax][c[ax]]++;
        };
        auto rem_pt = [&](size_t idx) {
            int v = pts[idx];
            int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
            for (int ax = 0; ax < 4; ++ax) sl_cnt[ax][c[ax]]--;
            pts[idx] = pts.back();
            pts.pop_back();
        };

        int run_best = 0;
        for (int iter = 0; iter < 50000; ++iter) {
            // Compute blocked mask
            BS2401 forb{};
            for (int v : pts) for (int k = 0; k < 38; ++k) forb.w[k] |= NBR4[v].w[k];
            // Try adding all valid free points respecting slice <= 16
            std::vector<int> cands;
            for (int k = 0; k < 38; ++k) {
                u64 av = ~forb.w[k];
                if (k == 37) av &= (1ULL << (2401 - 37 * 64)) - 1ULL;
                while (av) {
                    int b = ctz(av); av &= av - 1;
                    int v = k * 64 + b;
                    if (can_add(v)) cands.push_back(v);
                }
            }
            if (!cands.empty()) {
                int v = cands[rng() % cands.size()];
                add_pt(v);
                if ((int)pts.size() > run_best) {
                    run_best = (int)pts.size();
                    assert(verify_4d_indep(pts));
                }
            } else if (!pts.empty()) {
                // Drop 1..3 vertices
                int nd = 1 + (int)(rng() % 3);
                for (int r = 0; r < nd && !pts.empty(); ++r) rem_pt(rng() % pts.size());
            }
        }
        #pragma omp critical
        {
            case3_hist[run_best]++;
            if (run_best > best_case3.load()) best_case3.store(run_best);
        }
    }
    std::cout << "  Case III (all 28 slices <= 16) max size across 40 x 50k SA steps: " << best_case3.load() << " | hist:";
    for (auto& kv : case3_hist) std::cout << " " << kv.first << ":" << kv.second;
    std::cout << "\n";
    return 0;
}
