// Exact D_max=1 (N=115), D_max=3 (N=114), D_max=5 (N=113), D_max=7 (N=112) Case-A split survival census
// across all 1,016 canonical 33-orbits of C_7^3, using O(1) 3^k SOS-DP exact deficit tables!
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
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

struct TNode {
    uint8_t min_d;
    uint16_t f1[8];
    uint16_t f0[8];
};

int main(int argc, char** argv) {
    omp_set_num_threads(10);
    auto t0 = std::chrono::steady_clock::now();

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

    static uint8_t UB_TABLE[364][1024];
    static int CANON_LOC[364][1024];
    std::memset(UB_TABLE, 0, sizeof(UB_TABLE));
    std::memset(CANON_LOC, -1, sizeof(CANON_LOC));

    for (int uid = 0; uid < 364; ++uid) {
        int k = canon_U_k[uid];
        u64 U = canon_U_list[uid];
        std::array<bool, 1024> is33{};
        for (uint16_t loc : ac49_valid_loc[uid]) is33[loc] = true;
        std::vector<int> stab_u;
        for (int gi = 0; gi < 392; ++gi) if (apply2_fast(gi, U) == U) stab_u.push_back(gi);
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (is33[loc]) {
                UB_TABLE[uid][loc] = 33;
                CANON_LOC[uid][loc] = loc;
            } else {
                int pA = popc((u64)loc), pB = k - pA;
                UB_TABLE[uid][loc] = (uint8_t)std::min({32, 30 + pA, 30 + pB, 30 + k / 2});
                u64 A = 0;
                for (int i = 0; i < k; ++i) if ((loc >> i) & 1) A |= (1ULL << canon_U_bits[uid][i]);
                u64 B = U ^ A;
                int best_loc = loc;
                for (int gi : stab_u) {
                    for (u64 X : {A, B}) {
                        u64 gX = apply2_fast(gi, X);
                        int gloc = 0;
                        for (int i = 0; i < k; ++i) if ((gX >> canon_U_bits[uid][i]) & 1ULL) gloc |= (1 << i);
                        if (gloc < best_loc) best_loc = gloc;
                    }
                }
                CANON_LOC[uid][loc] = best_loc;
            }
        }
    }

    if (argc > 1) {
        std::ifstream f_ov(argv[1]);
        if (f_ov.good()) {
            int uid, loc, ex, n_ov = 0;
            while (f_ov >> uid >> loc >> ex) {
                int cl = CANON_LOC[uid][loc];
                for (int l2 = 0; l2 < (1 << canon_U_k[uid]); ++l2)
                    if (CANON_LOC[uid][l2] == cl) UB_TABLE[uid][l2] = (uint8_t)ex;
                n_ov++;
            }
            std::cout << "Loaded " << n_ov << " exact overrides from " << argv[1] << "\n";
        }
    }

    static uint8_t DEFICIT[364][1024];
    for (int uid = 0; uid < 364; ++uid)
        for (int loc = 0; loc < (1 << canon_U_k[uid]); ++loc)
            DEFICIT[uid][loc] = (uint8_t)(33 - UB_TABLE[uid][loc]);

    // Build O(1) 3^k SOS-DP tables per uid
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
        // Build from all-assigned states down to free states by iterating backwards
        // Wait: state has trit=0 (free), 1 (one), 2 (zero).
        // Iterate from s = n3 - 1 down to 0? Wait: replacing 0->1 or 0->2 INCREASES s! So backward loop s=n3-1..0 works!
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
                    if (d <= md) {
                        tn[s].f1[md] = loc1;
                        tn[s].f0[md] = full ^ loc1;
                    } else {
                        tn[s].f1[md] = 0xFFFF;
                        tn[s].f0[md] = 0xFFFF;
                    }
                }
            } else {
                int s1 = s + pow3[first_free];
                int s2 = s + 2 * pow3[first_free];
                tn[s].min_d = std::min(tn[s1].min_d, tn[s2].min_d);
                for (int md = 0; md < 8; ++md) {
                    tn[s].f1[md] = tn[s1].f1[md] & tn[s2].f1[md];
                    tn[s].f0[md] = tn[s1].f0[md] & tn[s2].f0[md];
                }
            }
        }
    }
    std::cout << "Built 3^k SOS-DP tables in " << std::fixed << std::setprecision(2)
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << "s\n" << std::flush;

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
                sl[c[ax]] |= (1ULL << rc);
                idx_map[c[ax]][rc] = i;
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

    auto find_splits_deficit = [&](int D_max, int min_a, int max_a, bool dump_queried = false) {
        std::vector<std::pair<int, u64>> res;
        std::set<std::pair<int, int>> queried_canon;
        #pragma omp parallel
        {
            std::vector<std::pair<int, u64>> loc_res;
            std::set<std::pair<int, int>> loc_q;
            #pragma omp for schedule(dynamic, 4)
            for (int oid = 0; oid < 1016; ++oid) {
                const auto& wi = win_info[oid];
                u64 win_bm[21];
                for (int w = 0; w < 21; ++w) {
                    u64 bm = 0;
                    for (int i = 0; i < wi.k[w]; ++i) bm |= (1ULL << wi.pmap[w][i]);
                    win_bm[w] = bm;
                }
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
                            uint16_t f1 = nd.f1[max_allowed_d];
                            uint16_t f0 = nd.f0[max_allowed_d];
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
                        loc_res.push_back({oid, one_m});
                        if (dump_queried) {
                            for (int w = 0; w < 21; ++w) {
                                int uid = wi.u_id[w], k = wi.k[w];
                                uint16_t loc = 0;
                                for (int i = 0; i < k; ++i) if ((one_m >> wi.pmap[w][i]) & 1ULL) loc |= (1 << i);
                                if (DEFICIT[uid][loc] > 0) loc_q.insert({uid, CANON_LOC[uid][loc]});
                            }
                        }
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
            }
            #pragma omp critical
            {
                res.insert(res.end(), loc_res.begin(), loc_res.end());
                queried_canon.insert(loc_q.begin(), loc_q.end());
            }
        }
        if (dump_queried) {
            std::ofstream fq("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/n112_queried_pairs.tsv");
            for (auto& pr : queried_canon) {
                int uid = pr.first, loc = pr.second, k = canon_U_k[uid];
                u64 A = 0;
                for (int i = 0; i < k; ++i) if ((loc >> i) & 1) A |= (1ULL << canon_U_bits[uid][i]);
                u64 B = canon_U_list[uid] ^ A;
                fq << uid << "\t" << loc << "\t" << std::hex << canon_U_list[uid] << "\t" << A << "\t" << B << std::dec
                   << "\t" << k << "\t" << (int)UB_TABLE[uid][loc] << "\n";
            }
            std::cout << "  Distinct non-33 canon (uid, loc) pairs in surviving N=112 splits: " << queried_canon.size() << "\n";
        }
        return res;
    };

    for (auto [name, D, mina, maxa, dump] : std::vector<std::tuple<std::string, int, int, int, bool>>{
            {"N=115 (D=1)", 1, 16, 17, false},
            {"N=114 (D=3)", 3, 15, 18, false},
            {"N=113 (D=5)", 5, 14, 19, false},
            {"N=112 (D=7)", 7, 13, 20, true}
        }) {
        auto ts = std::chrono::steady_clock::now();
        auto sp = find_splits_deficit(D, mina, maxa, dump);
        double dts = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
        std::map<int, int> by_a, by_oid;
        for (auto& pr : sp) { by_a[popc(pr.second)]++; by_oid[pr.first]++; }
        std::cout << name << ": total_splits=" << sp.size() << " across " << by_oid.size() << "/1016 orbits ("
                  << std::fixed << std::setprecision(2) << dts << "s) | by |S0|:";
        for (auto& kv : by_a) std::cout << " " << kv.first << ":" << kv.second;
        std::cout << "\n" << std::flush;
    }
    return 0;
}
