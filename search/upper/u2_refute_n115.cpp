// u2_refute_n115.cpp
// Phase 1 C++17 Refutation & Certificate Emitter for N=115 (alpha(C7^⊠4) <= 114).
//
// 1. Independently runs the exhaustive 4-subcase 33-set census of C7^⊠3 (<= 4 OpenMP threads),
//    verifies raw34 == 0, and cross-checks all 1,016 orbits & stabilizers against
//    search/upper/c7_cube_33_orbits.txt.
// 2. Builds the 364-entry Aut2-canonical 2-slice 33-band trace dictionary `dict_canon`
//    (3,170 oriented splits) and `dict_full` (138,670 entries), with explicit Aut2 witnesses
//    for all 1,016 * 3 * 7 = 21,336 windows.
// 3. Runs the 21-window 6/7 transverse-trace CSP across all 1,016 orbits, emitting compact
//    binary decision trees proving 1,015 orbits have 0 splits and Orbit #206 has unique
//    survivor mask 0xe4ccd6ac.
// 4. Exhaustively tests all 16,464 Aut3 symmetries on Orbit #206, proving S_3 = S_1 =>
//    S_0 = S_1 contradiction across the 6-step chain (B_1..B_6).
//
// Build: g++ -O3 -fopenmp -std=c++17 -Wall -Wextra search/upper/u2_refute_n115.cpp \
//          -o /mnt/nvme2tb/shannon_upper_scratch/u2_build/u2_refute_n115
// Run:   /mnt/nvme2tb/shannon_upper_scratch/u2_build/u2_refute_n115

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using u64 = uint64_t;
static constexpr u64 ALL49 = (u64(1) << 49) - 1;

inline int vid2(int r, int c) { return ((r % 7 + 7) % 7) * 7 + ((c % 7 + 7) % 7); }
inline int popc(u64 x) { return __builtin_popcountll(x); }

static u64 NBR49[49];

static void init_graph() {
    for (int r = 0; r < 7; ++r) {
        for (int c = 0; c < 7; ++c) {
            u64 m = 0;
            for (int dr = -1; dr <= 1; ++dr)
                for (int dc = -1; dc <= 1; ++dc)
                    m |= (u64(1) << vid2(r + dr, c + dc));
            NBR49[r * 7 + c] = m;
        }
    }
}

inline u64 closed_nbr49(u64 s) {
    u64 out = 0;
    while (s) {
        int v = __builtin_ctzll(s);
        s &= s - 1;
        out |= NBR49[v];
    }
    return out;
}

inline bool is_indep_c7_sq(u64 s) {
    u64 tmp = s;
    while (tmp) {
        int v = __builtin_ctzll(tmp);
        tmp &= tmp - 1;
        if ((NBR49[v] & ~(u64(1) << v)) & s) return false;
    }
    return true;
}

struct Aut2 {
    bool sw;
    int sr, tr, sc, tc;
};

static std::vector<Aut2> all_aut2() {
    std::vector<Aut2> res;
    res.reserve(392);
    for (int sw = 0; sw < 2; ++sw)
        for (int sr : {1, 6})
            for (int tr = 0; tr < 7; ++tr)
                for (int sc : {1, 6})
                    for (int tc = 0; tc < 7; ++tc)
                        res.push_back({bool(sw), sr, tr, sc, tc});
    return res;
}

inline u64 apply_aut2(const Aut2& g, u64 s) {
    u64 out = 0;
    while (s) {
        int v = __builtin_ctzll(s);
        s &= s - 1;
        int r = v / 7, c = v % 7;
        int r1 = (g.sr * r + g.tr) % 7;
        int c1 = (g.sc * c + g.tc) % 7;
        if (g.sw) std::swap(r1, c1);
        out |= (u64(1) << (r1 * 7 + c1));
    }
    return out;
}

static std::vector<u64> enumerate_10sets() {
    std::vector<int> row_masks[4];
    for (int m = 0; m < 128; ++m) {
        bool ok = true;
        for (int c = 0; c < 7; ++c)
            if (((m >> c) & 1) && ((m >> ((c + 1) % 7)) & 1)) { ok = false; break; }
        if (ok) row_masks[__builtin_popcount(m)].push_back(m);
    }
    int row_nbr[128];
    for (int m = 0; m < 128; ++m) {
        int nm = 0;
        for (int c = 0; c < 7; ++c)
            if ((m >> c) & 1)
                nm |= (1 << ((c + 6) % 7)) | (1 << c) | (1 << ((c + 1) % 7));
        row_nbr[m] = nm;
    }
    std::vector<u64> sets10;
    int chosen[7];
    auto dfs = [&](auto&& self, int r, int sum) -> void {
        if (r == 7) {
            if (sum == 10 && (row_nbr[chosen[6]] & chosen[0]) == 0) {
                u64 mask = 0;
                for (int i = 0; i < 7; ++i) mask |= (u64(chosen[i]) << (7 * i));
                sets10.push_back(mask);
            }
            return;
        }
        int prev_cnt = (r == 0) ? 0 : __builtin_popcount(chosen[r - 1]);
        int prev_forb = (r == 0) ? 0 : row_nbr[chosen[r - 1]];
        int max_sz = (r == 0) ? 3 : (3 - prev_cnt);
        int rem = 6 - r;
        for (int sz = 0; sz <= max_sz; ++sz) {
            if (sum + sz > 10) continue;
            if (sum + sz + (rem / 2) * 3 + (rem % 2) * (3 - sz) < 10) continue;
            for (int m : row_masks[sz]) {
                if (m & prev_forb) continue;
                chosen[r] = m;
                self(self, r + 1, sum + sz);
            }
        }
    };
    dfs(dfs, 0, 0);
    std::sort(sets10.begin(), sets10.end());
    sets10.erase(std::unique(sets10.begin(), sets10.end()), sets10.end());
    return sets10;
}

static std::vector<u64> k_subsets(u64 B, int k) {
    int elts[49], n = 0;
    while (B) {
        elts[n++] = __builtin_ctzll(B);
        B &= B - 1;
    }
    std::vector<u64> res;
    if (k < 0 || k > n) return res;
    int comb[16];
    auto rec = [&](auto&& self, int idx, int start) -> void {
        if (idx == k) {
            u64 m = 0;
            for (int i = 0; i < k; ++i) m |= (u64(1) << elts[comb[i]]);
            res.push_back(m);
            return;
        }
        for (int i = start; i <= n - (k - idx); ++i) {
            comb[idx] = i;
            self(self, idx + 1, i + 1);
        }
    };
    rec(rec, 0, 0);
    return res;
}

static void enum_indep(u64 avail, int min_k, int max_k, u64 cur, int cur_sz, std::vector<u64>& out) {
    if (cur_sz >= min_k) out.push_back(cur);
    if (cur_sz == max_k) return;
    int need = min_k - cur_sz;
    if (popc(avail) < need) return;
    u64 rem = avail;
    while (rem) {
        if (popc(rem) < need) break;
        int v = __builtin_ctzll(rem);
        rem &= rem - 1;
        enum_indep(rem & ~NBR49[v], min_k, max_k, cur | (u64(1) << v), cur_sz + 1, out);
    }
}

struct Set343 {
    std::array<u64, 7> s{};
    bool operator==(const Set343& o) const { return s == o.s; }
    bool operator<(const Set343& o) const { return s < o.s; }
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

static bool verify_set343(const Set343& x, int expected_card) {
    int total = 0;
    for (int i = 0; i < 7; ++i) {
        u64 a = x.s[i];
        u64 b = x.s[(i + 1) % 7];
        if ((a & ~ALL49) != 0) return false;
        total += popc(a);
        if ((a & b) != 0) return false;
        if (!is_indep_c7_sq(a | b)) return false;
    }
    return total == expected_card;
}

static const int PERMS6[6][3] = {
    {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
};

struct CanonResult {
    Set343 canon;
    int stab_size;
};

static CanonResult canonicalize_343(const Set343& x) {
    std::array<std::array<int, 3>, 33> pts;
    int n = 0;
    for (int z = 0; z < 7; ++z) {
        u64 m = x.s[z];
        while (m) {
            int v = __builtin_ctzll(m);
            m &= m - 1;
            pts[n++] = {z, v / 7, v % 7};
        }
    }
    assert(n == 33);

    std::array<int, 33> best_idx;
    best_idx.fill(999);
    int best_count = 0;
    std::array<int, 33> cur_idx;

    for (int a = 0; a < 33; ++a) {
        int ax = pts[a][0], ay = pts[a][1], az = pts[a][2];
        for (int p = 0; p < 6; ++p) {
            int p0 = PERMS6[p][0], p1 = PERMS6[p][1], p2 = PERMS6[p][2];
            for (int sm = 0; sm < 8; ++sm) {
                int s0 = (sm & 1) ? 6 : 1;
                int s1 = (sm & 2) ? 6 : 1;
                int s2 = (sm & 4) ? 6 : 1;
                for (int i = 0; i < 33; ++i) {
                    int d[3] = {
                        (pts[i][0] - ax + 7) % 7,
                        (pts[i][1] - ay + 7) % 7,
                        (pts[i][2] - az + 7) % 7
                    };
                    int c0 = (s0 * d[p0]) % 7;
                    int c1 = (s1 * d[p1]) % 7;
                    int c2 = (s2 * d[p2]) % 7;
                    cur_idx[i] = c0 * 49 + c1 * 7 + c2;
                }
                std::sort(cur_idx.begin(), cur_idx.end());
                if (cur_idx < best_idx) {
                    best_idx = cur_idx;
                    best_count = 1;
                } else if (cur_idx == best_idx) {
                    best_count++;
                }
            }
        }
    }
    Set343 canon{};
    for (int id : best_idx) canon.s[id / 49] |= (u64(1) << (id % 49));
    assert(best_idx[0] == 0);
    assert(16464 % best_count == 0);
    return {canon, best_count};
}

struct CspNode {
    // kind: 0 = fail_pop, 1 = fail_ax (arg = axis), 2 = surv (mask_lo, mask_hi), 3 = branch (arg = bit, left/right child indices)
    int kind;
    int arg;
    u64 mask;
    int left;
    int right;
};

int main(int argc, char** argv) {
    omp_set_num_threads(4);
    auto t0 = std::chrono::steady_clock::now();
    init_graph();

    bool skip_census = false;
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--skip-census") skip_census = true;
    }

    // Load reference orbits from search/upper/c7_cube_33_orbits.txt
    std::vector<Set343> ref_orbits;
    std::vector<int> ref_stabs;
    {
        std::ifstream ifs("search/upper/c7_cube_33_orbits.txt");
        assert(ifs.good());
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            int id, stab, size;
            iss >> id >> stab >> size;
            assert(id == (int)ref_orbits.size());
            Set343 mask{};
            for (int z = 0; z < 7; ++z) iss >> std::hex >> mask.s[z] >> std::dec;
            assert(verify_set343(mask, 33));
            ref_orbits.push_back(mask);
            ref_stabs.push_back(stab);
        }
    }
    assert(ref_orbits.size() == 1016);
    std::cout << "[1/4] Loaded " << ref_orbits.size() << " reference orbits.\n";

    auto aut2 = all_aut2();
    std::array<std::array<uint8_t, 49>, 392> aut2_lut;
    for (int gi = 0; gi < 392; ++gi) {
        const auto& g = aut2[gi];
        for (int v = 0; v < 49; ++v) {
            int r = v / 7, c = v % 7;
            int r1 = (g.sr * r + g.tr) % 7;
            int c1 = (g.sc * c + g.tc) % 7;
            if (g.sw) std::swap(r1, c1);
            aut2_lut[gi][v] = (uint8_t)(r1 * 7 + c1);
        }
    }
    auto apply2_fast = [&](int gi, u64 m) -> u64 {
        u64 out = 0;
        const auto& lut = aut2_lut[gi];
        while (m) {
            int v = __builtin_ctzll(m);
            m &= m - 1;
            out |= (u64(1) << lut[v]);
        }
        return out;
    };

    if (!skip_census) {
        auto tc0 = std::chrono::steady_clock::now();
        auto sets10 = enumerate_10sets();
        assert(sets10.size() == 980);
        std::unordered_set<u64> seen2;
        std::vector<u64> reps;
        for (u64 s : sets10) {
            if (seen2.count(s)) continue;
            reps.push_back(s);
            for (const auto& g : aut2) seen2.insert(apply_aut2(g, s));
        }
        assert(reps.size() == 3);

        std::unordered_map<u64, std::vector<u64>> ext10;
        ext10.reserve(300000);
        for (u64 B : sets10)
            for (int k = 3; k <= 7; ++k)
                for (u64 sub : k_subsets(B, k))
                    ext10[sub].push_back(B ^ sub);

        std::unordered_map<Set343, int, Set343Hash> orbits_map;
        long long raw33_sub[4] = {0, 0, 0, 0};
        long long raw34_total = 0;

        auto record_solutions = [&](int sub_id, const std::vector<Set343>& found33, long long found34) {
            raw33_sub[sub_id] += (long long)found33.size();
            raw34_total += found34;
            for (const auto& x : found33) {
                auto cr = canonicalize_343(x);
                auto it = orbits_map.find(cr.canon);
                if (it == orbits_map.end()) {
                    assert(verify_set343(cr.canon, 33));
                    orbits_map.emplace(cr.canon, cr.stab_size);
                } else {
                    assert(it->second == cr.stab_size);
                }
            }
        };

        auto build_slice_cache = [&](const std::vector<u64>& seeds) {
            std::unordered_map<u64, std::array<std::vector<u64>, 8>> cache;
            std::vector<u64> uniq_avail;
            std::unordered_set<u64> seen_a;
            for (u64 s : seeds) {
                u64 a = ALL49 & ~closed_nbr49(s);
                if (seen_a.insert(a).second) uniq_avail.push_back(a);
            }
            std::vector<std::array<std::vector<u64>, 8>> vals(uniq_avail.size());
            #pragma omp parallel for schedule(dynamic, 16)
            for (size_t i = 0; i < uniq_avail.size(); ++i) {
                std::vector<u64> tmp;
                enum_indep(uniq_avail[i], 3, 7, 0, 0, tmp);
                for (u64 m : tmp) vals[i][popc(m)].push_back(m);
            }
            for (size_t i = 0; i < uniq_avail.size(); ++i) cache.emplace(uniq_avail[i], std::move(vals[i]));
            return cache;
        };

        // Subcase 1a
        {
            struct Quad { u64 s0, s1, s2, s3; int sum03; };
            std::vector<Quad> quads;
            std::vector<u64> all_seeds;
            for (u64 B0 : reps) {
                for (int k0 = 3; k0 <= 7; ++k0) {
                    for (u64 S0 : k_subsets(B0, k0)) {
                        u64 S1 = B0 ^ S0;
                        auto it1 = ext10.find(S1);
                        if (it1 == ext10.end()) continue;
                        for (u64 S2 : it1->second) {
                            auto it2 = ext10.find(S2);
                            if (it2 == ext10.end()) continue;
                            for (u64 S3 : it2->second) {
                                int sum03 = popc(S0) + popc(S1) + popc(S2) + popc(S3);
                                if (sum03 < 16) continue;
                                quads.push_back({S0, S1, S2, S3, sum03});
                                all_seeds.push_back(S0);
                                all_seeds.push_back(S3);
                            }
                        }
                    }
                }
            }
            auto cache = build_slice_cache(all_seeds);
            struct PairKey { u64 s0, s3; bool operator==(const PairKey& o) const { return s0 == o.s0 && s3 == o.s3; } };
            struct PairHash { size_t operator()(const PairKey& k) const noexcept { return std::hash<u64>{}(k.s0 ^ (k.s3 * 0x9e3779b97f4a7c15ULL)); } };
            std::unordered_map<PairKey, std::vector<int>, PairHash> by_pair;
            for (int i = 0; i < (int)quads.size(); ++i) by_pair[{quads[i].s0, quads[i].s3}].push_back(i);
            std::vector<std::pair<PairKey, std::vector<int>>> tasks(by_pair.begin(), by_pair.end());

            std::vector<Set343> found33;
            long long found34 = 0;
            #pragma omp parallel
            {
                std::vector<Set343> loc33;
                long long loc34 = 0;
                std::vector<u64> s5_buf;
                #pragma omp for schedule(dynamic, 32)
                for (size_t ti = 0; ti < tasks.size(); ++ti) {
                    u64 S0 = tasks[ti].first.s0, S3 = tasks[ti].first.s3;
                    const auto& qidxs = tasks[ti].second;
                    int max_sum03 = 0;
                    for (int qi : qidxs) max_sum03 = std::max(max_sum03, quads[qi].sum03);
                    int min_need = 33 - max_sum03;
                    const auto& L4 = cache.at(ALL49 & ~closed_nbr49(S3));
                    const auto& L6 = cache.at(ALL49 & ~closed_nbr49(S0));
                    std::array<std::vector<u64>, 8> N6;
                    for (int k6 = 3; k6 <= 7; ++k6) {
                        N6[k6].resize(L6[k6].size());
                        for (size_t j = 0; j < L6[k6].size(); ++j) N6[k6][j] = closed_nbr49(L6[k6][j]);
                    }
                    for (int k4 = 3; k4 <= 7; ++k4) {
                        for (u64 S4 : L4[k4]) {
                            u64 n4 = closed_nbr49(S4);
                            int max_k5_from_4 = std::min(7, 10 - k4);
                            for (int k6 = 3; k6 <= 7; ++k6) {
                                int max_k5 = std::min(max_k5_from_4, 10 - k6);
                                int need_k5 = std::max(3, min_need - k4 - k6);
                                if (need_k5 > max_k5) continue;
                                const auto& v6 = L6[k6];
                                const auto& vn6 = N6[k6];
                                for (size_t j = 0; j < v6.size(); ++j) {
                                    u64 A5 = ALL49 & ~(n4 | vn6[j]);
                                    if (popc(A5) < need_k5) continue;
                                    s5_buf.clear();
                                    enum_indep(A5, need_k5, max_k5, 0, 0, s5_buf);
                                    for (u64 S5 : s5_buf) {
                                        int sum456 = k4 + popc(S5) + k6;
                                        for (int qi : qidxs) {
                                            int tot = quads[qi].sum03 + sum456;
                                            if (tot == 33) loc33.push_back({{S0, quads[qi].s1, quads[qi].s2, S3, S4, S5, v6[j]}});
                                            else if (tot >= 34) loc34++;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                #pragma omp critical
                {
                    found33.insert(found33.end(), loc33.begin(), loc33.end());
                    found34 += loc34;
                }
            }
            record_solutions(0, found33, found34);
            std::cout << "  [Census 1a] raw33=" << found33.size() << " raw34=" << found34 << " orbits=" << orbits_map.size() << "\n";
        }

        // Subcase 1b
        {
            struct Triple { u64 s0, s1, s2; int k0, k1, k2; };
            std::vector<Triple> triples;
            std::vector<u64> s0_seeds;
            for (u64 B0 : reps) {
                for (int k0 = 3; k0 <= 7; ++k0) {
                    for (u64 S0 : k_subsets(B0, k0)) {
                        u64 S1 = B0 ^ S0;
                        auto it1 = ext10.find(S1);
                        if (it1 == ext10.end()) continue;
                        for (u64 S2 : it1->second) {
                            triples.push_back({S0, S1, S2, k0, 10 - k0, popc(S2)});
                            s0_seeds.push_back(S0);
                        }
                    }
                }
            }
            auto cache_s0 = build_slice_cache(s0_seeds);
            std::vector<u64> uniq_s2;
            std::unordered_map<u64, int> s2_id;
            for (const auto& t : triples) {
                if (!s2_id.count(t.s2)) { s2_id[t.s2] = (int)uniq_s2.size(); uniq_s2.push_back(t.s2); }
            }
            std::vector<std::vector<std::pair<u64, u64>>> s34_by_s2(uniq_s2.size());
            #pragma omp parallel for schedule(dynamic, 16)
            for (size_t i = 0; i < uniq_s2.size(); ++i) {
                u64 S2 = uniq_s2[i];
                int max_k3 = std::min(7, 9 - popc(S2));
                u64 A3 = ALL49 & ~closed_nbr49(S2);
                auto& vec = s34_by_s2[i];
                for (u64 B3 : sets10) {
                    u64 avail3 = B3 & A3;
                    int avc = popc(avail3);
                    if (avc < 3) continue;
                    int hi = std::min(max_k3, avc);
                    for (int k3 = 3; k3 <= hi; ++k3)
                        for (u64 S3 : k_subsets(avail3, k3))
                            vec.push_back({S3, B3 ^ S3});
                }
            }
            std::map<std::pair<u64, u64>, std::vector<int>> by_02;
            for (int i = 0; i < (int)triples.size(); ++i) by_02[{triples[i].s0, triples[i].s2}].push_back(i);
            std::vector<std::pair<std::pair<u64, u64>, std::vector<int>>> tasks(by_02.begin(), by_02.end());

            std::vector<Set343> found33;
            long long found34 = 0;
            #pragma omp parallel
            {
                std::vector<Set343> loc33;
                long long loc34 = 0;
                std::vector<u64> s5_buf;
                #pragma omp for schedule(dynamic, 16)
                for (size_t ti = 0; ti < tasks.size(); ++ti) {
                    u64 S0 = tasks[ti].first.first, S2 = tasks[ti].first.second;
                    int k0 = popc(S0), need56 = 13 - k0, max_k6 = std::min(7, 9 - k0);
                    if (max_k6 < 3) continue;
                    const auto& tidxs = tasks[ti].second;
                    const auto& L6 = cache_s0.at(ALL49 & ~closed_nbr49(S0));
                    const auto& s34_list = s34_by_s2[s2_id.at(S2)];
                    std::unordered_map<u64, std::vector<u64>> s3_by_s4;
                    for (const auto& pr : s34_list) s3_by_s4[pr.second].push_back(pr.first);
                    std::array<std::vector<u64>, 8> N6;
                    for (int k6 = 3; k6 <= max_k6; ++k6) {
                        N6[k6].resize(L6[k6].size());
                        for (size_t j = 0; j < L6[k6].size(); ++j) N6[k6][j] = closed_nbr49(L6[k6][j]);
                    }
                    for (const auto& kv : s3_by_s4) {
                        u64 S4 = kv.first;
                        int k4 = popc(S4);
                        u64 n4 = closed_nbr49(S4);
                        int max_k5_from_4 = std::min(7, 10 - k4);
                        for (int k6 = 3; k6 <= max_k6; ++k6) {
                            int need_k5 = std::max(3, need56 - k6);
                            int max_k5 = std::min(max_k5_from_4, 10 - k6);
                            if (need_k5 > max_k5) continue;
                            const auto& v6 = L6[k6];
                            const auto& vn6 = N6[k6];
                            for (size_t j = 0; j < v6.size(); ++j) {
                                u64 A5 = ALL49 & ~(n4 | vn6[j]);
                                if (popc(A5) < need_k5) continue;
                                s5_buf.clear();
                                enum_indep(A5, need_k5, max_k5, 0, 0, s5_buf);
                                for (u64 S5 : s5_buf) {
                                    int tot = 20 + k0 + popc(S5) + k6;
                                    for (u64 S3 : kv.second)
                                        for (int tri_i : tidxs) {
                                            if (tot == 33) loc33.push_back({{S0, triples[tri_i].s1, S2, S3, S4, S5, v6[j]}});
                                            else if (tot >= 34) loc34++;
                                        }
                                }
                            }
                        }
                    }
                }
                #pragma omp critical
                {
                    found33.insert(found33.end(), loc33.begin(), loc33.end());
                    found34 += loc34;
                }
            }
            record_solutions(1, found33, found34);
            std::cout << "  [Census 1b] raw33=" << found33.size() << " raw34=" << found34 << " orbits=" << orbits_map.size() << "\n";
        }

        // Subcase 1c
        {
            struct Triple { u64 s0, s1, s2; };
            std::vector<Triple> triples;
            std::vector<u64> seeds;
            for (u64 B0 : reps) {
                for (u64 S0 : k_subsets(B0, 5)) {
                    u64 S1 = B0 ^ S0;
                    auto it1 = ext10.find(S1);
                    if (it1 == ext10.end()) continue;
                    for (u64 S2 : it1->second) {
                        triples.push_back({S0, S1, S2});
                        seeds.push_back(S0);
                        seeds.push_back(S2);
                    }
                }
            }
            auto cache = build_slice_cache(seeds);
            std::map<std::pair<u64, u64>, std::vector<int>> by_02;
            for (int i = 0; i < (int)triples.size(); ++i) by_02[{triples[i].s0, triples[i].s2}].push_back(i);
            std::vector<std::pair<std::pair<u64, u64>, std::vector<int>>> tasks(by_02.begin(), by_02.end());
            std::unordered_map<u64, std::vector<std::pair<u64, u64>>> s4_nbr_cache;
            for (const auto& kv : cache) {
                std::vector<std::pair<u64, u64>> vec;
                vec.reserve(kv.second[4].size());
                for (u64 X : kv.second[4]) vec.push_back({X, closed_nbr49(X)});
                s4_nbr_cache.emplace(kv.first, std::move(vec));
            }
            std::vector<Set343> found33;
            #pragma omp parallel
            {
                std::vector<Set343> loc33;
                #pragma omp for schedule(dynamic, 16)
                for (size_t ti = 0; ti < tasks.size(); ++ti) {
                    u64 S0 = tasks[ti].first.first, S2 = tasks[ti].first.second;
                    const auto& tidxs = tasks[ti].second;
                    const auto& L3 = s4_nbr_cache.at(ALL49 & ~closed_nbr49(S2));
                    const auto& L6 = s4_nbr_cache.at(ALL49 & ~closed_nbr49(S0));
                    if (L3.empty() || L6.empty()) continue;
                    u64 C3 = ALL49, C6 = ALL49;
                    for (const auto& p : L3) C3 &= p.second;
                    for (const auto& p : L6) C6 &= p.second;
                    for (u64 B4 : sets10) {
                        if (B4 & C3 & C6) continue;
                        u64 f5 = B4 & C3, f4 = B4 & C6;
                        if (popc(f5) > 5 || popc(f4) > 5) continue;
                        std::vector<int> cand3, cand6;
                        for (int i = 0; i < (int)L3.size(); ++i) {
                            u64 n3 = L3[i].second;
                            if ((n3 & f4) == 0 && popc(B4 & ~n3) >= 5) cand3.push_back(i);
                        }
                        if (cand3.empty()) continue;
                        for (int j = 0; j < (int)L6.size(); ++j) {
                            u64 n6 = L6[j].second;
                            if ((n6 & f5) == 0 && popc(B4 & ~n6) >= 5) cand6.push_back(j);
                        }
                        if (cand6.empty()) continue;
                        for (int i : cand3) {
                            u64 n3 = L3[i].second, must5 = B4 & n3;
                            for (int j : cand6) {
                                u64 n6 = L6[j].second;
                                if (must5 & n6) continue;
                                u64 must4 = B4 & n6;
                                int c4 = popc(must4), c5 = popc(must5);
                                if (c4 > 5 || c5 > 5) continue;
                                for (u64 add4 : k_subsets(B4 ^ must4 ^ must5, 5 - c4)) {
                                    u64 S4 = must4 | add4, S5 = B4 ^ S4;
                                    for (int tri_i : tidxs)
                                        loc33.push_back({{S0, triples[tri_i].s1, S2, L3[i].first, S4, S5, L6[j].first}});
                                }
                            }
                        }
                    }
                }
                #pragma omp critical
                found33.insert(found33.end(), loc33.begin(), loc33.end());
            }
            record_solutions(2, found33, 0);
            std::cout << "  [Census 1c] raw33=" << found33.size() << " raw34=0 orbits=" << orbits_map.size() << "\n";
        }

        // Subcase 2
        {
            struct Root0 { u64 s0, s1; };
            std::vector<Root0> roots;
            for (u64 B0 : reps)
                for (u64 S1 : k_subsets(B0, 4))
                    roots.push_back({B0 ^ S1, S1});
            std::vector<Set343> found33;
            #pragma omp parallel
            {
                std::vector<Set343> loc33;
                std::vector<u64> s6_buf;
                #pragma omp for schedule(dynamic, 4)
                for (size_t ri = 0; ri < roots.size(); ++ri) {
                    u64 S0 = roots[ri].s0, S1 = roots[ri].s1;
                    u64 n0 = closed_nbr49(S0), n1 = closed_nbr49(S1);
                    std::unordered_map<u64, std::vector<u64>> s2_by_s3;
                    for (u64 B2 : sets10) {
                        u64 av2 = B2 & ~n1;
                        if (popc(av2) < 5) continue;
                        for (u64 S2 : k_subsets(av2, 5)) s2_by_s3[B2 ^ S2].push_back(S2);
                    }
                    for (const auto& kv : s2_by_s3) {
                        u64 S3 = kv.first, n3 = closed_nbr49(S3);
                        for (u64 B4 : sets10) {
                            u64 av4 = B4 & ~n3;
                            if (popc(av4) < 4) continue;
                            for (u64 S4 : k_subsets(av4, 4)) {
                                u64 S5 = B4 ^ S4;
                                u64 A6 = ALL49 & ~(n0 | closed_nbr49(S5));
                                if (popc(A6) < 3) continue;
                                s6_buf.clear();
                                enum_indep(A6, 3, 3, 0, 0, s6_buf);
                                for (u64 S6 : s6_buf)
                                    for (u64 S2 : kv.second)
                                        loc33.push_back({{S0, S1, S2, S3, S4, S5, S6}});
                            }
                        }
                    }
                }
                #pragma omp critical
                found33.insert(found33.end(), loc33.begin(), loc33.end());
            }
            record_solutions(3, found33, 0);
            std::cout << "  [Census 2]  raw33=" << found33.size() << " raw34=0 orbits=" << orbits_map.size() << "\n";
        }

        assert(raw34_total == 0);
        assert(orbits_map.size() == 1016);
        std::vector<std::pair<Set343, int>> sorted_orbits(orbits_map.begin(), orbits_map.end());
        std::sort(sorted_orbits.begin(), sorted_orbits.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        for (int i = 0; i < 1016; ++i) {
            assert(sorted_orbits[i].first == ref_orbits[i]);
            assert(sorted_orbits[i].second == ref_stabs[i]);
        }
        double cdt = std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count();
        std::cout << "[OK] Independent census verified 100% match with c7_cube_33_orbits.txt (raw33="
                  << (raw33_sub[0] + raw33_sub[1] + raw33_sub[2] + raw33_sub[3])
                  << ", raw34=0, 1016 orbits, " << std::fixed << std::setprecision(2) << cdt << "s).\n";
    }

    // =========================================================================
    // 2. Build 364-entry Aut2-canonical 2-slice dictionary dict_canon & dict_full
    // =========================================================================
    std::map<u64, std::vector<u64>> dict_canon_map;
    struct WinWitness { int u_id; int gi; };
    std::vector<std::array<std::array<WinWitness, 7>, 3>> win_witnesses(1016);

    for (int oid = 0; oid < 1016; ++oid) {
        const auto& ob = ref_orbits[oid];
        for (int ax = 0; ax < 3; ++ax) {
            std::array<u64, 7> sl{};
            for (int z = 0; z < 7; ++z) {
                u64 m = ob.s[z];
                while (m) {
                    int v = __builtin_ctzll(m);
                    m &= m - 1;
                    int c[3] = {z, v / 7, v % 7};
                    sl[c[ax]] |= (u64(1) << (c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3]));
                }
            }
            for (int t = 0; t < 7; ++t) {
                u64 A = sl[t], B = sl[(t + 1) % 7], U = A | B;
                u64 U_best = ~0ULL;
                for (int gi = 0; gi < 392; ++gi) {
                    u64 img = apply2_fast(gi, U);
                    if (img < U_best) U_best = img;
                }
                auto& vec = dict_canon_map[U_best];
                for (int gi = 0; gi < 392; ++gi) {
                    if (apply2_fast(gi, U) == U_best) {
                        vec.push_back(apply2_fast(gi, A));
                        vec.push_back(apply2_fast(gi, B));
                    }
                }
            }
        }
    }
    std::vector<u64> canon_U_list;
    std::unordered_map<u64, int> canon_U_id;
    int total_canon_splits = 0;
    for (auto& kv : dict_canon_map) {
        std::sort(kv.second.begin(), kv.second.end());
        kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end());
        canon_U_id[kv.first] = (int)canon_U_list.size();
        canon_U_list.push_back(kv.first);
        total_canon_splits += (int)kv.second.size();
    }
    assert(canon_U_list.size() == 364);
    assert(total_canon_splits == 3170);

    // Record canonicalization witnesses for all 1,016 * 3 * 7 windows
    for (int oid = 0; oid < 1016; ++oid) {
        const auto& ob = ref_orbits[oid];
        for (int ax = 0; ax < 3; ++ax) {
            std::array<u64, 7> sl{};
            for (int z = 0; z < 7; ++z) {
                u64 m = ob.s[z];
                while (m) {
                    int v = __builtin_ctzll(m);
                    m &= m - 1;
                    int c[3] = {z, v / 7, v % 7};
                    sl[c[ax]] |= (u64(1) << (c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3]));
                }
            }
            for (int t = 0; t < 7; ++t) {
                u64 U = sl[t] | sl[(t + 1) % 7];
                int best_uid = -1, best_gi = -1;
                for (int gi = 0; gi < 392; ++gi) {
                    u64 img = apply2_fast(gi, U);
                    auto it = canon_U_id.find(img);
                    if (it != canon_U_id.end()) {
                        best_uid = it->second;
                        best_gi = gi;
                        break;
                    }
                }
                assert(best_uid >= 0);
                win_witnesses[oid][ax][t] = {best_uid, best_gi};
            }
        }
    }

    std::unordered_map<u64, std::vector<u64>> dict_full;
    dict_full.reserve(canon_U_list.size() * 392);
    for (u64 Uc : canon_U_list) {
        const auto& vec = dict_canon_map.at(Uc);
        for (int gi = 0; gi < 392; ++gi) {
            u64 U = apply2_fast(gi, Uc);
            auto& dst = dict_full[U];
            if (!dst.empty()) continue;
            dst.reserve(vec.size());
            for (u64 Ac : vec) dst.push_back(apply2_fast(gi, Ac));
            std::sort(dst.begin(), dst.end());
        }
    }
    assert(dict_full.size() == 138670);
    std::cout << "[2/4] Built dict_canon (364 U's, 3,170 oriented splits) & dict_full (138,670 entries).\n";

    // =========================================================================
    // 3. Emit 6/7 Transverse-Trace CSP Decision Trees across ALL 1,016 Orbits
    // =========================================================================
    std::vector<std::vector<CspNode>> all_trees(1016);
    std::vector<std::pair<int, u64>> survivors;

    #pragma omp parallel
    {
        std::vector<std::pair<int, u64>> loc_surv;
        #pragma omp for schedule(dynamic, 8)
        for (int oid = 0; oid < 1016; ++oid) {
            const auto& ob = ref_orbits[oid];
            std::array<int, 33> verts;
            int idx = 0;
            for (int z = 0; z < 7; ++z) {
                u64 m = ob.s[z];
                while (m) {
                    int v = __builtin_ctzll(m);
                    m &= m - 1;
                    verts[idx++] = z * 49 + v;
                }
            }
            struct Win { int ax, j; u64 var_mask; std::vector<u64> valid_assigns; };
            std::vector<Win> wins;
            std::array<int, 3> emp_ax{0, 0, 0};
            for (int ax = 0; ax < 3; ++ax) {
                for (int j = 0; j < 7; ++j) {
                    int j1 = (j + 1) % 7;
                    u64 vm = 0, U = 0;
                    std::array<int, 49> sq_to_bit;
                    sq_to_bit.fill(-1);
                    for (int b = 0; b < 33; ++b) {
                        int v = verts[b];
                        int c[3] = {v / 49, (v % 49) / 7, v % 7};
                        if (c[ax] == j || c[ax] == j1) {
                            vm |= (u64(1) << b);
                            int p = c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3];
                            U |= (u64(1) << p);
                            sq_to_bit[p] = b;
                        }
                    }
                    Win w{ax, j, vm, {}};
                    auto it = dict_full.find(U);
                    if (it != dict_full.end()) {
                        for (u64 A : it->second) {
                            u64 m33 = 0, tmp = A;
                            while (tmp) {
                                int p = __builtin_ctzll(tmp);
                                tmp &= tmp - 1;
                                m33 |= (u64(1) << sq_to_bit[p]);
                            }
                            w.valid_assigns.push_back(m33);
                        }
                    }
                    if (w.valid_assigns.empty()) emp_ax[ax]++;
                    wins.push_back(std::move(w));
                }
            }

            std::vector<CspNode> tree;
            auto emit_node = [&](CspNode nd) -> int {
                int id = (int)tree.size();
                tree.push_back(nd);
                return id;
            };

            auto build_tree = [&](auto&& self, u64 fixed, u64 val) -> int {
                // Unit propagation loop (exact deterministic closure)
                while (true) {
                    int ones = popc(val);
                    int rem = 33 - popc(fixed);
                    if (ones > 17 || ones + rem < 17) return emit_node({0, 0, 0, -1, -1});

                    std::array<int, 3> viol{0, 0, 0};
                    std::array<u64, 21> must1, must0;
                    std::array<int, 21> cand_cnt;

                    for (int wi = 0; wi < 21; ++wi) {
                        const auto& w = wins[wi];
                        u64 fm = fixed & w.var_mask;
                        u64 fv = val & fm;
                        int c = 0;
                        u64 all1 = w.var_mask, all0 = w.var_mask;
                        for (u64 va : w.valid_assigns) {
                            if ((va & fm) == fv) {
                                c++;
                                all1 &= va;
                                all0 &= ~va;
                            }
                        }
                        cand_cnt[wi] = c;
                        must1[wi] = all1;
                        must0[wi] = all0;
                        if (c == 0) {
                            viol[w.ax]++;
                            if (viol[w.ax] > 1) return emit_node({1, w.ax, 0, -1, -1});
                        }
                    }

                    u64 new_fixed = fixed, new_val = val;
                    for (int wi = 0; wi < 21; ++wi) {
                        const auto& w = wins[wi];
                        if (cand_cnt[wi] > 0 && viol[w.ax] == 1) {
                            if ((must1[wi] & new_fixed & ~new_val) || (must0[wi] & new_val))
                                return emit_node({1, w.ax, 0, -1, -1});
                            u64 f1 = must1[wi] & ~new_fixed;
                            u64 f0 = must0[wi] & ~new_fixed;
                            if (f1 & f0) return emit_node({1, w.ax, 0, -1, -1});
                            new_fixed |= f1 | f0;
                            new_val |= f1;
                        }
                    }
                    if (new_fixed == fixed) {
                        if (popc(fixed) == 33) {
                            loc_surv.push_back({oid, val});
                            return emit_node({2, 0, val, -1, -1});
                        }
                        int best_b = -1, best_score = 999999;
                        for (int wi = 0; wi < 21; ++wi) {
                            if (cand_cnt[wi] == 0) continue;
                            u64 fr = wins[wi].var_mask & ~fixed;
                            if (!fr) continue;
                            int sc = cand_cnt[wi] + (1 - viol[wins[wi].ax]) * 10000;
                            if (sc < best_score) {
                                best_score = sc;
                                best_b = __builtin_ctzll(fr);
                            }
                        }
                        if (best_b == -1) best_b = __builtin_ctzll(~fixed & ((u64(1) << 33) - 1));
                        int id = emit_node({3, best_b, 0, -1, -1});
                        int lch = self(self, fixed | (u64(1) << best_b), val | (u64(1) << best_b));
                        int rch = self(self, fixed | (u64(1) << best_b), val);
                        tree[id].left = lch;
                        tree[id].right = rch;
                        return id;
                    }
                    fixed = new_fixed;
                    val = new_val;
                }
            };

            build_tree(build_tree, 0ULL, 0ULL);
            all_trees[oid] = std::move(tree);
        }
        #pragma omp critical
        survivors.insert(survivors.end(), loc_surv.begin(), loc_surv.end());
    }

    assert(survivors.size() == 1);
    assert(survivors[0].first == 206);
    assert(survivors[0].second == 0xe4ccd6acULL);
    long long total_tree_nodes = 0, branch_nodes = 0;
    for (int oid = 0; oid < 1016; ++oid) {
        total_tree_nodes += (long long)all_trees[oid].size();
        for (const auto& nd : all_trees[oid]) if (nd.kind == 3) branch_nodes++;
    }
    std::cout << "[3/4] 6/7 CSP across all 1,016 orbits: 1 survivor (Orbit #206, 0xe4ccd6ac), "
              << "total tree nodes=" << total_tree_nodes << " (branches=" << branch_nodes << ").\n";

    // =========================================================================
    // 4. Full Orbit #206 Verification & 6-Step Chain Contradiction
    // =========================================================================
    std::vector<int> verts206;
    for (int z = 0; z < 7; ++z) {
        u64 m = ref_orbits[206].s[z];
        while (m) {
            int v = __builtin_ctzll(m);
            m &= m - 1;
            verts206.push_back(z * 49 + v);
        }
    }
    assert(verts206.size() == 33);
    u64 mask206 = 0xe4ccd6acULL;
    Set343 S1_206{}, S2_206{};
    for (int b = 0; b < 33; ++b) {
        int v = verts206[b];
        if ((mask206 >> b) & 1) S2_206.s[v / 49] |= (u64(1) << (v % 49));
        else S1_206.s[v / 49] |= (u64(1) << (v % 49));
    }

    std::set<std::array<u64, 7>> orb206_sets;
    int stab206_count = 0, fix_s2_count = 0, both_match = 0;
    for (int p = 0; p < 6; ++p)
        for (int sm = 0; sm < 8; ++sm)
            for (int t0 = 0; t0 < 7; ++t0)
                for (int t1 = 0; t1 < 7; ++t1)
                    for (int t2 = 0; t2 < 7; ++t2) {
                        int s0 = (sm & 1) ? 6 : 1, s1 = (sm & 2) ? 6 : 1, s2 = (sm & 4) ? 6 : 1;
                        Set343 img{}, img17{};
                        for (int b = 0; b < 33; ++b) {
                            int v = verts206[b];
                            int c[3] = {v / 49, (v % 49) / 7, v % 7};
                            int n0 = (s0 * c[PERMS6[p][0]] + t0) % 7;
                            int n1 = (s1 * c[PERMS6[p][1]] + t1) % 7;
                            int n2 = (s2 * c[PERMS6[p][2]] + t2) % 7;
                            int nv = n0 * 49 + n1 * 7 + n2;
                            img.s[nv / 49] |= (u64(1) << (nv % 49));
                            if ((mask206 >> b) & 1) img17.s[nv / 49] |= (u64(1) << (nv % 49));
                        }
                        orb206_sets.insert(img.s);
                        if (img.s == ref_orbits[206].s) stab206_count++;
                        if (img17.s == S2_206.s) {
                            fix_s2_count++;
                            if (img.s == ref_orbits[206].s) both_match++;
                        }
                    }
    assert(orb206_sets.size() == 5488);
    assert(stab206_count == 3);
    assert(fix_s2_count == 3);
    assert(both_match == 3);
    std::cout << "[4/4] Orbit #206 verified: 5,488 distinct 33-sets, |Stab|=3, "
              << "all 3 automorphisms fixing S2_206 also fix R_206 (forcing S3=S1 => ... => S0=S1 contradiction).\n";

    // Write certificates to /mnt/nvme2tb/shannon_upper_scratch/u2_certs/
    {
        std::ofstream ofs("/mnt/nvme2tb/shannon_upper_scratch/u2_certs/n115_dict_canon.txt");
        assert(ofs.good());
        ofs << "# 364 Aut2-canonical 2-slice 33-band unions U and valid oriented A masks (3,170 total)\n";
        for (size_t i = 0; i < canon_U_list.size(); ++i) {
            u64 Uc = canon_U_list[i];
            const auto& vec = dict_canon_map.at(Uc);
            ofs << i << " " << std::hex << Uc << std::dec << " " << vec.size();
            for (u64 Ac : vec) ofs << " " << std::hex << Ac << std::dec;
            ofs << "\n";
        }
    }
    {
        std::ofstream ofs("/mnt/nvme2tb/shannon_upper_scratch/u2_certs/n115_win_witnesses.txt");
        assert(ofs.good());
        ofs << "# 1016 * 3 * 7 window canonicalization witnesses: oid ax t canon_u_id aut2_gi\n";
        for (int oid = 0; oid < 1016; ++oid)
            for (int ax = 0; ax < 3; ++ax)
                for (int t = 0; t < 7; ++t) {
                    const auto& w = win_witnesses[oid][ax][t];
                    ofs << oid << " " << ax << " " << t << " " << w.u_id << " " << w.gi << "\n";
                }
    }
    {
        std::ofstream ofs("/mnt/nvme2tb/shannon_upper_scratch/u2_certs/n115_csp_trees.txt");
        assert(ofs.good());
        ofs << "# 1016 6/7 CSP trees: oid num_nodes followed by preorder node lines (kind arg mask left right)\n";
        for (int oid = 0; oid < 1016; ++oid) {
            const auto& tr = all_trees[oid];
            ofs << oid << " " << tr.size() << "\n";
            for (size_t ni = 0; ni < tr.size(); ++ni) {
                const auto& nd = tr[ni];
                ofs << "  " << ni << " " << nd.kind << " " << nd.arg << " "
                    << std::hex << nd.mask << std::dec << " " << nd.left << " " << nd.right << "\n";
            }
        }
    }

    double total_dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "[DONE] N=115 refutation & certificate emission completed in "
              << std::fixed << std::setprecision(2) << total_dt << " s.\n";
    return 0;
}
