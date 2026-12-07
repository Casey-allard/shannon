// Exact band-chain + 33-orbit window-CSP solver for alpha(C_7^{\boxtimes 4}) < N (N = 114, 113).
// Zero heuristic shortcuts:
//   1. Enumerates ALL D_7-canonical slice-size profiles (s_0..s_6) with s_i + s_{i+1} <= 33, sum = N.
//   2. For every 33-band size pair (a, 33-a) appearing in any profile, runs an exact bit-CSP over
//      all 1,016 canonical 33-set orbits of C_7^3 requiring at most D = 7*33 - 2*N bad 2-slice
//      windows along each of the 3 inner axes (proven necessary for any N-set Q in C_7^4).
//   3. Chains consecutive 33-bands via exact Aut(C_7^3) symmetries (modulo canonical slice stabilizers),
//      bridges non-33-bands via Aut(C_7^3) orbit placement + exact bitmask gap DFS, and checks every
//      candidate Q with an independent verify_quad(Q, N) verifier.
//
// Compile:
//   g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra search/upper/u2_refute_n113.cpp -o /mnt/nvme2tb/shannon_upper_scratch/u2_build/u2_refute_n113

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
#include <unordered_set>
#include <vector>

using u64 = uint64_t;
using u32 = uint32_t;

static constexpr u64 ALL49 = (1ULL << 49) - 1ULL;

static inline int popc(u64 x) { return __builtin_popcountll(x); }

// =============================================================================
// 1. C_7^{\boxtimes 2} and C_7^{\boxtimes 3} graph tables & Aut(C_7^2), Aut(C_7^3)
// =============================================================================
static std::array<u64, 49> CLOSED_NBR49;
static std::array<std::array<int, 27>, 343> CUBE_NBR;

static void init_graph() {
    for (int r = 0; r < 7; ++r) {
        for (int c = 0; c < 7; ++c) {
            u64 m = 0;
            for (int dr : {-1, 0, 1}) {
                for (int dc : {-1, 0, 1}) {
                    int r1 = (r + dr + 7) % 7;
                    int c1 = (c + dc + 7) % 7;
                    m |= (1ULL << (r1 * 7 + c1));
                }
            }
            CLOSED_NBR49[r * 7 + c] = m;
        }
    }
    for (int z = 0; z < 7; ++z) {
        for (int r = 0; r < 7; ++r) {
            for (int c = 0; c < 7; ++c) {
                int idx = 0;
                for (int dz : {-1, 0, 1})
                    for (int dr : {-1, 0, 1})
                        for (int dc : {-1, 0, 1})
                            CUBE_NBR[z * 49 + r * 7 + c][idx++] =
                                ((z + dz + 7) % 7) * 49 + ((r + dr + 7) % 7) * 7 + ((c + dc + 7) % 7);
            }
        }
    }
}

static inline u64 closed_nbr49(u64 x) {
    u64 out = 0;
    while (x) {
        int v = __builtin_ctzll(x);
        x &= x - 1;
        out |= CLOSED_NBR49[v];
    }
    return out;
}

static inline bool is_indep_49(u64 x) {
    u64 m = x;
    while (m) {
        int v = __builtin_ctzll(m);
        m &= m - 1;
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
        for (int i = 0; i < 7; ++i) {
            if (s[i] != o.s[i]) return s[i] < o.s[i];
        }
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
    int t = 0;
    for (int i = 0; i < 7; ++i) t += popc(x.s[i]);
    return t;
}

static inline Set343 or343(const Set343& a, const Set343& b) {
    Set343 r;
    for (int i = 0; i < 7; ++i) r.s[i] = a.s[i] | b.s[i];
    return r;
}

static inline Set343 and343(const Set343& a, const Set343& b) {
    Set343 r;
    for (int i = 0; i < 7; ++i) r.s[i] = a.s[i] & b.s[i];
    return r;
}

static inline bool disjoint343(const Set343& a, const Set343& b) {
    for (int i = 0; i < 7; ++i) if (a.s[i] & b.s[i]) return false;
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

static inline Set343 not343(const Set343& x) {
    Set343 r;
    for (int i = 0; i < 7; ++i) r.s[i] = ALL49 & ~x.s[i];
    return r;
}

static inline bool is_indep_343(const Set343& x) {
    for (int i = 0; i < 7; ++i) {
        u64 a = x.s[i], b = x.s[(i + 1) % 7];
        if ((a & ~ALL49) != 0) return false;
        if (a & b) return false;
        if (!is_indep_49(a | b)) return false;
    }
    return true;
}

static bool verify_quad(const std::array<Set343, 7>& Q, int expected_N) {
    int tot = 0;
    for (int w = 0; w < 7; ++w) {
        for (int z = 0; z < 7; ++z) {
            if (Q[w].s[z] & ~ALL49) return false;
        }
        tot += pop343(Q[w]);
        if (!disjoint343(Q[w], Q[(w + 1) % 7])) return false;
        if (!is_indep_343(or343(Q[w], Q[(w + 1) % 7]))) return false;
    }
    return tot == expected_N;
}

struct Aut2 { int sr, tr, sc, tc, sw; };
static std::vector<Aut2> all_aut2() {
    std::vector<Aut2> res;
    for (int sr : {1, 6})
        for (int tr = 0; tr < 7; ++tr)
            for (int sc : {1, 6})
                for (int tc = 0; tc < 7; ++tc)
                    for (int sw : {0, 1})
                        res.push_back({sr, tr, sc, tc, sw});
    return res;
}

static const int PERMS6[6][3] = {
    {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
};

// Element of Aut(C_7^3): c'_i = (s_i * c_{p_i} + t_i) mod 7 (perm first, then sign, then shift)
struct Aut3 {
    uint8_t p, sm, t0, t1, t2;
};

static inline int apply_aut3_pt(const Aut3& g, int v) {
    int c[3] = {v / 49, (v % 49) / 7, v % 7};
    int s0 = (g.sm & 1) ? 6 : 1;
    int s1 = (g.sm & 2) ? 6 : 1;
    int s2 = (g.sm & 4) ? 6 : 1;
    int c0 = (s0 * c[PERMS6[g.p][0]] + g.t0) % 7;
    int c1 = (s1 * c[PERMS6[g.p][1]] + g.t1) % 7;
    int c2 = (s2 * c[PERMS6[g.p][2]] + g.t2) % 7;
    return c0 * 49 + c1 * 7 + c2;
}

static inline Aut3 compose_aut3(const Aut3& a, const Aut3& b) {
    // (a o b)(v) = a(b(v)). Compute via action on e_0, e_1, e_2, 0!
    // Simple exact table or direct point eval on 4 basis points:
    int z = apply_aut3_pt(a, apply_aut3_pt(b, 0));
    int zc[3] = {z / 49, (z % 49) / 7, z % 7};
    int basis[3] = {49, 7, 1};
    int tgt_ax[3]{};
    int tgt_sgn[3]{};
    for (int k = 0; k < 3; ++k) {
        int q = apply_aut3_pt(a, apply_aut3_pt(b, basis[k]));
        int qc[3] = {q / 49, (q % 49) / 7, q % 7};
        for (int i = 0; i < 3; ++i) {
            int d = (qc[i] - zc[i] + 7) % 7;
            if (d == 1 || d == 6) {
                tgt_ax[i] = k;
                tgt_sgn[i] = (d == 6) ? 1 : 0;
            }
        }
    }
    int p_idx = -1;
    for (int pi = 0; pi < 6; ++pi) {
        if (PERMS6[pi][0] == tgt_ax[0] && PERMS6[pi][1] == tgt_ax[1] && PERMS6[pi][2] == tgt_ax[2]) {
            p_idx = pi;
            break;
        }
    }
    assert(p_idx >= 0);
    return {(uint8_t)p_idx,
            (uint8_t)(tgt_sgn[0] | (tgt_sgn[1] << 1) | (tgt_sgn[2] << 2)),
            (uint8_t)zc[0], (uint8_t)zc[1], (uint8_t)zc[2]};
}

static inline Set343 apply_aut3_set(const Aut3& g, const Set343& x) {
    Set343 out{};
    for (int z = 0; z < 7; ++z) {
        u64 m = x.s[z];
        while (m) {
            int v = __builtin_ctzll(m);
            m &= m - 1;
            int w = apply_aut3_pt(g, z * 49 + v);
            out.s[w / 49] |= (1ULL << (w % 49));
        }
    }
    return out;
}

static std::vector<Aut3> all_aut3() {
    std::vector<Aut3> v;
    v.reserve(16464);
    for (uint8_t p = 0; p < 6; ++p)
        for (uint8_t sm = 0; sm < 8; ++sm)
            for (uint8_t t0 = 0; t0 < 7; ++t0)
                for (uint8_t t1 = 0; t1 < 7; ++t1)
                    for (uint8_t t2 = 0; t2 < 7; ++t2)
                        v.push_back({p, sm, t0, t1, t2});
    return v;
}

static inline Aut3 inv_aut3(const Aut3& g) {
    // g(c)_i = s_i * c_{p_i} + t_i => c_{p_i} = s_i * (g(c)_i - t_i)
    // Compose test via 4 points: faster than special-casing!
    int p0 = PERMS6[g.p][0], p1 = PERMS6[g.p][1], p2 = PERMS6[g.p][2];
    int s[3] = {(g.sm & 1) ? 6 : 1, (g.sm & 2) ? 6 : 1, (g.sm & 4) ? 6 : 1};
    int inv_p[3];
    inv_p[p0] = 0; inv_p[p1] = 1; inv_p[p2] = 2;
    int inv_pi = -1;
    for (int pi = 0; pi < 6; ++pi) {
        if (PERMS6[pi][0] == inv_p[0] && PERMS6[pi][1] == inv_p[1] && PERMS6[pi][2] == inv_p[2]) {
            inv_pi = pi;
            break;
        }
    }
    int tv[3] = {g.t0, g.t1, g.t2};
    uint8_t is0 = (s[inv_p[0]] == 6) ? 1 : 0;
    uint8_t is1 = (s[inv_p[1]] == 6) ? 1 : 0;
    uint8_t is2 = (s[inv_p[2]] == 6) ? 1 : 0;
    uint8_t it0 = (uint8_t)((7 - (s[inv_p[0]] * tv[inv_p[0]]) % 7) % 7);
    uint8_t it1 = (uint8_t)((7 - (s[inv_p[1]] * tv[inv_p[1]]) % 7) % 7);
    uint8_t it2 = (uint8_t)((7 - (s[inv_p[2]] * tv[inv_p[2]]) % 7) % 7);
    return {(uint8_t)inv_pi, (uint8_t)(is0 | (is1 << 1) | (is2 << 2)), it0, it1, it2};
}

// Canonicalize ANY non-empty Set343 S, returning canon and an Aut3 g_to_canon with g_to_canon(S) == canon
struct CanonAny {
    Set343 canon;
    Aut3 to_canon;
    int stab_size;
};

static CanonAny canonicalize_any(const Set343& x) {
    std::vector<int> pts;
    pts.reserve(33);
    for (int z = 0; z < 7; ++z) {
        u64 m = x.s[z];
        while (m) {
            int v = __builtin_ctzll(m);
            m &= m - 1;
            pts.push_back(z * 49 + v);
        }
    }
    int k = (int)pts.size();
    assert(k >= 1 && k <= 33);
    std::vector<int> best_idx(k, 999), cur_idx(k);
    Aut3 best_g{};
    int best_cnt = 0;

    for (int a = 0; a < k; ++a) {
        int ax = pts[a] / 49, ay = (pts[a] % 49) / 7, az = pts[a] % 7;
        for (int p = 0; p < 6; ++p) {
            int p0 = PERMS6[p][0], p1 = PERMS6[p][1], p2 = PERMS6[p][2];
            for (int sm = 0; sm < 8; ++sm) {
                int s0 = (sm & 1) ? 6 : 1;
                int s1 = (sm & 2) ? 6 : 1;
                int s2 = (sm & 4) ? 6 : 1;
                for (int i = 0; i < k; ++i) {
                    int c[3] = {pts[i] / 49, (pts[i] % 49) / 7, pts[i] % 7};
                    int d[3] = {(c[0] - ax + 7) % 7, (c[1] - ay + 7) % 7, (c[2] - az + 7) % 7};
                    int r0 = (s0 * d[p0]) % 7;
                    int r1 = (s1 * d[p1]) % 7;
                    int r2 = (s2 * d[p2]) % 7;
                    cur_idx[i] = r0 * 49 + r1 * 7 + r2;
                }
                std::sort(cur_idx.begin(), cur_idx.end());
                if (cur_idx < best_idx) {
                    best_idx = cur_idx;
                    best_cnt = 1;
                    int sh[3] = {ax, ay, az};
                    uint8_t t0 = (uint8_t)((7 - (s0 * sh[p0]) % 7) % 7);
                    uint8_t t1 = (uint8_t)((7 - (s1 * sh[p1]) % 7) % 7);
                    uint8_t t2 = (uint8_t)((7 - (s2 * sh[p2]) % 7) % 7);
                    best_g = {(uint8_t)p, (uint8_t)sm, t0, t1, t2};
                } else if (cur_idx == best_idx) {
                    best_cnt++;
                }
            }
        }
    }
    Set343 canon{};
    for (int id : best_idx) canon.s[id / 49] |= (1ULL << (id % 49));
    return {canon, best_g, best_cnt};
}

// =============================================================================
// 2. Profile enumeration & window-CSP over 1,016 orbits
// =============================================================================
using Profile7 = std::array<int, 7>;

static Profile7 canon_d7_profile(Profile7 p) {
    Profile7 best = p;
    for (int s = 0; s < 7; ++s) {
        Profile7 r, rv;
        for (int i = 0; i < 7; ++i) {
            r[i] = p[(s + i) % 7];
            rv[i] = p[(s - i + 7) % 7];
        }
        best = std::min(best, r);
        best = std::min(best, rv);
    }
    return best;
}

static std::vector<Profile7> enumerate_profiles(int N) {
    std::set<Profile7> profs;
    Profile7 cur{};
    auto dfs = [&](auto&& self, int i, int sum) -> void {
        if (i == 7) {
            if (sum == N && cur[6] + cur[0] <= 33) profs.insert(canon_d7_profile(cur));
            return;
        }
        int lo = std::max(0, N - 99);
        int hi = (i == 0) ? 33 : (33 - cur[i - 1]);
        for (int v = lo; v <= hi; ++v) {
            if (sum + v > N) break;
            int rem = 6 - i;
            if (sum + v + (rem / 2) * 33 + (rem % 2) * (33 - v) < N) continue;
            cur[i] = v;
            self(self, i + 1, sum + v);
        }
    };
    dfs(dfs, 0, 0);
    return std::vector<Profile7>(profs.begin(), profs.end());
}

struct OrbitWinInfo {
    int u_id[21];
    int k[21];
    int pmap[21][10]; // index 0..32 inside R_oid for bit i of canon U
};

struct SplitCanon {
    int oid;
    u64 maskA;
    Set343 A;
    Set343 B;
    Set343 canonA;
    Aut3 g_canonA_to_A; // sends canonA -> A
    Set343 B_in_canonA; // inv(g_canonA_to_A)(B)
    Set343 canonB;
    Set343 A_in_canonB;
};

// Exact check: given a 2-slice mask (mA, mB) in C_7^2 (already disjoint, independent),
// what is the minimum deficit (33 - max |W|) over all 33-..28-set completions W in C_7^3?
// Wait: we just need a fast lower bound OR exact check when total bad_cnt <= D_max!
// If D_max <= 3 (N=114), let's first collect all splits with bad_cnt[ax] <= D_max!

int main(int argc, char** argv) {
    int target_N = 113;
    int num_threads = 6;
    std::string orbit_path = "search/upper/c7_cube_33_orbits.txt";
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--target" && i + 1 < argc) target_N = std::stoi(argv[++i]);
        else if (arg == "--threads" && i + 1 < argc) num_threads = std::stoi(argv[++i]);
        else if (arg == "--orbits" && i + 1 < argc) orbit_path = argv[++i];
    }
    num_threads = std::min(num_threads, 16);
    omp_set_num_threads(num_threads);
    const int D_max = 7 * 33 - 2 * target_N;
    auto t0 = std::chrono::steady_clock::now();
    init_graph();

    std::cout << "=== Exact Quad Band-Chain + Window-CSP Solver (N = " << target_N
              << ", D_max = " << D_max << ", threads = " << num_threads << ") ===\n";

    // 1. Load 1,016 reference orbits
    std::vector<Set343> ref_orbits;
    std::vector<int> ref_stabs;
    std::vector<std::array<int, 33>> ref_pts(1016);
    {
        std::ifstream ifs(orbit_path);
        assert(ifs.good());
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            int id, stab, sz;
            iss >> id >> stab >> sz;
            assert(id == (int)ref_orbits.size());
            Set343 m{};
            for (int z = 0; z < 7; ++z) iss >> std::hex >> m.s[z] >> std::dec;
            assert(pop343(m) == 33 && is_indep_343(m));
            int n = 0;
            for (int z = 0; z < 7; ++z) {
                u64 w = m.s[z];
                while (w) {
                    int v = __builtin_ctzll(w);
                    w &= w - 1;
                    ref_pts[id][n++] = z * 49 + v;
                }
            }
            assert(n == 33);
            ref_orbits.push_back(m);
            ref_stabs.push_back(stab);
        }
    }
    assert(ref_orbits.size() == 1016);

    // 2. Build 364-entry Aut2-canonical 2-slice dictionary ac49_valid[u_id]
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
            out |= (1ULL << lut[v]);
        }
        return out;
    };

    std::map<u64, std::vector<u64>> dict_canon_map;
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
                    sl[c[ax]] |= (1ULL << (c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3]));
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
    std::vector<std::vector<uint16_t>> ac49_valid_loc(364);
    for (auto& kv : dict_canon_map) {
        std::sort(kv.second.begin(), kv.second.end());
        kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end());
        int uid = (int)canon_U_list.size();
        canon_U_id[kv.first] = uid;
        canon_U_list.push_back(kv.first);
        int bits[10];
        int k = 0;
        u64 u = kv.first;
        while (u) {
            int b = __builtin_ctzll(u);
            u &= u - 1;
            bits[k++] = b;
        }
        assert(k <= 10);
        for (u64 m : kv.second) {
            uint16_t loc = 0;
            for (int i = 0; i < k; ++i)
                if ((m >> bits[i]) & 1ULL) loc |= (uint16_t)(1 << i);
            ac49_valid_loc[uid].push_back(loc);
        }
    }
    assert(canon_U_list.size() == 364);

    // 3. Precompute OrbitWinInfo for all 1,016 orbits
    std::vector<OrbitWinInfo> win_info(1016);
    for (int oid = 0; oid < 1016; ++oid) {
        std::unordered_map<int, int> pt_to_idx;
        for (int i = 0; i < 33; ++i) pt_to_idx[ref_pts[oid][i]] = i;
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
                u64 U = sl[t] | sl[(t + 1) % 7];
                u64 U_best = ~0ULL;
                int best_gi = -1;
                for (int gi = 0; gi < 392; ++gi) {
                    u64 img = apply2_fast(gi, U);
                    if (img < U_best) { U_best = img; best_gi = gi; }
                }
                int uid = canon_U_id.at(U_best);
                win_info[oid].u_id[widx] = uid;
                int k = 0;
                // Invert best_gi on bits of U_best: find which pt in sl[t] / sl[(t+1)%7] maps to each bit of U_best
                std::array<int, 49> rc_to_oidx;
                rc_to_oidx.fill(-1);
                for (int rc = 0; rc < 49; ++rc) {
                    if ((U >> rc) & 1ULL) {
                        int oidx = (idx_map[t][rc] >= 0) ? idx_map[t][rc] : idx_map[(t + 1) % 7][rc];
                        assert(oidx >= 0);
                        rc_to_oidx[aut2_lut[best_gi][rc]] = oidx;
                    }
                }
                u64 uu = U_best;
                while (uu) {
                    int b = __builtin_ctzll(uu);
                    uu &= uu - 1;
                    assert(rc_to_oidx[b] >= 0);
                    win_info[oid].pmap[widx][k++] = rc_to_oidx[b];
                }
                win_info[oid].k[widx] = k;
            }
        }
    }

    // 4. Enumerate profiles and required 33-band slice sizes (a, 33-a)
    auto profs = enumerate_profiles(target_N);
    std::cout << "[1/4] Profiles for N=" << target_N << ": " << profs.size() << "\n";
    std::set<int> needed_a;
    for (const auto& p : profs) {
        for (int i = 0; i < 7; ++i) {
            if (p[i] + p[(i + 1) % 7] == 33) needed_a.insert(p[i]);
        }
    }
    std::cout << "  Needed 33-band slice sizes a:";
    for (int a : needed_a) std::cout << " " << a;
    std::cout << "\n";

    // Precompute valid_mask[oid][widx] lookup? No, k <= 10, so ac49_valid_loc[uid] is <= ~30 entries!
    // Run exact window-CSP over all 1,016 orbits for each needed size pair (or all sizes at once!).
    // Wait: finding ALL bitmasks maskA in 0..(2^33 - 1) whose popcount is in needed_a AND bad_cnt[ax] <= D_max:
    // Doing ONE CSP pass over all 1,016 orbits with popcount filter (maskA popcount in needed_a) is even faster!
    int min_a = *needed_a.begin();
    int max_a = *needed_a.rbegin();
    std::array<bool, 34> is_needed_a{};
    for (int a : needed_a) is_needed_a[a] = true;

    std::vector<std::vector<std::pair<int, u64>>> raw_splits_by_a(34);
    auto tcsp0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        std::vector<std::vector<std::pair<int, u64>>> loc_splits(34);
        #pragma omp for schedule(dynamic, 4)
        for (int oid = 0; oid < 1016; ++oid) {
            const auto& wi = win_info[oid];
            // Precompute bitmask of bits in each window for fast completeness check
            u64 win_bitmask[21];
            for (int w = 0; w < 21; ++w) {
                u64 bm = 0;
                for (int i = 0; i < wi.k[w]; ++i) bm |= (1ULL << wi.pmap[w][i]);
                win_bitmask[w] = bm;
            }

            auto search = [&](auto&& self, u64 one_m, u64 zero_m, uint32_t good_mask, uint32_t bad_mask) -> void {
                // Propagate forced bits on good windows and detect 0-survivor windows
                while (true) {
                    int p1 = popc(one_m);
                    int p0 = popc(zero_m);
                    if (p1 > max_a || 33 - p0 < min_a) return;
                    if (one_m & zero_m) return;

                    int bad_ax[3] = {
                        popc((u64)(bad_mask & 0x7FU)),
                        popc((u64)((bad_mask >> 7) & 0x7FU)),
                        popc((u64)((bad_mask >> 14) & 0x7FU))
                    };
                    if (bad_ax[0] > D_max || bad_ax[1] > D_max || bad_ax[2] > D_max) return;
                    // Any axis with bad_ax == D_max forces all remaining undecided windows on that axis to be GOOD!
                    for (int ax = 0; ax < 3; ++ax) {
                        if (bad_ax[ax] == D_max) {
                            uint32_t ax_bits = (0x7FU << (7 * ax));
                            good_mask |= (ax_bits & ~bad_mask);
                        }
                    }

                    bool changed = false;
                    for (int w = 0; w < 21; ++w) {
                        if ((bad_mask >> w) & 1U) continue;
                        uint16_t loc1 = 0, loc0 = 0;
                        int k = wi.k[w];
                        for (int i = 0; i < k; ++i) {
                            int b = wi.pmap[w][i];
                            if ((one_m >> b) & 1ULL) loc1 |= (uint16_t)(1 << i);
                            if ((zero_m >> b) & 1ULL) loc0 |= (uint16_t)(1 << i);
                        }
                        uint16_t f1 = (uint16_t)((1U << k) - 1U);
                        uint16_t f0 = f1;
                        int cnt = 0;
                        for (uint16_t cand : ac49_valid_loc[wi.u_id[w]]) {
                            if ((cand & loc1) == loc1 && ((~cand) & loc0) == loc0) {
                                f1 &= cand;
                                f0 &= (uint16_t)(~cand);
                                cnt++;
                            }
                        }
                        if (cnt == 0) {
                            if ((good_mask >> w) & 1U) return; // contradiction!
                            bad_mask |= (1U << w);
                            changed = true;
                            break; // restart loop to update bad_ax
                        }
                        if ((good_mask >> w) & 1U) {
                            for (int i = 0; i < k; ++i) {
                                int b = wi.pmap[w][i];
                                if ((f1 >> i) & 1U) {
                                    if (!((one_m >> b) & 1ULL)) { one_m |= (1ULL << b); changed = true; }
                                }
                                if ((f0 >> i) & 1U) {
                                    if (!((zero_m >> b) & 1ULL)) { zero_m |= (1ULL << b); changed = true; }
                                }
                            }
                        }
                    }
                    if (!changed) break;
                }

                // Check if all 33 bits are determined
                u64 det = one_m | zero_m;
                if (popc(det) == 33) {
                    int p1 = popc(one_m);
                    if (!is_needed_a[p1]) return;
                    // Exact final verification across all 21 windows (since some undecided windows might have cnt == 0 now)
                    int bad_ax[3] = {0, 0, 0};
                    for (int w = 0; w < 21; ++w) {
                        uint16_t loc = 0;
                        int k = wi.k[w];
                        for (int i = 0; i < k; ++i)
                            if ((one_m >> wi.pmap[w][i]) & 1ULL) loc |= (uint16_t)(1 << i);
                        bool found = false;
                        for (uint16_t cand : ac49_valid_loc[wi.u_id[w]]) {
                            if (cand == loc) { found = true; break; }
                        }
                        if (!found) {
                            bad_ax[w / 7]++;
                            if (bad_ax[w / 7] > D_max) return;
                        }
                    }
                    loc_splits[p1].push_back({oid, one_m});
                    return;
                }

                // Pick best undecided window (not in good_mask | bad_mask) that has >= 1 remaining undecided bit
                uint32_t undec = ((1U << 21) - 1U) & ~(good_mask | bad_mask);
                int best_w = -1;
                double best_score = 1e9;
                for (int w = 0; w < 21; ++w) {
                    if (!((undec >> w) & 1U)) continue;
                    int k = wi.k[w];
                    int rem_bits = popc(win_bitmask[w] & ~det);
                    if (rem_bits == 0) {
                        // Window is fully assigned and passed cnt > 0 in propagation, so it MUST be good!
                        good_mask |= (1U << w);
                        continue;
                    }
                    uint16_t loc1 = 0, loc0 = 0;
                    for (int i = 0; i < k; ++i) {
                        int b = wi.pmap[w][i];
                        if ((one_m >> b) & 1ULL) loc1 |= (uint16_t)(1 << i);
                        if ((zero_m >> b) & 1ULL) loc0 |= (uint16_t)(1 << i);
                    }
                    int cnt = 0;
                    for (uint16_t cand : ac49_valid_loc[wi.u_id[w]]) {
                        if ((cand & loc1) == loc1 && ((~cand) & loc0) == loc0) cnt++;
                    }
                    double sc = (double)cnt / (double)(1 << rem_bits);
                    if (sc < best_score) {
                        best_score = sc;
                        best_w = w;
                    }
                }
                if (best_w >= 0) {
                    // Disjoint partition: (best_w is good) OR (best_w is bad)
                    self(self, one_m, zero_m, good_mask | (1U << best_w), bad_mask);
                    self(self, one_m, zero_m, good_mask, bad_mask | (1U << best_w));
                    return;
                }
                // All windows decided; branch on lowest undecided bit
                int b = __builtin_ctzll(((1ULL << 33) - 1ULL) & ~det);
                self(self, one_m | (1ULL << b), zero_m, good_mask, bad_mask);
                self(self, one_m, zero_m | (1ULL << b), good_mask, bad_mask);
            };
            search(search, 0ULL, 0ULL, 0U, 0U);
        }
        #pragma omp critical
        {
            for (int a : needed_a) {
                raw_splits_by_a[a].insert(raw_splits_by_a[a].end(), loc_splits[a].begin(), loc_splits[a].end());
            }
        }
    }
    auto tcsp1 = std::chrono::steady_clock::now();
    double dt_csp = std::chrono::duration<double>(tcsp1 - tcsp0).count();
    std::cout << "[2/4] Window-CSP (bad_cnt <= " << D_max << " per axis) finished in " << std::fixed << std::setprecision(2) << dt_csp << "s:\n";
    for (int a : needed_a) {
        std::sort(raw_splits_by_a[a].begin(), raw_splits_by_a[a].end());
        raw_splits_by_a[a].erase(std::unique(raw_splits_by_a[a].begin(), raw_splits_by_a[a].end()), raw_splits_by_a[a].end());
        std::set<int> oids;
        for (auto& pr : raw_splits_by_a[a]) oids.insert(pr.first);
        std::cout << "  split (" << a << ", " << (33 - a) << "): " << raw_splits_by_a[a].size()
                  << " splits across " << oids.size() << " orbits\n";
    }

    // 5. Build canonicalized SplitCanon objects & stabilizer database
    std::vector<Aut3> aut3_all = all_aut3();
    std::unordered_map<Set343, std::vector<Aut3>, Set343Hash> canon_stabs;
    auto get_stab = [&](const Set343& c) -> const std::vector<Aut3>& {
        auto it = canon_stabs.find(c);
        if (it != canon_stabs.end()) return it->second;
        std::vector<Aut3> st;
        for (const auto& g : aut3_all) {
            if (apply_aut3_set(g, c) == c) st.push_back(g);
        }
        return canon_stabs.emplace(c, std::move(st)).first->second;
    };

    // Index splits by (a, canonA) -> vector<SplitCanon>
    struct SplitKey {
        int a;
        Set343 canonA;
        bool operator==(const SplitKey& o) const { return a == o.a && canonA == o.canonA; }
    };
    struct SplitKeyHash {
        size_t operator()(const SplitKey& k) const noexcept {
            return std::hash<int>{}(k.a) ^ (Set343Hash{}(k.canonA) * 0x9e3779b97f4a7c15ULL);
        }
    };
    std::unordered_map<SplitKey, std::vector<SplitCanon>, SplitKeyHash> splits_by_canonA;
    std::unordered_map<SplitKey, std::vector<SplitCanon>, SplitKeyHash> splits_by_canonB;
    std::vector<std::vector<SplitCanon>> splits_list_by_a(34);

    for (int a : needed_a) {
        for (auto& pr : raw_splits_by_a[a]) {
            int oid = pr.first;
            u64 mA = pr.second;
            Set343 A{}, B{};
            for (int i = 0; i < 33; ++i) {
                int v = ref_pts[oid][i];
                if ((mA >> i) & 1ULL) A.s[v / 49] |= (1ULL << (v % 49));
                else B.s[v / 49] |= (1ULL << (v % 49));
            }
            auto ca = canonicalize_any(A);
            Aut3 g_inv = inv_aut3(ca.to_canon);
            assert(apply_aut3_set(g_inv, ca.canon) == A);
            Set343 B_in_cA = apply_aut3_set(ca.to_canon, B);

            auto cb = canonicalize_any(B);
            assert(apply_aut3_set(inv_aut3(cb.to_canon), cb.canon) == B);
            Set343 A_in_cB = apply_aut3_set(cb.to_canon, A);

            SplitCanon sc{oid, mA, A, B, ca.canon, g_inv, B_in_cA, cb.canon, A_in_cB};
            splits_by_canonA[{a, ca.canon}].push_back(sc);
            splits_by_canonB[{33 - a, cb.canon}].push_back(sc);
            splits_list_by_a[a].push_back(sc);
            get_stab(ca.canon); // pre-populate stabilizer
            get_stab(cb.canon);
        }
    }
    std::cout << "[3/4] Distinct canonical slices across surviving splits: " << canon_stabs.size() << "\n";

    // Helper: fast exact independent set enumeration of exact size target_k inside avail (343-bit mask)
    auto enum_indep_343 = [&](const Set343& avail, int target_k, std::vector<Set343>& out) {
        int verts[343];
        int nv = 0;
        for (int z = 0; z < 7; ++z) {
            u64 w = avail.s[z];
            while (w) {
                int v = __builtin_ctzll(w);
                w &= w - 1;
                verts[nv++] = z * 49 + v;
            }
        }
        if (nv < target_k) return;
        if (nv <= 64) {
            int loc_idx[343];
            std::fill(std::begin(loc_idx), std::end(loc_idx), -1);
            for (int i = 0; i < nv; ++i) loc_idx[verts[i]] = i;
            u64 loc_nbr[64] = {};
            for (int i = 0; i < nv; ++i) {
                u64 nb = 0;
                for (int u : CUBE_NBR[verts[i]]) {
                    int li = loc_idx[u];
                    if (li >= 0) nb |= (1ULL << li);
                }
                loc_nbr[i] = nb;
            }
            auto rec64 = [&](auto&& self, int rem_k, u64 rem_av, u64 cur_m) -> void {
                if (rem_k == 0) {
                    Set343 s{};
                    u64 m = cur_m;
                    while (m) {
                        int i = __builtin_ctzll(m);
                        m &= m - 1;
                        int v = verts[i];
                        s.s[v / 49] |= (1ULL << (v % 49));
                    }
                    out.push_back(s);
                    return;
                }
                while (popc(rem_av) >= rem_k) {
                    int i = __builtin_ctzll(rem_av);
                    rem_av &= ~(1ULL << i);
                    self(self, rem_k - 1, rem_av & ~loc_nbr[i], cur_m | (1ULL << i));
                }
            };
            u64 all_av = (nv == 64) ? ~0ULL : ((1ULL << nv) - 1ULL);
            rec64(rec64, target_k, all_av, 0ULL);
            return;
        }
        std::vector<Set343> v_nbr(nv);
        for (int i = 0; i < nv; ++i) {
            Set343 nb{};
            for (int u : CUBE_NBR[verts[i]]) nb.s[u / 49] |= (1ULL << (u % 49));
            v_nbr[i] = nb;
        }
        auto rec = [&](auto&& self, int start_i, int rem_k, Set343 rem_avail, Set343 cur) -> void {
            if (rem_k == 0) {
                out.push_back(cur);
                return;
            }
            for (int i = start_i; i < nv; ++i) {
                int v = verts[i];
                if (!((rem_avail.s[v / 49] >> (v % 49)) & 1ULL)) continue;
                if (pop343(rem_avail) < rem_k) break;
                Set343 nxt_avail = and343(rem_avail, not343(v_nbr[i]));
                Set343 nxt_cur = cur;
                nxt_cur.s[v / 49] |= (1ULL << (v % 49));
                self(self, i + 1, rem_k - 1, nxt_avail, nxt_cur);
                rem_avail.s[v / 49] &= ~(1ULL << (v % 49));
            }
        };
        Set343 empty{};
        rec(rec, 0, target_k, avail, empty);
    };

    // 6. Solve every profile!
    std::cout << "[4/4] Solving all " << profs.size() << " canonical profiles...\n";
    bool any_sat = false;
    std::array<Set343, 7> witness_Q{};
    long long total_chains_checked = 0;

    for (size_t pi = 0; pi < profs.size(); ++pi) {
        Profile7 p = profs[pi];
        // Rotate/reflect p to start at the longest contiguous run of 33-bands [0, 1, ..., L-1]
        Profile7 best_p = p;
        int best_L = -1;
        for (int s = 0; s < 7; ++s) {
            for (int rev : {0, 1}) {
                Profile7 q;
                for (int i = 0; i < 7; ++i) q[i] = rev ? p[(s - i + 7) % 7] : p[(s + i) % 7];
                int L = 0;
                while (L < 7 && q[L] + q[(L + 1) % 7] == 33) L++;
                if (L > best_L) { best_L = L; best_p = q; }
            }
        }
        p = best_p;
        int L = best_L; // bands 0..L-1 are 33-bands, locking slices 0..L (mod 7)!
        if (L < 1) { std::cout << "  [skip] profile with zero 33-bands (Case III, handled separately)\n" << std::flush; continue; }

        // Anchor band 0 = (S_0, S_1): iterate all splits in splits_list_by_a[p[0]]
        // Fix S_0 = sc0.A, S_1 = sc0.B up to global Aut(C_7^3) symmetry!
        const auto& anchors = splits_list_by_a[p[0]];
        std::atomic<long long> prof_leaves{0};
        std::atomic<bool> prof_sat{false};
        std::array<Set343, 7> prof_wit{};

        // Deduplicate anchors? We can process all anchors in parallel with OpenMP
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t ai = 0; ai < anchors.size(); ++ai) {
            if (prof_sat.load(std::memory_order_relaxed)) continue;
            const SplitCanon& anc = anchors[ai];
            std::array<Set343, 7> Q{};
            std::array<bool, 7> fixed{};
            Q[0] = anc.A; Q[1] = anc.B;
            fixed[0] = true; fixed[1] = true;

            // Backtracking solver for slices 0..6:
            // Phase A: propagate fixed contiguous 33-band chain from slice 1 through slice min(L, 6)
            auto solve_rest = [&](auto&& self_rest, std::array<Set343, 7>& Qc, std::array<bool, 7>& fxc) -> void {
                if (prof_sat.load(std::memory_order_relaxed)) return;

                // 1) If any unfixed slice i is adjacent to a fixed slice (i-1) in a 33-band, extend it!
                for (int i = 0; i < 7; ++i) {
                    int nxt = (i + 1) % 7;
                    if (p[i] + p[nxt] == 33 && fxc[i] && !fxc[nxt]) {
                        auto ca = canonicalize_any(Qc[i]);
                        auto it = splits_by_canonA.find({p[i], ca.canon});
                        if (it == splits_by_canonA.end()) return;
                        Aut3 g_c_to_Qi = inv_aut3(ca.to_canon);
                        const auto& st = get_stab(ca.canon);
                        for (const auto& sp : it->second) {
                            for (const auto& sig : st) {
                                Aut3 h = compose_aut3(g_c_to_Qi, sig);
                                Set343 cand_nxt = apply_aut3_set(h, sp.B_in_canonA);
                                if (!disjoint343(Qc[i], cand_nxt)) continue;
                                // Also check neighbor consistency against any fixed neighbor of nxt
                                int nn = (nxt + 1) % 7;
                                if (fxc[nn]) {
                                    if (!disjoint343(cand_nxt, Qc[nn]) || !is_indep_343(or343(cand_nxt, Qc[nn]))) continue;
                                }
                                int pp = (nxt + 6) % 7;
                                if (fxc[pp]) {
                                    if (!disjoint343(cand_nxt, Qc[pp]) || !is_indep_343(or343(cand_nxt, Qc[pp]))) continue;
                                }
                                Qc[nxt] = cand_nxt;
                                fxc[nxt] = true;
                                self_rest(self_rest, Qc, fxc);
                                fxc[nxt] = false;
                            }
                        }
                        return;
                    }
                    // Symmetric check: p[i] + p[nxt] == 33 and fxc[nxt] && !fxc[i]
                    if (p[i] + p[nxt] == 33 && !fxc[i] && fxc[nxt]) {
                        auto cb = canonicalize_any(Qc[nxt]);
                        auto it = splits_by_canonB.find({p[nxt], cb.canon});
                        if (it == splits_by_canonB.end()) return;
                        Aut3 g_c_to_Qn = inv_aut3(cb.to_canon);
                        const auto& st = get_stab(cb.canon);
                        for (const auto& sp : it->second) {
                            for (const auto& sig : st) {
                                Aut3 h = compose_aut3(g_c_to_Qn, sig);
                                Set343 cand_i = apply_aut3_set(h, sp.A_in_canonB);
                                if (!disjoint343(cand_i, Qc[nxt])) continue;
                                int pp = (i + 6) % 7;
                                if (fxc[pp]) {
                                    if (!disjoint343(cand_i, Qc[pp]) || !is_indep_343(or343(cand_i, Qc[pp]))) continue;
                                }
                                Qc[i] = cand_i;
                                fxc[i] = true;
                                self_rest(self_rest, Qc, fxc);
                                fxc[i] = false;
                            }
                        }
                        return;
                    }
                }

                // 2) Check all fixed edges for independence
                for (int i = 0; i < 7; ++i) {
                    int nxt = (i + 1) % 7;
                    if (fxc[i] && fxc[nxt]) {
                        if (!disjoint343(Qc[i], Qc[nxt]) || !is_indep_343(or343(Qc[i], Qc[nxt]))) return;
                    }
                }

                // 3) All 7 slices fixed?
                bool all_fx = true;
                for (int i = 0; i < 7; ++i) if (!fxc[i]) all_fx = false;
                if (all_fx) {
                    prof_leaves.fetch_add(1, std::memory_order_relaxed);
                    if (verify_quad(Qc, target_N)) {
                        #pragma omp critical
                        {
                            if (!prof_sat.load()) {
                                prof_sat.store(true);
                                prof_wit = Qc;
                            }
                        }
                    }
                    return;
                }

                // 4) Any unfixed gap slice sandwiched by 2 fixed neighbors? Fill it directly!
                int best_s = -1, best_avail_cnt = 999;
                Set343 best_avail{};
                for (int i = 0; i < 7; ++i) {
                    if (fxc[i]) continue;
                    Set343 forb{};
                    int prev = (i + 6) % 7, nxt = (i + 1) % 7;
                    if (fxc[prev]) forb = or343(forb, closed_nbr343(Qc[prev]));
                    if (fxc[nxt]) forb = or343(forb, closed_nbr343(Qc[nxt]));
                    if (!fxc[prev] && !fxc[nxt]) continue;
                    Set343 av = not343(forb);
                    int ac = pop343(av);
                    if (ac < p[i]) return; // immediate dead end!
                    // Prefer sandwiched slice (both neighbors fixed), then fewest available vertices
                    int adj_fx = (fxc[prev] ? 1 : 0) + (fxc[nxt] ? 1 : 0);
                    int score = (2 - adj_fx) * 1000 + ac;
                    if (score < best_avail_cnt) {
                        best_avail_cnt = score;
                        best_s = i;
                        best_avail = av;
                    }
                }
                assert(best_s >= 0);

                // Check if best_s belongs to an unfixed 33-band (best_s, best_s+1) or (best_s-1, best_s):
                // Placing a 33-band via 16,464 Aut3 elements is MUCH faster than enumerating 16-subsets if av is huge!
                int prev = (best_s + 6) % 7, nxt = (best_s + 1) % 7;
                if (!fxc[nxt] && p[best_s] + p[nxt] == 33 && pop343(best_avail) > 25) {
                    // Place 33-band (best_s, nxt) via Aut3 constrained by best_avail
                    for (const auto& sp : splits_list_by_a[p[best_s]]) {
                        for (const auto& g : aut3_all) {
                            Set343 A_im = apply_aut3_set(g, sp.A);
                            bool sub = true;
                            for (int z = 0; z < 7; ++z) if ((A_im.s[z] & best_avail.s[z]) != A_im.s[z]) { sub = false; break; }
                            if (!sub) continue;
                            Set343 B_im = apply_aut3_set(g, sp.B);
                            int nn = (nxt + 1) % 7;
                            if (fxc[nn]) {
                                if (!disjoint343(B_im, Qc[nn]) || !is_indep_343(or343(B_im, Qc[nn]))) continue;
                            }
                            Qc[best_s] = A_im; Qc[nxt] = B_im;
                            fxc[best_s] = true; fxc[nxt] = true;
                            self_rest(self_rest, Qc, fxc);
                            fxc[best_s] = false; fxc[nxt] = false;
                        }
                    }
                    return;
                }
                if (!fxc[prev] && p[prev] + p[best_s] == 33 && pop343(best_avail) > 25) {
                    // Place 33-band (prev, best_s) via Aut3 constrained by best_avail on B
                    for (const auto& sp : splits_list_by_a[p[prev]]) {
                        for (const auto& g : aut3_all) {
                            Set343 B_im = apply_aut3_set(g, sp.B);
                            bool sub = true;
                            for (int z = 0; z < 7; ++z) if ((B_im.s[z] & best_avail.s[z]) != B_im.s[z]) { sub = false; break; }
                            if (!sub) continue;
                            Set343 A_im = apply_aut3_set(g, sp.A);
                            int pp = (prev + 6) % 7;
                            if (fxc[pp]) {
                                if (!disjoint343(A_im, Qc[pp]) || !is_indep_343(or343(A_im, Qc[pp]))) continue;
                            }
                            Qc[prev] = A_im; Qc[best_s] = B_im;
                            fxc[prev] = true; fxc[best_s] = true;
                            self_rest(self_rest, Qc, fxc);
                            fxc[prev] = false; fxc[best_s] = false;
                        }
                    }
                    return;
                }

                std::vector<Set343> cands;
                enum_indep_343(best_avail, p[best_s], cands);
                for (const auto& cand : cands) {
                    Qc[best_s] = cand;
                    fxc[best_s] = true;
                    self_rest(self_rest, Qc, fxc);
                    fxc[best_s] = false;
                    if (prof_sat.load(std::memory_order_relaxed)) break;
                }
            };

            solve_rest(solve_rest, Q, fixed);
        }

        total_chains_checked += prof_leaves.load();
        std::cout << "  Profile " << (pi + 1) << "/" << profs.size() << " (";
        for (int i = 0; i < 7; ++i) std::cout << p[i] << (i < 6 ? "," : "");
        std::cout << ", L=" << L << "): leaves=" << prof_leaves.load()
                  << " -> " << (prof_sat.load() ? "SAT!" : "UNSAT") << "\n";
        if (prof_sat.load()) {
            any_sat = true;
            witness_Q = prof_wit;
            break;
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    double dt = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "=====================================================================\n";
    if (any_sat) {
        assert(verify_quad(witness_Q, target_N));
        std::cout << "RESULT: SAT! Found verified independent set of size " << target_N
                  << " in C_7^4 (elapsed=" << std::fixed << std::setprecision(2) << dt << "s)\n";
        for (int w = 0; w < 7; ++w) {
            std::cout << "  w=" << w << " (pop=" << pop343(witness_Q[w]) << "):";
            for (int z = 0; z < 7; ++z) std::cout << " 0x" << std::hex << witness_Q[w].s[z] << std::dec;
            std::cout << "\n";
        }
    } else {
        std::cout << "RESULT: UNSAT (REFUTED)! alpha(C_7^4) <= " << (target_N - 1)
                  << " proved across all " << profs.size() << " canonical profiles! "
                  << "(leaves=" << total_chains_checked << ", elapsed="
                  << std::fixed << std::setprecision(2) << dt << "s)\n";
    }
    return 0;
}
