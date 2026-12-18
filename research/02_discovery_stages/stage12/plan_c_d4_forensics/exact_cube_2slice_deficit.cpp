// Fast exact MAX_CUBE_2SLICE_EXACT[364][1024] in C_7^3 via 5-slice branch-and-bound!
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

static inline int max_indep_49_subset(u64 avail) {
    int n = popc(avail);
    if (n <= 1) return n;
    int verts[49], nv = 0; u64 m = avail;
    while (m) { int v = ctz(m); m &= m - 1; verts[nv++] = v; }
    int li[49]; std::fill(std::begin(li), std::end(li), -1);
    for (int i = 0; i < nv; ++i) li[verts[i]] = i;
    u64 lnb[49] = {};
    for (int i = 0; i < nv; ++i) {
        u64 nb = CLOSED_NBR49[verts[i]] & avail;
        while (nb) { int u = ctz(nb); nb &= nb - 1; lnb[i] |= (1ULL << li[u]); }
    }
    int best = 0;
    auto rec = [&](auto&& self, u64 rem, int cur) -> void {
        if (cur + popc(rem) <= best) return;
        if (!rem) { best = cur; return; }
        int i = ctz(rem);
        self(self, rem & ~lnb[i], cur + 1);
        self(self, rem & ~(1ULL << i), cur);
    };
    rec(rec, (nv == 64) ? ~0ULL : ((1ULL << nv) - 1ULL), 0);
    return best;
}

// Fast exact solver for max |S2|+|S3|+|S4|+|S5|+|S6| given av2, av6 (av3=ALL49, av4=ALL49, av5=ALL49 initially).
// Uses slice-by-slice branching with exact pair-band caps (s_i + s_{i+1} <= 10) + exact 1-slice alpha pruning!
static int solve_5slice_max(u64 av2, u64 av6, int target_cap) {
    // Wait: we can branch on vertices of slice 2, then slice 6, then slice 3, then slice 5, then exact max_indep(av4)!
    // Even faster: at every node we branch on a vertex of the slice with fewest avail vertices among {2, 6, 3, 5}!
    // Wait: if we branch slice-by-slice (pick full S2, S6, S3, S5, or vertex-by-vertex?), vertex-by-vertex with tight UB!
    int best = 0;
    int m2 = max_indep_49_subset(av2);
    int m6 = max_indep_49_subset(av6);
    int global_ub = std::min(target_cap, std::min(m2 + 20, 20 + m6));

    // Branch vertex-by-vertex across slices 0..4 (representing 2,3,4,5,6)
    // Order of slices to assign: 0 (S2), 4 (S6), 1 (S3), 3 (S5), then 2 (S4) via max_indep_49_subset!
    u64 av[5] = {av2, ALL49, ALL49, ALL49, av6};
    int cnt[5] = {0, 0, 0, 0, 0};

    // Actually, for slice 2 (idx 0) and slice 6 (idx 4), we iterate ALL independent sets S2 of av2 and S6 of av6?
    // No! Branching vertex-by-vertex on slice 0, then slice 4, then slice 1, then slice 3,
    // computing UB at each node using:
    //   ub_i = min(10, cnt[i] + popc(av[i]))
    //   total <= min(ub0 + min(10, ub1+ub2) + min(10, ub3+ub4), min(10, ub0+ub1) + min(10, ub2+ub3) + ub4,
    //                ub0 + ub1 + min(10, ub2+ub3) + ub4? wait: ub0 + min(10, ub1+ub2) + min(10, ub3+ub4) AND
    //                min(10, ub0+ub1) + ub2 + min(10, ub3+ub4) AND min(10, ub0+ub1) + min(10, ub2+ub3) + ub4)!
    // Wait: those 3 linear bounds are ALL EXACT!
    //   (1) s0 + (s1+s2) + (s3+s4) <= ub0 + min(10, ub1+ub2) + min(10, ub3+ub4)
    //   (2) (s0+s1) + s2 + (s3+s4) <= min(10, ub0+ub1) + ub2 + min(10, ub3+ub4)
    //   (3) (s0+s1) + (s2+s3) + s4 <= min(10, ub0+ub1) + min(10, ub2+ub3) + ub4
    // Taking the MIN of those 3 + checking adjacent pairs <= 10 prunes HUGE swaths immediately!
    auto dfs = [&](auto&& self, int phase, std::array<u64, 5> a, std::array<int, 5> c) -> void {
        if (best >= global_ub) return;
        // Advance phase if current slice has no available vertices!
        static const int order[4] = {0, 4, 1, 3}; // S2, S6, S3, S5
        while (phase < 4 && !a[order[phase]]) phase++;
        if (phase == 4) {
            int max_s4 = std::min({10 - c[1], 10 - c[3], popc(a[2])});
            int cur_sum = c[0] + c[1] + c[3] + c[4];
            if (cur_sum + max_s4 <= best) return;
            int s4 = std::min(std::min(10 - c[1], 10 - c[3]), max_indep_49_subset(a[2]));
            if (cur_sum + s4 > best) best = cur_sum + s4;
            return;
        }
        int s = order[phase];
        // Compute tight UB
        int u[5];
        for (int i = 0; i < 5; ++i) {
            int cap = 10;
            if (i > 0) cap = std::min(cap, 10 - c[i - 1]);
            if (i < 4) cap = std::min(cap, 10 - c[i + 1]);
            u[i] = std::min(cap, c[i] + popc(a[i]));
            if (u[i] < c[i]) return;
        }
        int b1 = u[0] + std::min(10, u[1] + u[2]) + std::min(10, u[3] + u[4]);
        int b2 = std::min(10, u[0] + u[1]) + u[2] + std::min(10, u[3] + u[4]);
        int b3 = std::min(10, u[0] + u[1]) + std::min(10, u[2] + u[3]) + u[4];
        if (std::min({b1, b2, b3}) <= best) return;

        int v = ctz(a[s]);
        // Branch 1: Include v in slice s
        {
            bool ok = true;
            if (s > 0 && c[s] + 1 + c[s - 1] > 10) ok = false;
            if (s < 4 && c[s] + 1 + c[s + 1] > 10) ok = false;
            if (ok) {
                auto a1 = a;
                auto c1 = c;
                u64 nb = CLOSED_NBR49[v];
                a1[s] &= ~nb;
                if (s > 0) a1[s - 1] &= ~nb;
                if (s < 4) a1[s + 1] &= ~nb;
                c1[s]++;
                self(self, phase, a1, c1);
            }
        }
        // Branch 2: Exclude v
        if (best < global_ub) {
            a[s] &= ~(1ULL << v);
            self(self, phase, a, c);
        }
    };
    dfs(dfs, 0, {av2, ALL49, ALL49, ALL49, av6}, {0, 0, 0, 0, 0});
    return best;
}

int main() {
    omp_set_num_threads(10);
    auto t0 = std::chrono::steady_clock::now();
    init_graph();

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
        std::string line; int oid = 0;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line); int id, stab, sz; iss >> id >> stab >> sz;
            int n = 0;
            for (int z = 0; z < 7; ++z) {
                u64 w = 0; iss >> std::hex >> w >> std::dec;
                while (w) { int v = ctz(w); w &= w - 1; ref_pts[oid][n++] = z * 49 + v; }
            }
            oid++;
        }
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

    std::vector<u64> canon_U_list;
    std::vector<std::vector<uint16_t>> ac49_valid_loc(364);
    std::vector<int> canon_U_k(364);
    std::vector<std::array<int, 10>> canon_U_bits(364);
    for (auto& kv : dict_canon_map) {
        std::sort(kv.second.begin(), kv.second.end()); kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end());
        int uid = (int)canon_U_list.size(); canon_U_list.push_back(kv.first);
        int k = 0; u64 u = kv.first;
        while (u) { canon_U_bits[uid][k++] = ctz(u); u &= u - 1; }
        canon_U_k[uid] = k;
        for (u64 m : kv.second) {
            uint16_t loc = 0;
            for (int i = 0; i < k; ++i) if ((m >> canon_U_bits[uid][i]) & 1ULL) loc |= (1 << i);
            ac49_valid_loc[uid].push_back(loc);
        }
    }

    static uint8_t EXACT_MAX[364][1024];
    std::memset(EXACT_MAX, 0, sizeof(EXACT_MAX));
    std::atomic<int> done_u{0};

    #pragma omp parallel for schedule(dynamic, 1)
    for (int uid = 0; uid < 364; ++uid) {
        int k = canon_U_k[uid];
        u64 U = canon_U_list[uid];
        std::array<bool, 1024> is33{};
        for (uint16_t loc : ac49_valid_loc[uid]) is33[loc] = true;

        std::vector<int> stab_u;
        for (int gi = 0; gi < 392; ++gi) if (apply2_fast(gi, U) == U) stab_u.push_back(gi);

        std::vector<int> canon_loc_for(1 << k, -1);
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (is33[loc]) { EXACT_MAX[uid][loc] = 33; continue; }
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
            canon_loc_for[loc] = best_loc;
            if (best_loc < loc) continue;

            int pA = popc(A), pB = k - pA;
            int naive_ub = std::min({32, 30 + pA, 30 + pB, 30 + k / 2});
            u64 av2 = ALL49 & ~closed_nbr49(B);
            u64 av6 = ALL49 & ~closed_nbr49(A);
            int rem_max = solve_5slice_max(av2, av6, naive_ub - k);
            int tot = k + rem_max;
            assert(tot <= 32);
            EXACT_MAX[uid][loc] = (uint8_t)tot;
        }
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (!is33[loc] && canon_loc_for[loc] < loc) {
                EXACT_MAX[uid][loc] = EXACT_MAX[uid][canon_loc_for[loc]];
            }
        }
        int d = ++done_u;
        if (d % 50 == 0 || d == 364) {
            std::cout << "  computed " << d << "/364 canon U's...\n" << std::flush;
        }
    }

    auto dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::map<int, int> exact_hist, gap_hist;
    for (int uid = 0; uid < 364; ++uid) {
        int k = canon_U_k[uid];
        std::array<bool, 1024> is33{};
        for (uint16_t loc : ac49_valid_loc[uid]) is33[loc] = true;
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (is33[loc]) continue;
            int pA = popc((u64)loc), pB = k - pA;
            int naive_ub = std::min({32, 30 + pA, 30 + pB, 30 + k / 2});
            int ex = EXACT_MAX[uid][loc];
            exact_hist[ex]++;
            gap_hist[naive_ub - ex]++;
        }
    }
    std::cout << "Done in " << std::fixed << std::setprecision(2) << dt << "s!\n";
    std::cout << "Exact max_cube histogram across all non-33 (uid, loc) pairs:\n";
    for (auto& kv : exact_hist) std::cout << "  max_cube=" << kv.first << " (deficit=" << (33 - kv.first) << "): " << kv.second << "\n";
    std::cout << "Improvement (naive_ub - exact_max) histogram:\n";
    for (auto& kv : gap_hist) std::cout << "  sharper_by=" << kv.first << ": " << kv.second << "\n";

    std::ofstream ofs("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/exact_max_cube_2slice.bin", std::ios::binary);
    ofs.write((char*)EXACT_MAX, sizeof(EXACT_MAX));
    return 0;
}
