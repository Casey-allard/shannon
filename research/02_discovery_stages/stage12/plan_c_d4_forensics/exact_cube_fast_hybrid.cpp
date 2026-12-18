// Fast exact solver for MAX_CUBE_2SLICE_EXACT[364][1024] via:
//   1. Fast greedy + 1-opt/2-opt randomized primal search (proves exact_max == naive_ub immediately!)
//   2. Tight branch-and-bound with exact 1-slice alpha(a[i]) + 2x2x2/band bounds (capped at MAX_NODES)
//   3. Dumps any unresolved tasks to exact_cube_hard_tasks.tsv for CP-SAT exact completion.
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
#include <sstream>
#include <string>
#include <vector>

using u64 = uint64_t;
static constexpr u64 ALL49 = (1ULL << 49) - 1ULL;
static inline int popc(u64 x) { return __builtin_popcountll(x); }
static inline int ctz(u64 x) { return __builtin_ctzll(x); }

static std::array<u64, 49> CLOSED_NBR49;
static std::vector<u64> SQ49; // 49 2x2 cliques on C_7^2
static void init_graph() {
    for (int r = 0; r < 7; ++r) {
        for (int c = 0; c < 7; ++c) {
            u64 m = 0;
            for (int dr : {-1, 0, 1})
                for (int dc : {-1, 0, 1})
                    m |= (1ULL << (((r + dr + 7) % 7) * 7 + ((c + dc + 7) % 7)));
            CLOSED_NBR49[r * 7 + c] = m;
        }
    }
    SQ49.resize(49);
    for (int r = 0; r < 7; ++r)
        for (int c = 0; c < 7; ++c) {
            u64 m = 0;
            for (int dr : {0, 1})
                for (int dc : {0, 1})
                    m |= (1ULL << (((r + dr) % 7) * 7 + ((c + dc) % 7)));
            SQ49[r * 7 + c] = m;
        }
}

static inline u64 closed_nbr49(u64 x) {
    u64 out = 0;
    while (x) { int v = ctz(x); x &= x - 1; out |= CLOSED_NBR49[v]; }
    return out;
}

static inline bool is_indep_49(u64 s) {
    u64 t = s;
    while (t) {
        int v = ctz(t); t &= t - 1;
        if ((CLOSED_NBR49[v] & ~(1ULL << v)) & s) return false;
    }
    return true;
}

static bool is_indep_7slices(const std::array<u64, 7>& sl) {
    for (int z = 0; z < 7; ++z) {
        if (!is_indep_49(sl[z])) return false;
        if (closed_nbr49(sl[z]) & sl[(z + 1) % 7]) return false;
    }
    return true;
}

// Fast exact alpha(G[avail]) for subset of C_7^2 (`<= 49` vertices, very fast for `<= 28` vertices).
static int max_indep_49_subset(u64 avail, int cap = 10) {
    int n = popc(avail);
    if (n <= 1) return std::min(n, cap);
    if (cap <= 0) return 0;
    int verts[49], nv = 0;
    u64 m = avail;
    while (m) { int v = ctz(m); m &= m - 1; verts[nv++] = v; }
    int li[49];
    for (int i = 0; i < nv; ++i) li[verts[i]] = i;
    u64 lnb[49] = {};
    for (int i = 0; i < nv; ++i) {
        u64 nb = CLOSED_NBR49[verts[i]] & avail;
        while (nb) { int u = ctz(nb); nb &= nb - 1; lnb[i] |= (1ULL << li[u]); }
    }
    int best = 0;
    auto rec = [&](auto&& self, u64 rem, int cur) -> void {
        if (best >= cap) return;
        int rcnt = popc(rem);
        if (cur + rcnt <= best) return;
        if (!rem) { best = cur; return; }
        // Pick vertex in rem with max degree inside rem (or min) - fast min-rem-deg greedy pivot?
        // Actually ctz(rem) is already sorted by row/col so neighbors cluster tightly!
        int i = ctz(rem);
        self(self, rem & ~lnb[i], cur + 1);
        self(self, rem & ~(1ULL << i), cur);
    };
    rec(rec, (nv == 64) ? ~0ULL : ((1ULL << nv) - 1ULL), 0);
    return best;
}

// Ultra-fast clique-cover upper bound for G[avail] using disjoint 2x2 squares + isolated vertices (< 100ns)
static inline int fast_alpha_ub49(u64 avail, int cap) {
    int p = popc(avail);
    if (p <= cap) {
        if (p <= 16) return std::min(cap, max_indep_49_subset(avail, cap));
    }
    // Check 2x2 disjoint cliques covering avail: each square with >=1 vertex reduces total by (popc - 1)
    u64 rem = avail;
    int cliques = 0;
    // Stride-2 checkerboard of 2x2 squares at (0,0), (0,2), (0,4), (2,0), ... covers 36/49 cleanly in 9 checks!
    static const int SQ_POS[9] = {0, 2, 4, 14, 16, 18, 28, 30, 32};
    for (int s : SQ_POS) {
        u64 hit = rem & SQ49[s];
        if (hit) {
            cliques++;
            rem &= ~SQ49[s];
        }
    }
    int ub = cliques + popc(rem);
    if (ub <= cap && popc(avail) <= 24) return std::min(cap, max_indep_49_subset(avail, cap));
    return std::min(cap, ub);
}

// Fast randomized greedy + swap primal finder for 5 middle slices (S2..S6)
static int primal_5slice(u64 A, u64 B, u64 av2, u64 av6, int target_rem, uint64_t seed) {
    int pA = popc(A), pB = popc(B);
    std::array<u64, 5> av_init = {av2, ALL49, ALL49, ALL49, av6};
    auto rng = [&]() -> uint64_t {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        return seed;
    };
    int best = 0;
    std::array<u64, 5> best_sl{};
    // Precompute list of vertices? Just greedy + local perturbation in 16 restarts
    for (int rep = 0; rep < 24; ++rep) {
        std::array<u64, 5> sl{};
        // Greedy fill random slice order or random vertex order
        // Maintain array of candidates (z, v)
        int cand_zv[245], nc = 0;
        for (int z = 0; z < 5; ++z) {
            u64 m = av_init[z];
            while (m) { int v = ctz(m); m &= m - 1; cand_zv[nc++] = z * 49 + v; }
        }
        // Shuffle
        for (int i = nc - 1; i > 0; --i) {
            int j = (int)(rng() % (uint64_t)(i + 1));
            std::swap(cand_zv[i], cand_zv[j]);
        }
        std::array<u64, 5> blocked{};
        blocked[0] = ~av2;
        blocked[4] = ~av6;
        std::array<int, 5> sz = {0, 0, 0, 0, 0};
        int tot = 0;
        for (int i = 0; i < nc; ++i) {
            int zv = cand_zv[i];
            int z = zv / 49, v = zv % 49;
            if ((blocked[z] >> v) & 1ULL) continue;
            if (z == 0 && sz[0] + 1 + pB > 10) continue;
            if (z == 4 && sz[4] + 1 + pA > 10) continue;
            if (z > 0 && sz[z] + 1 + sz[z - 1] > 10) continue;
            if (z < 4 && sz[z] + 1 + sz[z + 1] > 10) continue;
            sl[z] |= (1ULL << v);
            sz[z]++;
            tot++;
            u64 nb = CLOSED_NBR49[v];
            blocked[z] |= nb;
            if (z > 0) blocked[z - 1] |= nb;
            if (z < 4) blocked[z + 1] |= nb;
        }
        // Quick (1, 2)-swap local improvement: try dropping 1 chosen vertex and filling greedily!
        for (int step = 0; step < 30 && tot < target_rem; ++step) {
            // Pick random chosen vertex in sl
            int ch[35], nch = 0;
            for (int z = 0; z < 5; ++z) {
                u64 m = sl[z];
                while (m) { int v = ctz(m); m &= m - 1; ch[nch++] = z * 49 + v; }
            }
            if (nch == 0) break;
            int drop = ch[rng() % (uint64_t)nch];
            int dz = drop / 49, dv = drop % 49;
            auto sl2 = sl;
            sl2[dz] &= ~(1ULL << dv);
            auto sz2 = sz;
            sz2[dz]--;
            // Recompute blocked for sl2
            std::array<u64, 5> blk2 = {~av2, 0, 0, 0, ~av6};
            for (int z = 0; z < 5; ++z) {
                u64 nb = closed_nbr49(sl2[z]);
                blk2[z] |= nb;
                if (z > 0) blk2[z - 1] |= nb;
                if (z < 4) blk2[z + 1] |= nb;
            }
            // Collect free candidates in random order
            int fc[245], nfc = 0;
            for (int z = 0; z < 5; ++z) {
                u64 avail = ~blk2[z] & ALL49;
                while (avail) { int v = ctz(avail); avail &= avail - 1; fc[nfc++] = z * 49 + v; }
            }
            for (int i = nfc - 1; i > 0; --i) {
                int j = (int)(rng() % (uint64_t)(i + 1));
                std::swap(fc[i], fc[j]);
            }
            int tot2 = tot - 1;
            for (int i = 0; i < nfc; ++i) {
                int zv = fc[i];
                int z = zv / 49, v = zv % 49;
                if ((blk2[z] >> v) & 1ULL) continue;
                if (z == 0 && sz2[0] + 1 + pB > 10) continue;
                if (z == 4 && sz2[4] + 1 + pA > 10) continue;
                if (z > 0 && sz2[z] + 1 + sz2[z - 1] > 10) continue;
                if (z < 4 && sz2[z] + 1 + sz2[z + 1] > 10) continue;
                sl2[z] |= (1ULL << v);
                sz2[z]++;
                tot2++;
                u64 nb = CLOSED_NBR49[v];
                blk2[z] |= nb;
                if (z > 0) blk2[z - 1] |= nb;
                if (z < 4) blk2[z + 1] |= nb;
            }
            if (tot2 >= tot) {
                sl = sl2; sz = sz2; tot = tot2;
            }
        }
        if (tot > best) {
            best = tot;
            best_sl = sl;
            if (best >= target_rem) break;
        }
    }
    std::array<u64, 7> full = {A, B, best_sl[0], best_sl[1], best_sl[2], best_sl[3], best_sl[4]};
    assert(is_indep_7slices(full));
    return best;
}

// Exact B&B with node cap: returns true if proved optimal (best is exact), false if node cap hit.
static bool solve_5slice_bnb(u64 A, u64 B, u64 av2, u64 av6, int target_rem, int best_init, uint64_t max_nodes, int& out_best) {
    int pA = popc(A), pB = popc(B);
    int best = best_init;
    if (best >= target_rem) { out_best = best; return true; }

    int m2 = max_indep_49_subset(av2, 10 - pB);
    int m6 = max_indep_49_subset(av6, 10 - pA);
    int global_ub = std::min({target_rem, m2 + 20, 20 + m6});
    if (best >= global_ub) { out_best = best; return true; }

    uint64_t nodes = 0;
    bool aborted = false;

    auto dfs = [&](auto&& self, std::array<u64, 5> a, std::array<int, 5> c) -> void {
        if (best >= global_ub || aborted) return;
        if (++nodes > max_nodes) { aborted = true; return; }

        // Tight UB per slice
        int u[5];
        for (int i = 0; i < 5; ++i) {
            int cap = 10;
            if (i == 0) cap = std::min(cap, 10 - pB);
            if (i == 4) cap = std::min(cap, 10 - pA);
            if (i > 0) cap = std::min(cap, 10 - c[i - 1]);
            if (i < 4) cap = std::min(cap, 10 - c[i + 1]);
            if (cap < c[i]) return;
            int rem_cap = cap - c[i];
            int add_ub = (rem_cap == 0 || !a[i]) ? 0 : fast_alpha_ub49(a[i], rem_cap);
            u[i] = c[i] + add_ub;
        }
        int b1 = u[0] + std::min(10, u[1] + u[2]) + std::min(10, u[3] + u[4]);
        int b2 = std::min(10, u[0] + u[1]) + u[2] + std::min(10, u[3] + u[4]);
        int b3 = std::min(10, u[0] + u[1]) + std::min(10, u[2] + u[3]) + u[4];
        if (std::min({b1, b2, b3}) <= best) return;

        // Pick non-empty slice with fewest remaining vertices (MRV!)
        int s = -1, min_p = 999;
        // Prefer outer slices (0, 4) or (1, 3, 2) on ties
        static const int pref[5] = {0, 4, 1, 3, 2};
        for (int idx = 0; idx < 5; ++idx) {
            int i = pref[idx];
            int p = popc(a[i]);
            if (p > 0 && p < min_p) {
                // Also skip slice i if c[i] already hits its neighbor cap!
                int cap = 10;
                if (i == 0) cap = std::min(cap, 10 - pB);
                if (i == 4) cap = std::min(cap, 10 - pA);
                if (i > 0) cap = std::min(cap, 10 - c[i - 1]);
                if (i < 4) cap = std::min(cap, 10 - c[i + 1]);
                if (c[i] >= cap) { a[i] = 0; continue; }
                min_p = p;
                s = i;
            }
        }
        if (s == -1) {
            int cur_sum = c[0] + c[1] + c[2] + c[3] + c[4];
            if (cur_sum > best) best = cur_sum;
            return;
        }

        int v = ctz(a[s]);
        // Branch 1: Include v in slice s
        {
            auto a1 = a;
            auto c1 = c;
            u64 nb = CLOSED_NBR49[v];
            a1[s] &= ~nb;
            if (s > 0) a1[s - 1] &= ~nb;
            if (s < 4) a1[s + 1] &= ~nb;
            c1[s]++;
            self(self, a1, c1);
        }
        // Branch 2: Exclude v
        if (best < global_ub && !aborted) {
            a[s] &= ~(1ULL << v);
            self(self, a, c);
        }
    };

    dfs(dfs, {av2, ALL49, ALL49, ALL49, av6}, {0, 0, 0, 0, 0});
    out_best = best;
    return !aborted;
}

int main(int argc, char** argv) {
    omp_set_num_threads(10);
    int max_uid = (argc > 1) ? std::stoi(argv[1]) : 364;
    uint64_t max_nodes = (argc > 2) ? std::stoull(argv[2]) : 300000ULL;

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
        assert(ifs.good());
        std::string line;
        int oid = 0;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            int id, stab, orb_sz;
            iss >> id >> stab >> orb_sz;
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
    std::vector<std::vector<uint16_t>> ac49_valid_loc(364);
    std::vector<int> canon_U_k(364);
    std::vector<std::array<int, 10>> canon_U_bits(364);
    for (auto& kv : dict_canon_map) {
        std::sort(kv.second.begin(), kv.second.end());
        kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end());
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

    struct Task { int uid, loc; u64 A, B; };
    std::vector<Task> tasks;
    std::vector<std::vector<int>> canon_loc_for(364);
    static uint8_t EXACT_MAX[364][1024];
    std::memset(EXACT_MAX, 0, sizeof(EXACT_MAX));

    for (int uid = 0; uid < max_uid; ++uid) {
        int k = canon_U_k[uid];
        u64 U = canon_U_list[uid];
        std::array<bool, 1024> is33{};
        for (uint16_t loc : ac49_valid_loc[uid]) is33[loc] = true;
        std::vector<int> stab_u;
        for (int gi = 0; gi < 392; ++gi) if (apply2_fast(gi, U) == U) stab_u.push_back(gi);
        canon_loc_for[uid].assign(1 << k, -1);
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (is33[loc]) { EXACT_MAX[uid][loc] = 33; canon_loc_for[uid][loc] = loc; continue; }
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
            canon_loc_for[uid][loc] = best_loc;
            if (best_loc == loc) tasks.push_back({uid, loc, A, B});
        }
    }
    std::cout << "Tasks (uid < " << max_uid << "): " << tasks.size() << " | max_nodes=" << max_nodes << "\n" << std::flush;

    std::atomic<size_t> done{0}, hit_primal{0}, hit_bnb{0}, unresolved{0};
    std::vector<uint8_t> task_solved(tasks.size(), 0);
    std::vector<int> task_val(tasks.size(), 0);

    #pragma omp parallel for schedule(dynamic, 32)
    for (size_t ti = 0; ti < tasks.size(); ++ti) {
        const auto& tk = tasks[ti];
        int k = canon_U_k[tk.uid];
        int pA = popc(tk.A), pB = k - pA;
        int naive_ub = std::min({32, 30 + pA, 30 + pB, 30 + k / 2});
        int target_rem = naive_ub - k;
        u64 av2 = ALL49 & ~closed_nbr49(tk.B);
        u64 av6 = ALL49 & ~closed_nbr49(tk.A);

        int best_rem = primal_5slice(tk.A, tk.B, av2, av6, target_rem, (uint64_t)ti * 0x9e3779b97f4a7c15ULL + 12345ULL);
        if (best_rem >= target_rem) {
            task_solved[ti] = 1;
            task_val[ti] = k + best_rem;
            hit_primal++;
        } else {
            int out_rem = best_rem;
            bool ok = solve_5slice_bnb(tk.A, tk.B, av2, av6, target_rem, best_rem, max_nodes, out_rem);
            if (ok) {
                task_solved[ti] = 1;
                task_val[ti] = k + out_rem;
                hit_bnb++;
            } else {
                task_solved[ti] = 0;
                task_val[ti] = k + out_rem; // valid lower bound!
                unresolved++;
            }
        }
        size_t d = ++done;
        if (d % 5000 == 0 || d == tasks.size()) {
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            #pragma omp critical
            std::cout << "  " << d << "/" << tasks.size()
                      << " | primal=" << hit_primal.load()
                      << " bnb=" << hit_bnb.load()
                      << " unres=" << unresolved.load()
                      << " (" << std::fixed << std::setprecision(1) << dt << "s)\n" << std::flush;
        }
    }

    std::ofstream fhard("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/exact_cube_hard_tasks.tsv");
    for (size_t ti = 0; ti < tasks.size(); ++ti) {
        const auto& tk = tasks[ti];
        if (task_solved[ti]) {
            assert(task_val[ti] <= 32);
            EXACT_MAX[tk.uid][tk.loc] = (uint8_t)task_val[ti];
        } else {
            EXACT_MAX[tk.uid][tk.loc] = 0xFF;
            int k = canon_U_k[tk.uid];
            fhard << tk.uid << "\t" << tk.loc << "\t" << std::hex << canon_U_list[tk.uid] << "\t" << tk.A << "\t" << tk.B << std::dec << "\t" << k << "\t" << task_val[ti] << "\n";
        }
    }
    for (int uid = 0; uid < max_uid; ++uid) {
        int k = canon_U_k[uid];
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (EXACT_MAX[uid][loc] == 0) {
                EXACT_MAX[uid][loc] = EXACT_MAX[uid][canon_loc_for[uid][loc]];
            }
        }
    }
    if (max_uid == 364) {
        std::ofstream ofs("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/exact_max_cube_2slice.bin", std::ios::binary);
        ofs.write((char*)EXACT_MAX, sizeof(EXACT_MAX));
    }
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Total time: " << std::fixed << std::setprecision(2) << dt << "s | unresolved: " << unresolved.load() << "\n";
    return 0;
}
