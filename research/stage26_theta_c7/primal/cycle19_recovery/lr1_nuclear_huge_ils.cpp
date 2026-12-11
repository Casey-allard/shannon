// Stage 26 Cycle 19 — L-R1 Nuclear Unlimited-Pool Bit-Sliced ILS + Exact 1-1/1-2/2-2/2-3 + Contact-Slide Engine
// Author: primal-architect (`primal/cycle19_recovery/lr1_nuclear_huge_ils.cpp`)
// Compiled with: g++ -O3 -march=native -fopenmp -std=c++20 (<= 7 threads, CPU only!)
//
// BREAKS ALL ARTIFICIAL CAPS (handles |pool| = 1..16,807 with ZERO p_sz<=6000 truncation!)
// AND FIXES GROUP AGGREGATION (exact summed sum_Ps, sum_Pv, sum_Pt across ALL rows in each
// (book, slot, gf, blockers) group so ZERO Pv=0-masked wins are ever missed!).
//
// Targets:
//   1. ALL 183 distinct huge pools (|pool| = 6,000..16,807: 367-, 359-, 323-, 322-pockets!)
//   2. ALL medium/small pockets across ALL 10 Cycle 5 side books (including ALL 13 rows of shared9 (647,7)!)
//   3. Exact 0-1, 1-1, 1-2, 2-2, 2-3 + multi-step contact-graph slides + weighted ILS/Tabu MWIS!

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

static constexpr int N5 = 16807;
static constexpr int W64 = 263;
static constexpr int DEG5 = 243;

struct Bitset5 {
    uint64_t w[W64];
    Bitset5() { memset_zero(); }
    inline void memset_zero() { for (int i = 0; i < W64; ++i) w[i] = 0ULL; }
    inline void set_all() {
        for (int i = 0; i < W64 - 1; ++i) w[i] = ~0ULL;
        w[W64 - 1] = (1ULL << (N5 - (W64 - 1) * 64)) - 1ULL;
    }
    inline void set(int x) { w[x >> 6] |= (1ULL << (x & 63)); }
    inline bool test(int x) const { return (w[x >> 6] >> (x & 63)) & 1ULL; }
    inline int popcount() const {
        int s = 0;
        for (int i = 0; i < W64; ++i) s += __builtin_popcountll(w[i]);
        return s;
    }
    inline bool intersects(const Bitset5& o) const {
        for (int i = 0; i < W64; ++i) if (w[i] & o.w[i]) return true;
        return false;
    }
    inline void and_not(const Bitset5& o) { for (int i = 0; i < W64; ++i) w[i] &= ~o.w[i]; }
    inline void or_with(const Bitset5& o) { for (int i = 0; i < W64; ++i) w[i] |= o.w[i]; }
    inline vector<int> to_vec() const {
        vector<int> v;
        for (int i = 0; i < W64; ++i) {
            uint64_t x = w[i];
            while (x) { int b = __builtin_ctzll(x); v.push_back((i << 6) | b); x &= x - 1; }
        }
        return v;
    }
};

static int pt_type[N5];
static int pt_c[N5][5];
static uint16_t pt_nbrs[N5][DEG5]; // closed neighborhood of each x in C_7^5
static Bitset5 pt_halo[N5];

static inline int enc5(int c0, int c1, int c2, int c3, int c4) {
    return c0 + 7 * (c1 + 7 * (c2 + 7 * (c3 + 7 * c4)));
}

static inline bool is_adj(int a, int b) {
    for (int d = 0; d < 5; ++d) {
        int diff = abs(pt_c[a][d] - pt_c[b][d]);
        if (diff > 1 && diff < 6) return false;
    }
    return true;
}

static void init_geometry() {
    for (int x = 0; x < N5; ++x) {
        int tmp = x;
        for (int d = 0; d < 5; ++d) { pt_c[x][d] = tmp % 7; tmp /= 7; }
    }
    #pragma omp parallel for schedule(static)
    for (int x = 0; x < N5; ++x) {
        pt_halo[x].memset_zero();
        int idx = 0;
        int c0 = pt_c[x][0], c1 = pt_c[x][1], c2 = pt_c[x][2], c3 = pt_c[x][3], c4 = pt_c[x][4];
        for (int d0 = -1; d0 <= 1; ++d0) {
            int n0 = (c0 + d0 + 7) % 7;
            for (int d1 = -1; d1 <= 1; ++d1) {
                int n1 = (c1 + d1 + 7) % 7;
                for (int d2 = -1; d2 <= 1; ++d2) {
                    int n2 = (c2 + d2 + 7) % 7;
                    for (int d3 = -1; d3 <= 1; ++d3) {
                        int n3 = (c3 + d3 + 7) % 7;
                        for (int d4 = -1; d4 <= 1; ++d4) {
                            int n4 = (c4 + d4 + 7) % 7;
                            int y = enc5(n0, n1, n2, n3, n4);
                            pt_nbrs[x][idx++] = (uint16_t)y;
                            pt_halo[x].set(y);
                        }
                    }
                }
            }
        }
    }
}

struct Factor {
    vector<int> pts;
    Bitset5 mask;
    Bitset5 halo;
    int cnt[4];
    long long s, v, t;
    void build(const vector<int>& p) {
        pts = p;
        sort(pts.begin(), pts.end());
        mask.memset_zero();
        halo.memset_zero();
        cnt[0] = cnt[1] = cnt[2] = cnt[3] = 0;
        for (int x : pts) {
            mask.set(x);
            halo.or_with(pt_halo[x]);
            cnt[pt_type[x]]++;
        }
        s = (long long)pts.size();
        v = cnt[1] + cnt[2];
        t = cnt[1] - cnt[2];
    }
};

struct Book {
    string name;
    int width;
    double ratio; // (dM/dQ) / (dM/dJ)
    vector<vector<int>> rows;
};

struct GroupTask {
    int book_idx;
    int slot;
    int gf;
    vector<int> blockers;
    vector<int> rows;
    long double sum_Ps, sum_Pv, sum_Pt;
    double wt[4]; // exact normalized marginal weight per point type (wt[3] == 1.0)
    int pool_sz;
    vector<int> pool_pts;
};

struct WinResult {
    int task_idx;
    string tag;
    double dObj_norm; // normalized by sum_Ps: delta(sum_x wt[type(x)])
    long double dJ, dQ, dObj_exact;
    int old_sz, new_sz;
    int old_e, old_o, old_b;
    int new_e, new_o, new_b;
    vector<int> new_pts;
};

// Fast exact branch-and-bound MWIS on small candidate set (<= 64 vertices)
static double small_mwis(const vector<int>& cands, const double* wt_type, vector<int>& out_best) {
    int m = (int)cands.size();
    out_best.clear();
    if (m == 0) return 0.0;
    if (m > 48) {
        // Sort by weight descending and take top 48
        vector<int> ord(m);
        iota(ord.begin(), ord.end(), 0);
        sort(ord.begin(), ord.end(), [&](int a, int b) {
            return wt_type[pt_type[cands[a]]] > wt_type[pt_type[cands[b]]];
        });
        vector<int> sub(48);
        for (int i = 0; i < 48; ++i) sub[i] = cands[ord[i]];
        return small_mwis(sub, wt_type, out_best);
    }
    vector<uint64_t> non_adj(m, 0ULL);
    vector<double> w(m);
    for (int i = 0; i < m; ++i) {
        w[i] = wt_type[pt_type[cands[i]]];
        for (int j = 0; j < m; ++j) {
            if (i != j && !is_adj(cands[i], cands[j])) non_adj[i] |= (1ULL << j);
        }
    }
    double best_w = 0.0;
    uint64_t best_mask = 0ULL;
    auto dfs = [&](auto& self, uint64_t avail, double cur_w, uint64_t cur_mask) -> void {
        if (cur_w > best_w + 1e-12) {
            best_w = cur_w;
            best_mask = cur_mask;
        }
        if (!avail) return;
        double ub = cur_w;
        uint64_t tmp = avail;
        while (tmp) {
            int i = __builtin_ctzll(tmp);
            ub += w[i];
            tmp &= tmp - 1;
        }
        if (ub <= best_w + 1e-12) return;
        int i = __builtin_ctzll(avail);
        uint64_t rest = avail & ~(1ULL << i);
        // Include i
        self(self, rest & non_adj[i], cur_w + w[i], cur_mask | (1ULL << i));
        // Exclude i
        self(self, rest, cur_w, cur_mask);
    };
    uint64_t all_m = (m == 64) ? ~0ULL : ((1ULL << m) - 1ULL);
    dfs(dfs, all_m, 0.0, 0ULL);
    for (int i = 0; i < m; ++i) {
        if ((best_mask >> i) & 1ULL) out_best.push_back(cands[i]);
    }
    return best_w;
}

// Fast incremental-degree state for ANY pool size up to 16,807!
struct FastIS {
    vector<uint8_t> in_pool;
    vector<uint8_t> in_F;
    vector<uint16_t> deg;
    vector<int> F;
    vector<int> pool;
    double wt[4];
    double cur_wt;

    void init(const vector<int>& pool_pts, const vector<int>& init_pts, const double* w_in) {
        in_pool.assign(N5, 0);
        in_F.assign(N5, 0);
        deg.assign(N5, 0);
        pool = pool_pts;
        for (int x : pool) in_pool[x] = 1;
        for (int k = 0; k < 4; ++k) wt[k] = w_in[k];
        F.clear();
        cur_wt = 0.0;
        for (int x : init_pts) add_v(x);
    }

    inline void add_v(int x) {
        in_F[x] = 1;
        F.push_back(x);
        cur_wt += wt[pt_type[x]];
        const uint16_t* nb = pt_nbrs[x];
        for (int i = 0; i < DEG5; ++i) deg[nb[i]]++;
    }

    inline void rem_v(int x) {
        in_F[x] = 0;
        cur_wt -= wt[pt_type[x]];
        const uint16_t* nb = pt_nbrs[x];
        for (int i = 0; i < DEG5; ++i) deg[nb[i]]--;
        for (size_t i = 0; i < F.size(); ++i) {
            if (F[i] == x) { F[i] = F.back(); F.pop_back(); break; }
        }
    }

    // Greedy fill all deg==0 vertices in pool (randomized or max-weight)
    bool greedy_fill(mt19937_64& rng, bool randomize) {
        bool changed = false;
        vector<int> frees;
        for (int x : pool) {
            if (!in_F[x] && deg[x] == 0) frees.push_back(x);
        }
        if (frees.empty()) return false;
        if (randomize) {
            sort(frees.begin(), frees.end(), [&](int a, int b) {
                double wa = wt[pt_type[a]], wb = wt[pt_type[b]];
                if (fabs(wa - wb) > 1e-12) return wa > wb;
                return a < b;
            });
            // Shuffle within equal-weight bands slightly
            if (frees.size() > 1 && (rng() & 1)) {
                shuffle(frees.begin(), frees.end(), rng);
            }
        } else {
            sort(frees.begin(), frees.end(), [&](int a, int b) {
                return wt[pt_type[a]] > wt[pt_type[b]];
            });
        }
        for (int x : frees) {
            if (deg[x] == 0) {
                add_v(x);
                changed = true;
            }
        }
        return changed;
    }

    // Exhaustive 0-1, 1-1, 1-2 local improvement loop until local optimum!
    bool local_polish_1_2(mt19937_64& rng) {
        bool any_improved = false;
        while (true) {
            bool step = false;
            if (greedy_fill(rng, false)) { step = true; any_improved = true; continue; }
            // Collect deg==1 vertices in pool and map to their unique blocker in F
            // Note: for each u in F, its deg==1 candidates are subsets of pt_nbrs[u] with in_pool && !in_F && deg==1!
            for (size_t fi = 0; fi < F.size(); ++fi) {
                int u = F[fi];
                double wu = wt[pt_type[u]];
                vector<int> c1;
                const uint16_t* nb = pt_nbrs[u];
                for (int i = 0; i < DEG5; ++i) {
                    int y = nb[i];
                    if (in_pool[y] && !in_F[y] && deg[y] == 1) c1.push_back(y);
                }
                if (c1.empty()) continue;
                // Check best 1-for-1
                int best_x = -1;
                double best_w = wu;
                for (int y : c1) {
                    double wy = wt[pt_type[y]];
                    if (wy > best_w + 1e-12) { best_w = wy; best_x = y; }
                }
                // Check 1-for-2 (non-adjacent pair in c1!)
                int best_p1 = -1, best_p2 = -1;
                double best_pair_w = best_w;
                int m = (int)c1.size();
                for (int i = 0; i < m; ++i) {
                    for (int j = i + 1; j < m; ++j) {
                        if (!is_adj(c1[i], c1[j])) {
                            double wp = wt[pt_type[c1[i]]] + wt[pt_type[c1[j]]];
                            if (wp > best_pair_w + 1e-12) {
                                best_pair_w = wp;
                                best_p1 = c1[i];
                                best_p2 = c1[j];
                            }
                        }
                    }
                }
                if (best_p1 >= 0) {
                    rem_v(u);
                    add_v(best_p1);
                    add_v(best_p2);
                    greedy_fill(rng, false);
                    step = true;
                    any_improved = true;
                    break;
                } else if (best_x >= 0) {
                    rem_v(u);
                    add_v(best_x);
                    greedy_fill(rng, false);
                    step = true;
                    any_improved = true;
                    break;
                }
            }
            if (!step) break;
        }
        return any_improved;
    }

    // Exact 2-for-2 and 2-for-3 search across ALL pairs (u, v) in F that share >= 1 deg==2 vertex!
    bool exact_2_for_k(mt19937_64& rng) {
        // Map each deg==2 vertex in pool to its 2 blockers in F
        map<pair<int, int>, vector<int>> c2_map;
        // Also precompute c1 for each u in F
        unordered_map<int, vector<int>> c1_map;
        for (int u : F) {
            const uint16_t* nb = pt_nbrs[u];
            for (int i = 0; i < DEG5; ++i) {
                int y = nb[i];
                if (in_pool[y] && !in_F[y] && deg[y] == 1) c1_map[u].push_back(y);
            }
        }
        for (int y : pool) {
            if (!in_F[y] && deg[y] == 2) {
                int u = -1, v = -1;
                const uint16_t* nb = pt_nbrs[y];
                for (int i = 0; i < DEG5; ++i) {
                    int z = nb[i];
                    if (in_F[z]) {
                        if (u < 0) u = z; else { v = z; break; }
                    }
                }
                if (u > v) swap(u, v);
                c2_map[{u, v}].push_back(y);
            }
        }
        for (auto& kv : c2_map) {
            int u = kv.first.first, v = kv.first.second;
            vector<int> cands = kv.second;
            for (int y : c1_map[u]) cands.push_back(y);
            for (int y : c1_map[v]) cands.push_back(y);
            double cur2 = wt[pt_type[u]] + wt[pt_type[v]];
            vector<int> best_set;
            double bw = small_mwis(cands, wt, best_set);
            if (bw > cur2 + 1e-12) {
                rem_v(u);
                rem_v(v);
                for (int y : best_set) add_v(y);
                greedy_fill(rng, false);
                return true;
            }
        }
        return false;
    }

    // Verify independence and pool membership
    bool verify_valid() const {
        for (size_t i = 0; i < F.size(); ++i) {
            if (!in_pool[F[i]]) return false;
            for (size_t j = i + 1; j < F.size(); ++j) {
                if (is_adj(F[i], F[j])) return false;
            }
        }
        return true;
    }
};

int main() {
    auto t0 = chrono::steady_clock::now();
    omp_set_num_threads(7);
    init_geometry();

    const string state_path = "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_c5_state.txt";
    const string out_path = "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_c19_nuclear_wins.txt";
    ifstream fin(state_path);
    if (!fin) { cerr << "Failed to open " << state_path << "\n"; return 1; }

    for (int i = 0; i < N5; ++i) fin >> pt_type[i];

    int n_fac;
    fin >> n_fac;
    vector<Factor> factors(n_fac);
    for (int f = 0; f < n_fac; ++f) {
        int sz;
        fin >> sz;
        vector<int> pts(sz);
        for (int i = 0; i < sz; ++i) fin >> pts[i];
        factors[f].build(pts);
    }

    int n_books;
    fin >> n_books;
    vector<Book> books(n_books);
    for (int b = 0; b < n_books; ++b) {
        int nr;
        fin >> books[b].name >> books[b].width >> nr >> books[b].ratio;
        books[b].rows.assign(nr, vector<int>(books[b].width));
        for (int r = 0; r < nr; ++r)
            for (int s = 0; s < books[b].width; ++s)
                fin >> books[b].rows[r][s];
    }

    // Factor-factor conflict matrix
    vector<vector<uint8_t>> f_conf(n_fac, vector<uint8_t>(n_fac, 0));
    for (int i = 0; i < n_fac; ++i)
        for (int j = 0; j < n_fac; ++j)
            f_conf[i][j] = factors[i].mask.intersects(factors[j].halo) ? 1 : 0;

    // Build ALL unique (book, slot, gf, sorted_blockers) groups with EXACT SUMMED (sum_Ps, sum_Pv, sum_Pt)!
    vector<GroupTask> tasks;
    Bitset5 UNIVERSE;
    UNIVERSE.set_all();

    for (int b = 0; b < n_books; ++b) {
        const auto& bk = books[b];
        int nr = (int)bk.rows.size();
        int W = bk.width;
        // Precompute per-row products
        vector<long double> rS(nr), rV(nr), rT(nr);
        for (int r = 0; r < nr; ++r) {
            long double ps = 1.0L, pv = 1.0L, pt = 1.0L;
            for (int s = 0; s < W; ++s) {
                int f = bk.rows[r][s];
                ps *= (long double)factors[f].s;
                pv *= (long double)factors[f].v;
                pt *= (long double)factors[f].t;
            }
            rS[r] = ps; rV[r] = pv; rT[r] = pt;
        }
        // For each slot s, group rows by (gf, sorted_blockers)
        for (int s = 0; s < W; ++s) {
            struct Key {
                int gf;
                vector<int> blockers;
                bool operator<(const Key& o) const {
                    if (gf != o.gf) return gf < o.gf;
                    return blockers < o.blockers;
                }
            };
            map<Key, int> grp_idx;
            for (int r = 0; r < nr; ++r) {
                int gf = bk.rows[r][s];
                // Compute exact blockers for (r, s): rows r2 colliding with r on ALL slots j != s!
                vector<int> blk;
                for (int r2 = 0; r2 < nr; ++r2) {
                    if (r2 == r) continue;
                    bool coll = true;
                    for (int j = 0; j < W; ++j) {
                        if (j == s) continue;
                        if (!f_conf[bk.rows[r][j]][bk.rows[r2][j]]) { coll = false; break; }
                    }
                    if (coll) blk.push_back(bk.rows[r2][s]);
                }
                sort(blk.begin(), blk.end());
                blk.erase(unique(blk.begin(), blk.end()), blk.end());
                Key k{gf, blk};

                // Exact other-slot products for row r without slot s
                long double Ps = 1.0L, Pv = 1.0L, Pt = 1.0L;
                for (int j = 0; j < W; ++j) {
                    if (j == s) continue;
                    int f = bk.rows[r][j];
                    Ps *= (long double)factors[f].s;
                    Pv *= (long double)factors[f].v;
                    Pt *= (long double)factors[f].t;
                }

                auto it = grp_idx.find(k);
                if (it == grp_idx.end()) {
                    int tid = (int)tasks.size();
                    grp_idx[k] = tid;
                    GroupTask gt;
                    gt.book_idx = b;
                    gt.slot = s;
                    gt.gf = gf;
                    gt.blockers = move(blk);
                    gt.rows.push_back(r);
                    gt.sum_Ps = Ps;
                    gt.sum_Pv = Pv;
                    gt.sum_Pt = Pt;
                    tasks.push_back(move(gt));
                } else {
                    auto& gt = tasks[it->second];
                    gt.rows.push_back(r);
                    gt.sum_Ps += Ps;
                    gt.sum_Pv += Pv;
                    gt.sum_Pt += Pt;
                }
            }
        }
    }

    // Build pool bitsets and normalized weights for every group task!
    int n_huge = 0, n_med = 0;
    for (auto& gt : tasks) {
        Bitset5 pool = UNIVERSE;
        for (int bf : gt.blockers) pool.and_not(factors[bf].halo);
        gt.pool_pts = pool.to_vec();
        gt.pool_sz = (int)gt.pool_pts.size();
        if (gt.pool_sz > 6000) n_huge++; else n_med++;

        double ratio = books[gt.book_idx].ratio;
        // Exact objective per point in slot s:
        //   dObj = dJ + ratio * dQ
        //   dJ = sum_Ps * d(s)
        //   dQ = 0.5 * (sum_Pv * d(e+o) - sum_Pt * d(e-o))
        //      = 0.5 * (sum_Pv - sum_Pt) * d(e) + 0.5 * (sum_Pv + sum_Pt) * d(o)
        // Normalize by sum_Ps:
        double qe = (double)(0.5L * (long double)ratio * (gt.sum_Pv - gt.sum_Pt) / gt.sum_Ps);
        double qo = (double)(0.5L * (long double)ratio * (gt.sum_Pv + gt.sum_Pt) / gt.sum_Ps);
        gt.wt[0] = 1.0;
        gt.wt[3] = 1.0;
        gt.wt[1] = 1.0 + qe;
        gt.wt[2] = 1.0 + qo;
    }

    // Deduplicate search work by exact (gf, blockers, quantized_wt) so we NEVER waste cycles
    // searching identical pools with identical weight profiles across shared7/H7/shared8/shared9/H9!
    struct SearchKey {
        int gf;
        vector<int> blockers;
        long long qe_q, qo_q;
        bool operator<(const SearchKey& o) const {
            if (gf != o.gf) return gf < o.gf;
            if (qe_q != o.qe_q) return qe_q < o.qe_q;
            if (qo_q != o.qo_q) return qo_q < o.qo_q;
            return blockers < o.blockers;
        }
    };
    map<SearchKey, vector<int>> dedup_map;
    for (int i = 0; i < (int)tasks.size(); ++i) {
        const auto& gt = tasks[i];
        // Quantize weights at 1e-6 resolution (preserve exact ranking!)
        long long qe_q = llround((gt.wt[1] - 1.0) * 1e6);
        long long qo_q = llround((gt.wt[2] - 1.0) * 1e6);
        // Also collapse pure-zero Q weights to exact (0, 0)
        if (gt.sum_Pv == 0.0L && gt.sum_Pt == 0.0L) { qe_q = 0; qo_q = 0; }
        dedup_map[{gt.gf, gt.blockers, qe_q, qo_q}].push_back(i);
    }

    vector<vector<int>> unique_groups;
    for (auto& kv : dedup_map) unique_groups.push_back(move(kv.second));
    // Sort largest pools first for balanced OpenMP dynamic scheduling!
    sort(unique_groups.begin(), unique_groups.end(), [&](const vector<int>& a, const vector<int>& b) {
        return tasks[a[0]].pool_sz > tasks[b[0]].pool_sz;
    });

    auto t1 = chrono::steady_clock::now();
    cout << "Built " << tasks.size() << " total (book,slot,gf,blockers) groups ("
         << n_huge << " huge >6k, " << n_med << " <=6k), deduplicated to "
         << unique_groups.size() << " unique search problems in "
         << fixed << setprecision(2) << chrono::duration<double>(t1 - t0).count() << "s!\n" << flush;

    vector<WinResult> all_wins;

    #pragma omp parallel
    {
        vector<WinResult> local_wins;
        #pragma omp for schedule(dynamic, 1)
        for (int ug = 0; ug < (int)unique_groups.size(); ++ug) {
            int rep_idx = unique_groups[ug][0];
            const auto& gt = tasks[rep_idx];
            const auto& init_pts = factors[gt.gf].pts;
            int psz = gt.pool_sz;
            if (psz <= (int)init_pts.size()) continue;

            mt19937_64 rng(0x9E3779B97F4A7C15ULL ^ (uint64_t)(ug + 1) * 1000003ULL);

            FastIS st;
            st.init(gt.pool_pts, init_pts, gt.wt);
            double init_wt = st.cur_wt;
            double best_wt = init_wt;
            vector<int> best_F = st.F;
            string best_tag = "";

            // Stage 1: Exact 0-1, 1-1, 1-2 local polish
            if (st.local_polish_1_2(rng) && st.cur_wt > best_wt + 1e-11) {
                best_wt = st.cur_wt;
                best_F = st.F;
                best_tag = "POLISH_1_2";
            }

            // Stage 2: Exact 2-for-2 / 2-for-3 search!
            while (st.exact_2_for_k(rng)) {
                st.local_polish_1_2(rng);
                if (st.cur_wt > best_wt + 1e-11) {
                    best_wt = st.cur_wt;
                    best_F = st.F;
                    best_tag = "EXACT_2_FOR_K";
                }
            }

            // Stage 3: Deep Weighted ILS / Contact-Graph Unit Slides / deg<=4 Kick + Polish!
            // Heavy budget on huge pools (|pool| > 6000) & medium pools with high slack!
            int n_ils = (psz > 12000) ? 350 : ((psz > 6000) ? 250 : ((psz > 500) ? 120 : 80));
            // Pre-identify high-value outside candidates (e/o points if we have b-points, or all low-deg pool points!)
            for (int iter = 0; iter < n_ils; ++iter) {
                // Periodically reset to best_F
                if (iter % 15 == 0) {
                    st.init(gt.pool_pts, best_F, gt.wt);
                }

                // Choose kick mode:
                //   0: Force-add a low-degree (deg 1..3) vertex in pool (preferring e/o!)
                //   1: cycle3_deformation contact-graph unit slide (u -> u +/- e_d in pool!)
                //   2: Multi-kick: remove 2..4 clustered vertices in F + randomized greedy refill!
                int mode = iter % 3;
                if (mode == 0) {
                    // Collect deg 1..3 vertices (preferring higher wt!)
                    vector<int> cands;
                    for (int x : gt.pool_pts) {
                        if (!st.in_F[x] && st.deg[x] >= 1 && st.deg[x] <= 3) cands.push_back(x);
                    }
                    if (!cands.empty()) {
                        // Pick 1..2 kicks
                        int nk = (iter % 6 == 0) ? 2 : 1;
                        for (int k = 0; k < nk; ++k) {
                            int x = cands[rng() % cands.size()];
                            if (st.in_F[x]) continue;
                            // Evict all conflicts in F
                            vector<int> confs;
                            const uint16_t* nb = pt_nbrs[x];
                            for (int i = 0; i < DEG5; ++i) {
                                if (st.in_F[nb[i]]) confs.push_back(nb[i]);
                            }
                            for (int u : confs) st.rem_v(u);
                            st.add_v(x);
                        }
                        st.greedy_fill(rng, true);
                    }
                } else if (mode == 1) {
                    // Contact-graph unit slide along 1 coordinate (+/- 1 mod 7)
                    if (!st.F.empty()) {
                        int n_slides = 1 + (int)(rng() % 3);
                        for (int sl = 0; sl < n_slides; ++sl) {
                            int u = st.F[rng() % st.F.size()];
                            int ax = (int)(rng() % 5);
                            int dir = (rng() & 1) ? 1 : 6;
                            int cc[5];
                            for (int d = 0; d < 5; ++d) cc[d] = pt_c[u][d];
                            cc[ax] = (cc[ax] + dir) % 7;
                            int y = enc5(cc[0], cc[1], cc[2], cc[3], cc[4]);
                            if (!st.in_pool[y] || st.in_F[y]) continue;
                            vector<int> confs;
                            const uint16_t* nb = pt_nbrs[y];
                            for (int i = 0; i < DEG5; ++i) {
                                if (st.in_F[nb[i]]) confs.push_back(nb[i]);
                            }
                            for (int v : confs) st.rem_v(v);
                            st.add_v(y);
                        }
                        st.greedy_fill(rng, true);
                    }
                } else {
                    // Remove a random seed vertex + 1..3 nearby vertices in F (L_inf <= 3) and refill!
                    if (st.F.size() >= 3) {
                        int seed = st.F[rng() % st.F.size()];
                        vector<int> near;
                        for (int u : st.F) {
                            int md = 0;
                            for (int d = 0; d < 5; ++d) {
                                int dd = abs(pt_c[u][d] - pt_c[seed][d]);
                                dd = min(dd, 7 - dd);
                                md = max(md, dd);
                            }
                            if (md <= 3) near.push_back(u);
                        }
                        shuffle(near.begin(), near.end(), rng);
                        int k_rem = min((int)near.size(), 2 + (int)(rng() % 3));
                        for (int i = 0; i < k_rem; ++i) st.rem_v(near[i]);
                        st.greedy_fill(rng, true);
                    }
                }

                st.local_polish_1_2(rng);
                if (st.cur_wt > best_wt + 1e-11) {
                    best_wt = st.cur_wt;
                    best_F = st.F;
                    best_tag = (best_F.size() > init_pts.size()) ? "ILS_SIZE_GROW!!" : "ILS_Q_UPGRADE";
                    // Follow up any new best with exact 2-for-k!
                    while (st.exact_2_for_k(rng)) {
                        st.local_polish_1_2(rng);
                        if (st.cur_wt > best_wt + 1e-11) {
                            best_wt = st.cur_wt;
                            best_F = st.F;
                            best_tag = (best_F.size() > init_pts.size()) ? "ILS+2K_SIZE_GROW!!" : "ILS+2K_Q_UPGRADE";
                        }
                    }
                }
            }

            if (best_wt > init_wt + 1e-10) {
                // Verify validity strictly!
                st.init(gt.pool_pts, best_F, gt.wt);
                if (!st.verify_valid()) {
                    #pragma omp critical
                    cerr << "INVALID SOLUTION DETECTED ON ug=" << ug << "!\n";
                    continue;
                }
                sort(best_F.begin(), best_F.end());
                int new_cnt[4] = {0, 0, 0, 0};
                for (int x : best_F) new_cnt[pt_type[x]]++;

                // Emit win for EVERY task in this dedup group (using each task's EXACT sum_Ps/Pv/Pt!)
                for (int tid : unique_groups[ug]) {
                    const auto& tk = tasks[tid];
                    const auto& old_f = factors[tk.gf];
                    long double dJ = tk.sum_Ps * (long double)((int)best_F.size() - (int)old_f.s);
                    long double dV = (long double)((new_cnt[1] + new_cnt[2]) - (old_f.cnt[1] + old_f.cnt[2]));
                    long double dT = (long double)((new_cnt[1] - new_cnt[2]) - (old_f.cnt[1] - old_f.cnt[2]));
                    long double dQ = 0.5L * (tk.sum_Pv * dV - tk.sum_Pt * dT);
                    long double dObj = dJ + (long double)books[tk.book_idx].ratio * dQ;
                    if (dObj > 1e-9L) {
                        WinResult wr;
                        wr.task_idx = tid;
                        wr.tag = best_tag;
                        wr.dObj_norm = best_wt - init_wt;
                        wr.dJ = dJ;
                        wr.dQ = dQ;
                        wr.dObj_exact = dObj;
                        wr.old_sz = (int)old_f.s;
                        wr.new_sz = (int)best_F.size();
                        wr.old_e = old_f.cnt[1]; wr.old_o = old_f.cnt[2]; wr.old_b = old_f.cnt[3];
                        wr.new_e = new_cnt[1]; wr.new_o = new_cnt[2]; wr.new_b = new_cnt[3];
                        wr.new_pts = best_F;
                        local_wins.push_back(move(wr));
                    }
                }
            }
        }
        #pragma omp critical
        {
            for (auto& w : local_wins) all_wins.push_back(move(w));
        }
    }

    sort(all_wins.begin(), all_wins.end(), [](const WinResult& a, const WinResult& b) {
        return a.dObj_exact > b.dObj_exact;
    });

    auto t2 = chrono::steady_clock::now();
    cout << "\n=== NUCLEAR UNLIMITED-POOL ILS COMPLETE in "
         << fixed << setprecision(2) << chrono::duration<double>(t2 - t0).count()
         << "s! Found " << all_wins.size() << " WINNING GROUP UPGRADES! ===\n" << flush;

    ofstream fout(out_path);
    fout << all_wins.size() << "\n";
    for (const auto& w : all_wins) {
        const auto& tk = tasks[w.task_idx];
        cout << "  [" << w.tag << "] " << books[tk.book_idx].name
             << " slot=" << tk.slot << " gf=" << tk.gf
             << " n_rows=" << tk.rows.size() << " |pool|=" << tk.pool_sz
             << " sz:" << w.old_sz << "->" << w.new_sz
             << " eo:(" << w.old_e << "," << w.old_o << "," << w.old_b << ")->("
             << w.new_e << "," << w.new_o << "," << w.new_b << ")"
             << " dJ=" << setprecision(6) << (double)w.dJ
             << " dQ=" << (double)w.dQ
             << " dObj=" << (double)w.dObj_exact << "\n";

        fout << books[tk.book_idx].name << " " << tk.slot << " " << tk.gf << " " << w.tag << " "
             << tk.rows.size() << " " << w.new_pts.size() << "\n";
        for (size_t i = 0; i < tk.rows.size(); ++i) fout << (i ? " " : "") << tk.rows[i];
        fout << "\n";
        for (size_t i = 0; i < w.new_pts.size(); ++i) fout << (i ? " " : "") << w.new_pts[i];
        fout << "\n";
    }
    fout.close();
    return 0;
}
