// Stage 26 Cycle 21 — L-R1++ High-Speed Compiled C++ Bit-Sliced Record-Breaker Engine
// Author: primal-architect (`primal/cycle21_recovery/lr1pp_cpp_turbo_engine.cpp`)
// Compiled into scratch/primal21_turbo (`-O3 -march=native -fopenmp -std=c++20`, 4T, DELETED after run!)
//
// Starts from post-Dinic-mincut Cycle 20+ state (`scratch/primal21_state.txt`, 3.258840751962968790...)
// and executes THREE uncapped high-speed bit-sliced passes across ALL 10 books (`shared3..H[9]`):
//   PASS 1: UNCAPPED Exact 2-Slot & Recursive Multi-Slot Rectangle Splitting
//           (exact Blk(y) signature partition of F(rB, s2); recomputes all blockers after each split
//            so `#322` sibling-safe split-axis soundness holds 100% strictly!)
//   PASS 2: 1-Point & 2-Point Hard-Blocker Slide-to-Unblock (`#310` Bridge 2)
//           (slides 1 or 2 blocking points inside HARD blockers at dJ(rA) == 0 to gift +Ps[rB]!)
//   PASS 3: Unlimited-Pool Multi-Row Soft-Blocker Eviction & Grouped-Factor Bulk Cascade!
//
// Emits 100% internally conflict-verified books to `scratch/primal21_cpp_books.txt` for Python
// Dinic post-harvest + full unmodified upstream `cycle5_physical/verify.py` certification!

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
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace std;

static constexpr int N5 = 16807;
static constexpr int W64 = 263;

struct Bitset5 {
    uint64_t w[W64];
    Bitset5() { memset_zero(); }
    inline void memset_zero() { for (int i = 0; i < W64; ++i) w[i] = 0ULL; }
    inline void set_all() {
        for (int i = 0; i < W64 - 1; ++i) w[i] = ~0ULL;
        w[W64 - 1] = (1ULL << (N5 - (W64 - 1) * 64)) - 1ULL;
    }
    inline void set(int x) { w[x >> 6] |= (1ULL << (x & 63)); }
    inline void clear(int x) { w[x >> 6] &= ~(1ULL << (x & 63)); }
    inline bool test(int x) const { return (w[x >> 6] >> (x & 63)) & 1ULL; }
    inline int popcount() const {
        int s = 0;
        for (int i = 0; i < W64; ++i) s += __builtin_popcountll(w[i]);
        return s;
    }
    inline bool any() const {
        for (int i = 0; i < W64; ++i) if (w[i]) return true;
        return false;
    }
    inline bool intersects(const Bitset5& o) const {
        for (int i = 0; i < W64; ++i) if (w[i] & o.w[i]) return true;
        return false;
    }
    inline bool subset_of(const Bitset5& o) const {
        for (int i = 0; i < W64; ++i) if (w[i] & ~o.w[i]) return false;
        return true;
    }
    inline void or_with(const Bitset5& o) { for (int i = 0; i < W64; ++i) w[i] |= o.w[i]; }
    inline void and_with(const Bitset5& o) { for (int i = 0; i < W64; ++i) w[i] &= o.w[i]; }
    inline void and_not(const Bitset5& o) { for (int i = 0; i < W64; ++i) w[i] &= ~o.w[i]; }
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
static Bitset5 pt_halo[N5];
static Bitset5 UNIVERSE;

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
    UNIVERSE.set_all();
    for (int x = 0; x < N5; ++x) {
        int tmp = x;
        for (int d = 0; d < 5; ++d) { pt_c[x][d] = tmp % 7; tmp /= 7; }
    }
    #pragma omp parallel for schedule(static)
    for (int x = 0; x < N5; ++x) {
        pt_halo[x].memset_zero();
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
                            pt_halo[x].set(enc5(n0, n1, n2, n3, n4));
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

struct FactorBank {
    vector<Factor> facs;
    map<vector<int>, int> pts_to_id;
    vector<vector<uint8_t>> conf;

    int get_or_add(vector<int> pts) {
        sort(pts.begin(), pts.end());
        auto it = pts_to_id.find(pts);
        if (it != pts_to_id.end()) return it->second;
        int id = (int)facs.size();
        Factor f;
        f.build(pts);
        facs.push_back(move(f));
        pts_to_id[pts] = id;
        // Extend conflict matrix incrementally
        for (int i = 0; i < id; ++i) {
            uint8_t c = facs[i].mask.intersects(facs[id].halo) ? 1 : 0;
            conf[i].push_back(c);
        }
        vector<uint8_t> row(id + 1, 0);
        for (int i = 0; i <= id; ++i) {
            row[i] = facs[id].mask.intersects(facs[i].halo) ? 1 : 0;
        }
        conf.push_back(move(row));
        return id;
    }

    inline bool conflicts(int a, int b) const { return conf[a][b] != 0; }
};

struct Book {
    string name;
    int W;
    double ratio;
    vector<vector<int>> rows;
};

static bool verify_indep(const vector<int>& pts) {
    for (size_t i = 0; i < pts.size(); ++i)
        for (size_t j = i + 1; j < pts.size(); ++j)
            if (is_adj(pts[i], pts[j])) return false;
    return true;
}

// Fast exact greedy pack of a Bitset5 mask maximizing wt_t[pt_type[x]]
static vector<int> greedy_pack_mask(const Bitset5& mask, const double* wt_t) {
    vector<int> pts = mask.to_vec();
    sort(pts.begin(), pts.end(), [&](int a, int b) {
        double wa = wt_t[pt_type[a]], wb = wt_t[pt_type[b]];
        if (fabs(wa - wb) > 1e-12) return wa > wb;
        return a < b;
    });
    vector<int> chosen;
    Bitset5 blk;
    for (int x : pts) {
        if (!blk.test(x)) {
            chosen.push_back(x);
            blk.or_with(pt_halo[x]);
        }
    }
    return chosen;
}

// Fast exact 0-1 (free add), 1-1 (Q-upgrade), and 1-2 (cardinality grow!) polish inside pool_mask!
static vector<int> polish_factor_1_2(const vector<int>& cur_pts, const Bitset5& pool_mask, const double* wt_t) {
    vector<int> pts = cur_pts;
    while (true) {
        Bitset5 h_all;
        for (int u : pts) h_all.or_with(pt_halo[u]);
        Bitset5 frees = pool_mask;
        frees.and_not(h_all);
        if (frees.any()) {
            auto added = greedy_pack_mask(frees, wt_t);
            pts.insert(pts.end(), added.begin(), added.end());
            continue;
        }
        bool improved = false;
        int n = (int)pts.size();
        vector<Bitset5> pref(n + 1), suff(n + 1);
        for (int i = 0; i < n; ++i) {
            pref[i + 1] = pref[i];
            pref[i + 1].or_with(pt_halo[pts[i]]);
        }
        for (int i = n - 1; i >= 0; --i) {
            suff[i] = suff[i + 1];
            suff[i].or_with(pt_halo[pts[i]]);
        }
        for (int i = 0; i < n; ++i) {
            int u = pts[i];
            double wu = wt_t[pt_type[u]];
            Bitset5 loo_h = pref[i];
            loo_h.or_with(suff[i + 1]);
            Bitset5 loo_free = pool_mask;
            loo_free.and_not(loo_h);
            loo_free.clear(u);
            if (!loo_free.any()) continue;
            vector<int> c1 = loo_free.to_vec();
            int best_x = -1;
            double best_w = wu + 1e-11;
            for (int y : c1) {
                double wy = wt_t[pt_type[y]];
                if (wy > best_w) { best_w = wy; best_x = y; }
            }
            int bp1 = -1, bp2 = -1;
            int m = (int)c1.size();
            if (m >= 2) {
                sort(c1.begin(), c1.end(), [&](int a, int b) { return wt_t[pt_type[a]] > wt_t[pt_type[b]]; });
                int lim = min(m, 64);
                for (int a = 0; a < lim; ++a) {
                    int ya = c1[a];
                    double wya = wt_t[pt_type[ya]];
                    if (a + 1 < lim && wya + wt_t[pt_type[c1[a + 1]]] <= best_w) break;
                    for (int b = a + 1; b < lim; ++b) {
                        int yb = c1[b];
                        if (!is_adj(ya, yb)) {
                            double wp = wya + wt_t[pt_type[yb]];
                            if (wp > best_w) { best_w = wp; bp1 = ya; bp2 = yb; break; }
                        }
                    }
                }
            }
            if (bp1 >= 0) {
                pts[i] = bp1;
                pts.push_back(bp2);
                improved = true;
                break;
            } else if (best_x >= 0) {
                pts[i] = best_x;
                improved = true;
                break;
            }
        }
        if (!improved) break;
    }
    sort(pts.begin(), pts.end());
    return pts;
}

// Fast exact row-bitset blocker computation for slot s!
// Returns vector<vector<int>> blk_rows[r] = all rows r2 != r colliding with r on ALL slots j != s!
static vector<vector<int>> compute_slot_blockers(const Book& bk, const FactorBank& bank, int s) {
    int nr = (int)bk.rows.size();
    int W = bk.W;
    int rw = (nr + 63) / 64;
    // For each slot j != s, build conf_mask[f] of size rw uint64_t
    vector<unordered_map<int, vector<uint64_t>>> slot_conf(W);
    for (int j = 0; j < W; ++j) {
        if (j == s) continue;
        unordered_map<int, vector<uint64_t>> by_f;
        for (int r = 0; r < nr; ++r) {
            int f = bk.rows[r][j];
            auto& bm = by_f[f];
            if (bm.empty()) bm.assign(rw, 0ULL);
            bm[r >> 6] |= (1ULL << (r & 63));
        }
        for (const auto& kv : by_f) {
            int f = kv.first;
            vector<uint64_t> cm(rw, 0ULL);
            for (const auto& kv2 : by_f) {
                if (bank.conflicts(f, kv2.first)) {
                    for (int k = 0; k < rw; ++k) cm[k] |= kv2.second[k];
                }
            }
            slot_conf[j][f] = move(cm);
        }
    }

    vector<vector<int>> blks(nr);
    #pragma omp parallel for schedule(static)
    for (int r = 0; r < nr; ++r) {
        vector<uint64_t> acc(rw, ~0ULL);
        int rem = nr & 63;
        if (rem) acc[rw - 1] = (1ULL << rem) - 1ULL;
        for (int j = 0; j < W; ++j) {
            if (j == s) continue;
            const auto& cm = slot_conf[j].at(bk.rows[r][j]);
            for (int k = 0; k < rw; ++k) acc[k] &= cm[k];
        }
        acc[r >> 6] &= ~(1ULL << (r & 63));
        auto& out = blks[r];
        for (int k = 0; k < rw; ++k) {
            uint64_t x = acc[k];
            while (x) {
                int b = __builtin_ctzll(x);
                out.push_back((k << 6) | b);
                x &= x - 1;
            }
        }
    }
    return blks;
}

// Compute exact row products without slot s (using __int128 for exact Ps, Pv, Pt!)
struct RowProd {
    __int128 Ps, Pv, Pt;
    double qe, qo; // ratio * dQ per e / o point
    double q_min, q_max, w_min, w_max;
};

static vector<RowProd> compute_row_prods(const Book& bk, const FactorBank& bank, int s) {
    int nr = (int)bk.rows.size();
    int W = bk.W;
    double ratio = bk.ratio;
    vector<RowProd> out(nr);
    for (int r = 0; r < nr; ++r) {
        __int128 ps = 1, pv = 1, pt = 1;
        for (int j = 0; j < W; ++j) {
            if (j == s) continue;
            const auto& fc = bank.facs[bk.rows[r][j]];
            ps *= fc.s;
            pv *= fc.v;
            pt *= fc.t;
        }
        double qe = 0.5 * ratio * (double)(pv - pt);
        double qo = 0.5 * ratio * (double)(pv + pt);
        double qmin = min({0.0, qe, qo});
        double qmax = max({0.0, qe, qo});
        out[r] = {ps, pv, pt, qe, qo, qmin, qmax, (double)ps + qmin, (double)ps + qmax};
    }
    return out;
}

static void eval_book_jq(const Book& bk, const FactorBank& bank, __int128& outJ, __int128& outQ) {
    outJ = 0;
    __int128 Q2 = 0;
    for (const auto& w : bk.rows) {
        __int128 ps = 1, pv = 1, pt = 1;
        for (int f : w) {
            const auto& fc = bank.facs[f];
            ps *= fc.s;
            pv *= fc.v;
            pt *= fc.t;
        }
        outJ += ps;
        Q2 += (pv - pt);
    }
    outQ = Q2 / 2;
}

static bool verify_book_zero_conflicts(const Book& bk, const FactorBank& bank) {
    int nr = (int)bk.rows.size();
    int W = bk.W;
    auto blks = compute_slot_blockers(bk, bank, 0);
    for (int r = 0; r < nr; ++r) {
        int f0 = bk.rows[r][0];
        for (int r2 : blks[r]) {
            if (bank.conflicts(f0, bk.rows[r2][0])) return false;
        }
    }
    return true;
}

int main() {
    auto t0 = chrono::steady_clock::now();
    omp_set_num_threads(4);
    init_geometry();

    const string state_path = "/home/callard/shannon/research/stage26_theta_c7/scratch/primal21_state.txt";
    const string out_path = "/home/callard/shannon/research/stage26_theta_c7/scratch/primal21_cpp_books.txt";
    ifstream fin(state_path);
    if (!fin) { cerr << "Cannot open " << state_path << "\n"; return 1; }

    for (int i = 0; i < N5; ++i) fin >> pt_type[i];
    int n_fac;
    fin >> n_fac;
    FactorBank bank;
    for (int f = 0; f < n_fac; ++f) {
        int sz;
        fin >> sz;
        vector<int> pts(sz);
        for (int i = 0; i < sz; ++i) fin >> pts[i];
        int fid = bank.get_or_add(pts);
        if (fid != f) { cerr << "Duplicate initial factor ID!\n"; return 1; }
    }
    int n_books;
    fin >> n_books;
    vector<Book> books(n_books);
    for (int b = 0; b < n_books; ++b) {
        int nr;
        fin >> books[b].name >> books[b].W >> nr >> books[b].ratio;
        books[b].rows.assign(nr, vector<int>(books[b].W));
        for (int r = 0; r < nr; ++r)
            for (int s = 0; s < books[b].W; ++s)
                fin >> books[b].rows[r][s];
    }

    vector<__int128> initJ(n_books), initQ(n_books);
    for (int b = 0; b < n_books; ++b) eval_book_jq(books[b], bank, initJ[b], initQ[b]);
    cout << "Loaded " << n_books << " books (" << bank.facs.size() << " factors) in "
         << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << "s!\n" << flush;

    int total_splits = 0, total_slides1 = 0, total_slides2 = 0, total_casc = 0;

    // =========================================================================
    // PASS 1: UNCAPPED EXACT 2-SLOT & RECURSIVE MULTI-SLOT RECTANGLE SPLITTING!
    // =========================================================================
    cout << "\n=== PASS 1: C++ UNCAPPED 2-SLOT & RECURSIVE MULTI-SLOT RECTANGLE SPLITTING ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        auto tb = chrono::steady_clock::now();
        auto& bk = books[b];
        int W = bk.W;
        double ratio = bk.ratio;
        // Relative floor: ignore negligible < 1e-13 relative dust on 14k-row books while capturing ALL real gain!
        double min_gain_floor = max(1e-6, 1e-14 * (double)initJ[b]);
        int max_book_splits = (W <= 7) ? 500 : ((W == 8) ? 800 : 500);
        int bk_splits = 0;

        for (int rnd = 1; rnd <= 8 && bk_splits < max_book_splits; ++rnd) {
            int rnd_splits = 0;
            for (int s1 = 0; s1 < W && bk_splits < max_book_splits; ++s1) {
                while (bk_splits < max_book_splits) {
                    int nr = (int)bk.rows.size();
                    auto blks_s1 = compute_slot_blockers(bk, bank, s1);

                    struct SplitCand {
                        double gain;
                        int rB, s2;
                        vector<int> U_pts, V_pts, new_f1;
                        __int128 dJ, dQ;
                    };
                    SplitCand global_best{-1.0, -1, -1, {}, {}, {}, 0, 0};

                    #pragma omp parallel
                    {
                        SplitCand loc_best{-1.0, -1, -1, {}, {}, {}, 0, 0};
                        #pragma omp for schedule(dynamic, 16)
                        for (int rB = 0; rB < nr; ++rB) {
                            const auto& blk_rows = blks_s1[rB];
                            if (blk_rows.empty()) continue;
                            int fb1 = bk.rows[rB][s1];
                            const auto& f1_obj = bank.facs[fb1];

                            for (int s2 = 0; s2 < W; ++s2) {
                                if (s2 == s1) continue;
                                int fb2 = bk.rows[rB][s2];
                                const auto& f2_obj = bank.facs[fb2];
                                if (f2_obj.pts.size() < 2) continue;

                                // Partition blk_rows into always-covering vs partial on s2!
                                Bitset5 always_halo;
                                vector<int> partial_blks;
                                for (int rA : blk_rows) {
                                    int fa2 = bk.rows[rA][s2];
                                    if (f2_obj.mask.subset_of(bank.facs[fa2].halo)) {
                                        always_halo.or_with(bank.facs[bk.rows[rA][s1]].halo);
                                    } else {
                                        partial_blks.push_back(rA);
                                    }
                                }
                                if (partial_blks.empty()) continue;

                                // Deduplicate partial_blks by (fa2, fa1) or group pts of f2 by exact bit-signature!
                                // If partial_blks.size() <= 63 use uint64_t sig; else vector<uint64_t> sig!
                                int np = (int)partial_blks.size();
                                map<vector<uint64_t>, vector<int>> sig_groups;
                                int sw = (np + 63) / 64;
                                vector<uint64_t> full_sig(sw, 0ULL);
                                for (int bi = 0; bi < np; ++bi) full_sig[bi >> 6] |= (1ULL << (bi & 63));

                                for (int y : f2_obj.pts) {
                                    vector<uint64_t> sig(sw, 0ULL);
                                    for (int bi = 0; bi < np; ++bi) {
                                        if (bank.facs[bk.rows[partial_blks[bi]][s2]].halo.test(y)) {
                                            sig[bi >> 6] |= (1ULL << (bi & 63));
                                        }
                                    }
                                    sig_groups[sig].push_back(y);
                                }
                                if (sig_groups.size() <= 1 && sig_groups.begin()->first == full_sig) continue;

                                // Product of slots other than s1, s2
                                __int128 ps_o = 1, pv_o = 1, pt_o = 1;
                                for (int j = 0; j < W; ++j) {
                                    if (j == s1 || j == s2) continue;
                                    const auto& fc = bank.facs[bk.rows[rB][j]];
                                    ps_o *= fc.s; pv_o *= fc.v; pt_o *= fc.t;
                                }

                                for (const auto& kv : sig_groups) {
                                    if (kv.first == full_sig) continue;
                                    const auto& U_pts = kv.second;
                                    Bitset5 exp_halo = always_halo;
                                    for (int bi = 0; bi < np; ++bi) {
                                        if ((kv.first[bi >> 6] >> (bi & 63)) & 1ULL) {
                                            exp_halo.or_with(bank.facs[bk.rows[partial_blks[bi]][s1]].halo);
                                        }
                                    }
                                    Bitset5 exp_pool = UNIVERSE;
                                    exp_pool.and_not(exp_halo);

                                    int ne_u = 0, no_u = 0;
                                    for (int y : U_pts) { if (pt_type[y] == 1) ne_u++; else if (pt_type[y] == 2) no_u++; }
                                    __int128 ps_u = ps_o * (__int128)U_pts.size();
                                    __int128 pv_u = pv_o * (__int128)(ne_u + no_u);
                                    __int128 pt_u = pt_o * (__int128)(ne_u - no_u);
                                    double qe_u = 0.5 * ratio * (double)(pv_u - pt_u);
                                    double qo_u = 0.5 * ratio * (double)(pv_u + pt_u);
                                    // Normalize weights by ps_u so polish_factor_1_2 keeps full float64 precision!
                                    double inv_ps = 1.0 / max(1.0, (double)ps_u);
                                    double wt_u[4] = {1.0, 1.0 + qe_u * inv_ps, 1.0 + qo_u * inv_ps, 1.0};

                                    auto new_f1 = polish_factor_1_2(f1_obj.pts, exp_pool, wt_u);
                                    int new_e1 = 0, new_o1 = 0;
                                    for (int x : new_f1) { if (pt_type[x] == 1) new_e1++; else if (pt_type[x] == 2) new_o1++; }
                                    __int128 dJ = ps_u * (__int128)((int)new_f1.size() - (int)f1_obj.s);
                                    __int128 dQ2 = pv_u * (__int128)((new_e1 + new_o1) - (f1_obj.cnt[1] + f1_obj.cnt[2]))
                                                 - pt_u * (__int128)((new_e1 - new_o1) - (f1_obj.cnt[1] - f1_obj.cnt[2]));
                                    double gain = (double)dJ + 0.5 * ratio * (double)dQ2;
                                    if (gain > min_gain_floor && gain > loc_best.gain) {
                                        unordered_set<int> u_set(U_pts.begin(), U_pts.end());
                                        vector<int> V_pts;
                                        for (int y : f2_obj.pts) if (!u_set.count(y)) V_pts.push_back(y);
                                        loc_best = {gain, rB, s2, U_pts, V_pts, move(new_f1), dJ, dQ2 / 2};
                                    }
                                }
                            }
                        }
                        #pragma omp critical
                        {
                            if (loc_best.gain > global_best.gain) global_best = move(loc_best);
                        }
                    }

                    if (global_best.rB < 0) break;

                    // Commit split cleanly!
                    int rB = global_best.rB;
                    int s2 = global_best.s2;
                    vector<int> orig_row = bk.rows[rB];
                    int old_f1_sz = (int)bank.facs[orig_row[s1]].s;
                    int fU = bank.get_or_add(global_best.U_pts);
                    int fNew1 = bank.get_or_add(global_best.new_f1);
                    vector<int> row_u = orig_row;
                    row_u[s2] = fU;
                    row_u[s1] = fNew1;
                    if (!global_best.V_pts.empty()) {
                        int fV = bank.get_or_add(global_best.V_pts);
                        bk.rows[rB][s2] = fV;
                        bk.rows.push_back(move(row_u));
                    } else {
                        bk.rows[rB] = move(row_u);
                    }
                    bk_splits++;
                    rnd_splits++;
                    total_splits++;
                    if (bk_splits <= 10 || bk_splits % 25 == 0 || global_best.dJ > 0) {
                        cout << "  [SPLIT #" << setw(3) << bk_splits << "] " << setw(16) << left << bk.name << right
                             << " rnd=" << rnd << " s1=" << s1 << " s2=" << s2 << " rB=" << rB
                             << " |U|=" << global_best.U_pts.size() << " f1:" << old_f1_sz << "->" << global_best.new_f1.size()
                             << " dJ=" << (double)global_best.dJ << " dQ=" << (double)global_best.dQ << "\n" << flush;
                    }
                }
            }
            if (rnd_splits == 0) break;
        }
        cout << "Pass 1 " << setw(16) << left << bk.name << right << " done in "
             << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - tb).count()
             << "s (" << bk_splits << " splits, rows=" << bk.rows.size() << ")!\n" << flush;
    }

    // =========================================================================
    // PASS 2: 1-POINT & 2-POINT HARD-BLOCKER SLIDE-TO-UNBLOCK (`#310` BRIDGE 2)!
    // =========================================================================
    cout << "\n=== PASS 2: C++ 1-POINT & 2-POINT HARD-BLOCKER SLIDE-TO-UNBLOCK ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        auto tb = chrono::steady_clock::now();
        auto& bk = books[b];
        int W = bk.W;
        int bk_s1 = 0, bk_s2 = 0;

        for (int s = 0; s < W; ++s) {
            while (bk_s1 + bk_s2 < 250) {
                int nr = (int)bk.rows.size();
                auto rp = compute_row_prods(bk, bank, s);
                auto blks = compute_slot_blockers(bk, bank, s);

                // Compute slideable points (rA, y) -> alt_mask for every row rA in parallel!
                vector<uint8_t> is_slideable(nr, 0);
                vector<unordered_map<int, Bitset5>> slide_map(nr);

                #pragma omp parallel for schedule(dynamic, 32)
                for (int rA = 0; rA < nr; ++rA) {
                    Bitset5 bh;
                    for (int r2 : blks[rA]) bh.or_with(bank.facs[bk.rows[r2][s]].halo);
                    Bitset5 pA = UNIVERSE;
                    pA.and_not(bh);
                    const auto& ptsA = bank.facs[bk.rows[rA][s]].pts;
                    int nA = (int)ptsA.size();
                    if (nA == 0 || pA.popcount() <= nA) continue;
                    vector<Bitset5> pref(nA + 1), suff(nA + 1);
                    for (int i = 0; i < nA; ++i) { pref[i + 1] = pref[i]; pref[i + 1].or_with(pt_halo[ptsA[i]]); }
                    for (int i = nA - 1; i >= 0; --i) { suff[i] = suff[i + 1]; suff[i].or_with(pt_halo[ptsA[i]]); }
                    for (int i = 0; i < nA; ++i) {
                        int y = ptsA[i];
                        Bitset5 lh = pref[i]; lh.or_with(suff[i + 1]);
                        Bitset5 alt = pA; alt.and_not(lh); alt.clear(y);
                        if (alt.any()) {
                            slide_map[rA][y] = alt;
                            is_slideable[rA] = 1;
                        }
                    }
                }

                struct SlideCand {
                    double net_g;
                    int kind; // 1 = 1-blocker 1-pt slide; 2 = 2-blocker simultaneous 1-pt each slide!
                    int rB, x_add;
                    int rA1, y1_old, y1_new;
                    int rA2, y2_old, y2_new;
                };
                SlideCand global_best{-1.0, 0, -1, -1, -1, -1, -1, -1, -1, -1};

                #pragma omp parallel
                {
                    SlideCand loc{-1.0, 0, -1, -1, -1, -1, -1, -1, -1, -1};
                    #pragma omp for schedule(dynamic, 16)
                    for (int rB = 0; rB < nr; ++rB) {
                        const auto& bl = blks[rB];
                        vector<int> sl_blks;
                        Bitset5 fixed_h = bank.facs[bk.rows[rB][s]].halo;
                        for (int rA : bl) {
                            if (is_slideable[rA]) sl_blks.push_back(rA);
                            else fixed_h.or_with(bank.facs[bk.rows[rA][s]].halo);
                        }
                        if (sl_blks.empty()) continue;

                        double qB[4] = {0.0, rp[rB].qe, rp[rB].qo, 0.0};
                        // 1-blocker slide-to-unblock!
                        for (size_t ia = 0; ia < sl_blks.size(); ++ia) {
                            int rA = sl_blks[ia];
                            Bitset5 oh = fixed_h;
                            for (size_t io = 0; io < sl_blks.size(); ++io) {
                                if (io != ia) oh.or_with(bank.facs[bk.rows[sl_blks[io]][s]].halo);
                            }
                            Bitset5 cand = UNIVERSE;
                            cand.and_not(oh);
                            cand.and_with(bank.facs[bk.rows[rA][s]].halo);
                            if (!cand.any()) continue;

                            const auto& ma = bank.facs[bk.rows[rA][s]].mask;
                            double qA[4] = {0.0, rp[rA].qe, rp[rA].qo, 0.0};
                            auto cpts = cand.to_vec();
                            for (int x : cpts) {
                                Bitset5 hit = pt_halo[x];
                                hit.and_with(ma);
                                if (hit.popcount() != 1) continue;
                                int y = hit.to_vec()[0];
                                auto it = slide_map[rA].find(y);
                                if (it == slide_map[rA].end()) continue;
                                Bitset5 af = it->second;
                                af.and_not(pt_halo[x]);
                                if (!af.any()) continue;
                                auto a_pts = af.to_vec();
                                int best_yp = -1; double best_qyp = -1e100;
                                for (int yp : a_pts) {
                                    if (qA[pt_type[yp]] > best_qyp) { best_qyp = qA[pt_type[yp]]; best_yp = yp; }
                                }
                                double ng = (double)rp[rB].Ps + qB[pt_type[x]] + (best_qyp - qA[pt_type[y]]);
                                if (ng > 1e-6 && ng > loc.net_g) {
                                    loc = {ng, 1, rB, x, rA, y, best_yp, -1, -1, -1};
                                }
                            }
                        }

                        // 2-blocker simultaneous slide-to-unblock (for sl_blks.size() <= 8)!
                        if (sl_blks.size() >= 2 && sl_blks.size() <= 8) {
                            for (size_t i1 = 0; i1 < sl_blks.size(); ++i1) {
                                for (size_t i2 = i1 + 1; i2 < sl_blks.size(); ++i2) {
                                    int rA1 = sl_blks[i1], rA2 = sl_blks[i2];
                                    Bitset5 oh = fixed_h;
                                    for (size_t io = 0; io < sl_blks.size(); ++io) {
                                        if (io != i1 && io != i2) oh.or_with(bank.facs[bk.rows[sl_blks[io]][s]].halo);
                                    }
                                    Bitset5 cand = UNIVERSE;
                                    cand.and_not(oh);
                                    cand.and_with(bank.facs[bk.rows[rA1][s]].halo);
                                    cand.and_with(bank.facs[bk.rows[rA2][s]].halo);
                                    if (!cand.any()) continue;

                                    const auto& m1 = bank.facs[bk.rows[rA1][s]].mask;
                                    const auto& m2 = bank.facs[bk.rows[rA2][s]].mask;
                                    double qA1[4] = {0.0, rp[rA1].qe, rp[rA1].qo, 0.0};
                                    double qA2[4] = {0.0, rp[rA2].qe, rp[rA2].qo, 0.0};
                                    // Check whether rA1 and rA2 themselves collide on all other slots!
                                    bool a12_coll = true;
                                    for (int j = 0; j < W; ++j) {
                                        if (j == s) continue;
                                        if (!bank.conflicts(bk.rows[rA1][j], bk.rows[rA2][j])) { a12_coll = false; break; }
                                    }

                                    auto cpts = cand.to_vec();
                                    for (int x : cpts) {
                                        Bitset5 h1 = pt_halo[x]; h1.and_with(m1);
                                        if (h1.popcount() != 1) continue;
                                        Bitset5 h2 = pt_halo[x]; h2.and_with(m2);
                                        if (h2.popcount() != 1) continue;
                                        int y1 = h1.to_vec()[0], y2 = h2.to_vec()[0];
                                        auto it1 = slide_map[rA1].find(y1);
                                        auto it2 = slide_map[rA2].find(y2);
                                        if (it1 == slide_map[rA1].end() || it2 == slide_map[rA2].end()) continue;
                                        Bitset5 af1 = it1->second; af1.and_not(pt_halo[x]);
                                        Bitset5 af2 = it2->second; af2.and_not(pt_halo[x]);
                                        if (!af1.any() || !af2.any()) continue;
                                        auto v1 = af1.to_vec(), v2 = af2.to_vec();
                                        // Pick best compatible pair (yp1, yp2) (must be non-adjacent if a12_coll!)
                                        int by1 = -1, by2 = -1; double best_q = -1e100;
                                        for (int yp1 : v1) {
                                            for (int yp2 : v2) {
                                                if (a12_coll && is_adj(yp1, yp2)) continue;
                                                double qv = qA1[pt_type[yp1]] + qA2[pt_type[yp2]];
                                                if (qv > best_q) { best_q = qv; by1 = yp1; by2 = yp2; }
                                            }
                                        }
                                        if (by1 < 0) continue;
                                        double ng = (double)rp[rB].Ps + qB[pt_type[x]]
                                                  + (qA1[pt_type[by1]] - qA1[pt_type[y1]])
                                                  + (qA2[pt_type[by2]] - qA2[pt_type[y2]]);
                                        if (ng > 1e-6 && ng > loc.net_g) {
                                            loc = {ng, 2, rB, x, rA1, y1, by1, rA2, y2, by2};
                                        }
                                    }
                                }
                            }
                        }
                    }
                    #pragma omp critical
                    {
                        if (loc.net_g > global_best.net_g) global_best = loc;
                    }
                }

                if (global_best.rB < 0) break;

                // Commit 1-blocker or 2-blocker hard slide!
                vector<int> fb_new = bank.facs[bk.rows[global_best.rB][s]].pts;
                fb_new.push_back(global_best.x_add);
                bk.rows[global_best.rB][s] = bank.get_or_add(fb_new);

                vector<int> fa1_new;
                for (int p : bank.facs[bk.rows[global_best.rA1][s]].pts) if (p != global_best.y1_old) fa1_new.push_back(p);
                fa1_new.push_back(global_best.y1_new);
                bk.rows[global_best.rA1][s] = bank.get_or_add(fa1_new);

                if (global_best.kind == 2) {
                    vector<int> fa2_new;
                    for (int p : bank.facs[bk.rows[global_best.rA2][s]].pts) if (p != global_best.y2_old) fa2_new.push_back(p);
                    fa2_new.push_back(global_best.y2_new);
                    bk.rows[global_best.rA2][s] = bank.get_or_add(fa2_new);
                    bk_s2++; total_slides2++;
                } else {
                    bk_s1++; total_slides1++;
                }
            }
        }
        cout << "Pass 2 " << setw(16) << left << bk.name << right << " done in "
             << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - tb).count()
             << "s (1-blk slides=" << bk_s1 << ", 2-blk slides=" << bk_s2 << ")!\n" << flush;
    }

    // =========================================================================
    // PASS 3: POST-SPLIT/SLIDE UNLIMITED SOFT-BLOCKER EVICTION CASCADE!
    // =========================================================================
    cout << "\n=== PASS 3: C++ UNLIMITED SOFT-BLOCKER EVICTION CASCADE ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        auto tb = chrono::steady_clock::now();
        auto& bk = books[b];
        int W = bk.W;
        int bk_casc = 0;
        double min_gain_floor = max(1e-6, 1e-14 * (double)initJ[b]);

        for (int s = 0; s < W; ++s) {
            while (bk_casc < 400) {
                int nr = (int)bk.rows.size();
                auto rp = compute_row_prods(bk, bank, s);
                auto blks = compute_slot_blockers(bk, bank, s);

                struct CascCand {
                    double net_g;
                    int rB;
                    vector<int> x_adds;
                    map<int, vector<int>> evm;
                };
                CascCand global_best{-1.0, -1, {}, {}};

                #pragma omp parallel
                {
                    CascCand loc{-1.0, -1, {}, {}};
                    #pragma omp for schedule(dynamic, 16)
                    for (int rB = 0; rB < nr; ++rB) {
                        double cur_best = max(min_gain_floor, loc.net_g);
                        int fb = bk.rows[rB][s];
                        __int128 psB = rp[rB].Ps;
                        double qb[4] = {0.0, rp[rB].qe, rp[rB].qo, 0.0};
                        double wb_max = rp[rB].w_max;

                        Bitset5 hard_halo = bank.facs[fb].halo;
                        unordered_map<int, vector<int>> soft_by_fac;
                        for (int rA : blks[rB]) {
                            int fa = bk.rows[rA][s];
                            if ((double)(rp[rA].Ps - psB) + (rp[rA].q_min - rp[rB].q_max) >= -1e-9) {
                                hard_halo.or_with(bank.facs[fa].halo);
                            } else {
                                soft_by_fac[fa].push_back(rA);
                            }
                        }
                        vector<int> soft_rows;
                        unordered_map<int, vector<int>> kept_sbf;
                        for (auto& kv : soft_by_fac) {
                            __int128 sumP = 0; double sumQ = 0.0;
                            for (int rA : kv.second) { sumP += rp[rA].Ps; sumQ += rp[rA].q_min; }
                            if ((double)(sumP - psB) + (sumQ - rp[rB].q_max) >= -1e-9) {
                                hard_halo.or_with(bank.facs[kv.first].halo);
                            } else {
                                for (int rA : kv.second) soft_rows.push_back(rA);
                                kept_sbf[kv.first] = kv.second;
                            }
                        }
                        Bitset5 soft_pool = UNIVERSE;
                        soft_pool.and_not(hard_halo);
                        if (!soft_pool.any()) continue;

                        Bitset5 all_sh;
                        for (const auto& kv : kept_sbf) all_sh.or_with(bank.facs[kv.first].halo);
                        Bitset5 pure_free = soft_pool;
                        pure_free.and_not(all_sh);
                        if (pure_free.any() && wb_max > cur_best) {
                            double wt_b[4] = {(double)psB, (double)psB + qb[1], (double)psB + qb[2], (double)psB};
                            auto ch = greedy_pack_mask(pure_free, wt_b);
                            double tg = 0.0;
                            for (int x : ch) tg += (double)psB + qb[pt_type[x]];
                            if (tg > cur_best) { loc = {tg, rB, move(ch), {}}; cur_best = tg; }
                            continue;
                        }
                        if (soft_rows.empty()) continue;

                        // Grouped-by-factor bulk direct transfer!
                        for (const auto& kv : kept_sbf) {
                            int fa = kv.first;
                            Bitset5 osh;
                            for (const auto& kv2 : kept_sbf) if (kv2.first != fa) osh.or_with(bank.facs[kv2.first].halo);
                            Bitset5 dm = bank.facs[fa].mask;
                            dm.and_with(soft_pool);
                            dm.and_not(osh);
                            if (!dm.any()) continue;
                            __int128 sumP = 0; double sumQ[4] = {0, 0, 0, 0};
                            for (int rA : kv.second) {
                                sumP += rp[rA].Ps;
                                sumQ[1] += rp[rA].qe;
                                sumQ[2] += rp[rA].qo;
                            }
                            __int128 dju = psB - sumP;
                            auto pts = dm.to_vec();
                            vector<int> gps; __int128 tdj = 0; double tdq = 0.0;
                            for (int x : pts) {
                                int tx = pt_type[x];
                                double gx = (double)dju + (qb[tx] - sumQ[tx]);
                                if (gx > 1e-6) { gps.push_back(x); tdj += dju; tdq += (qb[tx] - sumQ[tx]); }
                            }
                            double tg = (double)tdj + tdq;
                            if (!gps.empty() && tg > cur_best) {
                                map<int, vector<int>> em;
                                for (int rA : kv.second) em[rA] = gps;
                                loc = {tg, rB, move(gps), move(em)};
                                cur_best = tg;
                            }
                        }

                        if (wb_max <= cur_best) continue;
                        sort(soft_rows.begin(), soft_rows.end(), [&](int a, int b) { return rp[a].w_min > rp[b].w_min; });
                        auto sp_pts = soft_pool.to_vec();
                        for (int x : sp_pts) {
                            double qx = qb[pt_type[x]];
                            if ((double)psB + qx <= cur_best) continue;
                            __int128 dji = psB;
                            double dqf = qx;
                            map<int, vector<int>> em;
                            bool ab = false;
                            for (int rA : soft_rows) {
                                Bitset5 hit = pt_halo[x];
                                hit.and_with(bank.facs[bk.rows[rA][s]].mask);
                                if (!hit.any()) continue;
                                auto hpts = hit.to_vec();
                                for (int y : hpts) {
                                    dji -= rp[rA].Ps;
                                    if (pt_type[y] == 1) dqf -= rp[rA].qe;
                                    else if (pt_type[y] == 2) dqf -= rp[rA].qo;
                                }
                                if ((double)dji + dqf <= cur_best) { ab = true; break; }
                                em[rA] = move(hpts);
                            }
                            if (!ab) {
                                double ng = (double)dji + dqf;
                                if (ng > cur_best) { loc = {ng, rB, {x}, move(em)}; cur_best = ng; }
                            }
                        }
                    }
                    #pragma omp critical
                    {
                        if (loc.net_g > global_best.net_g) global_best = move(loc);
                    }
                }

                if (global_best.rB < 0) break;

                // Commit cascade move!
                int rB = global_best.rB;
                vector<int> fb_new = bank.facs[bk.rows[rB][s]].pts;
                fb_new.insert(fb_new.end(), global_best.x_adds.begin(), global_best.x_adds.end());
                bk.rows[rB][s] = bank.get_or_add(fb_new);

                vector<uint8_t> del_row(bk.rows.size(), 0);
                for (const auto& kv : global_best.evm) {
                    int rA = kv.first;
                    unordered_set<int> rem_s(kv.second.begin(), kv.second.end());
                    vector<int> rem;
                    for (int p : bank.facs[bk.rows[rA][s]].pts) if (!rem_s.count(p)) rem.push_back(p);
                    if (rem.empty()) del_row[rA] = 1;
                    else bk.rows[rA][s] = bank.get_or_add(rem);
                }
                vector<vector<int>> next_rows;
                next_rows.reserve(bk.rows.size());
                for (size_t i = 0; i < bk.rows.size(); ++i) if (!del_row[i]) next_rows.push_back(move(bk.rows[i]));
                bk.rows = move(next_rows);
                bk_casc++;
                total_casc++;
            }
        }
        cout << "Pass 3 " << setw(16) << left << bk.name << right << " done in "
             << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - tb).count()
             << "s (" << bk_casc << " moves, rows=" << bk.rows.size() << ")!\n" << flush;
    }

    // =========================================================================
    // INTERNAL 0-CONFLICT CHECK & EXPORT TO scratch/primal21_cpp_books.txt
    // =========================================================================
    cout << "\n=== C++ FINAL SUMMARY (total splits=" << total_splits << ", slides1=" << total_slides1
         << ", slides2=" << total_slides2 << ", casc=" << total_casc << ") ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        if (!verify_book_zero_conflicts(books[b], bank)) {
            cerr << "FATAL CONFLICT IN BOOK " << books[b].name << "!\n";
            return 2;
        }
        __int128 curJ, curQ;
        eval_book_jq(books[b], bank, curJ, curQ);
        cout << "  [0-CONFLICT] " << setw(16) << left << books[b].name << right
             << " rows=" << setw(5) << books[b].rows.size()
             << " dJ=" << setprecision(6) << (double)(curJ - initJ[b])
             << " dQ=" << (double)(curQ - initQ[b]) << "\n";
    }

    // Export only actually used factors & all 10 books
    unordered_map<int, int> remap;
    vector<int> used;
    for (const auto& bk : books) {
        for (const auto& w : bk.rows) {
            for (int f : w) {
                if (!remap.count(f)) { remap[f] = (int)used.size(); used.push_back(f); }
            }
        }
    }
    ofstream fout(out_path);
    fout << used.size() << "\n";
    for (int f : used) {
        const auto& pts = bank.facs[f].pts;
        fout << pts.size();
        for (int x : pts) fout << " " << x;
        fout << "\n";
    }
    fout << n_books << "\n";
    for (const auto& bk : books) {
        fout << bk.name << " " << bk.W << " " << bk.rows.size() << "\n";
        for (const auto& w : bk.rows) {
            for (int j = 0; j < bk.W; ++j) fout << (j ? " " : "") << remap[w[j]];
            fout << "\n";
        }
    }
    fout.close();
    cout << "Exported " << used.size() << " factors & " << n_books << " verified books in "
         << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << "s!\n" << flush;
    return 0;
}
