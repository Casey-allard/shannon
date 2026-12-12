// Stage 26 Cycle 23 — Frontier L-R1++++ 3rd-Generation Compiled C++ Turbo Engine
// Author: primal-architect (`primal/cycle23_recovery/lr1p4_cpp_turbo_engine.cpp`)
// Compiled strictly into `scratch/primal23_turbo` (`-O3 -march=native -fopenmp -std=c++20`, <= 6T, DELETED after run!)
//
// BRAND-NEW CYCLE 23 WEAPONS (iterated with exact weighted bipartite Dinic Min-Cut!):
//   PASS 1  : UNCAPPED 2-Slot Splitting (fine sigs + single-blocker escapes + 2-3 polish)
//   PASS 1B : FULL-SLOT Direct 3-Slot Simultaneous Splitting (`s1` starting at `s1_offset` to sweep
//             previously untouched slots s1=6,7,8 on shared9/H[9] & finish shared6..8, max_s3=350!)
//   PASS 1C : BRAND-NEW DIRECT 4-SLOT SIMULTANEOUS SPLITTING:
//             F2 x F3 x F4 = (U2 x U3 x U4) U (U2 x U3 x V4) U (U2 x V3 x F4) U (V2 x F3 x F4),
//             strictly enforcing `#349` guard (drop empty children, exclude all external rows hitting
//             U2, U3, U4 & all other slots from exp_pool!), cracking shared4..shared9 & H[9]!
//   PASS 2A : 1-BLOCKER & BRAND-NEW 2-BLOCKER CROSS-SLOT BLOCKER SEVERING (s2, s3 != s1)!
//   PASS 2B : 1-, 2-, & 3-BLOCKER SIMULTANEOUS HARD SLIDES (`#335` pairwise guard!)
//   PASS 3  : Unlimited Soft-Blocker Eviction & Grouped-Factor Bulk Cascade!
//
// Usage: primal23_turbo <in_state.txt> <out_books.txt> [threads=6] [s1_offset=6] [run_pass1c=1]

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
#include <set>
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

static vector<int> polish_factor(const vector<int>& cur_pts, const Bitset5& pool_mask, const double* wt_t, bool allow_23 = false) {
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
        for (int i = 0; i < n; ++i) { pref[i + 1] = pref[i]; pref[i + 1].or_with(pt_halo[pts[i]]); }
        for (int i = n - 1; i >= 0; --i) { suff[i] = suff[i + 1]; suff[i].or_with(pt_halo[pts[i]]); }
        for (int i = 0; i < n; ++i) {
            int u = pts[i];
            double wu = wt_t[pt_type[u]];
            Bitset5 loo_h = pref[i]; loo_h.or_with(suff[i + 1]);
            Bitset5 loo_free = pool_mask; loo_free.and_not(loo_h); loo_free.clear(u);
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
                int lim = min(m, 80);
                for (int a = 0; a < lim; ++a) {
                    int ya = c1[a]; double wya = wt_t[pt_type[ya]];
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
                pts[i] = bp1; pts.push_back(bp2); improved = true; break;
            } else if (best_x >= 0) {
                pts[i] = best_x; improved = true; break;
            }
        }
        if (improved) continue;

        if (allow_23 && n >= 2 && n <= 35) {
            vector<int> active_idx;
            for (int i = 0; i < n; ++i) {
                Bitset5 lh = pref[i]; lh.or_with(suff[i + 1]);
                Bitset5 lf = pool_mask; lf.and_not(lh);
                if (lf.popcount() >= 2) active_idx.push_back(i);
            }
            int na = (int)active_idx.size();
            for (int ia = 0; ia < na && !improved; ++ia) {
                int i = active_idx[ia];
                for (int ib = ia + 1; ib < na && !improved; ++ib) {
                    int j = active_idx[ib];
                    Bitset5 l2h = pref[i];
                    for (int k = i + 1; k < j; ++k) l2h.or_with(pt_halo[pts[k]]);
                    l2h.or_with(suff[j + 1]);
                    Bitset5 l2f = pool_mask; l2f.and_not(l2h);
                    int cnt = l2f.popcount();
                    if (cnt < 3 || cnt > 60) continue;
                    auto c2 = l2f.to_vec();
                    sort(c2.begin(), c2.end(), [&](int a, int b) { return wt_t[pt_type[a]] > wt_t[pt_type[b]]; });
                    double base_w = wt_t[pt_type[pts[i]]] + wt_t[pt_type[pts[j]]] + 1e-11;
                    int lim = min((int)c2.size(), 36);
                    int t1 = -1, t2 = -1, t3 = -1; double bw = base_w;
                    for (int a = 0; a < lim; ++a) {
                        int ya = c2[a]; double wa = wt_t[pt_type[ya]];
                        if (a + 2 < lim && wa + wt_t[pt_type[c2[a+1]]] + wt_t[pt_type[c2[a+2]]] <= bw) break;
                        for (int b = a + 1; b < lim; ++b) {
                            int yb = c2[b]; if (is_adj(ya, yb)) continue;
                            double wab = wa + wt_t[pt_type[yb]];
                            for (int c = b + 1; c < lim; ++c) {
                                int yc = c2[c];
                                if (!is_adj(ya, yc) && !is_adj(yb, yc)) {
                                    double w3 = wab + wt_t[pt_type[yc]];
                                    if (w3 > bw) { bw = w3; t1 = ya; t2 = yb; t3 = yc; break; }
                                }
                            }
                        }
                    }
                    if (t1 >= 0) { pts[i] = t1; pts[j] = t2; pts.push_back(t3); improved = true; }
                }
            }
        }
        if (!improved) break;
    }
    sort(pts.begin(), pts.end());
    return pts;
}

static vector<vector<int>> compute_slot_blockers(const Book& bk, const FactorBank& bank, int s) {
    int nr = (int)bk.rows.size();
    int W = bk.W;
    int rw = (nr + 63) / 64;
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

struct RowProd {
    __int128 Ps, Pv, Pt;
    double qe, qo, q_min, q_max, w_min, w_max;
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
            ps *= fc.s; pv *= fc.v; pt *= fc.t;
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
    outJ = 0; __int128 Q2 = 0;
    for (const auto& w : bk.rows) {
        __int128 ps = 1, pv = 1, pt = 1;
        for (int f : w) {
            const auto& fc = bank.facs[f];
            ps *= fc.s; pv *= fc.v; pt *= fc.t;
        }
        outJ += ps; Q2 += (pv - pt);
    }
    outQ = Q2 / 2;
}

static bool verify_book_zero_conflicts(const Book& bk, const FactorBank& bank) {
    int nr = (int)bk.rows.size();
    auto blks = compute_slot_blockers(bk, bank, 0);
    for (int r = 0; r < nr; ++r) {
        int f0 = bk.rows[r][0];
        for (int r2 : blks[r]) {
            if (bank.conflicts(f0, bk.rows[r2][0])) return false;
        }
    }
    return true;
}

static inline bool rows_collide_except(const Book& bk, const FactorBank& bank, int r1, int r2, int skip_s) {
    for (int j = 0; j < bk.W; ++j) {
        if (j == skip_s) continue;
        if (!bank.conflicts(bk.rows[r1][j], bk.rows[r2][j])) return false;
    }
    return true;
}

// Helper: extract top candidate non-empty proper subsets U \subsetneq F_slot escaping >= 1 partial blocker
static vector<vector<int>> extract_escape_subsets(
    const Book& bk, const FactorBank& bank, int rB, int slot,
    const vector<int>& blk_rows, const vector<int>& part_indices, int max_keep
) {
    const auto& fobj = bank.facs[bk.rows[rB][slot]];
    map<vector<int>, vector<int>> by_miss;
    for (int y : fobj.pts) {
        vector<int> miss;
        for (int bi : part_indices) {
            if (!bank.facs[bk.rows[blk_rows[bi]][slot]].halo.test(y)) miss.push_back(bi);
        }
        if (!miss.empty()) by_miss[miss].push_back(y);
    }
    vector<pair<int, vector<int>>> ranked;
    for (auto& kv : by_miss) ranked.push_back({(int)kv.first.size(), kv.second});
    sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b){
        if (a.first != b.first) return a.first > b.first;
        return a.second.size() > b.second.size();
    });
    vector<vector<int>> out;
    set<vector<int>> seen;
    for (int k = 0; k < min((int)ranked.size(), max_keep); ++k) {
        auto v = ranked[k].second; sort(v.begin(), v.end());
        if (!v.empty() && v.size() < fobj.pts.size() && seen.insert(v).second) out.push_back(move(v));
    }
    for (int idx = 0; idx < min((int)part_indices.size(), max_keep); ++idx) {
        int bi = part_indices[idx];
        vector<int> u_esc;
        for (int y : fobj.pts) {
            if (!bank.facs[bk.rows[blk_rows[bi]][slot]].halo.test(y)) u_esc.push_back(y);
        }
        if (!u_esc.empty() && u_esc.size() < fobj.pts.size()) {
            sort(u_esc.begin(), u_esc.end());
            if (seen.insert(u_esc).second) out.push_back(move(u_esc));
        }
    }
    return out;
}

int main(int argc, char** argv) {
    auto t0 = chrono::steady_clock::now();
    string state_path = (argc >= 2) ? argv[1] : "/home/callard/shannon/research/stage26_theta_c7/scratch/primal23_state.txt";
    string out_path   = (argc >= 3) ? argv[2] : "/home/callard/shannon/research/stage26_theta_c7/scratch/primal23_cpp_r1.txt";
    int n_threads     = (argc >= 4) ? stoi(argv[3]) : 6;
    int s1_offset     = (argc >= 5) ? stoi(argv[4]) : 6;
    int run_pass1c    = (argc >= 6) ? stoi(argv[5]) : 1;
    omp_set_num_threads(n_threads);
    init_geometry();

    ifstream fin(state_path);
    if (!fin) { cerr << "Cannot open " << state_path << "\n"; return 1; }
    for (int i = 0; i < N5; ++i) fin >> pt_type[i];
    int n_fac; fin >> n_fac;
    FactorBank bank;
    for (int f = 0; f < n_fac; ++f) {
        int sz; fin >> sz;
        vector<int> pts(sz);
        for (int i = 0; i < sz; ++i) fin >> pts[i];
        int fid = bank.get_or_add(pts);
        if (fid != f) { cerr << "Duplicate initial factor ID!\n"; return 1; }
    }
    int n_books; fin >> n_books;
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
    cout << "Loaded " << n_books << " books (" << bank.facs.size() << " factors, " << n_threads
         << "T, s1_off=" << s1_offset << ", p1c=" << run_pass1c << ") in "
         << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << "s!\n" << flush;

    int tot_s2 = 0, tot_s3 = 0, tot_s4 = 0, tot_x1 = 0, tot_x2 = 0, tot_sl1 = 0, tot_sl2 = 0, tot_sl3 = 0, tot_casc = 0;

    // =========================================================================
    // PASS 1: UNCAPPED 2-SLOT SPLITTING (FINE SIGS + SINGLE-BLOCKER ESCAPES)
    // =========================================================================
    cout << "\n=== PASS 1: UNCAPPED 2-SLOT SPLITTING ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        auto tb = chrono::steady_clock::now();
        auto& bk = books[b];
        int W = bk.W;
        double ratio = bk.ratio;
        double min_gain_floor = max(1e-6, 1e-14 * (double)initJ[b]);
        int max_book_splits = (W <= 7) ? 500 : ((W == 8) ? 700 : 800);
        int bk_splits = 0;
        bool use_23 = (W <= 7);

        for (int rnd = 1; rnd <= 6 && bk_splits < max_book_splits; ++rnd) {
            int rnd_splits = 0;
            for (int s1_k = 0; s1_k < W && bk_splits < max_book_splits; ++s1_k) {
                int s1 = (s1_k + s1_offset) % W;
                while (bk_splits < max_book_splits) {
                    int nr = (int)bk.rows.size();
                    auto blks_s1 = compute_slot_blockers(bk, bank, s1);
                    struct SplitCand { double gain; int rB, s2; vector<int> U_pts, V_pts, new_f1; __int128 dJ, dQ; };
                    SplitCand global_best{-1.0, -1, -1, {}, {}, {}, 0, 0};

                    #pragma omp parallel
                    {
                        SplitCand loc{-1.0, -1, -1, {}, {}, {}, 0, 0};
                        #pragma omp for schedule(dynamic, 16)
                        for (int rB = 0; rB < nr; ++rB) {
                            const auto& blk_rows = blks_s1[rB];
                            if (blk_rows.empty()) continue;
                            const auto& f1_obj = bank.facs[bk.rows[rB][s1]];
                            for (int s2 = 0; s2 < W; ++s2) {
                                if (s2 == s1) continue;
                                const auto& f2_obj = bank.facs[bk.rows[rB][s2]];
                                if (f2_obj.pts.size() < 2) continue;
                                Bitset5 always_halo; vector<int> partial_blks;
                                for (int rA : blk_rows) {
                                    if (f2_obj.mask.subset_of(bank.facs[bk.rows[rA][s2]].halo))
                                        always_halo.or_with(bank.facs[bk.rows[rA][s1]].halo);
                                    else partial_blks.push_back(rA);
                                }
                                if (partial_blks.empty()) continue;
                                int np = (int)partial_blks.size(), sw = (np + 63) / 64;
                                vector<uint64_t> full_sig(sw, 0ULL);
                                for (int bi = 0; bi < np; ++bi) full_sig[bi >> 6] |= (1ULL << (bi & 63));
                                map<vector<uint64_t>, vector<int>> sig_groups;
                                for (int y : f2_obj.pts) {
                                    vector<uint64_t> sig(sw, 0ULL);
                                    for (int bi = 0; bi < np; ++bi)
                                        if (bank.facs[bk.rows[partial_blks[bi]][s2]].halo.test(y)) sig[bi >> 6] |= (1ULL << (bi & 63));
                                    sig_groups[sig].push_back(y);
                                }
                                if (sig_groups.size() <= 1 && sig_groups.begin()->first == full_sig) continue;
                                vector<pair<vector<uint64_t>, vector<int>>> u_cands;
                                set<vector<int>> seen_U;
                                for (const auto& kv : sig_groups) {
                                    if (kv.first == full_sig) continue;
                                    if (seen_U.insert(kv.second).second) u_cands.push_back({kv.first, kv.second});
                                }
                                if (sig_groups.size() >= 2 && np <= 64) {
                                    for (int bi = 0; bi < np; ++bi) {
                                        vector<int> u_esc; vector<uint64_t> or_sig(sw, 0ULL);
                                        for (const auto& kv : sig_groups) {
                                            if (((kv.first[bi >> 6] >> (bi & 63)) & 1ULL) == 0) {
                                                u_esc.insert(u_esc.end(), kv.second.begin(), kv.second.end());
                                                for (int k = 0; k < sw; ++k) or_sig[k] |= kv.first[k];
                                            }
                                        }
                                        if (u_esc.empty() || or_sig == full_sig) continue;
                                        sort(u_esc.begin(), u_esc.end());
                                        if (seen_U.insert(u_esc).second) u_cands.push_back({move(or_sig), move(u_esc)});
                                    }
                                }
                                __int128 ps_o = 1, pv_o = 1, pt_o = 1;
                                for (int j = 0; j < W; ++j) {
                                    if (j == s1 || j == s2) continue;
                                    const auto& fc = bank.facs[bk.rows[rB][j]];
                                    ps_o *= fc.s; pv_o *= fc.v; pt_o *= fc.t;
                                }
                                for (const auto& cu : u_cands) {
                                    const auto& sig = cu.first; const auto& U_pts = cu.second;
                                    Bitset5 exp_halo = always_halo;
                                    for (int bi = 0; bi < np; ++bi)
                                        if ((sig[bi >> 6] >> (bi & 63)) & 1ULL) exp_halo.or_with(bank.facs[bk.rows[partial_blks[bi]][s1]].halo);
                                    Bitset5 exp_pool = UNIVERSE; exp_pool.and_not(exp_halo);
                                    int ne_u = 0, no_u = 0;
                                    for (int y : U_pts) { if (pt_type[y] == 1) ne_u++; else if (pt_type[y] == 2) no_u++; }
                                    __int128 ps_u = ps_o * (__int128)U_pts.size();
                                    __int128 pv_u = pv_o * (__int128)(ne_u + no_u);
                                    __int128 pt_u = pt_o * (__int128)(ne_u - no_u);
                                    double qe_u = 0.5 * ratio * (double)(pv_u - pt_u);
                                    double qo_u = 0.5 * ratio * (double)(pv_u + pt_u);
                                    double inv_ps = 1.0 / max(1.0, (double)ps_u);
                                    double wt_u[4] = {1.0, 1.0 + qe_u * inv_ps, 1.0 + qo_u * inv_ps, 1.0};
                                    auto new_f1 = polish_factor(f1_obj.pts, exp_pool, wt_u, use_23);
                                    int new_e1 = 0, new_o1 = 0;
                                    for (int x : new_f1) { if (pt_type[x] == 1) new_e1++; else if (pt_type[x] == 2) new_o1++; }
                                    __int128 dJ = ps_u * (__int128)((int)new_f1.size() - (int)f1_obj.s);
                                    __int128 dQ2 = pv_u * (__int128)((new_e1 + new_o1) - (f1_obj.cnt[1] + f1_obj.cnt[2]))
                                                 - pt_u * (__int128)((new_e1 - new_o1) - (f1_obj.cnt[1] - f1_obj.cnt[2]));
                                    double gain = (double)dJ + 0.5 * ratio * (double)dQ2;
                                    if (gain > min_gain_floor && gain > loc.gain) {
                                        unordered_set<int> u_set(U_pts.begin(), U_pts.end());
                                        vector<int> V_pts;
                                        for (int y : f2_obj.pts) if (!u_set.count(y)) V_pts.push_back(y);
                                        loc = {gain, rB, s2, U_pts, V_pts, move(new_f1), dJ, dQ2 / 2};
                                    }
                                }
                            }
                        }
                        #pragma omp critical
                        { if (loc.gain > global_best.gain) global_best = move(loc); }
                    }
                    if (global_best.rB < 0) break;
                    int rB = global_best.rB, s2 = global_best.s2;
                    vector<int> orig_row = bk.rows[rB];
                    int fU = bank.get_or_add(global_best.U_pts);
                    int fNew1 = bank.get_or_add(global_best.new_f1);
                    vector<int> row_u = orig_row; row_u[s2] = fU; row_u[s1] = fNew1;
                    if (!global_best.V_pts.empty()) {
                        bk.rows[rB][s2] = bank.get_or_add(global_best.V_pts);
                        bk.rows.push_back(move(row_u));
                    } else bk.rows[rB] = move(row_u);
                    bk_splits++; rnd_splits++; tot_s2++;
                }
            }
            if (rnd_splits == 0) break;
        }
        cout << "Pass 1  " << setw(16) << left << bk.name << right << " done in "
             << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - tb).count()
             << "s (" << bk_splits << " 2-splits, rows=" << bk.rows.size() << ")!\n" << flush;
    }

    // =========================================================================
    // PASS 1B: FULL-SLOT DIRECT 3-SLOT SIMULTANEOUS SPLITTING (HITTING s1=6,7,8 FIRST!)
    // =========================================================================
    cout << "\n=== PASS 1B: FULL-SLOT DIRECT 3-SLOT SIMULTANEOUS SPLITTING ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        auto tb = chrono::steady_clock::now();
        auto& bk = books[b];
        int W = bk.W;
        double ratio = bk.ratio;
        double min_gain_floor = max(1e-6, 1e-14 * (double)initJ[b]);
        int max_s3 = (W <= 7) ? 200 : ((W == 8) ? 300 : 300);
        int bk_s3 = 0;

        for (int s1_k = 0; s1_k < W && bk_s3 < max_s3; ++s1_k) {
            int s1 = (s1_k + s1_offset) % W;
            // Per-slot budget on W>=8 so EVERY slot (especially s1=6,7,8!) gets full coverage!
            int slot_cap = (W <= 7) ? max_s3 : 60;
            int slot_s3 = 0;
            while (bk_s3 < max_s3 && slot_s3 < slot_cap) {
                int nr = (int)bk.rows.size();
                auto blks_s1 = compute_slot_blockers(bk, bank, s1);
                struct Split3Cand { double gain; int rB, s2, s3; vector<int> U2, V2, U3, V3, new_f1; __int128 dJ, dQ; };
                Split3Cand global_best{-1.0, -1, -1, -1, {}, {}, {}, {}, {}, 0, 0};

                #pragma omp parallel
                {
                    Split3Cand loc{-1.0, -1, -1, -1, {}, {}, {}, {}, {}, 0, 0};
                    #pragma omp for schedule(dynamic, 16)
                    for (int rB = 0; rB < nr; ++rB) {
                        const auto& blk_rows = blks_s1[rB];
                        if (blk_rows.size() < 2) continue;
                        const auto& f1_obj = bank.facs[bk.rows[rB][s1]];
                        vector<vector<int>> part_on(W);
                        for (int j = 0; j < W; ++j) {
                            if (j == s1) continue;
                            const auto& fj = bank.facs[bk.rows[rB][j]];
                            if (fj.pts.size() < 2) continue;
                            for (int bi = 0; bi < (int)blk_rows.size(); ++bi)
                                if (!fj.mask.subset_of(bank.facs[bk.rows[blk_rows[bi]][j]].halo)) part_on[j].push_back(bi);
                        }
                        for (int s2 = 0; s2 < W; ++s2) {
                            if (s2 == s1 || part_on[s2].empty()) continue;
                            const auto& f2_obj = bank.facs[bk.rows[rB][s2]];
                            auto cand_U2 = extract_escape_subsets(bk, bank, rB, s2, blk_rows, part_on[s2], 3);
                            if (cand_U2.empty()) continue;
                            for (int s3 = s2 + 1; s3 < W; ++s3) {
                                if (s3 == s1 || part_on[s3].empty()) continue;
                                const auto& f3_obj = bank.facs[bk.rows[rB][s3]];
                                __int128 ps_o = 1, pv_o = 1, pt_o = 1;
                                for (int j = 0; j < W; ++j) {
                                    if (j == s1 || j == s2 || j == s3) continue;
                                    const auto& fc = bank.facs[bk.rows[rB][j]];
                                    ps_o *= fc.s; pv_o *= fc.v; pt_o *= fc.t;
                                }
                                for (const auto& U2 : cand_U2) {
                                    Bitset5 u2_mask; for (int y : U2) u2_mask.set(y);
                                    vector<int> rem_blks;
                                    for (int rA : blk_rows)
                                        if (u2_mask.intersects(bank.facs[bk.rows[rA][s2]].halo)) rem_blks.push_back(rA);
                                    if (rem_blks.empty()) continue;
                                    Bitset5 always_h; vector<int> p3_blks;
                                    for (int rA : rem_blks) {
                                        if (f3_obj.mask.subset_of(bank.facs[bk.rows[rA][s3]].halo))
                                            always_h.or_with(bank.facs[bk.rows[rA][s1]].halo);
                                        else p3_blks.push_back(rA);
                                    }
                                    if (p3_blks.empty()) continue;
                                    int np3 = (int)p3_blks.size(), sw3 = (np3 + 63) / 64;
                                    vector<uint64_t> full3(sw3, 0ULL);
                                    for (int bi = 0; bi < np3; ++bi) full3[bi >> 6] |= (1ULL << (bi & 63));
                                    map<vector<uint64_t>, vector<int>> sg3;
                                    for (int z : f3_obj.pts) {
                                        vector<uint64_t> sig(sw3, 0ULL);
                                        for (int bi = 0; bi < np3; ++bi)
                                            if (bank.facs[bk.rows[p3_blks[bi]][s3]].halo.test(z)) sig[bi >> 6] |= (1ULL << (bi & 63));
                                        sg3[sig].push_back(z);
                                    }
                                    int ne2 = 0, no2 = 0;
                                    for (int y : U2) { if (pt_type[y] == 1) ne2++; else if (pt_type[y] == 2) no2++; }
                                    __int128 ps_2 = ps_o * (__int128)U2.size(), pv_2 = pv_o * (__int128)(ne2 + no2), pt_2 = pt_o * (__int128)(ne2 - no2);
                                    for (const auto& kv3 : sg3) {
                                        if (kv3.first == full3) continue;
                                        const auto& U3 = kv3.second;
                                        Bitset5 exp_h = always_h;
                                        for (int bi = 0; bi < np3; ++bi)
                                            if ((kv3.first[bi >> 6] >> (bi & 63)) & 1ULL) exp_h.or_with(bank.facs[bk.rows[p3_blks[bi]][s1]].halo);
                                        Bitset5 exp_pool = UNIVERSE; exp_pool.and_not(exp_h);
                                        int ne3 = 0, no3 = 0;
                                        for (int z : U3) { if (pt_type[z] == 1) ne3++; else if (pt_type[z] == 2) no3++; }
                                        __int128 ps_u = ps_2 * (__int128)U3.size(), pv_u = pv_2 * (__int128)(ne3 + no3), pt_u = pt_2 * (__int128)(ne3 - no3);
                                        double qe_u = 0.5 * ratio * (double)(pv_u - pt_u), qo_u = 0.5 * ratio * (double)(pv_u + pt_u);
                                        double inv_ps = 1.0 / max(1.0, (double)ps_u);
                                        double wt_u[4] = {1.0, 1.0 + qe_u * inv_ps, 1.0 + qo_u * inv_ps, 1.0};
                                        auto new_f1 = polish_factor(f1_obj.pts, exp_pool, wt_u, W <= 7);
                                        int ne1 = 0, no1 = 0;
                                        for (int x : new_f1) { if (pt_type[x] == 1) ne1++; else if (pt_type[x] == 2) no1++; }
                                        __int128 dJ = ps_u * (__int128)((int)new_f1.size() - (int)f1_obj.s);
                                        __int128 dQ2 = pv_u * (__int128)((ne1 + no1) - (f1_obj.cnt[1] + f1_obj.cnt[2]))
                                                     - pt_u * (__int128)((ne1 - no1) - (f1_obj.cnt[1] - f1_obj.cnt[2]));
                                        double gain = (double)dJ + 0.5 * ratio * (double)dQ2;
                                        if (gain > min_gain_floor && gain > loc.gain) {
                                            unordered_set<int> s2s(U2.begin(), U2.end()), s3s(U3.begin(), U3.end());
                                            vector<int> V2, V3;
                                            for (int y : f2_obj.pts) if (!s2s.count(y)) V2.push_back(y);
                                            for (int z : f3_obj.pts) if (!s3s.count(z)) V3.push_back(z);
                                            loc = {gain, rB, s2, s3, U2, V2, U3, V3, move(new_f1), dJ, dQ2 / 2};
                                        }
                                    }
                                }
                            }
                        }
                    }
                    #pragma omp critical
                    { if (loc.gain > global_best.gain) global_best = move(loc); }
                }
                if (global_best.rB < 0) break;
                int rB = global_best.rB, s2 = global_best.s2, s3 = global_best.s3;
                vector<int> orig_row = bk.rows[rB];
                int old_f1 = (int)bank.facs[orig_row[s1]].s;
                int fU2 = bank.get_or_add(global_best.U2), fU3 = bank.get_or_add(global_best.U3), fNew1 = bank.get_or_add(global_best.new_f1);
                vector<int> r_u2u3 = orig_row; r_u2u3[s1] = fNew1; r_u2u3[s2] = fU2; r_u2u3[s3] = fU3;
                bk.rows[rB] = move(r_u2u3);
                if (!global_best.V3.empty()) { vector<int> r_uv = orig_row; r_uv[s2] = fU2; r_uv[s3] = bank.get_or_add(global_best.V3); bk.rows.push_back(move(r_uv)); }
                if (!global_best.V2.empty()) { vector<int> r_vf = orig_row; r_vf[s2] = bank.get_or_add(global_best.V2); bk.rows.push_back(move(r_vf)); }
                bk_s3++; slot_s3++; tot_s3++;
                if (bk_s3 <= 6 || bk_s3 % 30 == 0 || global_best.dJ > 0) {
                    cout << "  [3-SPLIT #" << setw(3) << bk_s3 << "] " << setw(16) << left << bk.name << right
                         << " s=(" << s1 << "," << s2 << "," << s3 << ") rB=" << rB
                         << " f1:" << old_f1 << "->" << global_best.new_f1.size()
                         << " dJ=" << (double)global_best.dJ << " dQ=" << (double)global_best.dQ << "\n" << flush;
                }
            }
        }
        cout << "Pass 1B " << setw(16) << left << bk.name << right << " done in "
             << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - tb).count()
             << "s (" << bk_s3 << " 3-splits, rows=" << bk.rows.size() << ")!\n" << flush;
    }

    // =========================================================================
    // PASS 1C: BRAND-NEW DIRECT 4-SLOT SIMULTANEOUS SPLITTING (`#349` GUARDED!)
    //   F2 x F3 x F4 = (U2 x U3 x U4) U (U2 x U3 x V4) U (U2 x V3 x F4) U (V2 x F3 x F4)
    // =========================================================================
    if (run_pass1c) {
        cout << "\n=== PASS 1C: BRAND-NEW DIRECT 4-SLOT SIMULTANEOUS SPLITTING (`#349` GUARDED!) ===\n" << flush;
        for (int b = 0; b < n_books; ++b) {
            auto tb = chrono::steady_clock::now();
            auto& bk = books[b];
            int W = bk.W;
            if (W < 4) continue;
            double ratio = bk.ratio;
            double min_gain_floor = max(1e-6, 1e-14 * (double)initJ[b]);
            int max_s4 = (W <= 6) ? 100 : ((W <= 8) ? 140 : 120);
            int bk_s4 = 0;

            for (int s1_k = 0; s1_k < W && bk_s4 < max_s4; ++s1_k) {
                int s1 = (s1_k + s1_offset) % W;
                int slot_cap4 = (W <= 7) ? 40 : 25;
                int slot_s4 = 0;
                while (bk_s4 < max_s4 && slot_s4 < slot_cap4) {
                    int nr = (int)bk.rows.size();
                    auto blks_s1 = compute_slot_blockers(bk, bank, s1);
                    struct Split4Cand {
                        double gain; int rB, s2, s3, s4;
                        vector<int> U2, V2, U3, V3, U4, V4, new_f1;
                        __int128 dJ, dQ;
                    };
                    Split4Cand global_best{-1.0, -1, -1, -1, -1, {}, {}, {}, {}, {}, {}, {}, 0, 0};

                    #pragma omp parallel
                    {
                        Split4Cand loc{-1.0, -1, -1, -1, -1, {}, {}, {}, {}, {}, {}, {}, 0, 0};
                        #pragma omp for schedule(dynamic, 16)
                        for (int rB = 0; rB < nr; ++rB) {
                            const auto& blk_rows = blks_s1[rB];
                            if (blk_rows.size() < 3) continue;
                            const auto& f1_obj = bank.facs[bk.rows[rB][s1]];
                            vector<vector<int>> part_on(W);
                            vector<int> pslots;
                            for (int j = 0; j < W; ++j) {
                                if (j == s1) continue;
                                const auto& fj = bank.facs[bk.rows[rB][j]];
                                if (fj.pts.size() < 2) continue;
                                for (int bi = 0; bi < (int)blk_rows.size(); ++bi)
                                    if (!fj.mask.subset_of(bank.facs[bk.rows[blk_rows[bi]][j]].halo)) part_on[j].push_back(bi);
                                if (!part_on[j].empty()) pslots.push_back(j);
                            }
                            if (pslots.size() < 3) continue;
                            // Keep top 4 partial slots on W>=8 for speed
                            if (W >= 8 && pslots.size() > 4) {
                                sort(pslots.begin(), pslots.end(), [&](int a, int b){ return part_on[a].size() > part_on[b].size(); });
                                pslots.resize(4);
                                sort(pslots.begin(), pslots.end());
                            }
                            int nps = (int)pslots.size();
                            int lim_u = (W <= 6) ? 3 : 2;
                            for (int a = 0; a < nps; ++a) {
                                int s2 = pslots[a];
                                const auto& f2_obj = bank.facs[bk.rows[rB][s2]];
                                auto cU2 = extract_escape_subsets(bk, bank, rB, s2, blk_rows, part_on[s2], lim_u);
                                if (cU2.empty()) continue;
                                for (const auto& U2 : cU2) {
                                    Bitset5 u2m; for (int y : U2) u2m.set(y);
                                    vector<int> rem2;
                                    for (int rA : blk_rows)
                                        if (u2m.intersects(bank.facs[bk.rows[rA][s2]].halo)) rem2.push_back(rA);
                                    if (rem2.size() < 2) continue;

                                    for (int c = a + 1; c < nps; ++c) {
                                        int s3 = pslots[c];
                                        const auto& f3_obj = bank.facs[bk.rows[rB][s3]];
                                        vector<int> p3_idx;
                                        for (int bi = 0; bi < (int)rem2.size(); ++bi)
                                            if (!f3_obj.mask.subset_of(bank.facs[bk.rows[rem2[bi]][s3]].halo)) p3_idx.push_back(bi);
                                        if (p3_idx.empty()) continue;
                                        auto cU3 = extract_escape_subsets(bk, bank, rB, s3, rem2, p3_idx, lim_u);
                                        for (const auto& U3 : cU3) {
                                            Bitset5 u3m; for (int y : U3) u3m.set(y);
                                            vector<int> rem3;
                                            for (int rA : rem2)
                                                if (u3m.intersects(bank.facs[bk.rows[rA][s3]].halo)) rem3.push_back(rA);
                                            if (rem3.empty()) continue;

                                            for (int e = c + 1; e < nps; ++e) {
                                                int s4 = pslots[e];
                                                const auto& f4_obj = bank.facs[bk.rows[rB][s4]];
                                                Bitset5 always_h; vector<int> p4_blks;
                                                for (int rA : rem3) {
                                                    if (f4_obj.mask.subset_of(bank.facs[bk.rows[rA][s4]].halo))
                                                        always_h.or_with(bank.facs[bk.rows[rA][s1]].halo);
                                                    else p4_blks.push_back(rA);
                                                }
                                                if (p4_blks.empty()) continue;

                                                int np4 = (int)p4_blks.size(), sw4 = (np4 + 63) / 64;
                                                vector<uint64_t> full4(sw4, 0ULL);
                                                for (int bi = 0; bi < np4; ++bi) full4[bi >> 6] |= (1ULL << (bi & 63));
                                                map<vector<uint64_t>, vector<int>> sg4;
                                                for (int z : f4_obj.pts) {
                                                    vector<uint64_t> sig(sw4, 0ULL);
                                                    for (int bi = 0; bi < np4; ++bi)
                                                        if (bank.facs[bk.rows[p4_blks[bi]][s4]].halo.test(z)) sig[bi >> 6] |= (1ULL << (bi & 63));
                                                    sg4[sig].push_back(z);
                                                }

                                                __int128 ps_o = 1, pv_o = 1, pt_o = 1;
                                                for (int j = 0; j < W; ++j) {
                                                    if (j == s1 || j == s2 || j == s3 || j == s4) continue;
                                                    const auto& fc = bank.facs[bk.rows[rB][j]];
                                                    ps_o *= fc.s; pv_o *= fc.v; pt_o *= fc.t;
                                                }
                                                int ne2=0,no2=0,ne3=0,no3=0;
                                                for (int y : U2) { if (pt_type[y]==1) ne2++; else if (pt_type[y]==2) no2++; }
                                                for (int y : U3) { if (pt_type[y]==1) ne3++; else if (pt_type[y]==2) no3++; }
                                                __int128 ps_23 = ps_o * (__int128)U2.size() * (__int128)U3.size();
                                                __int128 pv_23 = pv_o * (__int128)(ne2+no2) * (__int128)(ne3+no3);
                                                __int128 pt_23 = pt_o * (__int128)(ne2-no2) * (__int128)(ne3-no3);

                                                for (const auto& kv4 : sg4) {
                                                    if (kv4.first == full4) continue;
                                                    const auto& U4 = kv4.second;
                                                    if (U4.empty()) continue;
                                                    // `#349` guard: exclude ALL rem3 rows hitting U4 on s4 (plus always_h)!
                                                    Bitset5 exp_h = always_h;
                                                    for (int bi = 0; bi < np4; ++bi)
                                                        if ((kv4.first[bi >> 6] >> (bi & 63)) & 1ULL)
                                                            exp_h.or_with(bank.facs[bk.rows[p4_blks[bi]][s1]].halo);
                                                    Bitset5 exp_pool = UNIVERSE; exp_pool.and_not(exp_h);
                                                    int ne4=0, no4=0;
                                                    for (int z : U4) { if (pt_type[z]==1) ne4++; else if (pt_type[z]==2) no4++; }
                                                    __int128 ps_u = ps_23 * (__int128)U4.size();
                                                    __int128 pv_u = pv_23 * (__int128)(ne4+no4);
                                                    __int128 pt_u = pt_23 * (__int128)(ne4-no4);
                                                    double qe_u = 0.5 * ratio * (double)(pv_u - pt_u);
                                                    double qo_u = 0.5 * ratio * (double)(pv_u + pt_u);
                                                    double inv_ps = 1.0 / max(1.0, (double)ps_u);
                                                    double wt_u[4] = {1.0, 1.0 + qe_u * inv_ps, 1.0 + qo_u * inv_ps, 1.0};
                                                    auto new_f1 = polish_factor(f1_obj.pts, exp_pool, wt_u, W <= 6);
                                                    int ne1=0, no1=0;
                                                    for (int x : new_f1) { if (pt_type[x]==1) ne1++; else if (pt_type[x]==2) no1++; }
                                                    __int128 dJ = ps_u * (__int128)((int)new_f1.size() - (int)f1_obj.s);
                                                    __int128 dQ2 = pv_u * (__int128)((ne1+no1) - (f1_obj.cnt[1]+f1_obj.cnt[2]))
                                                                 - pt_u * (__int128)((ne1-no1) - (f1_obj.cnt[1]-f1_obj.cnt[2]));
                                                    double gain = (double)dJ + 0.5 * ratio * (double)dQ2;
                                                    if (gain > min_gain_floor && gain > loc.gain) {
                                                        unordered_set<int> s2s(U2.begin(), U2.end()), s3s(U3.begin(), U3.end()), s4s(U4.begin(), U4.end());
                                                        vector<int> V2, V3, V4;
                                                        for (int y : f2_obj.pts) if (!s2s.count(y)) V2.push_back(y);
                                                        for (int y : f3_obj.pts) if (!s3s.count(y)) V3.push_back(y);
                                                        for (int y : f4_obj.pts) if (!s4s.count(y)) V4.push_back(y);
                                                        loc = {gain, rB, s2, s3, s4, U2, V2, U3, V3, U4, V4, move(new_f1), dJ, dQ2 / 2};
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        #pragma omp critical
                        { if (loc.gain > global_best.gain) global_best = move(loc); }
                    }
                    if (global_best.rB < 0) break;
                    // Commit 4-slot split cleanly (`#349` guard: drop any empty V_k child!)
                    int rB = global_best.rB, s2 = global_best.s2, s3 = global_best.s3, s4 = global_best.s4;
                    vector<int> orig_row = bk.rows[rB];
                    int old_f1 = (int)bank.facs[orig_row[s1]].s;
                    int fU2 = bank.get_or_add(global_best.U2);
                    int fU3 = bank.get_or_add(global_best.U3);
                    int fU4 = bank.get_or_add(global_best.U4);
                    int fNew1 = bank.get_or_add(global_best.new_f1);

                    vector<int> r1 = orig_row; r1[s1] = fNew1; r1[s2] = fU2; r1[s3] = fU3; r1[s4] = fU4;
                    bk.rows[rB] = move(r1);
                    if (!global_best.V4.empty()) {
                        vector<int> r2 = orig_row; r2[s2] = fU2; r2[s3] = fU3; r2[s4] = bank.get_or_add(global_best.V4);
                        bk.rows.push_back(move(r2));
                    }
                    if (!global_best.V3.empty()) {
                        vector<int> r3 = orig_row; r3[s2] = fU2; r3[s3] = bank.get_or_add(global_best.V3);
                        bk.rows.push_back(move(r3));
                    }
                    if (!global_best.V2.empty()) {
                        vector<int> r4 = orig_row; r4[s2] = bank.get_or_add(global_best.V2);
                        bk.rows.push_back(move(r4));
                    }
                    bk_s4++; slot_s4++; tot_s4++;
                    if (bk_s4 <= 8 || bk_s4 % 15 == 0 || global_best.dJ > 0) {
                        cout << "  [4-SPLIT #" << setw(3) << bk_s4 << "] " << setw(16) << left << bk.name << right
                             << " s=(" << s1 << "," << s2 << "," << s3 << "," << s4 << ") rB=" << rB
                             << " f1:" << old_f1 << "->" << global_best.new_f1.size()
                             << " dJ=" << (double)global_best.dJ << " dQ=" << (double)global_best.dQ << "\n" << flush;
                    }
                }
            }
            cout << "Pass 1C " << setw(16) << left << bk.name << right << " done in "
                 << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - tb).count()
                 << "s (" << bk_s4 << " 4-splits, rows=" << bk.rows.size() << ")!\n" << flush;
        }
    }

    // =========================================================================
    // PASS 2A: 1-BLOCKER & BRAND-NEW 2-BLOCKER CROSS-SLOT BLOCKER SEVERING!
    // =========================================================================
    cout << "\n=== PASS 2A: 1-BLOCKER & 2-BLOCKER CROSS-SLOT BLOCKER SEVERING ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        auto tb = chrono::steady_clock::now();
        auto& bk = books[b];
        int W = bk.W;
        double ratio = bk.ratio;
        double min_gain_floor = max(1e-6, 1e-14 * (double)initJ[b]);
        int bk_x1 = 0, bk_x2 = 0;

        for (int s1 = 0; s1 < W && bk_x1 + bk_x2 < 200; ++s1) {
            while (bk_x1 + bk_x2 < 200) {
                int nr = (int)bk.rows.size();
                auto blks_s1 = compute_slot_blockers(bk, bank, s1);
                auto rp_s1 = compute_row_prods(bk, bank, s1);
                vector<vector<RowProd>> rp_all(W);
                vector<vector<unordered_map<int, Bitset5>>> sm_all(W);
                for (int s2 = 0; s2 < W; ++s2) {
                    if (s2 == s1) continue;
                    rp_all[s2] = compute_row_prods(bk, bank, s2);
                    auto blks_s2 = compute_slot_blockers(bk, bank, s2);
                    sm_all[s2].resize(nr);
                    #pragma omp parallel for schedule(dynamic, 32)
                    for (int rA = 0; rA < nr; ++rA) {
                        Bitset5 bh;
                        for (int r2 : blks_s2[rA]) bh.or_with(bank.facs[bk.rows[r2][s2]].halo);
                        Bitset5 pA = UNIVERSE; pA.and_not(bh);
                        const auto& ptsA = bank.facs[bk.rows[rA][s2]].pts;
                        int nA = (int)ptsA.size();
                        if (nA == 0 || pA.popcount() <= nA) continue;
                        vector<Bitset5> pref(nA + 1), suff(nA + 1);
                        for (int i = 0; i < nA; ++i) { pref[i + 1] = pref[i]; pref[i + 1].or_with(pt_halo[ptsA[i]]); }
                        for (int i = nA - 1; i >= 0; --i) { suff[i] = suff[i + 1]; suff[i].or_with(pt_halo[ptsA[i]]); }
                        for (int i = 0; i < nA; ++i) {
                            int y = ptsA[i];
                            Bitset5 lh = pref[i]; lh.or_with(suff[i + 1]);
                            Bitset5 alt = pA; alt.and_not(lh); alt.clear(y);
                            if (alt.any()) sm_all[s2][rA][y] = alt;
                        }
                    }
                }

                struct XSevCand {
                    double net_g; int n_sev; // 1 or 2
                    int rB; vector<int> new_f1_B;
                    int rA[2], sA[2]; vector<int> new_fA[2];
                };
                XSevCand global_best{-1.0, 0, -1, {}, {-1,-1}, {-1,-1}, {{},{}}};

                #pragma omp parallel
                {
                    XSevCand loc{-1.0, 0, -1, {}, {-1,-1}, {-1,-1}, {{},{}}};
                    #pragma omp for schedule(dynamic, 16)
                    for (int rB = 0; rB < nr; ++rB) {
                        const auto& bl = blks_s1[rB];
                        if (bl.empty()) continue;
                        const auto& f1_obj = bank.facs[bk.rows[rB][s1]];
                        double inv_psB = 1.0 / max(1.0, (double)rp_s1[rB].Ps);
                        double wt_B[4] = {1.0, 1.0 + rp_s1[rB].qe * inv_psB, 1.0 + rp_s1[rB].qo * inv_psB, 1.0};

                        int nb = (int)bl.size();
                        vector<Bitset5> ph(nb + 1), sh(nb + 1);
                        for (int i = 0; i < nb; ++i) { ph[i + 1] = ph[i]; ph[i + 1].or_with(bank.facs[bk.rows[bl[i]][s1]].halo); }
                        for (int i = nb - 1; i >= 0; --i) { sh[i] = sh[i + 1]; sh[i].or_with(bank.facs[bk.rows[bl[i]][s1]].halo); }

                        // Precompute cheapest cross-slot sever for each blocker i
                        struct SevInfo { int bi, rA, s2; double cost; vector<int> new_f2; bool is_slide; int slide_pt; };
                        vector<SevInfo> cheap_sevs;
                        for (int i = 0; i < nb; ++i) {
                            int rA = bl[i];
                            int bs2 = -1; double bcost = 1e300; vector<int> bf2; bool bsl = false; int bsp = -1;
                            for (int s2 = 0; s2 < W; ++s2) {
                                if (s2 == s1) continue;
                                const auto& fA2 = bank.facs[bk.rows[rA][s2]];
                                const auto& hB2 = bank.facs[bk.rows[rB][s2]].halo;
                                Bitset5 hit = fA2.mask; hit.and_with(hB2);
                                int kh = hit.popcount();
                                if (kh == 0 || kh > 2) continue;
                                auto hpts = hit.to_vec();
                                double qA2[4] = {0.0, rp_all[s2][rA].qe, rp_all[s2][rA].qo, 0.0};
                                if (kh == 1) {
                                    int y = hpts[0];
                                    auto it = sm_all[s2][rA].find(y);
                                    if (it != sm_all[s2][rA].end()) {
                                        Bitset5 alt = it->second; alt.and_not(hB2);
                                        if (alt.any()) {
                                            int byp = -1; double bq = -1e300;
                                            for (int yp : alt.to_vec()) if (qA2[pt_type[yp]] > bq) { bq = qA2[pt_type[yp]]; byp = yp; }
                                            double cost = qA2[pt_type[y]] - bq;
                                            if (cost < bcost) {
                                                bcost = cost; bs2 = s2; bsl = true; bsp = byp;
                                                bf2.clear(); for (int p : fA2.pts) if (p != y) bf2.push_back(p);
                                                bf2.push_back(byp);
                                            }
                                            continue;
                                        }
                                    }
                                }
                                double cost = 0.0;
                                for (int y : hpts) cost += (double)rp_all[s2][rA].Ps + qA2[pt_type[y]];
                                if (cost < bcost) {
                                    bcost = cost; bs2 = s2; bsl = false; bsp = -1;
                                    unordered_set<int> hs(hpts.begin(), hpts.end());
                                    bf2.clear(); for (int p : fA2.pts) if (!hs.count(p)) bf2.push_back(p);
                                }
                            }
                            if (bs2 >= 0) {
                                cheap_sevs.push_back({i, rA, bs2, bcost, move(bf2), bsl, bsp});
                                // 1-blocker cross-slot sever check
                                Bitset5 oh = ph[i]; oh.or_with(sh[i + 1]);
                                Bitset5 cf = UNIVERSE; cf.and_not(oh); cf.and_not(f1_obj.halo);
                                if (cf.any()) {
                                    Bitset5 ep = UNIVERSE; ep.and_not(oh);
                                    auto nf1 = polish_factor(f1_obj.pts, ep, wt_B, W <= 7);
                                    int ne1=0, no1=0;
                                    for (int x : nf1) { if (pt_type[x]==1) ne1++; else if (pt_type[x]==2) no1++; }
                                    __int128 dJB = rp_s1[rB].Ps * (__int128)((int)nf1.size() - (int)f1_obj.s);
                                    __int128 dQB2 = rp_s1[rB].Pv * (__int128)((ne1+no1) - (f1_obj.cnt[1]+f1_obj.cnt[2]))
                                                  - rp_s1[rB].Pt * (__int128)((ne1-no1) - (f1_obj.cnt[1]-f1_obj.cnt[2]));
                                    double ng = (double)dJB + 0.5 * ratio * (double)dQB2 - bcost;
                                    if (ng > min_gain_floor && ng > loc.net_g) {
                                        loc = {ng, 1, rB, move(nf1), {rA,-1}, {bs2,-1}, {cheap_sevs.back().new_f2, {}}};
                                    }
                                }
                            }
                        }

                        // 2-blocker simultaneous cross-slot sever (for up to 10 cheapest severable blockers!)
                        // Soundness guard: if BOTH are slides on the SAME slot s2 and rA1, rA2 collide on all other slots,
                        // enforce !is_adj(slide_pt1, slide_pt2)! (Evictions only shrink sets -> always conflict-free!)
                        int nc = min((int)cheap_sevs.size(), 10);
                        for (int a = 0; a < nc; ++a) {
                            for (int c = a + 1; c < nc; ++c) {
                                const auto& sa = cheap_sevs[a];
                                const auto& sc = cheap_sevs[c];
                                if (sa.rA == sc.rA) continue;
                                // Pairwise slide guard if same slot and both are slides
                                if (sa.is_slide && sc.is_slide && sa.s2 == sc.s2 && rows_collide_except(bk, bank, sa.rA, sc.rA, sa.s2)) {
                                    if (is_adj(sa.slide_pt, sc.slide_pt)) continue;
                                }
                                // Exclude all blockers EXCEPT sa.bi and sc.bi
                                Bitset5 oh = ph[sa.bi];
                                for (int k = sa.bi + 1; k < sc.bi; ++k) oh.or_with(bank.facs[bk.rows[bl[k]][s1]].halo);
                                oh.or_with(sh[sc.bi + 1]);
                                Bitset5 cf = UNIVERSE; cf.and_not(oh); cf.and_not(f1_obj.halo);
                                if (!cf.any()) continue;
                                Bitset5 ep = UNIVERSE; ep.and_not(oh);
                                auto nf1 = polish_factor(f1_obj.pts, ep, wt_B, false);
                                int ne1=0, no1=0;
                                for (int x : nf1) { if (pt_type[x]==1) ne1++; else if (pt_type[x]==2) no1++; }
                                __int128 dJB = rp_s1[rB].Ps * (__int128)((int)nf1.size() - (int)f1_obj.s);
                                __int128 dQB2 = rp_s1[rB].Pv * (__int128)((ne1+no1) - (f1_obj.cnt[1]+f1_obj.cnt[2]))
                                              - rp_s1[rB].Pt * (__int128)((ne1-no1) - (f1_obj.cnt[1]-f1_obj.cnt[2]));
                                double ng = (double)dJB + 0.5 * ratio * (double)dQB2 - sa.cost - sc.cost;
                                if (ng > min_gain_floor && ng > loc.net_g) {
                                    loc = {ng, 2, rB, move(nf1), {sa.rA, sc.rA}, {sa.s2, sc.s2}, {sa.new_f2, sc.new_f2}};
                                }
                            }
                        }
                    }
                    #pragma omp critical
                    { if (loc.net_g > global_best.net_g) global_best = move(loc); }
                }
                if (global_best.rB < 0) break;
                int rB = global_best.rB;
                bk.rows[rB][s1] = bank.get_or_add(global_best.new_f1_B);
                vector<uint8_t> del_row(bk.rows.size(), 0);
                for (int k = 0; k < global_best.n_sev; ++k) {
                    int rAk = global_best.rA[k], sAk = global_best.sA[k];
                    if (global_best.new_fA[k].empty()) del_row[rAk] = 1;
                    else bk.rows[rAk][sAk] = bank.get_or_add(global_best.new_fA[k]);
                }
                vector<vector<int>> next_r; next_r.reserve(bk.rows.size());
                for (size_t i = 0; i < bk.rows.size(); ++i) if (!del_row[i]) next_r.push_back(move(bk.rows[i]));
                bk.rows = move(next_r);
                if (global_best.n_sev == 1) { bk_x1++; tot_x1++; } else { bk_x2++; tot_x2++; }
            }
        }
        cout << "Pass 2A " << setw(16) << left << bk.name << right << " done in "
             << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - tb).count()
             << "s (1-xsev=" << bk_x1 << ", 2-xsev=" << bk_x2 << ", rows=" << bk.rows.size() << ")!\n" << flush;
    }

    // =========================================================================
    // PASS 2B: 1-, 2-, AND 3-BLOCKER SIMULTANEOUS HARD SLIDES (`#335` GUARD!)
    // =========================================================================
    cout << "\n=== PASS 2B: 1-, 2-, & 3-BLOCKER SIMULTANEOUS HARD SLIDES ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        auto tb = chrono::steady_clock::now();
        auto& bk = books[b];
        int W = bk.W;
        int bs1 = 0, bs2 = 0, bs3 = 0;
        for (int s = 0; s < W; ++s) {
            while (bs1 + bs2 + bs3 < 300) {
                int nr = (int)bk.rows.size();
                auto rp = compute_row_prods(bk, bank, s);
                auto blks = compute_slot_blockers(bk, bank, s);
                vector<uint8_t> is_sl(nr, 0);
                vector<unordered_map<int, Bitset5>> smap(nr);
                #pragma omp parallel for schedule(dynamic, 32)
                for (int rA = 0; rA < nr; ++rA) {
                    Bitset5 bh; for (int r2 : blks[rA]) bh.or_with(bank.facs[bk.rows[r2][s]].halo);
                    Bitset5 pA = UNIVERSE; pA.and_not(bh);
                    const auto& ptsA = bank.facs[bk.rows[rA][s]].pts; int nA = (int)ptsA.size();
                    if (nA == 0 || pA.popcount() <= nA) continue;
                    vector<Bitset5> pref(nA + 1), suff(nA + 1);
                    for (int i = 0; i < nA; ++i) { pref[i + 1] = pref[i]; pref[i + 1].or_with(pt_halo[ptsA[i]]); }
                    for (int i = nA - 1; i >= 0; --i) { suff[i] = suff[i + 1]; suff[i].or_with(pt_halo[ptsA[i]]); }
                    for (int i = 0; i < nA; ++i) {
                        int y = ptsA[i]; Bitset5 lh = pref[i]; lh.or_with(suff[i + 1]);
                        Bitset5 alt = pA; alt.and_not(lh); alt.clear(y);
                        if (alt.any()) { smap[rA][y] = alt; is_sl[rA] = 1; }
                    }
                }
                struct SlideCand { double net_g; int kind, rB, x_add, rA[3], y_old[3], y_new[3]; };
                SlideCand gb{-1.0, 0, -1, -1, {-1,-1,-1}, {-1,-1,-1}, {-1,-1,-1}};
                #pragma omp parallel
                {
                    SlideCand loc{-1.0, 0, -1, -1, {-1,-1,-1}, {-1,-1,-1}, {-1,-1,-1}};
                    #pragma omp for schedule(dynamic, 16)
                    for (int rB = 0; rB < nr; ++rB) {
                        vector<int> slb; Bitset5 fh = bank.facs[bk.rows[rB][s]].halo;
                        for (int rA : blks[rB]) { if (is_sl[rA]) slb.push_back(rA); else fh.or_with(bank.facs[bk.rows[rA][s]].halo); }
                        int ns = (int)slb.size(); if (ns == 0) continue;
                        double qB[4] = {0.0, rp[rB].qe, rp[rB].qo, 0.0};
                        for (int ia = 0; ia < ns; ++ia) {
                            int rA = slb[ia]; Bitset5 oh = fh;
                            for (int io = 0; io < ns; ++io) if (io != ia) oh.or_with(bank.facs[bk.rows[slb[io]][s]].halo);
                            Bitset5 cand = UNIVERSE; cand.and_not(oh); cand.and_with(bank.facs[bk.rows[rA][s]].halo);
                            if (!cand.any()) continue;
                            const auto& ma = bank.facs[bk.rows[rA][s]].mask; double qA[4] = {0.0, rp[rA].qe, rp[rA].qo, 0.0};
                            for (int x : cand.to_vec()) {
                                Bitset5 hit = pt_halo[x]; hit.and_with(ma); if (hit.popcount() != 1) continue;
                                int y = hit.to_vec()[0]; auto it = smap[rA].find(y); if (it == smap[rA].end()) continue;
                                Bitset5 af = it->second; af.and_not(pt_halo[x]); if (!af.any()) continue;
                                int byp = -1; double bq = -1e100;
                                for (int yp : af.to_vec()) if (qA[pt_type[yp]] > bq) { bq = qA[pt_type[yp]]; byp = yp; }
                                double ng = (double)rp[rB].Ps + qB[pt_type[x]] + (bq - qA[pt_type[y]]);
                                if (ng > 1e-6 && ng > loc.net_g) loc = {ng, 1, rB, x, {rA,-1,-1}, {y,-1,-1}, {byp,-1,-1}};
                            }
                        }
                        if (ns >= 2 && ns <= 16) {
                            for (int i1 = 0; i1 < ns; ++i1) for (int i2 = i1 + 1; i2 < ns; ++i2) {
                                int rA1 = slb[i1], rA2 = slb[i2]; Bitset5 oh = fh;
                                for (int io = 0; io < ns; ++io) if (io != i1 && io != i2) oh.or_with(bank.facs[bk.rows[slb[io]][s]].halo);
                                Bitset5 cand = UNIVERSE; cand.and_not(oh); cand.and_with(bank.facs[bk.rows[rA1][s]].halo); cand.and_with(bank.facs[bk.rows[rA2][s]].halo);
                                if (!cand.any()) continue;
                                const auto& m1 = bank.facs[bk.rows[rA1][s]].mask, &m2 = bank.facs[bk.rows[rA2][s]].mask;
                                double qA1[4] = {0.0, rp[rA1].qe, rp[rA1].qo, 0.0}, qA2[4] = {0.0, rp[rA2].qe, rp[rA2].qo, 0.0};
                                bool c12 = rows_collide_except(bk, bank, rA1, rA2, s);
                                for (int x : cand.to_vec()) {
                                    Bitset5 h1 = pt_halo[x]; h1.and_with(m1); if (h1.popcount() != 1) continue;
                                    Bitset5 h2 = pt_halo[x]; h2.and_with(m2); if (h2.popcount() != 1) continue;
                                    int y1 = h1.to_vec()[0], y2 = h2.to_vec()[0];
                                    auto it1 = smap[rA1].find(y1), it2 = smap[rA2].find(y2);
                                    if (it1 == smap[rA1].end() || it2 == smap[rA2].end()) continue;
                                    Bitset5 af1 = it1->second; af1.and_not(pt_halo[x]);
                                    Bitset5 af2 = it2->second; af2.and_not(pt_halo[x]);
                                    if (!af1.any() || !af2.any()) continue;
                                    int by1 = -1, by2 = -1; double bq = -1e100;
                                    for (int yp1 : af1.to_vec()) for (int yp2 : af2.to_vec()) {
                                        if (c12 && is_adj(yp1, yp2)) continue;
                                        double qv = qA1[pt_type[yp1]] + qA2[pt_type[yp2]];
                                        if (qv > bq) { bq = qv; by1 = yp1; by2 = yp2; }
                                    }
                                    if (by1 < 0) continue;
                                    double ng = (double)rp[rB].Ps + qB[pt_type[x]] + (qA1[pt_type[by1]] - qA1[pt_type[y1]]) + (qA2[pt_type[by2]] - qA2[pt_type[y2]]);
                                    if (ng > 1e-6 && ng > loc.net_g) loc = {ng, 2, rB, x, {rA1,rA2,-1}, {y1,y2,-1}, {by1,by2,-1}};
                                }
                            }
                        }
                        if (ns >= 3 && ns <= 12) {
                            for (int i1 = 0; i1 < ns; ++i1) for (int i2 = i1 + 1; i2 < ns; ++i2) {
                                Bitset5 h12 = bank.facs[bk.rows[slb[i1]][s]].halo; h12.and_with(bank.facs[bk.rows[slb[i2]][s]].halo); h12.and_not(fh);
                                if (!h12.any()) continue;
                                for (int i3 = i2 + 1; i3 < ns; ++i3) {
                                    int rA1 = slb[i1], rA2 = slb[i2], rA3 = slb[i3];
                                    Bitset5 cand = h12; cand.and_with(bank.facs[bk.rows[rA3][s]].halo); if (!cand.any()) continue;
                                    for (int io = 0; io < ns; ++io) if (io != i1 && io != i2 && io != i3) cand.and_not(bank.facs[bk.rows[slb[io]][s]].halo);
                                    if (!cand.any()) continue;
                                    const auto& m1 = bank.facs[bk.rows[rA1][s]].mask, &m2 = bank.facs[bk.rows[rA2][s]].mask, &m3 = bank.facs[bk.rows[rA3][s]].mask;
                                    double qA1[4] = {0.0, rp[rA1].qe, rp[rA1].qo, 0.0}, qA2[4] = {0.0, rp[rA2].qe, rp[rA2].qo, 0.0}, qA3[4] = {0.0, rp[rA3].qe, rp[rA3].qo, 0.0};
                                    bool c12 = rows_collide_except(bk, bank, rA1, rA2, s), c13 = rows_collide_except(bk, bank, rA1, rA3, s), c23 = rows_collide_except(bk, bank, rA2, rA3, s);
                                    for (int x : cand.to_vec()) {
                                        Bitset5 h1 = pt_halo[x]; h1.and_with(m1); if (h1.popcount() != 1) continue;
                                        Bitset5 h2 = pt_halo[x]; h2.and_with(m2); if (h2.popcount() != 1) continue;
                                        Bitset5 h3 = pt_halo[x]; h3.and_with(m3); if (h3.popcount() != 1) continue;
                                        int y1 = h1.to_vec()[0], y2 = h2.to_vec()[0], y3 = h3.to_vec()[0];
                                        auto it1 = smap[rA1].find(y1), it2 = smap[rA2].find(y2), it3 = smap[rA3].find(y3);
                                        if (it1 == smap[rA1].end() || it2 == smap[rA2].end() || it3 == smap[rA3].end()) continue;
                                        Bitset5 af1 = it1->second; af1.and_not(pt_halo[x]);
                                        Bitset5 af2 = it2->second; af2.and_not(pt_halo[x]);
                                        Bitset5 af3 = it3->second; af3.and_not(pt_halo[x]);
                                        if (!af1.any() || !af2.any() || !af3.any()) continue;
                                        auto v1 = af1.to_vec(), v2 = af2.to_vec(), v3 = af3.to_vec();
                                        auto sc = [&](vector<int>& v, double* qA){ if (v.size()>16) { sort(v.begin(), v.end(), [&](int a, int b){ return qA[pt_type[a]] > qA[pt_type[b]]; }); v.resize(16); } };
                                        sc(v1, qA1); sc(v2, qA2); sc(v3, qA3);
                                        int by1=-1, by2=-1, by3=-1; double bq = -1e100;
                                        for (int yp1 : v1) for (int yp2 : v2) {
                                            if (c12 && is_adj(yp1, yp2)) continue;
                                            for (int yp3 : v3) {
                                                if ((c13 && is_adj(yp1, yp3)) || (c23 && is_adj(yp2, yp3))) continue;
                                                double qv = qA1[pt_type[yp1]] + qA2[pt_type[yp2]] + qA3[pt_type[yp3]];
                                                if (qv > bq) { bq = qv; by1 = yp1; by2 = yp2; by3 = yp3; }
                                            }
                                        }
                                        if (by1 < 0) continue;
                                        double ng = (double)rp[rB].Ps + qB[pt_type[x]] + (qA1[pt_type[by1]] - qA1[pt_type[y1]]) + (qA2[pt_type[by2]] - qA2[pt_type[y2]]) + (qA3[pt_type[by3]] - qA3[pt_type[y3]]);
                                        if (ng > 1e-6 && ng > loc.net_g) loc = {ng, 3, rB, x, {rA1,rA2,rA3}, {y1,y2,y3}, {by1,by2,by3}};
                                    }
                                }
                            }
                        }
                    }
                    #pragma omp critical
                    { if (loc.net_g > gb.net_g) gb = loc; }
                }
                if (gb.rB < 0) break;
                vector<int> fbn = bank.facs[bk.rows[gb.rB][s]].pts; fbn.push_back(gb.x_add);
                bk.rows[gb.rB][s] = bank.get_or_add(fbn);
                for (int k = 0; k < gb.kind; ++k) {
                    vector<int> fak; for (int p : bank.facs[bk.rows[gb.rA[k]][s]].pts) if (p != gb.y_old[k]) fak.push_back(p);
                    fak.push_back(gb.y_new[k]); bk.rows[gb.rA[k]][s] = bank.get_or_add(fak);
                }
                if (gb.kind == 1) { bs1++; tot_sl1++; } else if (gb.kind == 2) { bs2++; tot_sl2++; } else { bs3++; tot_sl3++; }
            }
        }
        cout << "Pass 2B " << setw(16) << left << bk.name << right << " done in "
             << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - tb).count()
             << "s (1-blk=" << bs1 << ", 2-blk=" << bs2 << ", 3-blk=" << bs3 << ")!\n" << flush;
    }

    // =========================================================================
    // PASS 3: UNLIMITED SOFT-BLOCKER EVICTION CASCADE!
    // =========================================================================
    cout << "\n=== PASS 3: UNLIMITED SOFT-BLOCKER EVICTION CASCADE ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        auto tb = chrono::steady_clock::now();
        auto& bk = books[b]; int W = bk.W; int bk_casc = 0;
        double min_gain_floor = max(1e-6, 1e-14 * (double)initJ[b]);
        for (int s = 0; s < W; ++s) {
            while (bk_casc < 500) {
                int nr = (int)bk.rows.size();
                auto rp = compute_row_prods(bk, bank, s);
                auto blks = compute_slot_blockers(bk, bank, s);
                struct CascCand { double net_g; int rB; vector<int> x_adds; map<int, vector<int>> evm; };
                CascCand gb{-1.0, -1, {}, {}};
                #pragma omp parallel
                {
                    CascCand loc{-1.0, -1, {}, {}};
                    #pragma omp for schedule(dynamic, 16)
                    for (int rB = 0; rB < nr; ++rB) {
                        double cur_best = max(min_gain_floor, loc.net_g);
                        int fb = bk.rows[rB][s]; __int128 psB = rp[rB].Ps;
                        double qb[4] = {0.0, rp[rB].qe, rp[rB].qo, 0.0}; double wb_max = rp[rB].w_max;
                        Bitset5 hard_halo = bank.facs[fb].halo;
                        unordered_map<int, vector<int>> sbf;
                        for (int rA : blks[rB]) {
                            int fa = bk.rows[rA][s];
                            if ((double)(rp[rA].Ps - psB) + (rp[rA].q_min - rp[rB].q_max) >= -1e-9) hard_halo.or_with(bank.facs[fa].halo);
                            else sbf[fa].push_back(rA);
                        }
                        vector<int> soft_rows; unordered_map<int, vector<int>> kept_sbf;
                        for (auto& kv : sbf) {
                            __int128 sp = 0; double sq = 0.0;
                            for (int rA : kv.second) { sp += rp[rA].Ps; sq += rp[rA].q_min; }
                            if ((double)(sp - psB) + (sq - rp[rB].q_max) >= -1e-9) hard_halo.or_with(bank.facs[kv.first].halo);
                            else { for (int rA : kv.second) soft_rows.push_back(rA); kept_sbf[kv.first] = kv.second; }
                        }
                        Bitset5 spool = UNIVERSE; spool.and_not(hard_halo); if (!spool.any()) continue;
                        Bitset5 all_sh; for (const auto& kv : kept_sbf) all_sh.or_with(bank.facs[kv.first].halo);
                        Bitset5 pf = spool; pf.and_not(all_sh);
                        if (pf.any() && wb_max > cur_best) {
                            double wt_b[4] = {(double)psB, (double)psB + qb[1], (double)psB + qb[2], (double)psB};
                            auto ch = greedy_pack_mask(pf, wt_b); double tg = 0.0;
                            for (int x : ch) tg += (double)psB + qb[pt_type[x]];
                            if (tg > cur_best) { loc = {tg, rB, move(ch), {}}; cur_best = tg; }
                            continue;
                        }
                        if (soft_rows.empty()) continue;
                        for (const auto& kv : kept_sbf) {
                            int fa = kv.first; Bitset5 osh;
                            for (const auto& kv2 : kept_sbf) if (kv2.first != fa) osh.or_with(bank.facs[kv2.first].halo);
                            Bitset5 dm = bank.facs[fa].mask; dm.and_with(spool); dm.and_not(osh); if (!dm.any()) continue;
                            __int128 sp = 0; double sq[4] = {0,0,0,0};
                            for (int rA : kv.second) { sp += rp[rA].Ps; sq[1] += rp[rA].qe; sq[2] += rp[rA].qo; }
                            __int128 dju = psB - sp; vector<int> gps; __int128 tdj = 0; double tdq = 0.0;
                            for (int x : dm.to_vec()) {
                                int tx = pt_type[x]; double gx = (double)dju + (qb[tx] - sq[tx]);
                                if (gx > 1e-6) { gps.push_back(x); tdj += dju; tdq += (qb[tx] - sq[tx]); }
                            }
                            double tg = (double)tdj + tdq;
                            if (!gps.empty() && tg > cur_best) {
                                map<int, vector<int>> em; for (int rA : kv.second) em[rA] = gps;
                                loc = {tg, rB, move(gps), move(em)}; cur_best = tg;
                            }
                        }
                        if (wb_max <= cur_best) continue;
                        sort(soft_rows.begin(), soft_rows.end(), [&](int a, int b) { return rp[a].w_min > rp[b].w_min; });
                        for (int x : spool.to_vec()) {
                            double qx = qb[pt_type[x]]; if ((double)psB + qx <= cur_best) continue;
                            __int128 dji = psB; double dqf = qx; map<int, vector<int>> em; bool ab = false;
                            for (int rA : soft_rows) {
                                Bitset5 hit = pt_halo[x]; hit.and_with(bank.facs[bk.rows[rA][s]].mask); if (!hit.any()) continue;
                                auto hpts = hit.to_vec();
                                for (int y : hpts) { dji -= rp[rA].Ps; if (pt_type[y]==1) dqf -= rp[rA].qe; else if (pt_type[y]==2) dqf -= rp[rA].qo; }
                                if ((double)dji + dqf <= cur_best) { ab = true; break; }
                                em[rA] = move(hpts);
                            }
                            if (!ab) { double ng = (double)dji + dqf; if (ng > cur_best) { loc = {ng, rB, {x}, move(em)}; cur_best = ng; } }
                        }
                    }
                    #pragma omp critical
                    { if (loc.net_g > gb.net_g) gb = move(loc); }
                }
                if (gb.rB < 0) break;
                vector<int> fbn = bank.facs[bk.rows[gb.rB][s]].pts; fbn.insert(fbn.end(), gb.x_adds.begin(), gb.x_adds.end());
                bk.rows[gb.rB][s] = bank.get_or_add(fbn);
                vector<uint8_t> del_row(bk.rows.size(), 0);
                for (const auto& kv : gb.evm) {
                    unordered_set<int> rs(kv.second.begin(), kv.second.end()); vector<int> rem;
                    for (int p : bank.facs[bk.rows[kv.first][s]].pts) if (!rs.count(p)) rem.push_back(p);
                    if (rem.empty()) del_row[kv.first] = 1; else bk.rows[kv.first][s] = bank.get_or_add(rem);
                }
                vector<vector<int>> nr_vec; nr_vec.reserve(bk.rows.size());
                for (size_t i = 0; i < bk.rows.size(); ++i) if (!del_row[i]) nr_vec.push_back(move(bk.rows[i]));
                bk.rows = move(nr_vec);
                bk_casc++; tot_casc++;
            }
        }
        cout << "Pass 3  " << setw(16) << left << bk.name << right << " done in "
             << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - tb).count()
             << "s (" << bk_casc << " casc, rows=" << bk.rows.size() << ")!\n" << flush;
    }

    cout << "\n=== C++ FINAL SUMMARY (2s=" << tot_s2 << ", 3s=" << tot_s3 << ", 4s=" << tot_s4
         << ", x1=" << tot_x1 << ", x2=" << tot_x2 << ", sl=" << tot_sl1 << "/" << tot_sl2 << "/" << tot_sl3
         << ", casc=" << tot_casc << ") ===\n" << flush;
    for (int b = 0; b < n_books; ++b) {
        if (!verify_book_zero_conflicts(books[b], bank)) { cerr << "FATAL CONFLICT IN " << books[b].name << "!\n"; return 2; }
        __int128 curJ, curQ; eval_book_jq(books[b], bank, curJ, curQ);
        cout << "  [0-CONFLICT] " << setw(16) << left << books[b].name << right
             << " rows=" << setw(5) << books[b].rows.size()
             << " dJ=" << setprecision(6) << (double)(curJ - initJ[b])
             << " dQ=" << (double)(curQ - initQ[b]) << "\n";
    }

    unordered_map<int, int> remap; vector<int> used;
    for (const auto& bk : books) for (const auto& w : bk.rows) for (int f : w)
        if (!remap.count(f)) { remap[f] = (int)used.size(); used.push_back(f); }
    ofstream fout(out_path);
    fout << used.size() << "\n";
    for (int f : used) { fout << bank.facs[f].pts.size(); for (int x : bank.facs[f].pts) fout << " " << x; fout << "\n"; }
    fout << n_books << "\n";
    for (const auto& bk : books) {
        fout << bk.name << " " << bk.W << " " << bk.rows.size() << "\n";
        for (const auto& w : bk.rows) { for (int j = 0; j < bk.W; ++j) fout << (j ? " " : "") << remap[w[j]]; fout << "\n"; }
    }
    fout.close();
    cout << "Exported " << used.size() << " factors & " << n_books << " verified books in "
         << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << "s!\n" << flush;
    return 0;
}
