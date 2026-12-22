// Exact MRV (Minimum Remaining Values) + I_10-pair layer solver for IS(C_7^3).
// 100% sound (ZERO lossy pruning): enumerates every IS of size k up to D_7 x D_4 x Z_7^3 symmetry
// for all profiles having at least one adjacent pair s_t + s_{t+1} == 10 (100% of k>=32, 231/232 of k=31!).
// Also supports selftest (C_7^2 exact counts + orbits) and optional dump of unique 17-orbit vectors.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <set>
#include <thread>
#include <tuple>
#include <unordered_set>
#include <vector>

using namespace std;

static constexpr uint64_t ALL49 = (1ULL << 49) - 1ULL;
static constexpr int NO = 17;

uint64_t adj2[49];
uint64_t cadj2[49];
uint64_t k4_masks[49];
int orb3d_dz[4][49];
int diff2d[49][49];

// Precomputed I_10 tables
vector<uint64_t> all_i10;
vector<uint64_t> canon_i10;
vector<uint64_t> i10_by_vert[49]; // exactly 200 I_10s containing each vertex u!
bool g_record_uniq = false;

inline int popc(uint64_t x) { return __builtin_popcountll(x); }
inline int ctz(uint64_t x) { return __builtin_ctzll(x); }

void init_tables() {
    vector<tuple<int,int,int>> oc;
    for (int a = 0; a <= 3; ++a)
        for (int b = a; b <= 3; ++b)
            for (int c = b; c <= 3; ++c) {
                if (c <= 1 && !(a==0 && b==0 && c==0)) continue;
                oc.push_back({a, b, c});
            }
    auto get_oid = [&](int dx, int dy, int dz) -> int {
        int a = min(dx, 7 - dx), b = min(dy, 7 - dy), c = min(dz, 7 - dz);
        if (a > b) swap(a, b);
        if (b > c) swap(b, c);
        if (a > b) swap(a, b);
        if (c <= 1 && !(a==0 && b==0 && c==0)) return -1;
        for (int i = 0; i < NO; ++i)
            if (oc[i] == make_tuple(a, b, c)) return i;
        return -1;
    };
    for (int x = 0; x < 7; ++x) {
        for (int y = 0; y < 7; ++y) {
            int u = x * 7 + y;
            uint64_t m = 0, km = 0;
            for (int dx = -1; dx <= 1; ++dx)
                for (int dy = -1; dy <= 1; ++dy)
                    m |= (1ULL << (((x + dx + 7) % 7) * 7 + ((y + dy + 7) % 7)));
            cadj2[u] = m;
            adj2[u] = m & ~(1ULL << u);
            for (int dx = 0; dx <= 1; ++dx)
                for (int dy = 0; dy <= 1; ++dy)
                    km |= (1ULL << (((x + dx) % 7) * 7 + ((y + dy) % 7)));
            k4_masks[u] = km;
        }
    }
    for (int dx = 0; dx <= 3; ++dx)
        for (int d2 = 0; d2 < 49; ++d2)
            orb3d_dz[dx][d2] = get_oid(dx, d2 / 7, d2 % 7);
    for (int u = 0; u < 49; ++u) {
        int ux = u / 7, uy = u % 7;
        for (int v = 0; v < 49; ++v) {
            int dx = (v / 7 - ux + 7) % 7;
            int dy = (v % 7 - uy + 7) % 7;
            diff2d[u][v] = dx * 7 + dy;
        }
    }
}

inline uint64_t layer_cadj(uint64_t Z) {
    uint64_t m = 0;
    while (Z) { int u = ctz(Z); Z &= Z - 1; m |= cadj2[u]; }
    return m;
}

inline int ub_alpha_c7sq_tight(uint64_t U, int need) {
    int ub = 0;
    uint64_t rem = U;
    while (rem) {
        int u = ctz(rem);
        int x = u / 7, y = u % 7;
        uint64_t best = k4_masks[u];
        if (x == 6 || y == 6) {
            int bsz = popc(rem & best);
            int xm = (x + 6) % 7, ym = (y + 6) % 7;
            uint64_t c1 = k4_masks[xm * 7 + y]; int s1 = popc(rem & c1);
            if (s1 > bsz) { bsz = s1; best = c1; }
            uint64_t c2 = k4_masks[x * 7 + ym]; int s2 = popc(rem & c2);
            if (s2 > bsz) { bsz = s2; best = c2; }
            uint64_t c3 = k4_masks[xm * 7 + ym]; int s3 = popc(rem & c3);
            if (s3 > bsz) { bsz = s3; best = c3; }
        }
        rem &= ~best;
        if (++ub >= need) return ub;
    }
    return ub;
}

bool has_is_of_size(uint64_t U, int need) {
    if (need <= 0) return true;
    int pc = popc(U);
    if (pc < need) return false;
    if (need == 1) return true;
    if (need == 2) {
        uint64_t r = U;
        while (r) {
            int u = ctz(r); r ^= (1ULL << u);
            if (r & ~adj2[u]) return true;
        }
        return false;
    }
    if (ub_alpha_c7sq_tight(U, need) < need) return false;
    int u = ctz(U);
    if (has_is_of_size(U & ~cadj2[u], need - 1)) return true;
    return has_is_of_size(U & ~(1ULL << u), need);
}

uint64_t canon_mask_d4(uint64_t mask) {
    int xs[12], ys[12], m = 0;
    uint64_t tmp = mask;
    while (tmp) { int u = ctz(tmp); tmp &= tmp - 1; xs[m] = u / 7; ys[m] = u % 7; ++m; }
    uint64_t best = ~0ULL;
    for (int i = 0; i < m; ++i) {
        int x0 = xs[i], y0 = ys[i];
        for (int sw = 0; sw < 2; ++sw)
            for (int sx : {1, -1})
                for (int sy : {1, -1}) {
                    uint64_t cm = 0;
                    for (int j = 0; j < m; ++j) {
                        int dx = (xs[j] - x0 + 7) % 7, dy = (ys[j] - y0 + 7) % 7;
                        if (sw) swap(dx, dy);
                        cm |= (1ULL << (((sx * dx + 7) % 7) * 7 + ((sy * dy + 7) % 7)));
                    }
                    if (cm < best) best = cm;
                }
    }
    return best;
}

void enum_c7sq_all_k_containing0(uint64_t rem, int sz, array<uint64_t, 11>& cnt0) {
    cnt0[sz]++;
    while (rem) {
        int u = ctz(rem); uint64_t bit = 1ULL << u; rem ^= bit;
        enum_c7sq_all_k_containing0(rem & ~adj2[u], sz + 1, cnt0);
    }
}

void enum_c7sq_size_containing0(uint64_t rem, uint64_t cur, int sz, int target, vector<uint64_t>& out) {
    if (sz == target) { out.push_back(cur); return; }
    if (sz + popc(rem) < target) return;
    while (rem) {
        int u = ctz(rem); uint64_t bit = 1ULL << u; rem ^= bit;
        enum_c7sq_size_containing0(rem & ~adj2[u], cur | bit, sz + 1, target, out);
    }
}

void build_i10() {
    vector<uint64_t> i10_0;
    enum_c7sq_size_containing0(ALL49 & ~cadj2[0], 1ULL, 1, 10, i10_0);
    unordered_set<uint64_t> sa, sc;
    for (uint64_t m0 : i10_0) {
        sc.insert(canon_mask_d4(m0));
        int xs[10], ys[10], c = 0; uint64_t t = m0;
        while (t) { int u = ctz(t); t &= t - 1; xs[c] = u/7; ys[c] = u%7; ++c; }
        for (int sx = 0; sx < 7; ++sx)
            for (int sy = 0; sy < 7; ++sy) {
                uint64_t mt = 0;
                for (int i = 0; i < 10; ++i)
                    mt |= (1ULL << (((xs[i]+sx)%7)*7 + ((ys[i]+sy)%7)));
                sa.insert(mt);
            }
    }
    all_i10.assign(sa.begin(), sa.end()); sort(all_i10.begin(), all_i10.end());
    canon_i10.assign(sc.begin(), sc.end()); sort(canon_i10.begin(), canon_i10.end());
    for (int v = 0; v < 49; ++v) i10_by_vert[v].clear();
    for (uint64_t M : all_i10) {
        uint64_t t = M;
        while (t) { int v = ctz(t); t &= t - 1; i10_by_vert[v].push_back(M); }
    }
}

int run_selftest() {
    array<uint64_t, 11> cnt0{};
    enum_c7sq_all_k_containing0(ALL49 & ~cadj2[0], 1, cnt0);
    const uint64_t exp[11] = {0, 1, 40, 636, 5188, 23460, 59592, 82408, 56552, 14895, 200};
    for (int k = 1; k <= 10; ++k)
        if (cnt0[k] != exp[k]) { cerr << "FAIL k=" << k << "\n"; return 1; }
    build_i10();
    if (all_i10.size() != 980 || canon_i10.size() != 3) { cerr << "FAIL I10\n"; return 1; }
    if (has_is_of_size(ALL49, 11) || !has_is_of_size(ALL49, 10)) { cerr << "FAIL alpha\n"; return 1; }
    cout << "SELFTEST PASS: C_7^2 exact counts k=1..10 match, alpha=10, |all_I10|=980, |canon_I10|=3\n";
    return 0;
}

vector<array<int, 7>> get_d7_profiles(int k) {
    set<array<int, 7>> seen;
    array<int, 7> s{};
    auto dfs = [&](auto&& self, int i, int rem) -> void {
        if (i == 7) {
            if (rem == 0 && s[6] + s[0] <= 10) {
                array<int, 7> best = s;
                for (int r = 0; r < 7; ++r) {
                    array<int, 7> tr, rev;
                    for (int j = 0; j < 7; ++j) tr[j] = s[(r + j) % 7];
                    for (int j = 0; j < 7; ++j) rev[j] = tr[6 - j];
                    if (tr < best) best = tr;
                    if (rev < best) best = rev;
                }
                seen.insert(best);
            }
            return;
        }
        int hi = min(10 - (i > 0 ? s[i-1] : 0), rem);
        if (i == 6) hi = min(hi, 10 - s[0]);
        for (int v = 0; v <= hi; ++v) { s[i] = v; self(self, i + 1, rem - v); }
    };
    dfs(dfs, 0, k);
    return vector<array<int, 7>>(seen.begin(), seen.end());
}

array<int, 7> orient_profile_10(const array<int, 7>& p) {
    int best_sc = -1000000;
    array<int, 7> best = p;
    for (int rev = 0; rev < 2; ++rev) {
        for (int r = 0; r < 7; ++r) {
            array<int, 7> q;
            for (int j = 0; j < 7; ++j) q[j] = p[(r + (rev ? 6 - j : j)) % 7];
            if (q[0] + q[1] != 10) continue;
            // Best: (0,1) splits asymmetrically (smaller C(10, q[0])) AND neighbors (q[2], q[6]) are large/I_10-paired!
            int c10 = 1;
            for (int i = 0; i < min(q[0], 10 - q[0]); ++i) c10 = c10 * (10 - i) / (i + 1);
            int sc = (252 - c10) * 3;
            if (q[2] + q[3] == 10) sc += 150 + 25 * q[1] + 10 * q[2];
            if (q[5] + q[6] == 10) sc += 150 + 25 * q[0] + 10 * q[6];
            if (q[3] + q[4] == 10) sc += 40;
            if (q[4] + q[5] == 10) sc += 40;
            if (sc > best_sc) { best_sc = sc; best = q; }
        }
    }
    return best;
}

double a_pure[NO], a_w3w5[NO];
bool has_w3w5 = false;

struct Stats {
    uint64_t total_is = 0;
    double best_pure = -1e300;
    double best_w3w5 = -1e300;
    array<uint64_t, 7> best_pure_layers{};
    array<int, NO> best_pure_cnt{};
    array<int, NO> best_w3w5_cnt{};
    set<array<int, NO>> uniq_cnts;
    bool overflow_uniq = false;
    bool found_ce = false;
};

inline void eval_solution(const array<uint64_t, 7>& Z, int k, Stats& st) {
    int vx[40], vd[40], n = 0;
    for (int t = 0; t < 7; ++t) {
        uint64_t m = Z[t];
        while (m) { int u = ctz(m); m &= m - 1; vx[n] = t; vd[n] = u; ++n; }
    }
    array<int, NO> cnt{};
    cnt[0] = n;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            int dx = abs(vx[j] - vx[i]);
            if (dx > 3) dx = 7 - dx;
            int oid = orb3d_dz[dx][diff2d[vd[i]][vd[j]]];
            if (oid <= 0) {
                cerr << "FATAL CONFLICT inside enumerated IS!\n";
                exit(2);
            }
            cnt[oid] += 2;
        }
    }
    double vp = 0.0, vw = 0.0;
    for (int o = 0; o < NO; ++o) {
        vp += a_pure[o] * cnt[o];
        if (has_w3w5) vw += a_w3w5[o] * cnt[o];
    }
    st.total_is++;
    if (g_record_uniq) {
        if (st.uniq_cnts.size() < 200000) st.uniq_cnts.insert(cnt);
        else st.overflow_uniq = true;
    }
    if (vp > st.best_pure) { st.best_pure = vp; st.best_pure_layers = Z; st.best_pure_cnt = cnt; }
    if (has_w3w5 && vw > st.best_w3w5) { st.best_w3w5 = vw; st.best_w3w5_cnt = cnt; }
    if (vp > 1e-9 || (has_w3w5 && vw > 1e-9)) {
        st.found_ce = true;
        static mutex pm;
        lock_guard<mutex> lk(pm);
        cout << "!!! COUNTEREXAMPLE FOUND !!! k=" << k
             << " pure=" << setprecision(15) << vp << " w3w5=" << vw << "\nLAYERS:";
        for (int t = 0; t < 7; ++t) cout << " " << Z[t];
        cout << "\nCNT:";
        for (int o = 0; o < NO; ++o) cout << " " << cnt[o];
        cout << "\n" << flush;
    }
}

template<typename Fn>
void for_each_is_subset(uint64_t cand, int need, uint64_t cur, Fn&& fn) {
    if (need == 0) { fn(cur); return; }
    int pc = popc(cand);
    if (pc < need) return;
    if (pc == need) { fn(cur | cand); return; }
    int u = ctz(cand); uint64_t bit = 1ULL << u;
    for_each_is_subset(cand ^ bit, need - 1, cur | bit, fn);
    for_each_is_subset(cand & ~bit, need, cur, fn);
}

template<typename Fn>
void for_each_indep_in(uint64_t cand, int need, uint64_t cur, Fn&& fn) {
    if (need == 0) { fn(cur); return; }
    int pc = popc(cand);
    if (pc < need) return;
    if (need == 1) {
        uint64_t r = cand;
        while (r) { int u = ctz(r); uint64_t bit = 1ULL << u; r ^= bit; fn(cur | bit); }
        return;
    }
    if (ub_alpha_c7sq_tight(cand, need) < need) return;
    while (cand) {
        int u = ctz(cand); uint64_t bit = 1ULL << u; cand ^= bit;
        if (popc(cand) + 1 < need) break;
        for_each_indep_in(cand & ~adj2[u], need - 1, cur | bit, fn);
    }
}

// Fast upper bound on # of ways to choose independent set of size need from cand (rough heuristic for MRV!)
inline double est_branch_single(uint64_t cand, int need) {
    int m = popc(cand);
    if (need == 0) return 1.0;
    if (m < need) return 0.0;
    // C(m, need) roughly
    double r = 1.0;
    for (int i = 0; i < need; ++i) r = r * (m - i) / (i + 1);
    // Slight discount for denser subgraphs (more edges -> fewer ISs!)
    return r * (1.0 - 0.01 * min(40, max(0, m - need)));
}

// Unified exact MRV + I_10-pair recursive solver!
// Also checks an I_10-pair whenever BOTH t and t+1 are unassigned AND their pair sum == 10!
void solve_mrv(const array<int, 7>& q, int k, array<uint64_t, 7>& Z,
               array<uint64_t, 7>& free_m, int done_mask, Stats& st) {
    if (done_mask == 0x7F) {
        eval_solution(Z, k, st);
        return;
    }
    // 1. Check feasibility of every unassigned layer FIRST (fail-fast!)
    for (int t = 0; t < 7; ++t) {
        if (done_mask & (1 << t)) continue;
        int pc = popc(free_m[t]);
        if (pc < q[t]) return;
        if (q[t] >= 2 && ub_alpha_c7sq_tight(free_m[t], q[t]) < q[t]) return;
    }
    // Exact alpha check for very tight layers (saves huge subtrees!)
    for (int t = 0; t < 7; ++t) {
        if (done_mask & (1 << t)) continue;
        if (q[t] >= 3 && popc(free_m[t]) <= q[t] + 14) {
            if (!has_is_of_size(free_m[t], q[t])) return;
        }
    }

    // 1b. EXACT I_10-EXTENSION PROPAGATION!
    // If unassigned layer t has an ASSIGNED neighbor nb with q[t] + q[nb] == 10,
    // then Z[t] = M ^ Z[nb] for some M in all_i10 containing Z[nb] (AND matching BOTH assigned neighbors if both sum to 10!).
    // Pick the tightest such layer t immediately (often 0, 1, or 2 choices total -> 1000x speedup!!).
    int best_ext_t = -1;
    uint64_t best_ext_cands[200];
    int best_ext_cnt = 1000000;
    for (int t = 0; t < 7; ++t) {
        if (done_mask & (1 << t)) continue;
        int prev_t = (t + 6) % 7, next_t = (t + 1) % 7;
        bool p_ext = (done_mask & (1 << prev_t)) && (q[prev_t] + q[t] == 10) && (Z[prev_t] != 0);
        bool n_ext = (done_mask & (1 << next_t)) && (q[next_t] + q[t] == 10) && (Z[next_t] != 0);
        if (!p_ext && !n_ext) continue;
        // Anchor on whichever assigned neighbor is larger (fewest I_10 extensions!)
        int anchor = p_ext ? prev_t : next_t;
        if (p_ext && n_ext && q[next_t] > q[prev_t]) anchor = next_t;
        int other = (anchor == prev_t) ? next_t : prev_t;
        bool check_other = (p_ext && n_ext);
        uint64_t Z_anc = Z[anchor];
        uint64_t Z_oth = Z[other];
        uint64_t fm_t = free_m[t];
        int v0 = ctz(Z_anc);
        uint64_t cands[200];
        int cnt = 0;
        for (uint64_t M : i10_by_vert[v0]) {
            if ((M & Z_anc) != Z_anc) continue;
            uint64_t zt = M ^ Z_anc;
            if ((zt & ~fm_t) != 0) continue;
            if (check_other) {
                // Must also have Z[other] U zt in all_i10 (since zt != Z_oth is automatic? check disjoint & binary_search)
                if ((zt & Z_oth) != 0) continue;
                uint64_t m2 = zt | Z_oth;
                if (popc(m2) != 10 || !binary_search(all_i10.begin(), all_i10.end(), m2)) continue;
            }
            cands[cnt++] = zt;
            if (cnt >= best_ext_cnt) break;
        }
        if (cnt == 0) return; // EXACT UNSAT!
        if (cnt < best_ext_cnt) {
            best_ext_cnt = cnt;
            best_ext_t = t;
            for (int i = 0; i < cnt; ++i) best_ext_cands[i] = cands[i];
            if (cnt == 1) break; // forced move! propagate immediately!
        }
    }
    if (best_ext_t != -1) {
        int t = best_ext_t;
        int prev_t = (t + 6) % 7, next_t = (t + 1) % 7;
        uint64_t old_prev = free_m[prev_t], old_next = free_m[next_t];
        int nd = done_mask | (1 << t);
        for (int i = 0; i < best_ext_cnt; ++i) {
            uint64_t Zt = best_ext_cands[i];
            Z[t] = Zt;
            uint64_t nc = layer_cadj(Zt);
            if (!(nd & (1 << prev_t))) free_m[prev_t] = old_prev & ~nc;
            if (!(nd & (1 << next_t))) free_m[next_t] = old_next & ~nc;
            solve_mrv(q, k, Z, free_m, nd, st);
        }
        free_m[prev_t] = old_prev;
        free_m[next_t] = old_next;
        return;
    }

    // 2. Check if any unassigned single layer has tiny branching (e.g., BOTH neighbors done, or popc small!)
    int best_t = -1;
    double best_est = 1e300;
    for (int t = 0; t < 7; ++t) {
        if (done_mask & (1 << t)) continue;
        int pc = popc(free_m[t]);
        int nb_done = ((done_mask >> ((t + 6) % 7)) & 1) + ((done_mask >> ((t + 1) % 7)) & 1);
        double e = est_branch_single(free_m[t], q[t]);
        // Prioritize layers whose BOTH neighbors are done (instant check/collapse!)
        if (nb_done == 2) e *= 0.05;
        else if (nb_done == 1 && pc <= 25) e *= 0.5;
        if (e < best_est) { best_est = e; best_t = t; }
    }

    // 3. Also check if any unassigned I_10 pair (t, t+1) beats picking best_t!
    // Pre-pass: check exact existence of at least one valid M for constrained I_10 pairs
    // whenever best_est > 25.0 (instant fail-fast AND tightest branching!).
    int best_pair = -1;
    int best_pair_cnt = 1000000;
    if (best_est > 25.0) {
        for (int t = 0; t < 7; ++t) {
            int t1 = (t + 1) % 7;
            if ((done_mask & (1 << t)) || (done_mask & (1 << t1))) continue;
            if (q[t] + q[t1] != 10) continue;
            // Require at least one side to be constrained!
            if (free_m[t] == ALL49 && free_m[t1] == ALL49) continue;
            // Tighter: prefer pairs constrained on the LARGER side or BOTH sides
            uint64_t both_ok = free_m[t] | free_m[t1];
            uint64_t need_t = ~free_m[t1];
            uint64_t need_t1 = ~free_m[t];
            int cnt = 0;
            for (uint64_t M : all_i10) {
                if ((M & ~both_ok) != 0) continue;
                int ct = popc(M & need_t);
                int ct1 = popc(M & need_t1);
                if (ct <= q[t] && ct1 <= q[t1]) {
                    int rem_m = 10 - ct - ct1;
                    int rem_t = q[t] - ct;
                    int ways = 1;
                    for (int i = 0; i < min(rem_t, rem_m - rem_t); ++i)
                        ways = ways * (rem_m - i) / (i + 1);
                    cnt += ways;
                    if (cnt >= best_pair_cnt) break;
                }
            }
            if (cnt == 0) return; // EXACT UNSAT!!
            if (cnt < best_pair_cnt) { best_pair_cnt = cnt; best_pair = t; }
        }
    }

    // Decide: branch on I_10 pair if it's strictly better than best_t!
    if (best_pair != -1 && (double)best_pair_cnt < best_est * 3.0) {
        int t = best_pair, t1 = (best_pair + 1) % 7;
        int prev_t = (t + 6) % 7, next_t = (t1 + 1) % 7;
        uint64_t old_prev = free_m[prev_t], old_next = free_m[next_t];
        uint64_t both_ok = free_m[t] | free_m[t1];
        uint64_t need_t = ~free_m[t1];
        uint64_t need_t1 = ~free_m[t];
        int nd = done_mask | (1 << t) | (1 << t1);
        for (uint64_t M : all_i10) {
            if ((M & ~both_ok) != 0) continue;
            uint64_t must_t = M & need_t;
            uint64_t must_t1 = M & need_t1;
            int ct = popc(must_t), ct1 = popc(must_t1);
            if (ct > q[t] || ct1 > q[t1]) continue;
            uint64_t opt = M & ~(must_t | must_t1);
            for_each_is_subset(opt, q[t] - ct, must_t, [&](uint64_t Zt) {
                uint64_t Zt1 = M ^ Zt;
                Z[t] = Zt; Z[t1] = Zt1;
                if (!(nd & (1 << prev_t))) free_m[prev_t] = old_prev & ~layer_cadj(Zt);
                if (!(nd & (1 << next_t))) free_m[next_t] = old_next & ~layer_cadj(Zt1);
                solve_mrv(q, k, Z, free_m, nd, st);
            });
        }
        free_m[prev_t] = old_prev;
        free_m[next_t] = old_next;
        return;
    }

    // Branch on single layer best_t
    int t = best_t;
    int prev_t = (t + 6) % 7, next_t = (t + 1) % 7;
    uint64_t old_prev = free_m[prev_t], old_next = free_m[next_t];
    int nd = done_mask | (1 << t);
    for_each_indep_in(free_m[t], q[t], 0ULL, [&](uint64_t Zt) {
        Z[t] = Zt;
        uint64_t nc = layer_cadj(Zt);
        if (!(nd & (1 << prev_t))) free_m[prev_t] = old_prev & ~nc;
        if (!(nd & (1 << next_t))) free_m[next_t] = old_next & ~nc;
        solve_mrv(q, k, Z, free_m, nd, st);
    });
    free_m[prev_t] = old_prev;
    free_m[next_t] = old_next;
}

int run_enum_k(int k, int n_threads, const string& dump_path = "", int p_start = 0, int p_end = -1) {
    auto t0 = chrono::steady_clock::now();
    g_record_uniq = !dump_path.empty();
    build_i10();
    auto profs = get_d7_profiles(k);
    if (p_end < 0 || p_end > (int)profs.size()) p_end = (int)profs.size();
    cout << "=== EXACT MRV ENUMERATION k=" << k << " (profs [" << p_start << "," << p_end
         << ") of " << profs.size() << ", " << n_threads << " threads) ===\n" << flush;
    if (profs.empty()) {
        cout << "NO VALID PROFILES => EXACT 0 independent sets of size " << k << "!\n";
        return 0;
    }
    Stats agg;
    int n_skipped_no10 = 0;
    for (int pi = p_start; pi < p_end; ++pi) {
        auto tp0 = chrono::steady_clock::now();
        const auto& p = profs[pi];
        bool has10 = false;
        for (int i = 0; i < 7; ++i) if (p[i] + p[(i + 1) % 7] == 10) has10 = true;
        if (!has10) { ++n_skipped_no10; continue; }
        auto q = orient_profile_10(p);
        vector<pair<uint64_t, uint64_t>> tasks;
        for (uint64_t M01 : canon_i10) {
            for_each_is_subset(M01, q[0], 0ULL, [&](uint64_t Z0) {
                tasks.push_back({Z0, M01 ^ Z0});
            });
        }
        vector<Stats> tstats(n_threads);
        atomic<size_t> next_idx{0}, done_cnt{0};
        vector<thread> threads;
        for (int tid = 0; tid < n_threads; ++tid) {
            threads.emplace_back([&, tid]() {
                Stats& st = tstats[tid];
                array<uint64_t, 7> Z{};
                array<uint64_t, 7> fm{};
                while (true) {
                    size_t idx = next_idx.fetch_add(1);
                    if (idx >= tasks.size()) break;
                    Z[0] = tasks[idx].first;
                    Z[1] = tasks[idx].second;
                    fm.fill(ALL49);
                    fm[2] = ALL49 & ~layer_cadj(Z[1]);
                    fm[6] = ALL49 & ~layer_cadj(Z[0]);
                    solve_mrv(q, k, Z, fm, 0x03, st);
                    size_t dc = done_cnt.fetch_add(1) + 1;
                    if (dc % 150 == 0 && tasks.size() >= 300) {
                        double el = chrono::duration<double>(chrono::steady_clock::now() - tp0).count();
                        if (el >= 3.0) {
                            cout << "    (prof " << (pi+1) << " " << dc << "/" << tasks.size()
                                 << " el=" << fixed << setprecision(1) << el << "s tid" << tid << "_IS=" << st.total_is << ")\n" << flush;
                        }
                    }
                }
            });
        }
        for (auto& th : threads) th.join();
        uint64_t p_tot = 0;
        double p_best = -1e300;
        for (const auto& st : tstats) {
            p_tot += st.total_is;
            if (st.best_pure > p_best) p_best = st.best_pure;
            agg.total_is += st.total_is;
            if (st.found_ce) agg.found_ce = true;
            if (st.best_pure > agg.best_pure) {
                agg.best_pure = st.best_pure;
                agg.best_pure_layers = st.best_pure_layers;
                agg.best_pure_cnt = st.best_pure_cnt;
            }
            if (has_w3w5 && st.best_w3w5 > agg.best_w3w5) {
                agg.best_w3w5 = st.best_w3w5;
                agg.best_w3w5_cnt = st.best_w3w5_cnt;
            }
            if (st.overflow_uniq) agg.overflow_uniq = true;
            for (const auto& c : st.uniq_cnts) {
                if (agg.uniq_cnts.size() < 200000) agg.uniq_cnts.insert(c);
                else { agg.overflow_uniq = true; break; }
            }
        }
        double pdt = chrono::duration<double>(chrono::steady_clock::now() - tp0).count();
        cout << "  [prof " << (pi + 1) << "/" << profs.size() << "] q=(";
        for (int j = 0; j < 7; ++j) cout << q[j] << (j < 6 ? "," : "");
        cout << ") dt=" << fixed << setprecision(2) << pdt << "s IS=" << p_tot;
        if (p_tot > 0) cout << " max=" << setprecision(6) << p_best;
        cout << "\n" << flush;
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "Skipped profiles with n10==0: " << n_skipped_no10 << "\n";
    cout << "DONE k=" << k << " in " << fixed << setprecision(3) << dt << "s\n";
    cout << "  total_IS_enumerated=" << agg.total_is
         << "  unique_orbit_vecs=" << agg.uniq_cnts.size() << (agg.overflow_uniq ? "+" : "")
         << "  found_ce=" << (agg.found_ce ? "YES" : "NO") << "\n";
    if (agg.total_is > 0) {
        cout << "  EXACT_MAX_PURE = " << setprecision(15) << agg.best_pure << "\n";
        cout << "  BEST_PURE_CNT  =";
        for (int o = 0; o < NO; ++o) cout << " " << agg.best_pure_cnt[o];
        cout << "\n  BEST_PURE_LAY  =";
        for (int t = 0; t < 7; ++t) cout << " " << agg.best_pure_layers[t];
        cout << "\n";
        if (has_w3w5) {
            cout << "  EXACT_MAX_W3W5 = " << setprecision(15) << agg.best_w3w5 << "\n";
            cout << "  BEST_W3W5_CNT  =";
            for (int o = 0; o < NO; ++o) cout << " " << agg.best_w3w5_cnt[o];
            cout << "\n";
        }
    }
    if (!dump_path.empty()) {
        ofstream fout(dump_path);
        for (const auto& c : agg.uniq_cnts)
            for (int o = 0; o < NO; ++o) fout << c[o] << (o + 1 < NO ? ' ' : '\n');
        cout << "  Wrote " << agg.uniq_cnts.size() << " unique orbit vecs to " << dump_path << "\n";
    }
    return 0;
}

int main(int argc, char** argv) {
    init_tables();
    if (argc < 2) { cerr << "Usage: bnb_anew selftest | enum <k> [threads] [dump] [p_start] [p_end]\n"; return 1; }
    string mode = argv[1];
    if (mode == "selftest") return run_selftest();
    if (mode == "enum") {
        int k = (argc >= 3) ? atoi(argv[2]) : 33;
        int nt = (argc >= 4) ? atoi(argv[3]) : 8;
        string dp = (argc >= 5 && string(argv[4]) != "-") ? string(argv[4]) : "";
        int ps = (argc >= 6) ? atoi(argv[5]) : 0;
        int pe = (argc >= 7) ? atoi(argv[6]) : -1;
        for (int o = 0; o < NO; ++o) if (!(cin >> a_pure[o])) { cerr << "Need 17 floats\n"; return 1; }
        has_w3w5 = true;
        for (int o = 0; o < NO; ++o) if (!(cin >> a_w3w5[o])) { has_w3w5 = false; break; }
        return run_enum_k(k, nt, dp, ps, pe);
    }
    cerr << "Unknown mode\n";
    return 1;
}
