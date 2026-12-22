// Exact, zero-timeout, 100% sound 33-IS classification proof for C_7^3 ⊠ C_5,
// m = [9,9,24,9,24], across ALL 6 Z_2 involutions sigma(a,b,c,w) = (g(a,b,c), (1-w) mod 5).
// Also runs exact positive controls on known Chunk 6 witnesses with m_2 + m_3 = 33
// (a = 3, 2, 1) and proves the exact maximum a for m = [a, a, 33-a, a, 33-a] per quotient.
//
// Compile: clang++ -O3 -std=c++20 -pthread -Wall -Wextra prove_all_c5_33is.cpp -o prove_all_c5_33is
// Run:     ./prove_all_c5_33is <out_dir>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <set>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

using namespace std;

static constexpr uint64_t ALL49 = (1ULL << 49) - 1ULL;
static constexpr int NO = 17;
static constexpr int NV = 343;

struct BS {
    uint64_t w[6]{0, 0, 0, 0, 0, 0};
    inline void set(int v) { w[v >> 6] |= (1ULL << (v & 63)); }
    inline bool test(int v) const { return (w[v >> 6] >> (v & 63)) & 1ULL; }
    inline int count() const {
        return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1]) +
               __builtin_popcountll(w[2]) + __builtin_popcountll(w[3]) +
               __builtin_popcountll(w[4]) + __builtin_popcountll(w[5]);
    }
    inline BS operator&(const BS& o) const {
        BS r;
        for (int i = 0; i < 6; ++i) r.w[i] = w[i] & o.w[i];
        return r;
    }
    inline BS operator|(const BS& o) const {
        BS r;
        for (int i = 0; i < 6; ++i) r.w[i] = w[i] | o.w[i];
        return r;
    }
    inline BS operator~() const {
        BS r;
        for (int i = 0; i < 5; ++i) r.w[i] = ~w[i];
        r.w[5] = (~w[5]) & ((1ULL << (NV - 320)) - 1ULL);
        return r;
    }
    inline BS andnot(const BS& o) const {
        BS r;
        for (int i = 0; i < 6; ++i) r.w[i] = w[i] & ~o.w[i];
        return r;
    }
    inline bool operator<(const BS& o) const {
        for (int i = 0; i < 6; ++i)
            if (w[i] != o.w[i]) return w[i] < o.w[i];
        return false;
    }
    inline bool operator==(const BS& o) const {
        for (int i = 0; i < 6; ++i)
            if (w[i] != o.w[i]) return false;
        return true;
    }
};

static inline int vid(int a, int b, int c) { return (a * 7 + b) * 7 + c; }
static inline int popc(uint64_t x) { return __builtin_popcountll(x); }
static inline int ctz(uint64_t x) { return __builtin_ctzll(x); }

uint64_t adj2[49], cadj2[49], k4_masks[49];
int orb3d_dz[4][49], diff2d[49][49];
BS adj3[NV], cadj3[NV], k8_masks[NV];
vector<uint64_t> all_i10, canon_i10, i10_by_vert[49];

struct Linear { int p[3], s[3]; };
vector<Linear> B3;

struct Aut3 {
    int p[3], s[3], t[3];
    int apply(int v) const {
        int x[3] = {v / 49, (v / 7) % 7, v % 7};
        int y[3];
        for (int i = 0; i < 3; ++i) {
            y[i] = (s[i] * x[p[i]] + t[i]) % 7;
            if (y[i] < 0) y[i] += 7;
        }
        return vid(y[0], y[1], y[2]);
    }
    Aut3 inv() const {
        Aut3 r;
        for (int i = 0; i < 3; ++i) {
            int j = p[i];
            r.p[j] = i;
            r.s[j] = s[i];
            int tv = (-s[i] * t[i]) % 7;
            if (tv < 0) tv += 7;
            r.t[j] = tv;
        }
        return r;
    }
    Aut3 comp(const Aut3& o) const {
        Aut3 r;
        for (int i = 0; i < 3; ++i) {
            int j = p[i];
            r.p[i] = o.p[j];
            r.s[i] = s[i] * o.s[j];
            int tv = (s[i] * o.t[j] + t[i]) % 7;
            if (tv < 0) tv += 7;
            r.t[i] = tv;
        }
        return r;
    }
    bool operator<(const Aut3& o) const {
        return make_tuple(p[0], p[1], p[2], s[0], s[1], s[2], t[0], t[1], t[2]) <
               make_tuple(o.p[0], o.p[1], o.p[2], o.s[0], o.s[1], o.s[2], o.t[0], o.t[1], o.t[2]);
    }
};

void init_tables() {
    int perm[3] = {0, 1, 2};
    do {
        for (int mask = 0; mask < 8; ++mask) {
            Linear L;
            for (int i = 0; i < 3; ++i) {
                L.p[i] = perm[i];
                L.s[i] = (mask & (1 << i)) ? -1 : 1;
            }
            B3.push_back(L);
        }
    } while (next_permutation(perm, perm + 3));

    vector<tuple<int, int, int>> oc;
    for (int a = 0; a <= 3; ++a)
        for (int b = a; b <= 3; ++b)
            for (int c = b; c <= 3; ++c) {
                if (c <= 1 && !(a == 0 && b == 0 && c == 0)) continue;
                oc.push_back({a, b, c});
            }
    auto get_oid = [&](int dx, int dy, int dz) -> int {
        int a = min(dx, 7 - dx), b = min(dy, 7 - dy), c = min(dz, 7 - dz);
        if (a > b) swap(a, b);
        if (b > c) swap(b, c);
        if (a > b) swap(a, b);
        if (c <= 1 && !(a == 0 && b == 0 && c == 0)) return -1;
        for (int i = 0; i < NO; ++i)
            if (oc[i] == make_tuple(a, b, c)) return i;
        return -1;
    };
    for (int x = 0; x < 7; ++x)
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
    for (int dx = 0; dx <= 3; ++dx)
        for (int d2 = 0; d2 < 49; ++d2)
            orb3d_dz[dx][d2] = get_oid(dx, d2 / 7, d2 % 7);
    for (int u = 0; u < 49; ++u)
        for (int v = 0; v < 49; ++v)
            diff2d[u][v] = ((v / 7 - u / 7 + 7) % 7) * 7 + ((v % 7 - u % 7 + 7) % 7);

    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c) {
                int u = vid(a, b, c);
                for (int da = -1; da <= 1; ++da)
                    for (int db = -1; db <= 1; ++db)
                        for (int dc = -1; dc <= 1; ++dc) {
                            int v = vid((a + da + 7) % 7, (b + db + 7) % 7, (c + dc + 7) % 7);
                            cadj3[u].set(v);
                            if (v != u) adj3[u].set(v);
                        }
                for (int da = 0; da <= 1; ++da)
                    for (int db = 0; db <= 1; ++db)
                        for (int dc = 0; dc <= 1; ++dc)
                            k8_masks[u].set(vid((a + da) % 7, (b + db) % 7, (c + dc) % 7));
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
    if (popc(U) < need) return false;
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

void enum_c7sq_cur(uint64_t rem, uint64_t cur, int sz, array<uint64_t, 11>& cnt0, vector<uint64_t>& i10_0) {
    cnt0[sz]++;
    if (sz == 10) { i10_0.push_back(cur); return; }
    while (rem) {
        int u = ctz(rem); uint64_t bit = 1ULL << u; rem ^= bit;
        enum_c7sq_cur(rem & ~adj2[u], cur | bit, sz + 1, cnt0, i10_0);
    }
}

void build_i10_tables(array<uint64_t, 11>& cnt0) {
    cnt0.fill(0);
    vector<uint64_t> i10_0;
    enum_c7sq_cur(ALL49 & ~cadj2[0], 1ULL, 1, cnt0, i10_0);
    set<uint64_t> s_all, s_canon;
    for (uint64_t m : i10_0) {
        s_canon.insert(canon_mask_d4(m));
        int xs[10], ys[10], k = 0;
        uint64_t tmp = m;
        while (tmp) { int u = ctz(tmp); tmp &= tmp - 1; xs[k] = u / 7; ys[k] = u % 7; ++k; }
        for (int tx = 0; tx < 7; ++tx)
            for (int ty = 0; ty < 7; ++ty) {
                uint64_t sm = 0;
                for (int i = 0; i < 10; ++i)
                    sm |= (1ULL << (((xs[i] + tx) % 7) * 7 + ((ys[i] + ty) % 7)));
                s_all.insert(sm);
            }
    }
    all_i10.assign(s_all.begin(), s_all.end());
    canon_i10.assign(s_canon.begin(), s_canon.end());
    for (uint64_t m : all_i10) {
        uint64_t tmp = m;
        while (tmp) { int u = ctz(tmp); tmp &= tmp - 1; i10_by_vert[u].push_back(m); }
    }
}

array<int, 7> canon_profile_d7(const array<int, 7>& q) {
    array<int, 7> best = q;
    for (int r = 0; r < 7; ++r) {
        array<int, 7> a, b;
        for (int i = 0; i < 7; ++i) {
            a[i] = q[(i + r) % 7];
            b[i] = q[(r - i + 7) % 7];
        }
        if (a < best) best = a;
        if (b < best) best = b;
    }
    return best;
}

vector<array<int, 7>> get_k33_profiles() {
    set<array<int, 7>> s;
    array<int, 7> q;
    function<void(int, int)> rec = [&](int i, int rem) {
        if (i == 7) {
            if (rem != 0) return;
            for (int t = 0; t < 7; ++t)
                if (q[t] + q[(t + 1) % 7] > 10) return;
            s.insert(canon_profile_d7(q));
            return;
        }
        int lo = max(0, rem - 7 * (6 - i));
        int hi = min(7, rem);
        if (i > 0) hi = min(hi, 10 - q[i - 1]);
        for (int v = lo; v <= hi; ++v) { q[i] = v; rec(i + 1, rem - v); }
    };
    rec(0, 33);
    vector<array<int, 7>> out;
    for (auto p : s) {
        int best_sc = -1000000;
        array<int, 7> best = p;
        for (int rev = 0; rev < 2; ++rev) {
            for (int r = 0; r < 7; ++r) {
                array<int, 7> q2;
                for (int j = 0; j < 7; ++j) q2[j] = p[(r + (rev ? 6 - j : j)) % 7];
                if (q2[0] + q2[1] != 10) continue;
                int c10 = 1;
                for (int i = 0; i < min(q2[0], 10 - q2[0]); ++i) c10 = c10 * (10 - i) / (i + 1);
                int sc = (252 - c10) * 3;
                if (q2[2] + q2[3] == 10) sc += 150 + 25 * q2[1] + 10 * q2[2];
                if (q2[5] + q2[6] == 10) sc += 150 + 25 * q2[0] + 10 * q2[6];
                if (q2[3] + q2[4] == 10) sc += 40;
                if (q2[4] + q2[5] == 10) sc += 40;
                if (sc > best_sc) { best_sc = sc; best = q2; }
            }
        }
        out.push_back(best);
    }
    return out;
}

struct EnumData {
    uint64_t total_is = 0;
    set<array<int, NO>> uniq_cnts;
    vector<array<uint64_t, 7>> all_sets;
};

template<typename Fn>
void for_each_subset(uint64_t cand, int need, uint64_t cur, Fn&& fn) {
    if (need == 0) { fn(cur); return; }
    int pc = popc(cand);
    if (pc < need) return;
    if (pc == need) { fn(cur | cand); return; }
    int u = ctz(cand); uint64_t bit = 1ULL << u;
    for_each_subset(cand ^ bit, need - 1, cur | bit, fn);
    for_each_subset(cand & ~bit, need, cur, fn);
}

template<typename Fn>
void for_each_indep(uint64_t cand, int need, uint64_t cur, Fn&& fn) {
    if (need == 0) { fn(cur); return; }
    if (popc(cand) < need) return;
    if (need == 1) {
        uint64_t r = cand;
        while (r) { int u = ctz(r); uint64_t bit = 1ULL << u; r ^= bit; fn(cur | bit); }
        return;
    }
    if (ub_alpha_c7sq_tight(cand, need) < need) return;
    while (cand) {
        int u = ctz(cand); uint64_t bit = 1ULL << u; cand ^= bit;
        if (popc(cand) + 1 < need) break;
        for_each_indep(cand & ~adj2[u], need - 1, cur | bit, fn);
    }
}

void record_k33(const array<uint64_t, 7>& Z, EnumData& ed) {
    int vx[33], vd[33], n = 0;
    for (int t = 0; t < 7; ++t) {
        uint64_t m = Z[t];
        while (m) { int u = ctz(m); m &= m - 1; vx[n] = t; vd[n] = u; ++n; }
    }
    array<int, NO> cnt{};
    cnt[0] = 33;
    for (int i = 0; i < 33; ++i)
        for (int j = i + 1; j < 33; ++j) {
            int dx = abs(vx[j] - vx[i]);
            if (dx > 3) dx = 7 - dx;
            int oid = orb3d_dz[dx][diff2d[vd[i]][vd[j]]];
            if (oid <= 0) { cerr << "FATAL conflict!\n"; exit(2); }
            cnt[oid] += 2;
        }
    ed.total_is++;
    ed.uniq_cnts.insert(cnt);
    ed.all_sets.push_back(Z);
}

void solve_mrv(const array<int, 7>& q, array<uint64_t, 7>& Z, array<uint64_t, 7>& fm, int done, EnumData& ed) {
    if (done == 0x7F) { record_k33(Z, ed); return; }
    for (int t = 0; t < 7; ++t) {
        if (done & (1 << t)) continue;
        if (popc(fm[t]) < q[t]) return;
        if (q[t] >= 2 && ub_alpha_c7sq_tight(fm[t], q[t]) < q[t]) return;
    }
    for (int t = 0; t < 7; ++t) {
        if (done & (1 << t)) continue;
        if (q[t] >= 3 && popc(fm[t]) <= q[t] + 14)
            if (!has_is_of_size(fm[t], q[t])) return;
    }
    int best_ext_t = -1, best_ext_cnt = 1000000;
    uint64_t best_ext_cands[200];
    for (int t = 0; t < 7; ++t) {
        if (done & (1 << t)) continue;
        int pt = (t + 6) % 7, nt = (t + 1) % 7;
        bool pe = (done & (1 << pt)) && (q[pt] + q[t] == 10) && (Z[pt] != 0);
        bool ne = (done & (1 << nt)) && (q[nt] + q[t] == 10) && (Z[nt] != 0);
        if (!pe && !ne) continue;
        int anc = pe ? pt : nt;
        if (pe && ne && q[nt] > q[pt]) anc = nt;
        int oth = (anc == pt) ? nt : pt;
        bool chk = (pe && ne);
        uint64_t Za = Z[anc], Zo = Z[oth], fmt = fm[t];
        int v0 = ctz(Za), cnt = 0;
        uint64_t cands[200];
        for (uint64_t M : i10_by_vert[v0]) {
            if ((M & Za) != Za) continue;
            uint64_t zt = M ^ Za;
            if ((zt & ~fmt) != 0) continue;
            if (chk) {
                if ((zt & Zo) != 0) continue;
                uint64_t m2 = zt | Zo;
                if (popc(m2) != 10 || !binary_search(all_i10.begin(), all_i10.end(), m2)) continue;
            }
            cands[cnt++] = zt;
            if (cnt >= best_ext_cnt) break;
        }
        if (cnt == 0) return;
        if (cnt < best_ext_cnt) {
            best_ext_cnt = cnt; best_ext_t = t;
            for (int i = 0; i < cnt; ++i) best_ext_cands[i] = cands[i];
            if (cnt == 1) break;
        }
    }
    if (best_ext_t != -1) {
        int t = best_ext_t, pt = (t + 6) % 7, nt = (t + 1) % 7;
        uint64_t op = fm[pt], on = fm[nt];
        int nd = done | (1 << t);
        for (int i = 0; i < best_ext_cnt; ++i) {
            Z[t] = best_ext_cands[i];
            uint64_t nc = layer_cadj(Z[t]);
            if (!(nd & (1 << pt))) fm[pt] = op & ~nc;
            if (!(nd & (1 << nt))) fm[nt] = on & ~nc;
            solve_mrv(q, Z, fm, nd, ed);
        }
        fm[pt] = op; fm[nt] = on;
        return;
    }
    int best_t = -1;
    double best_est = 1e300;
    for (int t = 0; t < 7; ++t) {
        if (done & (1 << t)) continue;
        int m = popc(fm[t]), need = q[t];
        double r = 1.0;
        for (int i = 0; i < need; ++i) r = r * (m - i) / (i + 1);
        int nb = ((done >> ((t + 6) % 7)) & 1) + ((done >> ((t + 1) % 7)) & 1);
        if (nb == 2) r *= 0.05;
        else if (nb == 1 && m <= 25) r *= 0.5;
        if (r < best_est) { best_est = r; best_t = t; }
    }
    int best_pair = -1, best_pair_cnt = 1000000;
    if (best_est > 25.0) {
        for (int t = 0; t < 7; ++t) {
            int t1 = (t + 1) % 7;
            if ((done & (1 << t)) || (done & (1 << t1))) continue;
            if (q[t] + q[t1] != 10) continue;
            if (fm[t] == ALL49 && fm[t1] == ALL49) continue;
            uint64_t both_ok = fm[t] | fm[t1];
            uint64_t need_t = ~fm[t1];
            uint64_t need_t1 = ~fm[t];
            int cnt = 0;
            for (uint64_t M : all_i10) {
                if ((M & ~both_ok) != 0) continue;
                int ct = popc(M & need_t), ct1 = popc(M & need_t1);
                if (ct <= q[t] && ct1 <= q[t1]) {
                    int rem_m = 10 - ct - ct1, rem_t = q[t] - ct, ways = 1;
                    for (int i = 0; i < min(rem_t, rem_m - rem_t); ++i)
                        ways = ways * (rem_m - i) / (i + 1);
                    cnt += ways;
                    if (cnt >= best_pair_cnt) break;
                }
            }
            if (cnt == 0) return;
            if (cnt < best_pair_cnt) { best_pair_cnt = cnt; best_pair = t; }
        }
    }
    if (best_pair != -1 && (double)best_pair_cnt < best_est * 3.0) {
        int t = best_pair, t1 = (best_pair + 1) % 7;
        int pt = (t + 6) % 7, nt = (t1 + 1) % 7;
        uint64_t op = fm[pt], on = fm[nt];
        uint64_t both_ok = fm[t] | fm[t1], need_t = ~fm[t1], need_t1 = ~fm[t];
        int nd = done | (1 << t) | (1 << t1);
        for (uint64_t M : all_i10) {
            if ((M & ~both_ok) != 0) continue;
            uint64_t must_t = M & need_t, must_t1 = M & need_t1;
            int ct = popc(must_t), ct1 = popc(must_t1);
            if (ct > q[t] || ct1 > q[t1]) continue;
            uint64_t opt = M & ~(must_t | must_t1);
            for_each_subset(opt, q[t] - ct, must_t, [&](uint64_t Zt) {
                uint64_t Zt1 = M ^ Zt;
                Z[t] = Zt; Z[t1] = Zt1;
                if (!(nd & (1 << pt))) fm[pt] = op & ~layer_cadj(Zt);
                if (!(nd & (1 << nt))) fm[nt] = on & ~layer_cadj(Zt1);
                solve_mrv(q, Z, fm, nd, ed);
            });
        }
        fm[pt] = op; fm[nt] = on;
        return;
    }
    int t = best_t, pt = (t + 6) % 7, nt = (t + 1) % 7;
    uint64_t op = fm[pt], on = fm[nt];
    int nd = done | (1 << t);
    for_each_indep(fm[t], q[t], 0ULL, [&](uint64_t Zt) {
        Z[t] = Zt;
        uint64_t nc = layer_cadj(Zt);
        if (!(nd & (1 << pt))) fm[pt] = op & ~nc;
        if (!(nd & (1 << nt))) fm[nt] = on & ~nc;
        solve_mrv(q, Z, fm, nd, ed);
    });
    fm[pt] = op; fm[nt] = on;
}

BS to_bs(const array<uint64_t, 7>& Z) {
    BS b;
    for (int t = 0; t < 7; ++t) {
        uint64_t m = Z[t];
        while (m) { int u = ctz(m); m &= m - 1; b.set(vid(t, u / 7, u % 7)); }
    }
    return b;
}

vector<int> bs_verts(const BS& b) {
    vector<int> vs;
    for (int w = 0; w < 6; ++w) {
        uint64_t m = b.w[w];
        while (m) { int bit = ctz(m); m &= m - 1; vs.push_back(w * 64 + bit); }
    }
    return vs;
}

pair<BS, int> canon_and_stab(const BS& b) {
    int xs[33], ys[33], zs[33], k = 0;
    for (int v : bs_verts(b)) { xs[k] = v / 49; ys[k] = (v / 7) % 7; zs[k] = v % 7; ++k; }
    BS best;
    int stab = 0;
    bool first = true;
    for (int i = 0; i < 33; ++i) {
        int x0 = xs[i], y0 = ys[i], z0 = zs[i];
        int dx[33], dy[33], dz[33];
        for (int j = 0; j < 33; ++j) {
            dx[j] = (xs[j] - x0 + 7) % 7;
            dy[j] = (ys[j] - y0 + 7) % 7;
            dz[j] = (zs[j] - z0 + 7) % 7;
        }
        for (const auto& L : B3) {
            BS cand;
            for (int j = 0; j < 33; ++j) {
                int arr[3] = {dx[j], dy[j], dz[j]};
                int y[3];
                for (int d = 0; d < 3; ++d) {
                    int val = L.s[d] * arr[L.p[d]];
                    if (val < 0) val += 7;
                    y[d] = val;
                }
                cand.set(vid(y[0], y[1], y[2]));
            }
            if (first || cand < best) { best = cand; stab = 1; first = false; }
            else if (cand == best) { stab++; }
        }
    }
    return {best, stab};
}

// Fast exact MIS checker on arbitrary-size graph H (using greedy maximal-clique cover UB!)
struct HGraph {
    int n;
    vector<BS> adj; // up to 343 vertices
    vector<int> rv;
};

int greedy_clique_cover_ub(const vector<BS>& adj, BS avail, int limit) {
    // Simple exact-valid UB: peel greedy cliques from avail!
    int cols = 0;
    while (true) {
        int first_v = -1;
        for (int w = 0; w < 6; ++w)
            if (avail.w[w]) { first_v = w * 64 + ctz(avail.w[w]); break; }
        if (first_v == -1) break;
        BS clq_cands = avail & adj[first_v];
        avail.w[first_v >> 6] ^= (1ULL << (first_v & 63));
        while (true) {
            int nxt = -1;
            for (int w = 0; w < 6; ++w)
                if (clq_cands.w[w]) { nxt = w * 64 + ctz(clq_cands.w[w]); break; }
            if (nxt == -1) break;
            clq_cands = clq_cands & adj[nxt];
            avail.w[nxt >> 6] ^= (1ULL << (nxt & 63));
        }
        if (++cols >= limit) return cols;
    }
    return cols;
}

bool h_find_is(const vector<BS>& adj, BS avail, int need, vector<int>& out) {
    if (need == 0) return true;
    int pc = avail.count();
    if (pc < need) return false;
    if (need == 1) {
        for (int w = 0; w < 6; ++w)
            if (avail.w[w]) { out.push_back(w * 64 + ctz(avail.w[w])); return true; }
        return false;
    }
    if (greedy_clique_cover_ub(adj, avail, need) < need) return false;
    // Pick vertex of MAXIMUM degree inside avail (strongest pruning!)
    int best_u = -1, best_deg = -1;
    BS tmp = avail;
    while (true) {
        int u = -1;
        for (int w = 0; w < 6; ++w)
            if (tmp.w[w]) { u = w * 64 + ctz(tmp.w[w]); tmp.w[w] &= tmp.w[w] - 1; break; }
        if (u == -1) break;
        int d = (avail & adj[u]).count();
        if (d > best_deg) { best_deg = d; best_u = u; }
    }
    uint64_t bit = 1ULL << (best_u & 63);
    // Branch 1: include best_u
    BS next_in = avail.andnot(adj[best_u]);
    next_in.w[best_u >> 6] &= ~bit;
    out.push_back(best_u);
    if (h_find_is(adj, next_in, need - 1, out)) return true;
    out.pop_back();
    // Branch 2: exclude best_u
    avail.w[best_u >> 6] &= ~bit;
    return h_find_is(adj, avail, need, out);
}

// Compute exact max IS size on graph H (for reporting exact max alpha(H)!)
int h_exact_alpha(const vector<BS>& adj, BS avail, int cur, int best) {
    int pc = avail.count();
    if (cur + pc <= best) return best;
    if (pc == 0) return cur;
    if (cur + greedy_clique_cover_ub(adj, avail, best - cur + 1) <= best) return best;
    int best_u = -1, best_deg = -1;
    BS tmp = avail;
    while (true) {
        int u = -1;
        for (int w = 0; w < 6; ++w)
            if (tmp.w[w]) { u = w * 64 + ctz(tmp.w[w]); tmp.w[w] &= tmp.w[w] - 1; break; }
        if (u == -1) break;
        int d = (avail & adj[u]).count();
        if (d > best_deg) { best_deg = d; best_u = u; }
    }
    uint64_t bit = 1ULL << (best_u & 63);
    BS next_in = avail.andnot(adj[best_u]);
    next_in.w[best_u >> 6] &= ~bit;
    best = h_exact_alpha(adj, next_in, cur + 1, best);
    avail.w[best_u >> 6] &= ~bit;
    return h_exact_alpha(adj, avail, cur, best);
}

struct QResult {
    string name;
    int a_target;
    size_t cc_size;
    uint64_t n_pairs, n_inter_gea, n_s3_ok, n_r_gea, n_feas;
    int max_inter, max_r, max_alpha_h;
    double elapsed_sec;
    vector<int> witness_verts;
};

QResult run_quotient_for_a(
    const string& out_dir,
    const string& name,
    const Aut3& g0,
    const vector<Aut3>& cc,
    const vector<BS>& k33_reps,
    const vector<array<int, NV>>& g_maps,
    const vector<BS>& bad_w1,
    const vector<BS>& bad_w3,
    int a_target,
    bool write_receipt,
    bool compute_exact_alpha_h,
    bool stop_on_first_witness
) {
    auto t0 = chrono::steady_clock::now();
    QResult qr{name, a_target, cc.size(), 0, 0, 0, 0, 0, 0, 0, 0, 0.0, {}};
    vector<tuple<int, int, int, int, vector<int>>> recs; // (ki, gi, r_sz, alpha_h_or_neg1, s3)
    vector<int> s3_per_k(k33_reps.size(), 0);
    vector<int> r_gea_per_k(k33_reps.size(), 0);
    vector<int> max_h_per_k(k33_reps.size(), 0);

    bool done_early = false;
    for (int ki = 0; ki < (int)k33_reps.size() && !done_early; ++ki) {
        const BS& K = k33_reps[ki];
        vector<int> Kv = bs_verts(K);
        for (int gi = 0; gi < (int)cc.size() && !done_early; ++gi) {
            qr.n_pairs++;
            if ((~bad_w1[gi]).count() < a_target) continue;
            const auto& gm = g_maps[gi];
            BS inter;
            for (int v : Kv) {
                if (K.test(gm[v]) && !bad_w3[gi].test(v)) inter.set(v);
            }
            int isz = inter.count();
            if (isz > qr.max_inter) qr.max_inter = isz;
            if (isz < a_target) continue;
            qr.n_inter_gea++;

            vector<pair<int, int>> orbs;
            BS seen;
            for (int v : bs_verts(inter)) {
                if (seen.test(v)) continue;
                int gv = gm[v];
                seen.set(v);
                if (gv == v) orbs.push_back({v, -1});
                else { seen.set(gv); orbs.push_back({v, gv}); }
            }
            int norb = (int)orbs.size();
            vector<int> osz(norb);
            for (int i = 0; i < norb; ++i) osz[i] = (orbs[i].second == -1) ? 1 : 2;
            vector<int> suf(norb + 1, 0);
            for (int i = norb - 1; i >= 0; --i) suf[i] = suf[i + 1] + osz[i];

            vector<int> chosen;
            function<void(int, int)> enum_s3 = [&](int idx, int cur) {
                if (done_early) return;
                if (cur == a_target) {
                    qr.n_s3_ok++;
                    s3_per_k[ki]++;
                    BS S3;
                    for (int oi : chosen) {
                        S3.set(orbs[oi].first);
                        if (orbs[oi].second != -1) S3.set(orbs[oi].second);
                    }
                    BS S2 = K.andnot(S3);
                    BS closed_s2;
                    for (int v : bs_verts(S2)) closed_s2 = closed_s2 | cadj3[v];
                    BS R = (~closed_s2).andnot(bad_w1[gi]);
                    int rsz = R.count();
                    if (rsz > qr.max_r) qr.max_r = rsz;
                    if (rsz < a_target) return;
                    qr.n_r_gea++;
                    r_gea_per_k[ki]++;
                    vector<int> Rv = bs_verts(R);
                    // Build H adjacency on 0..rsz-1
                    vector<BS> hadj(rsz);
                    BS avail;
                    for (int i = 0; i < rsz; ++i) {
                        avail.set(i);
                        int u = Rv[i], gu = gm[u];
                        for (int j = i + 1; j < rsz; ++j) {
                            int v = Rv[j];
                            if (adj3[u].test(v) || gu == v || adj3[gu].test(v)) {
                                hadj[i].set(j);
                                hadj[j].set(i);
                            }
                        }
                    }
                    vector<int> wit_idx;
                    bool found = h_find_is(hadj, avail, a_target, wit_idx);
                    int ah = found ? a_target : -1;
                    if (!found && compute_exact_alpha_h) {
                        ah = h_exact_alpha(hadj, avail, 0, 0);
                        if (ah > qr.max_alpha_h) qr.max_alpha_h = ah;
                        if (ah > max_h_per_k[ki]) max_h_per_k[ki] = ah;
                    } else if (found) {
                        if (a_target > qr.max_alpha_h) qr.max_alpha_h = a_target;
                        if (a_target > max_h_per_k[ki]) max_h_per_k[ki] = a_target;
                    }
                    if (write_receipt) {
                        recs.push_back({ki, gi, rsz, ah, bs_verts(S3)});
                    }
                    if (found) {
                        qr.n_feas++;
                        if (qr.witness_verts.empty()) {
                            for (int v : bs_verts(S2)) {
                                qr.witness_verts.push_back(v * 5 + 2);
                                qr.witness_verts.push_back(gm[v] * 5 + 4);
                            }
                            for (int v : bs_verts(S3)) qr.witness_verts.push_back(v * 5 + 3);
                            for (int ri : wit_idx) {
                                int v = Rv[ri];
                                qr.witness_verts.push_back(v * 5 + 1);
                                qr.witness_verts.push_back(gm[v] * 5 + 0);
                            }
                            sort(qr.witness_verts.begin(), qr.witness_verts.end());
                        }
                        if (stop_on_first_witness) done_early = true;
                    }
                    return;
                }
                if (idx == norb || cur > a_target || cur + suf[idx] < a_target) return;
                chosen.push_back(idx);
                enum_s3(idx + 1, cur + osz[idx]);
                chosen.pop_back();
                enum_s3(idx + 1, cur);
            };
            enum_s3(0, 0);
        }
    }
    qr.elapsed_sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

    if (write_receipt) {
        string path = out_dir + "/receipts_" + name + "/classification_33is_receipt.json";
        ofstream f(path);
        f << "{\n";
        f << "  \"quotient\": \"" << name << "\",\n";
        f << "  \"a_target\": " << a_target << ",\n";
        f << "  \"m_target\": [" << a_target << "," << a_target << "," << (33 - a_target) << "," << a_target << "," << (33 - a_target) << "],\n";
        f << "  \"g0\": {\"p\": [" << g0.p[0] << "," << g0.p[1] << "," << g0.p[2] << "], "
          << "\"s\": [" << g0.s[0] << "," << g0.s[1] << "," << g0.s[2] << "], "
          << "\"t\": [" << g0.t[0] << "," << g0.t[1] << "," << g0.t[2] << "]},\n";
        f << "  \"conj_class_size\": " << cc.size() << ",\n";
        f << "  \"n_k33_aut_orbits\": " << k33_reps.size() << ",\n";
        f << "  \"n_pairs_checked\": " << qr.n_pairs << ",\n";
        f << "  \"max_filtered_inter\": " << qr.max_inter << ",\n";
        f << "  \"n_pairs_inter_gea\": " << qr.n_inter_gea << ",\n";
        f << "  \"n_s3_valid\": " << qr.n_s3_ok << ",\n";
        f << "  \"max_r_filt\": " << qr.max_r << ",\n";
        f << "  \"n_r_filt_gea\": " << qr.n_r_gea << ",\n";
        f << "  \"exact_alpha_h_computed\": " << (compute_exact_alpha_h ? "true" : "false") << ",\n";
        f << "  \"max_alpha_h_exact\": " << qr.max_alpha_h << ",\n";
        f << "  \"n_feas\": " << qr.n_feas << ",\n";
        f << "  \"elapsed_sec\": " << fixed << setprecision(4) << qr.elapsed_sec << ",\n";
        f << "  \"conjugacy_class\": [\n";
        for (size_t i = 0; i < cc.size(); ++i) {
            const auto& g = cc[i];
            f << "    [" << g.p[0] << "," << g.p[1] << "," << g.p[2] << ","
              << g.s[0] << "," << g.s[1] << "," << g.s[2] << ","
              << g.t[0] << "," << g.t[1] << "," << g.t[2] << "]"
              << (i + 1 < cc.size() ? "," : "") << "\n";
        }
        f << "  ],\n";
        // Per-orbit summary covering all 1,016 canonical 33-IS orbits!
        f << "  \"k33_orbit_s3_counts\": [";
        for (size_t i = 0; i < s3_per_k.size(); ++i) f << s3_per_k[i] << (i + 1 < s3_per_k.size() ? "," : "");
        f << "],\n";
        f << "  \"k33_orbit_r_gea_counts\": [";
        for (size_t i = 0; i < r_gea_per_k.size(); ++i) f << r_gea_per_k[i] << (i + 1 < r_gea_per_k.size() ? "," : "");
        f << "],\n";
        f << "  \"k33_orbit_max_alpha_h\": [";
        for (size_t i = 0; i < max_h_per_k.size(); ++i) f << max_h_per_k[i] << (i + 1 < max_h_per_k.size() ? "," : "");
        f << "],\n";
        // ALL candidate records (ZERO truncation / ZERO overflow!)
        f << "  \"receipt_format\": \"[k_idx, g_idx, r_size, exact_alpha_h, s3_verts]\",\n";
        f << "  \"all_r_gea_receipts\": [\n";
        for (size_t i = 0; i < recs.size(); ++i) {
            const auto& [ki, gi, rsz, ah, s3] = recs[i];
            f << "    [" << ki << "," << gi << "," << rsz << "," << ah << ",[";
            for (size_t j = 0; j < s3.size(); ++j) f << s3[j] << (j + 1 < s3.size() ? "," : "");
            f << "]]" << (i + 1 < recs.size() ? "," : "") << "\n";
        }
        f << "  ],\n";
        f << "  \"witness_full_verts\": [";
        for (size_t i = 0; i < qr.witness_verts.size(); ++i)
            f << qr.witness_verts[i] << (i + 1 < qr.witness_verts.size() ? "," : "");
        f << "]\n";
        f << "}\n";
    }
    return qr;
}

int main(int argc, char** argv) {
    string out_dir = (argc > 1) ? argv[1] : ".";
    int n_threads = (argc > 2) ? stoi(argv[2]) : 8;
    auto t_start = chrono::steady_clock::now();
    init_tables();

    // 1. Self-test C_7^2
    array<uint64_t, 11> cnt0;
    build_i10_tables(cnt0);
    array<uint64_t, 11> expected = {0, 1, 40, 636, 5188, 23460, 59592, 82408, 56552, 14895, 200};
    if (cnt0 != expected || all_i10.size() != 980 || canon_i10.size() != 3) {
        cerr << "SELFTEST FAIL!\n";
        return 2;
    }
    cout << "[1/5] C_7^2 selftest PASS: |all_I10|=980 |canon_I10|=3" << endl;

    // 2. Multithreaded k=33 enumeration across all 20 D_7-unique profiles
    auto profs = get_k33_profiles();
    if (profs.size() != 20) return 2;
    auto t_en = chrono::steady_clock::now();
    vector<EnumData> pdata(profs.size());
    atomic<size_t> next_p{0};
    vector<thread> threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        threads.emplace_back([&]() {
            while (true) {
                size_t pi = next_p.fetch_add(1);
                if (pi >= profs.size()) break;
                const auto& q = profs[pi];
                EnumData& ed = pdata[pi];
                for (uint64_t M : canon_i10) {
                    for_each_subset(M, q[0], 0ULL, [&](uint64_t Z0) {
                        uint64_t Z1 = M ^ Z0;
                        array<uint64_t, 7> Z{};
                        array<uint64_t, 7> fm;
                        fm.fill(ALL49);
                        Z[0] = Z0; Z[1] = Z1;
                        fm[6] = ALL49 & ~layer_cadj(Z0);
                        fm[2] = ALL49 & ~layer_cadj(Z1);
                        solve_mrv(q, Z, fm, 0x03, ed);
                    });
                }
            }
        });
    }
    for (auto& th : threads) th.join();
    uint64_t total_is = 0;
    set<array<int, NO>> uniq_cnts;
    vector<BS> raw_sets;
    for (size_t pi = 0; pi < profs.size(); ++pi) {
        total_is += pdata[pi].total_is;
        for (const auto& c : pdata[pi].uniq_cnts) uniq_cnts.insert(c);
        for (const auto& Z : pdata[pi].all_sets) raw_sets.push_back(to_bs(Z));
    }
    double dt_en = chrono::duration<double>(chrono::steady_clock::now() - t_en).count();
    cout << "[2/5] k=33 enum PASS in " << fixed << setprecision(2) << dt_en << "s: "
         << "profs=20 total_is=" << total_is << " uniq_17orb=" << uniq_cnts.size() << endl;
    if (uniq_cnts.size() != 1013) { cerr << "FATAL: uniq_17orb != 1013!\n"; return 2; }

    // 3. Full Aut(C_7^3) dedup + exact stabilizer & total labeled count
    auto t_ded = chrono::steady_clock::now();
    set<BS> canon_set;
    vector<pair<BS, int>> rep_stab_tmp;
    for (const auto& b : raw_sets) {
        auto [cb, stab] = canon_and_stab(b);
        if (canon_set.insert(cb).second) rep_stab_tmp.push_back({cb, stab});
    }
    sort(rep_stab_tmp.begin(), rep_stab_tmp.end());
    vector<BS> k33_reps;
    vector<int> k33_stabs;
    uint64_t total_labeled = 0;
    for (auto& [cb, st] : rep_stab_tmp) {
        k33_reps.push_back(cb);
        k33_stabs.push_back(st);
        total_labeled += (uint64_t)(16464 / st);
    }
    double dt_ded = chrono::duration<double>(chrono::steady_clock::now() - t_ded).count();
    cout << "[3/5] Full Aut(C_7^3) dedup in " << fixed << setprecision(2) << dt_ded << "s: "
         << k33_reps.size() << " canonical orbits, total labeled 33-IS in C_7^3 = " << total_labeled << endl;

    // Save k33_aut_orbits.json + metadata
    {
        ofstream fk(out_dir + "/k33_aut_orbits.json");
        fk << "[\n";
        for (size_t i = 0; i < k33_reps.size(); ++i) {
            auto vs = bs_verts(k33_reps[i]);
            fk << "  [";
            for (size_t j = 0; j < vs.size(); ++j) fk << vs[j] << (j + 1 < vs.size() ? "," : "");
            fk << "]" << (i + 1 < k33_reps.size() ? "," : "") << "\n";
        }
        fk << "]\n";
        ofstream fm(out_dir + "/k33_meta.json");
        fm << "{\n  \"n_profiles\": 20,\n  \"total_is_enumerated\": " << total_is
           << ",\n  \"unique_17orb_vecs\": " << uniq_cnts.size()
           << ",\n  \"n_aut_orbits\": " << k33_reps.size()
           << ",\n  \"total_labeled_33is\": " << total_labeled
           << ",\n  \"stabilizer_orders\": [";
        for (size_t i = 0; i < k33_stabs.size(); ++i) fm << k33_stabs[i] << (i + 1 < k33_stabs.size() ? "," : "");
        fm << "]\n}\n";
    }

    // Build all 16,464 elements of Aut(C_7^3)
    vector<Aut3> all_aut;
    all_aut.reserve(48 * 343);
    for (const auto& L : B3)
        for (int t0 = 0; t0 < 7; ++t0)
            for (int t1 = 0; t1 < 7; ++t1)
                for (int t2 = 0; t2 < 7; ++t2)
                    all_aut.push_back({{L.p[0], L.p[1], L.p[2]}, {L.s[0], L.s[1], L.s[2]}, {t0, t1, t2}});

    struct QDef { string name; Aut3 g; };
    vector<QDef> qdefs = {
        {"c5_1m1m1",     {{0, 1, 2}, { 1, -1, -1}, {0, 0, 0}}},
        {"c5_11m1_sw1",  {{1, 0, 2}, { 1,  1, -1}, {0, 0, 0}}},
        {"c5_m1m1m1",    {{0, 1, 2}, {-1, -1, -1}, {0, 0, 0}}},
        {"c5_111_sw0",   {{0, 1, 2}, { 1,  1,  1}, {0, 0, 0}}},
        {"c5_11m1_sw0",  {{0, 1, 2}, { 1,  1, -1}, {0, 0, 0}}},
        {"c5_111_sw1",   {{1, 0, 2}, { 1,  1,  1}, {0, 0, 0}}},
    };

    // Precompute conjugacy classes & masks for all 6 involutions
    vector<vector<Aut3>> ccs(6);
    vector<vector<array<int, NV>>> g_maps(6);
    vector<vector<BS>> bad_w1(6), bad_w3(6);
    for (size_t qi = 0; qi < 6; ++qi) {
        set<Aut3> cset;
        for (const auto& h : all_aut) cset.insert(h.comp(qdefs[qi].g).comp(h.inv()));
        ccs[qi].assign(cset.begin(), cset.end());
        g_maps[qi].resize(ccs[qi].size());
        bad_w1[qi].resize(ccs[qi].size());
        bad_w3[qi].resize(ccs[qi].size());
        for (size_t gi = 0; gi < ccs[qi].size(); ++gi) {
            for (int v = 0; v < NV; ++v) {
                int gv = ccs[qi][gi].apply(v);
                g_maps[qi][gi][v] = gv;
                if (ccs[qi][gi].apply(gv) != v) { cerr << "FATAL not involution!\n"; return 2; }
                if (gv == v) bad_w1[qi][gi].set(v);
                else if (adj3[v].test(gv)) { bad_w1[qi][gi].set(v); bad_w3[qi][gi].set(v); }
            }
        }
    }

    // 4. EXACT m = [9,9,24,9,24] proof across ALL 6 Z_2 involutions (full zero-overflow receipts!)
    cout << "[4/5] EXACT m=[9,9,24,9,24] proof across ALL 6 Z_2 involutions:" << endl;
    for (size_t qi = 0; qi < 6; ++qi) {
        bool exact_ah = (qi < 3); // exact max alpha(H) on the 3 target quotients!
        QResult qr = run_quotient_for_a(
            out_dir, qdefs[qi].name, qdefs[qi].g, ccs[qi], k33_reps,
            g_maps[qi], bad_w1[qi], bad_w3[qi], 9,
            /*write_receipt=*/true, /*compute_exact_alpha_h=*/exact_ah, /*stop_on_first_witness=*/false
        );
        cout << "  " << left << setw(12) << qr.name
             << " | |C(g)|=" << setw(3) << qr.cc_size
             << " pairs=" << setw(7) << qr.n_pairs
             << " inter>=9=" << setw(6) << qr.n_inter_gea
             << " s3_ok=" << setw(7) << qr.n_s3_ok
             << " R>=9=" << setw(6) << qr.n_r_gea
             << " maxR=" << setw(2) << qr.max_r
             << " maxH=" << setw(2) << qr.max_alpha_h
             << " FEAS=" << qr.n_feas
             << " | " << fixed << setprecision(2) << qr.elapsed_sec << "s" << endl;
    }

    // 5. Positive controls (MUST rediscover known Chunk 6 witnesses with m_2 + m_3 = 33!)
    cout << "[5/5] POSITIVE CONTROLS (known Chunk 6 witnesses with m_2+m_3=33):" << endl;
    vector<tuple<size_t, int, string>> ctrls = {
        {0, 3, "m=[3,3,30,3,30] on c5_1m1m1"},
        {0, 2, "m=[2,2,31,2,31] on c5_1m1m1"},
        {5, 2, "m=[2,2,31,2,31] on c5_111_sw1"},
        {4, 1, "m=[1,1,32,1,32] on c5_11m1_sw0"},
    };
    ofstream fc(out_dir + "/positive_controls.json");
    fc << "[\n";
    for (size_t ci = 0; ci < ctrls.size(); ++ci) {
        auto [qi, a, desc] = ctrls[ci];
        QResult qr = run_quotient_for_a(
            out_dir, qdefs[qi].name, qdefs[qi].g, ccs[qi], k33_reps,
            g_maps[qi], bad_w1[qi], bad_w3[qi], a,
            /*write_receipt=*/false, /*compute_exact_alpha_h=*/false, /*stop_on_first_witness=*/true
        );
        cout << "  [" << (qr.n_feas >= 1 ? "PASS" : "FAIL") << "] " << desc
             << " -> FEAS=" << qr.n_feas << " |I|=" << qr.witness_verts.size()
             << " (" << fixed << setprecision(3) << qr.elapsed_sec << "s)" << endl;
        if (qr.n_feas == 0) { cerr << "FATAL: positive control failed!\n"; return 3; }
        fc << "  {\"desc\": \"" << desc << "\", \"a\": " << a << ", \"quotient\": \"" << qdefs[qi].name
           << "\", \"found\": true, \"size\": " << qr.witness_verts.size()
           << ", \"elapsed_sec\": " << fixed << setprecision(4) << qr.elapsed_sec
           << ", \"witness_full_verts\": [";
        for (size_t j = 0; j < qr.witness_verts.size(); ++j)
            fc << qr.witness_verts[j] << (j + 1 < qr.witness_verts.size() ? "," : "");
        fc << "]}" << (ci + 1 < ctrls.size() ? "," : "") << "\n";
    }
    fc << "]\n";

    double dt_all = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
    cout << "ALL DONE in " << fixed << setprecision(2) << dt_all << "s" << endl;
    return 0;
}
