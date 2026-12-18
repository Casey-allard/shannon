// Exact 64.5M Automorphism Shared-S1 Scanner (the EXACT algebraic mechanism of baseR5!)
// For every pair (X, Y) of 367-crystals, finds ALL automorphisms g in D_7 wr S_5 maximizing
// |S1(X) intersect S1(g(Y))| (and also checks exact 2^m subset-orientation for zero-shadow b >= 8..15!).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <omp.h>
#include <set>
#include <string>
#include <vector>

static constexpr int N5 = 16807;
static constexpr int DEG = 242;
static constexpr double WAVE25 = 3.258839180620259;

static int g_nbr[N5][243];
static int g_adj[N5][DEG];
static uint8_t g_coords[N5][5];
static uint8_t g_sub7[7][7], g_add7[7][7];

inline int encode5(int c0, int c1, int c2, int c3, int c4) {
    return c0 * 2401 + c1 * 343 + c2 * 49 + c3 * 7 + c4;
}
inline int sub5(int a, int b) {
    const uint8_t *ca = g_coords[a], *cb = g_coords[b];
    return g_sub7[ca[0]][cb[0]] * 2401 + g_sub7[ca[1]][cb[1]] * 343 +
           g_sub7[ca[2]][cb[2]] * 49 + g_sub7[ca[3]][cb[3]] * 7 + g_sub7[ca[4]][cb[4]];
}
inline int add5(int a, int b) {
    const uint8_t *ca = g_coords[a], *cb = g_coords[b];
    return g_add7[ca[0]][cb[0]] * 2401 + g_add7[ca[1]][cb[1]] * 343 +
           g_add7[ca[2]][cb[2]] * 49 + g_add7[ca[3]][cb[3]] * 7 + g_add7[ca[4]][cb[4]];
}
inline bool is_close(int u, int v) {
    const uint8_t *cu = g_coords[u], *cv = g_coords[v];
    for (int i = 0; i < 5; ++i) {
        int d = g_sub7[cu[i]][cv[i]];
        if (d != 0 && d != 1 && d != 6) return false;
    }
    return true;
}

void init_graph() {
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) {
            g_sub7[i][j] = (uint8_t)((i - j + 7) % 7);
            g_add7[i][j] = (uint8_t)((i + j) % 7);
        }
    for (int v = 0; v < N5; ++v) {
        int t = v;
        for (int i = 4; i >= 0; --i) { g_coords[v][i] = (uint8_t)(t % 7); t /= 7; }
    }
    for (int v = 0; v < N5; ++v) {
        int cc = 0, co = 0;
        const uint8_t *c = g_coords[v];
        for (int d0 = -1; d0 <= 1; ++d0)
        for (int d1 = -1; d1 <= 1; ++d1)
        for (int d2 = -1; d2 <= 1; ++d2)
        for (int d3 = -1; d3 <= 1; ++d3)
        for (int d4 = -1; d4 <= 1; ++d4) {
            int u = encode5((c[0]+d0+7)%7, (c[1]+d1+7)%7, (c[2]+d2+7)%7, (c[3]+d3+7)%7, (c[4]+d4+7)%7);
            g_nbr[v][cc++] = u;
            if (u != v) g_adj[v][co++] = u;
        }
    }
}

std::vector<int> load_vec(const std::string &path) {
    std::ifstream in(path);
    std::vector<int> v; int x;
    while (in >> x) v.push_back(x);
    return v;
}

double eval_bpz_fast(int B, int N, int A, int D, int O, int H, int V) {
    if (B <= 0 || H <= 0 || V <= 0 || (N + A + D) <= 0) return 0.0;
    int b0 = std::max(H, V), b1 = std::min(H, V);
    double c2_10 = (double)B * B + (double)b0 * (2.0 * N + A + D) + (double)b1 * (A + D);
    double best = std::pow(c2_10, 0.1);
    struct W { double v[7]; };
    auto sig = [](const W &w) { return W{{w.v[0], w.v[1], w.v[3], w.v[2], w.v[4], w.v[6], w.v[5]}}; };
    auto norm = [](W &w) -> double {
        double m = 1e-300;
        for (int i = 0; i < 7; ++i) if (w.v[i] > m) m = w.v[i];
        for (int i = 0; i < 7; ++i) w.v[i] /= m;
        return std::log(m);
    };
    auto s2a = [&](const W &a, double la, const W &b, double lb, double &lout) {
        W r;
        r.v[0] = a.v[0]*b.v[0] + a.v[5]*b.v[3] + a.v[6]*b.v[2] + a.v[3]*b.v[6] + a.v[2]*b.v[5];
        r.v[1] = a.v[1]*b.v[1] + a.v[2]*b.v[2] + a.v[2]*b.v[3] + a.v[3]*b.v[2] + a.v[3]*b.v[3];
        r.v[2] = a.v[2]*b.v[1] + a.v[1]*b.v[3];
        r.v[3] = a.v[3]*b.v[1] + a.v[1]*b.v[2];
        r.v[4] = a.v[4]*b.v[1] + a.v[1]*b.v[4];
        r.v[5] = a.v[5]*b.v[1] + a.v[1]*b.v[6];
        r.v[6] = a.v[6]*b.v[1] + a.v[1]*b.v[5];
        lout = la + lb + norm(r); return r;
    };
    auto s3b = [&](const W &a, double la, const W &b, double lb, const W &c, double lc, double &lout) {
        W r;
        r.v[0] = a.v[0]*b.v[0]*c.v[0] + a.v[0]*b.v[5]*c.v[2] + a.v[1]*b.v[2]*c.v[6] + a.v[1]*b.v[3]*c.v[5]
               + a.v[1]*b.v[6]*c.v[3] + a.v[2]*b.v[0]*c.v[5] + a.v[2]*b.v[5]*c.v[1] + a.v[2]*b.v[5]*c.v[3]
               + a.v[3]*b.v[0]*c.v[6] + a.v[3]*b.v[6]*c.v[1] + a.v[3]*b.v[6]*c.v[3] + a.v[5]*b.v[1]*c.v[3]
               + a.v[5]*b.v[3]*c.v[1] + a.v[5]*b.v[3]*c.v[3] + a.v[6]*b.v[1]*c.v[2] + a.v[6]*b.v[2]*c.v[0]
               + a.v[6]*b.v[3]*c.v[2];
        r.v[1] = a.v[0]*b.v[6]*c.v[3] + a.v[1]*b.v[1]*c.v[1] + a.v[1]*b.v[6]*c.v[2] + a.v[2]*b.v[1]*c.v[5]
               + a.v[2]*b.v[3]*c.v[5] + a.v[2]*b.v[5]*c.v[1] + a.v[3]*b.v[1]*c.v[6] + a.v[3]*b.v[3]*c.v[5]
               + a.v[3]*b.v[5]*c.v[1] + a.v[5]*b.v[6]*c.v[3];
        r.v[2] = a.v[1]*b.v[0]*c.v[2] + a.v[1]*b.v[2]*c.v[1] + a.v[2]*b.v[0]*c.v[0] + a.v[2]*b.v[2]*c.v[6] + a.v[2]*b.v[5]*c.v[2];
        r.v[3] = a.v[1]*b.v[0]*c.v[3] + a.v[1]*b.v[3]*c.v[1] + a.v[3]*b.v[0]*c.v[0] + a.v[3]*b.v[2]*c.v[6] + a.v[3]*b.v[5]*c.v[2];
        r.v[4] = 0.0;
        r.v[5] = a.v[1]*b.v[1]*c.v[5] + a.v[1]*b.v[5]*c.v[1] + a.v[5]*b.v[1]*c.v[1] + a.v[5]*b.v[6]*c.v[6];
        r.v[6] = a.v[1]*b.v[1]*c.v[6] + a.v[1]*b.v[6]*c.v[1] + a.v[6]*b.v[1]*c.v[1] + a.v[6]*b.v[6]*c.v[6];
        lout = la + lb + lc + norm(r); return r;
    };
    auto eval_c2 = [&](const W &w, double lw) {
        double best_v = 0.0; W ws = sig(w); const W *arr[2] = {&w, &ws};
        for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
            const W &a = *arr[i], &b = *arr[j];
            double val = a.v[0]*b.v[0] + a.v[1]*b.v[6] + a.v[2]*b.v[5] + a.v[3]*b.v[6]
                       + a.v[5]*b.v[3] + a.v[6]*b.v[1] + a.v[6]*b.v[2];
            if (val > best_v) best_v = val;
        }
        return 2.0 * lw + std::log(best_v);
    };
    const int MAXK = 24;
    W pool[MAXK + 1]; double lpool[MAXK + 1];
    W w1{{(double)B, (double)N, (double)A, (double)D, (double)O, (double)H, (double)V}};
    pool[1] = w1; lpool[1] = norm(pool[1]);
    for (int k = 2; k <= MAXK; ++k) {
        double best_lc2 = -1e300; W best_w; double best_lw = 0.0;
        for (int i = 1; i <= k / 2; ++i) {
            int j = k - i; double lo;
            W w = s2a(pool[i], lpool[i], pool[j], lpool[j], lo);
            double lc2 = eval_c2(w, lo);
            if (lc2 > best_lc2) { best_lc2 = lc2; best_w = w; best_lw = lo; }
            W ws = s2a(sig(pool[i]), lpool[i], pool[j], lpool[j], lo);
            double lc2s = eval_c2(ws, lo);
            if (lc2s > best_lc2) { best_lc2 = lc2s; best_w = ws; best_lw = lo; }
        }
        for (int i = 1; i <= k / 3; ++i)
            for (int j = i; j <= (k - i) / 2; ++j) {
                int m = k - i - j; double lo;
                W w = s3b(pool[i], lpool[i], pool[j], lpool[j], pool[m], lpool[m], lo);
                double lc2 = eval_c2(w, lo);
                if (lc2 > best_lc2) { best_lc2 = lc2; best_w = w; best_lw = lo; }
            }
        pool[k] = best_w; lpool[k] = best_lw;
        double rate = std::exp(best_lc2 / (10.0 * k));
        if (rate > best) best = rate;
    }
    return best;
}

std::vector<std::pair<int,int>> get_s1_pairs(const std::vector<int> &S) {
    uint8_t inS[N5]={0}; uint16_t deg[N5]={0}; int bl[N5]; memset(bl, -1, sizeof(bl));
    for (int v : S) {
        inS[v] = 1;
        for (int k=0;k<DEG;++k) { int u = g_adj[v][k]; deg[u]++; bl[u] = v; }
    }
    std::vector<std::pair<int,int>> res;
    for (int u = 0; u < N5; ++u) if (!inS[u] && deg[u] == 1) res.push_back({bl[u], u});
    return res;
}

// Given X and I_W (with shared S1 vertices U = S1(X) intersect S1(I_W)), test ALL valid 2-side port partitions
// (O_H, O_V) subset U for exact zero-shadow against X!
struct PairBest { int max_b_sh0 = 0; double best_bpz = 0.0; int best_N = 0, best_A = 0, best_D = 0, best_sh = 999; };

PairBest evaluate_shared_s1(const std::vector<int> &X, const std::vector<int> &IW,
                            const std::vector<std::pair<int,int>> &shared_wo) {
    // shared_wo = list of (w in IW, o in S1(IW) & S1(X))
    int m = (int)shared_wo.size();
    if (m == 0) return {};
    // Precompute X-neighborhood bitmasks for every w and every o! (367 bits -> 6 uint64_t!)
    struct Mask { uint64_t a[6] = {0}; };
    auto mk = [&](int v) {
        Mask res;
        for (int xi = 0; xi < (int)X.size(); ++xi)
            if (is_close(v, X[xi])) res.a[xi >> 6] |= (1ULL << (xi & 63));
        return res;
    };
    auto m_or = [](const Mask &x, const Mask &y) {
        Mask r; for (int i=0;i<6;++i) r.a[i] = x.a[i] | y.a[i]; return r;
    };
    auto m_and_cnt = [](const Mask &x, const Mask &y) {
        int c = 0; for (int i=0;i<6;++i) c += __builtin_popcountll(x.a[i] & y.a[i]); return c;
    };
    auto m_cnt = [](const Mask &x) {
        int c = 0; for (int i=0;i<6;++i) c += __builtin_popcountll(x.a[i]); return c;
    };
    std::vector<Mask> mw(m), mo(m);
    for (int i = 0; i < m; ++i) { mw[i] = mk(shared_wo[i].first); mo[i] = mk(shared_wo[i].second); }
    // Conflict matrix on indices: i conflicts with j on SAME side if w_i == w_j OR is_close(o_i, o_j)
    uint32_t same_conf[32] = {0};
    for (int i = 0; i < m; ++i)
        for (int j = i + 1; j < m; ++j)
            if (shared_wo[i].first == shared_wo[j].first || is_close(shared_wo[i].second, shared_wo[j].second)) {
                same_conf[i] |= (1u << j); same_conf[j] |= (1u << i);
            }
    // Wait: if w_i == w_j, they ALSO cannot be on OPPOSITE sides unless we drop w_i from both!
    // Wait: if w_i == w_j and i in O_H, j in O_V, then I0 = (IW \ w_i) U {o_i}, I1 = (IW \ w_i) U {o_j} -> VALID (b counts w_i once!).
    // For simplicity, handle distinct-blocker ports first (and shared-blocker too via 3-way branch: 0=unused, 1=in O_H, 2=in O_V!)
    PairBest pb;
    // Branch and bound over 0=skip, 1=put i in O_H (so o_i in H, w_i in V), 2=put i in O_V (so o_i in V, w_i in H)!
    // Prune immediately when m_and_cnt(NH, NV) > 0 if we want sh==0 (or allow <= 1)!
    auto dfs = [&](auto &self, int idx, int bH, int bV, uint32_t maskH, uint32_t maskV,
                   const Mask &NH, const Mask &NV) -> void {
        int sh = m_and_cnt(NH, NV);
        if (sh > 0) return; // strictly zero shadow!
        int rem = m - idx;
        if (std::min(bH, bV) + rem < pb.max_b_sh0 && bH + bV + rem < pb.max_b_sh0) return;
        if (idx == m) {
            if (bH > 0 && bV > 0) {
                int b_eff = bH; // Wait: if distinct blockers, |H| = |O_H| + |W_V| = bH + bV?
                // CAREFUL! Let's compute exact |H| and |V|:
                // For every i in maskH: o_i in H, w_i in V (unless w_i is ALSO in maskV!).
                // For every j in maskV: o_j in V, w_j in H (unless w_j is ALSO in maskH!).
                // So |H| = |V| = number of distinct blockers used = b_tot!
                int nD = m_cnt(NH), nA = m_cnt(NV);
                int nN = (int)X.size() - nD - nA;
                int b_tot = bH + bV; // if no shared blocker
                // Check distinct blockers:
                std::set<int> bls;
                for (int k = 0; k < m; ++k) if (((maskH|maskV) >> k) & 1) bls.insert(shared_wo[k].first);
                int bsz = (int)bls.size();
                double rate = eval_bpz_fast((int)IW.size() - bsz, nN, nA, nD, bsz, bsz, bsz);
                if (bsz > pb.max_b_sh0 || (bsz == pb.max_b_sh0 && rate > pb.best_bpz)) {
                    pb.max_b_sh0 = bsz; pb.best_bpz = rate; pb.best_N = nN; pb.best_A = nA; pb.best_D = nD; pb.best_sh = 0;
                }
            }
            return;
        }
        // Try 1: put idx in O_H (only if no same_conf with maskH)
        if ((same_conf[idx] & maskH) == 0) {
            // Check if w_idx already in maskV's blockers
            bool dup_w = false;
            for (int k = 0; k < idx; ++k) if (((maskV >> k) & 1) && shared_wo[k].first == shared_wo[idx].first) dup_w = true;
            if (!dup_w)
                self(self, idx + 1, bH + 1, bV, maskH | (1u << idx), maskV, m_or(NH, mo[idx]), m_or(NV, mw[idx]));
        }
        // Try 2: put idx in O_V (only if no same_conf with maskV)
        if ((same_conf[idx] & maskV) == 0) {
            bool dup_w = false;
            for (int k = 0; k < idx; ++k) if (((maskH >> k) & 1) && shared_wo[k].first == shared_wo[idx].first) dup_w = true;
            if (!dup_w)
                self(self, idx + 1, bH, bV + 1, maskH, maskV | (1u << idx), m_or(NH, mw[idx]), m_or(NV, mo[idx]));
        }
        // Try 0: skip idx
        self(self, idx + 1, bH, bV, maskH, maskV, NH, NV);
    };
    Mask empty;
    dfs(dfs, 0, 0, 0, 0, 0, empty, empty);
    return pb;
}

void scan_pair(const std::string &nameX, const std::vector<int> &X,
               const std::string &nameY, const std::vector<int> &Y) {
    auto s1X_p = get_s1_pairs(X);
    auto s1Y_p = get_s1_pairs(Y);
    std::vector<int> s1X, s1Y;
    for (auto &p : s1X_p) s1X.push_back(p.second);
    for (auto &p : s1Y_p) s1Y.push_back(p.second);

    struct Hit { int ov, perm_idx, mask, t; };
    int global_max_ov = 0;
    std::vector<Hit> top_hits;

    // Enumerate all 3840 linear auts
    std::vector<std::array<int,5>> perms;
    std::array<int,5> p = {0,1,2,3,4};
    do { perms.push_back(p); } while (std::next_permutation(p.begin(), p.end()));

    #pragma omp parallel
    {
        int loc_max = 0;
        std::vector<Hit> loc_hits;
        uint8_t cnt[N5];
        #pragma omp for schedule(dynamic, 4)
        for (int pi = 0; pi < (int)perms.size(); ++pi) {
            for (int mask = 0; mask < 32; ++mask) {
                int sgn[5];
                for (int i = 0; i < 5; ++i) sgn[i] = ((mask >> i) & 1) ? 6 : 1;
                std::vector<int> ys; ys.reserve(s1Y.size());
                for (int u : s1Y) {
                    const uint8_t *c = g_coords[u];
                    ys.push_back(encode5((c[perms[pi][0]]*sgn[0])%7, (c[perms[pi][1]]*sgn[1])%7,
                                         (c[perms[pi][2]]*sgn[2])%7, (c[perms[pi][3]]*sgn[3])%7,
                                         (c[perms[pi][4]]*sgn[4])%7));
                }
                memset(cnt, 0, sizeof(cnt));
                for (int x : s1X) {
                    const uint8_t *cx = g_coords[x];
                    const uint8_t *r0=g_sub7[cx[0]], *r1=g_sub7[cx[1]], *r2=g_sub7[cx[2]], *r3=g_sub7[cx[3]], *r4=g_sub7[cx[4]];
                    for (int y : ys) {
                        const uint8_t *cy = g_coords[y];
                        cnt[r0[cy[0]]*2401 + r1[cy[1]]*343 + r2[cy[2]]*49 + r3[cy[3]]*7 + r4[cy[4]]]++;
                    }
                }
                for (int t = 0; t < N5; ++t) {
                    if (cnt[t] >= 7 && cnt[t] >= loc_max - 1) {
                        if (cnt[t] > loc_max) loc_max = cnt[t];
                        loc_hits.push_back({cnt[t], pi, mask, t});
                    }
                }
            }
        }
        #pragma omp critical
        {
            if (loc_max > global_max_ov) global_max_ov = loc_max;
            for (auto &h : loc_hits) top_hits.push_back(h);
        }
    }
    // Filter top_hits to ov >= max(7, global_max_ov - 2)
    std::vector<Hit> filt;
    for (auto &h : top_hits) if (h.ov >= std::max(7, global_max_ov - 1)) filt.push_back(h);
    std::sort(filt.begin(), filt.end(), [](const Hit &a, const Hit &b){ return a.ov > b.ov; });
    printf("[%s x %s] |S1(X)|=%zu |S1(Y)|=%zu | MAX |S1(X) & S1(g(Y))| = %d (found %zu hits with ov>=%d)\n",
           nameX.c_str(), nameY.c_str(), s1X.size(), s1Y.size(), global_max_ov, filt.size(), std::max(7, global_max_ov - 1));
    fflush(stdout);

    // Evaluate top hits for exact sh==0 b and BPZ!
    std::set<int> s1X_set(s1X.begin(), s1X.end());
    int best_b0 = 0; double best_rate = 0.0; int best_N = 0, best_A = 0, best_D = 0;
    int eval_lim = std::min((int)filt.size(), 500);
    for (int hi = 0; hi < eval_lim; ++hi) {
        const auto &h = filt[hi];
        int sgn[5];
        for (int i = 0; i < 5; ++i) sgn[i] = ((h.mask >> i) & 1) ? 6 : 1;
        auto apply_g = [&](int u) {
            const uint8_t *c = g_coords[u];
            int y = encode5((c[perms[h.perm_idx][0]]*sgn[0])%7, (c[perms[h.perm_idx][1]]*sgn[1])%7,
                            (c[perms[h.perm_idx][2]]*sgn[2])%7, (c[perms[h.perm_idx][3]]*sgn[3])%7,
                            (c[perms[h.perm_idx][4]]*sgn[4])%7);
            return add5(y, h.t);
        };
        std::vector<int> IW; IW.reserve(Y.size());
        for (int v : Y) IW.push_back(apply_g(v));
        // Skip trivial identity/automorphism X == IW!
        std::vector<int> Xs = X, IWs = IW;
        std::sort(Xs.begin(), Xs.end()); std::sort(IWs.begin(), IWs.end());
        if (Xs == IWs) continue;
        std::vector<std::pair<int,int>> shared_wo;
        for (auto &pr : s1Y_p) {
            int go = apply_g(pr.second);
            if (s1X_set.count(go)) shared_wo.push_back({apply_g(pr.first), go});
        }
        auto pb = evaluate_shared_s1(X, IW, shared_wo);
        if (pb.max_b_sh0 > best_b0 || (pb.max_b_sh0 == best_b0 && pb.best_bpz > best_rate)) {
            best_b0 = pb.max_b_sh0; best_rate = pb.best_bpz;
            best_N = pb.best_N; best_A = pb.best_A; best_D = pb.best_D;
            if (best_b0 >= 8) {
                printf("  -> HIT ov=%d: sh=0 b=%d c=367 N=%d A=%d D=%d | BPZ=%.10f %s\n",
                       h.ov, best_b0, best_N, best_A, best_D, best_rate,
                       (best_rate > WAVE25) ? ">>> WORLD RECORD!! <<<" : "");
                fflush(stdout);
            }
        }
    }
    printf("  SUMMARY [%s x %s]: best sh=0 b=%d | N=%d A=%d D=%d | BPZ=%.10f\n",
           nameX.c_str(), nameY.c_str(), best_b0, best_N, best_A, best_D, best_rate);
    fflush(stdout);
}

int main() {
    init_graph();
    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";
    auto ref = load_vec(dir + "/base_X.txt");
    auto c15 = load_vec(dir + "/CRYSTAL367_tid6_s1_15_s2_228.txt");
    auto c13 = load_vec(dir + "/CRYSTAL367_tid6_s1_13_s2_228.txt");
    auto c11 = load_vec(dir + "/CRYSTAL367_tid6_s1_11_s2_228.txt");

    scan_pair("ref367", ref, "ref367", ref);
    scan_pair("C367_B(15)", c15, "C367_B(15)", c15);
    scan_pair("C367_B(15)", c15, "ref367", ref);
    scan_pair("ref367", ref, "C367_B(15)", c15);
    scan_pair("C367_B(15)", c15, "C367_13", c13);
    scan_pair("C367_B(15)", c15, "C367_11", c11);
    return 0;
}
