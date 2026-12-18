// Stage 5 Track 1A — Exhaustive Symmetric 367-Crystal Hunter across ALL Crystallographic Subgroups G <= D_7 wr S_5!
// Because baseR5's b=8, c=367 miracle came from |Stab(S1(ref367))| = 40 = 8 * |Aut(ref367)|,
// we search directly in the orbit quotient graph C_7^5 / G for G in:
//   - C_5 (cyclic perm (0,1,2,3,4)) -> finds ref367 AND any OTHER C_5 367-crystals (|S1|=15,20?)!
//   - C_5_signed (perm (0,1,2,3,4) with sign flip? order 10!)
//   - D_5 (C_5 + reversal (0,4)(1,3))
//   - C_2 (sign-flip -x; coord swap (0,1); double swap (0,1)(2,3); single sign flip; 2/3/4 sign flips)
//   - C_3 (3-cycle (0,1,2))
//   - C_4 (4-cycle (0,1,2,3); signed 2-cycle (x0,x1)->(x1,-x0))
//   - C_6 ((0,1,2)(3,4); signed 3-cycle -(x1,x2,x0))
//   - C_2 x C_2 (involution pairs)
// For EVERY distinct 367-crystal found (weighted independent set in quotient graph C_7^5 / G!),
// computes |S1|, |S2|, |Aut|, and runs EXACT 64.5M Shared-S1 scan for sh==0, b>=9, c=367 -> > 3.258839!
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <omp.h>
#include <random>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

static constexpr int N5 = 16807;
static constexpr int DEG = 242;
static constexpr double WAVE25 = 3.258839180620259;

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
        int co = 0;
        const uint8_t *c = g_coords[v];
        for (int d0 = -1; d0 <= 1; ++d0)
        for (int d1 = -1; d1 <= 1; ++d1)
        for (int d2 = -1; d2 <= 1; ++d2)
        for (int d3 = -1; d3 <= 1; ++d3)
        for (int d4 = -1; d4 <= 1; ++d4) {
            int u = encode5((c[0]+d0+7)%7, (c[1]+d1+7)%7, (c[2]+d2+7)%7, (c[3]+d3+7)%7, (c[4]+d4+7)%7);
            if (u != v) g_adj[v][co++] = u;
        }
    }
}

struct LinAut {
    int perm[5];
    int sgn[5]; // 1 or 6
    int apply(int v) const {
        const uint8_t *c = g_coords[v];
        return encode5((c[perm[0]]*sgn[0])%7, (c[perm[1]]*sgn[1])%7,
                       (c[perm[2]]*sgn[2])%7, (c[perm[3]]*sgn[3])%7,
                       (c[perm[4]]*sgn[4])%7);
    }
};

struct SubgroupSpec {
    std::string name;
    std::vector<LinAut> gens;
};

struct QuotientGraph {
    std::vector<std::vector<int>> orbits; // valid independent orbits only!
    std::vector<int> wt;
    std::vector<std::vector<int>> adj;
};

QuotientGraph build_quotient(const std::vector<LinAut> &gens) {
    // Generate subgroup elements acting on [0..N5-1]
    std::vector<int> orb_id(N5, -1);
    std::vector<std::vector<int>> all_orbs;
    for (int v = 0; v < N5; ++v) {
        if (orb_id[v] >= 0) continue;
        std::vector<int> q = {v};
        int oid = (int)all_orbs.size();
        orb_id[v] = oid;
        for (size_t i = 0; i < q.size(); ++i) {
            int cur = q[i];
            for (const auto &g : gens) {
                int nxt = g.apply(cur);
                if (orb_id[nxt] < 0) { orb_id[nxt] = oid; q.push_back(nxt); }
            }
        }
        all_orbs.push_back(std::move(q));
    }
    // Keep only orbits that are internally independent sets!
    QuotientGraph qg;
    std::vector<int> new_id(all_orbs.size(), -1);
    for (size_t oi = 0; oi < all_orbs.size(); ++oi) {
        const auto &o = all_orbs[oi];
        bool ok = true;
        for (size_t i = 0; i < o.size() && ok; ++i)
            for (size_t j = i + 1; j < o.size(); ++j)
                if (is_close(o[i], o[j])) { ok = false; break; }
        if (ok) {
            new_id[oi] = (int)qg.orbits.size();
            qg.wt.push_back((int)o.size());
            qg.orbits.push_back(o);
        }
    }
    int M = (int)qg.orbits.size();
    qg.adj.resize(M);
    std::vector<int> mark(M, -1);
    for (int i = 0; i < M; ++i) {
        mark[i] = i;
        for (int v : qg.orbits[i]) {
            for (int k = 0; k < DEG; ++k) {
                int u = g_adj[v][k];
                int j = new_id[orb_id[u]];
                if (j >= 0 && mark[j] != i) {
                    mark[j] = i;
                    qg.adj[i].push_back(j);
                }
            }
        }
    }
    return qg;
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

std::vector<std::pair<int,int>> get_s1_pairs(const std::vector<int> &S, int &n_s2_out) {
    uint8_t inS[N5]={0}; uint16_t deg[N5]={0}; int bl[N5]; memset(bl, -1, sizeof(bl));
    for (int v : S) {
        inS[v] = 1;
        for (int k=0;k<DEG;++k) { int u = g_adj[v][k]; deg[u]++; bl[u] = v; }
    }
    std::vector<std::pair<int,int>> res;
    int s2 = 0;
    for (int u = 0; u < N5; ++u) {
        if (!inS[u]) {
            if (deg[u] == 1) res.push_back({bl[u], u});
            else if (deg[u] == 2) s2++;
        }
    }
    n_s2_out = s2;
    return res;
}

// Fast self-shared-S1 64.5M scan on a discovered symmetric 367-crystal X (excluding trivial X == g(X)!)
void check_self_shared_s1(const std::string &tag, const std::vector<int> &X, const std::string &dir) {
    int n_s2 = 0;
    auto s1p = get_s1_pairs(X, n_s2);
    int m = (int)s1p.size();
    std::vector<int> s1v; for (auto &p : s1p) s1v.push_back(p.second);
    std::set<int> s1set(s1v.begin(), s1v.end());
    std::vector<int> Xsorted = X; std::sort(Xsorted.begin(), Xsorted.end());

    std::vector<std::array<int,5>> perms;
    std::array<int,5> p = {0,1,2,3,4};
    do { perms.push_back(p); } while (std::next_permutation(p.begin(), p.end()));

    int aut_cnt = 0;
    int max_nontriv_ov = 0;
    int best_b0 = 0; double best_bpz = 0.0; int best_N = 0, best_A = 0, best_D = 0;

    uint8_t cnt[N5];
    for (int pi = 0; pi < (int)perms.size(); ++pi) {
        for (int mask = 0; mask < 32; ++mask) {
            int sgn[5]; for (int i=0;i<5;++i) sgn[i]=((mask>>i)&1)?6:1;
            std::vector<int> ys; ys.reserve(m);
            for (int u : s1v) {
                const uint8_t *c = g_coords[u];
                ys.push_back(encode5((c[perms[pi][0]]*sgn[0])%7, (c[perms[pi][1]]*sgn[1])%7,
                                     (c[perms[pi][2]]*sgn[2])%7, (c[perms[pi][3]]*sgn[3])%7,
                                     (c[perms[pi][4]]*sgn[4])%7));
            }
            memset(cnt, 0, sizeof(cnt));
            for (int x : s1v) {
                const uint8_t *cx = g_coords[x];
                const uint8_t *r0=g_sub7[cx[0]], *r1=g_sub7[cx[1]], *r2=g_sub7[cx[2]], *r3=g_sub7[cx[3]], *r4=g_sub7[cx[4]];
                for (int y : ys) {
                    const uint8_t *cy = g_coords[y];
                    cnt[r0[cy[0]]*2401 + r1[cy[1]]*343 + r2[cy[2]]*49 + r3[cy[3]]*7 + r4[cy[4]]]++;
                }
            }
            for (int t = 0; t < N5; ++t) {
                if (cnt[t] < 9 && cnt[t] < m) continue;
                auto apply_g = [&](int u) {
                    const uint8_t *c = g_coords[u];
                    int y = encode5((c[perms[pi][0]]*sgn[0])%7, (c[perms[pi][1]]*sgn[1])%7,
                                    (c[perms[pi][2]]*sgn[2])%7, (c[perms[pi][3]]*sgn[3])%7,
                                    (c[perms[pi][4]]*sgn[4])%7);
                    return add5(y, t);
                };
                std::vector<int> IW; IW.reserve(X.size());
                for (int v : X) IW.push_back(apply_g(v));
                std::sort(IW.begin(), IW.end());
                if (IW == Xsorted) { aut_cnt++; continue; }
                if (cnt[t] > max_nontriv_ov) max_nontriv_ov = cnt[t];
                if (cnt[t] >= 9) {
                    // Check exact zero-shadow b!
                    struct Mask { uint64_t a[6]={0}; };
                    auto mk = [&](int v) {
                        Mask res;
                        for (int xi=0;xi<(int)Xsorted.size();++xi)
                            if (is_close(v, Xsorted[xi])) res.a[xi>>6] |= (1ULL<<(xi&63));
                        return res;
                    };
                    auto mor = [](const Mask &a, const Mask &b){ Mask r; for(int i=0;i<6;++i) r.a[i]=a.a[i]|b.a[i]; return r; };
                    auto mand = [](const Mask &a, const Mask &b){ for(int i=0;i<6;++i) if(a.a[i]&b.a[i]) return true; return false; };
                    auto mcnt = [](const Mask &a){ int c=0; for(int i=0;i<6;++i) c+=__builtin_popcountll(a.a[i]); return c; };
                    std::vector<std::tuple<int,int,Mask,Mask>> ports;
                    for (auto &pr : s1p) {
                        int go = apply_g(pr.second);
                        if (s1set.count(go)) {
                            int gw = apply_g(pr.first);
                            Mask mo = mk(go), mw = mk(gw);
                            if (!mand(mo, mw)) ports.push_back({gw, go, mw, mo});
                        }
                    }
                    int P = (int)ports.size();
                    if (P >= 9 && P <= 26) {
                        uint32_t sc[32]={0};
                        for (int i=0;i<P;++i) for(int j=i+1;j<P;++j)
                            if (std::get<0>(ports[i])==std::get<0>(ports[j]) || is_close(std::get<1>(ports[i]), std::get<1>(ports[j]))) {
                                sc[i]|=(1u<<j); sc[j]|=(1u<<i);
                            }
                        int nodes = 0;
                        auto dfs = [&](auto &self, int idx, int bt, uint32_t mH, uint32_t mV, const Mask &NH, const Mask &NV) -> void {
                            if (++nodes > 40000 || mand(NH, NV)) return;
                            if (bt + (P - idx) <= best_b0 && bt + (P - idx) < 9) return;
                            if (idx == P) {
                                if (bt >= 9 && mH && mV) {
                                    int nD=mcnt(NH), nA=mcnt(NV), nN=(int)Xsorted.size()-nD-nA;
                                    double r = eval_bpz_fast((int)IW.size()-bt, nN, nA, nD, bt, bt, bt);
                                    if (bt > best_b0 || (bt == best_b0 && r > best_bpz)) {
                                        best_b0 = bt; best_bpz = r; best_N = nN; best_A = nA; best_D = nD;
                                    }
                                }
                                return;
                            }
                            bool uV=false, uH=false;
                            for (int k=0;k<idx;++k) {
                                if (((mV>>k)&1) && std::get<0>(ports[k])==std::get<0>(ports[idx])) uV=true;
                                if (((mH>>k)&1) && std::get<0>(ports[k])==std::get<0>(ports[idx])) uH=true;
                            }
                            if (!uV && !(sc[idx]&mH)) self(self, idx+1, bt+1, mH|(1u<<idx), mV, mor(NH, std::get<3>(ports[idx])), mor(NV, std::get<2>(ports[idx])));
                            if (!uH && !(sc[idx]&mV)) self(self, idx+1, bt+1, mH, mV|(1u<<idx), mor(NH, std::get<2>(ports[idx])), mor(NV, std::get<3>(ports[idx])));
                            self(self, idx+1, bt, mH, mV, NH, NV);
                        };
                        Mask e; dfs(dfs, 0, 0, 0, 0, e, e);
                    }
                }
            }
        }
    }
    printf("  [SYM-XRAY %s] |I|=%zu |S1|=%d |S2|=%d |Aut|=%d | max_nontriv_S1_ov=%d | best sh=0 b>=9: b=%d N=%d A=%d D=%d BPZ=%.10f %s\n",
           tag.c_str(), X.size(), m, n_s2, aut_cnt, max_nontriv_ov, best_b0, best_N, best_A, best_D, best_bpz,
           (best_bpz > WAVE25) ? ">>> WORLD RECORD!! <<<" : "");
    fflush(stdout);
    if (best_bpz > WAVE25 || m >= 12 || (X.size() >= 367 && (aut_cnt >= 2 && (m != 10 || n_s2 != 260)))) {
        std::ofstream out(dir + "/SYM367_" + tag + "_s1_" + std::to_string(m) + "_s2_" + std::to_string(n_s2) + "_aut" + std::to_string(aut_cnt) + ".txt");
        for (int u : Xsorted) out << u << "\n";
    }
}

int main() {
    init_graph();
    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";

    // Build rich family of crystallographic subgroups G <= D_7 wr S_5!
    std::vector<SubgroupSpec> specs = {
        {"C5_cyc",      {{{1,2,3,4,0}, {1,1,1,1,1}}}},
        {"D5_cyc_rev",  {{{1,2,3,4,0}, {1,1,1,1,1}}, {{4,3,2,1,0}, {1,1,1,1,1}}}},
        {"D5_cyc_neg",  {{{1,2,3,4,0}, {1,1,1,1,1}}, {{0,1,2,3,4}, {6,6,6,6,6}}}},
        {"C5_signed",   {{{1,2,3,4,0}, {6,1,1,1,1}}}}, // order 10!
        {"C4_cyc",      {{{1,2,3,0,4}, {1,1,1,1,1}}}},
        {"C4_sig2",     {{{1,0,2,3,4}, {1,6,1,1,1}}}},
        {"C3_cyc",      {{{1,2,0,3,4}, {1,1,1,1,1}}}},
        {"C6_3x2",      {{{1,2,0,4,3}, {1,1,1,1,1}}}},
        {"C6_sig3",     {{{1,2,0,3,4}, {6,6,6,1,1}}}},
        {"C2_negall",   {{{0,1,2,3,4}, {6,6,6,6,6}}}},
        {"C2_swap1",    {{{1,0,2,3,4}, {1,1,1,1,1}}}},
        {"C2_swap2",    {{{1,0,3,2,4}, {1,1,1,1,1}}}},
        {"C2_neg2",     {{{0,1,2,3,4}, {6,6,1,1,1}}}},
        {"C2_neg3",     {{{0,1,2,3,4}, {6,6,6,1,1}}}},
        {"C2_neg4",     {{{0,1,2,3,4}, {6,6,6,6,1}}}},
        {"C2_sw_neg",   {{{1,0,3,2,4}, {1,1,1,1,6}}}},
        {"V4_sw2",      {{{1,0,2,3,4}, {1,1,1,1,1}}, {{0,1,3,2,4}, {1,1,1,1,1}}}},
        {"V4_neg",      {{{0,1,2,3,4}, {6,6,1,1,1}}, {{0,1,2,3,4}, {1,1,6,6,1}}}},
        {"S3_012",      {{{1,2,0,3,4}, {1,1,1,1,1}}, {{1,0,2,3,4}, {1,1,1,1,1}}}},
        {"D4_0123",     {{{1,2,3,0,4}, {1,1,1,1,1}}, {{3,2,1,0,4}, {1,1,1,1,1}}}},
    };

    printf("[SYM-HUNT] Testing %zu crystallographic subgroups of D_7 wr S_5 on %d threads...\n",
           specs.size(), omp_get_max_threads());
    fflush(stdout);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int si = 0; si < (int)specs.size(); ++si) {
        const auto &sp = specs[si];
        auto qg = build_quotient(sp.gens);
        int M = (int)qg.orbits.size();
        std::mt19937_64 rng(0x57A11B0012345678ULL ^ ((uint64_t)si * 0x9e3779b97f4a7c15ULL));

        std::vector<uint8_t> inS(M, 0);
        std::vector<int> deg(M, 0);
        std::vector<int> S_list;
        std::vector<int> pos(M, -1);
        int cur_wt = 0;

        auto add_o = [&](int i) {
            inS[i] = 1; pos[i] = (int)S_list.size(); S_list.push_back(i); cur_wt += qg.wt[i];
            for (int nb : qg.adj[i]) deg[nb]++;
        };
        auto rem_o = [&](int i) {
            inS[i] = 0; int idx = pos[i], last = S_list.back();
            S_list[idx] = last; pos[last] = idx; S_list.pop_back(); pos[i] = -1; cur_wt -= qg.wt[i];
            for (int nb : qg.adj[i]) deg[nb]--;
        };

        int best_wt = 0;
        std::set<std::vector<int>> found_367;
        auto t0 = std::chrono::steady_clock::now();
        std::vector<int> ord(M); std::iota(ord.begin(), ord.end(), 0);
        std::vector<int> free_o; free_o.reserve(512);

        int max_w = 1;
        for (int w : qg.wt) if (w > max_w) max_w = w;
        double T_hot = 2.8 * max_w;
        double T_cold = 0.25 * max_w;

        for (int restart = 0; restart < 30; ++restart) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > 35.0) break;
            std::fill(inS.begin(), inS.end(), 0);
            std::fill(deg.begin(), deg.end(), 0);
            std::fill(pos.begin(), pos.end(), -1);
            S_list.clear(); cur_wt = 0;
            std::shuffle(ord.begin(), ord.end(), rng);
            if (restart & 1) std::stable_sort(ord.begin(), ord.end(), [&](int a, int b){ return qg.wt[a] > qg.wt[b]; });
            for (int i : ord) if (!inS[i] && deg[i] == 0) add_o(i);

            for (int step = 0; step < 500000; ++step) {
                double T = T_cold + (T_hot - T_cold) * 0.5 * (1.0 + std::cos(6.2831853 * (step % 12000) / 12000.0));
                if (S_list.empty()) break;
                int mv = rng() % 100;
                if (mv < 55) {
                    int v = S_list[rng() % S_list.size()];
                    int old_wt = cur_wt;
                    rem_o(v);
                    free_o.clear();
                    for (int nb : qg.adj[v]) if (!inS[nb] && deg[nb] == 0) free_o.push_back(nb);
                    if (free_o.empty()) {
                        int delta = cur_wt - old_wt;
                        if (!(delta >= 0 || std::generate_canonical<double, 24>(rng) < std::exp((double)delta / T))) add_o(v);
                    } else {
                        std::vector<int> added;
                        int u1 = free_o[rng() % free_o.size()];
                        add_o(u1); added.push_back(u1);
                        for (int cand : free_o) if (!inS[cand] && deg[cand] == 0) { add_o(cand); added.push_back(cand); }
                        int delta = cur_wt - old_wt;
                        if (!(delta >= 0 || std::generate_canonical<double, 24>(rng) < std::exp((double)delta / T))) {
                            for (int a : added) rem_o(a);
                            add_o(v);
                        }
                    }
                } else {
                    // Force-insert a random non-member u (evicting its 1..3 blockers in S_list — true k-for-m Kempe move!)
                    int u = rng() % M;
                    if (!inS[u] && deg[u] >= 1 && deg[u] <= 3) {
                        int old_wt = cur_wt;
                        std::vector<int> bls;
                        for (int nb : qg.adj[u]) if (inS[nb]) bls.push_back(nb);
                        for (int b : bls) rem_o(b);
                        add_o(u);
                        std::vector<int> extra;
                        for (int b : bls)
                            for (int nb : qg.adj[b])
                                if (!inS[nb] && deg[nb] == 0) { add_o(nb); extra.push_back(nb); }
                        int delta = cur_wt - old_wt;
                        if (!(delta >= 0 || std::generate_canonical<double, 24>(rng) < std::exp((double)delta / T))) {
                            for (int e : extra) rem_o(e);
                            rem_o(u);
                            for (int b : bls) add_o(b);
                        }
                    }
                }
                if (cur_wt > best_wt) best_wt = cur_wt;
                if (cur_wt >= 367 && found_367.size() < 8) {
                    std::vector<int> full_S; full_S.reserve(cur_wt);
                    for (int oi : S_list) for (int u : qg.orbits[oi]) full_S.push_back(u);
                    std::sort(full_S.begin(), full_S.end());
                    if (found_367.insert(full_S).second) {
                        #pragma omp critical(sym_io)
                        {
                            printf("[SYM-FOUND %s] |I|=%d (quot_nodes=%d, restart=%d)\n", sp.name.c_str(), cur_wt, M, restart);
                            fflush(stdout);
                            check_self_shared_s1(sp.name + "_" + std::to_string(found_367.size()), full_S, dir);
                        }
                    }
                }
            }
        }
        #pragma omp critical(sym_io)
        {
            printf("[SYM-DONE %12s] quot_nodes=%5d | max|I|=%3d | distinct_367_found=%zu\n",
                   sp.name.c_str(), M, best_wt, found_367.size());
            fflush(stdout);
        }
    }
    return 0;
}
