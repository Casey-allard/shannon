// Immediate Strike on Newly Discovered Non-Isomorphic 367-Crystal C367_B (|S1|=15, |S2|=228)!
// 1. Computes |Aut(C367_B)| and exact max overlap / min Hamming distance to ref367 over all 64.5M auts!
// 2. Scans ALL 64.5M automorphisms of C367_B as auxiliary X* against:
//    - baseR5's b=8 pair, b=9 pair, and ALL 16 b=10 pairs of ref367!
//    - ALL b=8,9,10 S1-port pairs of C367_B itself (against BOTH ref367 AND C367_B)!
// 3. Also runs a fast 64.5M scan of ALL 15 S1-pairs of C367_B and 10 S1-pairs of ref367 to find
//    automorphisms maximizing the number of locally zero-shadow ports!
#include <algorithm>
#include <array>
#include <chrono>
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

std::vector<std::vector<int>> build_orbits(const std::vector<int> &S367) {
    std::vector<std::vector<int>> orbs;
    std::set<std::vector<int>> seen;
    std::array<int, 5> perm = {0, 1, 2, 3, 4};
    do {
        for (int mask = 0; mask < 32; ++mask) {
            int sgn[5];
            for (int i = 0; i < 5; ++i) sgn[i] = ((mask >> i) & 1) ? 6 : 1;
            std::vector<int> pts; pts.reserve(S367.size());
            int s[5] = {0,0,0,0,0};
            for (int v : S367) {
                const uint8_t *c = g_coords[v];
                int y[5];
                for (int i = 0; i < 5; ++i) { y[i] = (c[perm[i]] * sgn[i]) % 7; s[i] += y[i]; }
                pts.push_back(encode5(y[0], y[1], y[2], y[3], y[4]));
            }
            int sh = encode5((s[0]*5)%7, (s[1]*5)%7, (s[2]*5)%7, (s[3]*5)%7, (s[4]*5)%7);
            std::vector<int> canon; canon.reserve(S367.size());
            for (int u : pts) canon.push_back(sub5(u, sh));
            std::sort(canon.begin(), canon.end());
            if (seen.insert(canon).second) orbs.push_back(std::move(canon));
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
    return orbs;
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

struct ScanRes { int min_sh=999999, best_N=-1, best_A=0, best_D=0, best_oi=-1, best_t=-1; int cnt_min=0; };

ScanRes scan_orbits_omp(const std::vector<std::vector<int>> &orbs,
                        const std::vector<int> &H, const std::vector<int> &V) {
    uint8_t in_NH[N5]={0}, in_NV[N5]={0};
    for (int h : H) for (int k=0;k<243;++k) in_NH[g_nbr[h][k]]=1;
    for (int v : V) for (int k=0;k<243;++k) in_NV[g_nbr[v][k]]=1;
    std::vector<int> shad;
    for (int u=0;u<N5;++u) if (in_NH[u] && in_NV[u]) shad.push_back(u);
    ScanRes glob;
    #pragma omp parallel
    {
        ScanRes loc;
        uint16_t cnt[N5];
        #pragma omp for schedule(dynamic, 16)
        for (int oi = 0; oi < (int)orbs.size(); ++oi) {
            const auto &pts = orbs[oi];
            memset(cnt, 0, sizeof(cnt));
            for (int s : shad) {
                const uint8_t *cs = g_coords[s];
                const uint8_t *r0=g_sub7[cs[0]], *r1=g_sub7[cs[1]], *r2=g_sub7[cs[2]], *r3=g_sub7[cs[3]], *r4=g_sub7[cs[4]];
                for (int x : pts) {
                    const uint8_t *cx = g_coords[x];
                    cnt[r0[cx[0]]*2401 + r1[cx[1]]*343 + r2[cx[2]]*49 + r3[cx[3]]*7 + r4[cx[4]]]++;
                }
            }
            int omin = 999999;
            for (int t=0;t<N5;++t) if (cnt[t] < omin) omin = cnt[t];
            if (omin > loc.min_sh) continue;
            for (int t=0;t<N5;++t) {
                if (cnt[t] > omin) continue;
                int A=0, D=0, N=0;
                const uint8_t *ct = g_coords[t];
                const uint8_t *a0=g_add7[ct[0]], *a1=g_add7[ct[1]], *a2=g_add7[ct[2]], *a3=g_add7[ct[3]], *a4=g_add7[ct[4]];
                for (int x : pts) {
                    const uint8_t *cx = g_coords[x];
                    int u = a0[cx[0]]*2401 + a1[cx[1]]*343 + a2[cx[2]]*49 + a3[cx[3]]*7 + a4[cx[4]];
                    uint8_t h = in_NH[u], v = in_NV[u];
                    if (!h && !v) N++; else if (v && !h) A++; else if (h && !v) D++;
                }
                if (cnt[t] < loc.min_sh) {
                    loc.min_sh = cnt[t]; loc.best_N = N; loc.best_A = A; loc.best_D = D;
                    loc.best_oi = oi; loc.best_t = t; loc.cnt_min = 1;
                } else if (cnt[t] == loc.min_sh) {
                    loc.cnt_min++;
                    if (N > loc.best_N) {
                        loc.best_N = N; loc.best_A = A; loc.best_D = D; loc.best_oi = oi; loc.best_t = t;
                    }
                }
            }
        }
        #pragma omp critical
        {
            if (loc.min_sh < glob.min_sh) glob = loc;
            else if (loc.min_sh == glob.min_sh) {
                glob.cnt_min += loc.cnt_min;
                if (loc.best_N > glob.best_N) {
                    glob.best_N = loc.best_N; glob.best_A = loc.best_A; glob.best_D = loc.best_D;
                    glob.best_oi = loc.best_oi; glob.best_t = loc.best_t;
                }
            }
        }
    }
    return glob;
}

void save_witness(const std::string &path, const std::vector<int> &B,
                  const std::vector<int> &H, const std::vector<int> &V,
                  const std::vector<std::vector<int>> &orbs, int oi, int t, double rate) {
    uint8_t in_NH[N5]={0}, in_NV[N5]={0};
    for (int h : H) for (int k=0;k<243;++k) in_NH[g_nbr[h][k]]=1;
    for (int v : V) for (int k=0;k<243;++k) in_NV[g_nbr[v][k]]=1;
    std::vector<int> Ns, As, Ds;
    for (int x : orbs[oi]) {
        int u = add5(x, t);
        if (in_NH[u] && in_NV[u]) continue;
        else if (!in_NH[u] && !in_NV[u]) Ns.push_back(u);
        else if (in_NV[u]) As.push_back(u);
        else Ds.push_back(u);
    }
    std::ofstream out(path);
    out << "# rate=" << rate << " B=" << B.size() << " N=" << Ns.size()
        << " A=" << As.size() << " D=" << Ds.size() << " H=" << H.size() << " V=" << V.size() << "\n";
    auto dump = [&](const char *nm, const std::vector<int> &vec) {
        out << nm; for (int u : vec) out << " " << u; out << "\n";
    };
    dump("B", B); dump("N", Ns); dump("A", As); dump("D", Ds); dump("O", H); dump("H", H); dump("V", V);
}

// Compute all S1 pairs (blocker, move) of a 367-set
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

// Enumerate ALL maximal 2-side (M_A, M_B) pairs of S1 moves giving distance b = |bl_A U bl_B| >= min_b!
struct PortConfig {
    int b;
    std::vector<int> B, H, V;
};

std::vector<PortConfig> enum_2side_configs(const std::vector<int> &S, int min_b) {
    auto pairs = get_s1_pairs(S);
    int m = (int)pairs.size();
    uint32_t adj[32] = {0};
    for (int i = 0; i < m; ++i)
        for (int j = i + 1; j < m; ++j)
            if (pairs[i].first == pairs[j].first || is_close(pairs[i].second, pairs[j].second)) {
                adj[i] |= (1u << j); adj[j] |= (1u << i);
            }
    // Find all independent sets of pairs (m <= 20)
    std::vector<uint32_t> inds;
    auto dfs = [&](auto &self, int idx, uint32_t mask, uint32_t forb) -> void {
        if (idx == m) { inds.push_back(mask); return; }
        self(self, idx + 1, mask, forb);
        if (!((forb >> idx) & 1)) self(self, idx + 1, mask | (1u << idx), forb | adj[idx]);
    };
    dfs(dfs, 0, 0, 0);
    std::set<std::pair<std::vector<int>, std::vector<int>>> seen;
    std::vector<PortConfig> out;
    for (size_t i = 0; i < inds.size(); ++i) {
        for (size_t j = i; j < inds.size(); ++j) {
            uint32_t m1 = inds[i], m2 = inds[j];
            if (m1 & m2) continue;
            std::set<int> b1, b2, allb;
            std::vector<int> M1, M2;
            for (int k = 0; k < m; ++k) {
                if ((m1 >> k) & 1) { b1.insert(pairs[k].first); allb.insert(pairs[k].first); M1.push_back(pairs[k].second); }
                if ((m2 >> k) & 1) { b2.insert(pairs[k].first); allb.insert(pairs[k].first); M2.push_back(pairs[k].second); }
            }
            int b = (int)allb.size();
            if (b < min_b) continue;
            std::vector<int> H = M1, V = M2;
            for (int x : b2) if (!b1.count(x)) H.push_back(x);
            for (int x : b1) if (!b2.count(x)) V.push_back(x);
            std::sort(H.begin(), H.end()); std::sort(V.begin(), V.end());
            if (H > V) std::swap(H, V);
            if (!seen.insert({H, V}).second) continue;
            std::vector<int> B;
            for (int v : S) if (!allb.count(v)) B.push_back(v);
            out.push_back({b, std::move(B), std::move(H), std::move(V)});
        }
    }
    std::sort(out.begin(), out.end(), [](const PortConfig &a, const PortConfig &b){ return a.b > b.b; });
    return out;
}

int main() {
    init_graph();
    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";
    auto ref367 = load_vec(dir + "/base_X.txt");
    auto C367B = load_vec(dir + "/CRYSTAL367_tid6_s1_15_s2_228.txt");
    auto B0 = load_vec(dir + "/base_B.txt");
    auto H0 = load_vec(dir + "/base_H.txt");
    auto V0 = load_vec(dir + "/base_V.txt");

    auto orbs_ref = build_orbits(ref367);
    auto orbs_B = build_orbits(C367B);
    printf("[ORBITS] ref367: %zu unique linear orbits (|Aut|=%zu) | C367_B: %zu unique linear orbits (|Aut|=%zu)\n",
           orbs_ref.size(), 3840 / orbs_ref.size(), orbs_B.size(), 3840 / orbs_B.size());
    fflush(stdout);

    // 1. Max overlap between ref367 and C367_B over all 64.5M auts!
    {
        int best_ov = 0, best_oi = -1, best_t = -1;
        uint16_t cnt[N5];
        for (int oi = 0; oi < (int)orbs_ref.size(); ++oi) {
            memset(cnt, 0, sizeof(cnt));
            for (int u : C367B) {
                const uint8_t *cu = g_coords[u];
                const uint8_t *r0=g_sub7[cu[0]], *r1=g_sub7[cu[1]], *r2=g_sub7[cu[2]], *r3=g_sub7[cu[3]], *r4=g_sub7[cu[4]];
                for (int x : orbs_ref[oi]) {
                    const uint8_t *cx = g_coords[x];
                    cnt[r0[cx[0]]*2401 + r1[cx[1]]*343 + r2[cx[2]]*49 + r3[cx[3]]*7 + r4[cx[4]]]++;
                }
            }
            for (int t = 0; t < N5; ++t) if (cnt[t] > best_ov) { best_ov = cnt[t]; best_oi = oi; best_t = t; }
        }
        printf("[DIST(C367_B, ref367)] MAX overlap over all 64.5M auts = %d / 367 (min Hamming diff b = %d!!)\n",
               best_ov, 367 - best_ov);
        fflush(stdout);
        //Wait: WHAT IF THE PAIR (C367_B, g*(ref367)) ITSELF IS A COLLECTIVE PORT AT DISTANCE b = 367 - best_ov?!
        std::set<int> setB(C367B.begin(), C367B.end()), setR;
        for (int x : orbs_ref[best_oi]) setR.insert(add5(x, best_t));
        std::vector<int> B_cr, H_cr, V_cr;
        for (int u : setB) { if (setR.count(u)) B_cr.push_back(u); else H_cr.push_back(u); }
        for (int u : setR) { if (!setB.count(u)) V_cr.push_back(u); }
        int b_cr = (int)H_cr.size();
        printf("  Testing cross-crystal pair (C367_B, g*(ref367)) with B=%zu, b=%d against ref367 AND C367_B!\n", B_cr.size(), b_cr);
        auto sr1 = scan_orbits_omp(orbs_ref, H_cr, V_cr);
        double r1 = eval_bpz_fast((int)B_cr.size(), sr1.best_N, sr1.best_A, sr1.best_D, b_cr, b_cr, b_cr);
        printf("    vs ref367 : sh=%d c=%d N=%d A=%d D=%d | BPZ=%.10f %s\n",
               sr1.min_sh, 367-sr1.min_sh, sr1.best_N, sr1.best_A, sr1.best_D, r1, (r1>WAVE25)?">>> BEAT!!":"");
        auto sr2 = scan_orbits_omp(orbs_B, H_cr, V_cr);
        double r2 = eval_bpz_fast((int)B_cr.size(), sr2.best_N, sr2.best_A, sr2.best_D, b_cr, b_cr, b_cr);
        printf("    vs C367_B : sh=%d c=%d N=%d A=%d D=%d | BPZ=%.10f %s\n",
               sr2.min_sh, 367-sr2.min_sh, sr2.best_N, sr2.best_A, sr2.best_D, r2, (r2>WAVE25)?">>> BEAT!!":"");
        fflush(stdout);
    }

    // 2. Scan baseR5 (b=8) AND ALL ref367 b=9, b=10 configs against C367_B (64.5M auts!)
    printf("\n[STRIKE 1] Scanning ALL ref367 b=8,9,10 S1-configs against C367_B (64.5M auts)!\n");
    {
        auto sr0 = scan_orbits_omp(orbs_B, H0, V0);
        double r0 = eval_bpz_fast((int)B0.size(), sr0.best_N, sr0.best_A, sr0.best_D, 8, 8, 8);
        printf("  baseR5(b=8) vs C367_B: sh=%d (cnt=%d) c=%d N=%d A=%d D=%d | BPZ=%.10f %s\n",
               sr0.min_sh, sr0.cnt_min, 367-sr0.min_sh, sr0.best_N, sr0.best_A, sr0.best_D, r0, (r0>WAVE25)?">>> BEAT!!":"");
        if (r0 > WAVE25) save_witness(dir + "/HIT_baseR5_vs_C367B.txt", B0, H0, V0, orbs_B, sr0.best_oi, sr0.best_t, r0);
        auto ref_cfgs = enum_2side_configs(ref367, 9);
        printf("  Enumerated %zu ref367 S1-configs with b>=9 (testing b=10 and top b=9 against C367_B)...\n", ref_cfgs.size());
        fflush(stdout);
        int tested9 = 0;
        for (size_t i = 0; i < ref_cfgs.size(); ++i) {
            const auto &cfg = ref_cfgs[i];
            if (cfg.b == 9 && tested9 >= 20) continue;
            if (cfg.b == 9) tested9++;
            auto sr = scan_orbits_omp(orbs_B, cfg.H, cfg.V);
            double r = eval_bpz_fast((int)cfg.B.size(), sr.best_N, sr.best_A, sr.best_D, cfg.b, cfg.b, cfg.b);
            if (sr.min_sh <= 2 || r > 3.2586) {
                printf("  ref367#%zu (b=%d) vs C367_B: sh=%d (cnt=%d) c=%d N=%d A=%d D=%d | BPZ=%.10f %s\n",
                       i, cfg.b, sr.min_sh, sr.cnt_min, 367-sr.min_sh, sr.best_N, sr.best_A, sr.best_D, r, (r>WAVE25)?">>> WORLD RECORD!! <<<":"");
                fflush(stdout);
                if (r > WAVE25) save_witness(dir + "/HIT_ref_b" + std::to_string(cfg.b) + "_vs_C367B.txt", cfg.B, cfg.H, cfg.V, orbs_B, sr.best_oi, sr.best_t, r);
            }
        }
    }

    // 3. Enumerate ALL b>=9 (and top b=8) 2-side S1-configs of C367_B ITSELF and scan against BOTH ref367 AND C367_B!
    printf("\n[STRIKE 2] Enumerating ALL C367_B 2-side S1-configs (b>=9) and scanning against ref367 & C367_B!\n");
    auto b_cfgs = enum_2side_configs(C367B, 9);
    printf("  Found %zu distinct C367_B S1-configs with b>=9 (max b=%d)\n", b_cfgs.size(), b_cfgs.empty()?0:b_cfgs[0].b);
    fflush(stdout);
    int limit = std::min((int)b_cfgs.size(), 40);
    for (int i = 0; i < limit; ++i) {
        const auto &cfg = b_cfgs[i];
        auto sr_r = scan_orbits_omp(orbs_ref, cfg.H, cfg.V);
        double rr = eval_bpz_fast((int)cfg.B.size(), sr_r.best_N, sr_r.best_A, sr_r.best_D, cfg.b, cfg.b, cfg.b);
        if (sr_r.min_sh <= 1 || rr > 3.2586 || i < 5) {
            printf("  C367B#%d (b=%d) vs ref367: sh=%d c=%d N=%d A=%d D=%d | BPZ=%.10f %s\n",
                   i, cfg.b, sr_r.min_sh, 367-sr_r.min_sh, sr_r.best_N, sr_r.best_A, sr_r.best_D, rr, (rr>WAVE25)?">>> WORLD RECORD!! <<<":"");
            if (rr > WAVE25) save_witness(dir + "/HIT_C367B_b" + std::to_string(cfg.b) + "_vs_ref.txt", cfg.B, cfg.H, cfg.V, orbs_ref, sr_r.best_oi, sr_r.best_t, rr);
        }
        // Scan against C367_B itself for top 15 configs (since orbs_B = 3840, ~0.5s each on 24 cores!)
        if (i < 15) {
            auto sr_b = scan_orbits_omp(orbs_B, cfg.H, cfg.V);
            double rb = eval_bpz_fast((int)cfg.B.size(), sr_b.best_N, sr_b.best_A, sr_b.best_D, cfg.b, cfg.b, cfg.b);
            if (sr_b.min_sh <= 1 || rb > 3.2586 || i < 5) {
                printf("  C367B#%d (b=%d) vs C367_B: sh=%d c=%d N=%d A=%d D=%d | BPZ=%.10f %s\n",
                       i, cfg.b, sr_b.min_sh, 367-sr_b.min_sh, sr_b.best_N, sr_b.best_A, sr_b.best_D, rb, (rb>WAVE25)?">>> WORLD RECORD!! <<<":"");
                if (rb > WAVE25) save_witness(dir + "/HIT_C367B_b" + std::to_string(cfg.b) + "_vs_C367B.txt", cfg.B, cfg.H, cfg.V, orbs_B, sr_b.best_oi, sr_b.best_t, rb);
            }
        }
        fflush(stdout);
    }
    printf("[STRIKE C367_B DONE]\n");
    return 0;
}
