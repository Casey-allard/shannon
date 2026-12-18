// Stage 5 Track 1A-ii — Direct Shadow-Volume |N[H] & N[V]| Collective Cavity Minimizer!
// ABOLISHES S1(W) / single-site ports completely!
// Co-evolves arbitrary collective pairs (I_0, I_1) in C_7^5 (both (367,367) and unjammed (366,366)!)
// directly minimizing EXACT shadow volume |N[H] & N[V]| and union volume |N[H] U N[V]| at target b >= 9..22!
// Physics: Hamming-5 ports have |N[h] & N[v]| = 32 (vs baseR5's 108!), and tight collective pockets shrink
// |N[H] & N[V]| sublinearly. Any pair with |N[H] & N[V]| <= 650 achieves sh=0 (c=367) over 64.5M auts of ref367
// by pure volume alone (e^(-367*550/16807) * 64.5M >> 100 hits)!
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

static std::vector<std::vector<int>> g_ref_orbits;

void init_ref_orbits(const std::vector<int> &Xref) {
    std::set<std::vector<int>> seen;
    std::array<int,5> perm = {0,1,2,3,4};
    do {
        for (int mask = 0; mask < 32; ++mask) {
            int sgn[5];
            for (int i=0;i<5;++i) sgn[i] = ((mask>>i)&1)?6:1;
            std::vector<int> pts; pts.reserve(367);
            int s[5]={0,0,0,0,0};
            for (int v : Xref) {
                const uint8_t *c = g_coords[v];
                int y[5];
                for (int i=0;i<5;++i) { y[i]=(c[perm[i]]*sgn[i])%7; s[i]+=y[i]; }
                pts.push_back(encode5(y[0],y[1],y[2],y[3],y[4]));
            }
            int sh = encode5((s[0]*5)%7,(s[1]*5)%7,(s[2]*5)%7,(s[3]*5)%7,(s[4]*5)%7);
            std::vector<int> canon; canon.reserve(367);
            for (int u : pts) canon.push_back(sub5(u, sh));
            std::sort(canon.begin(), canon.end());
            if (seen.insert(canon).second) g_ref_orbits.push_back(std::move(canon));
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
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

struct ScanRes { int min_sh=999999, best_N=-1, best_A=0, best_D=0, best_oi=-1, best_t=-1; };

ScanRes scan_ref367_single(const std::vector<int> &H, const std::vector<int> &V) {
    uint8_t in_NH[N5]={0}, in_NV[N5]={0};
    for (int h : H) for (int k=0;k<243;++k) in_NH[g_nbr[h][k]]=1;
    for (int v : V) for (int k=0;k<243;++k) in_NV[g_nbr[v][k]]=1;
    std::vector<int> shad;
    for (int u=0;u<N5;++u) if (in_NH[u] && in_NV[u]) shad.push_back(u);
    ScanRes loc;
    uint16_t cnt[N5];
    for (int oi = 0; oi < (int)g_ref_orbits.size(); ++oi) {
        const auto &pts = g_ref_orbits[oi];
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
            if (cnt[t] < loc.min_sh || (cnt[t] == loc.min_sh && N > loc.best_N)) {
                loc.min_sh = cnt[t]; loc.best_N = N; loc.best_A = A; loc.best_D = D;
                loc.best_oi = oi; loc.best_t = t;
            }
        }
    }
    return loc;
}

void save_witness(const std::string &path, const std::vector<int> &B,
                  const std::vector<int> &H, const std::vector<int> &V,
                  int oi, int t, double rate) {
    uint8_t in_NH[N5]={0}, in_NV[N5]={0};
    for (int h : H) for (int k=0;k<243;++k) in_NH[g_nbr[h][k]]=1;
    for (int v : V) for (int k=0;k<243;++k) in_NV[g_nbr[v][k]]=1;
    std::vector<int> Ns, As, Ds;
    for (int x : g_ref_orbits[oi]) {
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

// Pair (I0, I1) with exact O(243) incremental tracking of |B|, |H|, |V|, |N[H] & N[V]|, |N[H] U N[V]|!
struct CavityPair {
    uint8_t inI[2][N5];
    uint16_t degI[2][N5];   // open-neighbor count in I0, I1 (for IS feasibility!)
    uint16_t degP[2][N5];   // closed-neighbor count in H (0) and V (1)!
    std::vector<int> I[2];
    int pos[2][N5];
    int nB, nH, nV, shad_vol, union_vol;

    inline void add_port(int p, int v) {
        if (p == 0) nH++; else nV++;
        for (int k = 0; k < 243; ++k) {
            int u = g_nbr[v][k];
            uint16_t old_me = degP[p][u]++;
            uint16_t oth = degP[1 - p][u];
            if (old_me == 0) {
                if (oth > 0) shad_vol++;
                else union_vol++;
            }
        }
    }
    inline void rem_port(int p, int v) {
        if (p == 0) nH--; else nV--;
        for (int k = 0; k < 243; ++k) {
            int u = g_nbr[v][k];
            uint16_t old_me = degP[p][u]--;
            uint16_t oth = degP[1 - p][u];
            if (old_me == 1) {
                if (oth > 0) shad_vol--;
                else union_vol--;
            }
        }
    }

    void init(const std::vector<int> &I0, const std::vector<int> &I1) {
        memset(inI, 0, sizeof(inI)); memset(degI, 0, sizeof(degI)); memset(degP, 0, sizeof(degP));
        memset(pos, -1, sizeof(pos));
        I[0].clear(); I[1].clear();
        nB = nH = nV = shad_vol = union_vol = 0;
        for (int v : I0) add_v(0, v);
        for (int v : I1) add_v(1, v);
    }

    inline void add_v(int s, int v) {
        inI[s][v] = 1; pos[s][v] = (int)I[s].size(); I[s].push_back(v);
        for (int k = 0; k < DEG; ++k) degI[s][g_adj[v][k]]++;
        if (inI[1 - s][v]) {
            // v was in other's port, now moves to B!
            rem_port(1 - s, v);
            nB++;
        } else {
            add_port(s, v);
        }
    }

    inline void rem_v(int s, int v) {
        inI[s][v] = 0;
        int idx = pos[s][v], last = I[s].back();
        I[s][idx] = last; pos[s][last] = idx; I[s].pop_back(); pos[s][v] = -1;
        for (int k = 0; k < DEG; ++k) degI[s][g_adj[v][k]]--;
        if (inI[1 - s][v]) {
            // v was in B, now becomes other's port!
            nB--;
            add_port(1 - s, v);
        } else {
            rem_port(s, v);
        }
    }
};

int main(int argc, char **argv) {
    init_graph();
    int run_secs = (argc > 1) ? std::atoi(argv[1]) : 180;
    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";
    auto Xref = load_vec(dir + "/base_X.txt");
    auto B0 = load_vec(dir + "/base_B.txt");
    auto H0 = load_vec(dir + "/base_H.txt");
    auto V0 = load_vec(dir + "/base_V.txt");
    auto C367B = load_vec(dir + "/CRYSTAL367_tid6_s1_15_s2_228.txt");
    init_ref_orbits(Xref);

    std::vector<int> I0_base = B0; I0_base.insert(I0_base.end(), H0.begin(), H0.end());
    std::vector<int> I1_base = B0; I1_base.insert(I1_base.end(), V0.begin(), V0.end());

    CavityPair cal; cal.init(I0_base, I1_base);
    printf("[CAVITY-CAL] baseR5: B=%d H=%d V=%d | shad_vol=%d (%.2f/port) union_vol=%d\n",
           cal.nB, cal.nH, cal.nV, cal.shad_vol, (double)cal.shad_vol / cal.nH, cal.union_vol);
    fflush(stdout);

    // Track lowest shadow volume per (sz, b) regime and best BPZ!
    std::atomic<int> min_sv_367_b9{99999}, min_sv_367_b10{99999}, min_sv_367_b12{99999};
    std::atomic<int> min_sv_366_b14{99999}, min_sv_366_b16{99999};
    std::atomic<double> best_rate{3.2588184363};
    std::atomic<int> saved_n{0};
    auto t_start = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int nth = omp_get_num_threads();
        std::mt19937_64 rng(0xDEADBEEF98765432ULL ^ ((uint64_t)tid * 0x9e3779b97f4a7c15ULL));
        CavityPair cp;

        // Regime diversity:
        //   tid % 6 == 0,1: (367,367), b_target = 9..10 (tight!)
        //   tid % 6 == 2,3: (367,367), b_target = 11..14 (collective!)
        //   tid % 6 == 4,5: (366,366), b_target = 14..18 (unjammed!)
        int reg = tid % 6;
        int tgt_sz = (reg < 4) ? 367 : 366;
        int tgt_b = (reg == 0) ? 9 : ((reg == 1) ? 10 : ((reg == 2) ? 12 : ((reg == 3) ? 14 : ((reg == 4) ? 15 : 18))));

        auto reset = [&]() {
            if ((tid / 6) % 3 == 0) {
                cp.init(I0_base, I1_base);
                int k = 1 + (rng() % 8);
                for (int i = 0; i < k; ++i) {
                    int s = rng() & 1;
                    if (!cp.I[s].empty()) cp.rem_v(s, cp.I[s][rng() % cp.I[s].size()]);
                }
            } else if ((tid / 6) % 3 == 1) {
                cp.init(C367B, C367B);
                int k = 6 + (rng() % 14);
                for (int i = 0; i < k; ++i) {
                    int s = rng() & 1;
                    if (!cp.I[s].empty()) cp.rem_v(s, cp.I[s][rng() % cp.I[s].size()]);
                }
            } else {
                cp.init(Xref, Xref);
                int k = 8 + (rng() % 16);
                for (int i = 0; i < k; ++i) {
                    int s = rng() & 1;
                    if (!cp.I[s].empty()) cp.rem_v(s, cp.I[s][rng() % cp.I[s].size()]);
                }
            }
            for (int s = 0; s < 2; ++s) {
                std::vector<int> perm(N5); std::iota(perm.begin(), perm.end(), 0);
                std::shuffle(perm.begin(), perm.end(), rng);
                for (int u : perm) if (!cp.inI[s][u] && cp.degI[s][u] == 0) cp.add_v(s, u);
            }
        };

        // Energy balance: size >> b_gain > shadow_vol!
        // Dropping 1 vertex loses -320; adding 1 port gains +110 while costing ~50..108 shadow_vol * 0.7 = -35..-75!
        double W_sz = 320.0;
        double W_b = 115.0;
        double W_sv = 0.72 + 0.15 * (tid % 3); // ~75 pts per 100 shadow vertices!
        double W_uv = 0.06;                    // softly compacts union volume -> maximizes N!
        double T_hot = 90.0 + 35.0 * (tid % 4);
        double T_cold = 3.0;

        auto sc_fn = [&]() -> double {
            int e0 = std::min((int)cp.I[0].size(), tgt_sz);
            int e1 = std::min((int)cp.I[1].size(), tgt_sz);
            int bmin = std::min(cp.nH, cp.nV);
            int b_eff = std::min(bmin, tgt_b);
            // Tiny reward for extra b beyond tgt_b only if shadow_vol per port is tiny!
            double b_sc = W_b * b_eff + 18.0 * std::max(0, bmin - tgt_b);
            return W_sz * (e0 + e1) + b_sc - W_sv * cp.shad_vol - W_uv * cp.union_vol;
        };

        reset();
        double cur = sc_fn();
        uint64_t step = 0;
        std::vector<int> free_v; free_v.reserve(256);
        int scan_cd = 0;

        while (true) {
            if ((step & 2047) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (el >= run_secs) break;
                if (tid == 0 && (step % 131072 == 0) && step > 0) {
                    printf("[CAVITY t=%.1fs] step=%llu | 367 min_sv: b9=%d b10=%d b12=%d | 366 min_sv: b14=%d b16=%d | best_BPZ=%.10f\n",
                           el, (unsigned long long)step,
                           min_sv_367_b9.load(), min_sv_367_b10.load(), min_sv_367_b12.load(),
                           min_sv_366_b14.load(), min_sv_366_b16.load(), best_rate.load());
                    fflush(stdout);
                }
            }
            step++;
            if (scan_cd > 0) scan_cd--;
            if (step % 250000 == 0) { reset(); cur = sc_fn(); }
            double cyc = (double)(step % 15000) / 15000.0;
            double T = T_cold + (T_hot - T_cold) * 0.5 * (1.0 + std::cos(6.2831853 * cyc));

            int s = rng() & 1;
            int mv = rng() % 100;
            if (mv < 65 && !cp.I[s].empty()) {
                // Bias 50% of moves onto port vertices H/V (or neighbors of ports) to sculpt the cavity!
                int v = cp.I[s][rng() % cp.I[s].size()];
                cp.rem_v(s, v);
                free_v.clear();
                for (int k = 0; k < DEG; ++k) {
                    int u = g_adj[v][k];
                    if (!cp.inI[s][u] && cp.degI[s][u] == 0) free_v.push_back(u);
                }
                if (free_v.empty()) {
                    double ns = sc_fn();
                    if ((int)cp.I[s].size() >= tgt_sz - 3 &&
                        (ns >= cur || std::generate_canonical<double, 24>(rng) < std::exp((ns - cur) / T))) {
                        cur = ns;
                    } else cp.add_v(s, v);
                } else {
                    int u1 = free_v[rng() % free_v.size()];
                    cp.add_v(s, u1);
                    int u2 = -1;
                    for (int cand : free_v) if (cand != u1 && !cp.inI[s][cand] && cp.degI[s][cand] == 0) { u2 = cand; break; }
                    if (u2 >= 0) cp.add_v(s, u2);
                    double ns = sc_fn();
                    if (ns >= cur || std::generate_canonical<double, 24>(rng) < std::exp((ns - cur) / T)) {
                        cur = ns;
                    } else {
                        if (u2 >= 0) cp.rem_v(s, u2);
                        cp.rem_v(s, u1); cp.add_v(s, v);
                    }
                }
            } else if (mv < 82 && (int)cp.I[s].size() < tgt_sz) {
                int st0 = rng() % N5, added = -1;
                for (int j = 0; j < 400; ++j) {
                    int u = (st0 + j) % N5;
                    if (!cp.inI[s][u] && cp.degI[s][u] == 0) { added = u; break; }
                }
                if (added >= 0) { cp.add_v(s, added); cur = sc_fn(); }
            } else if (!cp.I[s].empty()) {
                int v = cp.I[s][rng() % cp.I[s].size()];
                int u_ins = -1;
                for (int tr = 0; tr < 30; ++tr) {
                    int cand = g_adj[v][rng() % DEG];
                    if (!cp.inI[s][cand] && cp.degI[s][cand] == 2) { u_ins = cand; break; }
                }
                if (u_ins >= 0) {
                    int bl[2], nb = 0;
                    for (int k = 0; k < DEG && nb < 2; ++k) if (cp.inI[s][g_adj[u_ins][k]]) bl[nb++] = g_adj[u_ins][k];
                    if (nb == 2) {
                        cp.rem_v(s, bl[0]); cp.rem_v(s, bl[1]); cp.add_v(s, u_ins);
                        int u2 = -1;
                        for (int bi = 0; bi < 2 && u2 < 0; ++bi)
                            for (int k = 0; k < DEG; ++k) {
                                int w = g_adj[bl[bi]][k];
                                if (w != bl[0] && w != bl[1] && !cp.inI[s][w] && cp.degI[s][w] == 0) { u2 = w; break; }
                            }
                        if (u2 >= 0) cp.add_v(s, u2);
                        double ns = sc_fn();
                        if (ns >= cur || std::generate_canonical<double, 24>(rng) < std::exp((ns - cur) / T)) {
                            cur = ns;
                        } else {
                            if (u2 >= 0) cp.rem_v(s, u2);
                            cp.rem_v(s, u_ins); cp.add_v(s, bl[0]); cp.add_v(s, bl[1]);
                        }
                    }
                }
            }

            // Trigger 64.5M ref367 scan whenever shadow volume hits a new record at target regime!
            int s0 = (int)cp.I[0].size(), s1 = (int)cp.I[1].size();
            int bmin = std::min(cp.nH, cp.nV);
            if (scan_cd == 0 && s0 >= tgt_sz && s1 >= tgt_sz) {
                bool is_rec = false;
                if (s0 >= 367 && s1 >= 367) {
                    if (bmin >= 9 && cp.shad_vol < min_sv_367_b9.load()) { min_sv_367_b9.store(cp.shad_vol); is_rec = true; }
                    if (bmin >= 10 && cp.shad_vol < min_sv_367_b10.load()) { min_sv_367_b10.store(cp.shad_vol); is_rec = true; }
                    if (bmin >= 12 && cp.shad_vol < min_sv_367_b12.load()) { min_sv_367_b12.store(cp.shad_vol); is_rec = true; }
                } else if (s0 >= 366 && s1 >= 366) {
                    if (bmin >= 14 && cp.shad_vol < min_sv_366_b14.load()) { min_sv_366_b14.store(cp.shad_vol); is_rec = true; }
                    if (bmin >= 16 && cp.shad_vol < min_sv_366_b16.load()) { min_sv_366_b16.store(cp.shad_vol); is_rec = true; }
                }
                if (is_rec) {
                    scan_cd = 2000;
                    std::vector<int> Bv, Hv, Vv;
                    for (int u : cp.I[0]) { if (cp.inI[1][u]) Bv.push_back(u); else Hv.push_back(u); }
                    for (int u : cp.I[1]) { if (!cp.inI[0][u]) Vv.push_back(u); }
                    ScanRes sr = scan_ref367_single(Hv, Vv);
                    double rb = eval_bpz_fast((int)Bv.size(), sr.best_N, sr.best_A, sr.best_D,
                                              std::min((int)Hv.size(), (int)Vv.size()), (int)Hv.size(), (int)Vv.size());
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                    #pragma omp critical(io_cav)
                    {
                        printf("[CAV-HIT t=%.1fs tid=%d] (|I0|=%d,|I1|=%d) B=%zu H=%zu V=%zu | sv=%d (%.1f/p) uv=%d | 64M-ref: sh=%d c=%d N=%d A=%d D=%d | BPZ=%.10f %s\n",
                               el, tid, s0, s1, Bv.size(), Hv.size(), Vv.size(), cp.shad_vol,
                               (double)cp.shad_vol / std::max(1, bmin), cp.union_vol,
                               sr.min_sh, 367 - sr.min_sh, sr.best_N, sr.best_A, sr.best_D, rb,
                               (rb > WAVE25) ? ">>> WORLD RECORD!! <<<" : "");
                        fflush(stdout);
                        if (rb > best_rate.load() || rb > WAVE25 || sr.min_sh == 0) {
                            if (rb > best_rate.load()) best_rate.store(rb);
                            int sid = ++saved_n;
                            save_witness(dir + "/CAV_WIT_" + std::to_string(sid) + "_b" + std::to_string(bmin) + "_sh" + std::to_string(sr.min_sh) + ".txt",
                                         Bv, Hv, Vv, sr.best_oi, sr.best_t, rb);
                        }
                    }
                }
            }
        }
    }
    printf("[CAVITY DONE] 367 min_sv: b9=%d b10=%d b12=%d | 366 min_sv: b14=%d b16=%d | best_BPZ=%.12f\n",
           min_sv_367_b9.load(), min_sv_367_b10.load(), min_sv_367_b12.load(),
           min_sv_366_b14.load(), min_sv_366_b16.load(), best_rate.load());
    return 0;
}
