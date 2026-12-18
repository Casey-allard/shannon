// Stage 5 Track 1A — 32-Thread Full-Graph (16,807-Vertex, ZERO Frozen Bulk!) Co-Evolution Engine
// Simultaneously co-evolves (I0, I1, X) in C_7^5 using O(5) incremental shadow updates +
// parallel tempering / breakout local search to shatter Wave25Lower (3.2588391806)!
//
// Seeds:
//   - baseR5 (b=8, c=367, sh=0)
//   - b=9 (baseR5 + 12277, sh=1 -> 1 vertex away from world record!)
//   - b=10 (baseR5 + 12277 + 13358, sh=2 -> 2 vertices away from world record!)
//   - random/spatial-slab perturbations with both fixed-X=ref367 and free-X modes!
//
// Build: TMPDIR=... g++ -O3 -march=native -fopenmp -std=c++20 coevolve_3set.cpp -o coevolve_3set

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
#include <omp.h>
#include <random>
#include <set>
#include <string>
#include <vector>

static constexpr int N5 = 16807;
static constexpr int DEG = 242;
static constexpr double WAVE25 = 3.258839180620259;

static int g_nbr[N5][243];
static int g_adj[N5][DEG];
static uint8_t g_coords[N5][5];

inline int encode5(int c0, int c1, int c2, int c3, int c4) {
    return c0 * 2401 + c1 * 343 + c2 * 49 + c3 * 7 + c4;
}

void init_graph() {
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
    std::vector<int> v;
    int x;
    while (in >> x) v.push_back(x);
    return v;
}

// Fast accurate BPZ evaluator (pure S2a/S3b/C2 up to k=26 -> d=260)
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
        lout = la + lb + norm(r);
        return r;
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
        lout = la + lb + lc + norm(r);
        return r;
    };
    auto eval_c2 = [&](const W &w, double lw) {
        double best_v = 0.0;
        W ws = sig(w);
        const W *arr[2] = {&w, &ws};
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                const W &a = *arr[i], &b = *arr[j];
                double val = a.v[0]*b.v[0] + a.v[1]*b.v[6] + a.v[2]*b.v[5] + a.v[3]*b.v[6]
                           + a.v[5]*b.v[3] + a.v[6]*b.v[1] + a.v[6]*b.v[2];
                if (val > best_v) best_v = val;
            }
        return 2.0 * lw + std::log(best_v);
    };

    const int MAXK = 24;
    W pool[MAXK + 1];
    double lpool[MAXK + 1];
    W w1{{(double)B, (double)N, (double)A, (double)D, (double)O, (double)H, (double)V}};
    pool[1] = w1; lpool[1] = norm(pool[1]);

    for (int k = 2; k <= MAXK; ++k) {
        double best_lc2 = -1e300;
        W best_w; double best_lw = 0.0;
        for (int i = 1; i <= k / 2; ++i) {
            int j = k - i;
            double lo;
            W w = s2a(pool[i], lpool[i], pool[j], lpool[j], lo);
            double lc2 = eval_c2(w, lo);
            if (lc2 > best_lc2) { best_lc2 = lc2; best_w = w; best_lw = lo; }
            W ws = s2a(sig(pool[i]), lpool[i], pool[j], lpool[j], lo);
            double lc2s = eval_c2(ws, lo);
            if (lc2s > best_lc2) { best_lc2 = lc2s; best_w = ws; best_lw = lo; }
        }
        for (int i = 1; i <= k / 3; ++i) {
            for (int j = i; j <= (k - i) / 2; ++j) {
                int m = k - i - j;
                double lo;
                W w = s3b(pool[i], lpool[i], pool[j], lpool[j], pool[m], lpool[m], lo);
                double lc2 = eval_c2(w, lo);
                if (lc2 > best_lc2) { best_lc2 = lc2; best_w = w; best_lw = lo; }
            }
        }
        pool[k] = best_w; lpool[k] = best_lw;
        double rate = std::exp(best_lc2 / (10.0 * k));
        if (rate > best) best = rate;
    }
    return best;
}

// Co-evolution state maintaining 3 exact independent sets: I0, I1, X!
// Every update is O(243) exact with incrementally tracked |B|, |H|, |V|, |X|, shad_hits, N_clean!
struct TriState {
    uint8_t in0[N5], in1[N5], inX[N5];
    uint16_t deg0[N5], deg1[N5], degX[N5]; // open-neighbor counts in I0, I1, X
    uint16_t cntH[N5], cntV[N5];           // closed-neighbor counts from H = I0\I1 and V = I1\I0
    std::vector<int> S0, S1, SX;
    int pos0[N5], pos1[N5], posX[N5];
    int szB, szH, szV, szX;
    int shad_hits; // |{x in X : cntH[x] > 0 && cntV[x] > 0}|
    int N_clean;   // |{x in X : cntH[x] == 0 && cntV[x] == 0}|

    void init(const std::vector<int> &i0, const std::vector<int> &i1, const std::vector<int> &ix) {
        memset(in0, 0, sizeof(in0)); memset(in1, 0, sizeof(in1)); memset(inX, 0, sizeof(inX));
        memset(deg0, 0, sizeof(deg0)); memset(deg1, 0, sizeof(deg1)); memset(degX, 0, sizeof(degX));
        memset(cntH, 0, sizeof(cntH)); memset(cntV, 0, sizeof(cntV));
        memset(pos0, -1, sizeof(pos0)); memset(pos1, -1, sizeof(pos1)); memset(posX, -1, sizeof(posX));
        S0.clear(); S1.clear(); SX.clear();
        szB = szH = szV = szX = shad_hits = N_clean = 0;
        for (int v : ix) add_X(v);
        for (int v : i0) add_0(v);
        for (int v : i1) add_1(v);
    }

    inline void delta_H(int v, int d) {
        for (int k = 0; k < 243; ++k) {
            int u = g_nbr[v][k];
            uint16_t oldH = cntH[u];
            uint16_t newH = (uint16_t)(oldH + d);
            cntH[u] = newH;
            if (inX[u]) {
                uint16_t cV = cntV[u];
                if (oldH == 0 && newH > 0) {
                    if (cV == 0) N_clean--;
                    else shad_hits++;
                } else if (oldH > 0 && newH == 0) {
                    if (cV == 0) N_clean++;
                    else shad_hits--;
                }
            }
        }
    }

    inline void delta_V(int v, int d) {
        for (int k = 0; k < 243; ++k) {
            int u = g_nbr[v][k];
            uint16_t oldV = cntV[u];
            uint16_t newV = (uint16_t)(oldV + d);
            cntV[u] = newV;
            if (inX[u]) {
                uint16_t cH = cntH[u];
                if (oldV == 0 && newV > 0) {
                    if (cH == 0) N_clean--;
                    else shad_hits++;
                } else if (oldV > 0 && newV == 0) {
                    if (cH == 0) N_clean++;
                    else shad_hits--;
                }
            }
        }
    }

    inline void add_0(int v) {
        in0[v] = 1; pos0[v] = (int)S0.size(); S0.push_back(v);
        for (int k = 0; k < DEG; ++k) deg0[g_adj[v][k]]++;
        if (in1[v]) { szV--; szB++; delta_V(v, -1); }
        else        { szH++; delta_H(v, +1); }
    }

    inline void rem_0(int v) {
        in0[v] = 0;
        int idx = pos0[v], last = S0.back();
        S0[idx] = last; pos0[last] = idx; S0.pop_back(); pos0[v] = -1;
        for (int k = 0; k < DEG; ++k) deg0[g_adj[v][k]]--;
        if (in1[v]) { szB--; szV++; delta_V(v, +1); }
        else        { szH--; delta_H(v, -1); }
    }

    inline void add_1(int v) {
        in1[v] = 1; pos1[v] = (int)S1.size(); S1.push_back(v);
        for (int k = 0; k < DEG; ++k) deg1[g_adj[v][k]]++;
        if (in0[v]) { szH--; szB++; delta_H(v, -1); }
        else        { szV++; delta_V(v, +1); }
    }

    inline void rem_1(int v) {
        in1[v] = 0;
        int idx = pos1[v], last = S1.back();
        S1[idx] = last; pos1[last] = idx; S1.pop_back(); pos1[v] = -1;
        for (int k = 0; k < DEG; ++k) deg1[g_adj[v][k]]--;
        if (in0[v]) { szB--; szH++; delta_H(v, +1); }
        else        { szV--; delta_V(v, -1); }
    }

    inline void add_X(int v) {
        inX[v] = 1; posX[v] = (int)SX.size(); SX.push_back(v); szX++;
        for (int k = 0; k < DEG; ++k) degX[g_adj[v][k]]++;
        if (cntH[v] > 0 && cntV[v] > 0) shad_hits++;
        else if (cntH[v] == 0 && cntV[v] == 0) N_clean++;
    }

    inline void rem_X(int v) {
        inX[v] = 0; szX--;
        int idx = posX[v], last = SX.back();
        SX[idx] = last; posX[last] = idx; SX.pop_back(); posX[v] = -1;
        for (int k = 0; k < DEG; ++k) degX[g_adj[v][k]]--;
        if (cntH[v] > 0 && cntV[v] > 0) shad_hits--;
        else if (cntH[v] == 0 && cntV[v] == 0) N_clean--;
    }

    // Score of state (higher = better!)
    // Also supports dropping shad_hits vertices from X to compute exact legal Realisation immediately!
    inline int64_t legal_c2(int &out_B, int &out_N, int &out_A, int &out_D, int &out_H, int &out_V) const {
        out_B = szB;
        int h = szH, v = szV;
        int N = N_clean, A = 0, D = 0;
        for (int x : SX) {
            bool ch = cntH[x] > 0, cv = cntV[x] > 0;
            if (ch && cv) continue; // dropped shadow vertex
            if (cv && !ch) A++;
            else if (ch && !cv) D++;
        }
        if (v > h) { std::swap(h, v); std::swap(A, D); }
        out_N = N; out_A = A; out_D = D; out_H = h; out_V = v;
        return (int64_t)out_B * out_B + (int64_t)h * (2 * N + A + D) + (int64_t)v * (A + D);
    }

    void save_witness(const std::string &path, double rate) const {
        std::vector<int> B, H, V, N_s, A_s, D_s;
        for (int u : S0) { if (in1[u]) B.push_back(u); else H.push_back(u); }
        for (int u : S1) { if (!in0[u]) V.push_back(u); }
        for (int x : SX) {
            bool ch = cntH[x] > 0, cv = cntV[x] > 0;
            if (ch && cv) continue;
            if (!ch && !cv) N_s.push_back(x);
            else if (cv) A_s.push_back(x);
            else D_s.push_back(x);
        }
        if (V.size() > H.size()) { std::swap(H, V); std::swap(A_s, D_s); }
        std::sort(B.begin(), B.end()); std::sort(H.begin(), H.end()); std::sort(V.begin(), V.end());
        std::sort(N_s.begin(), N_s.end()); std::sort(A_s.begin(), A_s.end()); std::sort(D_s.begin(), D_s.end());
        std::ofstream out(path);
        out << "# pure_BPZ=" << rate << " B=" << B.size() << " N=" << N_s.size()
            << " A=" << A_s.size() << " D=" << D_s.size()
            << " H=" << H.size() << " V=" << V.size() << "\n";
        auto dump = [&](const char *nm, const std::vector<int> &vec) {
            out << nm; for (int u : vec) out << " " << u; out << "\n";
        };
        dump("B", B); dump("N", N_s); dump("A", A_s); dump("D", D_s); dump("O", H); dump("H", H); dump("V", V);
    }
};

int main(int argc, char **argv) {
    init_graph();
    int run_secs = (argc > 1) ? std::atoi(argv[1]) : 180;
    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";
    auto B0 = load_vec(dir + "/base_B.txt");
    auto H0 = load_vec(dir + "/base_H.txt");
    auto V0 = load_vec(dir + "/base_V.txt");
    auto X0 = load_vec(dir + "/base_X.txt");

    std::vector<int> I0_base = B0; I0_base.insert(I0_base.end(), H0.begin(), H0.end());
    std::vector<int> I1_base = B0; I1_base.insert(I1_base.end(), V0.begin(), V0.end());

    // Build b=9 and b=10 near-miss seeds (only 1 and 2 shadow hits away from world record!)
    std::vector<int> I0_b9 = I0_base;
    I0_b9.erase(std::remove(I0_b9.begin(), I0_b9.end(), 14328), I0_b9.end());
    I0_b9.push_back(12277);

    std::vector<int> I0_b10 = I0_b9;
    I0_b10.erase(std::remove(I0_b10.begin(), I0_b10.end(), 13016), I0_b10.end());
    I0_b10.push_back(13358);

    // Quick sanity check on seeds
    {
        TriState ts;
        ts.init(I0_base, I1_base, X0);
        int b, n, a, d, h, v;
        int64_t c2 = ts.legal_c2(b, n, a, d, h, v);
        printf("[COEV-INIT] baseR5: B=%d H=%d V=%d X=%d sh=%d N=%d A=%d D=%d 10D=%lld BPZ=%.10f\n",
               b, h, v, ts.szX, ts.shad_hits, n, a, d, (long long)c2, eval_bpz_fast(b,n,a,d,h,h,v));
        ts.init(I0_b9, I1_base, X0);
        c2 = ts.legal_c2(b, n, a, d, h, v);
        printf("[COEV-INIT] b9-seed: B=%d H=%d V=%d X=%d sh=%d N=%d A=%d D=%d 10D=%lld\n",
               b, h, v, ts.szX, ts.shad_hits, n, a, d, (long long)c2);
        ts.init(I0_b10, I1_base, X0);
        c2 = ts.legal_c2(b, n, a, d, h, v);
        printf("[COEV-INIT] b10-seed: B=%d H=%d V=%d X=%d sh=%d N=%d A=%d D=%d 10D=%lld\n",
               b, h, v, ts.szX, ts.shad_hits, n, a, d, (long long)c2);
        fflush(stdout);
    }

    printf("[COEV] Launching parallel full-graph (I0, I1, X) SA/Tabu co-evolution for %ds...\n", run_secs);
    fflush(stdout);

    std::atomic<double> best_rate{3.2588184363};
    std::atomic<int64_t> best_10d{134753};
    std::atomic<int> win_count{0};
    auto t_start = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int nthr = omp_get_num_threads();
        std::mt19937_64 rng(0x517cc1b727220a95ULL ^ ((uint64_t)tid * 0x9e3779b97f4a7c15ULL) ^ 2026);
        TriState st;

        // Thread portfolio:
        // mode 0 (25%): X FIXED = ref367, start from baseR5/b9/b10, tight high-N / b>=9..18 SA
        // mode 1 (25%): ALL THREE (I0, I1, X) FREE! Start from b9/b10 near-misses, repair sh=1,2 -> sh=0!
        // mode 2 (25%): X FIXED = ref367, sacrificial |I1| in [364..367], push high b0 in [16..36] (1-step 10D & BPZ!)
        // mode 3 (25%): ALL THREE FREE, heavy breakout perturbations + large-b spatial interface moves!
        int mode = tid % 4;
        bool fix_X = (mode == 0 || mode == 2);

        // Temperature schedule across threads within same mode
        double T_base = 8.0 * std::pow(1.45, (tid / 4) % 5);
        double W_size0 = 450.0;
        double W_size1 = (mode == 2) ? 260.0 : 450.0; // mode 2 allows sacrificial 365/366 I1 for huge b0!
        double W_sizeX = 480.0;
        double W_shad  = (mode == 1) ? 520.0 : 420.0;
        double W_b     = (mode == 2) ? 45.0  : ((mode == 3) ? 35.0 : 28.0);
        double W_N     = 2.5;

        auto score_fn = [&]() -> double {
            int s0 = (int)st.S0.size(), s1 = (int)st.S1.size(), sX = st.szX;
            // Effective c = sX - shad_hits
            double sc = W_size0 * s0 + W_size1 * s1 + W_sizeX * sX - W_shad * st.shad_hits;
            // Bonus for large b0, b1 (capped softly so it doesn't explode N)
            int b_eff = std::min(st.szH, 36) + std::min(st.szV, 36);
            sc += W_b * b_eff + W_N * st.N_clean;
            // Extra quadratic bonus matching C2_asym surplus!
            int b0 = std::max(st.szH, st.szV), b1 = std::min(st.szH, st.szV);
            int c_eff = sX - st.shad_hits;
            double surplus = (double)st.szB * st.szB + (double)b0 * (2.0 * st.N_clean + (c_eff - st.N_clean)) + (double)b1 * (c_eff - st.N_clean) - 134689.0;
            sc += 0.35 * surplus;
            return sc;
        };

        auto reset_seed = [&](int ep) {
            if (mode == 1 || (ep % 3 == 1)) {
                if (ep & 1) st.init(I0_b9, I1_base, X0);
                else        st.init(I0_b10, I1_base, X0);
            } else if (ep % 3 == 0) {
                st.init(I0_base, I1_base, X0);
            } else {
                // Perturbed baseR5: drop 8..20 localized vertices of I1 (and optionally I0) and refill
                st.init(I0_base, I1_base, X0);
                int k = 6 + (rng() % 18);
                int center = st.S1[rng() % st.S1.size()];
                // Drop k vertices of S1 closest in Hamming/L1 to center
                std::vector<std::pair<int,int>> ds;
                for (int u : st.S1) {
                    int d = 0;
                    for (int i=0;i<5;++i) { int df = std::abs((int)g_coords[u][i]-(int)g_coords[center][i]); d += std::min(df, 7-df); }
                    ds.push_back({d, u});
                }
                std::sort(ds.begin(), ds.end());
                for (int i = 0; i < k && i < (int)ds.size(); ++i) st.rem_1(ds[i].second);
            }
        };

        reset_seed(tid);
        double cur_sc = score_fn();
        uint64_t step = 0;
        int ep = tid;
        std::vector<int> free_v, one_v;
        free_v.reserve(512); one_v.reserve(2048);

        while (true) {
            if ((step & 1023) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (el >= run_secs) break;
                if (tid == 0 && (step % 65536 == 0) && step > 0) {
                    printf("[COEV t=%.1fs] step=%llu best_10D=%lld best_BPZ=%.10f wins=%d\n",
                           el, (unsigned long long)step, (long long)best_10d.load(), best_rate.load(), win_count.load());
                    fflush(stdout);
                }
            }
            step++;

            // Periodic restart every 80,000 steps
            if (step % 80000 == 0) {
                reset_seed(++ep);
                cur_sc = score_fn();
            }

            // Pick which set to mutate: 0=I0, 1=I1, 2=X (if !fix_X), 3=JOINT (move vertex in BOTH I0 & I1 = bulk move!)
            int r_set = rng() % 100;
            int which;
            if (fix_X) {
                which = (r_set < 45) ? 0 : ((r_set < 90) ? 1 : 3);
            } else {
                which = (r_set < 32) ? 0 : ((r_set < 64) ? 1 : ((r_set < 90) ? 2 : 3));
            }

            // Cosine temperature cycling for basin hopping
            double phase = (double)(step % 8000) / 8000.0;
            double T = T_base * (0.15 + 0.85 * (0.5 * (1.0 + std::cos(6.2831853 * phase))));

            // Execute targeted 1-swap, add, or drop move!
            if (which == 3) {
                // Bulk 1-swap: swap v in B with u having deg0[u]==1, deg1[u]==1 and unique blocker == v!
                int v = st.S0[rng() % st.S0.size()];
                if (!st.in1[v]) continue;
                // Find neighbor u of v with deg0[u]==1 and deg1[u]==1
                int cand = -1;
                int start_k = rng() % DEG;
                for (int kk = 0; kk < DEG; ++kk) {
                    int u = g_adj[v][(start_k + kk) % DEG];
                    if (!st.in0[u] && !st.in1[u] && st.deg0[u] == 1 && st.deg1[u] == 1) {
                        cand = u; break;
                    }
                }
                if (cand < 0) continue;
                st.rem_0(v); st.rem_1(v);
                st.add_0(cand); st.add_1(cand);
                double nsc = score_fn();
                if (nsc >= cur_sc || std::generate_canonical<double, 24>(rng) < std::exp((nsc - cur_sc) / T)) {
                    cur_sc = nsc;
                } else {
                    st.rem_0(cand); st.rem_1(cand);
                    st.add_0(v); st.add_1(v);
                }
            } else {
                // Mutate set `which` (0=I0, 1=I1, 2=X)
                const auto &vec = (which == 0) ? st.S0 : ((which == 1) ? st.S1 : st.SX);
                const uint8_t *inS = (which == 0) ? st.in0 : ((which == 1) ? st.in1 : st.inX);
                const uint16_t *degS = (which == 0) ? st.deg0 : ((which == 1) ? st.deg1 : st.degX);
                auto do_add = [&](int u) { if (which==0) st.add_0(u); else if (which==1) st.add_1(u); else st.add_X(u); };
                auto do_rem = [&](int u) { if (which==0) st.rem_0(u); else if (which==1) st.rem_1(u); else st.rem_X(u); };

                // Choose a seed vertex v in vec (with 30% bias toward vertices causing shadow hits!)
                int v = vec[rng() % vec.size()];
                if (st.shad_hits > 0 && (rng() % 100) < 35) {
                    if (which == 2) {
                        for (int tr = 0; tr < 12; ++tr) {
                            int cand = st.SX[rng() % st.SX.size()];
                            if (st.cntH[cand] > 0 && st.cntV[cand] > 0) { v = cand; break; }
                        }
                    } else {
                        // Pick a vertex in H or V touching a shadow hit!
                        for (int tr = 0; tr < 12; ++tr) {
                            int cand = vec[rng() % vec.size()];
                            if ((which == 0 && !st.in1[cand]) || (which == 1 && !st.in0[cand])) { v = cand; break; }
                        }
                    }
                }

                // 3-way move:
                // (A) Direct add of a 0-blocker neighbor of v? Wait: if degS==0 anywhere, sample random u or check nbrs!
                // (B) 1-for-1 swap of v with a degS==1 neighbor u of v (or 1-for-2 if two free after removing v!)
                // (C) Remove v (if |S| > 362) and greedily add any 0-blocker neighbors of v!
                int mv = rng() % 100;
                if (mv < 70) {
                    // 1-for-1 (or 1-for-2!) swap centered at v!
                    do_rem(v);
                    free_v.clear();
                    for (int k = 0; k < DEG; ++k) {
                        int u = g_adj[v][k];
                        if (!inS[u] && degS[u] == 0) free_v.push_back(u);
                    }
                    if (free_v.empty()) {
                        // Maybe accept pure drop if |S| > 363 to enable 2-for-2 Kempe!
                        double nsc = score_fn();
                        if ((int)vec.size() >= 363 &&
                            (nsc >= cur_sc || std::generate_canonical<double, 24>(rng) < std::exp((nsc - cur_sc) / T))) {
                            cur_sc = nsc;
                        } else {
                            do_add(v);
                        }
                    } else {
                        // Pick best among up to 6 candidates in free_v (or greedy 2-add if non-adjacent pair exists!)
                        int u1 = free_v[rng() % free_v.size()];
                        do_add(u1);
                        int u2 = -1;
                        if (free_v.size() >= 2) {
                            for (int cand : free_v) {
                                if (cand != u1 && !inS[cand] && degS[cand] == 0) { u2 = cand; break; }
                            }
                            if (u2 >= 0) do_add(u2);
                        }
                        double nsc = score_fn();
                        if (nsc >= cur_sc || std::generate_canonical<double, 24>(rng) < std::exp((nsc - cur_sc) / T)) {
                            cur_sc = nsc;
                        } else {
                            if (u2 >= 0) do_rem(u2);
                            do_rem(u1);
                            do_add(v);
                        }
                    }
                } else {
                    // Try adding a random free vertex if |S| < 367, else 2-vertex Kempe swap!
                    if ((int)vec.size() < 367) {
                        int added = -1;
                        int start_u = rng() % N5;
                        for (int j = 0; j < 256; ++j) {
                            int u = (start_u + j) % N5;
                            if (!inS[u] && degS[u] == 0) { added = u; break; }
                        }
                        if (added >= 0) {
                            do_add(added);
                            cur_sc = score_fn();
                        }
                    } else {
                        // Force-insert a random vertex u with degS[u] == 2 (2-for-2 Kempe!)
                        int u_ins = -1;
                        for (int tr = 0; tr < 40; ++tr) {
                            int cand = g_adj[v][rng() % DEG];
                            if (!inS[cand] && degS[cand] == 2) { u_ins = cand; break; }
                        }
                        if (u_ins >= 0) {
                            int bl[2], nb = 0;
                            for (int k = 0; k < DEG && nb < 2; ++k) {
                                int w = g_adj[u_ins][k];
                                if (inS[w]) bl[nb++] = w;
                            }
                            if (nb == 2) {
                                do_rem(bl[0]); do_rem(bl[1]);
                                do_add(u_ins);
                                // Try to add a second free vertex from nbrs of bl[0], bl[1]!
                                int u2 = -1;
                                for (int bi = 0; bi < 2 && u2 < 0; ++bi) {
                                    for (int k = 0; k < DEG; ++k) {
                                        int w = g_adj[bl[bi]][k];
                                        if (w != bl[0] && w != bl[1] && !inS[w] && degS[w] == 0) { u2 = w; break; }
                                    }
                                }
                                if (u2 >= 0) do_add(u2);
                                double nsc = score_fn();
                                if (nsc >= cur_sc || std::generate_canonical<double, 24>(rng) < std::exp((nsc - cur_sc) / T)) {
                                    cur_sc = nsc;
                                } else {
                                    if (u2 >= 0) do_rem(u2);
                                    do_rem(u_ins);
                                    do_add(bl[0]); do_add(bl[1]);
                                }
                            }
                        }
                    }
                }
            }

            // Evaluate exact legal Realisation whenever sizes are high and shad_hits is tiny!
            int c_eff = st.szX - st.shad_hits;
            if ((int)st.S0.size() >= 366 && (int)st.S1.size() >= 364 && c_eff >= 365 &&
                st.szH >= 8 && st.szV >= 8) {
                int b, n, a, d, h, v;
                int64_t c2 = st.legal_c2(b, n, a, d, h, v);
                if (c2 > best_10d.load() || (c_eff == 367 && (h >= 9 || n >= 324)) || c2 >= 134753) {
                    double r_bpz = eval_bpz_fast(b, n, a, d, h, h, v);
                    bool improved = false;
                    if (r_bpz > best_rate.load() + 1e-11) {
                        #pragma omp critical(rec_lock)
                        {
                            if (r_bpz > best_rate.load() + 1e-11) {
                                best_rate.store(r_bpz);
                                improved = true;
                            }
                        }
                    }
                    if (c2 > best_10d.load()) {
                        #pragma omp critical(rec_lock)
                        {
                            if (c2 > best_10d.load()) {
                                best_10d.store(c2);
                                improved = true;
                            }
                        }
                    }
                    if (improved || r_bpz > WAVE25 || c2 >= 135092) {
                        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                        #pragma omp critical(io_lock)
                        {
                            int wid = ++win_count;
                            printf("[COEV-HIT#%d t=%.1fs tid=%d mode=%d] |I0|=%d |I1|=%d c=%d(sh=%d) B=%d H=%d V=%d N=%d A=%d D=%d | 10D=%lld | pure-BPZ=%.12f %s\n",
                                   wid, el, tid, mode, (int)st.S0.size(), (int)st.S1.size(), c_eff, st.shad_hits,
                                   b, h, v, n, a, d, (long long)c2, r_bpz,
                                   (r_bpz > WAVE25 || c2 >= 135092) ? ">>> WORLD RECORD BREAKTHROUGH!! <<<" : "");
                            fflush(stdout);
                            st.save_witness(dir + "/COEV_HIT_" + std::to_string(wid) + ".txt", r_bpz);
                        }
                    }
                }
            }
        }
    }

    double tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    printf("[COEV DONE] elapsed=%.1fs best_10D=%lld best_pure_BPZ=%.12f (Wave25=%.12f) hits=%d\n",
           tot, (long long)best_10d.load(), best_rate.load(), WAVE25, win_count.load());
    fflush(stdout);
    return 0;
}
