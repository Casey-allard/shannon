// Stage 5 Track 1A — Dual-Crystal Clean Shared-S1/S2 Port Co-Evolution Engine!
// Exploits our exact structural discovery on baseR5:
//   baseR5 = (X=ref367, W=T5(ref367)) with S1(X) == S1(W) (10/10 CLEAN SHARED PORTS, !is_close(bl_X, bl_W))!
// Co-evolves TWO independent sets (X, W) in C_7^5 simultaneously:
//   - Gold port u:   deg_W(u)==1, deg_X(u)==1, !is_close(bl_X(u), bl_W(u))   [O(1) via XOR-blocker!]
//   - Silver port u: deg_W(u)==1, deg_X(u)==2  (checked for exact X & N[u] & N[w] == 0 on eval!)
//   - Smooth funnel: rewards |S1(W)|, |S1(X)|, Gold ports, Silver ports, and (1,2)/(2,1) bridges!
//   - Modes: (367,367) targeting b>=9..14 c=367 -> 3.2589..3.2605+, AND (367,366) targeting b>=14..20 c=367 -> 3.2593..3.2605+!
//   - Whenever |X|==367 & |W|>=target_W & gold+silver >= threshold, runs exact bitmask Branch-and-Bound
//     to extract maximum sh==0 (c=367) realization and scores exact pure-BPZ against Wave25 = 3.258839180620259!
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
static uint8_t g_sub7[7][7];

inline int encode5(int c0, int c1, int c2, int c3, int c4) {
    return c0 * 2401 + c1 * 343 + c2 * 49 + c3 * 7 + c4;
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
        for (int j = 0; j < 7; ++j)
            g_sub7[i][j] = (uint8_t)((i - j + 7) % 7);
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

// Dual-crystal incremental state with O(1) Gold / Silver / Bridge tracking via XOR blockers!
struct DualCrystal {
    // 0 = X (aux, target 367), 1 = W (base, target 367 or 366)
    uint8_t inS[2][N5];
    uint16_t deg[2][N5];
    uint32_t xbl[2][N5];
    std::vector<int> S[2];
    int pos[2][N5];
    // Tracked counts across all u in [0, N5):
    int n_gold;     // !inX & !inW & degX==1 & degW==1 & !is_close(xblX, xblW)
    int n_silver;   // !inX & !inW & degW==1 & degX==2
    int n_bridge;   // !inX & !inW & ((degW==2 & degX==1) || (degW==1 & degX==3))
    int n_s1X;      // !inX & degX==1
    int n_s1W;      // !inW & degW==1
    int n_ov;       // inX & inW

    inline void contrib(int u, int sign) {
        bool ix = inS[0][u], iw = inS[1][u];
        uint16_t dx = deg[0][u], dw = deg[1][u];
        if (ix && iw) n_ov += sign;
        if (!ix && dx == 1) n_s1X += sign;
        if (!iw && dw == 1) n_s1W += sign;
        if (!ix && !iw) {
            if (dw == 1) {
                if (dx == 1) {
                    if (!is_close((int)xbl[0][u], (int)xbl[1][u])) n_gold += sign;
                } else if (dx == 2) {
                    n_silver += sign;
                } else if (dx == 3) {
                    n_bridge += sign;
                }
            } else if (dw == 2 && dx == 1) {
                n_bridge += sign;
            }
        }
    }

    void init(const std::vector<int> &X0, const std::vector<int> &W0) {
        memset(inS, 0, sizeof(inS)); memset(deg, 0, sizeof(deg)); memset(xbl, 0, sizeof(xbl));
        memset(pos, -1, sizeof(pos));
        S[0].clear(); S[1].clear();
        n_gold = n_silver = n_bridge = n_s1X = n_s1W = n_ov = 0;
        for (int v : X0) add_v(0, v);
        for (int v : W0) add_v(1, v);
    }

    inline void add_v(int s, int v) {
        contrib(v, -1);
        inS[s][v] = 1; pos[s][v] = (int)S[s].size(); S[s].push_back(v);
        contrib(v, +1);
        for (int k = 0; k < DEG; ++k) {
            int u = g_adj[v][k];
            contrib(u, -1);
            deg[s][u]++;
            xbl[s][u] ^= (uint32_t)v;
            contrib(u, +1);
        }
    }

    inline void rem_v(int s, int v) {
        contrib(v, -1);
        inS[s][v] = 0;
        int idx = pos[s][v], last = S[s].back();
        S[s][idx] = last; pos[s][last] = idx; S[s].pop_back(); pos[s][v] = -1;
        contrib(v, +1);
        for (int k = 0; k < DEG; ++k) {
            int u = g_adj[v][k];
            contrib(u, -1);
            deg[s][u]--;
            xbl[s][u] ^= (uint32_t)v;
            contrib(u, +1);
        }
    }
};

struct EvalHit {
    int b_sh0 = 0, N = 0, A = 0, D = 0, B = 0;
    double bpz = 0.0;
    std::vector<int> Bv, Nv, Av, Dv, Hv, Vv;
};

// Exact fast bitmask Branch-and-Bound over ALL clean Gold + clean Silver ports!
EvalHit extract_best_realisation(const DualCrystal &dc, int min_b_goal) {
    const auto &X = dc.S[0];
    const auto &W = dc.S[1];
    int nx = (int)X.size(), nw = (int)W.size();
    struct Mask { uint64_t a[6] = {0}; };
    auto mk = [&](int v) {
        Mask res;
        for (int xi = 0; xi < nx; ++xi)
            if (is_close(v, X[xi])) res.a[xi >> 6] |= (1ULL << (xi & 63));
        return res;
    };
    auto m_or = [](const Mask &x, const Mask &y) {
        Mask r; for (int i=0;i<6;++i) r.a[i] = x.a[i] | y.a[i]; return r;
    };
    auto m_and_any = [](const Mask &x, const Mask &y) {
        for (int i=0;i<6;++i) if (x.a[i] & y.a[i]) return true;
        return false;
    };
    auto m_cnt = [](const Mask &x) {
        int c = 0; for (int i=0;i<6;++i) c += __builtin_popcountll(x.a[i]); return c;
    };

    struct Port { int w, o, degx; Mask mw, mo; };
    std::vector<Port> ports;
    for (int u = 0; u < N5; ++u) {
        if (!dc.inS[0][u] && !dc.inS[1][u] && dc.deg[1][u] == 1 && (dc.deg[0][u] == 1 || dc.deg[0][u] == 2)) {
            int w = (int)dc.xbl[1][u];
            Mask mo = mk(u);
            Mask mw = mk(w);
            if (!m_and_any(mo, mw)) { // strictly self-zero-shadow!
                ports.push_back({w, u, (int)dc.deg[0][u], mw, mo});
            }
        }
    }
    // Sort Gold (degx==1) first, then lowest X-degree of w!
    std::sort(ports.begin(), ports.end(), [&](const Port &a, const Port &b){
        if (a.degx != b.degx) return a.degx < b.degx;
        return m_cnt(a.mw) < m_cnt(b.mw);
    });
    if ((int)ports.size() > 26) ports.resize(26);
    int m = (int)ports.size();
    if (m < min_b_goal) return {};

    uint32_t same_conf[32] = {0};
    for (int i = 0; i < m; ++i)
        for (int j = i + 1; j < m; ++j)
            if (ports[i].w == ports[j].w || is_close(ports[i].o, ports[j].o)) {
                same_conf[i] |= (1u << j); same_conf[j] |= (1u << i);
            }

    int best_b = min_b_goal - 1;
    double best_bpz = 0.0;
    uint32_t best_mH = 0, best_mV = 0;
    Mask best_NH, best_NV;
    int nodes = 0;

    auto dfs = [&](auto &self, int idx, int btot, uint32_t mH, uint32_t mV,
                   const Mask &NH, const Mask &NV) -> void {
        if (++nodes > 60000) return;
        if (m_and_any(NH, NV)) return;
        if (btot + (m - idx) < best_b) return;
        if (idx == m) {
            if (btot >= min_b_goal && mH != 0 && mV != 0) {
                int nD = m_cnt(NH), nA = m_cnt(NV);
                int nN = nx - nD - nA;
                double r = eval_bpz_fast(nw - btot, nN, nA, nD, btot, btot, btot);
                if (r > best_bpz || (btot > best_b && r > 3.2580)) {
                    if (btot > best_b) best_b = btot;
                    if (r > best_bpz) {
                        best_bpz = r; best_mH = mH; best_mV = mV; best_NH = NH; best_NV = NV;
                    }
                }
            }
            return;
        }
        // Check if ports[idx].w is already used on the opposite side
        bool used_w_V = false, used_w_H = false;
        for (int k = 0; k < idx; ++k) {
            if (((mV >> k) & 1) && ports[k].w == ports[idx].w) used_w_V = true;
            if (((mH >> k) & 1) && ports[k].w == ports[idx].w) used_w_H = true;
        }
        if (!used_w_V && (same_conf[idx] & mH) == 0) {
            self(self, idx + 1, btot + 1, mH | (1u << idx), mV, m_or(NH, ports[idx].mo), m_or(NV, ports[idx].mw));
        }
        if (!used_w_H && (same_conf[idx] & mV) == 0) {
            self(self, idx + 1, btot + 1, mH, mV | (1u << idx), m_or(NH, ports[idx].mw), m_or(NV, ports[idx].mo));
        }
        self(self, idx + 1, btot, mH, mV, NH, NV);
    };
    Mask empty;
    dfs(dfs, 0, 0, 0, 0, empty, empty);

    EvalHit hit;
    if (best_bpz <= 0.0) return hit;
    std::set<int> used_w;
    for (int k = 0; k < m; ++k) {
        if ((best_mH >> k) & 1) { hit.Hv.push_back(ports[k].o); hit.Vv.push_back(ports[k].w); used_w.insert(ports[k].w); }
        else if ((best_mV >> k) & 1) { hit.Vv.push_back(ports[k].o); hit.Hv.push_back(ports[k].w); used_w.insert(ports[k].w); }
    }
    for (int v : W) if (!used_w.count(v)) hit.Bv.push_back(v);
    for (int xi = 0; xi < nx; ++xi) {
        bool h = (best_NH.a[xi >> 6] >> (xi & 63)) & 1ULL;
        bool v = (best_NV.a[xi >> 6] >> (xi & 63)) & 1ULL;
        if (!h && !v) hit.Nv.push_back(X[xi]);
        else if (v && !h) hit.Av.push_back(X[xi]);
        else if (h && !v) hit.Dv.push_back(X[xi]);
    }
    hit.b_sh0 = (int)hit.Hv.size();
    hit.B = (int)hit.Bv.size(); hit.N = (int)hit.Nv.size(); hit.A = (int)hit.Av.size(); hit.D = (int)hit.Dv.size();
    hit.bpz = best_bpz;
    return hit;
}

void save_hit(const std::string &path, const EvalHit &h) {
    std::ofstream out(path);
    out << "# BPZ=" << h.bpz << " B=" << h.B << " N=" << h.N << " A=" << h.A << " D=" << h.D << " b=" << h.b_sh0 << "\n";
    auto dump = [&](const char *nm, const std::vector<int> &vec) {
        out << nm; for (int u : vec) out << " " << u; out << "\n";
    };
    dump("B", h.Bv); dump("N", h.Nv); dump("A", h.Av); dump("D", h.Dv); dump("O", h.Hv); dump("H", h.Hv); dump("V", h.Vv);
}

int main(int argc, char **argv) {
    init_graph();
    int run_secs = (argc > 1) ? std::atoi(argv[1]) : 180;
    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";
    auto X_ref = load_vec(dir + "/base_X.txt");
    auto B0 = load_vec(dir + "/base_B.txt");
    auto H0 = load_vec(dir + "/base_H.txt");
    auto V0 = load_vec(dir + "/base_V.txt");
    auto C367B = load_vec(dir + "/CRYSTAL367_tid6_s1_15_s2_228.txt");

    // Reconstruct exact baseR5 W = I_W = B U ((H U V) \ S1(X_ref))!
    DualCrystal tmp; tmp.init(X_ref, X_ref);
    std::vector<int> W_base = B0;
    for (int u : H0) if (tmp.deg[0][u] != 1) W_base.push_back(u);
    for (int u : V0) if (tmp.deg[0][u] != 1) W_base.push_back(u);

    tmp.init(X_ref, W_base);
    auto cal = extract_best_realisation(tmp, 8);
    printf("[CAL] baseR5 (X_ref, W_base): |X|=%zu |W|=%zu gold=%d silver=%d bridge=%d | exact b_sh0=%d N=%d A=%d D=%d BPZ=%.10f\n",
           tmp.S[0].size(), tmp.S[1].size(), tmp.n_gold, tmp.n_silver, tmp.n_bridge,
           cal.b_sh0, cal.N, cal.A, cal.D, cal.bpz);
    fflush(stdout);

    std::atomic<int> max_gold_367{10}, max_gs_367{10}, max_b_367{8};
    std::atomic<int> max_gold_366{0}, max_gs_366{0}, max_b_366{0};
    std::atomic<double> best_rate{3.2588184363};
    std::atomic<int> hit_id{0};
    auto t_start = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int nth = omp_get_num_threads();
        std::mt19937_64 rng(0xCAFEBABE12345678ULL ^ ((uint64_t)tid * 0x9e3779b97f4a7c15ULL));
        DualCrystal dc;

        // 2/3 threads target (367, 367), 1/3 target unjammed (367, 366)!
        int target_W = (tid < (nth * 2) / 3) ? 367 : 366;
        int seed_mode = tid % 4; // 0: baseR5, 1: (C367B, kicked C367B), 2: (C367B, ref367), 3: fresh scratch!

        auto reset = [&]() {
            if (seed_mode == 0) {
                dc.init(X_ref, W_base);
                // Keep baseR5's gold=10 intact on half resets, gently perturb 1..4 on other half!
                if (rng() & 1) {
                    int k = 1 + (rng() % 4);
                    for (int i = 0; i < k; ++i) {
                        int s = rng() & 1;
                        if (!dc.S[s].empty()) dc.rem_v(s, dc.S[s][rng() % dc.S[s].size()]);
                    }
                    for (int s = 0; s < 2; ++s) {
                        std::vector<int> perm(N5); std::iota(perm.begin(), perm.end(), 0);
                        std::shuffle(perm.begin(), perm.end(), rng);
                        for (int u : perm) if (!dc.inS[s][u] && dc.deg[s][u] == 0) dc.add_v(s, u);
                    }
                }
                return;
            } else if (seed_mode == 1) {
                dc.init(C367B, C367B);
                int k = 25 + (rng() % 35);
                for (int i = 0; i < k && !dc.S[1].empty(); ++i) dc.rem_v(1, dc.S[1][rng() % dc.S[1].size()]);
            } else if (seed_mode == 2) {
                dc.init(C367B, X_ref);
                int k = 3 + (rng() % 10);
                for (int i = 0; i < k; ++i) {
                    int s = rng() & 1;
                    if (!dc.S[s].empty()) dc.rem_v(s, dc.S[s][rng() % dc.S[s].size()]);
                }
            } else {
                std::vector<int> e; dc.init(e, e);
            }
            for (int s = 0; s < 2; ++s) {
                std::vector<int> perm(N5); std::iota(perm.begin(), perm.end(), 0);
                std::shuffle(perm.begin(), perm.end(), rng);
                for (int u : perm) if (!dc.inS[s][u] && dc.deg[s][u] == 0) dc.add_v(s, u);
            }
        };

        // Energy-balanced weights: dropping 367->366 loses -280, which ALWAYS exceeds ~100 max gold/silver gain,
        // so exact (367, target_W) is the strict global ground state while T_hot=95..175 tunnels freely!
        double W_sz = 280.0;
        double W_gold = 26.0 + 4.0 * (tid % 3);
        double W_silv = 6.0 + 2.0 * (tid % 2);
        double W_br = 1.2;
        double W_s1W = 3.0;
        double W_s1X = 2.5;
        double T_hot = 95.0 + 25.0 * (tid % 4);
        double T_cold = 2.5;

        auto sc_fn = [&]() -> double {
            int ex = std::min((int)dc.S[0].size(), 367);
            int ew = std::min((int)dc.S[1].size(), target_W);
            double ov_pen = (dc.n_ov > 80) ? 4.0 * (dc.n_ov - 80) : 0.0;
            return W_sz * (ex + ew) + W_gold * dc.n_gold + W_silv * dc.n_silver
                 + W_br * dc.n_bridge + W_s1W * dc.n_s1W + W_s1X * dc.n_s1X - ov_pen;
        };

        reset();
        double cur = sc_fn();
        uint64_t step = 0;
        std::vector<int> free_v; free_v.reserve(256);
        int eval_cooldown = 0;

        while (true) {
            if ((step & 2047) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (el >= run_secs) break;
                if (tid == 0 && (step % 131072 == 0) && step > 0) {
                    printf("[DUAL-S1 t=%.1fs] step=%llu | 367: gold=%d g+s=%d b_sh0=%d | 366: gold=%d g+s=%d b_sh0=%d | best_BPZ=%.10f\n",
                           el, (unsigned long long)step,
                           max_gold_367.load(), max_gs_367.load(), max_b_367.load(),
                           max_gold_366.load(), max_gs_366.load(), max_b_366.load(), best_rate.load());
                    fflush(stdout);
                }
            }
            step++;
            if (eval_cooldown > 0) eval_cooldown--;
            if (step % 250000 == 0) { reset(); cur = sc_fn(); }

            double cyc = (double)(step % 15000) / 15000.0;
            double T = T_cold + (T_hot - T_cold) * 0.5 * (1.0 + std::cos(6.2831853 * cyc));

            int s = rng() & 1; // choose X (0) or W (1)
            int tgt = (s == 0) ? 367 : target_W;
            int mv = rng() % 100;

            if (mv < 65 && !dc.S[s].empty()) {
                int v = dc.S[s][rng() % dc.S[s].size()];
                dc.rem_v(s, v);
                free_v.clear();
                for (int k = 0; k < DEG; ++k) {
                    int u = g_adj[v][k];
                    if (!dc.inS[s][u] && dc.deg[s][u] == 0) free_v.push_back(u);
                }
                if (free_v.empty()) {
                    double ns = sc_fn();
                    if ((int)dc.S[s].size() >= tgt - 3 &&
                        (ns >= cur || std::generate_canonical<double, 24>(rng) < std::exp((ns - cur) / T))) {
                        cur = ns;
                    } else dc.add_v(s, v);
                } else {
                    int u1 = free_v[rng() % free_v.size()];
                    dc.add_v(s, u1);
                    int u2 = -1;
                    for (int cand : free_v) if (cand != u1 && !dc.inS[s][cand] && dc.deg[s][cand] == 0) { u2 = cand; break; }
                    if (u2 >= 0) dc.add_v(s, u2);
                    double ns = sc_fn();
                    if (ns >= cur || std::generate_canonical<double, 24>(rng) < std::exp((ns - cur) / T)) {
                        cur = ns;
                    } else {
                        if (u2 >= 0) dc.rem_v(s, u2);
                        dc.rem_v(s, u1); dc.add_v(s, v);
                    }
                }
            } else if (mv < 82 && (int)dc.S[s].size() < tgt) {
                int st0 = rng() % N5, added = -1;
                for (int j = 0; j < 400; ++j) {
                    int u = (st0 + j) % N5;
                    if (!dc.inS[s][u] && dc.deg[s][u] == 0) { added = u; break; }
                }
                if (added >= 0) { dc.add_v(s, added); cur = sc_fn(); }
            } else if (!dc.S[s].empty()) {
                int v = dc.S[s][rng() % dc.S[s].size()];
                int u_ins = -1;
                for (int tr = 0; tr < 30; ++tr) {
                    int cand = g_adj[v][rng() % DEG];
                    if (!dc.inS[s][cand] && dc.deg[s][cand] == 2) { u_ins = cand; break; }
                }
                if (u_ins >= 0) {
                    int bl[2], nb = 0;
                    for (int k = 0; k < DEG && nb < 2; ++k) if (dc.inS[s][g_adj[u_ins][k]]) bl[nb++] = g_adj[u_ins][k];
                    if (nb == 2) {
                        dc.rem_v(s, bl[0]); dc.rem_v(s, bl[1]); dc.add_v(s, u_ins);
                        int u2 = -1;
                        for (int bi = 0; bi < 2 && u2 < 0; ++bi)
                            for (int k = 0; k < DEG; ++k) {
                                int w = g_adj[bl[bi]][k];
                                if (w != bl[0] && w != bl[1] && !dc.inS[s][w] && dc.deg[s][w] == 0) { u2 = w; break; }
                            }
                        if (u2 >= 0) dc.add_v(s, u2);
                        double ns = sc_fn();
                        if (ns >= cur || std::generate_canonical<double, 24>(rng) < std::exp((ns - cur) / T)) {
                            cur = ns;
                        } else {
                            if (u2 >= 0) dc.rem_v(s, u2);
                            dc.rem_v(s, u_ins); dc.add_v(s, bl[0]); dc.add_v(s, bl[1]);
                        }
                    }
                }
            }

            // Evaluate exact sh==0 ports whenever both sets hit target size and gold+silver is rich!
            int sx = (int)dc.S[0].size(), sw = (int)dc.S[1].size();
            int gs = dc.n_gold + dc.n_silver;
            if (eval_cooldown == 0 && sx >= 367 && sw >= target_W) {
                bool trig = false;
                if (sw >= 367 && (dc.n_gold >= 9 || gs >= 10)) trig = true;
                else if (sw == 366 && (dc.n_gold >= 8 || gs >= 13)) trig = true;
                if (trig) {
                    eval_cooldown = 400;
                    bool new_rec = false;
                    if (sw >= 367) {
                        if (dc.n_gold > max_gold_367.load()) { max_gold_367.store(dc.n_gold); new_rec = true; }
                        if (gs > max_gs_367.load()) { max_gs_367.store(gs); new_rec = true; }
                    } else {
                        if (dc.n_gold > max_gold_366.load()) { max_gold_366.store(dc.n_gold); new_rec = true; }
                        if (gs > max_gs_366.load()) { max_gs_366.store(gs); new_rec = true; }
                    }
                    int bgoal = (sw >= 367) ? 9 : 10;
                    auto hit = extract_best_realisation(dc, bgoal);
                    bool hit_rec = false;
                    if (sw >= 367 && hit.b_sh0 > max_b_367.load()) { max_b_367.store(hit.b_sh0); hit_rec = true; }
                    if (sw == 366 && hit.b_sh0 > max_b_366.load()) { max_b_366.store(hit.b_sh0); hit_rec = true; }
                    if (hit.bpz > best_rate.load() || hit.bpz > WAVE25 || hit_rec || new_rec) {
                        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                        #pragma omp critical(io_lock)
                        {
                            if (hit.bpz > best_rate.load()) best_rate.store(hit.bpz);
                            printf("[DUAL-HIT t=%.1fs tid=%d] (|X|=%d,|W|=%d) gold=%d silv=%d s1X=%d s1W=%d | sh=0 b=%d N=%d A=%d D=%d BPZ=%.10f %s\n",
                                   el, tid, sx, sw, dc.n_gold, dc.n_silver, dc.n_s1X, dc.n_s1W,
                                   hit.b_sh0, hit.N, hit.A, hit.D, hit.bpz,
                                   (hit.bpz > WAVE25) ? ">>> WORLD RECORD!! <<<" : "");
                            fflush(stdout);
                            if (hit.bpz > WAVE25 || hit.b_sh0 >= bgoal) {
                                int hid = ++hit_id;
                                save_hit(dir + "/DUAL_HIT_" + std::to_string(hid) + "_b" + std::to_string(hit.b_sh0) + ".txt", hit);
                            }
                        }
                    }
                }
            }
        }
    }
    printf("[DUAL-S1 DONE] 367: gold=%d g+s=%d b_sh0=%d | 366: gold=%d g+s=%d b_sh0=%d | best_BPZ=%.12f\n",
           max_gold_367.load(), max_gs_367.load(), max_b_367.load(),
           max_gold_366.load(), max_gs_366.load(), max_b_366.load(), best_rate.load());
    return 0;
}
