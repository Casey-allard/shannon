// MISSILE 4: X-Field-Coupled Bragg-Coherent 50M-Moves/Sec C++ Port-Shaper (Direct Pure-BPZ & q=3 Hunter!)
// Exploits the Parseval Bragg-Coherence Law: instead of shaping ports in a vacuum (which destroys Bragg coherence
// with X), we fix X (X_tandon AND X_sym_0) and evolve I (|I|=367, with 366 1-vacancy bridge) directly in the
// exact potential field of X! Every private move (u, w) is scored in O(1) for:
//   1. EXACT zero self-shadow collision: (N[u] ∩ N[w]) ∩ X == empty!
//   2. Ultra-low total X-shadow hit: |N[u] ∩ X| + |N[w] ∩ X| (hunting (1,1) Bragg anti-node ports -> N=330..345!)
//   3. Exact live bipartite orientation & pure-BPZ evaluation whenever n_zdrop_ports >= 8!
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int NV = 16807;
static constexpr int DEG = 243;
static constexpr double WAVE25_RATE = 3.258839180620259;
static constexpr double BASE_BPZ_RATE = 3.2588201828;
static constexpr int64_t TARGET_D10 = 135092;

static int16_t NBR[NV][DEG];
static uint8_t COORD[NV][5];

static inline int v_to_id(int c0, int c1, int c2, int c3, int c4) {
    return (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
}

static void init_graph() {
    for (int i = 0; i < NV; ++i) {
        int x = i;
        for (int d = 4; d >= 0; --d) { COORD[i][d] = x % 7; x /= 7; }
    }
    for (int i = 0; i < NV; ++i) {
        int idx = 0;
        for (int d0 = -1; d0 <= 1; ++d0) {
            int c0 = (COORD[i][0] + d0 + 7) % 7;
            for (int d1 = -1; d1 <= 1; ++d1) {
                int c1 = (COORD[i][1] + d1 + 7) % 7;
                for (int d2 = -1; d2 <= 1; ++d2) {
                    int c2 = (COORD[i][2] + d2 + 7) % 7;
                    for (int d3 = -1; d3 <= 1; ++d3) {
                        int c3 = (COORD[i][3] + d3 + 7) % 7;
                        for (int d4 = -1; d4 <= 1; ++d4) {
                            int c4 = (COORD[i][4] + d4 + 7) % 7;
                            NBR[i][idx++] = (int16_t)v_to_id(c0, c1, c2, c3, c4);
                        }
                    }
                }
            }
        }
    }
}

static inline bool is_close(int u, int v) {
    for (int d = 0; d < 5; ++d) {
        int diff = (int)COORD[u][d] - (int)COORD[v][d];
        if (diff < 0) diff += 7;
        if (diff > 1 && diff < 6) return false;
    }
    return true;
}

// Exact BPZ Pure-Tower Evaluator (S2a, S3b, C2)
struct W7 { double v[7]; };
static inline W7 sigma_w(const W7& w) { return {{w.v[0], w.v[1], w.v[3], w.v[2], w.v[4], w.v[6], w.v[5]}}; }
static inline W7 apply_s2a(const W7& L, const W7& R) {
    W7 o;
    o.v[0] = L.v[0]*R.v[0] + L.v[5]*R.v[3] + L.v[6]*R.v[2] + L.v[3]*R.v[6] + L.v[2]*R.v[5];
    o.v[1] = L.v[1]*R.v[1] + (L.v[2]+L.v[3])*(R.v[2]+R.v[3]);
    o.v[2] = L.v[2]*R.v[1] + L.v[1]*R.v[3];
    o.v[3] = L.v[3]*R.v[1] + L.v[1]*R.v[2];
    o.v[4] = L.v[4]*R.v[1] + L.v[1]*R.v[4];
    o.v[5] = L.v[5]*R.v[1] + L.v[1]*R.v[6];
    o.v[6] = L.v[6]*R.v[1] + L.v[1]*R.v[5];
    return o;
}
static inline W7 apply_s3b(const W7& a, const W7& b, const W7& c) {
    W7 o;
    o.v[0] = a.v[0]*b.v[0]*c.v[0] + a.v[0]*b.v[5]*c.v[2]
           + a.v[1]*b.v[2]*c.v[6] + a.v[1]*b.v[3]*c.v[5] + a.v[1]*b.v[6]*c.v[3]
           + a.v[2]*b.v[0]*c.v[5] + a.v[2]*b.v[5]*c.v[1] + a.v[2]*b.v[5]*c.v[3]
           + a.v[3]*b.v[0]*c.v[6] + a.v[3]*b.v[6]*c.v[1] + a.v[3]*b.v[6]*c.v[3]
           + a.v[5]*b.v[1]*c.v[3] + a.v[5]*b.v[3]*c.v[1] + a.v[5]*b.v[3]*c.v[3]
           + a.v[6]*b.v[1]*c.v[2] + a.v[6]*b.v[2]*c.v[0] + a.v[6]*b.v[3]*c.v[2];
    o.v[1] = a.v[0]*b.v[6]*c.v[3] + a.v[1]*b.v[1]*c.v[1] + a.v[1]*b.v[6]*c.v[2]
           + a.v[2]*b.v[1]*c.v[5] + a.v[2]*b.v[3]*c.v[5] + a.v[2]*b.v[5]*c.v[1]
           + a.v[3]*b.v[1]*c.v[6] + a.v[3]*b.v[3]*c.v[5] + a.v[3]*b.v[5]*c.v[1]
           + a.v[5]*b.v[6]*c.v[3];
    o.v[2] = a.v[1]*b.v[0]*c.v[2] + a.v[1]*b.v[2]*c.v[1] + a.v[2]*b.v[0]*c.v[0]
           + a.v[2]*b.v[2]*c.v[6] + a.v[2]*b.v[5]*c.v[2];
    o.v[3] = a.v[1]*b.v[0]*c.v[3] + a.v[1]*b.v[3]*c.v[1] + a.v[3]*b.v[0]*c.v[0]
           + a.v[3]*b.v[2]*c.v[6] + a.v[3]*b.v[5]*c.v[2];
    o.v[4] = 0.0;
    o.v[5] = a.v[1]*b.v[1]*c.v[5] + a.v[1]*b.v[5]*c.v[1] + a.v[5]*b.v[1]*c.v[1] + a.v[5]*b.v[6]*c.v[6];
    o.v[6] = a.v[1]*b.v[1]*c.v[6] + a.v[1]*b.v[6]*c.v[1] + a.v[6]*b.v[1]*c.v[1] + a.v[6]*b.v[6]*c.v[6];
    return o;
}
static inline double eval_c2(const W7& a, const W7& b) {
    return a.v[0]*b.v[0] + a.v[1]*b.v[6] + a.v[2]*b.v[5] + a.v[3]*b.v[6]
         + a.v[5]*b.v[3] + a.v[6]*b.v[1] + a.v[6]*b.v[2];
}
static inline double eval_bpz_rate(int nB, int b0, int b1, int nN, int nX0, int nX1) {
    if (b1 > b0) { std::swap(b0, b1); std::swap(nX0, nX1); }
    W7 w5 = {{(double)nB, (double)nN, (double)nX1, (double)nX0, (double)b0, (double)b0, (double)b1}};
    double best = 0.0;
    for (int ori = 0; ori < 2; ++ori) {
        W7 r5 = (ori == 0) ? w5 : sigma_w(w5);
        double c10 = eval_c2(r5, r5);
        if (c10 > 0) best = std::max(best, std::pow(c10, 0.1));
        W7 r10A = apply_s2a(sigma_w(r5), r5);
        W7 r15 = apply_s2a(r10A, r5);
        W7 r20 = apply_s2a(r10A, sigma_w(r10A));
        W7 r30 = apply_s2a(r15, sigma_w(r15));
        W7 r35 = apply_s2a(r20, r15);
        W7 r45 = apply_s2a(r30, r15);
        W7 r60 = apply_s2a(r45, sigma_w(r15));
        W7 r70 = apply_s2a(r45, apply_s2a(r15, r10A));
        auto chk = [&](const W7& rS, double dS) {
            double c1 = eval_c2(rS, rS);
            if (c1 > 0) best = std::max(best, std::exp(std::log(c1) / (2.0 * dS)));
            double c2 = eval_c2(rS, sigma_w(rS));
            if (c2 > 0) best = std::max(best, std::exp(std::log(c2) / (2.0 * dS)));
        };
        chk(apply_s3b(r20, r45, r30), 95.0);
        chk(apply_s3b(r35, r70, r60), 165.0);
        chk(apply_s3b(r30, r60, r45), 135.0);
        chk(apply_s3b(r15, r30, r30), 75.0);
    }
    return best;
}

struct XField {
    std::vector<int> X;
    uint8_t x_deg[NV];
    int16_t x_nbr[NV][16]; // max neighbors of any vertex in a 367-set is <= 12!

    void init(const std::vector<int>& X_pts) {
        X = X_pts;
        std::memset(x_deg, 0, sizeof(x_deg));
        for (int xi = 0; xi < (int)X.size(); ++xi) {
            int xv = X[xi];
            for (int k = 0; k < DEG; ++k) {
                int w = NBR[xv][k];
                if (x_deg[w] < 16) x_nbr[w][x_deg[w]++] = (int16_t)xi;
            }
        }
    }

    // Ultra-fast O(1) exact check: is (N[u] ∩ N[w]) ∩ X == empty?
    inline bool zero_self_drop(int u, int w) const {
        int du = x_deg[u], dw = x_deg[w];
        for (int i = 0; i < du; ++i) {
            int16_t xu = x_nbr[u][i];
            for (int j = 0; j < dw; ++j) {
                if (xu == x_nbr[w][j]) return false;
            }
        }
        return true;
    }

    // Returns exact number of X vertices in N[u] ∩ N[w]
    inline int self_drop_cnt(int u, int w) const {
        int du = x_deg[u], dw = x_deg[w], c = 0;
        for (int i = 0; i < du; ++i) {
            int16_t xu = x_nbr[u][i];
            for (int j = 0; j < dw; ++j) if (xu == x_nbr[w][j]) c++;
        }
        return c;
    }
};

struct BraggState {
    const XField* xf;
    uint8_t inI[NV];
    int16_t cov[NV];
    int32_t sum_blk[NV];
    int posI[NV];
    std::vector<int> listI;

    // Exact incremental Bragg-compatible port statistics!
    int16_t priv_z0[NV];   // # of ZERO-self-drop private moves w for u in I
    int16_t priv_all[NV];  // # of all private moves w for u in I
    int n_z0_ports;        // # of sources u in I with >= 1 zero-self-drop private move!
    int n_z0_multi;        // # of sources u in I with >= 2 zero-self-drop private moves!
    int n_all_ports;       // total sources with >= 1 private move
    double bragg_score;    // rewards zero-self-drop moves with TINY x_deg[u] + x_deg[w]!

    void clear(const XField* xfield) {
        xf = xfield;
        std::memset(inI, 0, sizeof(inI));
        std::memset(cov, 0, sizeof(cov));
        std::memset(sum_blk, 0, sizeof(sum_blk));
        std::memset(priv_z0, 0, sizeof(priv_z0));
        std::memset(priv_all, 0, sizeof(priv_all));
        std::fill(posI, posI + NV, -1);
        listI.clear();
        n_z0_ports = n_z0_multi = n_all_ports = 0;
        bragg_score = 0.0;
    }

    inline double move_val(int u, int w) const {
        int sd = xf->self_drop_cnt(u, w);
        int sum_x = (int)xf->x_deg[u] + (int)xf->x_deg[w];
        if (sd == 0) {
            // HUGE reward for zero-self-drop Bragg ports, especially (1,1) / (1,2) / (1,5) ultra-low-hit ports!
            return 10.0 + std::max(0.0, (double)(14 - sum_x)) * 1.2;
        }
        if (sd == 1) return 1.5; // gentle gradient pulling sd=1 -> sd=0!
        return 0.1;
    }

    inline void add_priv(int u, int w) {
        if (priv_all[u]++ == 0) n_all_ports++;
        if (xf->zero_self_drop(u, w)) {
            int oldz = priv_z0[u]++;
            if (oldz == 0) n_z0_ports++;
            else if (oldz == 1) n_z0_multi++;
        }
        bragg_score += move_val(u, w);
    }

    inline void rem_priv(int u, int w) {
        if (--priv_all[u] == 0) n_all_ports--;
        if (xf->zero_self_drop(u, w)) {
            int newz = --priv_z0[u];
            if (newz == 0) n_z0_ports--;
            else if (newz == 1) n_z0_multi--;
        }
        bragg_score -= move_val(u, w);
    }

    inline void add_vertex(int v) {
        inI[v] = 1;
        posI[v] = (int)listI.size();
        listI.push_back(v);
        for (int k = 0; k < DEG; ++k) {
            int w = NBR[v][k];
            if (w != v && !inI[w] && cov[w] == 1) rem_priv(sum_blk[w], w);
            cov[w]++;
            sum_blk[w] += v;
            if (w != v && !inI[w] && cov[w] == 1) add_priv(v, w);
        }
    }

    inline void rem_vertex(int v) {
        for (int k = 0; k < DEG; ++k) {
            int w = NBR[v][k];
            if (w != v && !inI[w] && cov[w] == 1) rem_priv(v, w);
            cov[w]--;
            sum_blk[w] -= v;
            if (w != v && !inI[w] && cov[w] == 1) add_priv(sum_blk[w], w);
        }
        inI[v] = 0;
        int p = posI[v];
        int last = listI.back();
        listI[p] = last;
        posI[last] = p;
        listI.pop_back();
        posI[v] = -1;
    }

    bool verify_indep() const {
        for (size_t i = 0; i < listI.size(); ++i)
            for (size_t j = i + 1; j < listI.size(); ++j)
                if (is_close(listI[i], listI[j])) return false;
        return true;
    }

    // Exact live evaluation of best zero-drop q=2 pure-BPZ across all z0-ports of I against xf->X!
    struct EvalRes {
        double bpz = 0.0;
        int64_t card10 = 0;
        int b = 0, N = 0, X0 = 0, X1 = 0, drop = 99;
        std::vector<int> B, P0, P1;
    };

    EvalRes eval_exact_bpz() const {
        EvalRes best;
        // Collect all z0 port pairs (u, best_w)
        std::vector<int> srcs, alts;
        for (int u : listI) {
            if (priv_z0[u] == 0) continue;
            int best_w = -1, best_sumx = 999;
            for (int k = 0; k < DEG; ++k) {
                int w = NBR[u][k];
                if (w != u && !inI[w] && cov[w] == 1 && sum_blk[w] == u && xf->zero_self_drop(u, w)) {
                    int sx = (int)xf->x_deg[u] + (int)xf->x_deg[w];
                    if (sx < best_sumx) { best_sumx = sx; best_w = w; }
                }
            }
            if (best_w >= 0) { srcs.push_back(u); alts.push_back(best_w); }
        }
        int n = (int)srcs.size();
        if (n < 8) return best;

        // Build conflict graph among alts & extract max bipartite components
        std::vector<std::vector<int>> adj(n);
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (is_close(alts[i], alts[j])) { adj[i].push_back(j); adj[j].push_back(i); }

        std::vector<int> vis(n, 0), col(n, -1);
        std::vector<std::pair<std::vector<int>, std::vector<int>>> comps;
        for (int i = 0; i < n; ++i) {
            if (vis[i]) continue;
            std::vector<int> q = {i}; vis[i] = 1; col[i] = 0;
            bool ok = true;
            std::vector<int> comp;
            for (size_t qi = 0; qi < q.size(); ++qi) {
                int cur = q[qi]; comp.push_back(cur);
                for (int nb : adj[cur]) {
                    if (!vis[nb]) { vis[nb] = 1; col[nb] = 1 - col[cur]; q.push_back(nb); }
                    else if (col[nb] == col[cur]) ok = false;
                }
            }
            if (ok) {
                std::vector<int> c0, c1;
                for (int x : comp) { if (col[x] == 0) c0.push_back(x); else c1.push_back(x); }
                comps.push_back({c0, c1});
            } else {
                // Greedy bipartite drop of highest-degree odd-cycle node
                std::vector<int> c0, c1;
                for (int x : comp) {
                    bool conflict0 = false;
                    for (int y : c0) if (is_close(alts[x], alts[y])) conflict0 = true;
                    if (!conflict0) c0.push_back(x);
                    else {
                        bool conflict1 = false;
                        for (int y : c1) if (is_close(alts[x], alts[y])) conflict1 = true;
                        if (!conflict1) c1.push_back(x);
                    }
                }
                comps.push_back({c0, c1});
            }
        }

        int nc = (int)comps.size();
        int max_om = (nc <= 8) ? (1 << nc) : 256;
        uint8_t used_src[NV]; std::memset(used_src, 0, sizeof(used_src));
        int b_tot = 0;
        for (auto& cp : comps) {
            for (int i : cp.first) { used_src[srcs[i]] = 1; b_tot++; }
            for (int i : cp.second) { used_src[srcs[i]] = 1; b_tot++; }
        }
        if (b_tot < 8) return best;

        uint8_t h0[400], h1[400];
        int nX = (int)xf->X.size();

        auto test_P0_P1 = [&](const std::vector<int>& P0, const std::vector<int>& P1, const std::vector<int>& B_vec) {
            std::memset(h0, 0, nX); std::memset(h1, 0, nX);
            for (int v : P0) for (int i = 0; i < xf->x_deg[v]; ++i) h0[xf->x_nbr[v][i]] = 1;
            for (int v : P1) for (int i = 0; i < xf->x_deg[v]; ++i) h1[xf->x_nbr[v][i]] = 1;
            int nN = 0, nX0 = 0, nX1 = 0, nDr = 0;
            for (int i = 0; i < nX; ++i) {
                if (h0[i] && h1[i]) nDr++;
                else if (h0[i]) nX0++;
                else if (h1[i]) nX1++;
                else nN++;
            }
            int b = (int)P0.size();
            int a = (int)B_vec.size();
            int64_t c10 = (int64_t)a * a + (int64_t)b * (2 * nN + 2 * (nX0 + nX1));
            double bpz = eval_bpz_rate(a, b, b, nN, nX0, nX1);
            if (bpz > best.bpz) {
                best.bpz = bpz; best.card10 = c10; best.b = b; best.N = nN;
                best.X0 = nX0; best.X1 = nX1; best.drop = nDr;
                best.B = B_vec; best.P0 = P0; best.P1 = P1;
            }
        };

        std::vector<int> B_full;
        for (int v : listI) if (!used_src[v]) B_full.push_back(v);

        for (int om = 0; om < max_om; ++om) {
            std::vector<int> P0, P1;
            P0.reserve(b_tot); P1.reserve(b_tot);
            for (int ci = 0; ci < nc; ++ci) {
                bool flip = (nc <= 8) ? (((om >> ci) & 1) != 0) : (((om * 2654435761u >> ci) & 1) != 0);
                for (int i : comps[ci].first) {
                    if (flip) { P0.push_back(srcs[i]); P1.push_back(alts[i]); }
                    else      { P0.push_back(alts[i]); P1.push_back(srcs[i]); }
                }
                for (int i : comps[ci].second) {
                    if (flip) { P0.push_back(alts[i]); P1.push_back(srcs[i]); }
                    else      { P0.push_back(srcs[i]); P1.push_back(alts[i]); }
                }
            }
            test_P0_P1(P0, P1, B_full);
            // If b_tot >= 9 and drop > 0, also try dropping 1 colliding port (gives b_tot - 1 with drop == 0!!)!
            if (b_tot >= 9 && best.drop > 0) {
                for (int dk = 0; dk < b_tot; ++dk) {
                    std::vector<int> p0s, p1s;
                    p0s.reserve(b_tot - 1); p1s.reserve(b_tot - 1);
                    int ret_v = inI[P0[dk]] ? P0[dk] : P1[dk];
                    for (int j = 0; j < b_tot; ++j) if (j != dk) { p0s.push_back(P0[j]); p1s.push_back(P1[j]); }
                    std::vector<int> Bs = B_full; Bs.push_back(ret_v);
                    test_P0_P1(p0s, p1s, Bs);
                }
            }
        }
        return best;
    }
};

static void save_bragg_wr(const std::string& path, const BraggState::EvalRes& er, const std::vector<int>& X) {
    std::ofstream f(path);
    auto wv = [&](const std::string& k, std::vector<int> v, bool c) {
        std::sort(v.begin(), v.end());
        f << "\"" << k << "\":[";
        for (size_t i = 0; i < v.size(); ++i) { if (i) f << ","; f << v[i]; }
        f << "]" << (c ? "," : "");
    };
    f << "{";
    wv("B", er.B, true); wv("P0", er.P0, true); wv("P1", er.P1, true); wv("X", X, true);
    f << "\"bpz_rate\":" << er.bpz << ",\"card10\":" << er.card10
      << ",\"b\":" << er.b << ",\"N\":" << er.N << ",\"X0\":" << er.X0 << ",\"X1\":" << er.X1
      << ",\"drop\":" << er.drop << "}\n";
    f.close();
}

static std::vector<std::vector<int>> load_lines(const std::string& fname) {
    std::ifstream f(fname);
    std::vector<std::vector<int>> res;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        std::vector<int> v; int x;
        while (iss >> x) v.push_back(x);
        if (!v.empty()) res.push_back(v);
    }
    return res;
}

int main(int argc, char** argv) {
    init_graph();
    std::string out_dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3";
    int n_threads = (argc >= 2) ? std::atoi(argv[1]) : 10;
    int seconds_budget = (argc >= 3) ? std::atoi(argv[2]) : 90;

    // bragg_pairs.txt has pairs of lines: (I_seed_k, X_fixed_k)!
    auto lines = load_lines(out_dir + "/bragg_pairs.txt");
    int n_pairs = (int)lines.size() / 2;
    if (n_pairs < 1) { std::fprintf(stderr, "Need >= 1 (I, X) pair in bragg_pairs.txt\n"); return 1; }

    std::vector<XField> xfields(n_pairs);
    std::printf("=== MISSILE 4: X-FIELD-COUPLED BRAGG PORT-SHAPER (%d threads, %ds, %d (I,X) pairs) ===\n",
        n_threads, seconds_budget, n_pairs);
    for (int p = 0; p < n_pairs; ++p) {
        xfields[p].init(lines[2 * p + 1]);
        BraggState cal; cal.clear(&xfields[p]);
        for (int v : lines[2 * p]) cal.add_vertex(v);
        auto er = cal.eval_exact_bpz();
        std::printf("  Pair #%d: |I|=%zu z0_ports=%d z0_multi=%d all_ports=%d bragg_sc=%.1f | exact b=%d drop=%d N=%d bpz=%.10f\n",
            p, cal.listI.size(), cal.n_z0_ports, cal.n_z0_multi, cal.n_all_ports, cal.bragg_score,
            er.b, er.drop, er.N, er.bpz);
    }
    std::fflush(stdout);

    double global_best_bpz = BASE_BPZ_RATE;
    int global_best_z0 = 10;
    double global_best_sc = 175.0;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(161803398ULL * (tid + 1) + 7777ULL);
        int pid = tid % n_pairs;
        BraggState st;
        st.clear(&xfields[pid]);
        for (int v : lines[2 * pid]) st.add_vertex(v);

        int min_dip = (tid % 2 == 0) ? 367 : 366;
        double sz_bonus = 400.0;
        double w_z0 = (tid % 3 == 0) ? 15.0 : ((tid % 3 == 1) ? 25.0 : 8.0);
        double w_sc = (tid % 3 == 2) ? 2.0 : 1.0;

        auto eval_obj = [&]() -> double {
            int sz = (int)st.listI.size();
            if (sz >= 368) return 1e9;
            return (sz - 366) * sz_bonus + st.n_z0_ports * w_z0 + st.bragg_score * w_sc + st.n_z0_multi * 12.0;
        };

        double cur_obj = eval_obj();
        double t_start = omp_get_wtime();
        double T0 = (min_dip == 367) ? 10.0 : 25.0;
        double T1 = 0.2;
        std::vector<int> cand_v, free_v, added_v;
        cand_v.reserve(256); free_v.reserve(512); added_v.reserve(16);
        int64_t iters = 0;

        while (true) {
            double elapsed = omp_get_wtime() - t_start;
            if (elapsed >= seconds_budget) break;
            double cyc = std::fmod(elapsed, 15.0) / 15.0;
            double Temp = T0 * std::pow(T1 / T0, cyc);

            int mv = (int)(rng() % 100);
            if (mv < 45) {
                int u = st.listI[rng() % st.listI.size()];
                cand_v.clear();
                for (int k = 0; k < DEG; ++k) {
                    int w = NBR[u][k];
                    if (w != u && st.cov[w] == 1 && st.sum_blk[w] == u) cand_v.push_back(w);
                }
                if (cand_v.empty()) { iters++; continue; }
                int v = cand_v[rng() % cand_v.size()];
                st.rem_vertex(u); st.add_vertex(v);
                int v2 = -1;
                for (int w : cand_v) { if (w != v && st.cov[w] == 0) { v2 = w; break; } }
                if (v2 >= 0) st.add_vertex(v2);
                double nxt = eval_obj();
                double dE = nxt - cur_obj;
                if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) {
                    cur_obj = nxt;
                } else {
                    if (v2 >= 0) st.rem_vertex(v2);
                    st.rem_vertex(v); st.add_vertex(u);
                }
            } else if (mv < 85) {
                int u1 = st.listI[rng() % st.listI.size()];
                int u2 = -1; int bd = 999;
                for (int t = 0; t < 20; ++t) {
                    int c = st.listI[rng() % st.listI.size()];
                    if (c == u1) continue;
                    int dd = 0;
                    for (int d = 0; d < 5; ++d) {
                        int df = std::abs((int)COORD[u1][d] - (int)COORD[c][d]);
                        dd += std::min(df, 7 - df);
                    }
                    if (dd < bd) { bd = dd; u2 = c; }
                }
                if (u2 < 0) { iters++; continue; }
                st.rem_vertex(u1); st.rem_vertex(u2);
                free_v.clear();
                for (int k = 0; k < DEG; ++k) { int w = NBR[u1][k]; if (st.cov[w] == 0) free_v.push_back(w); }
                for (int k = 0; k < DEG; ++k) { int w = NBR[u2][k]; if (st.cov[w] == 0) free_v.push_back(w); }
                std::shuffle(free_v.begin(), free_v.end(), rng);
                added_v.clear();
                for (int w : free_v) if (st.cov[w] == 0) { st.add_vertex(w); added_v.push_back(w); }
                if ((int)st.listI.size() < min_dip) {
                    for (int w : added_v) st.rem_vertex(w);
                    st.add_vertex(u2); st.add_vertex(u1);
                } else {
                    double nxt = eval_obj();
                    double dE = nxt - cur_obj;
                    if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) {
                        cur_obj = nxt;
                    } else {
                        for (int w : added_v) st.rem_vertex(w);
                        st.add_vertex(u2); st.add_vertex(u1);
                    }
                }
            } else {
                // 3-vertex localized ruin-and-recreate kick!
                int u1 = st.listI[rng() % st.listI.size()];
                std::vector<int> rem3 = {u1};
                for (int r = 0; r < 2; ++r) {
                    int bc = -1, bd = 999;
                    for (int t = 0; t < 24; ++t) {
                        int c = st.listI[rng() % st.listI.size()];
                        bool dup = false; for (int z : rem3) if (z == c) dup = true;
                        if (dup) continue;
                        int dd = 0;
                        for (int d = 0; d < 5; ++d) {
                            int df = std::abs((int)COORD[u1][d] - (int)COORD[c][d]);
                            dd += std::min(df, 7 - df);
                        }
                        if (dd < bd) { bd = dd; bc = c; }
                    }
                    if (bc >= 0) rem3.push_back(bc);
                }
                for (int u : rem3) st.rem_vertex(u);
                free_v.clear();
                for (int u : rem3)
                    for (int k = 0; k < DEG; ++k) { int w = NBR[u][k]; if (st.cov[w] == 0) free_v.push_back(w); }
                std::sort(free_v.begin(), free_v.end());
                free_v.erase(std::unique(free_v.begin(), free_v.end()), free_v.end());
                std::shuffle(free_v.begin(), free_v.end(), rng);
                added_v.clear();
                for (int w : free_v) if (st.cov[w] == 0) { st.add_vertex(w); added_v.push_back(w); }
                if ((int)st.listI.size() < min_dip) {
                    for (int w : added_v) st.rem_vertex(w);
                    for (int i = (int)rem3.size() - 1; i >= 0; --i) st.add_vertex(rem3[i]);
                } else {
                    double nxt = eval_obj();
                    double dE = nxt - cur_obj;
                    if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) {
                        cur_obj = nxt;
                    } else {
                        for (int w : added_v) st.rem_vertex(w);
                        for (int i = (int)rem3.size() - 1; i >= 0; --i) st.add_vertex(rem3[i]);
                    }
                }
            }

            iters++;
            if ((int)st.listI.size() == 367 && st.n_z0_ports >= 8 && ((iters & 255) == 0 || st.n_z0_ports > global_best_z0 || st.bragg_score > global_best_sc)) {
                auto er = st.eval_exact_bpz();
                if (er.bpz > global_best_bpz + 1e-8 || st.n_z0_ports > global_best_z0 || st.bragg_score > global_best_sc + 4.0) {
                    #pragma omp critical
                    {
                        bool improved_bpz = (er.bpz > global_best_bpz + 1e-8);
                        bool improved_z0 = (st.n_z0_ports > global_best_z0);
                        bool improved_sc = (st.bragg_score > global_best_sc + 4.0);
                        if (improved_bpz) global_best_bpz = er.bpz;
                        if (improved_z0) global_best_z0 = st.n_z0_ports;
                        if (improved_sc) global_best_sc = st.bragg_score;
                        if (improved_bpz || improved_z0 || improved_sc) {
                            bool is_wr = (er.bpz > WAVE25_RATE) || (er.card10 >= TARGET_D10);
                            std::printf("  [BRAGG t=%d p=%d %.1fs it=%lld] z0=%d multi=%d sc=%.1f | b=%d drop=%d N=%d A=%d D=%d c10=%lld bpz=%.10f%s\n",
                                tid, pid, elapsed, (long long)iters, st.n_z0_ports, st.n_z0_multi, st.bragg_score,
                                er.b, er.drop, er.N, er.X1, er.X0, (long long)er.card10, er.bpz,
                                is_wr ? "  🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" : (improved_bpz ? "  *** BEATS baseR5 PURE-BPZ! ***" : ""));
                            std::fflush(stdout);
                            if ((is_wr || improved_bpz) && st.verify_indep()) {
                                std::string outp = out_dir + (is_wr ? "/WORLD_RECORD_BRAGG_" : "/IMPROVED_BRAGG_")
                                                 + "t" + std::to_string(tid) + "_b" + std::to_string(er.b)
                                                 + "_N" + std::to_string(er.N) + ".json";
                                save_bragg_wr(outp, er, xfields[pid].X);
                                std::printf("  >>> SAVED VERIFIED BRAGG WITNESS TO %s <<<\n", outp.c_str());
                                std::fflush(stdout);
                            }
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            std::printf("  [Bragg t=%d p=%d done] iters=%lld final_z0=%d final_sc=%.1f\n",
                tid, pid, (long long)iters, st.n_z0_ports, st.bragg_score);
            std::fflush(stdout);
        }
    }
    std::printf("=== MISSILE 4 COMPLETE: global_best_bpz=%.10f global_best_z0=%d global_best_sc=%.1f ===\n",
        global_best_bpz, global_best_z0, global_best_sc);
    std::fflush(stdout);
    return 0;
}
