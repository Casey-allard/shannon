#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// Graph: C_5 x C_7^3 with conflict iff d_inf(u,v)<=1 AND d_{C5}(a,b) != 1.
// (Equivalently, independent sets of C_5^bar ⊠ C_7^3, where vertex (a,u)
//  and (b,v) conflict whenever d_inf(u,v)<=1 and a-b not in {1,4} mod 5.)
static constexpr int N3 = 343;
static constexpr int NV = 5 * N3; // 1715

static int w_state[5] = {341, 26, 8, 359, 8};
static int weight[NV];
static std::vector<int> adj[NV];

static inline int cdist(int a, int b, int m) {
    int d = (a - b) % m;
    if (d < 0) d += m;
    return std::min(d, m - d);
}

static void build_graph(int w0, int w1, int w2, int w3, int w4) {
    w_state[0] = w0; w_state[1] = w1; w_state[2] = w2; w_state[3] = w3; w_state[4] = w4;
    for (int i = 0; i < NV; ++i) adj[i].clear();
    int u3[N3][3];
    for (int u = 0; u < N3; ++u) {
        u3[u][0] = u / 49;
        u3[u][1] = (u / 7) % 7;
        u3[u][2] = u % 7;
    }
    for (int a = 0; a < 5; ++a) {
        for (int u = 0; u < N3; ++u) {
            int i = a * N3 + u;
            weight[i] = w_state[a];
            for (int b = 0; b < 5; ++b) {
                if (cdist(a, b, 5) == 1) continue;
                for (int v = 0; v < N3; ++v) {
                    int j = b * N3 + v;
                    if (j == i) continue;
                    if (cdist(u3[u][0], u3[v][0], 7) <= 1 &&
                        cdist(u3[u][1], u3[v][1], 7) <= 1 &&
                        cdist(u3[u][2], u3[v][2], 7) <= 1) {
                        adj[i].push_back(j);
                    }
                }
            }
        }
    }
}

struct State {
    uint8_t in_s[NV];
    uint16_t deg[NV];
    int score;
    int sz;
    std::vector<int> sel;
    int pos[NV];

    void reset() {
        std::memset(in_s, 0, sizeof(in_s));
        std::memset(deg, 0, sizeof(deg));
        score = 0; sz = 0;
        sel.clear();
        std::fill(pos, pos + NV, -1);
    }

    inline void add(int v) {
        in_s[v] = 1;
        pos[v] = (int)sel.size();
        sel.push_back(v);
        score += weight[v];
        ++sz;
        for (int u : adj[v]) ++deg[u];
    }

    inline void rem(int v) {
        in_s[v] = 0;
        int p = pos[v];
        int last = sel.back();
        sel[p] = last;
        pos[last] = p;
        sel.pop_back();
        pos[v] = -1;
        score -= weight[v];
        --sz;
        for (int u : adj[v]) --deg[u];
    }

    void greedy_fill(std::mt19937_64 &rng, int mode) {
        static int cand[NV];
        while (true) {
            int nc = 0;
            int best_key = -1000000;
            for (int v = 0; v < NV; ++v) {
                if (!in_s[v] && deg[v] == 0) {
                    cand[nc++] = v;
                }
            }
            if (nc == 0) break;
            int pick;
            if (mode == 0) {
                pick = cand[rng() % nc];
            } else {
                // prefer high weight, then low free-neighbor degree
                int best_v = cand[0];
                double best_s = -1e18;
                int trials = std::min(nc, mode == 1 ? 16 : nc);
                for (int t = 0; t < trials; ++t) {
                    int v = (mode == 1) ? cand[rng() % nc] : cand[t];
                    int fd = 0;
                    for (int u : adj[v]) if (!in_s[u] && deg[u] == 0) ++fd;
                    double s = weight[v] - 2.0 * fd + (rng() & 1023) * 1e-4;
                    if (s > best_s) { best_s = s; best_v = v; }
                }
                pick = best_v;
            }
            (void)best_key;
            add(pick);
        }
    }
};

static int run_sa(uint64_t seed, int steps, int restarts, const char *label, const char *out_path, int report_thresh) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    int best_score = -1;
    std::vector<int> best_sel;
    State st;
    int free_buf[NV];
    int priv_buf[NV];

    for (int r = 0; r < restarts; ++r) {
        st.reset();
        st.greedy_fill(rng, (r % 3 == 0) ? 0 : 1);
        double T0 = 40.0, T1 = 0.3;
        if (w_state[0] == 1 && w_state[3] == 1) { T0 = 2.0; T1 = 0.05; }
        for (int it = 0; it < steps; ++it) {
            double frac = (double)it / (double)steps;
            double T = T0 * std::pow(T1 / T0, frac);

            int op = rng() % 10;
            if (op < 6 && !st.sel.empty()) {
                // 1-out + greedy fill
                int v = st.sel[rng() % st.sel.size()];
                int old_score = st.score;
                // Snapshot removed? Faster: try up to 8 greedy additions after removing v
                st.rem(v);
                int nf = 0;
                for (int u : adj[v]) {
                    if (!st.in_s[u] && st.deg[u] == 0) priv_buf[nf++] = u;
                }
                if (nf == 0) {
                    st.add(v);
                    continue;
                }
                // shuffle priv_buf
                for (int i = nf - 1; i > 0; --i) std::swap(priv_buf[i], priv_buf[rng() % (i + 1)]);
                int added[64]; int na = 0;
                for (int i = 0; i < nf && na < 64; ++i) {
                    int u = priv_buf[i];
                    if (st.deg[u] == 0 && !st.in_s[u]) {
                        st.add(u);
                        added[na++] = u;
                    }
                }
                int diff = st.score - old_score;
                if (diff >= 0 || u01(rng) < std::exp((double)diff / T)) {
                    // accept
                } else {
                    for (int i = na - 1; i >= 0; --i) st.rem(added[i]);
                    st.add(v);
                }
            } else {
                // 2-out or 1-in-k-out (pick random vertex NOT in S, evict its neighbors in S, refill!)
                int v = rng() % NV;
                if (st.in_s[v]) continue;
                int old_score = st.score;
                int ev[64]; int ne = 0;
                if (st.deg[v] > 0) {
                    for (int u : adj[v]) {
                        if (st.in_s[u]) {
                            if (ne < 64) ev[ne++] = u;
                            else { ne = -1; break; }
                        }
                    }
                    if (ne <= 0 || ne > 4) continue;
                    // quick upper-bound filter for huge drops when T is low
                }
                for (int i = 0; i < ne; ++i) st.rem(ev[i]);
                st.add(v);
                // collect newly freed neighbors of evicted vertices
                int nf = 0;
                for (int i = 0; i < ne; ++i) {
                    for (int u : adj[ev[i]]) {
                        if (!st.in_s[u] && st.deg[u] == 0 && nf < NV) free_buf[nf++] = u;
                    }
                }
                // shuffle and greedily add
                for (int i = nf - 1; i > 0; --i) std::swap(free_buf[i], free_buf[rng() % (i + 1)]);
                int added[64]; int na = 0;
                for (int i = 0; i < nf && na < 64; ++i) {
                    int u = free_buf[i];
                    if (!st.in_s[u] && st.deg[u] == 0) {
                        st.add(u);
                        added[na++] = u;
                    }
                }
                int diff = st.score - old_score;
                if (diff >= 0 || u01(rng) < std::exp((double)diff / T)) {
                    // accept
                } else {
                    for (int i = na - 1; i >= 0; --i) st.rem(added[i]);
                    st.rem(v);
                    for (int i = 0; i < ne; ++i) st.add(ev[i]);
                }
            }
            if (st.score > best_score) {
                best_score = st.score;
                best_sel = st.sel;
                if (best_score >= report_thresh) {
                    int c[5] = {0,0,0,0,0};
                    for (int x : best_sel) c[x / N3]++;
                    std::printf("[%s] NEW BEST score=%d sz=%d counts=[%d,%d,%d,%d,%d] r=%d it=%d\n",
                                label, best_score, (int)best_sel.size(), c[0], c[1], c[2], c[3], c[4], r, it);
                    std::fflush(stdout);
                    if (out_path) {
                        FILE *fp = std::fopen(out_path, "w");
                        if (fp) {
                            std::fprintf(fp, "# score=%d sz=%d counts=%d,%d,%d,%d,%d\n",
                                         best_score, (int)best_sel.size(), c[0], c[1], c[2], c[3], c[4]);
                            for (int x : best_sel) {
                                int a = x / N3, u = x % N3;
                                std::fprintf(fp, "%d %d %d %d\n", a, u / 49, (u / 7) % 7, u % 7);
                            }
                            std::fclose(fp);
                        }
                    }
                }
            }
        }
    }
    int c[5] = {0,0,0,0,0};
    for (int x : best_sel) c[x / N3]++;
    std::printf("[%s] DONE best_score=%d sz=%d counts=[%d,%d,%d,%d,%d]\n",
                label, best_score, (int)best_sel.size(), c[0], c[1], c[2], c[3], c[4]);
    return best_score;
}

int main(int argc, char **argv) {
    // 1. Exact weights (341, 26, 8, 359, 8)
    const char *out_path = (argc > 1) ? argv[1] : nullptr;
    build_graph(341, 26, 8, 359, 8);
    run_sa(42, 400000, 16, "W_exact", out_path, 12100);

    // 2. Unweighted alpha(C5 x C7^3)
    build_graph(1, 1, 1, 1, 1);
    run_sa(123, 300000, 10, "UNW", nullptr, 68);

    // 3. Asymmetric catalyst bonus: maximize (367-b, b, 8, 367-8, 8) = (359, 8, 8, 359, 8) and (367-16, 16, 8, 359, 8)
    build_graph(359, 8, 8, 359, 8);
    run_sa(777, 400000, 12, "SYM_8", nullptr, 12130);

    // 4. Push n0 + n3 = 33 and n2 + n4 - n3 large! Weight = (1000+1, 1000, 1, 1000, 1) ->Wait:
    //    n0+n3 = 33, n1=n0, maximize n2+n4-n3 = n2+n4+n0-33.
    //    Give w = (10000, 0, 100, 9999, 100) ? Better: w = (367, 0, 10, 357, 10)
    //    No, wait: to enforce n1 >= n0 we put small weight on n1 too: (360, 7, 10, 357, 10)
    build_graph(340, 27, 10, 357, 10);
    run_sa(999, 400000, 12, "PUSH_27", nullptr, 12120);

    build_graph(350, 17, 10, 357, 10);
    run_sa(1001, 400000, 12, "PUSH_17", nullptr, 12120);
    return 0;
}
