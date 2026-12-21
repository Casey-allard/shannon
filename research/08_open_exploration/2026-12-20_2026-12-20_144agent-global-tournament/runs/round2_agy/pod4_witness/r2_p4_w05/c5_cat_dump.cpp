#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

static constexpr int N3 = 343;
static constexpr int NV = 5 * N3;
static int w_state[5];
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
    for (int u = 0; u < N3; ++u) { u3[u][0] = u / 49; u3[u][1] = (u / 7) % 7; u3[u][2] = u % 7; }
    for (int a = 0; a < 5; ++a)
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

struct State {
    uint8_t in_s[NV];
    uint16_t deg[NV];
    int score, sz;
    std::vector<int> sel;
    int pos[NV];
    void reset() {
        std::memset(in_s, 0, sizeof(in_s));
        std::memset(deg, 0, sizeof(deg));
        score = 0; sz = 0; sel.clear(); std::fill(pos, pos + NV, -1);
    }
    inline void add(int v) {
        in_s[v] = 1; pos[v] = (int)sel.size(); sel.push_back(v);
        score += weight[v]; ++sz;
        for (int u : adj[v]) ++deg[u];
    }
    inline void rem(int v) {
        in_s[v] = 0; int p = pos[v]; int last = sel.back();
        sel[p] = last; pos[last] = p; sel.pop_back(); pos[v] = -1;
        score -= weight[v]; --sz;
        for (int u : adj[v]) --deg[u];
    }
};

static void dump_cat(const char *path, int score, const std::vector<int> &sel) {
    int c[5] = {0,0,0,0,0};
    for (int x : sel) c[x / N3]++;
    FILE *fp = std::fopen(path, "w");
    if (!fp) return;
    std::fprintf(fp, "# score=%d sz=%zu counts=%d,%d,%d,%d,%d w=%d,%d,%d,%d,%d\n",
                 score, sel.size(), c[0], c[1], c[2], c[3], c[4],
                 w_state[0], w_state[1], w_state[2], w_state[3], w_state[4]);
    for (int x : sel) {
        int a = x / N3, u = x % N3;
        std::fprintf(fp, "%d %d %d %d\n", a, u / 49, (u / 7) % 7, u % 7);
    }
    std::fclose(fp);
}

int main(int argc, char **argv) {
    // usage: ./c5_cat_dump out.txt w0 w1 w2 w3 w4 [restarts] [steps] [seed]
    if (argc < 7) return 1;
    const char *out_path = argv[1];
    int w0 = std::atoi(argv[2]), w1 = std::atoi(argv[3]), w2 = std::atoi(argv[4]);
    int w3 = std::atoi(argv[5]), w4 = std::atoi(argv[6]);
    int restarts = (argc > 7) ? std::atoi(argv[7]) : 24;
    int steps = (argc > 8) ? std::atoi(argv[8]) : 500000;
    uint64_t seed = (argc > 9) ? std::strtoull(argv[9], nullptr, 10) : 777ULL;

    build_graph(w0, w1, w2, w3, w4);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    int best_score = -1;
    std::vector<int> best_sel;
    State st;
    int buf[NV];
    double T0 = (w0 == 1 && w3 == 1) ? 2.5 : 45.0;
    double T1 = (w0 == 1 && w3 == 1) ? 0.05 : 0.3;

    for (int r = 0; r < restarts; ++r) {
        st.reset();
        // random greedy fill
        while (true) {
            int nc = 0;
            for (int v = 0; v < NV; ++v) if (!st.in_s[v] && st.deg[v] == 0) buf[nc++] = v;
            if (nc == 0) break;
            st.add(buf[rng() % nc]);
        }
        for (int it = 0; it < steps; ++it) {
            double T = T0 * std::pow(T1 / T0, (double)it / (double)steps);
            int op = rng() % 10;
            if (op < 5 && !st.sel.empty()) {
                int v = st.sel[rng() % st.sel.size()];
                int old_s = st.score;
                st.rem(v);
                int nf = 0;
                for (int u : adj[v]) if (!st.in_s[u] && st.deg[u] == 0) buf[nf++] = u;
                for (int i = nf - 1; i > 0; --i) std::swap(buf[i], buf[rng() % (i + 1)]);
                int added[64], na = 0;
                for (int i = 0; i < nf && na < 64; ++i) {
                    if (!st.in_s[buf[i]] && st.deg[buf[i]] == 0) { st.add(buf[i]); added[na++] = buf[i]; }
                }
                int diff = st.score - old_s;
                if (diff < 0 && u01(rng) >= std::exp((double)diff / T)) {
                    for (int i = na - 1; i >= 0; --i) st.rem(added[i]);
                    st.add(v);
                }
            } else {
                int v = rng() % NV;
                if (st.in_s[v]) continue;
                int ev[64], ne = 0;
                if (st.deg[v] > 0) {
                    for (int u : adj[v]) if (st.in_s[u]) { if (ne < 64) ev[ne++] = u; else { ne = -1; break; } }
                    if (ne <= 0 || ne > 4) continue;
                }
                int old_s = st.score;
                for (int i = 0; i < ne; ++i) st.rem(ev[i]);
                st.add(v);
                int nf = 0;
                for (int i = 0; i < ne; ++i)
                    for (int u : adj[ev[i]]) if (!st.in_s[u] && st.deg[u] == 0 && nf < NV) buf[nf++] = u;
                for (int i = nf - 1; i > 0; --i) std::swap(buf[i], buf[rng() % (i + 1)]);
                int added[64], na = 0;
                for (int i = 0; i < nf && na < 64; ++i) {
                    if (!st.in_s[buf[i]] && st.deg[buf[i]] == 0) { st.add(buf[i]); added[na++] = buf[i]; }
                }
                int diff = st.score - old_s;
                if (diff < 0 && u01(rng) >= std::exp((double)diff / T)) {
                    for (int i = na - 1; i >= 0; --i) st.rem(added[i]);
                    st.rem(v);
                    for (int i = 0; i < ne; ++i) st.add(ev[i]);
                }
            }
            if (st.score > best_score) {
                best_score = st.score;
                best_sel = st.sel;
                int c[5] = {0,0,0,0,0};
                for (int x : best_sel) c[x / N3]++;
                std::printf("BEST score=%d sz=%zu counts=[%d,%d,%d,%d,%d] (n0+n3=%d, n1+n2+n4=%d) r=%d it=%d\n",
                            best_score, best_sel.size(), c[0], c[1], c[2], c[3], c[4],
                            c[0]+c[3], c[1]+c[2]+c[4], r, it);
                std::fflush(stdout);
                dump_cat(out_path, best_score, best_sel);
            }
        }
    }
    std::printf("DONE best=%d\n", best_score);
    return 0;
}
